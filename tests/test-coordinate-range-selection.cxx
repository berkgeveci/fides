//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads the *-8-blocks fixtures with a SPATIAL_SELECTION and checks, in the
// IR, that only the blocks whose coordinates intersect it are read.

#include <fides/DataSetReader.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

constexpr conduit::index_t ExpectedBlockCount = 8;
constexpr conduit::index_t ExpectedSelectedBlockCount = 4;
constexpr double SelectionMin = 4.0;
constexpr double SelectionMax = 5.0;
constexpr double CoordinateMin = 0.0;
constexpr double CoordinateMax = 6.0;

template <typename Ta, typename Tb>
void CheckEqual(Ta a,
                Tb b,
                const std::string& aName,
                const std::string& bName,
                const std::string& file,
                int line)
{
  if (a != b)
  {
    std::stringstream message;
    message << "Error (" << file << ":" << line << "): " << aName << " != " << bName << " (" << a
            << " != " << b << ")";
    throw std::runtime_error(message.str());
  }
}

#define CHECK_EQUAL(a, b) CheckEqual(a, b, #a, #b, __FILE__, __LINE__);

// The extent of a block's points along one axis.
struct Range
{
  double Min;
  double Max;
};

// What was read: the IR, and its partitions (those of its one item).
struct Output
{
  std::shared_ptr<fides::OutputBuilder> IR;

  conduit::index_t GetNumberOfPartitions() const
  {
    conduit::index_t count = 0;
    const conduit::Node& items = irtest::Items(*this->IR);
    for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
    {
      count += irtest::NumberOfPartitions(items[i]);
    }
    return count;
  }

  // The range of the coordinates of partition \c index along \c axis (0, 1
  // or 2), from the points of its coordinate system.
  Range GetCoordinateRange(conduit::index_t index, int axis) const
  {
    const conduit::Node& items = irtest::Items(*this->IR);
    for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
    {
      const conduit::Node& partitions = irtest::Partitions(items[i]);
      if (index >= partitions.number_of_children())
      {
        index -= partitions.number_of_children();
        continue;
      }
      const std::vector<double> xyz = irtest::Points(*this->IR, partitions[index]);
      if (xyz.size() < 3 || xyz.size() % 3 != 0)
      {
        throw std::runtime_error("Error: a partition was read without points");
      }
      Range range{ xyz[static_cast<size_t>(axis)], xyz[static_cast<size_t>(axis)] };
      for (size_t p = static_cast<size_t>(axis); p < xyz.size(); p += 3)
      {
        range.Min = std::min(range.Min, xyz[p]);
        range.Max = std::max(range.Max, xyz[p]);
      }
      return range;
    }
    throw std::runtime_error("Error: no partition " + std::to_string(index));
  }
};

bool IntersectsSelection(const Range& range)
{
  return range.Max >= SelectionMin && range.Min <= SelectionMax;
}

void CheckIntersectsSelection(const Range& range)
{
  if (!IntersectsSelection(range))
  {
    std::stringstream message;
    message << "Error: extracted block range [" << range.Min << ", " << range.Max
            << "] does not intersect selection [" << SelectionMin << ", " << SelectionMax << "]";
    throw std::runtime_error(message.str());
  }
}

void SetXSpatialSelection(fides::metadata::MetaData& selectionMetaData)
{
  selectionMetaData.Set(fides::keys::SPATIAL_SELECTION(),
                        fides::metadata::SpatialBounds({ SelectionMin, SelectionMax },
                                                       { CoordinateMin, CoordinateMax },
                                                       { CoordinateMin, CoordinateMax }));
}

Output Read(const std::string& fileName, const fides::metadata::MetaData& selections)
{
  fides::io::DataSetReader reader(fileName);
  reader.ReadMetaData();
  return Output{ reader.ReadDataSet(selections) };
}

Output Read(fides::io::DataSetReader& reader, const fides::metadata::MetaData& selections)
{
  return Output{ reader.ReadDataSet(selections) };
}

void CheckInvalidRange()
{
  try
  {
    fides::metadata::SpatialBounds invalid(
      SelectionMax, SelectionMin, CoordinateMin, CoordinateMax, CoordinateMin, CoordinateMax);
    static_cast<void>(invalid);
  }
  catch (const std::invalid_argument&)
  {
    return;
  }
  throw std::runtime_error("Expected invalid spatial selection range to throw.");
}

void TestDataSet(const std::string& fileName)
{
  std::string label = std::filesystem::path(fileName).filename().string();

  std::cout << "Read " << label << ", full data" << std::endl;
  Output fullOutput = Read(fileName, fides::metadata::MetaData());
  CHECK_EQUAL(fullOutput.GetNumberOfPartitions(), ExpectedBlockCount);

  std::cout << "Read " << label << ", select X range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    SetXSpatialSelection(selectionMetaData);

    Output selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (conduit::index_t i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      CheckIntersectsSelection(selectedOutput.GetCoordinateRange(i, 0));
    }
  }

  std::cout << "Read " << label << ", empty range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(
      fides::keys::SPATIAL_SELECTION(),
      fides::metadata::SpatialBounds({ 20.0, 30.0 }, { 20.0, 30.0 }, { 20.0, 30.0 }));

    Output selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), 0);
  }

  std::cout << "Read " << label << ", explicit blocks and X range" << std::endl;
  {
    fides::metadata::Vector<size_t> explicitBlocks;
    explicitBlocks.Data = { 0, 2, 4, 6 };

    conduit::index_t expectedBlocks = 0;
    for (size_t blockId : explicitBlocks.Data)
    {
      if (IntersectsSelection(
            fullOutput.GetCoordinateRange(static_cast<conduit::index_t>(blockId), 0)))
      {
        ++expectedBlocks;
      }
    }

    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::BLOCK_SELECTION(), explicitBlocks);
    SetXSpatialSelection(selectionMetaData);

    Output selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), expectedBlocks);
    for (conduit::index_t i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      CheckIntersectsSelection(selectedOutput.GetCoordinateRange(i, 0));
    }
  }

  std::cout << "Read " << label << ", select Y range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::SPATIAL_SELECTION(),
                          fides::metadata::SpatialBounds({ CoordinateMin, CoordinateMax },
                                                         { SelectionMin, SelectionMax },
                                                         { CoordinateMin, CoordinateMax }));

    Output selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (conduit::index_t i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      CheckIntersectsSelection(selectedOutput.GetCoordinateRange(i, 1));
    }
  }

  std::cout << "Read " << label << ", select Z range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::SPATIAL_SELECTION(),
                          fides::metadata::SpatialBounds({ CoordinateMin, CoordinateMax },
                                                         { CoordinateMin, CoordinateMax },
                                                         { SelectionMin, SelectionMax }));

    Output selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (conduit::index_t i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      CheckIntersectsSelection(selectedOutput.GetCoordinateRange(i, 2));
    }
  }

  std::cout << "Read " << label << ", clear spatial selection" << std::endl;
  {
    fides::io::DataSetReader reader(fileName);
    reader.ReadMetaData();

    fides::metadata::MetaData selectionMetaData;
    Output fullOutputFirst = Read(reader, selectionMetaData);
    CHECK_EQUAL(fullOutputFirst.GetNumberOfPartitions(), ExpectedBlockCount);

    SetXSpatialSelection(selectionMetaData);
    Output selectedOutput = Read(reader, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    selectionMetaData.Remove(fides::keys::SPATIAL_SELECTION());
    Output fullOutputAgain = Read(reader, selectionMetaData);
    CHECK_EQUAL(fullOutputAgain.GetNumberOfPartitions(), ExpectedBlockCount);
  }

  CheckInvalidRange();
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int retVal = 0;

  try
  {
    if (argc < 2)
    {
      throw std::runtime_error("expected paths to the *-8-blocks*.json data model JSON files");
    }

    for (int argi = 1; argi < argc; ++argi)
    {
      TestDataSet(argv[argi]);
    }
  }
  catch (std::exception& err)
  {
    std::cerr << "Encountered exception:\n" << err.what() << std::endl;
    retVal = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
