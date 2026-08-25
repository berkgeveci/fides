//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/Keys.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <viskores/cont/Initialize.h>
#include <viskores/cont/PartitionedDataSet.h>

namespace
{

constexpr viskores::IdComponent ExpectedBlockCount = 8;
constexpr viskores::IdComponent ExpectedSelectedBlockCount = 4;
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

bool IntersectsSelection(const viskores::Range& range)
{
  return range.Max >= SelectionMin && range.Min <= SelectionMax;
}

void CheckIntersectsSelection(const viskores::Range& range)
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

viskores::cont::PartitionedDataSet Read(const std::string& fileName,
                                        const fides::metadata::MetaData& selections)
{
  fides::io::DataSetReader reader(fileName);
  reader.ReadMetaData();
  std::unique_ptr<fides::DataContainer> container = reader.ReadDataSet(selections);
  return fides::GetAsViskoresPDS(*container);
}

viskores::cont::PartitionedDataSet Read(fides::io::DataSetReader& reader,
                                        const fides::metadata::MetaData& selections)
{
  std::unique_ptr<fides::DataContainer> container = reader.ReadDataSet(selections);
  return fides::GetAsViskoresPDS(*container);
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
  viskores::cont::PartitionedDataSet fullOutput = Read(fileName, fides::metadata::MetaData());
  CHECK_EQUAL(fullOutput.GetNumberOfPartitions(), ExpectedBlockCount);

  std::cout << "Read " << label << ", select X range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    SetXSpatialSelection(selectionMetaData);

    viskores::cont::PartitionedDataSet selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (viskores::IdComponent i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      const auto& dataSet = selectedOutput.GetPartition(i);
      viskores::Bounds blockBounds = dataSet.GetCoordinateSystem().GetBounds();

      CheckIntersectsSelection(blockBounds.X);
    }
  }

  std::cout << "Read " << label << ", empty range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(
      fides::keys::SPATIAL_SELECTION(),
      fides::metadata::SpatialBounds({ 20.0, 30.0 }, { 20.0, 30.0 }, { 20.0, 30.0 }));

    viskores::cont::PartitionedDataSet selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), 0);
  }

  std::cout << "Read " << label << ", explicit blocks and X range" << std::endl;
  {
    fides::metadata::Vector<size_t> explicitBlocks;
    explicitBlocks.Data = { 0, 2, 4, 6 };

    viskores::IdComponent expectedBlocks = 0;
    for (size_t blockId : explicitBlocks.Data)
    {
      if (IntersectsSelection(fullOutput.GetPartition(static_cast<viskores::IdComponent>(blockId))
                                .GetCoordinateSystem()
                                .GetBounds()
                                .X))
      {
        ++expectedBlocks;
      }
    }

    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::BLOCK_SELECTION(), explicitBlocks);
    SetXSpatialSelection(selectionMetaData);

    viskores::cont::PartitionedDataSet selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), expectedBlocks);
    for (viskores::IdComponent i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      CheckIntersectsSelection(selectedOutput.GetPartition(i).GetCoordinateSystem().GetBounds().X);
    }
  }

  std::cout << "Read " << label << ", select Y range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::SPATIAL_SELECTION(),
                          fides::metadata::SpatialBounds({ CoordinateMin, CoordinateMax },
                                                         { SelectionMin, SelectionMax },
                                                         { CoordinateMin, CoordinateMax }));

    viskores::cont::PartitionedDataSet selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (viskores::IdComponent i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      const auto& dataSet = selectedOutput.GetPartition(i);
      viskores::Bounds blockBounds = dataSet.GetCoordinateSystem().GetBounds();

      CheckIntersectsSelection(blockBounds.Y);
    }
  }

  std::cout << "Read " << label << ", select Z range" << std::endl;
  {
    fides::metadata::MetaData selectionMetaData;
    selectionMetaData.Set(fides::keys::SPATIAL_SELECTION(),
                          fides::metadata::SpatialBounds({ CoordinateMin, CoordinateMax },
                                                         { CoordinateMin, CoordinateMax },
                                                         { SelectionMin, SelectionMax }));

    viskores::cont::PartitionedDataSet selectedOutput = Read(fileName, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    for (viskores::IdComponent i = 0; i < selectedOutput.GetNumberOfPartitions(); ++i)
    {
      const auto& dataSet = selectedOutput.GetPartition(i);
      viskores::Bounds blockBounds = dataSet.GetCoordinateSystem().GetBounds();

      CheckIntersectsSelection(blockBounds.Z);
    }
  }

  std::cout << "Read " << label << ", clear spatial selection" << std::endl;
  {
    fides::io::DataSetReader reader(fileName);
    reader.ReadMetaData();

    fides::metadata::MetaData selectionMetaData;
    viskores::cont::PartitionedDataSet fullOutput = Read(reader, selectionMetaData);
    CHECK_EQUAL(fullOutput.GetNumberOfPartitions(), ExpectedBlockCount);

    SetXSpatialSelection(selectionMetaData);
    viskores::cont::PartitionedDataSet selectedOutput = Read(reader, selectionMetaData);
    CHECK_EQUAL(selectedOutput.GetNumberOfPartitions(), ExpectedSelectedBlockCount);

    selectionMetaData.Remove(fides::keys::SPATIAL_SELECTION());
    viskores::cont::PartitionedDataSet fullOutputAgain = Read(reader, selectionMetaData);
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

  viskores::cont::Initialize(argc, argv);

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
