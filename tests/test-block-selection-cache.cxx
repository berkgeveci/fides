//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>

#include <viskores/Bounds.h>
#include <viskores/cont/PartitionedDataSet.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

// Reads two different block selections of tris-blocks-time.bp from one
// DataSetReader. vtk-uns-grid-2.json marks the coordinates and the cell set
// static, so the second read must not be served from the first read's caches.
// Every block has identical connectivity, so the selections differ in size to
// make a stale cell set visible.

namespace
{

using Paths = std::unordered_map<std::string, std::string>;

bool Check(bool condition, const std::string& message)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << message << std::endl;
  }
  return condition;
}

fides::metadata::MetaData SelectBlocks(const std::vector<size_t>& blocks)
{
  fides::metadata::MetaData selections;
  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data = blocks;
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  return selections;
}

viskores::cont::PartitionedDataSet Read(fides::io::DataSetReader& reader,
                                        const Paths& paths,
                                        const std::vector<size_t>& blocks)
{
  auto container = reader.ReadDataSet(paths, SelectBlocks(blocks), fides::DataSetType::Viskores);
  return fides::GetAsViskoresPDS(*container);
}

/// Compares a read from \c reader against a read of the same blocks from a
/// reader that has not read anything before.
bool ReadAndCompare(fides::io::DataSetReader& reader,
                    const std::string& jsonFile,
                    const Paths& paths,
                    const std::vector<size_t>& blocks)
{
  fides::io::DataSetReader freshReader(jsonFile);
  const auto expected = Read(freshReader, paths, blocks);
  const auto actual = Read(reader, paths, blocks);

  const auto nBlocks = static_cast<viskores::Id>(blocks.size());
  bool ok = Check(expected.GetNumberOfPartitions() == nBlocks,
                  "fresh reader returned " + std::to_string(expected.GetNumberOfPartitions()) +
                    " partitions for " + std::to_string(nBlocks) + " blocks");
  ok = Check(actual.GetNumberOfPartitions() == nBlocks,
             "expected " + std::to_string(nBlocks) + " partitions, got " +
               std::to_string(actual.GetNumberOfPartitions())) &&
    ok;
  if (!ok)
  {
    return false;
  }

  for (viskores::Id i = 0; i < nBlocks; ++i)
  {
    const auto& exp = expected.GetPartition(i);
    const auto& act = actual.GetPartition(i);
    const std::string which = "partition for block " + std::to_string(blocks[i]);

    ok = Check(act.GetNumberOfCells() > 0 && act.GetNumberOfCells() == exp.GetNumberOfCells(),
               which + " has " + std::to_string(act.GetNumberOfCells()) + " cells, expected " +
                 std::to_string(exp.GetNumberOfCells())) &&
      ok;
    if (!Check(act.GetNumberOfCoordinateSystems() == 1, which + " has no coordinate system"))
    {
      ok = false;
      continue;
    }
    ok = Check(act.GetNumberOfPoints() == exp.GetNumberOfPoints(),
               which + " has " + std::to_string(act.GetNumberOfPoints()) + " points, expected " +
                 std::to_string(exp.GetNumberOfPoints())) &&
      ok;
    ok = Check(act.GetCoordinateSystem().GetBounds() == exp.GetCoordinateSystem().GetBounds(),
               which + " has the wrong coordinate bounds") &&
      ok;
  }
  return ok;
}

}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int retVal = 0;
  try
  {
    if (argc != 3)
    {
      std::cerr << "Usage: " << argv[0] << " <json-dir> <data-dir>" << std::endl;
      retVal = 1;
    }
    else
    {
      const std::string jsonFile = std::string(argv[1]) + "/vtk-uns-grid-2.json";
      const Paths paths{ { "source", std::string(argv[2]) + "/tris-blocks-time.bp" } };

      fides::io::DataSetReader reader(jsonFile);
      bool ok = ReadAndCompare(reader, jsonFile, paths, { 0, 1 });
      ok = ReadAndCompare(reader, jsonFile, paths, { 1, 2, 3 }) && ok;
      retVal = ok ? 0 : 1;
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "Error: " << e.what() << std::endl;
    retVal = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
