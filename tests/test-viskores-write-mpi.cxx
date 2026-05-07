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
#include <fides/FidesDataSetWriter.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/DataSetBuilderExplicit.h>
#include <viskores/cont/DataSetBuilderUniform.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <mpi.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

void RemoveBP(const std::string& filename)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
}

std::vector<viskores::FloatDefault> ReadScalarField(const viskores::cont::DataSet& ds,
                                                    const std::string& name)
{
  auto field = ds.GetField(name);
  auto handle =
    field.GetData().AsArrayHandle<viskores::cont::ArrayHandle<viskores::FloatDefault>>();
  viskores::cont::ArrayHandleBasic<viskores::FloatDefault> basic(handle);
  const viskores::FloatDefault* ptr = basic.GetReadPointer();
  size_t n = static_cast<size_t>(basic.GetNumberOfValues());
  return std::vector<viskores::FloatDefault>(ptr, ptr + n);
}

// --------------------------------------------------------------------------
// Test that a rank with zero partitions does not cause a crash or spurious
// type-mismatch error during the MPI allreduce validation in
// ComputeGlobalBlockInfo.  Rank 0 writes a uniform dataset; rank 1 writes
// an empty partition vector.
// --------------------------------------------------------------------------
bool TestEmptyRankUniform()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size < 2)
  {
    if (rank == 0)
    {
      std::cerr << "TestEmptyRankUniform requires at least 2 MPI ranks" << std::endl;
    }
    return false;
  }

  std::string filename = "test-viskores-mpi-empty-rank-uniform.bp";
  if (rank == 0)
  {
    RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Write
  {
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD);

    if (rank == 0)
    {
      viskores::Id3 dims(4, 3, 2);
      viskores::Vec3f origin(1.0f, 2.0f, 3.0f);
      viskores::Vec3f spacing(0.5f, 0.75f, 1.0f);
      auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

      size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
      std::vector<viskores::FloatDefault> pointVals(nPts);
      for (size_t i = 0; i < nPts; i++)
      {
        pointVals[i] = static_cast<viskores::FloatDefault>(i) * 1.5f;
      }
      ds.AddPointField("temperature", pointVals);

      size_t nCells = static_cast<size_t>(ds.GetNumberOfCells());
      std::vector<viskores::FloatDefault> cellVals(nCells);
      for (size_t i = 0; i < nCells; i++)
      {
        cellVals[i] = static_cast<viskores::FloatDefault>(i) * 2.5f;
      }
      ds.AddCellField("pressure", cellVals);

      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(ds);

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    else
    {
      // Empty partition vector — this rank has no data
      viskores::cont::PartitionedDataSet pds;

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }

    writer.Close();
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // Read back on rank 0 only
  bool result = true;
  if (rank == 0)
  {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections);
    auto output = fides::GetAsViskoresPDS(*container);

    result = Check(output.GetNumberOfPartitions() == 1,
                   "empty-rank-uniform: expected 1 partition, got " +
                     std::to_string(output.GetNumberOfPartitions()));

    if (output.GetNumberOfPartitions() > 0)
    {
      const auto& ds = output.GetPartition(0);
      result = result &&
        Check(ds.GetNumberOfPoints() == 24,
              "empty-rank-uniform: wrong number of points " +
                std::to_string(ds.GetNumberOfPoints()));
      result = result &&
        Check(ds.HasField("temperature"), "empty-rank-uniform: missing temperature field");
      result =
        result && Check(ds.HasField("pressure"), "empty-rank-uniform: missing pressure field");
    }
  }

  int ok = result ? 1 : 0;
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (ok && rank == 0)
  {
    std::cout << "TestEmptyRankUniform passed" << std::endl;
  }
  return ok != 0;
}

// --------------------------------------------------------------------------
// Test empty rank with unstructured single-type data.  Exercises a
// different CoordType/CellType combination (Explicit/SingleType) to ensure
// the sentinel logic handles non-default enum values.
// --------------------------------------------------------------------------
bool TestEmptyRankUnstructured()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size < 2)
  {
    if (rank == 0)
    {
      std::cerr << "TestEmptyRankUnstructured requires at least 2 MPI ranks" << std::endl;
    }
    return false;
  }

  std::string filename = "test-viskores-mpi-empty-rank-unstructured.bp";
  if (rank == 0)
  {
    RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Write
  {
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD);

    if (rank == 0)
    {
      // Build a simple 2-triangle unstructured grid
      std::vector<viskores::Vec3f> coords = {
        { 0.0f, 0.0f, 0.0f }, { 1.0f, 0.0f, 0.0f }, { 0.5f, 1.0f, 0.0f }, { 1.5f, 1.0f, 0.0f }
      };
      std::vector<viskores::Id> conn = { 0, 1, 2, 1, 3, 2 };
      std::vector<viskores::IdComponent> nIndices = { 3, 3 };

      auto ds = viskores::cont::DataSetBuilderExplicit::Create(
        coords, viskores::CellShapeTagTriangle(), 3, conn);

      size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
      std::vector<viskores::FloatDefault> pointVals(nPts);
      for (size_t i = 0; i < nPts; i++)
      {
        pointVals[i] = static_cast<viskores::FloatDefault>(i) * 0.5f;
      }
      ds.AddPointField("velocity", pointVals);

      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(ds);

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    else
    {
      viskores::cont::PartitionedDataSet pds;

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }

    writer.Close();
  }

  MPI_Barrier(MPI_COMM_WORLD);

  bool result = true;
  if (rank == 0)
  {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections);
    auto output = fides::GetAsViskoresPDS(*container);

    result =
      Check(output.GetNumberOfPartitions() >= 1, "empty-rank-uns: expected at least 1 partition");

    if (output.GetNumberOfPartitions() > 0)
    {
      const auto& ds = output.GetPartition(0);
      result = result &&
        Check(ds.GetNumberOfPoints() == 4,
              "empty-rank-uns: wrong number of points " + std::to_string(ds.GetNumberOfPoints()));
      result = result &&
        Check(ds.GetNumberOfCells() == 2,
              "empty-rank-uns: wrong number of cells " + std::to_string(ds.GetNumberOfCells()));
      result = result && Check(ds.HasField("velocity"), "empty-rank-uns: missing velocity field");
    }
  }

  int ok = result ? 1 : 0;
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (ok && rank == 0)
  {
    std::cout << "TestEmptyRankUnstructured passed" << std::endl;
  }
  return ok != 0;
}

// --------------------------------------------------------------------------
// Test that all ranks having data works correctly (basic MPI sanity check).
// --------------------------------------------------------------------------
bool TestAllRanksWithData()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  std::string filename = "test-viskores-mpi-all-ranks.bp";
  if (rank == 0)
  {
    RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Each rank writes its own 3x3x2 uniform dataset with different origin
  viskores::Id3 dims(3, 3, 2);
  viskores::Vec3f origin(static_cast<float>(rank) * 10.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> pointVals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    pointVals[i] = static_cast<viskores::FloatDefault>(rank * 100 + static_cast<int>(i));
  }
  ds.AddPointField("rank_data", pointVals);

  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  MPI_Barrier(MPI_COMM_WORLD);

  bool result = true;
  if (rank == 0)
  {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections);
    auto output = fides::GetAsViskoresPDS(*container);

    result = Check(output.GetNumberOfPartitions() == static_cast<viskores::Id>(size),
                   "all-ranks: expected " + std::to_string(size) + " partitions, got " +
                     std::to_string(output.GetNumberOfPartitions()));
  }

  int ok = result ? 1 : 0;
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (ok && rank == 0)
  {
    std::cout << "TestAllRanksWithData passed" << std::endl;
  }
  return ok != 0;
}

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);

  bool result = TestEmptyRankUniform();
  result = result && TestEmptyRankUnstructured();
  result = result && TestAllRanksWithData();

  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0)
  {
    if (result)
    {
      std::cout << "All Viskores MPI write tests passed." << std::endl;
    }
    else
    {
      std::cerr << "Some Viskores MPI write tests FAILED." << std::endl;
    }
  }

  MPI_Finalize();
  return result ? 0 : 1;
}
