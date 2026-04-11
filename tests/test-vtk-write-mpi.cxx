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

#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkDataArray.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>

#include <mpi.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>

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

// --------------------------------------------------------------------------
// Test that a rank with zero partitions does not cause a crash or spurious
// type-mismatch error during the MPI allreduce validation in
// ComputeGlobalBlockInfo.  Rank 0 writes a uniform dataset; rank 1 writes
// an empty partition vector.  The data should round-trip correctly.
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

  std::string filename = "test-vtk-mpi-empty-rank-uniform.bp";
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
      vtkNew<vtkImageData> img;
      img->SetDimensions(4, 3, 2);
      img->SetOrigin(1.0, 2.0, 3.0);
      img->SetSpacing(0.5, 0.75, 1.0);

      vtkIdType nPts = img->GetNumberOfPoints();
      vtkNew<vtkDoubleArray> pointField;
      pointField->SetName("temperature");
      pointField->SetNumberOfTuples(nPts);
      for (vtkIdType i = 0; i < nPts; i++)
      {
        pointField->SetValue(i, static_cast<double>(i) * 1.5);
      }
      img->GetPointData()->AddArray(pointField);

      vtkIdType nCells = img->GetNumberOfCells();
      vtkNew<vtkDoubleArray> cellField;
      cellField->SetName("pressure");
      cellField->SetNumberOfTuples(nCells);
      for (vtkIdType i = 0; i < nCells; i++)
      {
        cellField->SetValue(i, static_cast<double>(i) * 2.5);
      }
      img->GetCellData()->AddArray(cellField);

      vtkNew<vtkPartitionedDataSet> pds;
      pds->SetNumberOfPartitions(1);
      pds->SetPartition(0, img);

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    else
    {
      // Empty partition vector — this rank has no data
      vtkNew<vtkPartitionedDataSet> pds;
      pds->SetNumberOfPartitions(0);

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }

    writer.Close();
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // Read back on rank 0 only, using MPI_COMM_SELF so the reader
  // does not try to coordinate with other ranks.
  bool result = true;
  if (rank == 0)
  {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);

    result = Check(output->GetNumberOfPartitions() == 1,
                   "empty-rank-uniform: expected 1 partition, got " +
                     std::to_string(output->GetNumberOfPartitions()));

    auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
    result = result && Check(ds != nullptr, "empty-rank-uniform: expected vtkImageData");

    if (ds)
    {
      int dims[3];
      ds->GetDimensions(dims);
      result = result &&
        Check(dims[0] == 4 && dims[1] == 3 && dims[2] == 2, "empty-rank-uniform: wrong dimensions");

      result = result &&
        Check(ds->GetPointData()->GetArray("temperature") != nullptr,
              "empty-rank-uniform: missing temperature field");
      result = result &&
        Check(ds->GetCellData()->GetArray("pressure") != nullptr,
              "empty-rank-uniform: missing pressure field");
    }
  }

  // Broadcast result to all ranks so they all return the same value
  int ok = result ? 1 : 0;
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);

  if (ok && rank == 0)
  {
    std::cout << "TestEmptyRankUniform passed" << std::endl;
  }
  return ok != 0;
}

// --------------------------------------------------------------------------
// Test empty rank with unstructured single-type data.  This exercises a
// different CoordType/CellType combination to ensure the sentinel logic
// in ComputeGlobalBlockInfo works for non-default enum values.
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

  std::string filename = "test-vtk-mpi-empty-rank-unstructured.bp";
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
      // Build a simple triangle unstructured grid
      vtkNew<vtkUnstructuredGrid> ugrid;

      vtkNew<vtkPoints> points;
      points->InsertNextPoint(0.0, 0.0, 0.0);
      points->InsertNextPoint(1.0, 0.0, 0.0);
      points->InsertNextPoint(0.5, 1.0, 0.0);
      points->InsertNextPoint(1.5, 1.0, 0.0);
      ugrid->SetPoints(points);

      vtkIdType tri1[3] = { 0, 1, 2 };
      vtkIdType tri2[3] = { 1, 3, 2 };
      ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri1);
      ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri2);

      vtkIdType nPts = ugrid->GetNumberOfPoints();
      vtkNew<vtkDoubleArray> pointField;
      pointField->SetName("velocity");
      pointField->SetNumberOfTuples(nPts);
      for (vtkIdType i = 0; i < nPts; i++)
      {
        pointField->SetValue(i, static_cast<double>(i) * 0.5);
      }
      ugrid->GetPointData()->AddArray(pointField);

      vtkNew<vtkPartitionedDataSet> pds;
      pds->SetNumberOfPartitions(1);
      pds->SetPartition(0, ugrid);

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    else
    {
      vtkNew<vtkPartitionedDataSet> pds;
      pds->SetNumberOfPartitions(0);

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
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);

    result =
      Check(output->GetNumberOfPartitions() >= 1, "empty-rank-uns: expected at least 1 partition");

    auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
    result = result && Check(ds != nullptr, "empty-rank-uns: expected vtkUnstructuredGrid");

    if (ds)
    {
      result = result &&
        Check(ds->GetNumberOfPoints() == 4,
              "empty-rank-uns: wrong number of points " + std::to_string(ds->GetNumberOfPoints()));
      result = result &&
        Check(ds->GetNumberOfCells() == 2,
              "empty-rank-uns: wrong number of cells " + std::to_string(ds->GetNumberOfCells()));
      result = result &&
        Check(ds->GetPointData()->GetArray("velocity") != nullptr,
              "empty-rank-uns: missing velocity field");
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
// Each rank writes its own partition; read back should see all partitions.
// --------------------------------------------------------------------------
bool TestAllRanksWithData()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  std::string filename = "test-vtk-mpi-all-ranks.bp";
  if (rank == 0)
  {
    RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Each rank writes its own 3x3x2 image data with different origin
  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 2);
  img->SetOrigin(static_cast<double>(rank) * 10.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("rank_data");
  pointField->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    pointField->SetValue(i, static_cast<double>(rank * 100 + i));
  }
  img->GetPointData()->AddArray(pointField);

  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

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
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);

    result = Check(output->GetNumberOfPartitions() == static_cast<unsigned int>(size),
                   "all-ranks: expected " + std::to_string(size) + " partitions, got " +
                     std::to_string(output->GetNumberOfPartitions()));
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
      std::cout << "All VTK MPI write tests passed." << std::endl;
    }
    else
    {
      std::cerr << "Some VTK MPI write tests FAILED." << std::endl;
    }
  }

  MPI_Finalize();
  return result ? 0 : 1;
}
