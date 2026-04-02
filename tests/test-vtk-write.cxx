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
#include <fides/vtk/VTKDataSetWriter.h>

#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkRectilinearGrid.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkUnstructuredGrid.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <string>
#include <unordered_map>

static int RetVal = 0;

void Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
    RetVal = 1;
  }
}

// --------------------------------------------------------------------------
// Test uniform (vtkImageData) round-trip
// --------------------------------------------------------------------------
void RemoveBP(const std::string& filename)
{
  std::string cmd = "rm -rf " + filename;
  system(cmd.c_str());
}

void TestUniform()
{
  std::string filename = "test-vtk-write-uniform.bp";
  RemoveBP(filename);

  // Create a 4x3x2 image data
  vtkNew<vtkImageData> img;
  img->SetDimensions(4, 3, 2);
  img->SetOrigin(1.0, 2.0, 3.0);
  img->SetSpacing(0.5, 0.75, 1.0);

  // Add a point field
  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("temperature");
  pointField->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    pointField->SetValue(i, static_cast<double>(i) * 1.5);
  }
  img->GetPointData()->AddArray(pointField);

  // Add a cell field
  vtkIdType nCells = img->GetNumberOfCells();
  vtkNew<vtkDoubleArray> cellField;
  cellField->SetName("pressure");
  cellField->SetNumberOfTuples(nCells);
  for (vtkIdType i = 0; i < nCells; i++)
  {
    cellField->SetValue(i, static_cast<double>(i) * 2.5);
  }
  img->GetCellData()->AddArray(cellField);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::VTKDataSetWriter writer(filename);
    writer.Write(pds);
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  Check(output->GetNumberOfPartitions() == 1,
        "uniform: expected 1 partition, got " + std::to_string(output->GetNumberOfPartitions()));

  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  Check(ds != nullptr, "uniform: expected vtkImageData");
  if (!ds)
  {
    return;
  }

  int dims[3];
  ds->GetDimensions(dims);
  Check(dims[0] == 4 && dims[1] == 3 && dims[2] == 2,
        "uniform: wrong dimensions " + std::to_string(dims[0]) + "x" + std::to_string(dims[1]) +
          "x" + std::to_string(dims[2]));

  double origin[3];
  ds->GetOrigin(origin);
  Check(std::abs(origin[0] - 1.0) < 1e-6 && std::abs(origin[1] - 2.0) < 1e-6 &&
          std::abs(origin[2] - 3.0) < 1e-6,
        "uniform: wrong origin");

  double spacing[3];
  ds->GetSpacing(spacing);
  Check(std::abs(spacing[0] - 0.5) < 1e-6 && std::abs(spacing[1] - 0.75) < 1e-6 &&
          std::abs(spacing[2] - 1.0) < 1e-6,
        "uniform: wrong spacing");

  Check(ds->GetNumberOfPoints() == nPts,
        "uniform: wrong number of points " + std::to_string(ds->GetNumberOfPoints()));

  auto* tempArr = ds->GetPointData()->GetArray("temperature");
  Check(tempArr != nullptr, "uniform: missing temperature field");
  if (tempArr)
  {
    Check(tempArr->GetNumberOfTuples() == nPts, "uniform: wrong temperature tuple count");
    // Check first and last values
    Check(std::abs(tempArr->GetComponent(0, 0) - 0.0) < 1e-6, "uniform: wrong temperature[0]");
    Check(std::abs(tempArr->GetComponent(nPts - 1, 0) - (nPts - 1) * 1.5) < 1e-6,
          "uniform: wrong temperature[last]");
  }

  auto* pressArr = ds->GetCellData()->GetArray("pressure");
  Check(pressArr != nullptr, "uniform: missing pressure field");
  if (pressArr)
  {
    Check(pressArr->GetNumberOfTuples() == nCells, "uniform: wrong pressure tuple count");
    Check(std::abs(pressArr->GetComponent(0, 0) - 0.0) < 1e-6, "uniform: wrong pressure[0]");
    Check(std::abs(pressArr->GetComponent(nCells - 1, 0) - (nCells - 1) * 2.5) < 1e-6,
          "uniform: wrong pressure[last]");
  }

  RemoveBP(filename);
  std::cout << "TestUniform passed" << std::endl;
}

// --------------------------------------------------------------------------
// Test rectilinear (vtkRectilinearGrid) round-trip
// --------------------------------------------------------------------------
void TestRectilinear()
{
  std::string filename = "test-vtk-write-rectilinear.bp";
  RemoveBP(filename);

  vtkNew<vtkRectilinearGrid> rgrid;
  rgrid->SetDimensions(3, 4, 2);

  vtkNew<vtkFloatArray> xCoords;
  xCoords->SetNumberOfTuples(3);
  xCoords->SetValue(0, 0.0f);
  xCoords->SetValue(1, 1.0f);
  xCoords->SetValue(2, 3.0f);

  vtkNew<vtkFloatArray> yCoords;
  yCoords->SetNumberOfTuples(4);
  yCoords->SetValue(0, 0.0f);
  yCoords->SetValue(1, 0.5f);
  yCoords->SetValue(2, 1.5f);
  yCoords->SetValue(3, 3.0f);

  vtkNew<vtkFloatArray> zCoords;
  zCoords->SetNumberOfTuples(2);
  zCoords->SetValue(0, 0.0f);
  zCoords->SetValue(1, 2.0f);

  rgrid->SetXCoordinates(xCoords);
  rgrid->SetYCoordinates(yCoords);
  rgrid->SetZCoordinates(zCoords);

  // Add a point field
  vtkIdType nPts = rgrid->GetNumberOfPoints();
  vtkNew<vtkFloatArray> field;
  field->SetName("density");
  field->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    field->SetValue(i, static_cast<float>(i) * 0.1f);
  }
  rgrid->GetPointData()->AddArray(field);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, rgrid);

    fides::io::VTKDataSetWriter writer(filename);
    writer.Write(pds);
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  Check(output->GetNumberOfPartitions() == 1, "rectilinear: expected 1 partition");

  auto* ds = vtkRectilinearGrid::SafeDownCast(output->GetPartition(0));
  Check(ds != nullptr, "rectilinear: expected vtkRectilinearGrid");
  if (!ds)
  {
    return;
  }

  int dims[3];
  ds->GetDimensions(dims);
  Check(dims[0] == 3 && dims[1] == 4 && dims[2] == 2,
        "rectilinear: wrong dimensions " + std::to_string(dims[0]) + "x" + std::to_string(dims[1]) +
          "x" + std::to_string(dims[2]));

  auto* xc = ds->GetXCoordinates();
  Check(xc != nullptr && xc->GetNumberOfTuples() == 3, "rectilinear: wrong x coords");
  if (xc)
  {
    Check(std::abs(xc->GetComponent(2, 0) - 3.0) < 1e-4, "rectilinear: wrong x[2]");
  }

  auto* densArr = ds->GetPointData()->GetArray("density");
  Check(densArr != nullptr, "rectilinear: missing density field");
  if (densArr)
  {
    Check(densArr->GetNumberOfTuples() == nPts, "rectilinear: wrong density tuple count");
  }

  RemoveBP(filename);
  std::cout << "TestRectilinear passed" << std::endl;
}

// --------------------------------------------------------------------------
// Test unstructured single-type (all triangles) round-trip
// --------------------------------------------------------------------------
void TestUnstructuredSingleType()
{
  std::string filename = "test-vtk-write-single.bp";
  RemoveBP(filename);

  vtkNew<vtkUnstructuredGrid> ugrid;

  // 4 points, 2 triangles
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->InsertNextPoint(0.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 1.0, 0.0);
  points->InsertNextPoint(0.0, 1.0, 0.0);
  ugrid->SetPoints(points);

  vtkIdType tri1[3] = { 0, 1, 2 };
  vtkIdType tri2[3] = { 0, 2, 3 };
  ugrid->Allocate(2);
  ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri1);
  ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri2);

  // Point field
  vtkNew<vtkDoubleArray> pf;
  pf->SetName("velocity");
  pf->SetNumberOfComponents(3);
  pf->SetNumberOfTuples(4);
  for (int i = 0; i < 4; i++)
  {
    pf->SetTuple3(i, i * 1.0, i * 2.0, i * 3.0);
  }
  ugrid->GetPointData()->AddArray(pf);

  // Cell field
  vtkNew<vtkDoubleArray> cf;
  cf->SetName("area");
  cf->SetNumberOfTuples(2);
  cf->SetValue(0, 0.5);
  cf->SetValue(1, 0.5);
  ugrid->GetCellData()->AddArray(cf);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, ugrid);

    fides::io::VTKDataSetWriter writer(filename);
    writer.Write(pds);
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  Check(output->GetNumberOfPartitions() == 1, "single-type: expected 1 partition");

  auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  Check(ds != nullptr, "single-type: expected vtkUnstructuredGrid");
  if (!ds)
  {
    return;
  }

  Check(ds->GetNumberOfPoints() == 4,
        "single-type: expected 4 points, got " + std::to_string(ds->GetNumberOfPoints()));
  Check(ds->GetNumberOfCells() == 2,
        "single-type: expected 2 cells, got " + std::to_string(ds->GetNumberOfCells()));

  // Check point coordinates
  double pt[3];
  ds->GetPoint(1, pt);
  Check(std::abs(pt[0] - 1.0) < 1e-6 && std::abs(pt[1]) < 1e-6 && std::abs(pt[2]) < 1e-6,
        "single-type: wrong point[1] coords");

  auto* velArr = ds->GetPointData()->GetArray("velocity");
  Check(velArr != nullptr, "single-type: missing velocity field");
  if (velArr)
  {
    Check(velArr->GetNumberOfComponents() == 3, "single-type: velocity should have 3 components");
    Check(velArr->GetNumberOfTuples() == 4, "single-type: velocity wrong tuple count");
  }

  auto* areaArr = ds->GetCellData()->GetArray("area");
  Check(areaArr != nullptr, "single-type: missing area field");
  if (areaArr)
  {
    Check(std::abs(areaArr->GetComponent(0, 0) - 0.5) < 1e-6, "single-type: wrong area[0]");
  }

  RemoveBP(filename);
  std::cout << "TestUnstructuredSingleType passed" << std::endl;
}

// --------------------------------------------------------------------------
// Test unstructured explicit (mixed cell types) round-trip
// --------------------------------------------------------------------------
void TestUnstructuredExplicit()
{
  std::string filename = "test-vtk-write-explicit.bp";
  RemoveBP(filename);

  vtkNew<vtkUnstructuredGrid> ugrid;

  // 5 points, 1 triangle + 1 quad
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->InsertNextPoint(0.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 0.0, 0.0);
  points->InsertNextPoint(0.5, 1.0, 0.0);
  points->InsertNextPoint(2.0, 0.0, 0.0);
  points->InsertNextPoint(2.0, 1.0, 0.0);
  ugrid->SetPoints(points);

  vtkIdType tri[3] = { 0, 1, 2 };
  vtkIdType quad[4] = { 1, 3, 4, 2 };
  ugrid->Allocate(2);
  ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri);
  ugrid->InsertNextCell(VTK_QUAD, 4, quad);

  // Point field
  vtkNew<vtkDoubleArray> pf;
  pf->SetName("scalar");
  pf->SetNumberOfTuples(5);
  for (int i = 0; i < 5; i++)
  {
    pf->SetValue(i, i * 10.0);
  }
  ugrid->GetPointData()->AddArray(pf);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, ugrid);

    fides::io::VTKDataSetWriter writer(filename);
    writer.Write(pds);
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  Check(output->GetNumberOfPartitions() == 1, "explicit: expected 1 partition");

  auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  Check(ds != nullptr, "explicit: expected vtkUnstructuredGrid");
  if (!ds)
  {
    return;
  }

  Check(ds->GetNumberOfPoints() == 5,
        "explicit: expected 5 points, got " + std::to_string(ds->GetNumberOfPoints()));
  Check(ds->GetNumberOfCells() == 2,
        "explicit: expected 2 cells, got " + std::to_string(ds->GetNumberOfCells()));

  auto* scalarArr = ds->GetPointData()->GetArray("scalar");
  Check(scalarArr != nullptr, "explicit: missing scalar field");
  if (scalarArr)
  {
    Check(std::abs(scalarArr->GetComponent(4, 0) - 40.0) < 1e-6, "explicit: wrong scalar[4]");
  }

  RemoveBP(filename);
  std::cout << "TestUnstructuredExplicit passed" << std::endl;
}

// --------------------------------------------------------------------------
// Test append mode (multi-step write)
// --------------------------------------------------------------------------
void TestAppendMode()
{
  std::string filename = "test-vtk-write-append.bp";
  RemoveBP(filename);

  // Write 3 steps of a 3x3x1 uniform dataset
  {
    fides::io::VTKDataSetWriter writer(filename);

    for (int step = 0; step < 3; step++)
    {
      vtkNew<vtkImageData> img;
      img->SetDimensions(3, 3, 1);
      img->SetOrigin(0.0, 0.0, 0.0);
      img->SetSpacing(1.0, 1.0, 1.0);

      vtkIdType nPts = img->GetNumberOfPoints();
      vtkNew<vtkDoubleArray> field;
      field->SetName("time_data");
      field->SetNumberOfTuples(nPts);
      for (vtkIdType i = 0; i < nPts; i++)
      {
        field->SetValue(i, static_cast<double>(step * 100 + i));
      }
      img->GetPointData()->AddArray(field);

      vtkNew<vtkPartitionedDataSet> pds;
      pds->SetNumberOfPartitions(1);
      pds->SetPartition(0, img);

      if (step == 0)
      {
        writer.BeginStep();
        writer.WriteStep(pds);
        writer.EndStep();
      }
      else
      {
        writer.BeginStep();
        writer.WriteStep(pds);
        writer.EndStep();
      }
    }
    writer.Close();
  }

  // Read back and check all steps
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  const auto& nSteps = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS());
  Check(nSteps.NumberOfItems == 3,
        "append: expected 3 steps, got " + std::to_string(nSteps.NumberOfItems));

  for (size_t step = 0; step < nSteps.NumberOfItems; step++)
  {
    fides::metadata::MetaData selections;
    fides::metadata::Index stepIdx(step);
    selections.Set(fides::keys::STEP_SELECTION(), stepIdx);

    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    Check(output->GetNumberOfPartitions() == 1,
          "append step " + std::to_string(step) + ": expected 1 partition");

    auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
    Check(ds != nullptr, "append step " + std::to_string(step) + ": expected vtkImageData");
    if (ds)
    {
      auto* arr = ds->GetPointData()->GetArray("time_data");
      Check(arr != nullptr, "append step " + std::to_string(step) + ": missing time_data");
      if (arr)
      {
        double expected = static_cast<double>(step * 100);
        Check(std::abs(arr->GetComponent(0, 0) - expected) < 1e-6,
              "append step " + std::to_string(step) + ": wrong time_data[0]");
      }
    }
  }

  RemoveBP(filename);
  std::cout << "TestAppendMode passed" << std::endl;
}

// --------------------------------------------------------------------------
// Test multi-block (multiple partitions) round-trip
// --------------------------------------------------------------------------
void TestMultiBlock()
{
  std::string filename = "test-vtk-write-multiblock.bp";
  RemoveBP(filename);

  // Create 2 unstructured grid partitions, each with triangles
  // Partition 0: 3 points, 1 triangle
  vtkNew<vtkUnstructuredGrid> ugrid0;
  {
    vtkNew<vtkPoints> pts;
    pts->SetDataTypeToDouble();
    pts->InsertNextPoint(0.0, 0.0, 0.0);
    pts->InsertNextPoint(1.0, 0.0, 0.0);
    pts->InsertNextPoint(0.5, 1.0, 0.0);
    ugrid0->SetPoints(pts);

    vtkIdType tri[3] = { 0, 1, 2 };
    ugrid0->Allocate(1);
    ugrid0->InsertNextCell(VTK_TRIANGLE, 3, tri);

    vtkNew<vtkDoubleArray> pf;
    pf->SetName("value");
    pf->SetNumberOfTuples(3);
    pf->SetValue(0, 10.0);
    pf->SetValue(1, 20.0);
    pf->SetValue(2, 30.0);
    ugrid0->GetPointData()->AddArray(pf);

    vtkNew<vtkDoubleArray> cf;
    cf->SetName("cell_id");
    cf->SetNumberOfTuples(1);
    cf->SetValue(0, 100.0);
    ugrid0->GetCellData()->AddArray(cf);
  }

  // Partition 1: 4 points, 2 triangles
  vtkNew<vtkUnstructuredGrid> ugrid1;
  {
    vtkNew<vtkPoints> pts;
    pts->SetDataTypeToDouble();
    pts->InsertNextPoint(2.0, 0.0, 0.0);
    pts->InsertNextPoint(3.0, 0.0, 0.0);
    pts->InsertNextPoint(3.0, 1.0, 0.0);
    pts->InsertNextPoint(2.0, 1.0, 0.0);
    ugrid1->SetPoints(pts);

    vtkIdType tri1[3] = { 0, 1, 2 };
    vtkIdType tri2[3] = { 0, 2, 3 };
    ugrid1->Allocate(2);
    ugrid1->InsertNextCell(VTK_TRIANGLE, 3, tri1);
    ugrid1->InsertNextCell(VTK_TRIANGLE, 3, tri2);

    vtkNew<vtkDoubleArray> pf;
    pf->SetName("value");
    pf->SetNumberOfTuples(4);
    pf->SetValue(0, 40.0);
    pf->SetValue(1, 50.0);
    pf->SetValue(2, 60.0);
    pf->SetValue(3, 70.0);
    ugrid1->GetPointData()->AddArray(pf);

    vtkNew<vtkDoubleArray> cf;
    cf->SetName("cell_id");
    cf->SetNumberOfTuples(2);
    cf->SetValue(0, 200.0);
    cf->SetValue(1, 300.0);
    ugrid1->GetCellData()->AddArray(cf);
  }

  // Write with 2 partitions
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(2);
    pds->SetPartition(0, ugrid0);
    pds->SetPartition(1, ugrid1);

    fides::io::VTKDataSetWriter writer(filename);
    writer.Write(pds);
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  Check(output->GetNumberOfPartitions() == 2,
        "multiblock: expected 2 partitions, got " +
          std::to_string(output->GetNumberOfPartitions()));

  // Check partition 0
  auto* ds0 = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  Check(ds0 != nullptr, "multiblock: partition 0 should be vtkUnstructuredGrid");
  if (ds0)
  {
    Check(ds0->GetNumberOfPoints() == 3,
          "multiblock: partition 0 expected 3 points, got " +
            std::to_string(ds0->GetNumberOfPoints()));
    Check(ds0->GetNumberOfCells() == 1,
          "multiblock: partition 0 expected 1 cell, got " +
            std::to_string(ds0->GetNumberOfCells()));

    auto* valArr = ds0->GetPointData()->GetArray("value");
    Check(valArr != nullptr, "multiblock: partition 0 missing 'value' field");
    if (valArr)
    {
      Check(std::abs(valArr->GetComponent(0, 0) - 10.0) < 1e-6,
            "multiblock: partition 0 wrong value[0]");
      Check(std::abs(valArr->GetComponent(2, 0) - 30.0) < 1e-6,
            "multiblock: partition 0 wrong value[2]");
    }

    auto* cidArr = ds0->GetCellData()->GetArray("cell_id");
    Check(cidArr != nullptr, "multiblock: partition 0 missing 'cell_id' field");
    if (cidArr)
    {
      Check(std::abs(cidArr->GetComponent(0, 0) - 100.0) < 1e-6,
            "multiblock: partition 0 wrong cell_id[0]");
    }
  }

  // Check partition 1
  auto* ds1 = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(1));
  Check(ds1 != nullptr, "multiblock: partition 1 should be vtkUnstructuredGrid");
  if (ds1)
  {
    Check(ds1->GetNumberOfPoints() == 4,
          "multiblock: partition 1 expected 4 points, got " +
            std::to_string(ds1->GetNumberOfPoints()));
    Check(ds1->GetNumberOfCells() == 2,
          "multiblock: partition 1 expected 2 cells, got " +
            std::to_string(ds1->GetNumberOfCells()));

    auto* valArr = ds1->GetPointData()->GetArray("value");
    Check(valArr != nullptr, "multiblock: partition 1 missing 'value' field");
    if (valArr)
    {
      Check(std::abs(valArr->GetComponent(0, 0) - 40.0) < 1e-6,
            "multiblock: partition 1 wrong value[0]");
      Check(std::abs(valArr->GetComponent(3, 0) - 70.0) < 1e-6,
            "multiblock: partition 1 wrong value[3]");
    }

    auto* cidArr = ds1->GetCellData()->GetArray("cell_id");
    Check(cidArr != nullptr, "multiblock: partition 1 missing 'cell_id' field");
    if (cidArr)
    {
      Check(std::abs(cidArr->GetComponent(0, 0) - 200.0) < 1e-6,
            "multiblock: partition 1 wrong cell_id[0]");
      Check(std::abs(cidArr->GetComponent(1, 0) - 300.0) < 1e-6,
            "multiblock: partition 1 wrong cell_id[1]");
    }
  }

  RemoveBP(filename);
  std::cout << "TestMultiBlock passed" << std::endl;
}

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  (void)argc;
  (void)argv;

  TestUniform();
  TestRectilinear();
  TestUnstructuredSingleType();
  TestUnstructuredExplicit();
  TestAppendMode();
  TestMultiBlock();

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  if (RetVal == 0)
  {
    std::cout << "All VTK write tests passed." << std::endl;
  }
  return RetVal;
}
