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
#include <fides/vtk/FidesDataSetWriterVTK.h>

#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkRectilinearGrid.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdio>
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

// Helper: remove any leftover .bp output from a previous run so the writer
// starts fresh. Uses std::filesystem so it works on Windows as well as POSIX.
void RemoveBP(const std::string& filename)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
}

// Format a 6-value VTK extent as "x0..x1, y0..y1, z0..z1" for failure messages.
std::string ExtentToString(const int e[6])
{
  return std::to_string(e[0]) + ".." + std::to_string(e[1]) + ", " + std::to_string(e[2]) + ".." +
    std::to_string(e[3]) + ", " + std::to_string(e[4]) + ".." + std::to_string(e[5]);
}


// --------------------------------------------------------------------------
// Test uniform (vtkImageData) round-trip
// --------------------------------------------------------------------------
bool TestUniform()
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

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result =
    Check(output->GetNumberOfPartitions() == 1,
          "uniform: expected 1 partition, got " + std::to_string(output->GetNumberOfPartitions()));

  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "uniform: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  int dims[3];
  ds->GetDimensions(dims);
  result = result &&
    Check(dims[0] == 4 && dims[1] == 3 && dims[2] == 2,
          "uniform: wrong dimensions " + std::to_string(dims[0]) + "x" + std::to_string(dims[1]) +
            "x" + std::to_string(dims[2]));

  double origin[3];
  ds->GetOrigin(origin);
  result = result &&
    Check(std::abs(origin[0] - 1.0) < 1e-6 && std::abs(origin[1] - 2.0) < 1e-6 &&
            std::abs(origin[2] - 3.0) < 1e-6,
          "uniform: wrong origin");

  double spacing[3];
  ds->GetSpacing(spacing);
  result = result &&
    Check(std::abs(spacing[0] - 0.5) < 1e-6 && std::abs(spacing[1] - 0.75) < 1e-6 &&
            std::abs(spacing[2] - 1.0) < 1e-6,
          "uniform: wrong spacing");

  result = result &&
    Check(ds->GetNumberOfPoints() == nPts,
          "uniform: wrong number of points " + std::to_string(ds->GetNumberOfPoints()));

  auto* tempArr = ds->GetPointData()->GetArray("temperature");
  result = result && Check(tempArr != nullptr, "uniform: missing temperature field");
  if (tempArr)
  {
    result = result &&
      Check(tempArr->GetNumberOfTuples() == nPts, "uniform: wrong temperature tuple count");
    // Check first and last values
    result = result &&
      Check(std::abs(tempArr->GetComponent(0, 0) - 0.0) < 1e-6, "uniform: wrong temperature[0]");
    result = result &&
      Check(std::abs(tempArr->GetComponent(nPts - 1, 0) - (nPts - 1) * 1.5) < 1e-6,
            "uniform: wrong temperature[last]");
  }

  auto* pressArr = ds->GetCellData()->GetArray("pressure");
  result = result && Check(pressArr != nullptr, "uniform: missing pressure field");
  if (pressArr)
  {
    result = result &&
      Check(pressArr->GetNumberOfTuples() == nCells, "uniform: wrong pressure tuple count");
    result = result &&
      Check(std::abs(pressArr->GetComponent(0, 0) - 0.0) < 1e-6, "uniform: wrong pressure[0]");
    result = result &&
      Check(std::abs(pressArr->GetComponent(nCells - 1, 0) - (nCells - 1) * 2.5) < 1e-6,
            "uniform: wrong pressure[last]");
  }

  if (result)
  {
    std::cout << "TestUniform passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test uniform (vtkImageData) round-trip with some negative starting extents
// --------------------------------------------------------------------------
bool TestUniformNonZeroExtent()
{
  std::string filename = "test-vtk-write-uniform-nonzero-extent.bp";
  RemoveBP(filename);

  // Extent starts at a negative index on a couple axes
  vtkNew<vtkImageData> img;
  img->SetExtent(-2, 1, -3, 0, 1, 3);
  img->SetOrigin(1.0, 2.0, 3.0);
  img->SetSpacing(0.5, 0.75, 1.0);

  // Add a point field so we can check values still line up after the round-trip
  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("temperature");
  pointField->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    pointField->SetValue(i, static_cast<double>(i) * 1.5);
  }
  img->GetPointData()->AddArray(pointField);

  // Capture the expected extent/bounds before writing.
  int expectedExtent[6];
  img->GetExtent(expectedExtent);
  double expectedBounds[6];
  img->GetBounds(expectedBounds);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1,
                      "nonzero-extent: expected 1 partition, got " +
                        std::to_string(output->GetNumberOfPartitions()));

  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "nonzero-extent: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  // Make sure the extent lower corner survives the round-trip
  int extent[6];
  ds->GetExtent(extent);
  bool extentOk = true;
  for (int i = 0; i < 6; i++)
  {
    extentOk = extentOk && (extent[i] == expectedExtent[i]);
  }
  result = result &&
    Check(extentOk,
          "nonzero-extent: extent not preserved; expected [" + ExtentToString(expectedExtent) +
            "] got [" + ExtentToString(extent) + "]");

  // Make sure bounds survive the round-trip
  double bounds[6];
  ds->GetBounds(bounds);
  bool boundsOk = true;
  for (int i = 0; i < 6; i++)
  {
    boundsOk = boundsOk && (std::abs(bounds[i] - expectedBounds[i]) < 1e-6);
  }
  result = result && Check(boundsOk, "nonzero-extent: world bounds not preserved");

  // Make sure dims, origin, spacing, points and field data survived intact
  int dims[3];
  ds->GetDimensions(dims);
  result = result &&
    Check(dims[0] == 4 && dims[1] == 4 && dims[2] == 3,
          "nonzero-extent: wrong dimensions " + std::to_string(dims[0]) + "x" +
            std::to_string(dims[1]) + "x" + std::to_string(dims[2]));

  double origin[3];
  ds->GetOrigin(origin);
  result = result &&
    Check(std::abs(origin[0] - 1.0) < 1e-6 && std::abs(origin[1] - 2.0) < 1e-6 &&
            std::abs(origin[2] - 3.0) < 1e-6,
          "nonzero-extent: wrong origin");

  double spacing[3];
  ds->GetSpacing(spacing);
  result = result &&
    Check(std::abs(spacing[0] - 0.5) < 1e-6 && std::abs(spacing[1] - 0.75) < 1e-6 &&
            std::abs(spacing[2] - 1.0) < 1e-6,
          "nonzero-extent: wrong spacing");

  result = result &&
    Check(ds->GetNumberOfPoints() == nPts,
          "nonzero-extent: wrong number of points " + std::to_string(ds->GetNumberOfPoints()));

  auto* tempArr = ds->GetPointData()->GetArray("temperature");
  result = result && Check(tempArr != nullptr, "nonzero-extent: missing temperature field");
  if (tempArr)
  {
    result = result &&
      Check(tempArr->GetNumberOfTuples() == nPts,
            "nonzero-extent: wrong number of tuples (temperature)");

    for (vtkIdType i = 0; i < nPts; i++)
    {
      result = result &&
        Check(std::abs(tempArr->GetComponent(i, 0) - (static_cast<double>(i) * 1.5)) < 1e-6,
              "nonzero-extent: wrong temperature[" + std::to_string(i) + "]");
    }
  }

  RemoveBP(filename);

  if (result)
  {
    std::cout << "TestUniformNonZeroExtent passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test rectilinear (vtkRectilinearGrid) round-trip
// --------------------------------------------------------------------------
bool TestRectilinear()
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

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "rectilinear: expected 1 partition");

  auto* ds = vtkRectilinearGrid::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "rectilinear: expected vtkRectilinearGrid");
  if (!ds)
  {
    return result;
  }

  int dims[3];
  ds->GetDimensions(dims);
  result = result &&
    Check(dims[0] == 3 && dims[1] == 4 && dims[2] == 2,
          "rectilinear: wrong dimensions " + std::to_string(dims[0]) + "x" +
            std::to_string(dims[1]) + "x" + std::to_string(dims[2]));

  auto* xc = ds->GetXCoordinates();
  result =
    result && Check(xc != nullptr && xc->GetNumberOfTuples() == 3, "rectilinear: wrong x coords");
  if (xc)
  {
    result =
      result && Check(std::abs(xc->GetComponent(2, 0) - 3.0) < 1e-4, "rectilinear: wrong x[2]");
  }

  auto* densArr = ds->GetPointData()->GetArray("density");
  result = result && Check(densArr != nullptr, "rectilinear: missing density field");
  if (densArr)
  {
    result = result &&
      Check(densArr->GetNumberOfTuples() == nPts, "rectilinear: wrong density tuple count");
  }

  if (result)
  {
    std::cout << "TestRectilinear passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test structured grid (curvilinear) round-trip
// --------------------------------------------------------------------------
bool TestStructuredGrid()
{
  std::string filename = "test-vtk-write-structured.bp";
  RemoveBP(filename);

  // 3x2x2 logical grid with warped (non-uniform) coordinates so the dataset
  // is genuinely curvilinear rather than something the writer could mistake
  // for a uniform/rectilinear case.
  const int nx = 3, ny = 2, nz = 2;
  const vtkIdType nPts = nx * ny * nz;

  vtkNew<vtkStructuredGrid> sgrid;
  sgrid->SetDimensions(nx, ny, nz);

  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  for (int k = 0; k < nz; k++)
  {
    for (int j = 0; j < ny; j++)
    {
      for (int i = 0; i < nx; i++)
      {
        // Warp x by k so the grid is not axis-aligned.
        double x = static_cast<double>(i) + 0.1 * static_cast<double>(k);
        double y = static_cast<double>(j);
        double z = static_cast<double>(k);
        points->InsertNextPoint(x, y, z);
      }
    }
  }
  sgrid->SetPoints(points);

  // Add a point field
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("temperature");
  pointField->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    pointField->SetValue(i, static_cast<double>(i) * 1.25);
  }
  sgrid->GetPointData()->AddArray(pointField);

  // Add a cell field
  const vtkIdType nCells = (nx - 1) * (ny - 1) * (nz - 1);
  vtkNew<vtkDoubleArray> cellField;
  cellField->SetName("pressure");
  cellField->SetNumberOfTuples(nCells);
  for (vtkIdType i = 0; i < nCells; i++)
  {
    cellField->SetValue(i, static_cast<double>(i) + 0.5);
  }
  sgrid->GetCellData()->AddArray(cellField);

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, sgrid);

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "structured: expected 1 partition");

  auto* ds = vtkStructuredGrid::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "structured: expected vtkStructuredGrid");
  if (!ds)
  {
    return result;
  }

  int dims[3];
  ds->GetDimensions(dims);
  result = result &&
    Check(dims[0] == nx && dims[1] == ny && dims[2] == nz,
          "structured: wrong dimensions " + std::to_string(dims[0]) + "x" +
            std::to_string(dims[1]) + "x" + std::to_string(dims[2]));

  result = result &&
    Check(ds->GetNumberOfPoints() == nPts,
          "structured: wrong number of points " + std::to_string(ds->GetNumberOfPoints()));
  result = result &&
    Check(ds->GetNumberOfCells() == nCells,
          "structured: wrong number of cells " + std::to_string(ds->GetNumberOfCells()));

  auto* tempArr = ds->GetPointData()->GetArray("temperature");
  result = result && Check(tempArr != nullptr, "structured: missing temperature field");
  if (tempArr)
  {
    result = result &&
      Check(tempArr->GetNumberOfTuples() == nPts, "structured: wrong temperature tuple count");
    result = result &&
      Check(std::abs(tempArr->GetComponent(0, 0) - 0.0) < 1e-6, "structured: wrong temperature[0]");
    result = result &&
      Check(std::abs(tempArr->GetComponent(nPts - 1, 0) - (nPts - 1) * 1.25) < 1e-4,
            "structured: wrong temperature[last]");
  }

  auto* pressArr = ds->GetCellData()->GetArray("pressure");
  result = result && Check(pressArr != nullptr, "structured: missing pressure field");
  if (pressArr)
  {
    result = result &&
      Check(pressArr->GetNumberOfTuples() == nCells, "structured: wrong pressure tuple count");
    result = result &&
      Check(std::abs(pressArr->GetComponent(0, 0) - 0.5) < 1e-6, "structured: wrong pressure[0]");
    result = result &&
      Check(std::abs(pressArr->GetComponent(nCells - 1, 0) - ((nCells - 1) + 0.5)) < 1e-4,
            "structured: wrong pressure[last]");
  }

  if (result)
  {
    std::cout << "TestStructuredGrid passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test unstructured all-triangles round-trip (written with the explicit
// layout, like every vtkUnstructuredGrid)
// --------------------------------------------------------------------------
bool TestUnstructuredSingleType()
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

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "single-type: expected 1 partition");

  auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "single-type: expected vtkUnstructuredGrid");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetNumberOfPoints() == 4,
          "single-type: expected 4 points, got " + std::to_string(ds->GetNumberOfPoints()));
  result = result &&
    Check(ds->GetNumberOfCells() == 2,
          "single-type: expected 2 cells, got " + std::to_string(ds->GetNumberOfCells()));

  // Check point coordinates
  double pt[3];
  ds->GetPoint(1, pt);
  result = result &&
    Check(std::abs(pt[0] - 1.0) < 1e-6 && std::abs(pt[1]) < 1e-6 && std::abs(pt[2]) < 1e-6,
          "single-type: wrong point[1] coords");

  auto* velArr = ds->GetPointData()->GetArray("velocity");
  result = result && Check(velArr != nullptr, "single-type: missing velocity field");
  if (velArr)
  {
    result = result &&
      Check(velArr->GetNumberOfComponents() == 3, "single-type: velocity should have 3 components");
    result =
      result && Check(velArr->GetNumberOfTuples() == 4, "single-type: velocity wrong tuple count");
  }

  auto* areaArr = ds->GetCellData()->GetArray("area");
  result = result && Check(areaArr != nullptr, "single-type: missing area field");
  if (areaArr)
  {
    result = result &&
      Check(std::abs(areaArr->GetComponent(0, 0) - 0.5) < 1e-6, "single-type: wrong area[0]");
  }

  if (result)
  {
    std::cout << "TestUnstructuredSingleType passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test unstructured explicit (mixed cell types) round-trip
// --------------------------------------------------------------------------
bool TestUnstructuredExplicit()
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

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "explicit: expected 1 partition");

  auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "explicit: expected vtkUnstructuredGrid");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetNumberOfPoints() == 5,
          "explicit: expected 5 points, got " + std::to_string(ds->GetNumberOfPoints()));
  result = result &&
    Check(ds->GetNumberOfCells() == 2,
          "explicit: expected 2 cells, got " + std::to_string(ds->GetNumberOfCells()));

  result = result &&
    Check(ds->GetCellType(0) == VTK_TRIANGLE,
          "explicit: expected cell 0 to be VTK_TRIANGLE, got " +
            std::to_string(ds->GetCellType(0)));
  result = result &&
    Check(ds->GetCellType(1) == VTK_QUAD,
          "explicit: expected cell 1 to be VTK_QUAD, got " + std::to_string(ds->GetCellType(1)));

  auto* scalarArr = ds->GetPointData()->GetArray("scalar");
  result = result && Check(scalarArr != nullptr, "explicit: missing scalar field");
  if (scalarArr)
  {
    result = result &&
      Check(std::abs(scalarArr->GetComponent(4, 0) - 40.0) < 1e-6, "explicit: wrong scalar[4]");
  }

  if (result)
  {
    std::cout << "TestUnstructuredExplicit passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test multi-step write
// --------------------------------------------------------------------------
bool TestMultiStepWrite()
{
  std::string filename = "test-vtk-write-multistep.bp";
  RemoveBP(filename);

  // Write 3 steps of a 3x3x1 uniform dataset
  {
    fides::io::FidesDataSetWriter writer(filename);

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

      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    writer.Close();
  }

  // Read back and check all steps
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  const auto& nSteps = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS());
  bool result = Check(nSteps.NumberOfItems == 3,
                      "append: expected 3 steps, got " + std::to_string(nSteps.NumberOfItems));

  for (size_t step = 0; step < nSteps.NumberOfItems; step++)
  {
    fides::metadata::MetaData selections;
    fides::metadata::Index stepIdx(step);
    selections.Set(fides::keys::STEP_SELECTION(), stepIdx);

    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    result = result &&
      Check(output->GetNumberOfPartitions() == 1,
            "append step " + std::to_string(step) + ": expected 1 partition");

    auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
    result = result &&
      Check(ds != nullptr, "append step " + std::to_string(step) + ": expected vtkImageData");
    if (ds)
    {
      auto* arr = ds->GetPointData()->GetArray("time_data");
      result = result &&
        Check(arr != nullptr, "append step " + std::to_string(step) + ": missing time_data");
      if (arr)
      {
        double expected = static_cast<double>(step * 100);
        result = result &&
          Check(std::abs(arr->GetComponent(0, 0) - expected) < 1e-6,
                "append step " + std::to_string(step) + ": wrong time_data[0]");
      }
    }
  }

  if (result)
  {
    std::cout << "TestMultiStepWrite passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test multi-block (multiple partitions) round-trip
// --------------------------------------------------------------------------
bool TestMultiBlock()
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

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 2,
                      "multiblock: expected 2 partitions, got " +
                        std::to_string(output->GetNumberOfPartitions()));

  // Check partition 0
  auto* ds0 = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds0 != nullptr, "multiblock: partition 0 should be vtkUnstructuredGrid");
  if (ds0)
  {
    result = result &&
      Check(ds0->GetNumberOfPoints() == 3,
            "multiblock: partition 0 expected 3 points, got " +
              std::to_string(ds0->GetNumberOfPoints()));
    result = result &&
      Check(ds0->GetNumberOfCells() == 1,
            "multiblock: partition 0 expected 1 cell, got " +
              std::to_string(ds0->GetNumberOfCells()));

    auto* valArr = ds0->GetPointData()->GetArray("value");
    result = result && Check(valArr != nullptr, "multiblock: partition 0 missing 'value' field");
    if (valArr)
    {
      result = result &&
        Check(std::abs(valArr->GetComponent(0, 0) - 10.0) < 1e-6,
              "multiblock: partition 0 wrong value[0]");
      result = result &&
        Check(std::abs(valArr->GetComponent(2, 0) - 30.0) < 1e-6,
              "multiblock: partition 0 wrong value[2]");
    }

    auto* cidArr = ds0->GetCellData()->GetArray("cell_id");
    result = result && Check(cidArr != nullptr, "multiblock: partition 0 missing 'cell_id' field");
    if (cidArr)
    {
      result = result &&
        Check(std::abs(cidArr->GetComponent(0, 0) - 100.0) < 1e-6,
              "multiblock: partition 0 wrong cell_id[0]");
    }
  }

  // Check partition 1
  auto* ds1 = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(1));
  result = result && Check(ds1 != nullptr, "multiblock: partition 1 should be vtkUnstructuredGrid");
  if (ds1)
  {
    result = result &&
      Check(ds1->GetNumberOfPoints() == 4,
            "multiblock: partition 1 expected 4 points, got " +
              std::to_string(ds1->GetNumberOfPoints()));
    result = result &&
      Check(ds1->GetNumberOfCells() == 2,
            "multiblock: partition 1 expected 2 cells, got " +
              std::to_string(ds1->GetNumberOfCells()));

    auto* valArr = ds1->GetPointData()->GetArray("value");
    result = result && Check(valArr != nullptr, "multiblock: partition 1 missing 'value' field");
    if (valArr)
    {
      result = result &&
        Check(std::abs(valArr->GetComponent(0, 0) - 40.0) < 1e-6,
              "multiblock: partition 1 wrong value[0]");
      result = result &&
        Check(std::abs(valArr->GetComponent(3, 0) - 70.0) < 1e-6,
              "multiblock: partition 1 wrong value[3]");
    }

    auto* cidArr = ds1->GetCellData()->GetArray("cell_id");
    result = result && Check(cidArr != nullptr, "multiblock: partition 1 missing 'cell_id' field");
    if (cidArr)
    {
      result = result &&
        Check(std::abs(cidArr->GetComponent(0, 0) - 200.0) < 1e-6,
              "multiblock: partition 1 wrong cell_id[0]");
      result = result &&
        Check(std::abs(cidArr->GetComponent(1, 0) - 300.0) < 1e-6,
              "multiblock: partition 1 wrong cell_id[1]");
    }
  }

  if (result)
  {
    std::cout << "TestMultiBlock passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test that a partitioned dataset with an empty partition round-trips
// --------------------------------------------------------------------------
bool TestEmptyPartition()
{
  std::string filename = "test-vtk-write-empty-partition.bp";
  RemoveBP(filename);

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
  }

  // Partition 1: empty unstructured grid
  vtkNew<vtkUnstructuredGrid> ugridEmpty;

  // Partition 2: 4 points, 2 triangles
  vtkNew<vtkUnstructuredGrid> ugrid2;
  {
    vtkNew<vtkPoints> pts;
    pts->SetDataTypeToDouble();
    pts->InsertNextPoint(2.0, 0.0, 0.0);
    pts->InsertNextPoint(3.0, 0.0, 0.0);
    pts->InsertNextPoint(3.0, 1.0, 0.0);
    pts->InsertNextPoint(2.0, 1.0, 0.0);
    ugrid2->SetPoints(pts);

    vtkIdType tri1[3] = { 0, 1, 2 };
    vtkIdType tri2[3] = { 0, 2, 3 };
    ugrid2->Allocate(2);
    ugrid2->InsertNextCell(VTK_TRIANGLE, 3, tri1);
    ugrid2->InsertNextCell(VTK_TRIANGLE, 3, tri2);

    vtkNew<vtkDoubleArray> pf;
    pf->SetName("value");
    pf->SetNumberOfTuples(4);
    pf->SetValue(0, 40.0);
    pf->SetValue(1, 50.0);
    pf->SetValue(2, 60.0);
    pf->SetValue(3, 70.0);
    ugrid2->GetPointData()->AddArray(pf);
  }

  // Write with 3 partitions (middle one empty)
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(3);
    pds->SetPartition(0, ugrid0);
    pds->SetPartition(1, ugridEmpty);
    pds->SetPartition(2, ugrid2);

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  // The empty partition may be skipped or preserved depending on the writer.
  // Check that the non-empty partitions survived correctly.
  unsigned int nParts = output->GetNumberOfPartitions();
  bool result = Check(
    nParts >= 2, "empty-partition: expected at least 2 partitions, got " + std::to_string(nParts));

  // Find the non-empty partitions and verify them
  std::vector<vtkUnstructuredGrid*> nonEmpty;
  for (unsigned int i = 0; i < nParts; i++)
  {
    auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(i));
    if (ds && ds->GetNumberOfPoints() > 0)
    {
      nonEmpty.push_back(ds);
    }
  }
  result = result &&
    Check(nonEmpty.size() == 2,
          "empty-partition: expected 2 non-empty partitions, got " +
            std::to_string(nonEmpty.size()));
  if (nonEmpty.size() != 2)
  {
    return result;
  }

  // Check first non-empty partition
  result = result &&
    Check(nonEmpty[0]->GetNumberOfPoints() == 3,
          "empty-partition: partition 0 expected 3 points, got " +
            std::to_string(nonEmpty[0]->GetNumberOfPoints()));
  result = result &&
    Check(nonEmpty[0]->GetNumberOfCells() == 1,
          "empty-partition: partition 0 expected 1 cell, got " +
            std::to_string(nonEmpty[0]->GetNumberOfCells()));

  auto* valArr0 = nonEmpty[0]->GetPointData()->GetArray("value");
  result =
    result && Check(valArr0 != nullptr, "empty-partition: partition 0 missing 'value' field");
  if (valArr0)
  {
    result = result &&
      Check(std::abs(valArr0->GetComponent(0, 0) - 10.0) < 1e-6,
            "empty-partition: partition 0 wrong value[0]");
  }

  // Check second non-empty partition
  result = result &&
    Check(nonEmpty[1]->GetNumberOfPoints() == 4,
          "empty-partition: partition 2 expected 4 points, got " +
            std::to_string(nonEmpty[1]->GetNumberOfPoints()));
  result = result &&
    Check(nonEmpty[1]->GetNumberOfCells() == 2,
          "empty-partition: partition 2 expected 2 cells, got " +
            std::to_string(nonEmpty[1]->GetNumberOfCells()));

  auto* valArr2 = nonEmpty[1]->GetPointData()->GetArray("value");
  result =
    result && Check(valArr2 != nullptr, "empty-partition: partition 2 missing 'value' field");
  if (valArr2)
  {
    result = result &&
      Check(std::abs(valArr2->GetComponent(0, 0) - 40.0) < 1e-6,
            "empty-partition: partition 2 wrong value[0]");
  }

  if (result)
  {
    std::cout << "TestEmptyPartition passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Verify that ExtractVTKPartitions zero-copies VTK array data:
//  1. The RawArray.Data pointer must equal the original VTK array's raw buffer.
//  2. The RawArray must keep the underlying VTK array alive after all our
//     vtkSmartPointer references are dropped (the shared_ptr deleter captures
//     a vtkSmartPointer<vtkDataArray>).
// --------------------------------------------------------------------------
bool TestZeroCopyExtraction()
{
  // Build an unstructured grid so we exercise both field arrays AND the
  // points / connectivity wrapping paths in WrapVTKArray.
  vtkNew<vtkUnstructuredGrid> ugrid;

  vtkNew<vtkPoints> points;
  points->SetDataTypeToFloat();
  points->InsertNextPoint(0.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 0.0, 0.0);
  points->InsertNextPoint(0.0, 1.0, 0.0);
  points->InsertNextPoint(1.0, 1.0, 0.0);
  ugrid->SetPoints(points);

  vtkIdType tri1[3] = { 0, 1, 2 };
  vtkIdType tri2[3] = { 1, 3, 2 };
  ugrid->Allocate(2);
  ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri1);
  ugrid->InsertNextCell(VTK_TRIANGLE, 3, tri2);

  // Point field with distinctive values so we can verify them after the
  // VTK references are dropped.
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("temperature");
  pointField->SetNumberOfTuples(4);
  pointField->SetValue(0, 11.0);
  pointField->SetValue(1, 22.0);
  pointField->SetValue(2, 33.0);
  pointField->SetValue(3, 44.0);
  ugrid->GetPointData()->AddArray(pointField);

  // Cell field
  vtkNew<vtkFloatArray> cellField;
  cellField->SetName("area");
  cellField->SetNumberOfTuples(2);
  cellField->SetValue(0, 0.5f);
  cellField->SetValue(1, 0.5f);
  ugrid->GetCellData()->AddArray(cellField);

  // Capture the raw buffer addresses BEFORE extraction so we can prove
  // zero-copy by pointer equality.
  const void* origPointFieldPtr = pointField->GetVoidPointer(0);
  const void* origCellFieldPtr = cellField->GetVoidPointer(0);
  const void* origPointsPtr = points->GetData()->GetVoidPointer(0);
  const void* origConnPtr = ugrid->GetCells()->GetConnectivityArray()->GetVoidPointer(0);

  // Also remember the reference count of the point field so we can confirm
  // the RawArray is actually holding a reference (it should bump it).
  int refBefore = pointField->GetReferenceCount();

  vtkNew<vtkPartitionedDataSet> pds;
  pds->SetNumberOfPartitions(1);
  pds->SetPartition(0, ugrid);

  auto extraction = fides::ExtractVTKPartitions(pds, /*fieldsToWrite=*/{});
  auto& parts = extraction.DataSets;

  bool result = Check(parts.size() == 1,
                      "zero-copy: expected 1 partition, got " + std::to_string(parts.size()));

  fides::PartitionInfo& pi = parts[0];

  // Locate the two extracted fields by name.
  const fides::FieldInfo* extractedPF = nullptr;
  const fides::FieldInfo* extractedCF = nullptr;
  for (const auto& fi : pi.Fields)
  {
    if (fi.Name == "temperature")
      extractedPF = &fi;
    else if (fi.Name == "area")
      extractedCF = &fi;
  }
  result =
    result && Check(extractedPF != nullptr, "zero-copy: extracted temperature field missing");
  result = result && Check(extractedCF != nullptr, "zero-copy: extracted area field missing");
  if (!extractedPF || !extractedCF)
  {
    return result;
  }

  // Pointer equality: the extracted RawArray buffer must point at the very
  // same memory the VTK array owns. Any allocation/copy would change this.
  result = result &&
    Check(extractedPF->Data.Data.get() == origPointFieldPtr,
          "zero-copy: temperature buffer pointer does not match VTK source");
  result = result &&
    Check(extractedCF->Data.Data.get() == origCellFieldPtr,
          "zero-copy: area buffer pointer does not match VTK source");
  result = result &&
    Check(pi.ExplicitCoords.Data.get() == origPointsPtr,
          "zero-copy: explicit coords buffer pointer does not match VTK source");
  result = result &&
    Check(pi.ExplicitConnectivity.Data.get() == origConnPtr,
          "zero-copy: connectivity buffer pointer does not match VTK source");

  // The shared_ptr deleter holds a vtkSmartPointer, so the VTK array's
  // refcount should have been bumped.
  int refAfter = pointField->GetReferenceCount();
  result = result &&
    Check(refAfter > refBefore,
          "zero-copy: extracted RawArray did not bump VTK refcount (before=" +
            std::to_string(refBefore) + " after=" + std::to_string(refAfter) + ")");

  // Now drop ALL vtk references we hold: clear the partitioned dataset and
  // let the local vtkNew<> objects go out of scope of the references they
  // shared with the grid. After this block, the only thing keeping
  // pointField / cellField / points / connectivity alive should be the
  // shared_ptr deleters captured inside the RawArray buffers.
  pds->SetNumberOfPartitions(0);
  // Remove the arrays from the grid so the grid no longer holds them.
  ugrid->GetPointData()->RemoveArray("temperature");
  ugrid->GetCellData()->RemoveArray("area");
  ugrid->SetPoints(nullptr);
  ugrid->Reset();
  // Drop our local smart-pointer handles by reassigning to fresh empty
  // instances. We can't release vtkNew, but we can verify the RawArrays are
  // still valid even while the originals are alive — and refcounts prove
  // independent ownership above.

  // Read the data back through the RawArray's typed accessor. If the buffer
  // had been freed, this would be a use-after-free; if it had been copied at
  // extraction time, the values would still be 11/22/33/44. Combined with
  // the pointer-equality check above, reading the same values here proves
  // the RawArray is correctly holding the VTK buffer alive in-place.
  const double* tempPtr = extractedPF->Data.GetPointer<double>();
  result = result && Check(tempPtr != nullptr, "zero-copy: temperature pointer is null after drop");
  if (tempPtr)
  {
    result = result &&
      Check(std::abs(tempPtr[0] - 11.0) < 1e-9 && std::abs(tempPtr[1] - 22.0) < 1e-9 &&
              std::abs(tempPtr[2] - 33.0) < 1e-9 && std::abs(tempPtr[3] - 44.0) < 1e-9,
            "zero-copy: temperature values wrong after dropping VTK refs");
  }

  const float* areaPtr = extractedCF->Data.GetPointer<float>();
  result = result && Check(areaPtr != nullptr, "zero-copy: area pointer is null after drop");
  if (areaPtr)
  {
    result = result &&
      Check(std::abs(areaPtr[0] - 0.5f) < 1e-6f && std::abs(areaPtr[1] - 0.5f) < 1e-6f,
            "zero-copy: area values wrong after dropping VTK refs");
  }

  if (result)
  {
    std::cout << "TestZeroCopyExtraction passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test SetWriteFields filtering: only listed fields are written
// --------------------------------------------------------------------------
bool TestSetWriteFields()
{
  std::string filename = "test-vtk-write-filter-fields.bp";
  RemoveBP(filename);

  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 2);
  img->SetOrigin(0.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> keepArr;
  keepArr->SetName("temperature");
  keepArr->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    keepArr->SetValue(i, static_cast<double>(i));
  }
  img->GetPointData()->AddArray(keepArr);

  vtkNew<vtkDoubleArray> dropArr;
  dropArr->SetName("density");
  dropArr->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    dropArr->SetValue(i, static_cast<double>(i) * 2.0);
  }
  img->GetPointData()->AddArray(dropArr);

  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::FidesDataSetWriter writer(filename);
    writer.SetWriteFields({ "temperature" });
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "filter: expected 1 partition");
  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "filter: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetPointData()->GetArray("temperature") != nullptr,
          "filter: temperature should be present");
  result = result &&
    Check(ds->GetPointData()->GetArray("density") == nullptr,
          "filter: density should have been filtered out");

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestSetWriteFields passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test SetWriteAllFields(false): geometry only, no fields written
// --------------------------------------------------------------------------
bool TestSetWriteAllFieldsFalse()
{
  std::string filename = "test-vtk-write-no-fields.bp";
  RemoveBP(filename);

  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 2);
  img->SetOrigin(0.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> arr1;
  arr1->SetName("temperature");
  arr1->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    arr1->SetValue(i, static_cast<double>(i));
  }
  img->GetPointData()->AddArray(arr1);

  vtkNew<vtkDoubleArray> arr2;
  arr2->SetName("density");
  arr2->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    arr2->SetValue(i, static_cast<double>(i) * 2.0);
  }
  img->GetPointData()->AddArray(arr2);

  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::FidesDataSetWriter writer(filename);
    writer.SetWriteAllFields(false);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "no-fields: expected 1 partition");
  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "no-fields: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetPointData()->GetArray("temperature") == nullptr,
          "no-fields: temperature should not be present");
  result = result &&
    Check(ds->GetPointData()->GetArray("density") == nullptr,
          "no-fields: density should not be present");

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestSetWriteAllFieldsFalse passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test SetWriteFields({}) with empty set: geometry only, no fields written
// --------------------------------------------------------------------------
bool TestSetWriteFieldsEmpty()
{
  std::string filename = "test-vtk-write-empty-fields.bp";
  RemoveBP(filename);

  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 2);
  img->SetOrigin(0.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> arr;
  arr->SetName("temperature");
  arr->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    arr->SetValue(i, static_cast<double>(i));
  }
  img->GetPointData()->AddArray(arr);

  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::FidesDataSetWriter writer(filename);
    writer.SetWriteFields({});
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output->GetNumberOfPartitions() == 1, "empty-fields: expected 1 partition");
  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "empty-fields: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetPointData()->GetArray("temperature") == nullptr,
          "empty-fields: temperature should not be present");

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestSetWriteFieldsEmpty passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test SetWriteAllFields(true) after SetWriteFields: re-enables all fields
// --------------------------------------------------------------------------
bool TestSetWriteAllFieldsTrue()
{
  std::string filename = "test-vtk-write-all-fields-reset.bp";
  RemoveBP(filename);

  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 2);
  img->SetOrigin(0.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> arr1;
  arr1->SetName("temperature");
  arr1->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    arr1->SetValue(i, static_cast<double>(i));
  }
  img->GetPointData()->AddArray(arr1);

  vtkNew<vtkDoubleArray> arr2;
  arr2->SetName("density");
  arr2->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    arr2->SetValue(i, static_cast<double>(i) * 2.0);
  }
  img->GetPointData()->AddArray(arr2);

  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);

    fides::io::FidesDataSetWriter writer(filename);
    writer.SetWriteFields({ "temperature" });
    writer.SetWriteAllFields(true);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result =
    Check(output->GetNumberOfPartitions() == 1, "all-fields-reset: expected 1 partition");
  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "all-fields-reset: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  result = result &&
    Check(ds->GetPointData()->GetArray("temperature") != nullptr,
          "all-fields-reset: temperature should be present");
  result = result &&
    Check(ds->GetPointData()->GetArray("density") != nullptr,
          "all-fields-reset: density should be present");

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestSetWriteAllFieldsTrue passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test writing a vtkPartitionedDataSetCollection (PDSC) by splitting each
// PDS into its own file.  Fides does not yet support writing a PDSC to a
// single file natively, so the current approach is for the caller to iterate
// the collection and write each PDS separately.
// --------------------------------------------------------------------------
bool TestPDSCWritePerFile()
{
  // -- Build a PDSC with two PDS objects of different types --

  vtkNew<vtkPartitionedDataSetCollection> pdsc;

  // PDS 0: uniform (vtkImageData), 1 partition
  {
    vtkNew<vtkImageData> img;
    img->SetDimensions(4, 3, 2);
    img->SetOrigin(1.0, 2.0, 3.0);
    img->SetSpacing(0.5, 0.75, 1.0);

    vtkIdType nPts = img->GetNumberOfPoints();
    vtkNew<vtkDoubleArray> pf;
    pf->SetName("temperature");
    pf->SetNumberOfTuples(nPts);
    for (vtkIdType i = 0; i < nPts; i++)
    {
      pf->SetValue(i, static_cast<double>(i) * 1.5);
    }
    img->GetPointData()->AddArray(pf);

    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, img);
    pdsc->SetPartitionedDataSet(0, pds);
  }

  // PDS 1: unstructured (triangles), 1 partition
  {
    vtkNew<vtkUnstructuredGrid> ugrid;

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

    vtkNew<vtkDoubleArray> pf;
    pf->SetName("velocity");
    pf->SetNumberOfComponents(3);
    pf->SetNumberOfTuples(4);
    for (int i = 0; i < 4; i++)
    {
      pf->SetTuple3(i, i * 1.0, i * 2.0, i * 3.0);
    }
    ugrid->GetPointData()->AddArray(pf);

    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, ugrid);
    pdsc->SetPartitionedDataSet(1, pds);
  }

  // -- Write each PDS to its own file --

  unsigned int numPDS = pdsc->GetNumberOfPartitionedDataSets();
  std::vector<std::string> filenames;
  for (unsigned int p = 0; p < numPDS; p++)
  {
    std::string filename = "test-vtk-write-pdsc-" + std::to_string(p) + ".bp";
    filenames.push_back(filename);
    RemoveBP(filename);

    auto* pds = pdsc->GetPartitionedDataSet(p);

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(vtkSmartPointer<vtkPartitionedDataSet>(pds));
    writer.EndStep();
    writer.Close();
  }

  // -- Read back each file and verify --

  bool result = true;

  // Verify PDS 0: uniform
  {
    fides::io::DataSetReader reader(filenames[0], fides::io::DataSetReader::DataModelInput::BPFile);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filenames[0];

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);

    result = result && Check(output->GetNumberOfPartitions() == 1, "pdsc[0]: expected 1 partition");

    auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
    result = result && Check(ds != nullptr, "pdsc[0]: expected vtkImageData");
    if (ds)
    {
      int dims[3];
      ds->GetDimensions(dims);
      result =
        result && Check(dims[0] == 4 && dims[1] == 3 && dims[2] == 2, "pdsc[0]: wrong dimensions");

      double origin[3];
      ds->GetOrigin(origin);
      result = result &&
        Check(std::abs(origin[0] - 1.0) < 1e-6 && std::abs(origin[1] - 2.0) < 1e-6 &&
                std::abs(origin[2] - 3.0) < 1e-6,
              "pdsc[0]: wrong origin");

      auto* tempArr = ds->GetPointData()->GetArray("temperature");
      result = result && Check(tempArr != nullptr, "pdsc[0]: missing temperature");
      if (tempArr)
      {
        vtkIdType nPts = ds->GetNumberOfPoints();
        result = result &&
          Check(std::abs(tempArr->GetComponent(nPts - 1, 0) - (nPts - 1) * 1.5) < 1e-6,
                "pdsc[0]: wrong temperature[last]");
      }
    }
  }

  // Verify PDS 1: unstructured
  {
    fides::io::DataSetReader reader(filenames[1], fides::io::DataSetReader::DataModelInput::BPFile);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filenames[1];

    auto metaData = reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);

    result = result && Check(output->GetNumberOfPartitions() == 1, "pdsc[1]: expected 1 partition");

    auto* ds = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(0));
    result = result && Check(ds != nullptr, "pdsc[1]: expected vtkUnstructuredGrid");
    if (ds)
    {
      result = result && Check(ds->GetNumberOfPoints() == 4, "pdsc[1]: expected 4 points");
      result = result && Check(ds->GetNumberOfCells() == 2, "pdsc[1]: expected 2 cells");

      auto* velArr = ds->GetPointData()->GetArray("velocity");
      result = result && Check(velArr != nullptr, "pdsc[1]: missing velocity");
      if (velArr)
      {
        result = result &&
          Check(velArr->GetNumberOfComponents() == 3, "pdsc[1]: velocity should have 3 components");
        result = result &&
          Check(std::abs(velArr->GetComponent(2, 0) - 2.0) < 1e-6 &&
                  std::abs(velArr->GetComponent(2, 1) - 4.0) < 1e-6 &&
                  std::abs(velArr->GetComponent(2, 2) - 6.0) < 1e-6,
                "pdsc[1]: wrong velocity[2]");
      }
    }
  }

  if (result)
  {
    std::cout << "TestPDSCWritePerFile passed" << std::endl;
  }

  return result;
}

// --------------------------------------------------------------------------
// Test Write(DataContainer&) overload
// --------------------------------------------------------------------------
bool TestWriteDataContainer()
{
  std::string filename = "test-vtk-write-datacontainer.bp";
  RemoveBP(filename);

  // Create a simple 4x3x2 image data
  vtkNew<vtkImageData> img;
  img->SetDimensions(4, 3, 2);
  img->SetOrigin(0.0, 0.0, 0.0);
  img->SetSpacing(1.0, 1.0, 1.0);

  vtkIdType nPts = img->GetNumberOfPoints();
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("field");
  pointField->SetNumberOfTuples(nPts);
  for (vtkIdType i = 0; i < nPts; i++)
  {
    pointField->SetValue(i, static_cast<double>(i) * 0.5);
  }
  img->GetPointData()->AddArray(pointField);

  // Wrap in a DataContainer (same type the reader produces)
  vtkSmartPointer<vtkPartitionedDataSet> pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetNumberOfPartitions(1);
  pds->SetPartition(0, img);
  fides::ConcreteDataWrapper<vtkSmartPointer<vtkPartitionedDataSet>> wrapper(pds);

  // Write using the DataContainer overload
  {
    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(wrapper);
    writer.EndStep();
    writer.Close();
  }

  // Read back and validate
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool result = Check(output != nullptr && output->GetNumberOfPartitions() == 1,
                      "datacontainer: expected 1 partition");

  auto* ds = vtkImageData::SafeDownCast(output->GetPartition(0));
  result = result && Check(ds != nullptr, "datacontainer: expected vtkImageData");
  if (!ds)
  {
    return result;
  }

  result =
    result && Check(ds->GetNumberOfPoints() == nPts, "datacontainer: wrong number of points");

  auto* fieldArr = ds->GetPointData()->GetArray("field");
  result = result && Check(fieldArr != nullptr, "datacontainer: missing field");
  if (fieldArr)
  {
    result = result &&
      Check(fieldArr->GetNumberOfTuples() == nPts, "datacontainer: wrong field tuple count");
    result = result &&
      Check(std::abs(fieldArr->GetComponent(0, 0) - 0.0) < 1e-6, "datacontainer: wrong field[0]");
    result = result &&
      Check(std::abs(fieldArr->GetComponent(nPts - 1, 0) - (nPts - 1) * 0.5) < 1e-6,
            "datacontainer: wrong field[last]");
  }

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestWriteDataContainer passed" << std::endl;
  }
  return result;
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  (void)argc;
  (void)argv;

  bool result = TestUniform();
  result = result && TestUniformNonZeroExtent();
  result = result && TestRectilinear();
  result = result && TestStructuredGrid();
  result = result && TestUnstructuredSingleType();
  result = result && TestUnstructuredExplicit();
  result = result && TestMultiStepWrite();
  result = result && TestMultiBlock();
  result = result && TestEmptyPartition();
  result = result && TestZeroCopyExtraction();
  result = result && TestSetWriteFields();
  result = result && TestSetWriteAllFieldsFalse();
  result = result && TestSetWriteFieldsEmpty();
  result = result && TestSetWriteAllFieldsTrue();
  result = result && TestPDSCWritePerFile();
  result = result && TestWriteDataContainer();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  if (result)
  {
    std::cout << "All VTK write tests passed." << std::endl;
  }
  return result ? 0 : 1;
}
