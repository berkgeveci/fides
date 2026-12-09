//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/viskores/FidesDataSetWriterViskores.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleSOA.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/DataSetBuilderExplicit.h>
#include <viskores/cont/DataSetBuilderRectilinear.h>
#include <viskores/cont/DataSetBuilderUniform.h>
#include <viskores/cont/PartitionedDataSet.h>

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
#include <vector>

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

// Helper: read a scalar viskores::FloatDefault array from a field as a flat
// vector for value comparisons.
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
// Test uniform round-trip
// --------------------------------------------------------------------------
bool TestUniform()
{
  std::string filename = "test-viskores-write-uniform.bp";
  RemoveBP(filename);

  // Build a 4x3x2 uniform dataset
  viskores::Id3 dims(4, 3, 2);
  viskores::Vec3f origin(1.0f, 2.0f, 3.0f);
  viskores::Vec3f spacing(0.5f, 0.75f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  size_t nCells = static_cast<size_t>(ds.GetNumberOfCells());

  std::vector<viskores::FloatDefault> pointVals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    pointVals[i] = static_cast<viskores::FloatDefault>(i) * 1.5f;
  }
  ds.AddPointField("temperature", pointVals);

  std::vector<viskores::FloatDefault> cellVals(nCells);
  for (size_t i = 0; i < nCells; i++)
  {
    cellVals[i] = static_cast<viskores::FloatDefault>(i) * 2.5f;
  }
  ds.AddCellField("pressure", cellVals);

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result =
    Check(output.GetNumberOfPartitions() == 1,
          "uniform: expected 1 partition, got " + std::to_string(output.GetNumberOfPartitions()));
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(static_cast<size_t>(outDs.GetNumberOfPoints()) == nPts,
          "uniform: wrong number of points " + std::to_string(outDs.GetNumberOfPoints()));

  // Verify it's structured
  using Structured3D = viskores::cont::CellSetStructured<3>;
  result = result &&
    Check(outDs.GetCellSet().IsType<Structured3D>(), "uniform: expected CellSetStructured<3>");
  if (outDs.GetCellSet().IsType<Structured3D>())
  {
    auto cs = outDs.GetCellSet().AsCellSet<Structured3D>();
    auto pdims = cs.GetPointDimensions();
    result = result &&
      Check(pdims[0] == 4 && pdims[1] == 3 && pdims[2] == 2,
            "uniform: wrong dims " + std::to_string(pdims[0]) + "x" + std::to_string(pdims[1]) +
              "x" + std::to_string(pdims[2]));
  }

  using UniformCoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  auto coordsHandle = outDs.GetCoordinateSystem().GetData();
  result = result &&
    Check(coordsHandle.IsType<UniformCoordType>(),
          "uniform: expected ArrayHandleUniformPointCoordinates");
  if (coordsHandle.IsType<UniformCoordType>())
  {
    auto uc = coordsHandle.AsArrayHandle<UniformCoordType>();
    auto portal = uc.ReadPortal();
    auto outOrigin = portal.GetOrigin();
    auto outSpacing = portal.GetSpacing();
    result = result &&
      Check(std::abs(outOrigin[0] - 1.0) < 1e-5 && std::abs(outOrigin[1] - 2.0) < 1e-5 &&
              std::abs(outOrigin[2] - 3.0) < 1e-5,
            "uniform: wrong origin");
    result = result &&
      Check(std::abs(outSpacing[0] - 0.5) < 1e-5 && std::abs(outSpacing[1] - 0.75) < 1e-5 &&
              std::abs(outSpacing[2] - 1.0) < 1e-5,
            "uniform: wrong spacing");
  }

  result =
    result && Check(outDs.HasPointField("temperature"), "uniform: missing temperature field");
  if (outDs.HasPointField("temperature"))
  {
    auto vals = ReadScalarField(outDs, "temperature");
    result = result && Check(vals.size() == nPts, "uniform: wrong temperature size");
    if (vals.size() == nPts)
    {
      result = result && Check(std::abs(vals[0] - 0.0) < 1e-5, "uniform: wrong temperature[0]");
      result = result &&
        Check(std::abs(vals[nPts - 1] - (nPts - 1) * 1.5f) < 1e-3,
              "uniform: wrong temperature[last]");
    }
  }

  result = result && Check(outDs.HasCellField("pressure"), "uniform: missing pressure field");
  if (outDs.HasCellField("pressure"))
  {
    auto vals = ReadScalarField(outDs, "pressure");
    result = result && Check(vals.size() == nCells, "uniform: wrong pressure size");
    if (vals.size() == nCells)
    {
      result = result && Check(std::abs(vals[0] - 0.0) < 1e-5, "uniform: wrong pressure[0]");
      result = result &&
        Check(std::abs(vals[nCells - 1] - (nCells - 1) * 2.5f) < 1e-3,
              "uniform: wrong pressure[last]");
    }
  }

  if (result)
  {
    std::cout << "TestUniform passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test rectilinear round-trip
// --------------------------------------------------------------------------
bool TestRectilinear()
{
  std::string filename = "test-viskores-write-rectilinear.bp";
  RemoveBP(filename);

  std::vector<viskores::FloatDefault> xc = { 0.0f, 1.0f, 3.0f };
  std::vector<viskores::FloatDefault> yc = { 0.0f, 0.5f, 1.5f, 3.0f };
  std::vector<viskores::FloatDefault> zc = { 0.0f, 2.0f };

  auto ds = viskores::cont::DataSetBuilderRectilinear::Create(xc, yc, zc);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> field(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    field[i] = static_cast<viskores::FloatDefault>(i) * 0.1f;
  }
  ds.AddPointField("density", field);

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "rectilinear: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(static_cast<size_t>(outDs.GetNumberOfPoints()) == nPts,
          "rectilinear: wrong number of points");

  using RectCoordType = viskores::cont::ArrayHandleCartesianProduct<
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>,
    viskores::cont::ArrayHandle<viskores::FloatDefault>>;
  auto coordsHandle = outDs.GetCoordinateSystem().GetData();
  result = result &&
    Check(coordsHandle.IsType<RectCoordType>(),
          "rectilinear: expected ArrayHandleCartesianProduct");
  if (coordsHandle.IsType<RectCoordType>())
  {
    auto rc = coordsHandle.AsArrayHandle<RectCoordType>();
    auto xPortal = rc.GetFirstArray().ReadPortal();
    result = result && Check(xPortal.GetNumberOfValues() == 3, "rectilinear: wrong x size");
    if (xPortal.GetNumberOfValues() == 3)
    {
      result = result && Check(std::abs(xPortal.Get(2) - 3.0) < 1e-5, "rectilinear: wrong x[2]");
    }
  }

  result = result && Check(outDs.HasPointField("density"), "rectilinear: missing density field");
  if (outDs.HasPointField("density"))
  {
    auto vals = ReadScalarField(outDs, "density");
    result = result && Check(vals.size() == nPts, "rectilinear: wrong density size");
  }

  if (result)
  {
    std::cout << "TestRectilinear passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test structured grid (curvilinear) round-trip: CellSetStructured combined
// with explicit point coordinates. Viskores has no dedicated builder for
// this, so the dataset is assembled manually.
// --------------------------------------------------------------------------
bool TestStructuredGrid()
{
  bool result = true;
  std::string filename = "test-viskores-write-structured.bp";
  RemoveBP(filename);

  // 3x2x2 logical grid with warped (non-uniform) coordinates so the dataset
  // is genuinely curvilinear rather than something the writer could mistake
  // for a uniform/rectilinear case.
  const viskores::Id nx = 3, ny = 2, nz = 2;
  const viskores::Id nPts = nx * ny * nz;

  std::vector<viskores::Vec3f> coordsVec;
  coordsVec.reserve(static_cast<size_t>(nPts));
  for (viskores::Id k = 0; k < nz; k++)
  {
    for (viskores::Id j = 0; j < ny; j++)
    {
      for (viskores::Id i = 0; i < nx; i++)
      {
        // Warp x by k so the grid is not axis-aligned.
        viskores::FloatDefault x =
          static_cast<viskores::FloatDefault>(i) + 0.1f * static_cast<viskores::FloatDefault>(k);
        viskores::FloatDefault y = static_cast<viskores::FloatDefault>(j);
        viskores::FloatDefault z = static_cast<viskores::FloatDefault>(k);
        coordsVec.push_back({ x, y, z });
      }
    }
  }
  auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);

  viskores::cont::DataSet ds;
  viskores::cont::CellSetStructured<3> cellSet;
  cellSet.SetPointDimensions(viskores::Id3(nx, ny, nz));
  ds.SetCellSet(cellSet);
  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", coordsArr));

  std::vector<viskores::FloatDefault> pointVals(static_cast<size_t>(nPts));
  for (size_t i = 0; i < pointVals.size(); i++)
  {
    pointVals[i] = static_cast<viskores::FloatDefault>(i) * 1.25f;
  }
  ds.AddPointField("temperature", pointVals);

  const size_t nCells = static_cast<size_t>((nx - 1) * (ny - 1) * (nz - 1));
  std::vector<viskores::FloatDefault> cellVals(nCells);
  for (size_t i = 0; i < nCells; i++)
  {
    cellVals[i] = static_cast<viskores::FloatDefault>(i) + 0.5f;
  }
  ds.AddCellField("pressure", cellVals);

  // Sanity-check the extraction path produces the expected combo before
  // round-tripping through ADIOS2.
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);
    auto parts = fides::ExtractViskoresPartitions(pds, /*fieldsToWrite=*/{});
    result = result && Check(parts.size() == 1, "structured: expected 1 extracted partition");
    if (parts.size() == 1)
    {
      result = result &&
        Check(parts[0].Cells == fides::PartitionInfo::CellType::Structured,
              "structured: expected CellType::Structured");
      result = result &&
        Check(parts[0].Coordinates == fides::PartitionInfo::CoordType::Explicit,
              "structured: expected CoordType::Explicit");
      result = result &&
        Check(parts[0].Dims[0] == static_cast<size_t>(nx) &&
                parts[0].Dims[1] == static_cast<size_t>(ny) &&
                parts[0].Dims[2] == static_cast<size_t>(nz),
              "structured: wrong extracted dims");
    }
  }

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  result = result && Check(output.GetNumberOfPartitions() == 1, "structured: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(static_cast<size_t>(outDs.GetNumberOfPoints()) == static_cast<size_t>(nPts),
          "structured: wrong number of points " + std::to_string(outDs.GetNumberOfPoints()));
  result = result &&
    Check(static_cast<size_t>(outDs.GetNumberOfCells()) == nCells,
          "structured: wrong number of cells " + std::to_string(outDs.GetNumberOfCells()));

  using Structured3D = viskores::cont::CellSetStructured<3>;
  result = result &&
    Check(outDs.GetCellSet().IsType<Structured3D>(),
          "structured: expected CellSetStructured<3> after round-trip");
  if (outDs.GetCellSet().IsType<Structured3D>())
  {
    auto cs = outDs.GetCellSet().AsCellSet<Structured3D>();
    auto pdims = cs.GetPointDimensions();
    result = result &&
      Check(pdims[0] == nx && pdims[1] == ny && pdims[2] == nz,
            "structured: wrong dims " + std::to_string(pdims[0]) + "x" + std::to_string(pdims[1]) +
              "x" + std::to_string(pdims[2]));
  }

  result =
    result && Check(outDs.HasPointField("temperature"), "structured: missing temperature field");
  if (outDs.HasPointField("temperature"))
  {
    auto vals = ReadScalarField(outDs, "temperature");
    result = result &&
      Check(vals.size() == static_cast<size_t>(nPts), "structured: wrong temperature size");
    if (vals.size() == static_cast<size_t>(nPts))
    {
      result =
        result && Check(std::abs(vals[0] - 0.0f) < 1e-5f, "structured: wrong temperature[0]");
      result = result &&
        Check(std::abs(vals[nPts - 1] - (nPts - 1) * 1.25f) < 1e-3f,
              "structured: wrong temperature[last]");
    }
  }

  result = result && Check(outDs.HasCellField("pressure"), "structured: missing pressure field");
  if (outDs.HasCellField("pressure"))
  {
    auto vals = ReadScalarField(outDs, "pressure");
    result = result && Check(vals.size() == nCells, "structured: wrong pressure size");
    if (vals.size() == nCells)
    {
      result = result && Check(std::abs(vals[0] - 0.5f) < 1e-5f, "structured: wrong pressure[0]");
      result = result &&
        Check(std::abs(vals[nCells - 1] - ((nCells - 1) + 0.5f)) < 1e-3f,
              "structured: wrong pressure[last]");
    }
  }

  if (result)
  {
    std::cout << "TestStructuredGrid passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test unstructured single-type (all triangles) round-trip
// --------------------------------------------------------------------------
bool TestUnstructuredSingleType()
{
  std::string filename = "test-viskores-write-single.bp";
  RemoveBP(filename);

  // 4 points, 2 triangles
  std::vector<viskores::Vec3f> coordsVec = {
    { 0.0f, 0.0f, 0.0f }, { 1.0f, 0.0f, 0.0f }, { 1.0f, 1.0f, 0.0f }, { 0.0f, 1.0f, 0.0f }
  };
  auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
  std::vector<viskores::Id> connectivity = { 0, 1, 2, 0, 2, 3 };
  auto connArr = viskores::cont::make_ArrayHandle(connectivity, viskores::CopyFlag::On);
  viskores::CellShapeTagTriangle shapeTag;
  auto ds = viskores::cont::DataSetBuilderExplicit::Create(coordsArr, shapeTag, 3, connArr);

  std::vector<viskores::FloatDefault> pf = { 11.0f, 22.0f, 33.0f, 44.0f };
  ds.AddPointField("scalar", pf);

  std::vector<viskores::FloatDefault> cf = { 0.5f, 0.5f };
  ds.AddCellField("area", cf);

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "single-type: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(outDs.GetNumberOfPoints() == 4,
          "single-type: expected 4 points, got " + std::to_string(outDs.GetNumberOfPoints()));
  result = result &&
    Check(outDs.GetNumberOfCells() == 2,
          "single-type: expected 2 cells, got " + std::to_string(outDs.GetNumberOfCells()));

  // The cell set should be SingleType after the round-trip
  using SingleType = viskores::cont::CellSetSingleType<>;
  result = result &&
    Check(outDs.GetCellSet().IsType<SingleType>() ||
            outDs.GetCellSet().IsType<viskores::cont::CellSetExplicit<>>(),
          "single-type: expected SingleType or Explicit cell set");

  result = result && Check(outDs.HasPointField("scalar"), "single-type: missing scalar field");
  if (outDs.HasPointField("scalar"))
  {
    auto vals = ReadScalarField(outDs, "scalar");
    result = result && Check(vals.size() == 4, "single-type: wrong scalar size");
    if (vals.size() == 4)
    {
      result = result && Check(std::abs(vals[0] - 11.0) < 1e-5, "single-type: wrong scalar[0]");
      result = result && Check(std::abs(vals[3] - 44.0) < 1e-5, "single-type: wrong scalar[3]");
    }
  }

  result = result && Check(outDs.HasCellField("area"), "single-type: missing area field");
  if (outDs.HasCellField("area"))
  {
    auto vals = ReadScalarField(outDs, "area");
    result = result && Check(vals.size() == 2, "single-type: wrong area size");
    if (vals.size() == 2)
    {
      result = result && Check(std::abs(vals[0] - 0.5) < 1e-5, "single-type: wrong area[0]");
    }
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
  std::string filename = "test-viskores-write-explicit.bp";
  RemoveBP(filename);

  // 5 points, 1 triangle + 1 quad
  std::vector<viskores::Vec3f> coords = { { 0.0f, 0.0f, 0.0f },
                                          { 1.0f, 0.0f, 0.0f },
                                          { 0.5f, 1.0f, 0.0f },
                                          { 2.0f, 0.0f, 0.0f },
                                          { 2.0f, 1.0f, 0.0f } };
  std::vector<viskores::UInt8> shapes = { viskores::CELL_SHAPE_TRIANGLE,
                                          viskores::CELL_SHAPE_QUAD };
  std::vector<viskores::IdComponent> numIndices = { 3, 4 };
  std::vector<viskores::Id> connectivity = { 0, 1, 2, 1, 3, 4, 2 };

  auto ds =
    viskores::cont::DataSetBuilderExplicit::Create(coords, shapes, numIndices, connectivity);

  std::vector<viskores::FloatDefault> pf(5);
  for (int i = 0; i < 5; i++)
  {
    pf[i] = static_cast<viskores::FloatDefault>(i * 10);
  }
  ds.AddPointField("scalar", pf);

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "explicit: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(outDs.GetNumberOfPoints() == 5,
          "explicit: expected 5 points, got " + std::to_string(outDs.GetNumberOfPoints()));
  result = result &&
    Check(outDs.GetNumberOfCells() == 2,
          "explicit: expected 2 cells, got " + std::to_string(outDs.GetNumberOfCells()));

  result = result && Check(outDs.HasPointField("scalar"), "explicit: missing scalar field");
  if (outDs.HasPointField("scalar"))
  {
    auto vals = ReadScalarField(outDs, "scalar");
    result = result && Check(vals.size() == 5, "explicit: wrong scalar size");
    if (vals.size() == 5)
    {
      result = result && Check(std::abs(vals[4] - 40.0) < 1e-5, "explicit: wrong scalar[4]");
    }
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
  bool result = true;
  std::string filename = "test-viskores-write-multistep.bp";
  RemoveBP(filename);

  // Write 3 steps of a 3x3x1 uniform dataset
  {
    fides::io::FidesDataSetWriter writer(filename);

    for (int step = 0; step < 3; step++)
    {
      viskores::Id3 dims(3, 3, 1);
      viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
      viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
      auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

      size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
      std::vector<viskores::FloatDefault> field(nPts);
      for (size_t i = 0; i < nPts; i++)
      {
        field[i] = static_cast<viskores::FloatDefault>(step * 100 + static_cast<int>(i));
      }
      ds.AddPointField("time_data", field);

      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(ds);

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
  result = result &&
    Check(nSteps.NumberOfItems == 3,
          "multistep: expected 3 steps, got " + std::to_string(nSteps.NumberOfItems));

  for (size_t step = 0; step < nSteps.NumberOfItems; step++)
  {
    fides::metadata::MetaData selections;
    fides::metadata::Index stepIdx(step);
    selections.Set(fides::keys::STEP_SELECTION(), stepIdx);

    auto container = reader.ReadDataSet(paths, selections);
    auto output = fides::GetAsViskoresPDS(*container);
    result = result &&
      Check(output.GetNumberOfPartitions() == 1,
            "multistep step " + std::to_string(step) + ": expected 1 partition");
    if (output.GetNumberOfPartitions() != 1)
    {
      continue;
    }

    const auto& outDs = output.GetPartition(0);
    result = result &&
      Check(outDs.HasPointField("time_data"),
            "multistep step " + std::to_string(step) + ": missing time_data");
    if (outDs.HasPointField("time_data"))
    {
      auto vals = ReadScalarField(outDs, "time_data");
      auto expected = static_cast<viskores::FloatDefault>(step * 100);
      result = result &&
        Check(!vals.empty() && std::abs(vals[0] - expected) < 1e-5,
              "multistep step " + std::to_string(step) + ": wrong time_data[0]");
    }
  }

  if (result)
  {
    std::cout << "TestMultiStepWrite passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test partitioned dataset round-trip
// --------------------------------------------------------------------------
bool TestPartitionedDataSet()
{
  std::string filename = "test-viskores-write-multiblock.bp";
  RemoveBP(filename);

  // Partition 0: 3 points, 1 triangle
  viskores::cont::DataSet ds0;
  {
    std::vector<viskores::Vec3f> coordsVec = { { 0.0f, 0.0f, 0.0f },
                                               { 1.0f, 0.0f, 0.0f },
                                               { 0.5f, 1.0f, 0.0f } };
    auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
    std::vector<viskores::Id> conn = { 0, 1, 2 };
    auto connArr = viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On);
    ds0 = viskores::cont::DataSetBuilderExplicit::Create(
      coordsArr, viskores::CellShapeTagTriangle{}, 3, connArr);

    std::vector<viskores::FloatDefault> pf = { 10.0f, 20.0f, 30.0f };
    ds0.AddPointField("value", pf);

    std::vector<viskores::FloatDefault> cf = { 100.0f };
    ds0.AddCellField("cell_id", cf);
  }

  // Partition 1: 4 points, 2 triangles
  viskores::cont::DataSet ds1;
  {
    std::vector<viskores::Vec3f> coordsVec = {
      { 2.0f, 0.0f, 0.0f }, { 3.0f, 0.0f, 0.0f }, { 3.0f, 1.0f, 0.0f }, { 2.0f, 1.0f, 0.0f }
    };
    auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
    std::vector<viskores::Id> conn = { 0, 1, 2, 0, 2, 3 };
    auto connArr = viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On);
    ds1 = viskores::cont::DataSetBuilderExplicit::Create(
      coordsArr, viskores::CellShapeTagTriangle{}, 3, connArr);

    std::vector<viskores::FloatDefault> pf = { 40.0f, 50.0f, 60.0f, 70.0f };
    ds1.AddPointField("value", pf);

    std::vector<viskores::FloatDefault> cf = { 200.0f, 300.0f };
    ds1.AddCellField("cell_id", cf);
  }

  // Write with 2 partitions
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds0);
    pds.AppendPartition(ds1);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 2,
                      "multiblock: expected 2 partitions, got " +
                        std::to_string(output.GetNumberOfPartitions()));
  if (output.GetNumberOfPartitions() != 2)
  {
    return result;
  }

  // Partition 0
  {
    const auto& outDs = output.GetPartition(0);
    result = result &&
      Check(outDs.GetNumberOfPoints() == 3,
            "multiblock: partition 0 expected 3 points, got " +
              std::to_string(outDs.GetNumberOfPoints()));
    result =
      result && Check(outDs.GetNumberOfCells() == 1, "multiblock: partition 0 expected 1 cell");

    if (outDs.HasPointField("value"))
    {
      auto vals = ReadScalarField(outDs, "value");
      result = result &&
        Check(vals.size() == 3 && std::abs(vals[0] - 10.0) < 1e-5 &&
                std::abs(vals[2] - 30.0) < 1e-5,
              "multiblock: partition 0 wrong 'value' contents");
    }
    else
    {
      result = result && Check(false, "multiblock: partition 0 missing 'value' field");
    }

    if (outDs.HasCellField("cell_id"))
    {
      auto vals = ReadScalarField(outDs, "cell_id");
      result = result &&
        Check(vals.size() == 1 && std::abs(vals[0] - 100.0) < 1e-5,
              "multiblock: partition 0 wrong 'cell_id' contents");
    }
    else
    {
      result = result && Check(false, "multiblock: partition 0 missing 'cell_id' field");
    }
  }

  // Partition 1
  {
    const auto& outDs = output.GetPartition(1);
    result = result &&
      Check(outDs.GetNumberOfPoints() == 4,
            "multiblock: partition 1 expected 4 points, got " +
              std::to_string(outDs.GetNumberOfPoints()));
    result =
      result && Check(outDs.GetNumberOfCells() == 2, "multiblock: partition 1 expected 2 cells");

    if (outDs.HasPointField("value"))
    {
      auto vals = ReadScalarField(outDs, "value");
      result = result &&
        Check(vals.size() == 4 && std::abs(vals[0] - 40.0) < 1e-5 &&
                std::abs(vals[3] - 70.0) < 1e-5,
              "multiblock: partition 1 wrong 'value' contents");
    }

    if (outDs.HasCellField("cell_id"))
    {
      auto vals = ReadScalarField(outDs, "cell_id");
      result = result &&
        Check(vals.size() == 2 && std::abs(vals[0] - 200.0) < 1e-5 &&
                std::abs(vals[1] - 300.0) < 1e-5,
              "multiblock: partition 1 wrong 'cell_id' contents");
    }
  }

  if (result)
  {
    std::cout << "TestPartitionedDataSet passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test that a partitioned dataset with an empty partition round-trips
// --------------------------------------------------------------------------
bool TestEmptyPartition()
{
  bool result = true;
  std::string filename = "test-viskores-write-empty-partition.bp";
  RemoveBP(filename);

  // Partition 0: 3 points, 1 triangle
  viskores::cont::DataSet ds0;
  {
    std::vector<viskores::Vec3f> coordsVec = { { 0.0f, 0.0f, 0.0f },
                                               { 1.0f, 0.0f, 0.0f },
                                               { 0.5f, 1.0f, 0.0f } };
    auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
    std::vector<viskores::Id> conn = { 0, 1, 2 };
    auto connArr = viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On);
    ds0 = viskores::cont::DataSetBuilderExplicit::Create(
      coordsArr, viskores::CellShapeTagTriangle{}, 3, connArr);

    std::vector<viskores::FloatDefault> pf = { 10.0f, 20.0f, 30.0f };
    ds0.AddPointField("value", pf);
  }

  // Partition 1: empty dataset
  viskores::cont::DataSet dsEmpty;

  // Partition 2: 4 points, 2 triangles
  viskores::cont::DataSet ds2;
  {
    std::vector<viskores::Vec3f> coordsVec = {
      { 2.0f, 0.0f, 0.0f }, { 3.0f, 0.0f, 0.0f }, { 3.0f, 1.0f, 0.0f }, { 2.0f, 1.0f, 0.0f }
    };
    auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
    std::vector<viskores::Id> conn = { 0, 1, 2, 0, 2, 3 };
    auto connArr = viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On);
    ds2 = viskores::cont::DataSetBuilderExplicit::Create(
      coordsArr, viskores::CellShapeTagTriangle{}, 3, connArr);

    std::vector<viskores::FloatDefault> pf = { 40.0f, 50.0f, 60.0f, 70.0f };
    ds2.AddPointField("value", pf);
  }

  // Write with 3 partitions (middle one empty)
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds0);
    pds.AppendPartition(dsEmpty);
    pds.AppendPartition(ds2);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  // The empty partition may be skipped or preserved depending on the writer.
  // Check that the non-empty partitions survived correctly.
  viskores::Id nParts = output.GetNumberOfPartitions();
  result = result &&
    Check(nParts >= 2,
          "empty-partition: expected at least 2 partitions, got " + std::to_string(nParts));

  // Find the non-empty partitions and verify them
  std::vector<viskores::Id> nonEmptyIdx;
  for (viskores::Id i = 0; i < nParts; i++)
  {
    const auto& ds = output.GetPartition(i);
    if (ds.GetNumberOfPoints() > 0)
    {
      nonEmptyIdx.push_back(i);
    }
  }
  result = result &&
    Check(nonEmptyIdx.size() == 2,
          "empty-partition: expected 2 non-empty partitions, got " +
            std::to_string(nonEmptyIdx.size()));
  if (nonEmptyIdx.size() != 2)
  {
    return result;
  }

  // Check first non-empty partition
  {
    const auto& outDs = output.GetPartition(nonEmptyIdx[0]);
    result = result &&
      Check(outDs.GetNumberOfPoints() == 3,
            "empty-partition: partition 0 expected 3 points, got " +
              std::to_string(outDs.GetNumberOfPoints()));
    result = result &&
      Check(outDs.GetNumberOfCells() == 1, "empty-partition: partition 0 expected 1 cell");

    if (outDs.HasPointField("value"))
    {
      auto vals = ReadScalarField(outDs, "value");
      result = result &&
        Check(vals.size() == 3 && std::abs(vals[0] - 10.0f) < 1e-5f,
              "empty-partition: partition 0 wrong 'value' contents");
    }
    else
    {
      result = result && Check(false, "empty-partition: partition 0 missing 'value' field");
    }
  }

  // Check second non-empty partition
  {
    const auto& outDs = output.GetPartition(nonEmptyIdx[1]);
    result = result &&
      Check(outDs.GetNumberOfPoints() == 4,
            "empty-partition: partition 2 expected 4 points, got " +
              std::to_string(outDs.GetNumberOfPoints()));
    result = result &&
      Check(outDs.GetNumberOfCells() == 2, "empty-partition: partition 2 expected 2 cells");

    if (outDs.HasPointField("value"))
    {
      auto vals = ReadScalarField(outDs, "value");
      result = result &&
        Check(vals.size() == 4 && std::abs(vals[0] - 40.0f) < 1e-5f,
              "empty-partition: partition 2 wrong 'value' contents");
    }
    else
    {
      result = result && Check(false, "empty-partition: partition 2 missing 'value' field");
    }
  }

  if (result)
  {
    std::cout << "TestEmptyPartition passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Verify that ExtractViskoresPartitions zero-copies field data:
// after the source vectors are dropped, the values still read back
// correctly through the RawArray, because the shared_ptr deleter holds
// a copy of the underlying ArrayHandleBasic<T> alive.
// --------------------------------------------------------------------------
bool TestZeroCopyExtraction()
{
  // Build a small uniform dataset with a distinctive scalar field.
  viskores::Id3 dims(3, 2, 1);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  // Use an ArrayHandle (not a std::vector) so we can compare its
  // GetReadPointer() against the extracted RawArray buffer.
  std::vector<viskores::FloatDefault> srcVals = { 1.5f, 2.5f, 3.5f, 4.5f, 5.5f, 6.5f };
  auto srcHandle = viskores::cont::make_ArrayHandle(srcVals, viskores::CopyFlag::On);
  ds.AddPointField("temperature", srcHandle);

  // Capture the source pointer for the comparison after extraction.
  viskores::cont::ArrayHandleBasic<viskores::FloatDefault> srcBasic(srcHandle);
  const viskores::FloatDefault* origPtr = srcBasic.GetReadPointer();

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  std::vector<fides::PartitionInfo> parts =
    fides::ExtractViskoresPartitions(pds, /*fieldsToWrite=*/{});

  bool result = Check(parts.size() == 1,
                      "zero-copy: expected 1 partition, got " + std::to_string(parts.size()));
  if (parts.size() != 1)
  {
    return result;
  }

  const fides::FieldInfo* extracted = nullptr;
  for (const auto& fi : parts[0].Fields)
  {
    if (fi.Name == "temperature")
    {
      extracted = &fi;
      break;
    }
  }
  result = result && Check(extracted != nullptr, "zero-copy: extracted temperature field missing");
  if (!extracted)
  {
    return result;
  }

  // The RawArray buffer should point at the same memory the source
  // ArrayHandle owns (zero-copy through the shared_ptr deleter).
  result = result &&
    Check(extracted->Data.Data.get() == origPtr,
          "zero-copy: temperature buffer pointer does not match Viskores source");

  // Drop our local references; the RawArray must keep the buffer alive.
  pds = viskores::cont::PartitionedDataSet();
  ds = viskores::cont::DataSet();
  srcHandle = viskores::cont::ArrayHandle<viskores::FloatDefault>();
  srcBasic = viskores::cont::ArrayHandleBasic<viskores::FloatDefault>();
  srcVals.clear();
  srcVals.shrink_to_fit();

  const viskores::FloatDefault* tempPtr = extracted->Data.GetPointer<viskores::FloatDefault>();
  result = result && Check(tempPtr != nullptr, "zero-copy: temperature pointer is null after drop");
  if (tempPtr)
  {
    bool ok = std::abs(tempPtr[0] - 1.5f) < 1e-6f && std::abs(tempPtr[1] - 2.5f) < 1e-6f &&
      std::abs(tempPtr[2] - 3.5f) < 1e-6f && std::abs(tempPtr[3] - 4.5f) < 1e-6f &&
      std::abs(tempPtr[4] - 5.5f) < 1e-6f && std::abs(tempPtr[5] - 6.5f) < 1e-6f;
    result =
      result && Check(ok, "zero-copy: temperature values wrong after dropping Viskores refs");
  }

  if (result)
  {
    std::cout << "TestZeroCopyExtraction passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Verify RawArray lifetime after the source ArrayHandles / vectors are
// dropped: the values must still read back correctly through the RawArray,
// proving the shared_ptr deleter in WrapBasicArray keeps the underlying
// buffer alive. Asserts pointer-stability for the connectivity path (a
// direct WrapBasicArray call, always zero-copy) and exercises the scalar
// ArrayHandleBasic fast path in WrapFlatArray for the field. Note: this
// test does NOT exercise the WrapFlatArray fallback path (ArrayCopy for
// non-basic storage like SOA / multi-component handles).
// --------------------------------------------------------------------------
bool TestExtractionLifetime()
{
  // Build a small triangle mesh so we exercise both field extraction and
  // connectivity wrapping.
  std::vector<viskores::Vec3f> coordsVec = {
    { 0.0f, 0.0f, 0.0f }, { 1.0f, 0.0f, 0.0f }, { 0.0f, 1.0f, 0.0f }, { 1.0f, 1.0f, 0.0f }
  };
  auto coordsArr = viskores::cont::make_ArrayHandle(coordsVec, viskores::CopyFlag::On);
  std::vector<viskores::Id> connVec = { 0, 1, 2, 1, 3, 2 };
  auto connArr = viskores::cont::make_ArrayHandle(connVec, viskores::CopyFlag::On);
  auto ds = viskores::cont::DataSetBuilderExplicit::Create(
    coordsArr, viskores::CellShapeTagTriangle{}, 3, connArr);

  std::vector<viskores::FloatDefault> srcVals = { 11.0f, 22.0f, 33.0f, 44.0f };
  ds.AddPointField("temperature", srcVals);

  // Capture the connectivity source pointer BEFORE extraction so we can
  // verify pointer equality for the zero-copy connectivity path.
  viskores::cont::ArrayHandleBasic<viskores::Id> connBasic(connArr);
  const viskores::Id* origConnPtr = connBasic.GetReadPointer();

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  std::vector<fides::PartitionInfo> parts =
    fides::ExtractViskoresPartitions(pds, /*fieldsToWrite=*/{});

  bool result =
    Check(parts.size() == 1, "lifetime: expected 1 partition, got " + std::to_string(parts.size()));
  if (parts.size() != 1)
  {
    return result;
  }

  // Connectivity is a direct WrapBasicArray call, so it must be zero-copy.
  result = result &&
    Check(parts[0].SingleTypeConnectivity.Data.get() == origConnPtr,
          "lifetime: connectivity buffer pointer does not match Viskores source");

  const fides::FieldInfo* extracted = nullptr;
  for (const auto& fi : parts[0].Fields)
  {
    if (fi.Name == "temperature")
    {
      extracted = &fi;
      break;
    }
  }
  result = result && Check(extracted != nullptr, "lifetime: extracted temperature field missing");
  if (!extracted)
  {
    return result;
  }

  // Drop our local references. The RawArrays must keep their underlying
  // buffers alive via the shared_ptr deleters in WrapBasicArray.
  pds = viskores::cont::PartitionedDataSet();
  ds = viskores::cont::DataSet();
  coordsArr = viskores::cont::ArrayHandle<viskores::Vec3f>();
  connArr = viskores::cont::ArrayHandle<viskores::Id>();
  connBasic = viskores::cont::ArrayHandleBasic<viskores::Id>();
  coordsVec.clear();
  coordsVec.shrink_to_fit();
  connVec.clear();
  connVec.shrink_to_fit();
  srcVals.clear();
  srcVals.shrink_to_fit();

  // Field values should still be readable.
  const viskores::FloatDefault* tempPtr = extracted->Data.GetPointer<viskores::FloatDefault>();
  result = result && Check(tempPtr != nullptr, "lifetime: temperature pointer is null after drop");
  if (tempPtr)
  {
    bool ok = std::abs(tempPtr[0] - 11.0f) < 1e-5f && std::abs(tempPtr[1] - 22.0f) < 1e-5f &&
      std::abs(tempPtr[2] - 33.0f) < 1e-5f && std::abs(tempPtr[3] - 44.0f) < 1e-5f;
    result = result && Check(ok, "lifetime: temperature values wrong after dropping Viskores refs");
  }

  // Connectivity values should still be readable through the zero-copy path.
  const viskores::Id* connPtr = parts[0].SingleTypeConnectivity.GetPointer<viskores::Id>();
  result = result && Check(connPtr != nullptr, "lifetime: connectivity pointer is null after drop");
  if (connPtr)
  {
    bool ok = connPtr[0] == 0 && connPtr[1] == 1 && connPtr[2] == 2 && connPtr[3] == 1 &&
      connPtr[4] == 3 && connPtr[5] == 2;
    result =
      result && Check(ok, "lifetime: connectivity values wrong after dropping Viskores refs");
  }

  if (result)
  {
    std::cout << "TestExtractionLifetime passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Exercise the WrapFlatArray fallback path: an ArrayHandleSOA<Vec3f> field
// is not layout-compatible with the AOS Vec<T,3> fast path, so extraction
// must go through ExtractArrayFromComponents + ArrayCopy. The result is
// not pointer-stable, but values must read back correctly and survive the
// source ArrayHandle being dropped (the copy is owned by the RawArray).
// --------------------------------------------------------------------------
bool TestWrapFlatArrayFallback()
{
  viskores::Id3 dims(2, 2, 1);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  // Build an SOA Vec3f point field with 4 points. SOA stores the X, Y, Z
  // components in three separate buffers, so it cannot be wrapped as a flat
  // T[N*3] without copying.
  std::vector<viskores::FloatDefault> xs = { 1.0f, 2.0f, 3.0f, 4.0f };
  std::vector<viskores::FloatDefault> ys = { 10.0f, 20.0f, 30.0f, 40.0f };
  std::vector<viskores::FloatDefault> zs = { 100.0f, 200.0f, 300.0f, 400.0f };
  auto xH = viskores::cont::make_ArrayHandle(xs, viskores::CopyFlag::On);
  auto yH = viskores::cont::make_ArrayHandle(ys, viskores::CopyFlag::On);
  auto zH = viskores::cont::make_ArrayHandle(zs, viskores::CopyFlag::On);
  auto soaHandle = viskores::cont::make_ArrayHandleSOA<viskores::Vec3f>({ xH, yH, zH });
  ds.AddPointField("velocity", soaHandle);

  // Capture the X-component source pointer so we can prove the extracted
  // buffer is *not* aliasing the SOA storage (i.e. the fallback ran).
  viskores::cont::ArrayHandleBasic<viskores::FloatDefault> xBasic(xH);
  const viskores::FloatDefault* origXPtr = xBasic.GetReadPointer();

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  std::vector<fides::PartitionInfo> parts =
    fides::ExtractViskoresPartitions(pds, /*fieldsToWrite=*/{});

  bool result =
    Check(parts.size() == 1, "fallback: expected 1 partition, got " + std::to_string(parts.size()));
  if (parts.size() != 1)
  {
    return result;
  }

  const fides::FieldInfo* extracted = nullptr;
  for (const auto& fi : parts[0].Fields)
  {
    if (fi.Name == "velocity")
    {
      extracted = &fi;
      break;
    }
  }
  result = result && Check(extracted != nullptr, "fallback: extracted velocity field missing");
  if (!extracted)
  {
    return result;
  }

  // Fallback path must NOT be pointer-stable: the RawArray buffer is the
  // ArrayCopy output, not the SOA component buffer.
  result = result &&
    Check(extracted->Data.Data.get() != origXPtr,
          "fallback: extracted buffer unexpectedly aliases SOA X component");

  // Drop our local references; the RawArray owns the materialized copy.
  pds = viskores::cont::PartitionedDataSet();
  ds = viskores::cont::DataSet();
  soaHandle = viskores::cont::ArrayHandleSOA<viskores::Vec3f>();
  xH = viskores::cont::ArrayHandle<viskores::FloatDefault>();
  yH = viskores::cont::ArrayHandle<viskores::FloatDefault>();
  zH = viskores::cont::ArrayHandle<viskores::FloatDefault>();
  xBasic = viskores::cont::ArrayHandleBasic<viskores::FloatDefault>();
  xs.clear();
  xs.shrink_to_fit();
  ys.clear();
  ys.shrink_to_fit();
  zs.clear();
  zs.shrink_to_fit();

  // The fallback must produce the same AOS-interleaved layout as the fast
  // paths so on-disk output is consistent across source storage layouts:
  // [x0,y0,z0, x1,y1,z1, x2,y2,z2, x3,y3,z3].
  const viskores::FloatDefault* vPtr = extracted->Data.GetPointer<viskores::FloatDefault>();
  result = result && Check(vPtr != nullptr, "fallback: velocity pointer is null after drop");
  if (vPtr)
  {
    const viskores::FloatDefault expected[12] = {
      1.0f, 10.0f, 100.0f, 2.0f, 20.0f, 200.0f, 3.0f, 30.0f, 300.0f, 4.0f, 40.0f, 400.0f,
    };
    bool ok = true;
    for (int i = 0; i < 12; ++i)
    {
      if (std::abs(vPtr[i] - expected[i]) > 1e-5f)
      {
        ok = false;
        break;
      }
    }
    result = result && Check(ok, "fallback: velocity values wrong after dropping Viskores refs");
  }

  if (result)
  {
    std::cout << "TestWrapFlatArrayFallback passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test SetWriteFields filtering: only listed fields are written
// --------------------------------------------------------------------------
bool TestSetWriteFields()
{
  std::string filename = "test-viskores-write-filter-fields.bp";
  RemoveBP(filename);

  viskores::Id3 dims(3, 3, 2);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> keepVals(nPts);
  std::vector<viskores::FloatDefault> dropVals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    keepVals[i] = static_cast<viskores::FloatDefault>(i);
    dropVals[i] = static_cast<viskores::FloatDefault>(i) * 2.0f;
  }
  ds.AddPointField("temperature", keepVals);
  ds.AddPointField("density", dropVals);

  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "filter: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result =
    result && Check(outDs.HasPointField("temperature"), "filter: temperature should be present");
  result = result &&
    Check(!outDs.HasPointField("density"), "filter: density should have been filtered out");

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
  std::string filename = "test-viskores-write-no-fields.bp";
  RemoveBP(filename);

  viskores::Id3 dims(3, 3, 2);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> vals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    vals[i] = static_cast<viskores::FloatDefault>(i);
  }
  ds.AddPointField("temperature", vals);
  ds.AddPointField("density", vals);

  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "no-fields: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(!outDs.HasPointField("temperature"), "no-fields: temperature should not be present");
  result =
    result && Check(!outDs.HasPointField("density"), "no-fields: density should not be present");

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
  std::string filename = "test-viskores-write-empty-fields.bp";
  RemoveBP(filename);

  viskores::Id3 dims(3, 3, 2);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> vals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    vals[i] = static_cast<viskores::FloatDefault>(i);
  }
  ds.AddPointField("temperature", vals);

  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1, "empty-fields: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(!outDs.HasPointField("temperature"), "empty-fields: temperature should not be present");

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
  std::string filename = "test-viskores-write-all-fields-reset.bp";
  RemoveBP(filename);

  viskores::Id3 dims(3, 3, 2);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> vals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    vals[i] = static_cast<viskores::FloatDefault>(i);
  }
  ds.AddPointField("temperature", vals);
  ds.AddPointField("density", vals);

  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result =
    Check(output.GetNumberOfPartitions() == 1, "all-fields-reset: expected 1 partition");
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(outDs.HasPointField("temperature"), "all-fields-reset: temperature should be present");
  result =
    result && Check(outDs.HasPointField("density"), "all-fields-reset: density should be present");

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestSetWriteAllFieldsTrue passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Test Write(DataContainer&) overload
// --------------------------------------------------------------------------
bool TestWriteDataContainer()
{
  std::string filename = "test-viskores-write-datacontainer.bp";
  RemoveBP(filename);

  // Build a simple 4x3x2 uniform dataset
  viskores::Id3 dims(4, 3, 2);
  viskores::Vec3f origin(0.0f, 0.0f, 0.0f);
  viskores::Vec3f spacing(1.0f, 1.0f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> pointVals(nPts);
  for (size_t i = 0; i < nPts; i++)
  {
    pointVals[i] = static_cast<viskores::FloatDefault>(i) * 0.5f;
  }
  ds.AddPointField("field", pointVals);

  // Wrap in a DataContainer (same type the reader produces)
  std::vector<viskores::cont::DataSet> dsVec;
  dsVec.push_back(ds);
  fides::ConcreteDataWrapper<std::vector<viskores::cont::DataSet>> wrapper(std::move(dsVec));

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
  auto container = reader.ReadDataSet(paths, selections);
  auto output = fides::GetAsViskoresPDS(*container);

  bool result = Check(output.GetNumberOfPartitions() == 1,
                      "datacontainer: expected 1 partition, got " +
                        std::to_string(output.GetNumberOfPartitions()));
  if (output.GetNumberOfPartitions() != 1)
  {
    return result;
  }

  const auto& outDs = output.GetPartition(0);
  result = result &&
    Check(static_cast<size_t>(outDs.GetNumberOfPoints()) == nPts,
          "datacontainer: wrong number of points");
  result = result && Check(outDs.HasPointField("field"), "datacontainer: missing field");

  if (outDs.HasPointField("field"))
  {
    auto vals = ReadScalarField(outDs, "field");
    result = result && Check(vals.size() == nPts, "datacontainer: wrong field size");
    if (vals.size() == nPts)
    {
      for (size_t i = 0; i < nPts; i++)
      {
        viskores::FloatDefault expected = static_cast<viskores::FloatDefault>(i) * 0.5f;
        result = result &&
          Check(std::abs(vals[i] - expected) < 1e-5,
                "datacontainer: wrong field value at " + std::to_string(i));
      }
    }
  }

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestWriteDataContainer passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Fields that differ between partitions. The reader pairs the blocks of a
// field with the partitions by position, so a field must be on every
// partition or on none: a field dropped from every partition reads back as
// absent, and one missing from some partitions is refused.
// (test-vtk-write-fields covers the rules in full, also under MPI.)
// --------------------------------------------------------------------------
bool TestFieldsAcrossPartitions()
{
  auto makePartition = [](float offset, bool withField) {
    auto ds = viskores::cont::DataSetBuilderUniform::Create(
      viskores::Id3(3, 3, 2), viskores::Vec3f(offset, 0.0f, 0.0f), viskores::Vec3f(1.0f));
    if (withField)
    {
      std::vector<viskores::FloatDefault> vals(static_cast<size_t>(ds.GetNumberOfPoints()));
      for (size_t i = 0; i < vals.size(); i++)
      {
        vals[i] = static_cast<viskores::FloatDefault>(offset * 100.0f + static_cast<float>(i));
      }
      ds.AddPointField("temperature", vals);
    }
    return ds;
  };
  // Write one step per entry of steps, each with one partition per flag.
  auto write = [&](const std::string& filename,
                   const std::string& engine,
                   const std::vector<std::vector<bool>>& steps) {
    RemoveBP(filename);
    fides::io::FidesDataSetWriter writer(filename, engine);
    for (const auto& step : steps)
    {
      viskores::cont::PartitionedDataSet pds;
      for (size_t i = 0; i < step.size(); i++)
      {
        pds.AppendPartition(makePartition(10.0f * static_cast<float>(i), step[i]));
      }
      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    }
    writer.Close();
  };
  auto throws = [&](const std::string& label,
                    const std::string& engine,
                    const std::vector<std::vector<bool>>& steps,
                    const std::string& error) {
    try
    {
      write("test-viskores-write-fields-error.bp", engine, steps);
    }
    catch (const std::exception& e)
    {
      return Check(std::string(e.what()).find(error) != std::string::npos,
                   label + ": unexpected error: " + e.what());
    }
    return Check(false, label + ": expected an error");
  };

  bool result = throws(
    "fields: missing from partition 0 in the first step", "BP5", { { false, true } }, "or on none");
  result = throws("fields: missing from partition 0 in a later step",
                  "BP5",
                  { { true, true }, { false, true } },
                  "or on none") &&
    result;

  const std::vector<std::vector<bool>> steps{ { true, true }, { false, false }, { true, true } };
  const std::string filename = "test-viskores-write-fields.bp";
  write(filename, "BP5", steps);
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  reader.ReadMetaData(paths);
  // Read the steps out of order: a random-access read must not take a field
  // from another step.
  for (size_t step : { 1, 0, 2 })
  {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto container = reader.ReadDataSet(paths, selections);
    auto output = fides::GetAsViskoresPDS(*container);
    const std::string label = "fields step " + std::to_string(step);
    if (!Check(output.GetNumberOfPartitions() == 2, label + ": expected 2 partitions"))
    {
      result = false;
      continue;
    }
    for (viskores::Id p = 0; p < 2; p++)
    {
      const auto& ds = output.GetPartition(p);
      const std::string where = label + ", partition " + std::to_string(p);
      if (!steps[step][static_cast<size_t>(p)])
      {
        result =
          Check(!ds.HasPointField("temperature"), where + ": temperature should be absent") &&
          result;
        continue;
      }
      if (!Check(ds.HasPointField("temperature"), where + ": missing temperature"))
      {
        result = false;
        continue;
      }
      auto vals = ReadScalarField(ds, "temperature");
      const auto expected = static_cast<viskores::FloatDefault>(1000 * p);
      result = Check(vals.size() == 18 && std::abs(vals[0] - expected) < 1e-5,
                     where + ": wrong temperature") &&
        result;
    }
  }

  RemoveBP(filename);
  if (result)
  {
    std::cout << "TestFieldsAcrossPartitions passed" << std::endl;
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
  result = result && TestRectilinear();
  result = result && TestStructuredGrid();
  result = result && TestUnstructuredSingleType();
  result = result && TestUnstructuredExplicit();
  result = result && TestMultiStepWrite();
  result = result && TestPartitionedDataSet();
  result = result && TestEmptyPartition();
  result = result && TestZeroCopyExtraction();
  result = result && TestExtractionLifetime();
  result = result && TestWrapFlatArrayFallback();
  result = result && TestSetWriteFields();
  result = result && TestSetWriteAllFieldsFalse();
  result = result && TestSetWriteFieldsEmpty();
  result = result && TestSetWriteAllFieldsTrue();
  result = result && TestWriteDataContainer();
  result = result && TestFieldsAcrossPartitions();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  if (result)
  {
    std::cout << "All Viskores write tests passed." << std::endl;
  }
  return result ? 0 : 1;
}
