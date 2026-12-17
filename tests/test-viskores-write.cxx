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
#include <fides/IRDecode.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include <conduit.hpp>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleConstant.h>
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

// Helper: the first partition node of an IR produced by FromViskores.
const conduit::Node& FirstPartition(const fides::OutputBuilder& builder)
{
  return builder.GetOutputNode()["items"][0]["partitions"][0];
}

// Helper: the IR node of the field named \c name in \c partition, or
// nullptr when absent.
const conduit::Node* FindFieldNode(const conduit::Node& partition, const std::string& name)
{
  if (!partition.has_child("fields"))
  {
    return nullptr;
  }
  const conduit::Node& fields = partition["fields"];
  for (conduit::index_t i = 0; i < fields.number_of_children(); ++i)
  {
    if (fields[i]["name"].as_string() == name)
    {
      return &fields[i];
    }
  }
  return nullptr;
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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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
    fides::OutputBuilder builder;
    fides::FromViskores(pds, builder);
    const conduit::Node& parts = builder.GetOutputNode()["items"][0]["partitions"];
    result = result &&
      Check(parts.number_of_children() == 1, "structured: expected 1 extracted partition");
    if (parts.number_of_children() == 1)
    {
      const conduit::Node& part = parts[0];
      const bool structured = part.has_child("cells") && part["cells"].number_of_children() == 1 &&
        part["cells"][0].has_path("structured/dims");
      result = result && Check(structured, "structured: expected one structured cell entry");
      result = result &&
        Check(part.has_path("geometry/values") &&
                !fides::IsArrayDescriptor(part["geometry"], "values"),
              "structured: expected stored points (geometry/values an array)");
      const conduit::int64* dimsPtr =
        structured ? part["cells"][0]["structured/dims"].as_int64_ptr() : nullptr;
      result = result &&
        Check(dimsPtr[0] == static_cast<conduit::int64>(nx) &&
                dimsPtr[1] == static_cast<conduit::int64>(ny) &&
                dimsPtr[2] == static_cast<conduit::int64>(nz),
              "structured: wrong extracted dims");
    }
  }

  // Write
  {
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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
    fides::io::ViskoresDataSetWriter writer(filename);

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

    auto ir = reader.ReadDataSet(paths, selections);
    auto output = fides::ToViskores(*ir, selections);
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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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
// Verify that FromViskores zero-copies field data: after the source
// vectors are dropped, the values still read back correctly through the
// Buffer recovered from the IR, because the shared_ptr deleter holds a
// copy of the underlying ArrayHandleBasic<T> alive.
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

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);
  const conduit::Node& parts = builder.GetOutputNode()["items"][0]["partitions"];

  bool result =
    Check(parts.number_of_children() == 1,
          "zero-copy: expected 1 partition, got " + std::to_string(parts.number_of_children()));
  if (parts.number_of_children() != 1)
  {
    return result;
  }

  const conduit::Node* fieldNode = FindFieldNode(parts[0], "temperature");
  result = result && Check(fieldNode != nullptr, "zero-copy: extracted temperature field missing");
  if (!fieldNode)
  {
    return result;
  }
  fides::Buffer extracted = fides::BufferFromNode(builder, *fieldNode, "values");

  // The Buffer should point at the same memory the source ArrayHandle owns
  // (zero-copy through the shared_ptr deleter).
  result = result &&
    Check(extracted.Data.get() == origPtr,
          "zero-copy: temperature buffer pointer does not match Viskores source");

  // Drop our local references, including the IR; the Buffer must keep
  // the memory alive on its own.
  builder.Reset();
  pds = viskores::cont::PartitionedDataSet();
  ds = viskores::cont::DataSet();
  srcHandle = viskores::cont::ArrayHandle<viskores::FloatDefault>();
  srcBasic = viskores::cont::ArrayHandleBasic<viskores::FloatDefault>();
  srcVals.clear();
  srcVals.shrink_to_fit();

  const viskores::FloatDefault* tempPtr = extracted.GetPointer<viskores::FloatDefault>();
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
// Verify Buffer lifetime after the source ArrayHandles / vectors are
// dropped: the values must still read back correctly through the Buffer,
// proving the shared_ptr deleter in WrapBasicArray keeps the underlying
// memory alive. Asserts pointer-stability for the connectivity path (a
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

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);
  const conduit::Node& parts = builder.GetOutputNode()["items"][0]["partitions"];

  bool result =
    Check(parts.number_of_children() == 1,
          "lifetime: expected 1 partition, got " + std::to_string(parts.number_of_children()));
  if (parts.number_of_children() != 1)
  {
    return result;
  }

  const bool singleType = parts[0].has_child("cells") &&
    parts[0]["cells"].number_of_children() == 1 && parts[0]["cells"][0].has_child("shape") &&
    parts[0]["cells"][0]["shape"].as_string() == "triangle";
  result = result && Check(singleType, "lifetime: expected one cell entry of triangles");
  if (!singleType)
  {
    return result;
  }
  fides::Buffer connectivity = fides::BufferFromNode(builder, parts[0]["cells"][0], "connectivity");

  // Connectivity is a direct WrapBasicArray call, so it must be zero-copy.
  result = result &&
    Check(connectivity.Data.get() == origConnPtr,
          "lifetime: connectivity buffer pointer does not match Viskores source");

  const conduit::Node* fieldNode = FindFieldNode(parts[0], "temperature");
  result = result && Check(fieldNode != nullptr, "lifetime: extracted temperature field missing");
  if (!fieldNode)
  {
    return result;
  }
  fides::Buffer extracted = fides::BufferFromNode(builder, *fieldNode, "values");

  // Drop our local references, including the IR. The Buffers must keep
  // their underlying memory alive via the shared_ptr deleters in
  // WrapBasicArray.
  builder.Reset();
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
  const viskores::FloatDefault* tempPtr = extracted.GetPointer<viskores::FloatDefault>();
  result = result && Check(tempPtr != nullptr, "lifetime: temperature pointer is null after drop");
  if (tempPtr)
  {
    bool ok = std::abs(tempPtr[0] - 11.0f) < 1e-5f && std::abs(tempPtr[1] - 22.0f) < 1e-5f &&
      std::abs(tempPtr[2] - 33.0f) < 1e-5f && std::abs(tempPtr[3] - 44.0f) < 1e-5f;
    result = result && Check(ok, "lifetime: temperature values wrong after dropping Viskores refs");
  }

  // Connectivity values should still be readable through the zero-copy path.
  const viskores::Id* connPtr = connectivity.GetPointer<viskores::Id>();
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
// source ArrayHandle being dropped (the copy is owned by the Buffer).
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

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);
  const conduit::Node& parts = builder.GetOutputNode()["items"][0]["partitions"];

  bool result =
    Check(parts.number_of_children() == 1,
          "fallback: expected 1 partition, got " + std::to_string(parts.number_of_children()));
  if (parts.number_of_children() != 1)
  {
    return result;
  }

  const conduit::Node* fieldNode = FindFieldNode(parts[0], "velocity");
  result = result && Check(fieldNode != nullptr, "fallback: extracted velocity field missing");
  if (!fieldNode)
  {
    return result;
  }
  result = result &&
    Check(fieldNode->has_child("values_num_components") &&
            (*fieldNode)["values_num_components"].to_int32() == 3,
          "fallback: velocity should be emitted as a 3-component AOS field");
  fides::Buffer extracted = fides::BufferFromNode(builder, *fieldNode, "values");
  result = result &&
    Check(extracted.NumComponents == 3 && extracted.NumValues == 4,
          "fallback: velocity buffer should hold 4 tuples of 3 components");

  // Fallback path must NOT be pointer-stable: the Buffer is the ArrayCopy
  // output, not the SOA component buffer.
  result = result &&
    Check(extracted.Data.get() != origXPtr,
          "fallback: extracted buffer unexpectedly aliases SOA X component");

  // Drop our local references, including the IR; the Buffer owns the
  // materialized copy.
  builder.Reset();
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
  const viskores::FloatDefault* vPtr = extracted.GetPointer<viskores::FloatDefault>();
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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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

    fides::io::ViskoresDataSetWriter writer(filename);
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
  auto ir = reader.ReadDataSet(paths, selections);
  auto output = fides::ToViskores(*ir, selections);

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
// Unstructured cells over a uniform point lattice (the output of a filter
// such as Threshold on an image). The points are written explicitly; the
// file used to come out without its connectivity.
// --------------------------------------------------------------------------
bool TestUniformPointsUnstructuredCells()
{
  const viskores::Id3 dims(3, 2, 2);
  const viskores::Vec3f origin(1.0f, 2.0f, 3.0f);
  const viskores::Vec3f spacing(0.5f, 1.0f, 2.0f);
  const std::vector<viskores::Id> hexes = { 0, 1, 4, 3, 6, 7, 10, 9, 1, 2, 5, 4, 7, 8, 11, 10 };
  std::vector<viskores::FloatDefault> pointValues(12);
  for (size_t i = 0; i < pointValues.size(); i++)
  {
    pointValues[i] = static_cast<viskores::FloatDefault>(10 * i);
  }

  auto makeDataSet = [&](bool explicitCells) {
    viskores::cont::DataSet ds;
    ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
      "coords", viskores::cont::ArrayHandleUniformPointCoordinates(dims, origin, spacing)));
    if (explicitCells)
    {
      // Only the second hexahedron survives, as an explicit cell set.
      std::vector<viskores::UInt8> shapes = { viskores::CELL_SHAPE_HEXAHEDRON };
      std::vector<viskores::Id> conn(hexes.begin() + 8, hexes.end());
      std::vector<viskores::Id> offsets = { 0, 8 };
      viskores::cont::CellSetExplicit<> cells;
      cells.Fill(12,
                 viskores::cont::make_ArrayHandle(shapes, viskores::CopyFlag::On),
                 viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On),
                 viskores::cont::make_ArrayHandle(offsets, viskores::CopyFlag::On));
      ds.SetCellSet(cells);
    }
    else
    {
      viskores::cont::CellSetSingleType<> cells;
      cells.Fill(12,
                 viskores::CELL_SHAPE_HEXAHEDRON,
                 8,
                 viskores::cont::make_ArrayHandle(hexes, viskores::CopyFlag::On));
      ds.SetCellSet(cells);
    }
    ds.AddPointField("temperature", pointValues);
    return ds;
  };

  bool result = true;
  for (bool explicitCells : { false, true })
  {
    const std::string label =
      explicitCells ? "uniform+explicit cells" : "uniform+single-type cells";
    const std::string filename = explicitCells ? "test-viskores-write-uniform-explicit.bp"
                                               : "test-viskores-write-uniform-singletype.bp";
    RemoveBP(filename);
    {
      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(makeDataSet(explicitCells));
      fides::io::ViskoresDataSetWriter writer(filename);
      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
      writer.Close();
    }

    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;
    reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto ir = reader.ReadDataSet(paths, selections);
    auto output = fides::ToViskores(*ir, selections);
    result = Check(output.GetNumberOfPartitions() == 1, label + ": expected 1 partition") && result;
    if (output.GetNumberOfPartitions() != 1)
    {
      return false;
    }
    const auto& outDs = output.GetPartition(0);
    result = Check(outDs.GetNumberOfPoints() == 12, label + ": 12 points") && result;
    result =
      Check(outDs.GetNumberOfCells() == (explicitCells ? 1 : 2), label + ": cells written") &&
      result;

    viskores::cont::ArrayHandle<viskores::Vec3f> coords;
    viskores::cont::ArrayCopy(outDs.GetCoordinateSystem().GetData(), coords);
    auto portal = coords.ReadPortal();
    bool coordsOk = coords.GetNumberOfValues() == 12;
    for (viskores::Id idx = 0; coordsOk && idx < 12; idx++)
    {
      const viskores::Id i = idx % 3;
      const viskores::Id j = (idx / 3) % 2;
      const viskores::Id k = idx / 6;
      const viskores::Vec3f expected(
        origin[0] + spacing[0] * static_cast<viskores::FloatDefault>(i),
        origin[1] + spacing[1] * static_cast<viskores::FloatDefault>(j),
        origin[2] + spacing[2] * static_cast<viskores::FloatDefault>(k));
      coordsOk = portal.Get(idx) == expected;
    }
    result = Check(coordsOk, label + ": point coordinates") && result;

    result = Check(outDs.HasPointField("temperature"), label + ": point field present") && result;
    if (outDs.HasPointField("temperature"))
    {
      result =
        Check(ReadScalarField(outDs, "temperature") == pointValues, label + ": field values") &&
        result;
    }

    const viskores::Id lastCell = explicitCells ? 0 : 1;
    bool connOk = outDs.GetCellSet().GetNumberOfPointsInCell(lastCell) == 8;
    if (connOk)
    {
      viskores::Id pointIds[8];
      outDs.GetCellSet().GetCellPointIds(lastCell, pointIds);
      for (size_t v = 0; connOk && v < 8; v++)
      {
        connOk = pointIds[v] == hexes[8 + v];
      }
    }
    result = Check(connOk, label + ": connectivity") && result;
    RemoveBP(filename);
  }
  if (result)
  {
    std::cout << "TestUniformPointsUnstructuredCells passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// A data set carrying a whole-dataset field and implicit-storage point
// fields is writable in every field mode. The whole-dataset field is
// written as field data and comes back with its association; geometry-only
// modes must not touch the fields at all.
// --------------------------------------------------------------------------
bool TestWholeDataSetAndImplicitFields()
{
  auto makeDataSet = []() {
    auto ds = viskores::cont::DataSetBuilderUniform::Create(
      viskores::Id3(3, 3, 2), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
    std::vector<viskores::FloatDefault> vals(static_cast<size_t>(ds.GetNumberOfPoints()), 2.5f);
    ds.AddPointField("temperature", vals);
    ds.AddPointField(
      "constant",
      viskores::cont::ArrayHandleConstant<viskores::Float64>(7.0, ds.GetNumberOfPoints()));
    ds.AddField(viskores::cont::Field(
      "meta",
      viskores::cont::Field::Association::WholeDataSet,
      viskores::cont::make_ArrayHandleMove(std::vector<viskores::Float64>{ 42.0 })));
    return ds;
  };

  enum class Mode
  {
    All,
    NoneBySet,
    NoneByFlag,
    Named
  };
  bool result = true;
  for (Mode mode : { Mode::All, Mode::NoneBySet, Mode::NoneByFlag, Mode::Named })
  {
    const std::string label = "whole-dataset field, mode " + std::to_string(static_cast<int>(mode));
    const std::string filename = "test-viskores-write-wholedataset.bp";
    RemoveBP(filename);
    try
    {
      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(makeDataSet());
      fides::io::ViskoresDataSetWriter writer(filename);
      if (mode == Mode::NoneBySet)
      {
        writer.SetWriteFields({});
      }
      else if (mode == Mode::NoneByFlag)
      {
        writer.SetWriteAllFields(false);
      }
      else if (mode == Mode::Named)
      {
        writer.SetWriteFields({ "temperature" });
      }
      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      result = Check(false, label + ": write threw: " + e.what());
      continue;
    }

    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;
    reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto ir = reader.ReadDataSet(paths, selections);
    auto output = fides::ToViskores(*ir, selections);
    result = Check(output.GetNumberOfPartitions() == 1, label + ": expected 1 partition") && result;
    if (output.GetNumberOfPartitions() != 1)
    {
      continue;
    }
    const auto& outDs = output.GetPartition(0);
    const bool wantTemperature = mode == Mode::All || mode == Mode::Named;
    const bool wantConstant = mode == Mode::All;
    result =
      Check(outDs.HasPointField("temperature") == wantTemperature, label + ": temperature") &&
      result;
    result = Check(outDs.HasPointField("constant") == wantConstant, label + ": constant") && result;
    const bool wantMeta = mode == Mode::All;
    result = Check(outDs.HasField("meta") == wantMeta, label + ": whole-dataset field") && result;
    if (wantMeta && outDs.HasField("meta"))
    {
      const auto& meta = outDs.GetField("meta");
      viskores::cont::ArrayHandle<viskores::Float64> values;
      viskores::cont::ArrayCopy(meta.GetData(), values);
      result = Check(meta.GetAssociation() == viskores::cont::Field::Association::WholeDataSet &&
                       values.GetNumberOfValues() == 1 && values.ReadPortal().Get(0) == 42.0,
                     label + ": whole-dataset field association and value") &&
        result;
    }
    if (wantConstant && outDs.HasPointField("constant"))
    {
      viskores::cont::ArrayHandle<viskores::Float64> constant;
      viskores::cont::ArrayCopy(outDs.GetField("constant").GetData(), constant);
      result = Check(constant.GetNumberOfValues() == outDs.GetNumberOfPoints() &&
                       constant.ReadPortal().Get(3) == 7.0,
                     label + ": constant field values") &&
        result;
    }
    RemoveBP(filename);
  }
  if (result)
  {
    std::cout << "TestWholeDataSetAndImplicitFields passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Blocks of one grid keep their place in it through a write: the global
// point index start (and with it the uniform origin) of uniform,
// rectilinear and curvilinear blocks comes back as written. Double
// rectilinear axes stay rectilinear.
// --------------------------------------------------------------------------
bool TestGlobalStartRoundTrip()
{
  const viskores::Id3 dims(3, 2, 2);
  const viskores::Id3 starts[2] = { viskores::Id3(0, 0, 0), viskores::Id3(2, 0, 0) };

  enum class Kind
  {
    Uniform,
    Rectilinear,
    Curvilinear
  };
  auto makeBlock = [&](Kind kind, int block) {
    viskores::cont::DataSet ds;
    const viskores::Float64 x0 = 2.0 * block;
    if (kind == Kind::Uniform)
    {
      ds = viskores::cont::DataSetBuilderUniform::Create(
        dims,
        viskores::Vec3f(static_cast<viskores::FloatDefault>(x0), 0.0f, 0.0f),
        viskores::Vec3f(1.0f, 1.0f, 1.0f));
    }
    else if (kind == Kind::Rectilinear)
    {
      // Built by hand: DataSetBuilderRectilinear converts its axes to
      // FloatDefault, and this checks that float64 axes survive.
      auto axis = [](std::vector<viskores::Float64> values) {
        return viskores::cont::make_ArrayHandle(values, viskores::CopyFlag::On);
      };
      ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
        "coords",
        viskores::cont::make_ArrayHandleCartesianProduct(
          axis({ x0, x0 + 1.0, x0 + 2.0 }), axis({ 0.0, 1.0 }), axis({ 0.0, 1.0 }))));
      viskores::cont::CellSetStructured<3> cells;
      cells.SetPointDimensions(dims);
      ds.SetCellSet(cells);
    }
    else
    {
      std::vector<viskores::Vec3f_64> pts;
      for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j)
          for (int i = 0; i < 3; ++i)
          {
            pts.push_back(viskores::Vec3f_64(x0 + i, j, k));
          }
      ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
        "coords", viskores::cont::make_ArrayHandle(pts, viskores::CopyFlag::On)));
      viskores::cont::CellSetStructured<3> cells;
      cells.SetPointDimensions(dims);
      ds.SetCellSet(cells);
    }
    auto cells = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
    cells.SetGlobalPointIndexStart(starts[block]);
    ds.SetCellSet(cells);
    return ds;
  };

  bool result = true;
  for (Kind kind : { Kind::Uniform, Kind::Rectilinear, Kind::Curvilinear })
  {
    std::string label = "start round trip (curvilinear)";
    if (kind == Kind::Uniform)
    {
      label = "start round trip (uniform)";
    }
    else if (kind == Kind::Rectilinear)
    {
      label = "start round trip (rectilinear)";
    }
    const std::string filename = "test-viskores-write-start.bp";
    RemoveBP(filename);
    {
      viskores::cont::PartitionedDataSet pds;
      pds.AppendPartition(makeBlock(kind, 0));
      pds.AppendPartition(makeBlock(kind, 1));
      fides::io::ViskoresDataSetWriter writer(filename);
      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
      writer.Close();
    }
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = filename;
    reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    auto ir = reader.ReadDataSet(paths, selections);
    auto output = fides::ToViskores(*ir, selections);
    result = Check(output.GetNumberOfPartitions() == 2, label + ": two partitions") && result;
    if (output.GetNumberOfPartitions() != 2)
    {
      continue;
    }
    for (int block = 0; block < 2; ++block)
    {
      const auto& outDs = output.GetPartition(block);
      const std::string blockLabel = label + ", block " + std::to_string(block);
      result = Check(outDs.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
                     blockLabel + ": structured cells") &&
        result;
      if (!outDs.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
      {
        continue;
      }
      result = Check(outDs.GetCellSet()
                         .AsCellSet<viskores::cont::CellSetStructured<3>>()
                         .GetGlobalPointIndexStart() == starts[block],
                     blockLabel + ": global point index start") &&
        result;
      // First point of the block, whatever the coordinate storage.
      viskores::cont::ArrayHandle<viskores::Vec3f_64> coords;
      viskores::cont::ArrayCopy(outDs.GetCoordinateSystem().GetData(), coords);
      result = Check(coords.ReadPortal().Get(0) == viskores::Vec3f_64(2.0 * block, 0.0, 0.0),
                     blockLabel + ": block origin") &&
        result;
      if (kind == Kind::Rectilinear)
      {
        using Axis = viskores::cont::ArrayHandle<viskores::Float64>;
        result = Check(outDs.GetCoordinateSystem()
                         .GetData()
                         .IsType<viskores::cont::ArrayHandleCartesianProduct<Axis, Axis, Axis>>(),
                       blockLabel + ": float64 axes stay rectilinear") &&
          result;
      }
    }
    RemoveBP(filename);
  }
  if (result)
  {
    std::cout << "TestGlobalStartRoundTrip passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Connectivity that arrives as [cells, verts-per-cell] tuples (a 2-D
// variable read as a vector) is the same flat index stream.
// --------------------------------------------------------------------------
bool TestTupleConnectivity()
{
  bool result = true;
  for (bool explicitCells : { false, true })
  {
    fides::OutputBuilder builder;
    conduit::Node& part = builder.AddPartition(builder.AddItem());
    part["geometry/space/family"] = "H1";
    part["geometry/space/order"] = static_cast<conduit::int32>(1);
    part["geometry/values"].set(std::vector<double>{ 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0 });
    part["geometry/values_num_components"] = 3;
    conduit::Node& cells = part["cells"];
    cells.set(conduit::DataType::list());
    conduit::Node& entry = cells.append();
    entry["connectivity"].set(std::vector<int64_t>{ 0, 1, 2, 1, 3, 2 });
    entry["connectivity_num_components"] = 3;
    if (explicitCells)
    {
      entry["shape"] = "mixed";
      entry["cell_types"].set(std::vector<uint8_t>{ 5, 5 });
      entry["offsets"].set(std::vector<int64_t>{ 0, 3, 6 });
    }
    else
    {
      entry["shape"] = "triangle";
    }
    const std::string label =
      explicitCells ? "tuple connectivity (explicit)" : "tuple connectivity (single type)";
    try
    {
      auto ds = fides::ToViskores(builder).GetPartition(0);
      result = Check(ds.GetNumberOfCells() == 2, label + ": two cells") && result;
      viskores::Id ids[3] = { -1, -1, -1 };
      if (ds.GetNumberOfCells() == 2 && ds.GetCellSet().GetNumberOfPointsInCell(1) == 3)
      {
        ds.GetCellSet().GetCellPointIds(1, ids);
      }
      result = Check(ids[0] == 1 && ids[1] == 3 && ids[2] == 2, label + ": point ids") && result;
    }
    catch (const std::exception& e)
    {
      result = Check(false, label + ": threw: " + e.what());
    }
  }
  if (result)
  {
    std::cout << "TestTupleConnectivity passed" << std::endl;
  }
  return result;
}

// --------------------------------------------------------------------------
// Fields that differ between partitions. The reader pairs the blocks of a
// field with the partitions by position. On BP5 a partition without a field
// gets an empty block and reads back without it; other engines cannot read
// empty blocks back, so there a field must be on every partition or on none.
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
    fides::io::ViskoresDataSetWriter writer(filename, engine);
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
  bool result = true;
  try
  {
    write("test-viskores-write-fields-bp4.bp", "BP4", { { false, true } });
    result = Check(false, "fields: a partial field should be refused on BP4");
  }
  catch (const std::exception& e)
  {
    result = Check(std::string(e.what()).find("Use BP5") != std::string::npos,
                   std::string("fields: unexpected error on BP4: ") + e.what());
  }

  const std::vector<std::vector<bool>> steps{
    { true, true }, { false, false }, { false, true }, { true, false }
  };
  const std::string filename = "test-viskores-write-fields.bp";
  write(filename, "BP5", steps);
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;
  reader.ReadMetaData(paths);
  // Read the steps out of order: a random-access read must not take a field
  // from another step.
  for (size_t step : { 3, 1, 0, 2 })
  {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto ir = reader.ReadDataSet(paths, selections);
    auto output = fides::ToViskores(*ir, selections);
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
  result = result && TestFieldsAcrossPartitions();
  result = result && TestUniformPointsUnstructuredCells();
  result = result && TestWholeDataSetAndImplicitFields();
  result = result && TestGlobalStartRoundTrip();
  result = result && TestTupleConnectivity();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  if (result)
  {
    std::cout << "All Viskores write tests passed." << std::endl;
  }
  return result ? 0 : 1;
}
