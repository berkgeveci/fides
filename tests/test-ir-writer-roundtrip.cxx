//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Backend-free writer round trip: hand-built IR -> fides::io::DataSetWriter
// -> BP file with embedded schema -> DataSetReader::ReadDataSet, then
// the read IR is compared with what was written (docs/dev/ir.md).

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

using fides_test::Check;
using fides_test::RemoveBP;
using fides_test::WrapVec;

namespace
{

template <typename T>
bool SameValues(const fides::Buffer& a, const std::vector<T>& expected, const std::string& label)
{
  bool ok = Check(a.IsValid(), label + ": buffer valid");
  ok &= Check(a.NumValues * static_cast<size_t>(a.NumComponents) == expected.size(),
              label + ": element count");
  if (!ok)
  {
    return false;
  }
  for (size_t i = 0; i < expected.size(); ++i)
  {
    T got;
    switch (a.Type)
    {
      case fides::DataType::Float32:
        got = static_cast<T>(a.GetPointer<float>()[i]);
        break;
      case fides::DataType::Float64:
        got = static_cast<T>(a.GetPointer<double>()[i]);
        break;
      case fides::DataType::Int32:
        got = static_cast<T>(a.GetPointer<int32_t>()[i]);
        break;
      case fides::DataType::Int64:
        got = static_cast<T>(a.GetPointer<int64_t>()[i]);
        break;
      case fides::DataType::UInt8:
        got = static_cast<T>(a.GetPointer<uint8_t>()[i]);
        break;
      default:
        return Check(false, label + ": unexpected buffer type");
    }
    if (got != expected[i])
    {
      return Check(false, label + ": value mismatch at " + std::to_string(i));
    }
  }
  return true;
}

void AddPointField(fides::OutputBuilder& b,
                   conduit::Node& part,
                   const std::string& name,
                   std::vector<float> values)
{
  conduit::Node& field = part["fields"].append();
  field["name"] = name;
  field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
  b.BindBuffer(field, "values", WrapVec(std::move(values)));
}

std::shared_ptr<fides::OutputBuilder> WriteAndReadBack(const std::string& fname,
                                                       const fides::OutputBuilder& ir)
{
  RemoveBP(fname);
  {
    fides::io::DataSetWriter writer(fname);
    writer.BeginStep();
    writer.Write(ir);
    writer.EndStep();
    writer.Close();
  }
  fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", fname } };
  return reader.ReadDataSet(paths, fides::metadata::MetaData());
}

const conduit::Node& Part(const fides::OutputBuilder& ir, int i, int j)
{
  return ir.GetOutputNode()["items"][i]["partitions"][j];
}

// Two uniform blocks of one image, differing only in their start.
bool TestUniform()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  for (int blk = 0; blk < 2; ++blk)
  {
    conduit::Node& part = b.AddPartition(item);
    const int64_t dims[3] = { 3, 2, 2 };
    const double origin[3] = { 0.0, 0.0, 0.0 };
    const double spacing[3] = { 0.5, 1.0, 2.0 };
    part["coordinate_system/type"] = "uniform";
    part["coordinate_system/dims"].set(dims, 3);
    part["coordinate_system/origin"].set(origin, 3);
    part["coordinate_system/spacing"].set(spacing, 3);
    part["cell_set/type"] = "structured";
    part["cell_set/dims"].set(dims, 3);
    const int64_t start[3] = { blk * 2, 0, 0 };
    part["cell_set/start"].set(start, 3);
    std::vector<float> vals(12);
    for (size_t i = 0; i < vals.size(); ++i)
    {
      vals[i] = static_cast<float>(i + 100 * blk);
    }
    AddPointField(b, part, "temperature", vals);
  }

  auto back = WriteAndReadBack("ir-writer-uniform.bp", b);
  const conduit::Node& items = back->GetOutputNode()["items"];
  ok &= Check(items.number_of_children() == 1 && items[0]["partitions"].number_of_children() == 2,
              "uniform: two partitions read back");
  if (!ok)
  {
    return false;
  }
  for (int blk = 0; blk < 2; ++blk)
  {
    const conduit::Node& p = Part(*back, 0, blk);
    const std::string label = "uniform blk" + std::to_string(blk);
    ok &= Check(p["coordinate_system/type"].as_string() == "uniform", label + ": type");
    const conduit::int64* dims = p["coordinate_system/dims"].as_int64_ptr();
    ok &= Check(dims[0] == 3 && dims[1] == 2 && dims[2] == 2, label + ": dims");
    const double* spacing = p["coordinate_system/spacing"].as_float64_ptr();
    ok &= Check(spacing[0] == 0.5 && spacing[1] == 1.0 && spacing[2] == 2.0, label + ": spacing");
    const double* origin = p["coordinate_system/origin"].as_float64_ptr();
    ok &=
      Check(origin[0] == 0.0 && origin[1] == 0.0 && origin[2] == 0.0, label + ": global origin");
    ok &= Check(p.has_path("cell_set/start"), label + ": start round-tripped");
    if (p.has_path("cell_set/start"))
    {
      ok &= Check(p["cell_set/start"].as_int64_ptr()[0] == blk * 2, label + ": start value");
    }
    ok &= Check(p["fields"].number_of_children() == 1 &&
                  p["fields"][0]["name"].as_string() == "temperature",
                label + ": field");
    std::vector<float> expected(12);
    for (size_t i = 0; i < expected.size(); ++i)
    {
      expected[i] = static_cast<float>(i + 100 * blk);
    }
    ok &= SameValues(
      fides::BufferFromNode(*back, p["fields"][0], "values"), expected, label + ": temperature");
  }
  return ok;
}

bool TestRectilinear()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  part["coordinate_system/type"] = "rectilinear";
  b.BindBuffer(part["coordinate_system"], "x_values", WrapVec<float>({ 0.f, 1.f, 3.f }));
  b.BindBuffer(part["coordinate_system"], "y_values", WrapVec<float>({ 0.f, 1.f }));
  b.BindBuffer(part["coordinate_system"], "z_values", WrapVec<float>({ 0.f, 2.f }));
  part["cell_set/type"] = "structured";
  const int64_t dims[3] = { 3, 2, 2 };
  part["cell_set/dims"].set(dims, 3);
  std::vector<float> vals(12, 7.f);
  AddPointField(b, part, "cellish", vals);

  auto back = WriteAndReadBack("ir-writer-rectilinear.bp", b);
  const conduit::Node& p = Part(*back, 0, 0);
  ok &= Check(p["coordinate_system/type"].as_string() == "rectilinear", "rectilinear: type");
  ok &= SameValues(fides::BufferFromNode(*back, p["coordinate_system"], "x_values"),
                   std::vector<float>{ 0.f, 1.f, 3.f },
                   "rectilinear: x");
  ok &= SameValues(fides::BufferFromNode(*back, p["coordinate_system"], "z_values"),
                   std::vector<float>{ 0.f, 2.f },
                   "rectilinear: z");
  ok &= Check(p["cell_set/type"].as_string() == "structured", "rectilinear: structured cells");
  ok &=
    SameValues(fides::BufferFromNode(*back, p["fields"][0], "values"), vals, "rectilinear: field");
  return ok;
}

// The block start (global extent) of rectilinear and curvilinear grids is
// written and read back, block by block, as it is for uniform grids.
bool TestStructuredStart()
{
  bool ok = true;
  auto checkStart =
    [&](const conduit::Node& part, int64_t i, int64_t j, int64_t k, const std::string& label) {
      if (!Check(part.has_path("cell_set/start"), label + ": cell_set/start present"))
      {
        return false;
      }
      const conduit::int64* s = part["cell_set/start"].as_int64_ptr();
      return Check(s[0] == i && s[1] == j && s[2] == k, label + ": cell_set/start values");
    };

  // Rectilinear: two blocks side by side along x.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    for (int blk = 0; blk < 2; ++blk)
    {
      conduit::Node& part = b.AddPartition(item);
      const float x0 = static_cast<float>(2 * blk);
      part["coordinate_system/type"] = "rectilinear";
      b.BindBuffer(
        part["coordinate_system"], "x_values", WrapVec<float>({ x0, x0 + 1.f, x0 + 2.f }));
      b.BindBuffer(part["coordinate_system"], "y_values", WrapVec<float>({ 0.f, 1.f }));
      b.BindBuffer(part["coordinate_system"], "z_values", WrapVec<float>({ 0.f, 2.f }));
      part["cell_set/type"] = "structured";
      const int64_t dims[3] = { 3, 2, 2 };
      part["cell_set/dims"].set(dims, 3);
      const int64_t start[3] = { 2 * blk, 0, -3 };
      part["cell_set/start"].set(start, 3);
    }
    auto back = WriteAndReadBack("ir-writer-rectilinear-start.bp", b);
    ok &= checkStart(Part(*back, 0, 0), 0, 0, -3, "rectilinear start, block 0");
    ok &= checkStart(Part(*back, 0, 1), 2, 0, -3, "rectilinear start, block 1");
  }

  // Curvilinear (array points + structured cells): two blocks along y.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    for (int blk = 0; blk < 2; ++blk)
    {
      conduit::Node& part = b.AddPartition(item);
      std::vector<double> pts;
      for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 2; ++j)
          for (int i = 0; i < 2; ++i)
          {
            pts.push_back(i);
            pts.push_back(j + blk);
            pts.push_back(k);
          }
      part["coordinate_system/type"] = "array";
      b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::move(pts), 3));
      part["cell_set/type"] = "structured";
      const int64_t dims[3] = { 2, 2, 2 };
      part["cell_set/dims"].set(dims, 3);
      const int64_t start[3] = { 0, blk, 5 };
      part["cell_set/start"].set(start, 3);
    }
    auto back = WriteAndReadBack("ir-writer-curvilinear-start.bp", b);
    ok &= checkStart(Part(*back, 0, 0), 0, 0, 5, "curvilinear start, block 0");
    ok &= checkStart(Part(*back, 0, 1), 0, 1, 5, "curvilinear start, block 1");
  }
  return ok;
}

bool TestSingleType()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  part["coordinate_system/type"] = "array";
  std::vector<float> coords = { 0.f, 0.f, 0.f, 1.f, 0.f, 0.f, 0.f, 1.f, 0.f, 1.f, 1.f, 0.f };
  b.BindBuffer(part["coordinate_system"], "values", WrapVec(coords, 3));
  part["cell_set/type"] = "single_type";
  part["cell_set/shape"] = "triangle";
  part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
  std::vector<int64_t> conn = { 0, 1, 2, 1, 3, 2 };
  b.BindBuffer(part["cell_set"], "connectivity", WrapVec(conn));
  AddPointField(b, part, "pressure", { 10.f, 20.f, 30.f, 40.f });

  auto back = WriteAndReadBack("ir-writer-single.bp", b);
  const conduit::Node& p = Part(*back, 0, 0);
  ok &= Check(p["coordinate_system/type"].as_string() == "array", "single: array coords");
  fides::Buffer pts = fides::BufferFromNode(*back, p["coordinate_system"], "values");
  ok &= Check(pts.IsValid() && pts.NumValues == 4, "single: 4 points");
  ok &= SameValues(pts, coords, "single: coords");
  ok &= Check(p["cell_set/type"].as_string() == "single_type" &&
                p["cell_set/shape"].as_string() == "triangle" &&
                p["cell_set/verts_per_cell"].to_int32() == 3,
              "single: cell set");
  ok &= SameValues(
    fides::BufferFromNode(*back, p["cell_set"], "connectivity"), conn, "single: connectivity");
  ok &= SameValues(fides::BufferFromNode(*back, p["fields"][0], "values"),
                   std::vector<float>{ 10.f, 20.f, 30.f, 40.f },
                   "single: pressure");
  return ok;
}

bool TestExplicit()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  part["coordinate_system/type"] = "array";
  std::vector<float> coords = { 0.f, 0.f, 0.f, 1.f, 0.f, 0.f, 0.5f, 1.f,
                                0.f, 2.f, 0.f, 0.f, 2.f, 1.f, 0.f };
  b.BindBuffer(part["coordinate_system"], "values", WrapVec(coords, 3));
  part["cell_set/type"] = "explicit";
  std::vector<uint8_t> types = { 5, 9 }; // VTK_TRIANGLE, VTK_QUAD
  std::vector<int32_t> nverts = { 3, 4 };
  std::vector<int64_t> conn = { 0, 1, 2, 1, 3, 4, 2 };
  b.BindBuffer(part["cell_set"], "cell_types", WrapVec(types));
  b.BindBuffer(part["cell_set"], "number_of_vertices", WrapVec(nverts));
  b.BindBuffer(part["cell_set"], "connectivity", WrapVec(conn));
  conduit::Node& cf = part["fields"].append();
  cf["name"] = "cellval";
  cf["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Cells);
  b.BindBuffer(cf, "values", WrapVec<float>({ 1.f, 2.f }));

  auto back = WriteAndReadBack("ir-writer-explicit.bp", b);
  const conduit::Node& p = Part(*back, 0, 0);
  ok &= Check(p["cell_set/type"].as_string() == "explicit", "explicit: type");
  ok &= SameValues(
    fides::BufferFromNode(*back, p["cell_set"], "cell_types"), types, "explicit: cell_types");
  ok &= SameValues(fides::BufferFromNode(*back, p["cell_set"], "number_of_vertices"),
                   nverts,
                   "explicit: number_of_vertices");
  ok &= SameValues(
    fides::BufferFromNode(*back, p["cell_set"], "connectivity"), conn, "explicit: connectivity");
  ok &= Check(p["fields"][0]["association"].as_string() == "cells", "explicit: cell association");
  ok &= SameValues(fides::BufferFromNode(*back, p["fields"][0], "values"),
                   std::vector<float>{ 1.f, 2.f },
                   "explicit: cellval");
  return ok;
}

bool TestPolyData()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  part["coordinate_system/type"] = "array";
  std::vector<double> coords = { 0., 0., 0., 1., 0., 0., 1., 1., 0., 0., 1., 0. };
  b.BindBuffer(part["coordinate_system"], "values", WrapVec(coords, 3));
  part["cell_set/type"] = "polydata";
  std::vector<int64_t> vertsOff = { 0, 1 };
  std::vector<int64_t> vertsConn = { 3 };
  std::vector<int64_t> polysOff = { 0, 4 };
  std::vector<int64_t> polysConn = { 0, 1, 2, 3 };
  b.BindBuffer(part["cell_set/verts"], "offsets", WrapVec(vertsOff));
  b.BindBuffer(part["cell_set/verts"], "connectivity", WrapVec(vertsConn));
  b.BindBuffer(part["cell_set/polys"], "offsets", WrapVec(polysOff));
  b.BindBuffer(part["cell_set/polys"], "connectivity", WrapVec(polysConn));

  auto back = WriteAndReadBack("ir-writer-polydata.bp", b);
  const conduit::Node& p = Part(*back, 0, 0);
  ok &= Check(p["cell_set/type"].as_string() == "polydata", "polydata: type");
  ok &= Check(p["cell_set"].has_child("verts") && p["cell_set"].has_child("polys") &&
                !p["cell_set"].has_child("lines") && !p["cell_set"].has_child("strips"),
              "polydata: only the written roles come back");
  ok &= SameValues(fides::BufferFromNode(*back, p["cell_set/polys"], "connectivity"),
                   polysConn,
                   "polydata: polys connectivity");
  ok &= SameValues(fides::BufferFromNode(*back, p["cell_set/polys"], "offsets"),
                   polysOff,
                   "polydata: polys offsets");
  ok &= SameValues(fides::BufferFromNode(*back, p["cell_set/verts"], "connectivity"),
                   vertsConn,
                   "polydata: verts connectivity");
  return ok;
}

bool TestCollection()
{
  bool ok = true;
  fides::OutputBuilder b;
  for (const char* name : { "fluid", "vapor" })
  {
    conduit::Node& item = b.AddItem();
    item["name"] = name;
    conduit::Node& part = b.AddPartition(item);
    const int64_t dims[3] = { 2, 2, 2 };
    const double origin[3] = { 0.0, 0.0, 0.0 };
    const double spacing[3] = { 1.0, 1.0, 1.0 };
    part["coordinate_system/type"] = "uniform";
    part["coordinate_system/dims"].set(dims, 3);
    part["coordinate_system/origin"].set(origin, 3);
    part["coordinate_system/spacing"].set(spacing, 3);
    part["cell_set/type"] = "structured";
    part["cell_set/dims"].set(dims, 3);
    AddPointField(b, part, "density", std::vector<float>(8, name[0] == 'f' ? 1.f : 2.f));
  }
  conduit::Node tree;
  tree["name"] = "root";
  conduit::Node& child = tree["children"].append();
  child["name"] = "gas";
  child["datasets"].append() = "vapor";
  b.SetAssembly(tree);

  const std::string fname = "ir-writer-collection.bp";
  RemoveBP(fname);
  {
    fides::io::DataSetWriter writer(fname);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }
  fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
  auto names = reader.GetDataSetNames();
  ok &= Check(names.size() == 2, "collection: two dataset names");
  const conduit::Node& schemaAssembly = reader.GetSchemaAssembly();
  ok &= Check(schemaAssembly.has_child("children") &&
                schemaAssembly["children"][0]["name"].as_string() == "gas",
              "collection: assembly round-tripped through the schema");
  std::unordered_map<std::string, std::string> paths{ { "source", fname } };
  auto back = reader.ReadDataSet(paths, fides::metadata::MetaData());
  const conduit::Node& items = back->GetOutputNode()["items"];
  ok &= Check(items.number_of_children() == 2, "collection: two items");
  bool sawVapor = false;
  for (int i = 0; i < items.number_of_children(); ++i)
  {
    const std::string nm = items[i]["name"].as_string();
    sawVapor |= nm == "vapor";
    const conduit::Node& p = items[i]["partitions"][0];
    ok &= SameValues(fides::BufferFromNode(*back, p["fields"][0], "values"),
                     std::vector<float>(8, nm == "fluid" ? 1.f : 2.f),
                     "collection: " + nm);
  }
  ok &= Check(sawVapor, "collection: vapor present");
  return ok;
}

bool TestSchemaAndErrors()
{
  bool ok = true;
  {
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    const int64_t dims[3] = { 3, 2, 2 };
    const double origin[3] = { 0.0, 0.0, 0.0 };
    const double spacing[3] = { 1.0, 1.0, 1.0 };
    part["coordinate_system/type"] = "uniform";
    part["coordinate_system/dims"].set(dims, 3);
    part["coordinate_system/origin"].set(origin, 3);
    part["coordinate_system/spacing"].set(spacing, 3);
    part["cell_set/type"] = "structured";
    const std::string schema = fides::io::DataSetWriter::GenerateSchema(b);
    ok &= Check(schema.find("uniform_point_coordinates") != std::string::npos &&
                  schema.find("\"structured\"") != std::string::npos,
                "schema: uniform structured keys present");
  }
  auto expectThrow = [&](const char* label, auto build) {
    fides::OutputBuilder b;
    build(b);
    bool threw = false;
    try
    {
      fides::io::DataSetWriter writer(std::string("ir-writer-bad-") + label + ".bp");
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception&)
    {
      threw = true;
    }
    ok &= Check(threw, std::string("errors: ") + label + " throws");
  };
  expectThrow("composite", [](fides::OutputBuilder& b) {
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "composite";
    b.BindBuffer(part["coordinate_system"], "x_values", WrapVec<float>({ 0.f, 1.f }));
    b.BindBuffer(part["coordinate_system"], "y_values", WrapVec<float>({ 0.f, 1.f }));
    b.BindBuffer(part["coordinate_system"], "z_values", WrapVec<float>({ 0.f, 1.f }));
    part["cell_set/type"] = "single_type";
    part["cell_set/shape"] = "line";
    part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(2);
    b.BindBuffer(part["cell_set"], "connectivity", WrapVec<int64_t>({ 0, 1 }));
  });
  expectThrow("fusion", [](fides::OutputBuilder& b) {
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "fides/xgc";
    part["cell_set/type"] = "fides/xgc";
  });
  expectThrow("uniform-zero-dims", [](fides::OutputBuilder& b) {
    conduit::Node& part = b.AddPartition(b.AddItem());
    const int64_t dims[3] = { 0, 0, 0 };
    const double origin[3] = { 0.0, 0.0, 0.0 };
    const double spacing[3] = { 1.0, 1.0, 1.0 };
    part["coordinate_system/type"] = "uniform";
    part["coordinate_system/dims"].set(dims, 3);
    part["coordinate_system/origin"].set(origin, 3);
    part["coordinate_system/spacing"].set(spacing, 3);
    part["cell_set/type"] = "structured";
  });
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif
  bool ok = true;
  try
  {
    ok &= TestUniform();
    ok &= TestRectilinear();
    ok &= TestStructuredStart();
    ok &= TestSingleType();
    ok &= TestExplicit();
    ok &= TestPolyData();
    ok &= TestCollection();
    ok &= TestSchemaAndErrors();
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAIL: exception: " << e.what() << std::endl;
    ok = false;
  }
  if (ok)
  {
    std::cout << "test-ir-writer-roundtrip passed" << std::endl;
  }
  else
  {
    std::cerr << "test-ir-writer-roundtrip FAILED" << std::endl;
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
