//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Unit test for fides::FromViskores. Each subtest builds a Viskores
// PartitionedDataSet of a particular shape, runs it through
// FromViskores, and inspects the resulting OutputBuilder's IR.

#include "TestUtilities.h"

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/IRDecode.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleConstant.h>
#include <viskores/cont/ArrayHandleIndex.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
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

#include <cstring>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

using fides_test::Check;

const conduit::Node& OnePartition(const fides::OutputBuilder& b)
{
  const conduit::Node& n = b.GetOutputNode();
  return n["items"][0]["partitions"][0];
}

bool TestUniform()
{
  viskores::Id3 dims(4, 3, 2);
  viskores::Vec3f origin(1.0f, 2.0f, 3.0f);
  viskores::Vec3f spacing(0.5f, 0.75f, 1.0f);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, origin, spacing);

  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> values(nPts, 1.5f);
  ds.AddPointField("rho", values);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);

  const conduit::Node& p = OnePartition(builder);
  bool ok = true;
  ok &= Check(p["geometry/space/family"].as_string() == "H1" &&
                p["geometry/space/order"].to_int32() == 1,
              "geometry H1 of order 1");
  if (!Check(fides::IsArrayDescriptor(p["geometry"], "values") &&
               p["geometry/values/kind"].as_string() == "uniform",
             "uniform type"))
  {
    return false;
  }
  const conduit::Node& geom = p["geometry/values"];
  ok &= Check(geom["dtype"].as_string() == "float64" && geom["num_tuples"].to_int64() == 24 &&
                geom["num_components"].to_int64() == 3,
              "uniform: 24 float64 points");
  const int64_t* d = geom["dims"].as_int64_ptr();
  ok &= Check(d[0] == 4 && d[1] == 3 && d[2] == 2, "uniform dims");
  const double* o = geom["origin"].as_double_ptr();
  ok &= Check(o[0] == 1.0 && o[1] == 2.0 && o[2] == 3.0, "uniform origin");
  const double* s = geom["spacing"].as_double_ptr();
  ok &= Check(s[0] == 0.5 && s[1] == 0.75 && s[2] == 1.0, "uniform spacing");
  if (!Check(p["cells"].number_of_children() == 1 && p["cells"][0].has_child("structured"),
             "structured cells"))
  {
    return false;
  }
  ok &= Check(p["cells"][0]["shape"].as_string() == "hexahedron", "structured: hexahedra");
  const int64_t* cd = p["cells"][0]["structured/dims"].as_int64_ptr();
  ok &= Check(cd[0] == 4 && cd[1] == 3 && cd[2] == 2, "structured dims");
  ok &= Check(p.has_path("fields") && p["fields"].number_of_children() == 1, "one field");
  ok &= Check(p["fields"][0]["name"].as_string() == "rho", "field name");
  ok &= Check(p["fields"][0]["space/family"].as_string() == "H1" &&
                p["fields"][0]["space/order"].to_int32() == 1,
              "field assoc");
  return ok;
}

bool TestRectilinear()
{
  std::vector<viskores::FloatDefault> x = { 0.0f, 0.5f, 1.0f, 1.5f, 2.0f };
  std::vector<viskores::FloatDefault> y = { 0.0f, 1.0f, 2.0f, 3.0f };
  std::vector<viskores::FloatDefault> z = { 0.0f, 0.25f, 0.5f };
  auto ds = viskores::cont::DataSetBuilderRectilinear::Create(x, y, z);
  size_t nCells = static_cast<size_t>(ds.GetNumberOfCells());
  std::vector<viskores::FloatDefault> p(nCells, 101.3f);
  ds.AddCellField("p", p);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);

  const conduit::Node& part = OnePartition(builder);
  bool ok = true;
  if (!Check(fides::IsArrayDescriptor(part["geometry"], "values") &&
               part["geometry/values/kind"].as_string() == "cartesian" &&
               part["geometry/values/axes"].number_of_children() == 3,
             "rectilinear type"))
  {
    return false;
  }
  const conduit::Node& axes = part["geometry/values/axes"];
  ok &= Check(axes[0]["values"].dtype().number_of_elements() == 5, "x len");
  ok &= Check(axes[1]["values"].dtype().number_of_elements() == 4, "y len");
  ok &= Check(axes[2]["values"].dtype().number_of_elements() == 3, "z len");
  ok &= Check(part["geometry/values/num_tuples"].to_int64() == 60, "rectilinear: 60 points");
  ok &= Check(part["cells"].number_of_children() == 1 && part["cells"][0].has_child("structured"),
              "structured cells");
  ok &= Check(
    part["fields"].number_of_children() == 1 &&
      part["fields"][0]["space/family"].as_string() == "L2" &&
      part["fields"][0]["space/order"].to_int32() == 0 &&
      part["fields"][0]["cell_blocks"].number_of_children() == 1 &&
      fides::BufferFromNode(builder, part["fields"][0]["cell_blocks"][0], "values").NumValues ==
        nCells,
    "cell field");
  return ok;
}

bool TestSingleType()
{
  // 2 triangles sharing an edge; CellSetSingleType built manually since
  // DataSetBuilderExplicit always produces CellSetExplicit.
  std::vector<viskores::Vec3f> coords = {
    { 0.0f, 0.0f, 0.0f }, { 1.0f, 0.0f, 0.0f }, { 1.0f, 1.0f, 0.0f }, { 0.0f, 1.0f, 0.0f }
  };
  std::vector<viskores::Id> conn = { 0, 1, 2, 0, 2, 3 };
  auto coordHandle = viskores::cont::make_ArrayHandle(coords, viskores::CopyFlag::On);
  auto connHandle = viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On);
  viskores::cont::CellSetSingleType<> cellSet;
  cellSet.Fill(
    static_cast<viskores::Id>(coords.size()), viskores::CELL_SHAPE_TRIANGLE, 3, connHandle);

  viskores::cont::DataSet ds;
  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", coordHandle));
  ds.SetCellSet(cellSet);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob);

  const conduit::Node& part = OnePartition(ob);
  bool ok = true;
  ok &=
    Check(part.has_path("geometry/values") && !fides::IsArrayDescriptor(part["geometry"], "values"),
          "explicit array coords");
  ok &= Check(part["geometry"].has_child("values_num_components") &&
                part["geometry/values_num_components"].to_int32() == 3,
              "vec3 coords");
  if (!Check(part["cells"].number_of_children() == 1 && !part["cells"][0].has_child("structured") &&
               !part["cells"][0].has_child("offsets"),
             "single-type cells"))
  {
    return false;
  }
  const conduit::Node& entry = part["cells"][0];
  ok &= Check(entry["shape"].as_string() == "triangle", "triangle shape");
  ok &= Check(entry.has_child("connectivity_num_components") &&
                entry["connectivity_num_components"].to_int32() == 3,
              "3 verts/cell");
  ok &= Check(entry["connectivity"].dtype().number_of_elements() == 6, "conn length");
  return ok;
}

bool TestExplicitMixed()
{
  // 1 triangle + 1 quad sharing two vertices.
  std::vector<viskores::Vec3f> coords = { { 0.0f, 0.0f, 0.0f },
                                          { 1.0f, 0.0f, 0.0f },
                                          { 1.0f, 1.0f, 0.0f },
                                          { 0.0f, 1.0f, 0.0f },
                                          { 2.0f, 0.0f, 0.0f } };
  std::vector<viskores::UInt8> shapes = { viskores::CELL_SHAPE_TRIANGLE,
                                          viskores::CELL_SHAPE_QUAD };
  std::vector<viskores::IdComponent> numInds = { 3, 4 };
  std::vector<viskores::Id> connectivity = { 0, 1, 4, 0, 1, 2, 3 };
  auto ds = viskores::cont::DataSetBuilderExplicit::Create(coords, shapes, numInds, connectivity);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob);

  const conduit::Node& part = OnePartition(ob);
  bool ok = true;
  if (!Check(part["cells"].number_of_children() == 1 &&
               part["cells"][0]["shape"].as_string() == "mixed",
             "explicit cells"))
  {
    return false;
  }
  const conduit::Node& entry = part["cells"][0];
  ok &= Check(entry["cell_types"].dtype().number_of_elements() == 2, "2 cell types");
  ok &= Check(entry["offsets"].dtype().number_of_elements() == 3, "offsets: one per cell, + 1");
  // The offsets of cells of 3 and 4 points.
  const fides::Buffer offsets = fides::BufferFromNode(ob, entry, "offsets");
  ok &= Check(offsets.Type == fides::DataType::Int64 && offsets.GetValue<int64_t>(0) == 0 &&
                offsets.GetValue<int64_t>(1) == 3 && offsets.GetValue<int64_t>(2) == 7,
              "offsets values");
  ok &= Check(entry["connectivity"].dtype().number_of_elements() == 7, "conn length");
  return ok;
}

bool TestMultiplePartitions()
{
  auto ds1 = viskores::cont::DataSetBuilderUniform::Create(
    viskores::Id3(3, 3, 3), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
  auto ds2 = viskores::cont::DataSetBuilderUniform::Create(
    viskores::Id3(2, 2, 2), viskores::Vec3f(3.0f), viskores::Vec3f(0.5f));

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds1);
  pds.AppendPartition(ds2);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob);

  const conduit::Node& n = ob.GetOutputNode();
  bool ok = true;
  ok &= Check(n.has_path("items") && n["items"].number_of_children() == 1, "one item");
  const conduit::Node& parts = n["items"][0]["partitions"];
  ok &= Check(parts.number_of_children() == 2, "two partitions");
  const double* o0 = parts[0]["geometry/values/origin"].as_double_ptr();
  const double* o1 = parts[1]["geometry/values/origin"].as_double_ptr();
  ok &= Check(o0[0] == 0.0 && o1[0] == 3.0, "distinct partition origins");
  return ok;
}

bool TestEmptyPartitionsSkipped()
{
  viskores::cont::DataSet empty;
  auto ds = viskores::cont::DataSetBuilderUniform::Create(
    viskores::Id3(3, 3, 3), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(empty);
  pds.AppendPartition(ds);
  pds.AppendPartition(empty);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob);

  const conduit::Node& n = ob.GetOutputNode();
  return Check(n["items"][0]["partitions"].number_of_children() == 1, "empty partitions skipped");
}

bool TestFieldFilter()
{
  auto ds = viskores::cont::DataSetBuilderUniform::Create(
    viskores::Id3(2, 2, 2), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
  size_t nPts = static_cast<size_t>(ds.GetNumberOfPoints());
  std::vector<viskores::FloatDefault> a(nPts, 1.0f);
  std::vector<viskores::FloatDefault> b(nPts, 2.0f);
  ds.AddPointField("rho", a);
  ds.AddPointField("temp", b);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob, { "rho" });

  const conduit::Node& part = OnePartition(ob);
  bool ok = true;
  ok &= Check(part["fields"].number_of_children() == 1, "filtered to one field");
  ok &= Check(part["fields"][0]["name"].as_string() == "rho", "kept rho, dropped temp");
  return ok;
}

/// A (3,2,2) uniform point lattice under two hexahedra stored as an
/// unstructured (single type) cell set: what a filter such as Threshold
/// leaves behind on an image.
viskores::cont::DataSet UniformPointsWithHexCells()
{
  viskores::cont::DataSet ds;
  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
    "coords",
    viskores::cont::ArrayHandleUniformPointCoordinates(viskores::Id3(3, 2, 2),
                                                       viskores::Vec3f(1.0f, 2.0f, 3.0f),
                                                       viskores::Vec3f(0.5f, 1.0f, 2.0f))));
  std::vector<viskores::Id> conn = { 0, 1, 4, 3, 6, 7, 10, 9, 1, 2, 5, 4, 7, 8, 11, 10 };
  viskores::cont::CellSetSingleType<> cells;
  cells.Fill(12,
             viskores::CELL_SHAPE_HEXAHEDRON,
             8,
             viskores::cont::make_ArrayHandle(conn, viskores::CopyFlag::On));
  ds.SetCellSet(cells);
  return ds;
}

// Implicit coordinates only exist with structured cells in the file
// format: under unstructured cells the points must come out as "array".
bool TestUniformPointsUnstructuredCells()
{
  auto ds = UniformPointsWithHexCells();
  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);

  const conduit::Node& part = OnePartition(builder);
  bool ok = true;
  ok &= Check(part["cells"].number_of_children() == 1 &&
                part["cells"][0]["shape"].as_string() == "hexahedron" &&
                !part["cells"][0].has_child("structured"),
              "implicit+unstructured: cells");
  ok &= Check(!fides::IsArrayDescriptor(part["geometry"], "values"),
              "implicit+unstructured: points materialized as array");
  fides::Buffer pts = fides::BufferFromNode(builder, part["geometry"], "values");
  ok &= Check(pts.IsValid() && pts.NumValues == 12 && pts.NumComponents == 3,
              "implicit+unstructured: 12 xyz points");
  if (ok)
  {
    // Point 5 is (i=2, j=1, k=0): origin + index * spacing.
    const viskores::FloatDefault* p = pts.GetPointer<viskores::FloatDefault>();
    ok &=
      Check(p[15] == 2.0f && p[16] == 3.0f && p[17] == 3.0f, "implicit+unstructured: point values");
    // Point 11 is (2, 1, 1).
    ok &=
      Check(p[33] == 2.0f && p[34] == 3.0f && p[35] == 5.0f, "implicit+unstructured: last point");
  }
  return ok;
}

// Whole-dataset fields are recorded with their space, whole_dataset (and
// never an error). Implicit-storage arrays are extracted by copying.
bool TestFieldAssociationsAndImplicitStorage()
{
  auto ds = viskores::cont::DataSetBuilderUniform::Create(
    viskores::Id3(2, 2, 2), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
  std::vector<viskores::FloatDefault> rho(8, 1.0f);
  ds.AddPointField("rho", rho);
  ds.AddField(viskores::cont::Field(
    "meta",
    viskores::cont::Field::Association::WholeDataSet,
    viskores::cont::make_ArrayHandleMove(std::vector<viskores::Float64>{ 42.0 })));
  ds.AddPointField("constant", viskores::cont::ArrayHandleConstant<viskores::Float64>(7.0, 8));
  ds.AddPointField("index", viskores::cont::ArrayHandleIndex(8));

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  bool ok = true;
  fides::OutputBuilder builder;
  try
  {
    fides::FromViskores(pds, builder);
  }
  catch (const std::exception& e)
  {
    return Check(false, std::string("associations: FromViskores threw: ") + e.what());
  }
  const conduit::Node& part = OnePartition(builder);
  bool sawRho = false;
  const conduit::Node* meta = nullptr;
  const conduit::Node* constant = nullptr;
  const conduit::Node* index = nullptr;
  for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
  {
    const conduit::Node& f = part["fields"][k];
    const std::string name = f["name"].as_string();
    sawRho |= name == "rho";
    if (name == "meta")
    {
      meta = &f;
    }
    if (name == "constant")
    {
      constant = &f;
    }
    if (name == "index")
    {
      index = &f;
    }
  }
  ok &= Check(sawRho, "associations: point field kept");
  ok &= Check(meta != nullptr && (*meta)["space/family"].as_string() == "whole_dataset",
              "associations: whole-dataset field recorded as whole_dataset");
  if (meta)
  {
    fides::Buffer m = fides::BufferFromNode(builder, *meta, "values");
    ok &= Check(m.IsValid() && m.NumValues == 1 && m.GetValue<double>(0) == 42.0,
                "associations: whole-dataset field values");
  }
  ok &= Check(constant != nullptr && index != nullptr, "implicit storage: fields extracted");
  if (constant && index)
  {
    fides::Buffer c = fides::BufferFromNode(builder, *constant, "values");
    fides::Buffer i = fides::BufferFromNode(builder, *index, "values");
    ok &= Check(c.IsValid() && c.NumValues == 8 && c.GetValue<double>(5) == 7.0,
                "implicit storage: constant values");
    ok &= Check(i.IsValid() && i.NumValues == 8 && i.GetValue<viskores::Id>(5) == 5,
                "implicit storage: index values");
  }
  return ok;
}

// A block of a larger grid: the cell set's global point index start goes to
// cells/0/structured/start and the uniform origin is the block's own, so
// that ToViskores gives back the block it was handed.
bool TestStructuredStart()
{
  bool ok = true;
  const viskores::Id3 dims(4, 3, 2);
  const viskores::Vec3f blockOrigin(12.0f, 2.0f, 3.0f);
  const viskores::Vec3f spacing(0.5f, 0.75f, 1.0f);
  const viskores::Id3 start(4, 0, 6);
  auto ds = viskores::cont::DataSetBuilderUniform::Create(dims, blockOrigin, spacing);
  auto cells = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
  cells.SetGlobalPointIndexStart(start);
  ds.SetCellSet(cells);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);
  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);

  const conduit::Node& p = OnePartition(builder);
  const bool hasStart =
    p["cells"].number_of_children() == 1 && p["cells"][0].has_path("structured/start");
  ok &= Check(hasStart, "start: cells/0/structured/start emitted");
  if (hasStart)
  {
    const int64_t* s = p["cells"][0]["structured/start"].as_int64_ptr();
    ok &= Check(s[0] == 4 && s[1] == 0 && s[2] == 6, "start: values");
  }
  const double* o = p["geometry/values/origin"].as_double_ptr();
  ok &= Check(o[0] == 12.0 && o[1] == 2.0 && o[2] == 3.0, "start: origin is the block's");

  // And back: the same block origin and start.
  auto back = fides::ToViskores(builder).GetPartition(0);
  auto coords = back.GetCoordinateSystem()
                  .GetData()
                  .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
  ok &= Check(coords.ReadPortal().GetOrigin() == blockOrigin, "start: block origin restored");
  ok &= Check(back.GetCellSet()
                  .AsCellSet<viskores::cont::CellSetStructured<3>>()
                  .GetGlobalPointIndexStart() == start,
              "start: global point index start restored");
  return ok;
}

// Rectilinear axes keep their type (float or double) instead of being
// expanded into explicit points, and multi-component arrays that already
// sit in one flat buffer are shared, not copied.
bool TestRectilinearDoubleAndFlatVectors()
{
  bool ok = true;
  // Built by hand: DataSetBuilderRectilinear converts its axes to FloatDefault.
  auto axis = [](std::vector<viskores::Float64> values) {
    return viskores::cont::make_ArrayHandle(values, viskores::CopyFlag::On);
  };
  viskores::cont::DataSet ds;
  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
    "coords",
    viskores::cont::make_ArrayHandleCartesianProduct(
      axis({ 0.0, 0.5, 1.0 }), axis({ 0.0, 1.0 }), axis({ 0.0, 0.25 }))));
  viskores::cont::CellSetStructured<3> cells;
  cells.SetPointDimensions(viskores::Id3(3, 2, 2));
  ds.SetCellSet(cells);

  // A Vec<float, 4> field in basic storage and a runtime-vec field.
  std::vector<viskores::Vec<viskores::Float32, 4>> vec4(12, { 1.f, 2.f, 3.f, 4.f });
  auto vec4Handle = viskores::cont::make_ArrayHandle(vec4, viskores::CopyFlag::On);
  ds.AddPointField("vec4", vec4Handle);
  viskores::cont::ArrayHandleBasic<viskores::Float64> flat;
  flat.Allocate(36);
  for (viskores::Id i = 0; i < 36; ++i)
  {
    flat.WritePortal().Set(i, static_cast<viskores::Float64>(i));
  }
  ds.AddPointField("runtime", viskores::cont::ArrayHandleRuntimeVec<viskores::Float64>(3, flat));

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);
  fides::OutputBuilder builder;
  fides::FromViskores(pds, builder);

  const conduit::Node& p = OnePartition(builder);
  if (!Check(fides::IsArrayDescriptor(p["geometry"], "values") &&
               p["geometry/values/kind"].as_string() == "cartesian",
             "double rectilinear stays rectilinear"))
  {
    return false;
  }
  ok &= Check(p["geometry/values/dtype"].as_string() == "float64",
              "double rectilinear: float64 points");
  fides::Buffer xs = fides::BufferFromNode(builder, p["geometry/values/axes"][0], "values");
  ok &= Check(xs.IsValid() && xs.Type == fides::DataType::Float64 && xs.NumValues == 3,
              "double rectilinear: float64 axis");

  for (conduit::index_t k = 0; k < p["fields"].number_of_children(); ++k)
  {
    const conduit::Node& f = p["fields"][k];
    fides::Buffer values = fides::BufferFromNode(builder, f, "values");
    if (f["name"].as_string() == "vec4")
    {
      ok &= Check(values.NumComponents == 4 && values.NumValues == 12, "vec4: shape");
      ok &=
        Check(values.GetPointer<float>() ==
                reinterpret_cast<const float*>(
                  viskores::cont::ArrayHandleBasic<viskores::Vec<viskores::Float32, 4>>(vec4Handle)
                    .GetReadPointer()),
              "vec4: shared with the Viskores array");
    }
    else if (f["name"].as_string() == "runtime")
    {
      ok &= Check(values.NumComponents == 3 && values.NumValues == 12, "runtime vec: shape");
      ok &= Check(values.GetPointer<double>() == flat.GetReadPointer(),
                  "runtime vec: shared with the Viskores array");
    }
  }
  return ok;
}

// ToViskores reads the dims / origin / spacing / start triples with the
// layout their Conduit leaves declare: strided, offset or byte-swapped.
bool TestStridedTriplesToViskores()
{
  bool ok = true;
  // The partition's own origin (the global origin + start * spacing).
  std::vector<double> origin = { 12.0, -99.0, 20.0, -99.0, 42.0, -99.0 };
  std::vector<int64_t> dims = { 3, -1, 2, -1, 2, -1 };
  std::vector<int64_t> start = { -7, 4, -7, 0, -7, 6 };

  fides::OutputBuilder builder;
  conduit::Node& part = builder.AddPartition(builder.AddItem());
  part["geometry/space/family"] = "H1";
  part["geometry/space/order"] = static_cast<conduit::int32>(1);
  conduit::Node& values = part["geometry/values"];
  values["kind"] = "uniform";
  values["dtype"] = "float64";
  values["num_tuples"] = static_cast<conduit::int64>(12);
  values["num_components"] = static_cast<conduit::int64>(3);
  values["dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                              static_cast<void*>(dims.data()));
  values["origin"].set_external(conduit::DataType::float64(3, 0, 2 * sizeof(double)),
                                static_cast<void*>(origin.data()));
  values["spacing"].set(std::vector<double>{ 0.5, 1.0, 2.0 });
  if (conduit::Endianness::machine_is_little_endian())
  {
    values["spacing"].endian_swap_to_big();
  }
  else
  {
    values["spacing"].endian_swap_to_little();
  }
  conduit::Node& list = part["cells"];
  list.set(conduit::DataType::list());
  conduit::Node& entry = list.append();
  entry["shape"] = "hexahedron";
  entry["structured/dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                                        static_cast<void*>(dims.data()));
  entry["structured/start"].set_external(
    conduit::DataType::int64(3, sizeof(int64_t), 2 * sizeof(int64_t)),
    static_cast<void*>(start.data()));

  auto ds = fides::ToViskores(builder).GetPartition(0);
  auto cells = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
  ok &= Check(cells.GetPointDimensions() == viskores::Id3(3, 2, 2), "triples: dims");
  ok &= Check(cells.GetGlobalPointIndexStart() == viskores::Id3(4, 0, 6), "triples: start");
  auto coords = ds.GetCoordinateSystem()
                  .GetData()
                  .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
  // The block's own origin, as the IR gives it.
  ok &= Check(coords.ReadPortal().GetOrigin() == viskores::Vec3f(12.0f, 20.0f, 42.0f),
              "triples: origin");
  ok &= Check(coords.ReadPortal().GetSpacing() == viskores::Vec3f(0.5f, 1.0f, 2.0f),
              "triples: byte-swapped spacing");
  return ok;
}

} // anonymous namespace

// --- FromViskores -> DataSetWriter (BP5) -> DataSetReader -> ToViskores --

/// Three points at x offset \c x; with \c cells, one triangle on them
/// (single-type or explicit). Fields: the point field "pf" everywhere, the
/// cell field "cf" (no values without cells), the point field "only0" and
/// the whole-dataset field "summary" when asked for.
viskores::cont::DataSet TriangleOrPoints(double x,
                                         bool cells,
                                         bool singleType,
                                         bool only0,
                                         bool summary)
{
  viskores::cont::DataSet ds;
  const auto fx = static_cast<viskores::FloatDefault>(x);
  std::vector<viskores::Vec3f> points{ { fx, 0, 0 }, { fx + 1, 0, 0 }, { fx, 1, 0 } };
  ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
    "coords", viskores::cont::make_ArrayHandle(points, viskores::CopyFlag::On)));
  const std::vector<viskores::Id> connVec =
    cells ? std::vector<viskores::Id>{ 0, 1, 2 } : std::vector<viskores::Id>{};
  auto conn = viskores::cont::make_ArrayHandle(connVec, viskores::CopyFlag::On);
  if (singleType)
  {
    viskores::cont::CellSetSingleType<> cellSet;
    cellSet.Fill(3, viskores::CELL_SHAPE_TRIANGLE, 3, conn);
    ds.SetCellSet(cellSet);
  }
  else
  {
    const std::vector<viskores::UInt8> shapes = cells
      ? std::vector<viskores::UInt8>{ viskores::CELL_SHAPE_TRIANGLE }
      : std::vector<viskores::UInt8>{};
    const std::vector<viskores::Id> offsets =
      cells ? std::vector<viskores::Id>{ 0, 3 } : std::vector<viskores::Id>{ 0 };
    viskores::cont::CellSetExplicit<> cellSet;
    cellSet.Fill(3,
                 viskores::cont::make_ArrayHandle(shapes, viskores::CopyFlag::On),
                 conn,
                 viskores::cont::make_ArrayHandle(offsets, viskores::CopyFlag::On));
    ds.SetCellSet(cellSet);
  }
  ds.AddPointField("pf", std::vector<viskores::Float64>{ x + 1, x + 2, x + 3 });
  ds.AddCellField("cf",
                  cells ? std::vector<viskores::Float32>{ 7.f } : std::vector<viskores::Float32>{});
  if (only0)
  {
    ds.AddPointField("only0", std::vector<viskores::Float64>{ 4., 5., 6. });
  }
  if (summary)
  {
    ds.AddField(viskores::cont::make_Field("summary",
                                           viskores::cont::Field::Association::WholeDataSet,
                                           std::vector<viskores::Int32>{ 42, 43 },
                                           viskores::CopyFlag::On));
  }
  return ds;
}

/// The values of a field as doubles, or an empty vector when it is absent.
bool FieldValues(const viskores::cont::DataSet& ds,
                 const std::string& name,
                 viskores::cont::Field::Association association,
                 std::vector<double>& values)
{
  values.clear();
  if (!ds.HasField(name, association))
  {
    return false;
  }
  viskores::cont::ArrayHandle<viskores::Float64> converted;
  viskores::cont::ArrayCopyShallowIfPossible(ds.GetField(name, association).GetData(), converted);
  auto portal = converted.ReadPortal();
  for (viskores::Id i = 0; i < portal.GetNumberOfValues(); ++i)
  {
    values.push_back(portal.Get(i));
  }
  return true;
}

/// FromViskores -> DataSetWriter (BP5) -> DataSetReader -> ToViskores of a
/// partitioned data set whose second partition has points but no cells,
/// with a point field on the first partition only and a whole-dataset field
/// on the second only. The partition without cells reads back with its
/// points and no cells; its empty cell field reads back as an empty field;
/// the fields that one partition lacks read back on the other only (write
/// rules 3 and 7 in fides/internal/FidesWriter.h). Viskores has no polydata
/// cell set, so FromViskores never records one; the polydata case is in
/// test-ir-writer-roundtrip.
bool TestPointsWithoutCellsRoundTrip()
{
  bool ok = true;
  for (const bool singleType : { true, false })
  {
    const std::string label =
      std::string("viskores round trip (") + (singleType ? "single" : "explicit") + ")";
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(TriangleOrPoints(0., true, singleType, true, false));
    pds.AppendPartition(TriangleOrPoints(10., false, singleType, false, true));

    fides::OutputBuilder ir;
    fides::FromViskores(pds, ir);
    const std::string fname =
      std::string("from-viskores-no-cells-") + (singleType ? "single" : "explicit") + ".bp";
    fides_test::RemoveBP(fname);
    {
      fides::io::DataSetWriter writer(fname, "BP5");
      writer.BeginStep();
      writer.Write(ir);
      writer.EndStep();
      writer.Close();
    }
    fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
    const std::unordered_map<std::string, std::string> paths{ { "source", fname } };
    auto back = reader.ReadDataSet(paths, fides::metadata::MetaData());
    const viskores::cont::PartitionedDataSet out = fides::ToViskores(*back);
    if (!Check(out.GetNumberOfPartitions() == 2, label + ": two partitions"))
    {
      ok = false;
      continue;
    }
    using Assoc = viskores::cont::Field::Association;
    std::vector<double> v;
    for (viskores::Id p = 0; p < 2; ++p)
    {
      const std::string where = label + " partition " + std::to_string(p);
      const viskores::cont::DataSet& ds = out.GetPartition(p);
      const double x = 10. * static_cast<double>(p);
      ok &= Check(ds.GetNumberOfPoints() == 3, where + ": 3 points");
      ok &= Check(ds.GetNumberOfCells() == (p == 0 ? 1 : 0), where + ": cells");
      ok &= Check(FieldValues(ds, "pf", Assoc::Points, v) &&
                    v == std::vector<double>{ x + 1, x + 2, x + 3 },
                  where + ": pf");
      ok &= Check(FieldValues(ds, "cf", Assoc::Cells, v) &&
                    v == (p == 0 ? std::vector<double>{ 7. } : std::vector<double>{}),
                  where + ": cf (empty on the partition without cells)");
      const bool hasOnly0 = FieldValues(ds, "only0", Assoc::Points, v);
      ok &= Check(hasOnly0 == (p == 0), where + ": only0 on partition 0 only");
      ok &= Check(!hasOnly0 || v == std::vector<double>{ 4., 5., 6. }, where + ": only0 values");
      const bool hasSummary = FieldValues(ds, "summary", Assoc::WholeDataSet, v);
      ok &= Check(hasSummary == (p == 1), where + ": summary on partition 1 only");
      ok &= Check(!hasSummary || v == std::vector<double>{ 42., 43. }, where + ": summary values");
    }
    if (singleType)
    {
      ok &= Check(out.GetPartition(1).GetCellSet().IsType<viskores::cont::CellSetSingleType<>>(),
                  label + ": the partition without cells is single-type");
    }
  }
  return ok;
}

int main(int argc, char* argv[])
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  (void)argc;
  (void)argv;
  bool ok = true;
  ok &= TestUniform();
  ok &= TestRectilinear();
  ok &= TestSingleType();
  ok &= TestExplicitMixed();
  ok &= TestMultiplePartitions();
  ok &= TestEmptyPartitionsSkipped();
  ok &= TestFieldFilter();
  ok &= TestUniformPointsUnstructuredCells();
  ok &= TestFieldAssociationsAndImplicitStorage();
  ok &= TestStructuredStart();
  ok &= TestRectilinearDoubleAndFlatVectors();
  ok &= TestStridedTriplesToViskores();
  ok &= TestPointsWithoutCellsRoundTrip();
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  if (!ok)
  {
    std::cerr << "test-from-viskores: failures detected" << std::endl;
    return 1;
  }
  std::cout << "test-from-viskores: all tests passed" << std::endl;
  return 0;
}
