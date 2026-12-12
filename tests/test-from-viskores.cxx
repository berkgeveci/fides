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
  ok &= Check(p["coordinate_system/type"].as_string() == "uniform", "uniform type");
  const int64_t* d = p["coordinate_system/dims"].as_int64_ptr();
  ok &= Check(d[0] == 4 && d[1] == 3 && d[2] == 2, "uniform dims");
  const double* o = p["coordinate_system/origin"].as_double_ptr();
  ok &= Check(o[0] == 1.0 && o[1] == 2.0 && o[2] == 3.0, "uniform origin");
  const double* s = p["coordinate_system/spacing"].as_double_ptr();
  ok &= Check(s[0] == 0.5 && s[1] == 0.75 && s[2] == 1.0, "uniform spacing");
  ok &= Check(p["cell_set/type"].as_string() == "structured", "structured cells");
  const int64_t* cd = p["cell_set/dims"].as_int64_ptr();
  ok &= Check(cd[0] == 4 && cd[1] == 3 && cd[2] == 2, "structured dims");
  ok &= Check(p.has_path("fields") && p["fields"].number_of_children() == 1, "one field");
  ok &= Check(p["fields"][0]["name"].as_string() == "rho", "field name");
  ok &= Check(p["fields"][0]["association"].as_string() == "points", "field assoc");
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
  ok &= Check(part["coordinate_system/type"].as_string() == "rectilinear", "rectilinear type");
  ok &= Check(part["coordinate_system/x_values"].dtype().number_of_elements() == 5, "x len");
  ok &= Check(part["coordinate_system/y_values"].dtype().number_of_elements() == 4, "y len");
  ok &= Check(part["coordinate_system/z_values"].dtype().number_of_elements() == 3, "z len");
  ok &= Check(part["cell_set/type"].as_string() == "structured", "structured cells");
  ok &= Check(part["fields"].number_of_children() == 1 &&
                part["fields"][0]["association"].as_string() == "cells",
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
  ok &= Check(part["coordinate_system/type"].as_string() == "array", "explicit array coords");
  ok &= Check(part["coordinate_system"].has_child("values_num_components") &&
                part["coordinate_system/values_num_components"].to_int32() == 3,
              "vec3 coords");
  if (!Check(part["cell_set/type"].as_string() == "single_type", "single-type cells"))
  {
    return false;
  }
  ok &= Check(part["cell_set/shape"].as_string() == "triangle", "triangle shape");
  ok &= Check(part["cell_set/verts_per_cell"].to_int32() == 3, "3 verts/cell");
  ok &= Check(part["cell_set/connectivity"].dtype().number_of_elements() == 6, "conn length");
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
  viskores::cont::DataSetBuilderExplicit builder;
  auto ds = builder.Create(coords, shapes, numInds, connectivity);

  viskores::cont::PartitionedDataSet pds;
  pds.AppendPartition(ds);

  fides::OutputBuilder ob;
  fides::FromViskores(pds, ob);

  const conduit::Node& part = OnePartition(ob);
  bool ok = true;
  ok &= Check(part["cell_set/type"].as_string() == "explicit", "explicit cells");
  ok &= Check(part["cell_set/cell_types"].dtype().number_of_elements() == 2, "2 cell types");
  ok &= Check(part["cell_set/number_of_vertices"].dtype().number_of_elements() == 2, "nverts");
  // The schema stores nVerts per cell (3, 4).
  const int32_t* nv = part["cell_set/number_of_vertices"].as_int32_ptr();
  ok &= Check(nv[0] == 3 && nv[1] == 4, "nverts values");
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
  const double* o0 = parts[0]["coordinate_system/origin"].as_double_ptr();
  const double* o1 = parts[1]["coordinate_system/origin"].as_double_ptr();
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
  ok &= Check(part["cell_set/type"].as_string() == "single_type", "implicit+unstructured: cells");
  ok &= Check(part["coordinate_system/type"].as_string() == "array",
              "implicit+unstructured: points materialized as array");
  fides::Buffer pts = fides::BufferFromNode(builder, part["coordinate_system"], "values");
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

// Whole-dataset fields are recorded with their association (and never an
// error). Implicit-storage arrays are extracted by copying.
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
  ok &= Check(meta != nullptr && (*meta)["association"].as_string() == "whole_dataset",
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
// cell_set/start and the uniform origin is recorded as the origin of the
// whole grid, so that ToViskores gives back the block it was handed.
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
  ok &= Check(p.has_path("cell_set/start"), "start: cell_set/start emitted");
  if (p.has_path("cell_set/start"))
  {
    const int64_t* s = p["cell_set/start"].as_int64_ptr();
    ok &= Check(s[0] == 4 && s[1] == 0 && s[2] == 6, "start: values");
  }
  const double* o = p["coordinate_system/origin"].as_double_ptr();
  ok &= Check(o[0] == 10.0 && o[1] == 2.0 && o[2] == -3.0,
              "start: origin is the whole grid's (block origin - start * spacing)");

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
  ok &= Check(p["coordinate_system/type"].as_string() == "rectilinear",
              "double rectilinear stays rectilinear");
  fides::Buffer xs = fides::BufferFromNode(builder, p["coordinate_system"], "x_values");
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
  std::vector<double> origin = { 10.0, -99.0, 20.0, -99.0, 30.0, -99.0 };
  std::vector<int64_t> dims = { 3, -1, 2, -1, 2, -1 };
  std::vector<int64_t> start = { -7, 4, -7, 0, -7, 6 };

  fides::OutputBuilder builder;
  conduit::Node& part = builder.AddPartition(builder.AddItem());
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                                              static_cast<void*>(dims.data()));
  part["coordinate_system/origin"].set_external(
    conduit::DataType::float64(3, 0, 2 * sizeof(double)), static_cast<void*>(origin.data()));
  part["coordinate_system/spacing"].set(std::vector<double>{ 0.5, 1.0, 2.0 });
  if (conduit::Endianness::machine_is_little_endian())
  {
    part["coordinate_system/spacing"].endian_swap_to_big();
  }
  else
  {
    part["coordinate_system/spacing"].endian_swap_to_little();
  }
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                                     static_cast<void*>(dims.data()));
  part["cell_set/start"].set_external(
    conduit::DataType::int64(3, sizeof(int64_t), 2 * sizeof(int64_t)),
    static_cast<void*>(start.data()));

  auto ds = fides::ToViskores(builder).GetPartition(0);
  auto cells = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
  ok &= Check(cells.GetPointDimensions() == viskores::Id3(3, 2, 2), "triples: dims");
  ok &= Check(cells.GetGlobalPointIndexStart() == viskores::Id3(4, 0, 6), "triples: start");
  auto coords = ds.GetCoordinateSystem()
                  .GetData()
                  .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
  // The block's own origin: the global origin + start * spacing.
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
