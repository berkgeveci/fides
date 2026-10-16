//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Writer-engine semantics driven from hand-built IRs (docs/dev/ir.md):
// non-zero / negative block extents, multi-step writes with per-step time
// and step selection on read, multi-block outputs with partitions of
// different sizes, point and cell fields side by side, the field-filter
// configuration (SetWriteFields / SetWriteAllFields), the rejection of
// mixed-shape items, and partitions without points (dropped) or without a
// field others have (empty blocks, BP5 only). The basic per-shape round
// trips live in test-ir-writer-roundtrip.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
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

const conduit::Node& Part(const fides::OutputBuilder& ir, int i, int j)
{
  return ir.GetOutputNode()["items"][i]["partitions"][j];
}

int NumPartitions(const fides::OutputBuilder& ir, int item = 0)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items") || root["items"].number_of_children() <= item)
  {
    return 0;
  }
  const conduit::Node& it = root["items"][item];
  return it.has_child("partitions") ? static_cast<int>(it["partitions"].number_of_children()) : 0;
}

/// Names of the fields carried by a partition, in IR order.
std::vector<std::string> FieldNames(const conduit::Node& part)
{
  std::vector<std::string> names;
  if (part.has_child("fields"))
  {
    for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
    {
      names.push_back(part["fields"][k]["name"].as_string());
    }
  }
  return names;
}

const conduit::Node* FindField(const conduit::Node& part, const std::string& name)
{
  if (!part.has_child("fields"))
  {
    return nullptr;
  }
  for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
  {
    if (part["fields"][k]["name"].as_string() == name)
    {
      return &part["fields"][k];
    }
  }
  return nullptr;
}

/// Field names reported by ReadMetaData (the schema-level view).
std::set<std::string> MetaDataFieldNames(const fides::metadata::MetaData& md)
{
  std::set<std::string> names;
  if (md.Has(fides::keys::FIELDS()))
  {
    const auto& fields =
      md.Get<fides::metadata::Vector<fides::metadata::FieldInformation>>(fides::keys::FIELDS());
    for (const auto& f : fields.Data)
    {
      names.insert(f.Name);
    }
  }
  return names;
}

bool SameDoubles(const fides::Buffer& a,
                 const std::vector<double>& expected,
                 const std::string& label)
{
  bool ok = Check(a.IsValid(), label + ": buffer valid");
  ok &= Check(a.Type == fides::DataType::Float64, label + ": float64");
  ok &= Check(a.NumValues * static_cast<size_t>(a.NumComponents) == expected.size(),
              label + ": element count");
  if (!ok)
  {
    return false;
  }
  const double* p = a.GetPointer<double>();
  for (size_t i = 0; i < expected.size(); ++i)
  {
    if (p[i] != expected[i])
    {
      return Check(false, label + ": value mismatch at " + std::to_string(i));
    }
  }
  return true;
}

void AddField(fides::OutputBuilder& b,
              conduit::Node& part,
              const std::string& name,
              fides::FieldAssociation assoc,
              std::vector<double> values)
{
  conduit::Node& field = part["fields"].append();
  field["name"] = name;
  field["association"] = fides::FieldAssociationToString(assoc);
  b.BindBuffer(field, "values", WrapVec(std::move(values)));
}

std::vector<double> Ramp(size_t n, double base, double step = 1.0)
{
  std::vector<double> v(n);
  for (size_t i = 0; i < n; ++i)
  {
    v[i] = base + step * static_cast<double>(i);
  }
  return v;
}

/// A uniform block with the given dims / start, one point field ("temperature",
/// base + i) and one cell field ("pressure", 1000 + base + i).
conduit::Node& AddUniformBlock(fides::OutputBuilder& b,
                               conduit::Node& item,
                               const int64_t dims[3],
                               const int64_t start[3],
                               double base)
{
  conduit::Node& part = b.AddPartition(item);
  const double origin[3] = { 1.0, 2.0, 3.0 };
  const double spacing[3] = { 0.5, 0.75, 1.0 };
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set(dims, 3);
  part["coordinate_system/origin"].set(origin, 3);
  part["coordinate_system/spacing"].set(spacing, 3);
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims, 3);
  part["cell_set/start"].set(start, 3);
  const size_t nPts = static_cast<size_t>(dims[0] * dims[1] * dims[2]);
  const size_t nCells =
    static_cast<size_t>(std::max<int64_t>(dims[0] - 1, 1) * std::max<int64_t>(dims[1] - 1, 1) *
                        std::max<int64_t>(dims[2] - 1, 1));
  AddField(b, part, "temperature", fides::FieldAssociation::Points, Ramp(nPts, base));
  AddField(b, part, "pressure", fides::FieldAssociation::Cells, Ramp(nCells, 1000.0 + base));
  return part;
}

/// A single_type triangle block with nTris fan triangles around point 0.
conduit::Node& AddTriangleBlock(fides::OutputBuilder& b,
                                conduit::Node& item,
                                int nTris,
                                double xOffset,
                                double base)
{
  conduit::Node& part = b.AddPartition(item);
  const size_t nPts = static_cast<size_t>(nTris + 2);
  std::vector<float> coords;
  coords.reserve(nPts * 3);
  for (size_t i = 0; i < nPts; ++i)
  {
    coords.push_back(static_cast<float>(xOffset + static_cast<double>(i)));
    coords.push_back(static_cast<float>(i % 2));
    coords.push_back(0.f);
  }
  std::vector<int64_t> conn;
  for (int t = 0; t < nTris; ++t)
  {
    conn.push_back(0);
    conn.push_back(t + 1);
    conn.push_back(t + 2);
  }
  part["coordinate_system/type"] = "array";
  b.BindBuffer(part["coordinate_system"], "values", WrapVec(coords, 3));
  part["cell_set/type"] = "single_type";
  part["cell_set/shape"] = "triangle";
  part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
  b.BindBuffer(part["cell_set"], "connectivity", WrapVec(conn));
  AddField(b, part, "value", fides::FieldAssociation::Points, Ramp(nPts, base, 10.0));
  AddField(b,
           part,
           "cell_value",
           fides::FieldAssociation::Cells,
           Ramp(static_cast<size_t>(nTris), 500.0 + base));
  return part;
}

struct ReadBack
{
  fides::metadata::MetaData MetaData;
  std::shared_ptr<fides::OutputBuilder> IR;
};

ReadBack Read(const std::string& fname, const fides::metadata::MetaData& selections = {})
{
  fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", fname } };
  ReadBack rb;
  rb.MetaData = reader.ReadMetaData(paths);
  rb.IR = reader.ReadDataSet(paths, selections);
  return rb;
}

void WriteOneStep(const std::string& fname,
                  const fides::OutputBuilder& ir,
                  const std::function<void(fides::io::DataSetWriter&)>& configure = {})
{
  RemoveBP(fname);
  fides::io::DataSetWriter writer(fname);
  if (configure)
  {
    configure(writer);
  }
  writer.BeginStep();
  writer.Write(ir);
  writer.EndStep();
  writer.Close();
}

// --------------------------------------------------------------------------
// Uniform block whose global index start is negative on two axes: start
// and the global origin must come back unchanged and the field values must
// still line up.
// --------------------------------------------------------------------------
bool TestUniformNonZeroExtent()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  const int64_t dims[3] = { 4, 4, 3 };
  const int64_t start[3] = { -2, -3, 1 };
  AddUniformBlock(b, item, dims, start, 0.0);

  const std::string fname = "ir-write-nonzero-extent.bp";
  WriteOneStep(fname, b);
  auto rb = Read(fname);
  ok &= Check(NumPartitions(*rb.IR) == 1, "extent: one partition");
  if (!ok)
  {
    return false;
  }
  const conduit::Node& p = Part(*rb.IR, 0, 0);
  ok &= Check(p["coordinate_system/type"].as_string() == "uniform", "extent: uniform");
  const conduit::int64* d = p["coordinate_system/dims"].as_int64_ptr();
  ok &= Check(d[0] == 4 && d[1] == 4 && d[2] == 3, "extent: dims");
  const double* o = p["coordinate_system/origin"].as_float64_ptr();
  ok &= Check(o[0] == 1.0 && o[1] == 2.0 && o[2] == 3.0, "extent: global origin unchanged");
  ok &= Check(p.has_path("cell_set/start"), "extent: start present");
  if (p.has_path("cell_set/start"))
  {
    const conduit::int64* s = p["cell_set/start"].as_int64_ptr();
    ok &= Check(s[0] == -2 && s[1] == -3 && s[2] == 1, "extent: negative start round-tripped");
  }
  const conduit::Node* temp = FindField(p, "temperature");
  const conduit::Node* pres = FindField(p, "pressure");
  ok &= Check(temp != nullptr && pres != nullptr, "extent: both fields present");
  if (temp && pres)
  {
    ok &= Check((*temp)["association"].as_string() == "points", "extent: point association");
    ok &= Check((*pres)["association"].as_string() == "cells", "extent: cell association");
    ok &= SameDoubles(
      fides::BufferFromNode(*rb.IR, *temp, "values"), Ramp(48, 0.0), "extent: temperature");
    ok &= SameDoubles(
      fides::BufferFromNode(*rb.IR, *pres, "values"), Ramp(18, 1000.0), "extent: pressure");
  }
  return ok;
}

// --------------------------------------------------------------------------
// Three steps with distinct time values; NUMBER_OF_STEPS, per-step
// STEP_SELECTION reads and the time array are checked.
// --------------------------------------------------------------------------
bool TestMultiStep()
{
  bool ok = true;
  const std::string fname = "ir-write-multistep.bp";
  RemoveBP(fname);
  const int64_t dims[3] = { 3, 3, 1 };
  const int64_t start[3] = { 0, 0, 0 };
  {
    fides::io::DataSetWriter writer(fname);
    for (int step = 0; step < 3; ++step)
    {
      fides::OutputBuilder b;
      AddUniformBlock(b, b.AddItem(), dims, start, 100.0 * step);
      writer.BeginStep();
      writer.SetCurrentTime(0.25 * step);
      writer.Write(b);
      writer.EndStep();
    }
    writer.Close();
  }

  fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", fname } };
  auto md = reader.ReadMetaData(paths);
  ok &= Check(md.Has(fides::keys::NUMBER_OF_STEPS()), "multistep: NUMBER_OF_STEPS reported");
  if (!ok)
  {
    return false;
  }
  const auto& nSteps = md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS());
  ok &= Check(nSteps.NumberOfItems == 3, "multistep: three steps");
  if (md.Has(fides::keys::TIME_ARRAY()))
  {
    const auto& times = md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY());
    ok &= Check(times.Data.size() == 3, "multistep: three time values");
    if (times.Data.size() == 3)
    {
      ok &= Check(times.Data[0] == 0.0 && times.Data[1] == 0.25 && times.Data[2] == 0.5,
                  "multistep: time values");
    }
  }
  for (size_t step = 0; step < 3; ++step)
  {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto ir = reader.ReadDataSet(paths, selections);
    const std::string label = "multistep step " + std::to_string(step);
    ok &= Check(NumPartitions(*ir) == 1, label + ": one partition");
    if (NumPartitions(*ir) != 1)
    {
      continue;
    }
    const conduit::Node* temp = FindField(Part(*ir, 0, 0), "temperature");
    ok &= Check(temp != nullptr, label + ": temperature");
    if (temp)
    {
      ok &= SameDoubles(
        fides::BufferFromNode(*ir, *temp, "values"), Ramp(9, 100.0 * step), label + ": values");
    }
  }
  return ok;
}

// --------------------------------------------------------------------------
// One item with three uniform partitions of different sizes. Order, sizes,
// per-block start and both point / cell fields must survive; a separate
// item made of triangles checks the unstructured multi-block layout.
// --------------------------------------------------------------------------
bool TestMultiBlock()
{
  bool ok = true;
  const std::string fname = "ir-write-multiblock.bp";
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    const int64_t dims0[3] = { 2, 2, 2 };
    const int64_t start0[3] = { 0, 0, 0 };
    const int64_t dims1[3] = { 5, 3, 2 };
    const int64_t start1[3] = { 1, 0, 0 };
    const int64_t dims2[3] = { 3, 2, 1 };
    const int64_t start2[3] = { 5, 0, 0 };
    AddUniformBlock(b, item, dims0, start0, 0.0);
    AddUniformBlock(b, item, dims1, start1, 200.0);
    AddUniformBlock(b, item, dims2, start2, 400.0);
    WriteOneStep(fname, b);
  }
  auto rb = Read(fname);
  ok &= Check(NumPartitions(*rb.IR) == 3, "multiblock: three partitions");
  if (!ok)
  {
    return false;
  }
  ok &= Check(
    rb.MetaData.Has(fides::keys::NUMBER_OF_BLOCKS()) &&
      rb.MetaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems == 3,
    "multiblock: NUMBER_OF_BLOCKS is 3");

  const int64_t expectedDims[3][3] = { { 2, 2, 2 }, { 5, 3, 2 }, { 3, 2, 1 } };
  const int64_t expectedStart[3] = { 0, 1, 5 };
  const size_t expectedPts[3] = { 8, 30, 6 };
  const size_t expectedCells[3] = { 1, 8, 2 };
  for (int blk = 0; blk < 3; ++blk)
  {
    const conduit::Node& p = Part(*rb.IR, 0, blk);
    const std::string label = "multiblock blk" + std::to_string(blk);
    ok &= Check(p["coordinate_system/type"].as_string() == "uniform", label + ": uniform");
    const conduit::int64* d = p["coordinate_system/dims"].as_int64_ptr();
    ok &= Check(d[0] == expectedDims[blk][0] && d[1] == expectedDims[blk][1] &&
                  d[2] == expectedDims[blk][2],
                label + ": dims");
    ok &= Check(p.has_path("cell_set/start") &&
                  p["cell_set/start"].as_int64_ptr()[0] == expectedStart[blk],
                label + ": start");
    const conduit::Node* t = FindField(p, "temperature");
    const conduit::Node* c = FindField(p, "pressure");
    ok &= Check(t && c, label + ": fields present");
    if (t && c)
    {
      ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *t, "values"),
                        Ramp(expectedPts[blk], 200.0 * blk),
                        label + ": temperature");
      ok &= Check((*c)["association"].as_string() == "cells", label + ": pressure on cells");
      ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *c, "values"),
                        Ramp(expectedCells[blk], 1000.0 + 200.0 * blk),
                        label + ": pressure");
    }
  }

  // Unstructured multi-block: two triangle blocks of different sizes.
  const std::string fname2 = "ir-write-multiblock-triangles.bp";
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    AddTriangleBlock(b, item, 1, 0.0, 0.0);
    AddTriangleBlock(b, item, 3, 10.0, 300.0);
    WriteOneStep(fname2, b);
  }
  auto rb2 = Read(fname2);
  ok &= Check(NumPartitions(*rb2.IR) == 2, "multiblock-tri: two partitions");
  if (NumPartitions(*rb2.IR) == 2)
  {
    const size_t nTris[2] = { 1, 3 };
    for (int blk = 0; blk < 2; ++blk)
    {
      const conduit::Node& p = Part(*rb2.IR, 0, blk);
      const std::string label = "multiblock-tri blk" + std::to_string(blk);
      fides::Buffer pts = fides::BufferFromNode(*rb2.IR, p["coordinate_system"], "values");
      ok &= Check(pts.IsValid() && pts.NumValues == nTris[blk] + 2 && pts.NumComponents == 3,
                  label + ": points");
      fides::Buffer conn = fides::BufferFromNode(*rb2.IR, p["cell_set"], "connectivity");
      ok &= Check(conn.IsValid() && conn.NumValues * conn.NumComponents == 3 * nTris[blk],
                  label + ": connectivity");
      const conduit::Node* v = FindField(p, "value");
      const conduit::Node* cv = FindField(p, "cell_value");
      ok &= Check(v && cv, label + ": fields present");
      if (v && cv)
      {
        ok &= SameDoubles(fides::BufferFromNode(*rb2.IR, *v, "values"),
                          Ramp(nTris[blk] + 2, 300.0 * blk, 10.0),
                          label + ": value");
        ok &= SameDoubles(fides::BufferFromNode(*rb2.IR, *cv, "values"),
                          Ramp(nTris[blk], 500.0 + 300.0 * blk),
                          label + ": cell_value");
      }
    }
  }
  return ok;
}

// --------------------------------------------------------------------------
// The wire format carries one shape per item: mixing a uniform block and a
// triangle block in the same item is rejected up front.
// --------------------------------------------------------------------------
bool TestMixedShapesRejected()
{
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  const int64_t dims[3] = { 2, 2, 2 };
  const int64_t start[3] = { 0, 0, 0 };
  AddUniformBlock(b, item, dims, start, 0.0);
  AddTriangleBlock(b, item, 1, 0.0, 0.0);

  const std::string fname = "ir-write-mixed-shapes.bp";
  RemoveBP(fname);
  bool threw = false;
  try
  {
    fides::io::DataSetWriter writer(fname);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  RemoveBP(fname);
  return Check(threw, "mixed: writer rejects partitions of different shapes in one item");
}

// --------------------------------------------------------------------------
// A partition without points has no data, and the writer drops it (rule 3
// of the write rules in fides/internal/FidesWriter.h), with every engine:
// it puts no block, so the partitions after it keep their own blocks.
// --------------------------------------------------------------------------
bool TestEmptyPartitionRejected()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  AddTriangleBlock(b, item, 1, 0.0, 0.0);
  conduit::Node& empty = b.AddPartition(item);
  empty["coordinate_system/type"] = "array";
  b.BindBuffer(empty["coordinate_system"], "values", WrapVec(std::vector<float>{}, 3));
  empty["cell_set/type"] = "single_type";
  empty["cell_set/shape"] = "triangle";
  empty["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
  b.BindBuffer(empty["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{}));
  AddField(b, empty, "value", fides::FieldAssociation::Points, {});
  AddTriangleBlock(b, item, 2, 5.0, 100.0);
  ok &= Check(empty["coordinate_system"].has_child("values") &&
                empty["cell_set"].has_child("connectivity"),
              "empty: the empty arrays are typed zero-length leaves of the IR");

  const std::string fname = "ir-write-empty-partition.bp";
  for (const std::string engine : { "BP5", "BP4" })
  {
    const std::string label = "empty (" + engine + "): ";
    RemoveBP(fname);
    std::string error;
    try
    {
      fides::io::DataSetWriter writer(fname, engine);
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::runtime_error& e)
    {
      error = e.what();
    }
    if (!Check(error.empty(),
               label + "a partition without points is dropped, not refused: " + error))
    {
      ok = false;
      continue;
    }
    auto rb = Read(fname);
    if (!Check(NumPartitions(*rb.IR) == 2, label + "the two partitions with points read back"))
    {
      ok = false;
      continue;
    }
    ok &=
      SameDoubles(fides::BufferFromNode(*rb.IR, *FindField(Part(*rb.IR, 0, 0), "value"), "values"),
                  Ramp(3, 0.0, 10.0),
                  label + "first partition's values");
    ok &=
      SameDoubles(fides::BufferFromNode(*rb.IR, *FindField(Part(*rb.IR, 0, 1), "value"), "values"),
                  Ramp(4, 100.0, 10.0),
                  label + "the partition after the dropped one keeps its values");
  }
  RemoveBP(fname);

  // So is a partition with no coordinate_system and nothing else. One with
  // a cell_set or fields but no coordinate_system is refused instead: its
  // producer left the coordinates out.
  const auto writeWithout = [&](bool cells, bool field) {
    fides::OutputBuilder ir;
    conduit::Node& irItem = ir.AddItem();
    AddTriangleBlock(ir, irItem, 1, 0.0, 0.0);
    conduit::Node& part = ir.AddPartition(irItem);
    if (cells)
    {
      part["cell_set/type"] = "single_type";
      part["cell_set/shape"] = "triangle";
      part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
      ir.BindBuffer(part["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 2 }));
    }
    if (field)
    {
      AddField(ir, part, "value", fides::FieldAssociation::Points, Ramp(3, 0.0, 10.0));
    }
    std::string error;
    try
    {
      WriteOneStep(fname, ir);
    }
    catch (const std::runtime_error& e)
    {
      error = e.what();
    }
    return error;
  };
  const std::string noCoordinates = "partition has a cell_set or fields but no coordinate_system";
  std::string error = writeWithout(false, false);
  if (Check(error.empty(), "empty: a partition with nothing in it is dropped: " + error))
  {
    auto rb = Read(fname);
    ok &= Check(NumPartitions(*rb.IR) == 1, "empty: the partition with points reads back");
  }
  else
  {
    ok = false;
  }
  RemoveBP(fname);
  error = writeWithout(true, false);
  ok &= Check(error.find(noCoordinates) != std::string::npos,
              "empty: a cell_set without a coordinate_system is refused: " + error);
  RemoveBP(fname);
  error = writeWithout(false, true);
  ok &= Check(error.find(noCoordinates) != std::string::npos,
              "empty: fields without a coordinate_system are refused: " + error);
  RemoveBP(fname);
  return ok;
}

/// True when writing \c ir throws a std::runtime_error.
bool WriteThrows(const std::string& fname, const fides::OutputBuilder& ir)
{
  bool threw = false;
  try
  {
    WriteOneStep(fname, ir);
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  RemoveBP(fname);
  return threw;
}

// --------------------------------------------------------------------------
// The writer sizes its Puts from the mesh, so an array whose length does
// not match the partition must be rejected, not read past its end (or
// silently skipped, which shifts the blocks of the partitions after it).
// --------------------------------------------------------------------------
bool TestMismatchedSizesRejected()
{
  bool ok = true;
  const std::string fname = "ir-write-mismatched.bp";

  // Point field shorter than the points.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& part = AddTriangleBlock(b, item, 4, 0.0, 0.0);
    AddField(b, part, "short", fides::FieldAssociation::Points, Ramp(2, 0.0));
    ok &= Check(WriteThrows(fname, b), "sizes: short point field rejected");
  }
  // Cell field longer than the cells.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& part = AddTriangleBlock(b, item, 4, 0.0, 0.0);
    AddField(b, part, "long", fides::FieldAssociation::Cells, Ramp(9, 0.0));
    ok &= Check(WriteThrows(fname, b), "sizes: long cell field rejected");
  }
  // A field with no values in one partition of two.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& p0 = AddTriangleBlock(b, item, 2, 0.0, 0.0);
    conduit::Node& p1 = AddTriangleBlock(b, item, 2, 5.0, 100.0);
    conduit::Node& empty = p0["fields"].append();
    empty["name"] = "sparse";
    empty["association"] = "points";
    AddField(b, p1, "sparse", fides::FieldAssociation::Points, Ramp(4, 0.0));
    ok &= Check(WriteThrows(fname, b), "sizes: field without values in one partition rejected");
  }
  // Field on a uniform block.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    const int64_t dims[3] = { 3, 3, 3 };
    const int64_t start[3] = { 0, 0, 0 };
    conduit::Node& part = AddUniformBlock(b, item, dims, start, 0.0);
    AddField(b, part, "short", fides::FieldAssociation::Points, Ramp(5, 0.0));
    ok &= Check(WriteThrows(fname, b), "sizes: short field on a uniform block rejected");
  }
  // Connectivity that is not a whole number of cells.
  {
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "array";
    b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::vector<float>(12, 0.f), 3));
    part["cell_set/type"] = "single_type";
    part["cell_set/shape"] = "triangle";
    part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
    b.BindBuffer(part["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 2, 3 }));
    ok &= Check(WriteThrows(fname, b), "sizes: ragged single_type connectivity rejected");
  }
  // Structured cells whose dims disagree with the number of points.
  {
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "array";
    b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::vector<float>(12, 0.f), 3));
    const int64_t dims[3] = { 2, 2, 2 };
    part["cell_set/type"] = "structured";
    part["cell_set/dims"].set(dims, 3);
    ok &= Check(WriteThrows(fname, b), "sizes: structured dims vs point count rejected");
  }
  return ok;
}

// --------------------------------------------------------------------------
// The wire format has no layout for implicit (uniform / rectilinear) points
// under unstructured cells. That used to produce a file whose schema named
// a connectivity variable that was never written.
// --------------------------------------------------------------------------
bool TestImplicitCoordsWithUnstructuredCellsRejected()
{
  bool ok = true;
  const std::string fname = "ir-write-implicit-unstructured.bp";
  const int64_t dims[3] = { 2, 2, 2 };
  const double origin[3] = { 0.0, 0.0, 0.0 };
  const double spacing[3] = { 1.0, 1.0, 1.0 };
  {
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "uniform";
    part["coordinate_system/dims"].set(dims, 3);
    part["coordinate_system/origin"].set(origin, 3);
    part["coordinate_system/spacing"].set(spacing, 3);
    part["cell_set/type"] = "single_type";
    part["cell_set/shape"] = "hexahedron";
    part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(8);
    b.BindBuffer(
      part["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 3, 2, 4, 5, 7, 6 }));
    ok &= Check(WriteThrows(fname, b), "implicit: uniform + single_type rejected");
  }
  {
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "rectilinear";
    b.BindBuffer(part["coordinate_system"], "x_values", WrapVec(std::vector<double>{ 0, 1 }));
    b.BindBuffer(part["coordinate_system"], "y_values", WrapVec(std::vector<double>{ 0, 1 }));
    b.BindBuffer(part["coordinate_system"], "z_values", WrapVec(std::vector<double>{ 0, 1 }));
    part["cell_set/type"] = "explicit";
    b.BindBuffer(part["cell_set"], "cell_types", WrapVec(std::vector<uint8_t>{ 12 }));
    b.BindBuffer(part["cell_set"], "number_of_vertices", WrapVec(std::vector<int32_t>{ 8 }));
    b.BindBuffer(
      part["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 3, 2, 4, 5, 7, 6 }));
    ok &= Check(WriteThrows(fname, b), "implicit: rectilinear + explicit rejected");
  }
  return ok;
}

// --------------------------------------------------------------------------
// Arrays the Conduit node owns (node.set) or that sit in a compacted /
// strided tree adopted with SetExternal are written like bound buffers.
// --------------------------------------------------------------------------
bool TestForeignLeavesWritten()
{
  bool ok = true;
  const std::vector<double> pts = { 0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0 };
  const std::vector<int64_t> conn = { 0, 1, 2, 1, 3, 2 };
  const std::vector<double> vals = { 10.0, 20.0, 30.0, 40.0 };

  auto check = [&](const std::string& fname, const std::string& label) {
    bool good = true;
    auto rb = Read(fname);
    good &= Check(NumPartitions(*rb.IR) == 1, label + ": one partition");
    if (!good)
    {
      return false;
    }
    const conduit::Node& p = Part(*rb.IR, 0, 0);
    good &= SameDoubles(
      fides::BufferFromNode(*rb.IR, p["coordinate_system"], "values"), pts, label + ": points");
    fides::Buffer c = fides::BufferFromNode(*rb.IR, p["cell_set"], "connectivity");
    good &= Check(c.IsValid() && c.Type == fides::DataType::Int64 &&
                    c.NumValues * static_cast<size_t>(c.NumComponents) == conn.size(),
                  label + ": connectivity present");
    for (size_t i = 0; good && i < conn.size(); ++i)
    {
      good &= Check(c.GetPointer<int64_t>()[i] == conn[i], label + ": connectivity values");
    }
    const conduit::Node* f = FindField(p, "v");
    good &= Check(f != nullptr, label + ": field present");
    if (f)
    {
      good &= SameDoubles(fides::BufferFromNode(*rb.IR, *f, "values"), vals, label + ": field");
    }
    RemoveBP(fname);
    return good;
  };

  auto fill = [&](conduit::Node& part) {
    part["coordinate_system/type"] = "array";
    part["coordinate_system/values"].set(pts);
    part["coordinate_system/values_num_components"] = 3;
    part["cell_set/type"] = "single_type";
    part["cell_set/shape"] = "triangle";
    part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
    part["cell_set/connectivity"].set(conn);
    conduit::Node& f = part["fields"].append();
    f["name"] = "v";
    f["association"] = "points";
    f["values"].set(vals);
  };

  // Node-owned leaves on a builder.
  {
    fides::OutputBuilder b;
    fill(b.AddPartition(b.AddItem()));
    const std::string fname = "ir-write-owned-leaves.bp";
    WriteOneStep(fname, b);
    ok &= check(fname, "owned leaves");
  }

  // A strided field leaf bound with set_external on a builder partition.
  {
    std::vector<double> wide = { 10.0, -1.0, 20.0, -1.0, 30.0, -1.0, 40.0, -1.0 };
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    fill(part);
    part["fields"][0]["values"].set_external(conduit::DataType::float64(4, 0, 2 * sizeof(double)),
                                             static_cast<void*>(wide.data()));
    const std::string fname = "ir-write-strided-builder-leaf.bp";
    WriteOneStep(fname, b);
    ok &= check(fname, "strided leaf on a builder");
  }

  conduit::Node tree;
  fill(tree["items"].append()["partitions"].append());

  // Compacted tree adopted with SetExternal.
  {
    conduit::Node compact;
    tree.compact_to(compact);
    fides::OutputBuilder b;
    b.SetExternal(compact);
    const std::string fname = "ir-write-compact-tree.bp";
    WriteOneStep(fname, b);
    ok &= check(fname, "compacted tree");
  }

  // Strided field leaf adopted with SetExternal.
  {
    std::vector<double> wide = { 10.0, -1.0, 20.0, -1.0, 30.0, -1.0, 40.0, -1.0 };
    conduit::Node strided;
    strided.set(tree);
    strided["items"][0]["partitions"][0]["fields"][0]["values"].set_external(
      conduit::DataType::float64(4, 0, 2 * sizeof(double)), static_cast<void*>(wide.data()));
    fides::OutputBuilder b;
    b.SetExternal(strided);
    const std::string fname = "ir-write-strided-leaf.bp";
    WriteOneStep(fname, b);
    ok &= check(fname, "strided leaf");
  }
  return ok;
}

// --------------------------------------------------------------------------
// Structured cells over rectilinear or array ("curvilinear") points keep
// the global index of each block's first point (cell_set/start), which the
// writer puts in the variable "start", as it does for uniform points.
// --------------------------------------------------------------------------

/// A structured block over rectilinear (3x2x2 points, x from x0) or array
/// (2x2x2 points) coordinates, with cell_set/start and a point field
/// "temperature" (base + i).
conduit::Node& AddStructuredBlock(fides::OutputBuilder& b,
                                  conduit::Node& item,
                                  bool rectilinear,
                                  const int64_t start[3],
                                  double base)
{
  conduit::Node& part = b.AddPartition(item);
  const double x0 = static_cast<double>(start[0]);
  size_t nPts = 0;
  if (rectilinear)
  {
    part["coordinate_system/type"] = "rectilinear";
    b.BindBuffer(
      part["coordinate_system"], "x_values", WrapVec(std::vector<double>{ x0, x0 + 1, x0 + 2 }));
    b.BindBuffer(part["coordinate_system"], "y_values", WrapVec(std::vector<double>{ 0, 1 }));
    b.BindBuffer(part["coordinate_system"], "z_values", WrapVec(std::vector<double>{ 0, 1 }));
    const int64_t dims[3] = { 3, 2, 2 };
    part["cell_set/dims"].set(dims, 3);
    nPts = 12;
  }
  else
  {
    std::vector<double> pts;
    for (int k = 0; k < 2; ++k)
    {
      for (int j = 0; j < 2; ++j)
      {
        for (int i = 0; i < 2; ++i)
        {
          pts.push_back(x0 + i);
          pts.push_back(j);
          pts.push_back(k);
        }
      }
    }
    part["coordinate_system/type"] = "array";
    b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::move(pts), 3));
    const int64_t dims[3] = { 2, 2, 2 };
    part["cell_set/dims"].set(dims, 3);
    nPts = 8;
  }
  part["cell_set/type"] = "structured";
  part["cell_set/start"].set(start, 3);
  AddField(b, part, "temperature", fides::FieldAssociation::Points, Ramp(nPts, base));
  return part;
}

/// Whether \c part has cell_set/start \c start and its "temperature".
bool CheckStructuredBlock(const fides::OutputBuilder& ir,
                          const conduit::Node& part,
                          bool rectilinear,
                          const int64_t start[3],
                          double base,
                          const std::string& label)
{
  bool ok =
    Check(part["coordinate_system/type"].as_string() == (rectilinear ? "rectilinear" : "array"),
          label + ": coordinate system");
  ok &= Check(part.has_path("cell_set/start"), label + ": cell_set/start present");
  if (part.has_path("cell_set/start"))
  {
    const conduit::int64* s = part["cell_set/start"].as_int64_ptr();
    ok &= Check(s[0] == start[0] && s[1] == start[1] && s[2] == start[2],
                label + ": cell_set/start values");
  }
  const conduit::Node* t = FindField(part, "temperature");
  ok &= Check(t != nullptr, label + ": temperature present");
  if (t)
  {
    ok &= SameDoubles(fides::BufferFromNode(ir, *t, "values"),
                      Ramp(rectilinear ? 12 : 8, base),
                      label + ": temperature");
  }
  return ok;
}

bool TestStructuredStart()
{
  bool ok = true;
  // A data set of two blocks, in two steps whose starts differ.
  for (bool rectilinear : { true, false })
  {
    const std::string kind = rectilinear ? "rectilinear" : "curvilinear";
    const std::string fname = "ir-write-start-" + kind + ".bp";
    auto startOf = [](int step, int blk, int64_t out[3]) {
      out[0] = 2 * blk + 10 * step;
      out[1] = step;
      out[2] = -1;
    };
    RemoveBP(fname);
    {
      fides::io::DataSetWriter writer(fname);
      for (int step = 0; step < 2; ++step)
      {
        fides::OutputBuilder b;
        conduit::Node& item = b.AddItem();
        for (int blk = 0; blk < 2; ++blk)
        {
          int64_t start[3];
          startOf(step, blk, start);
          AddStructuredBlock(b, item, rectilinear, start, 100.0 * step + blk);
        }
        writer.BeginStep();
        writer.Write(b);
        writer.EndStep();
      }
      writer.Close();
    }
    for (int step = 0; step < 2; ++step)
    {
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(),
                     fides::metadata::Index(static_cast<size_t>(step)));
      auto rb = Read(fname, selections);
      const std::string label = "start: " + kind + " step " + std::to_string(step);
      if (!Check(NumPartitions(*rb.IR) == 2, label + ": two partitions"))
      {
        ok = false;
        continue;
      }
      for (int blk = 0; blk < 2; ++blk)
      {
        int64_t start[3];
        startOf(step, blk, start);
        ok &= CheckStructuredBlock(*rb.IR,
                                   Part(*rb.IR, 0, blk),
                                   rectilinear,
                                   start,
                                   100.0 * step + blk,
                                   label + " block " + std::to_string(blk));
      }
    }
    RemoveBP(fname);
  }

  // A collection with an item of each kind: each item has its own "start"
  // ("<item>/start").
  {
    const std::string fname = "ir-write-start-collection.bp";
    fides::OutputBuilder b;
    for (bool rectilinear : { true, false })
    {
      conduit::Node& item = b.AddItem();
      item["name"] = rectilinear ? "rect" : "curv";
      for (int blk = 0; blk < 2; ++blk)
      {
        const int64_t start[3] = { 2 * blk, rectilinear ? 7 : 3, 0 };
        AddStructuredBlock(b, item, rectilinear, start, blk);
      }
    }
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    const conduit::Node& items = rb.IR->GetOutputNode()["items"];
    ok &= Check(items.number_of_children() == 2, "start: collection has two items");
    for (conduit::index_t i = 0; ok && i < items.number_of_children(); ++i)
    {
      const bool rectilinear = items[i]["name"].as_string() == "rect";
      const std::string label = "start: collection item " + items[i]["name"].as_string();
      if (!Check(NumPartitions(*rb.IR, static_cast<int>(i)) == 2, label + ": two partitions"))
      {
        ok = false;
        break;
      }
      for (int blk = 0; blk < 2; ++blk)
      {
        const int64_t start[3] = { 2 * blk, rectilinear ? 7 : 3, 0 };
        ok &= CheckStructuredBlock(*rb.IR,
                                   Part(*rb.IR, static_cast<int>(i), blk),
                                   rectilinear,
                                   start,
                                   blk,
                                   label + " block " + std::to_string(blk));
      }
    }
    RemoveBP(fname);
  }
  return ok;
}

// --------------------------------------------------------------------------
// Whole-dataset fields are written as field data: one block per partition,
// any length, any number of components.
// --------------------------------------------------------------------------
bool TestWholeDataSetFields()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  const std::vector<std::vector<double>> scalars = { { 1.5, 2.5, 3.5 }, { 7.0 } };
  const std::vector<std::vector<double>> vectors = { { 1, 2, 3, 4, 5, 6 }, { 9, 8, 7 } };
  for (int blk = 0; blk < 2; ++blk)
  {
    conduit::Node& part = AddTriangleBlock(b, item, blk + 1, 5.0 * blk, 100.0 * blk);
    AddField(b, part, "summary", fides::FieldAssociation::WholeDataSet, scalars[blk]);
    conduit::Node& field = part["fields"].append();
    field["name"] = "moments";
    field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::WholeDataSet);
    b.BindBuffer(field, "values", WrapVec(vectors[blk], 3));
  }
  const std::string fname = "ir-write-whole-dataset.bp";
  WriteOneStep(fname, b);

  auto rb = Read(fname);
  ok &= Check(MetaDataFieldNames(rb.MetaData).count("summary") == 1 &&
                MetaDataFieldNames(rb.MetaData).count("moments") == 1,
              "whole-dataset: fields listed by ReadMetaData");
  ok &= Check(NumPartitions(*rb.IR) == 2, "whole-dataset: two partitions");
  for (int blk = 0; ok && blk < 2; ++blk)
  {
    const conduit::Node& p = Part(*rb.IR, 0, blk);
    const std::string label = "whole-dataset block " + std::to_string(blk);
    const conduit::Node* summary = FindField(p, "summary");
    const conduit::Node* moments = FindField(p, "moments");
    ok &= Check(summary != nullptr && moments != nullptr, label + ": fields present");
    if (!summary || !moments)
    {
      continue;
    }
    ok &= Check((*summary)["association"].as_string() == "whole_dataset" &&
                  (*moments)["association"].as_string() == "whole_dataset",
                label + ": association");
    ok &= SameDoubles(
      fides::BufferFromNode(*rb.IR, *summary, "values"), scalars[blk], label + ": scalars");
    fides::Buffer m = fides::BufferFromNode(*rb.IR, *moments, "values");
    ok &= Check(m.NumComponents == 3, label + ": three components");
    ok &= SameDoubles(m, vectors[blk], label + ": vectors");
    // The mesh fields next to them are untouched.
    ok &= Check(FindField(p, "value") != nullptr && FindField(p, "cell_value") != nullptr,
                label + ": point and cell fields still there");
  }
  RemoveBP(fname);
  return ok;
}

// --------------------------------------------------------------------------
// Whole-dataset fields follow the field rules of point and cell fields
// (FidesWriter rule 7): a step may leave one out, on some partitions or all
// of them, but not add one or change its element type; the field filter
// applies; each collection item has its own; and they are written to
// "field_data/<name>", so a whole-dataset field may share its name with a
// point field or with a variable of the mesh.
// --------------------------------------------------------------------------
bool TestWholeDataSetFieldRules()
{
  bool ok = true;
  // Three steps: on both partitions, on the second only, on none; then a
  // step that adds a whole-dataset field, and one that changes its type,
  // which are refused.
  {
    const std::string fname = "ir-write-whole-dataset-steps.bp";
    RemoveBP(fname);
    const std::vector<std::vector<double>> values = { { 1.0, 2.0, 3.0 }, { 4.0 } };
    // Returns the first partition.
    auto build = [&](fides::OutputBuilder& b, int step) -> conduit::Node& {
      conduit::Node& item = b.AddItem();
      conduit::Node* first = nullptr;
      for (int blk = 0; blk < 2; ++blk)
      {
        conduit::Node& part = AddTriangleBlock(b, item, 2, 5.0 * blk, 10.0 * step);
        first = first ? first : &part;
        if ((step == 0) || (step == 1 && blk == 1))
        {
          std::vector<double> v = values[static_cast<size_t>(blk)];
          for (auto& x : v)
          {
            x += 100.0 * step;
          }
          AddField(b, part, "summary", fides::FieldAssociation::WholeDataSet, v);
        }
      }
      return *first;
    };
    std::vector<bool> refused;
    {
      fides::io::DataSetWriter writer(fname);
      for (int step = 0; step < 5; ++step)
      {
        fides::OutputBuilder b;
        conduit::Node& first = build(b, step < 3 ? step : 0);
        if (step == 3)
        {
          AddField(b, first, "extra", fides::FieldAssociation::WholeDataSet, { 1.0 });
        }
        if (step == 4)
        {
          conduit::Node& f = first["fields"];
          for (conduit::index_t k = 0; k < f.number_of_children(); ++k)
          {
            if (f[k]["name"].as_string() == "summary")
            {
              b.BindBuffer(f[k], "values", WrapVec(std::vector<float>{ 1.f }));
            }
          }
        }
        bool threw = false;
        try
        {
          writer.BeginStep();
          writer.Write(b);
          writer.EndStep();
        }
        catch (const std::runtime_error&)
        {
          threw = true;
        }
        refused.push_back(threw);
      }
      writer.Close();
    }
    ok &= Check(!refused[0] && !refused[1] && !refused[2],
                "whole-dataset steps: steps with the field on some or no partitions written");
    ok &= Check(refused[3], "whole-dataset steps: a later step cannot add a whole-dataset field");
    ok &= Check(refused[4], "whole-dataset steps: a later step cannot change its element type");
    for (size_t step = 0; ok && step < 3; ++step)
    {
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
      auto rb = Read(fname, selections);
      const std::string label = "whole-dataset steps: step " + std::to_string(step);
      if (!Check(NumPartitions(*rb.IR) == 2, label + ": two partitions"))
      {
        ok = false;
        break;
      }
      for (int blk = 0; blk < 2; ++blk)
      {
        const conduit::Node* f = FindField(Part(*rb.IR, 0, blk), "summary");
        const bool expected = step == 0 || (step == 1 && blk == 1);
        const std::string blockLabel = label + " block " + std::to_string(blk);
        ok &= Check((f != nullptr) == expected, blockLabel + ": summary where written");
        ok &= Check(FindField(Part(*rb.IR, 0, blk), "value") != nullptr,
                    blockLabel + ": point field still there");
        if (f && expected)
        {
          std::vector<double> v = values[static_cast<size_t>(blk)];
          for (auto& x : v)
          {
            x += 100.0 * static_cast<double>(step);
          }
          ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *f, "values"), v, blockLabel);
        }
      }
    }
    RemoveBP(fname);
  }

  // The field filter applies to whole-dataset fields.
  for (const std::string kept : { "summary", "value" })
  {
    fides::OutputBuilder b;
    conduit::Node& part = AddTriangleBlock(b, b.AddItem(), 2, 0.0, 0.0);
    AddField(b, part, "summary", fides::FieldAssociation::WholeDataSet, { 7.0, 8.0 });
    const std::string fname = "ir-write-whole-dataset-filter.bp";
    WriteOneStep(fname, b, [&](fides::io::DataSetWriter& w) { w.SetWriteFields({ kept }); });
    auto rb = Read(fname);
    const std::string label = "whole-dataset filter keeping " + kept;
    ok &= Check(MetaDataFieldNames(rb.MetaData) == std::set<std::string>{ kept },
                label + ": only it is listed");
    if (NumPartitions(*rb.IR) == 1)
    {
      ok &= Check((FindField(Part(*rb.IR, 0, 0), "summary") != nullptr) == (kept == "summary"),
                  label + ": summary read back only when kept");
    }
    RemoveBP(fname);
  }

  // Collection items have their own whole-dataset fields, under their name.
  {
    fides::OutputBuilder b;
    conduit::Node& alpha = b.AddItem();
    alpha["name"] = "alpha";
    conduit::Node& pa = AddTriangleBlock(b, alpha, 2, 0.0, 0.0);
    AddField(b, pa, "summary", fides::FieldAssociation::WholeDataSet, { 1.0, 2.0 });
    conduit::Node& zeta = b.AddItem();
    zeta["name"] = "zeta";
    AddTriangleBlock(b, zeta, 3, 0.0, 0.0);
    const std::string fname = "ir-write-whole-dataset-collection.bp";
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    const conduit::Node& items = rb.IR->GetOutputNode()["items"];
    ok &= Check(items.number_of_children() == 2, "whole-dataset collection: two items");
    for (conduit::index_t i = 0; ok && i < items.number_of_children(); ++i)
    {
      const bool isAlpha = items[i]["name"].as_string() == "alpha";
      const conduit::Node* f = FindField(Part(*rb.IR, static_cast<int>(i), 0), "summary");
      ok &= Check((f != nullptr) == isAlpha, "whole-dataset collection: only alpha has summary");
      if (f)
      {
        ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *f, "values"),
                          { 1.0, 2.0 },
                          "whole-dataset collection: alpha's summary");
      }
    }
    RemoveBP(fname);
  }

  // A whole-dataset field named like a point field and like the writer's
  // own variables. The reader takes "field_data/coordinates" next to
  // "coordinates" for a field, not for the data set of a group
  // "field_data".
  {
    fides::OutputBuilder b;
    conduit::Node& part = AddTriangleBlock(b, b.AddItem(), 2, 0.0, 0.0);
    AddField(b, part, "value", fides::FieldAssociation::WholeDataSet, { 3.0 });
    AddField(b, part, "coordinates", fides::FieldAssociation::WholeDataSet, { 4.0, 5.0 });
    AddField(b, part, "connectivity", fides::FieldAssociation::WholeDataSet, { 6.0 });
    const std::string fname = "ir-write-whole-dataset-names.bp";
    WriteOneStep(fname, b);
    {
      fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
      std::unordered_map<std::string, std::string> paths{ { "source", fname } };
      const auto groups = reader.GetGroupNames(paths);
      ok &= Check(groups.empty(),
                  "whole-dataset names: a file of one data set has no groups" +
                    (groups.empty() ? std::string() : ", found '" + *groups.begin() + "'"));
    }
    auto rb = Read(fname);
    if (Check(NumPartitions(*rb.IR) == 1, "whole-dataset names: one partition"))
    {
      const conduit::Node& p = Part(*rb.IR, 0, 0);
      int values = 0;
      for (conduit::index_t k = 0; k < p["fields"].number_of_children(); ++k)
      {
        const conduit::Node& f = p["fields"][k];
        const std::string name = f["name"].as_string();
        const bool whole = f["association"].as_string() == "whole_dataset";
        if (name == "value")
        {
          ++values;
          ok &= SameDoubles(fides::BufferFromNode(*rb.IR, f, "values"),
                            whole ? std::vector<double>{ 3.0 } : Ramp(4, 0.0, 10.0),
                            "whole-dataset names: value, whole " + std::to_string(whole));
        }
        else if (name == "coordinates" || name == "connectivity")
        {
          ok &= Check(whole, "whole-dataset names: " + name + " is whole-dataset");
          ok &= SameDoubles(fides::BufferFromNode(*rb.IR, f, "values"),
                            name == "coordinates" ? std::vector<double>{ 4.0, 5.0 }
                                                  : std::vector<double>{ 6.0 },
                            "whole-dataset names: " + name);
        }
      }
      ok &= Check(values == 2, "whole-dataset names: a point and a whole-dataset field 'value'");
    }
    else
    {
      ok = false;
    }
    RemoveBP(fname);
  }
  return ok;
}

// --------------------------------------------------------------------------
// Every partition is one block of each field variable, matched by position
// on read. A partition that lacks a field others have puts an empty block
// of it (rule 7 of the write rules), which only BP5 and SST read back; a
// partition that has a field with another type is rejected.
// --------------------------------------------------------------------------
bool TestInconsistentFieldsRejected()
{
  bool ok = true;
  const std::string fname = "ir-write-inconsistent-fields.bp";
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& p0 = AddTriangleBlock(b, item, 2, 0.0, 0.0);
    AddTriangleBlock(b, item, 2, 5.0, 100.0);
    AddField(b, p0, "only_first", fides::FieldAssociation::Points, Ramp(4, 0.0));
    bool refused = false;
    try
    {
      RemoveBP(fname);
      fides::io::DataSetWriter writer(fname, "BP4");
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::runtime_error&)
    {
      refused = true;
    }
    RemoveBP(fname);
    ok &= Check(refused, "consistency: field missing from a later partition (BP4 refused)");
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    if (Check(NumPartitions(*rb.IR) == 2, "consistency: field missing: two partitions"))
    {
      const conduit::Node* first = FindField(Part(*rb.IR, 0, 0), "only_first");
      ok &= Check(first != nullptr, "consistency: field missing: the first partition has it") &&
        SameDoubles(fides::BufferFromNode(*rb.IR, *first, "values"),
                    Ramp(4, 0.0),
                    "consistency: field missing: its values");
      ok &= Check(FindField(Part(*rb.IR, 0, 1), "only_first") == nullptr,
                  "consistency: field missing: the second partition reads back without it");
      ok &= SameDoubles(
        fides::BufferFromNode(*rb.IR, *FindField(Part(*rb.IR, 0, 1), "value"), "values"),
        Ramp(4, 100.0, 10.0),
        "consistency: field missing: the second partition's other fields are its own");
    }
    else
    {
      ok = false;
    }
    RemoveBP(fname);
  }
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& p0 = AddTriangleBlock(b, item, 2, 0.0, 0.0);
    conduit::Node& p1 = AddTriangleBlock(b, item, 2, 5.0, 100.0);
    AddField(b, p0, "mixed", fides::FieldAssociation::Points, Ramp(4, 0.0));
    conduit::Node& f = p1["fields"].append();
    f["name"] = "mixed";
    f["association"] = "points";
    b.BindBuffer(f, "values", WrapVec(std::vector<float>(4, 1.f)));
    ok &= Check(WriteThrows(fname, b), "consistency: field type differs between partitions");
  }
  // A whole-dataset field on one partition only: the other partition puts
  // an empty block of it (FidesWriter rule 7), which only BP5 and SST read
  // back, so the write is refused with BP4 and written with BP5, where the
  // partition without it reads back without it.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& p0 = AddTriangleBlock(b, item, 2, 0.0, 0.0);
    AddTriangleBlock(b, item, 2, 5.0, 100.0);
    AddField(b, p0, "summary", fides::FieldAssociation::WholeDataSet, { 1.0 });
    bool refused = false;
    try
    {
      RemoveBP(fname);
      fides::io::DataSetWriter writer(fname, "BP4");
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::runtime_error&)
    {
      refused = true;
    }
    RemoveBP(fname);
    ok &= Check(refused, "consistency: whole-dataset field in one partition only (BP4 refused)");
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    ok &= Check(NumPartitions(*rb.IR) == 2 && FindField(Part(*rb.IR, 0, 0), "summary") != nullptr &&
                  FindField(Part(*rb.IR, 0, 1), "summary") == nullptr,
                "consistency: whole-dataset field in one partition only");
    RemoveBP(fname);
  }
  // A field the filter leaves out may be missing: it is not written.
  {
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    conduit::Node& p0 = AddTriangleBlock(b, item, 2, 0.0, 0.0);
    AddTriangleBlock(b, item, 2, 5.0, 100.0);
    AddField(b, p0, "only_first", fides::FieldAssociation::Points, Ramp(4, 0.0));
    bool threw = false;
    try
    {
      WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteFields({ "value" }); });
    }
    catch (const std::runtime_error&)
    {
      threw = true;
    }
    RemoveBP(fname);
    ok &= Check(!threw, "consistency: a field that is filtered out is not checked");
  }
  return ok;
}

// --------------------------------------------------------------------------
// Items of a collection have their own fields, on every step: the second
// step used to write each item with the field list of the last item.
// --------------------------------------------------------------------------
bool TestCollectionFieldsPerItemAcrossSteps()
{
  bool ok = true;
  const std::string fname = "ir-write-collection-steps.bp";
  RemoveBP(fname);
  {
    fides::io::DataSetWriter writer(fname);
    for (int step = 0; step < 3; ++step)
    {
      fides::OutputBuilder b;
      conduit::Node& alpha = b.AddItem();
      alpha["name"] = "alpha";
      conduit::Node& pa = AddTriangleBlock(b, alpha, 2, 0.0, 0.0);
      AddField(b, pa, "only_alpha", fides::FieldAssociation::Points, Ramp(4, 10.0 * step));
      conduit::Node& zeta = b.AddItem();
      zeta["name"] = "zeta";
      conduit::Node& pz = AddTriangleBlock(b, zeta, 3, 0.0, 0.0);
      AddField(b, pz, "only_zeta", fides::FieldAssociation::Cells, Ramp(3, 20.0 * step));
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    }
    writer.Close();
  }
  for (size_t step = 0; step < 3; ++step)
  {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto rb = Read(fname, selections);
    const std::string label = "collection step " + std::to_string(step);
    ok &= Check(rb.IR->GetOutputNode()["items"].number_of_children() == 2, label + ": two items");
    if (!ok)
    {
      break;
    }
    const conduit::Node* a = FindField(Part(*rb.IR, 0, 0), "only_alpha");
    const conduit::Node* z = FindField(Part(*rb.IR, 1, 0), "only_zeta");
    ok &= Check(a != nullptr && z != nullptr, label + ": each item has its own field");
    if (a && z)
    {
      ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *a, "values"),
                        Ramp(4, 10.0 * static_cast<double>(step)),
                        label + ": alpha's field");
      ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *z, "values"),
                        Ramp(3, 20.0 * static_cast<double>(step)),
                        label + ": zeta's field");
    }
  }
  RemoveBP(fname);
  return ok;
}

// --------------------------------------------------------------------------
// A point field and a cell field may share a name, and a field may be named
// like a variable of the mesh ("coordinates", "connectivity") or like the
// time variable. Each used to collide on the ADIOS variable of that name;
// they are written to distinct variables that the schema points at.
// --------------------------------------------------------------------------
bool TestFieldNameCollisions()
{
  bool ok = true;
  fides::OutputBuilder b;
  conduit::Node& part = AddTriangleBlock(b, b.AddItem(), 2, 0.0, 0.0);
  AddField(b, part, "v", fides::FieldAssociation::Cells, { 10.0, 20.0 });
  AddField(b, part, "v", fides::FieldAssociation::Points, { 1.0, 2.0, 3.0, 4.0 });
  AddField(b, part, "coordinates", fides::FieldAssociation::Points, { 5.0, 6.0, 7.0, 8.0 });
  AddField(b, part, "connectivity", fides::FieldAssociation::Cells, { 30.0, 40.0 });
  AddField(b, part, "time", fides::FieldAssociation::Points, { 9.0, 9.5, 10.0, 10.5 });

  const std::string fname = "ir-write-name-collisions.bp";
  RemoveBP(fname);
  {
    fides::io::DataSetWriter writer(fname);
    writer.BeginStep();
    writer.SetCurrentTime(2.5);
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }

  auto rb = Read(fname);
  ok &= Check(NumPartitions(*rb.IR) == 1, "collisions: one partition");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p = Part(*rb.IR, 0, 0);
  auto fieldValues = [&](const std::string& name,
                         const std::string& association) -> std::vector<double> {
    for (conduit::index_t k = 0; k < p["fields"].number_of_children(); ++k)
    {
      const conduit::Node& f = p["fields"][k];
      if (f["name"].as_string() == name && f["association"].as_string() == association)
      {
        fides::Buffer buf = fides::BufferFromNode(*rb.IR, f, "values");
        if (buf.IsValid() && buf.Type == fides::DataType::Float64)
        {
          return std::vector<double>(buf.GetPointer<double>(),
                                     buf.GetPointer<double>() + buf.NumValues);
        }
      }
    }
    return {};
  };
  ok &= Check(fieldValues("v", "points") == std::vector<double>{ 1.0, 2.0, 3.0, 4.0 },
              "collisions: point field v");
  ok &= Check(fieldValues("v", "cells") == std::vector<double>{ 10.0, 20.0 },
              "collisions: cell field v");
  ok &= Check(fieldValues("coordinates", "points") == std::vector<double>{ 5.0, 6.0, 7.0, 8.0 },
              "collisions: field named coordinates");
  ok &= Check(fieldValues("connectivity", "cells") == std::vector<double>{ 30.0, 40.0 },
              "collisions: field named connectivity");
  ok &= Check(fieldValues("time", "points") == std::vector<double>{ 9.0, 9.5, 10.0, 10.5 },
              "collisions: field named time");
  // The mesh and the time value are what they were.
  fides::Buffer pts = fides::BufferFromNode(*rb.IR, p["coordinate_system"], "values");
  ok &= Check(pts.IsValid() && pts.NumValues == 4 && pts.NumComponents == 3,
              "collisions: points intact");
  fides::Buffer conn = fides::BufferFromNode(*rb.IR, p["cell_set"], "connectivity");
  ok &= Check(conn.IsValid() && conn.NumValues * static_cast<size_t>(conn.NumComponents) == 6,
              "collisions: connectivity intact");
  ok &= Check(rb.MetaData.Has(fides::keys::TIME_ARRAY()) &&
                rb.MetaData.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data ==
                  std::vector<double>{ 2.5 },
              "collisions: time value intact");

  // The same field twice with the same association is a producer error.
  {
    fides::OutputBuilder twice;
    conduit::Node& tp = AddTriangleBlock(twice, twice.AddItem(), 2, 0.0, 0.0);
    AddField(twice, tp, "dup", fides::FieldAssociation::Points, Ramp(4, 0.0));
    AddField(twice, tp, "dup", fides::FieldAssociation::Points, Ramp(4, 1.0));
    ok &= Check(WriteThrows(fname, twice), "collisions: duplicate (name, association) rejected");
  }
  RemoveBP(fname);
  return ok;
}

// --------------------------------------------------------------------------
// Collections with engines that keep the pointers of their deferred puts
// (BP4): each item's dims / origin / spacing / start must be its own. They
// used to come out as the last item's.
// --------------------------------------------------------------------------
bool TestCollectionItemsKeepTheirGeometry()
{
  bool ok = true;
  for (const char* engine : { "BP4", "BP5" })
  {
    const std::string fname = std::string("ir-write-collection-") + engine + ".bp";
    const int64_t dimsOf[2][3] = { { 2, 3, 4 }, { 5, 6, 7 } };
    fides::OutputBuilder b;
    for (int i = 0; i < 2; ++i)
    {
      conduit::Node& item = b.AddItem();
      item["name"] = i == 0 ? "alpha" : "zeta";
      const int64_t start[3] = { 10 * (i + 1), 0, 0 };
      AddUniformBlock(b, item, dimsOf[i], start, 100.0 * i);
    }
    RemoveBP(fname);
    {
      fides::io::DataSetWriter writer(fname, engine);
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
      writer.Close();
    }
    auto rb = Read(fname);
    const std::string label = std::string("collection geometry (") + engine + ")";
    ok &= Check(rb.IR->GetOutputNode()["items"].number_of_children() == 2, label + ": two items");
    if (rb.IR->GetOutputNode()["items"].number_of_children() != 2)
    {
      continue;
    }
    for (int i = 0; i < 2; ++i)
    {
      const conduit::Node& p = Part(*rb.IR, i, 0);
      const conduit::int64* d = p["coordinate_system/dims"].as_int64_ptr();
      const conduit::int64* st = p["cell_set/start"].as_int64_ptr();
      ok &= Check(d[0] == dimsOf[i][0] && d[1] == dimsOf[i][1] && d[2] == dimsOf[i][2],
                  label + ": dims of item " + std::to_string(i));
      ok &= Check(st[0] == 10 * (i + 1), label + ": start of item " + std::to_string(i));
    }
    RemoveBP(fname);
  }
  return ok;
}

// --------------------------------------------------------------------------
// The field filter applies to collections too: the schema must list what
// was written, not every field of the items.
// --------------------------------------------------------------------------
bool TestCollectionFieldFilter()
{
  bool ok = true;
  const std::string fname = "ir-write-collection-filter.bp";
  fides::OutputBuilder b;
  for (const char* name : { "alpha", "zeta" })
  {
    conduit::Node& item = b.AddItem();
    item["name"] = name;
    AddTriangleBlock(b, item, 2, 0.0, 0.0); // fields "value" and "cell_value"
  }
  WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteFields({ "value" }); });
  auto rb = Read(fname);
  ok &= Check(MetaDataFieldNames(rb.MetaData) == std::set<std::string>{ "value" },
              "collection filter: schema lists the written field only");
  for (int i = 0; ok && i < 2; ++i)
  {
    ok &= Check(FieldNames(Part(*rb.IR, i, 0)) == std::vector<std::string>{ "value" },
                "collection filter: item " + std::to_string(i) + " carries the written field");
  }
  RemoveBP(fname);
  return ok;
}

// --------------------------------------------------------------------------
// Explicit cells: the file stores uint8 cell types and int32 vertex counts.
// Any integer type is accepted and converted (int64 used to be written as
// if it were int32); values the format cannot hold are rejected.
// --------------------------------------------------------------------------
bool TestExplicitCellIntegerTypes()
{
  bool ok = true;
  const std::string fname = "ir-write-explicit-types.bp";
  auto build = [](fides::OutputBuilder& b, std::vector<int32_t> types) {
    conduit::Node& part = b.AddPartition(b.AddItem());
    part["coordinate_system/type"] = "array";
    b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::vector<double>(15, 0.0), 3));
    part["cell_set/type"] = "explicit";
    b.BindBuffer(part["cell_set"], "cell_types", WrapVec(std::move(types)));
    b.BindBuffer(part["cell_set"], "number_of_vertices", WrapVec(std::vector<int64_t>{ 3, 4 }));
    b.BindBuffer(
      part["cell_set"], "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 2, 1, 2, 3, 4 }));
  };
  {
    fides::OutputBuilder b;
    build(b, { 5, 9 });
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    const conduit::Node& cells = Part(*rb.IR, 0, 0)["cell_set"];
    fides::Buffer types = fides::BufferFromNode(*rb.IR, cells, "cell_types");
    fides::Buffer counts = fides::BufferFromNode(*rb.IR, cells, "number_of_vertices");
    ok &= Check(types.IsValid() && types.Type == fides::DataType::UInt8 && types.NumValues == 2 &&
                  types.GetValue<uint8_t>(0) == 5 && types.GetValue<uint8_t>(1) == 9,
                "explicit types: cell types converted to uint8");
    ok &=
      Check(counts.IsValid() && counts.Type == fides::DataType::Int32 && counts.NumValues == 2 &&
              counts.GetValue<int32_t>(0) == 3 && counts.GetValue<int32_t>(1) == 4,
            "explicit types: vertex counts converted to int32");
    RemoveBP(fname);
  }
  {
    fides::OutputBuilder b;
    build(b, { 5, 300 });
    ok &= Check(WriteThrows(fname, b), "explicit types: cell type that does not fit is rejected");
  }
  return ok;
}

// --------------------------------------------------------------------------
// The dims / origin / spacing / start triples are read with the layout the
// Conduit leaf declares. A strided origin (a numpy slice) used to be read as
// if it were contiguous: [10, 20, 30] came out as [10, -99, 20].
// --------------------------------------------------------------------------
bool TestStridedAndByteSwappedTriples()
{
  bool ok = true;
  // Every other element of a wider array, and a slice that starts one
  // element in (a dtype offset).
  std::vector<double> origin = { 10.0, -99.0, 20.0, -99.0, 30.0, -99.0 };
  std::vector<int64_t> dims = { 3, -1, 2, -1, 2, -1 };
  std::vector<int64_t> start = { -7, 4, -7, 0, -7, 6 };

  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                                              static_cast<void*>(dims.data()));
  part["coordinate_system/origin"].set_external(
    conduit::DataType::float64(3, 0, 2 * sizeof(double)), static_cast<void*>(origin.data()));
  // Spacing in the other byte order.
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
  AddField(b, part, "temperature", fides::FieldAssociation::Points, Ramp(12, 0.0));

  const std::string fname = "ir-write-strided-triples.bp";
  WriteOneStep(fname, b);
  auto rb = Read(fname);
  ok &= Check(NumPartitions(*rb.IR) == 1, "triples: one partition");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p = Part(*rb.IR, 0, 0);
  auto triple = [](const conduit::Node& n) -> std::vector<double> {
    conduit::Node values;
    n.to_float64_array(values);
    const double* v = values.as_float64_ptr();
    return { v[0], v[1], v[2] };
  };
  ok &= Check(triple(p["coordinate_system/origin"]) == std::vector<double>{ 10.0, 20.0, 30.0 },
              "triples: strided origin");
  ok &= Check(triple(p["coordinate_system/spacing"]) == std::vector<double>{ 0.5, 1.0, 2.0 },
              "triples: byte-swapped spacing");
  ok &= Check(triple(p["coordinate_system/dims"]) == std::vector<double>{ 3.0, 2.0, 2.0 },
              "triples: strided dims");
  ok &= Check(triple(p["cell_set/start"]) == std::vector<double>{ 4.0, 0.0, 6.0 },
              "triples: strided start with an offset");
  RemoveBP(fname);
  return ok;
}

/// A polydata partition on three points: one line, plus one triangle when
/// \c withPolys (with int32 offsets and connectivity, unlike the lines).
conduit::Node& AddPolyDataBlock(fides::OutputBuilder& b,
                                conduit::Node& item,
                                int64_t firstPoint,
                                bool withLines,
                                bool withPolys)
{
  conduit::Node& part = b.AddPartition(item);
  part["coordinate_system/type"] = "array";
  b.BindBuffer(part["coordinate_system"],
               "values",
               WrapVec(std::vector<double>{ 0, 0, 0, 1, 0, 0, 0, 1, 0 }, 3));
  conduit::Node& cells = part["cell_set"];
  cells["type"] = "polydata";
  if (withLines)
  {
    b.BindBuffer(cells["lines"], "offsets", WrapVec(std::vector<int64_t>{ 0, 2 }));
    b.BindBuffer(cells["lines"], "connectivity", WrapVec(std::vector<int64_t>{ firstPoint, 1 }));
  }
  if (withPolys)
  {
    b.BindBuffer(cells["polys"], "offsets", WrapVec(std::vector<int32_t>{ 0, 3 }));
    b.BindBuffer(cells["polys"], "connectivity", WrapVec(std::vector<int32_t>{ 0, 1, 2 }));
  }
  return part;
}

/// The connectivity of one role of a polydata partition, empty when absent.
std::vector<int64_t> RoleConnectivity(const fides::OutputBuilder& ir,
                                      const conduit::Node& part,
                                      const char* role)
{
  std::vector<int64_t> out;
  if (!part.has_path(std::string("cell_set/") + role))
  {
    return out;
  }
  fides::Buffer conn = fides::BufferFromNode(ir, part["cell_set"][role], "connectivity");
  for (size_t i = 0; i < conn.NumValues; ++i)
  {
    out.push_back(conn.Type == fides::DataType::Int32 ? conn.GetValue<int32_t>(i)
                                                      : conn.GetValue<int64_t>(i));
  }
  return out;
}

// --------------------------------------------------------------------------
// Polydata partitions with different cell kinds. The schema used to list
// only the kinds of the first partition, so cells of a kind the first
// partition lacks were written but never read back; and the blocks of a
// kind only some partitions have did not line up with the partitions.
// --------------------------------------------------------------------------
bool TestPolyDataRolesDifferBetweenPartitions()
{
  bool ok = true;
  const std::string fname = "ir-write-polydata-roles.bp";
  {
    // Partition 0: a line. Partition 1: a triangle. Partition 2: both.
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    AddPolyDataBlock(b, item, 0, true, false);
    AddPolyDataBlock(b, item, 0, false, true);
    AddPolyDataBlock(b, item, 2, true, true);
    WriteOneStep(fname, b);
    auto rb = Read(fname);
    ok &= Check(NumPartitions(*rb.IR) == 3, "polydata roles: three partitions");
    if (NumPartitions(*rb.IR) == 3)
    {
      const std::vector<int64_t> line0 = { 0, 1 }, line2 = { 2, 1 }, tri = { 0, 1, 2 }, none;
      ok &= Check(RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 0), "lines") == line0 &&
                    RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 0), "polys") == none,
                  "polydata roles: partition 0 has its line only");
      ok &= Check(RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 1), "lines") == none &&
                    RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 1), "polys") == tri,
                  "polydata roles: partition 1 has its triangle only");
      ok &= Check(RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 2), "lines") == line2 &&
                    RoleConnectivity(*rb.IR, Part(*rb.IR, 0, 2), "polys") == tri,
                  "polydata roles: partition 2 has both");
    }
    RemoveBP(fname);
  }
  {
    // One kind with int64 offsets in one partition and int32 in another.
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    AddPolyDataBlock(b, item, 0, false, true);
    conduit::Node& part = AddPolyDataBlock(b, item, 0, false, false);
    b.BindBuffer(part["cell_set/polys"], "offsets", WrapVec(std::vector<int64_t>{ 0, 3 }));
    b.BindBuffer(part["cell_set/polys"], "connectivity", WrapVec(std::vector<int32_t>{ 0, 1, 2 }));
    ok &= Check(WriteThrows(fname, b), "polydata roles: element types must agree");
  }
  {
    // A kind that first appears at the second step has no variable.
    bool threw = false;
    {
      fides::io::DataSetWriter writer(fname);
      try
      {
        for (bool withPolys : { false, true })
        {
          fides::OutputBuilder b;
          AddPolyDataBlock(b, b.AddItem(), 0, true, withPolys);
          writer.BeginStep();
          writer.Write(b);
          writer.EndStep();
        }
      }
      catch (const std::runtime_error&)
      {
        threw = true;
      }
    } // the writer closes the file before it is removed
    ok &= Check(threw, "polydata roles: a kind that appears after the first step is rejected");
    RemoveBP(fname);
  }
  return ok;
}

// --------------------------------------------------------------------------
// Field filter configuration. The filter is applied by the writer, so the
// schema (ReadMetaData) and the IR read back must agree with it.
// --------------------------------------------------------------------------
bool CheckFieldSet(const std::string& fname,
                   const std::set<std::string>& expected,
                   const std::string& label)
{
  bool ok = true;
  auto rb = Read(fname);
  ok &= Check(MetaDataFieldNames(rb.MetaData) == expected, label + ": ReadMetaData field list");
  ok &= Check(NumPartitions(*rb.IR) == 1, label + ": one partition");
  if (NumPartitions(*rb.IR) == 1)
  {
    auto names = FieldNames(Part(*rb.IR, 0, 0));
    std::set<std::string> got(names.begin(), names.end());
    ok &= Check(got == expected, label + ": IR field list");
  }
  return ok;
}

bool TestFieldFilters()
{
  bool ok = true;
  const int64_t dims[3] = { 3, 3, 2 };
  const int64_t start[3] = { 0, 0, 0 };
  auto makeIR = [&](fides::OutputBuilder& b) {
    conduit::Node& part = AddUniformBlock(b, b.AddItem(), dims, start, 0.0);
    AddField(b, part, "density", fides::FieldAssociation::Points, Ramp(18, 50.0));
  };

  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-one.bp";
    WriteOneStep(
      fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteFields({ "temperature" }); });
    ok &= CheckFieldSet(fname, { "temperature" }, "filter one");
    auto rb = Read(fname);
    if (NumPartitions(*rb.IR) == 1)
    {
      const conduit::Node* temp = FindField(Part(*rb.IR, 0, 0), "temperature");
      ok &= Check(temp != nullptr, "filter one: temperature readable");
      if (temp)
      {
        ok &= SameDoubles(fides::BufferFromNode(*rb.IR, *temp, "values"),
                          Ramp(18, 0.0),
                          "filter one: temperature values");
      }
    }
  }
  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-mixed.bp";
    WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) {
      w.SetWriteFields({ "pressure", "density", "pressure" });
    });
    ok &= CheckFieldSet(fname, { "pressure", "density" }, "filter point+cell, deduplicated");
  }
  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-none.bp";
    WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteAllFields(false); });
    ok &= CheckFieldSet(fname, {}, "SetWriteAllFields(false)");
  }
  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-empty.bp";
    WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteFields({}); });
    ok &= CheckFieldSet(fname, {}, "SetWriteFields({})");
  }
  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-reenable.bp";
    WriteOneStep(fname, b, [](fides::io::DataSetWriter& w) {
      w.SetWriteFields({ "temperature" });
      w.SetWriteAllFields(true);
    });
    ok &= CheckFieldSet(
      fname, { "temperature", "pressure", "density" }, "SetWriteAllFields(true) after a filter");
  }
  {
    fides::OutputBuilder b;
    makeIR(b);
    const std::string fname = "ir-write-filter-unknown.bp";
    WriteOneStep(
      fname, b, [](fides::io::DataSetWriter& w) { w.SetWriteFields({ "no_such_field" }); });
    ok &= CheckFieldSet(fname, {}, "filter naming an unknown field writes nothing");
  }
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
    ok &= TestUniformNonZeroExtent();
    ok &= TestMultiStep();
    ok &= TestMultiBlock();
    ok &= TestMixedShapesRejected();
    ok &= TestEmptyPartitionRejected();
    ok &= TestMismatchedSizesRejected();
    ok &= TestImplicitCoordsWithUnstructuredCellsRejected();
    ok &= TestForeignLeavesWritten();
    ok &= TestStructuredStart();
    ok &= TestWholeDataSetFields();
    ok &= TestWholeDataSetFieldRules();
    ok &= TestInconsistentFieldsRejected();
    ok &= TestCollectionFieldsPerItemAcrossSteps();
    ok &= TestFieldNameCollisions();
    ok &= TestCollectionItemsKeepTheirGeometry();
    ok &= TestCollectionFieldFilter();
    ok &= TestExplicitCellIntegerTypes();
    ok &= TestStridedAndByteSwappedTriples();
    ok &= TestPolyDataRolesDifferBetweenPartitions();
    ok &= TestFieldFilters();
  }
  catch (const std::exception& e)
  {
    std::cerr << "Unexpected exception: " << e.what() << std::endl;
    ok = false;
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "test-ir-write passed" : "test-ir-write FAILED") << std::endl;
  return ok ? 0 : 1;
}
