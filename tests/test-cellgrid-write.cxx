//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round-trip tests for the cell_grid write path: hand-build a one-cell
// vtkDGHex cell_grid IR (shape attribute with values / connectivity /
// ghost-node roles plus offset and blanked, and a discontinuous scalar0
// attribute), write it with fides::io::DataSetWriter, read it back through
// DataSetReader and compare the cell_grid IR (docs/dev/ir.md). Also covers
// several partitions with mixed cell types, empty partitions, partitions
// listing the same content in different orders, several steps (with and
// without a static shape), field selection, the partitions VTK gives for
// grids made by vtkUnstructuredGridToCellGrid (whose cell types share their
// arrays), and the structure checks that reject partitions which cannot be
// written as one block per partition.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

using fides_test::Check;
using fides_test::RemoveBP;
using fides_test::WrapVec;

template <typename T>
std::vector<T> Flatten(const fides::Buffer& b)
{
  std::vector<T> out;
  if (!b.IsValid())
  {
    return out;
  }
  const size_t n = b.NumValues * static_cast<size_t>(b.NumComponents);
  out.reserve(n);
  for (size_t i = 0; i < n; ++i)
  {
    switch (b.Type)
    {
      case fides::DataType::Float32:
        out.push_back(static_cast<T>(b.GetPointer<float>()[i]));
        break;
      case fides::DataType::Float64:
        out.push_back(static_cast<T>(b.GetPointer<double>()[i]));
        break;
      case fides::DataType::Int32:
        out.push_back(static_cast<T>(b.GetPointer<int32_t>()[i]));
        break;
      case fides::DataType::Int64:
        out.push_back(static_cast<T>(b.GetPointer<int64_t>()[i]));
        break;
      case fides::DataType::UInt8:
        out.push_back(static_cast<T>(b.GetPointer<uint8_t>()[i]));
        break;
      default:
        out.push_back(T{});
        break;
    }
  }
  return out;
}

const conduit::Node* FindAttribute(const conduit::Node& cg, const std::string& name)
{
  if (!cg.has_child("attributes"))
  {
    return nullptr;
  }
  const conduit::Node& attrs = cg["attributes"];
  for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
  {
    if (attrs[j]["name"].as_string() == name)
    {
      return &attrs[j];
    }
  }
  return nullptr;
}

const conduit::Node* FindPerCellType(const conduit::Node& attr, const std::string& cellType)
{
  if (!attr.has_child("per_cell_type"))
  {
    return nullptr;
  }
  const conduit::Node& pct = attr["per_cell_type"];
  for (conduit::index_t k = 0; k < pct.number_of_children(); ++k)
  {
    if (pct[k]["cell_type_name"].as_string() == cellType)
    {
      return &pct[k];
    }
  }
  return nullptr;
}

void AddRole(fides::OutputBuilder& b,
             conduit::Node& perType,
             const std::string& role,
             const std::string& group,
             const std::string& arrayName,
             const fides::Buffer& data)
{
  conduit::Node& r = perType["roles"][role];
  r["group"] = group;
  r["array_name"] = arrayName;
  b.BindBuffer(r, "data", data);
}

/// One unit-cube hexahedron: 8 corner points (shared through the
/// "coordinates" group), one 8-corner connectivity tuple, a ghost mark per
/// corner, and 8 discontinuous scalar0 DOFs.
void BuildMinimalCellGrid(fides::OutputBuilder& b)
{
  conduit::Node& item = b.AddItem();
  conduit::Node& part = b.AddPartition(item);
  conduit::Node& cg = part["cell_grid"];

  conduit::Node& ct = cg["cell_types"].append();
  ct["cell_type_name"] = "vtkDGHex";
  ct["shape_name"] = "hexahedron";

  std::vector<double> points;
  points.reserve(24);
  for (int i = 0; i < 8; i++)
  {
    points.push_back((i & 1) ? 1.0 : 0.0);
    points.push_back((i & 2) ? 1.0 : 0.0);
    points.push_back((i & 4) ? 1.0 : 0.0);
  }
  std::vector<int32_t> conn = { 0, 1, 2, 3, 4, 5, 6, 7 };
  std::vector<uint8_t> ghost = { 0, 0, 0, 0, 1, 1, 1, 1 };
  std::vector<double> scalar0(8);
  for (int i = 0; i < 8; i++)
  {
    scalar0[i] = 42.0 + i;
  }

  fides::Buffer pointsBuf = WrapVec(points, 3);
  fides::Buffer connBuf = WrapVec(conn, 8);
  fides::Buffer ghostBuf = WrapVec(ghost);
  fides::Buffer scalar0Buf = WrapVec(scalar0);

  // Shape attribute (R^3, 3 components, DOF sharing on "coordinates") with
  // a non-zero offset, the blanked flag and a ghost-node role.
  conduit::Node& shape = cg["attributes"].append();
  shape["name"] = "shape";
  shape["space"] = "\xE2\x84\x9D\xC2\xB3"; // ℝ³
  shape["components"] = static_cast<conduit::int32>(3);
  shape["is_shape"] = static_cast<conduit::uint8>(1);
  conduit::Node& shapeHex = shape["per_cell_type"].append();
  shapeHex["cell_type_name"] = "vtkDGHex";
  shapeHex["function_space"] = "HGRAD";
  shapeHex["basis"] = "C";
  shapeHex["order"] = static_cast<conduit::int32>(1);
  shapeHex["dof_sharing"] = "coordinates";
  shapeHex["offset"] = static_cast<conduit::int64>(7);
  shapeHex["blanked"] = static_cast<conduit::uint8>(1);
  AddRole(b, shapeHex, "values", "coordinates", "dg points", pointsBuf);
  AddRole(b, shapeHex, "connectivity", "vtkDGHex", "conn", connBuf);
  AddRole(b, shapeHex, "ghost-node", "vtkDGHex", "ghostnodes", ghostBuf);

  // scalar0 attribute: discontinuous, 8 DOFs per cell.
  conduit::Node& s0 = cg["attributes"].append();
  s0["name"] = "scalar0";
  s0["space"] = "\xE2\x84\x9D\xC2\xB9"; // ℝ¹
  s0["components"] = static_cast<conduit::int32>(1);
  s0["is_shape"] = static_cast<conduit::uint8>(0);
  conduit::Node& s0Hex = s0["per_cell_type"].append();
  s0Hex["cell_type_name"] = "vtkDGHex";
  s0Hex["function_space"] = "HGRAD";
  s0Hex["basis"] = "C";
  s0Hex["order"] = static_cast<conduit::int32>(1);
  s0Hex["dof_sharing"] = "";
  AddRole(b, s0Hex, "values", "scalar0", "dg scalar0", scalar0Buf);
  AddRole(b, s0Hex, "connectivity", "vtkDGHex", "conn", connBuf);
}

bool TestCellGridRoundTrip()
{
  const std::string filename = "test-cellgrid-write.bp";
  RemoveBP(filename);

  fides::OutputBuilder original;
  BuildMinimalCellGrid(original);

  // Write
  {
    fides::io::DataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(original);
    writer.EndStep();
    writer.Close();
  }

  // Read back: the schema was embedded in the BP file, so the reader can
  // use the BPFile mode without an external JSON.
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  fides::metadata::MetaData selections;
  auto ir = reader.ReadDataSet(paths, selections);
  const conduit::Node& root = ir->GetOutputNode();

  bool ok = Check(root.has_child("items") && root["items"].number_of_children() == 1,
                  "round-trip: expected 1 item");
  ok = ok &&
    Check(root["items"][0].has_child("partitions") &&
            root["items"][0]["partitions"].number_of_children() == 1,
          "round-trip: expected 1 partition");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& part = root["items"][0]["partitions"][0];
  ok = ok && Check(part.has_child("cell_grid"), "round-trip: expected a cell_grid partition");
  ok = ok &&
    Check(!part.has_child("coordinate_system") && !part.has_child("cell_set"),
          "round-trip: cell_grid partition must not carry coordinate_system / cell_set");
  if (!part.has_child("cell_grid"))
  {
    return ok;
  }
  const conduit::Node& cg = part["cell_grid"];

  ok = ok &&
    Check(cg.has_child("cell_types") && cg["cell_types"].number_of_children() == 1 &&
            cg["cell_types"][0]["cell_type_name"].as_string() == "vtkDGHex" &&
            cg["cell_types"][0]["shape_name"].as_string() == "hexahedron",
          "round-trip: single vtkDGHex / hexahedron cell type");

  // Two attributes: shape + scalar0.
  ok = ok &&
    Check(cg.has_child("attributes") && cg["attributes"].number_of_children() == 2,
          "round-trip: expected 2 cell attributes, got " +
            std::to_string(cg.has_child("attributes") ? cg["attributes"].number_of_children() : 0));

  const conduit::Node* shape = FindAttribute(cg, "shape");
  ok = ok && Check(shape != nullptr, "round-trip: missing shape attribute");
  if (shape)
  {
    ok = ok && Check((*shape)["is_shape"].to_uint8() == 1, "round-trip: shape is_shape");
    ok = ok && Check((*shape)["components"].to_int32() == 3, "round-trip: shape components != 3");
    ok = ok &&
      Check((*shape)["space"].as_string() == "\xE2\x84\x9D\xC2\xB3", "round-trip: shape space");
    const conduit::Node* hex = FindPerCellType(*shape, "vtkDGHex");
    ok = ok && Check(hex != nullptr, "round-trip: shape has no vtkDGHex entry");
    if (hex)
    {
      ok = ok &&
        Check((*hex)["function_space"].as_string() == "HGRAD",
              "round-trip: shape function_space mismatch (" + (*hex)["function_space"].as_string() +
                ")");
      ok = ok && Check((*hex)["basis"].as_string() == "C", "round-trip: shape basis mismatch");
      ok = ok && Check((*hex)["order"].to_int32() == 1, "round-trip: shape order mismatch");
      ok = ok &&
        Check((*hex)["dof_sharing"].as_string() == "coordinates",
              "round-trip: shape dof_sharing mismatch");
      // Source-spec scalars.
      ok = ok &&
        Check(hex->has_child("offset") && (*hex)["offset"].to_int64() == 7,
              "round-trip: offset mismatch");
      ok = ok &&
        Check(hex->has_child("blanked") && (*hex)["blanked"].to_uint8() == 1,
              "round-trip: blanked expected true");

      ok = ok && Check(hex->has_child("roles"), "round-trip: shape has no roles");
      if (hex->has_child("roles"))
      {
        const conduit::Node& roles = (*hex)["roles"];
        ok = ok &&
          Check(roles.has_child("values") && roles.has_child("connectivity") &&
                  roles.has_child("ghost-node"),
                "round-trip: shape roles values / connectivity / ghost-node");
        if (roles.has_child("values"))
        {
          ok = ok &&
            Check(roles["values"]["group"].as_string() == "coordinates" &&
                    roles["values"]["array_name"].as_string() == "dg points",
                  "round-trip: shape values role group / array_name");
          auto pts = Flatten<double>(fides::BufferFromNode(*ir, roles["values"], "data"));
          ok = ok && Check(pts.size() == 24, "round-trip: shape values has 8 x 3 entries");
          bool ptsMatch = pts.size() == 24;
          for (int i = 0; ptsMatch && i < 8; ++i)
          {
            ptsMatch = pts[3 * i] == ((i & 1) ? 1.0 : 0.0) &&
              pts[3 * i + 1] == ((i & 2) ? 1.0 : 0.0) && pts[3 * i + 2] == ((i & 4) ? 1.0 : 0.0);
          }
          ok = ok && Check(ptsMatch, "round-trip: shape points mismatch");
        }
        if (roles.has_child("connectivity"))
        {
          auto conn = Flatten<int64_t>(fides::BufferFromNode(*ir, roles["connectivity"], "data"));
          ok = ok &&
            Check(conn == std::vector<int64_t>{ 0, 1, 2, 3, 4, 5, 6, 7 },
                  "round-trip: shape connectivity mismatch");
        }
        if (roles.has_child("ghost-node"))
        {
          ok = ok &&
            Check(roles["ghost-node"]["group"].as_string() == "vtkDGHex" &&
                    roles["ghost-node"]["array_name"].as_string() == "ghostnodes",
                  "round-trip: ghost-node role group / array_name");
          auto ghost = Flatten<int>(fides::BufferFromNode(*ir, roles["ghost-node"], "data"));
          ok = ok &&
            Check(ghost == std::vector<int>{ 0, 0, 0, 0, 1, 1, 1, 1 },
                  "round-trip: ghost marks mismatch");
        }
      }
    }
  }

  const conduit::Node* scalar0 = FindAttribute(cg, "scalar0");
  ok = ok && Check(scalar0 != nullptr, "round-trip: missing scalar0 attribute");
  if (scalar0)
  {
    ok = ok && Check((*scalar0)["is_shape"].to_uint8() == 0, "round-trip: scalar0 is not shape");
    ok =
      ok && Check((*scalar0)["components"].to_int32() == 1, "round-trip: scalar0 components != 1");
    const conduit::Node* hex = FindPerCellType(*scalar0, "vtkDGHex");
    ok = ok && Check(hex != nullptr, "round-trip: scalar0 has no vtkDGHex entry");
    if (hex)
    {
      ok = ok &&
        Check((*hex)["dof_sharing"].as_string().empty(), "round-trip: scalar0 dof_sharing empty");
      ok = ok &&
        Check(!hex->has_child("offset") || (*hex)["offset"].to_int64() == 0,
              "round-trip: scalar0 offset defaults to 0");
      ok = ok &&
        Check(!hex->has_child("blanked") || (*hex)["blanked"].to_uint8() == 0,
              "round-trip: scalar0 blanked defaults to false");
      ok = ok &&
        Check(hex->has_child("roles") && (*hex)["roles"].has_child("values") &&
                (*hex)["roles"].has_child("connectivity"),
              "round-trip: scalar0 roles values / connectivity");
      if (hex->has_child("roles") && (*hex)["roles"].has_child("values"))
      {
        auto vals = Flatten<double>(fides::BufferFromNode(*ir, (*hex)["roles/values"], "data"));
        ok = ok &&
          Check(vals.size() == 8,
                "round-trip: scalar0 wrong value count " + std::to_string(vals.size()));
        bool valuesMatch = vals.size() == 8;
        for (size_t i = 0; valuesMatch && i < 8; i++)
        {
          valuesMatch = std::abs(vals[i] - (42.0 + static_cast<double>(i))) < 1e-12;
        }
        ok = ok && Check(valuesMatch, "round-trip: scalar0 values mismatch");
      }
    }
  }

  if (ok)
  {
    std::cout << "TestCellGridRoundTrip passed" << std::endl;
  }
  return ok;
}

/// Write one unnamed item of cell-grid partitions per step.
void WritePDS(const std::string& filename,
              const std::vector<std::vector<cgir::CellGridOptions>>& steps,
              const std::set<std::string>* fields = nullptr,
              bool withTime = false,
              const std::set<std::string>& staticAttributes = {},
              const std::string& engine = "BP5")
{
  fides::io::DataSetWriter writer(filename, engine);
  if (fields)
  {
    writer.SetWriteFields(*fields);
  }
  writer.SetStaticCellAttributes(staticAttributes);
  for (size_t step = 0; step < steps.size(); ++step)
  {
    fides::OutputBuilder b;
    cgir::AddCellGridItem(b, "", steps[step]);
    writer.BeginStep();
    if (withTime)
    {
      writer.SetCurrentTime(0.5 * static_cast<double>(step));
    }
    writer.Write(b);
    writer.EndStep();
  }
  writer.Close();
}

/// Three partitions with two cell types each, distinct values per
/// partition, and an empty (zero-cell) partition in the middle that the
/// writer skips.
bool TestMultiPartition()
{
  const std::string filename = "test-cellgrid-write-multi.bp";
  RemoveBP(filename);

  std::vector<cgir::CellGridOptions> opts(3);
  for (size_t i = 0; i < opts.size(); ++i)
  {
    opts[i].CellTypes = { "vtkDGHex", "vtkDGTet" };
    opts[i].CellsPerType = static_cast<int>(i) + 1;
    opts[i].Offset = 10.0 * static_cast<double>(i);
    opts[i].Scalars = { "scalar0", "scalar1" };
  }
  cgir::CellGridOptions empty = opts[0];
  empty.CellsPerType = 0;
  WritePDS(filename, { { opts[0], empty, opts[1], opts[2] } });

  bool ok = Check(cgir::NumberOfBlocks(filename) == 3,
                  "multi-partition: expected 3 blocks, got " +
                    std::to_string(cgir::NumberOfBlocks(filename)));
  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 3,
             "multi-partition: expected 1 item of 3 partitions"))
  {
    return false;
  }
  for (conduit::index_t i = 0; i < 3; ++i)
  {
    ok = cgir::CheckCellGrid(*ir,
                             items[0]["partitions"][i],
                             opts[static_cast<size_t>(i)],
                             "multi-partition " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestMultiPartition passed" << std::endl;
  }
  return ok;
}

/// Partitions with the same content, listed in different orders: the cell
/// types, the attributes and their per-cell-type entries in the order of
/// the first partition, reversed, and again in order. A producer may list
/// them in any order (a copy of a vtkCellGrid, for one, may list its cell
/// types in another order than the original), so partitions that differ
/// only by order must not be treated as having different structures.
bool TestPartitionOrder()
{
  const std::string filename = "test-cellgrid-write-order.bp";
  RemoveBP(filename);

  cgir::CellGridOptions opts;
  opts.CellTypes = { "vtkDGHex", "vtkDGTet" };
  opts.Scalars = { "scalar0", "scalar1" };
  cgir::CellGridOptions reversed = opts;
  reversed.Reversed = true;

  try
  {
    WritePDS(filename, { { opts, reversed, opts } });
  }
  catch (const std::exception& e)
  {
    return Check(false, std::string("partition order: write failed: ") + e.what());
  }

  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 3,
             "partition order: expected 1 item of 3 partitions"))
  {
    return false;
  }
  bool ok = true;
  for (conduit::index_t i = 0; i < 3; ++i)
  {
    ok = cgir::CheckCellGrid(
           *ir, items[0]["partitions"][i], opts, "partition order " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestPartitionOrder passed" << std::endl;
  }
  return ok;
}

/// Three steps with time values, read back by streaming. By default every
/// attribute is dynamic; with the shape marked static the reader keeps the
/// first step's points while the scalars change every step.
bool TestSteps(bool staticShape)
{
  const std::string filename =
    std::string("test-cellgrid-write-steps") + (staticShape ? "-static" : "") + ".bp";
  const std::string label = staticShape ? "static steps" : "steps";
  RemoveBP(filename);

  std::vector<cgir::CellGridOptions> opts(3);
  std::vector<std::vector<cgir::CellGridOptions>> steps;
  for (size_t step = 0; step < opts.size(); ++step)
  {
    opts[step].Offset = 10.0 * static_cast<double>(step);
    steps.push_back({ opts[step], opts[step] });
  }
  WritePDS(filename,
           steps,
           nullptr,
           /*withTime=*/true,
           staticShape ? std::set<std::string>{ "shape" } : std::set<std::string>{});

  bool ok = true;
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    auto md = reader.ReadMetaData(cgir::Paths(filename));
    ok = Check(md.Has(fides::keys::TIME_ARRAY()) &&
                 md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data ==
                   std::vector<double>{ 0.0, 0.5, 1.0 },
               label + ": missing or wrong time values") &&
      ok;
  }

  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
  fides::metadata::MetaData selections;
  for (size_t step = 0; step < opts.size(); ++step)
  {
    if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
               label + ": PrepareNextStep failed at step " + std::to_string(step)))
    {
      return false;
    }
    auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
    const conduit::Node& items = cgir::Items(*ir);
    if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 2,
               label + ": expected 2 partitions at step " + std::to_string(step)))
    {
      ok = false;
      continue;
    }
    for (conduit::index_t i = 0; i < 2; ++i)
    {
      ok = cgir::CheckCellGrid(*ir,
                               items[0]["partitions"][i],
                               opts[step],
                               label + ": step " + std::to_string(step) + " partition " +
                                 std::to_string(i),
                               staticShape ? std::optional<double>(0.0) : std::nullopt) &&
        ok;
    }
  }
  ok = Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::EndOfStream,
             label + ": expected end of stream after 3 steps") &&
    ok;
  if (ok)
  {
    std::cout << "TestSteps(" << label << ") passed" << std::endl;
  }
  return ok;
}

/// SetWriteFields applies to cell attributes; the shape is always kept.
bool TestFieldSelection()
{
  const std::string filename = "test-cellgrid-write-fields.bp";
  RemoveBP(filename);

  cgir::CellGridOptions o;
  o.Scalars = { "scalar0", "scalar1" };
  const std::set<std::string> fields{ "scalar1" };
  WritePDS(filename, { { o } }, &fields);

  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 1,
             "fields: expected 1 partition"))
  {
    return false;
  }
  const conduit::Node& attrs = items[0]["partitions"][0]["cell_grid/attributes"];
  bool ok = Check(attrs.number_of_children() == 2,
                  "fields: expected shape + scalar1, got " +
                    std::to_string(attrs.number_of_children()) + " attributes");
  ok = Check(cgir::FindNamed(attrs, "name", "shape") != nullptr, "fields: shape dropped") && ok;
  ok = Check(cgir::FindNamed(attrs, "name", "scalar1") != nullptr, "fields: scalar1 missing") && ok;
  ok = Check(cgir::FindNamed(attrs, "name", "scalar0") == nullptr,
             "fields: scalar0 written although not selected") &&
    ok;
  if (ok)
  {
    std::cout << "TestFieldSelection passed" << std::endl;
  }
  return ok;
}

/// Two partitions as VTK gives them for grids made by
/// vtkUnstructuredGridToCellGrid (cgir::AddConvertedPartition), each with
/// hexes and tets, written as one item and read back. Each field is one
/// array shared by both cell types and named after each of them, so it is
/// written and read back once per cell type, and every attribute must
/// still read back with the cell counts and values written.
bool TestConvertedGrid()
{
  const std::string filename = "test-cellgrid-write-converted.bp";
  RemoveBP(filename);

  fides::OutputBuilder written;
  conduit::Node& item = cgir::AddItem(written);
  cgir::AddConvertedPartition(written, item, "hthh", 0.0);
  cgir::AddConvertedPartition(written, item, "tht", 20.0);
  try
  {
    fides::io::DataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(written);
    writer.EndStep();
    writer.Close();
  }
  catch (const std::exception& e)
  {
    return Check(false, std::string("converted: write failed: ") + e.what());
  }

  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 2,
             "converted: expected 1 item of 2 partitions"))
  {
    return false;
  }
  bool ok = true;
  for (conduit::index_t i = 0; i < 2; ++i)
  {
    ok = cgir::SameCellGrid(written,
                            item["partitions"][i],
                            *ir,
                            items[0]["partitions"][i],
                            "converted " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestConvertedGrid passed" << std::endl;
  }
  return ok;
}

/// Partitions that cannot be written as one block per partition are
/// rejected with a message naming the problem.
bool TestStructureErrors()
{
  const std::string filename = "test-cellgrid-write-errors.bp";
  bool ok = true;
  auto expectThrow = [&](const std::vector<std::vector<cgir::CellGridOptions>>& steps,
                         const std::string& expected,
                         const std::string& label,
                         const std::set<std::string>& staticAttributes = {}) {
    RemoveBP(filename);
    ok = cgir::Throws([&]() { WritePDS(filename, steps, nullptr, false, staticAttributes); },
                      expected,
                      label) &&
      ok;
  };

  cgir::CellGridOptions base;
  cgir::CellGridOptions order2 = base;
  order2.ShapeOrder = 2;
  expectThrow(
    { { base, order2 } }, "shape/vtkDGHex/order", "errors: partitions with different shape order");

  cgir::CellGridOptions floats = base;
  floats.FloatScalars = true;
  expectThrow({ { base, floats } },
              "variable 'scalar0/vtkDGHex'",
              "errors: partitions with different element types");

  cgir::CellGridOptions twoTypes;
  twoTypes.CellTypes = { "vtkDGHex", "vtkDGTet" };
  cgir::CellGridOptions noTets = twoTypes;
  noTets.CellCounts = { 2, 0 };
  // A partition with a cell type registered without cells puts empty blocks
  // of that type's variables (rule 3 of the write rules): only BP5 and SST
  // read them back, so BP4 refuses the write, and BP5 writes it, the
  // partition reading back without the cell type.
  RemoveBP(filename);
  ok = cgir::Throws(
         [&]() {
           WritePDS(filename, { { twoTypes, noTets } }, nullptr, false, {}, "BP4");
         },
         "Only the BP5 and SST engines read empty blocks back",
         "errors: partition without cells of a registered cell type (BP4)") &&
    ok;
  {
    RemoveBP(filename);
    const std::string label = "partition without cells of a registered cell type (BP5)";
    std::string error;
    try
    {
      WritePDS(filename, { { twoTypes, noTets } });
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    if (Check(error.empty(), label + ": written: " + error))
    {
      auto ir = cgir::ReadIR(filename);
      const conduit::Node& items = cgir::Items(*ir);
      cgir::CellGridOptions hexOnly = twoTypes;
      hexOnly.CellTypes = { "vtkDGHex" };
      if (Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 2,
                label + ": expected 1 item of 2 partitions"))
      {
        ok = cgir::CheckCellGrid(*ir, items[0]["partitions"][0], twoTypes, label + " 0") && ok;
        ok = cgir::CheckCellGrid(*ir, items[0]["partitions"][1], hexOnly, label + " 1") && ok;
      }
      else
      {
        ok = false;
      }
    }
    else
    {
      ok = false;
    }
  }

  cgir::CellGridOptions more = base;
  more.Scalars = { "scalar0", "scalar1" };
  expectThrow({ { base }, { more } },
              "cannot change between steps",
              "errors: structure changed between steps");

  expectThrow({ { base }, { base, base } },
              "cannot change or disappear between steps, but this MPI rank has 2 partitions in "
              "this step and had 1 in the first",
              "errors: partition count changed with a static shape",
              { "shape" });

  // An item holding a cell grid and a data set.
  {
    RemoveBP(filename);
    ok = cgir::Throws(
           [&]() {
             fides::OutputBuilder b;
             conduit::Node& item = cgir::AddItem(b);
             cgir::AddCellGridPartition(b, item, base);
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
             fides::io::DataSetWriter writer(filename);
             writer.BeginStep();
             writer.Write(b);
             writer.EndStep();
           },
           "DataSetWriter: item '' mixes data set and cell grid partitions",
           "errors: item mixing cell_grid and data set partitions") &&
      ok;
  }

  if (ok)
  {
    std::cout << "TestStructureErrors passed" << std::endl;
  }
  return ok;
}

} // namespace

int main(int /*argc*/, char** /*argv*/)
{
#if FIDES_USE_MPI
  // Many of fides' MPI-aware paths assume MPI is initialized.
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized)
  {
    MPI_Init(nullptr, nullptr);
  }
#endif

  bool ok = TestCellGridRoundTrip();
  ok = TestMultiPartition() && ok;
  ok = TestPartitionOrder() && ok;
  ok = TestSteps(/*staticShape=*/false) && ok;
  ok = TestSteps(/*staticShape=*/true) && ok;
  ok = TestFieldSelection() && ok;
  ok = TestConvertedGrid() && ok;
  ok = TestStructureErrors() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
