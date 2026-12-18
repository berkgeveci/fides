//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Materializes the standard fixtures with the public Viskores adapter
// (ReadDataSet + fides::ToViskores / ToViskoresCollection) and checks the
// item / partition structure, and takes a named collection through
// FromViskoresCollection and back.
//
// Usage: test-viskores-ir-adapter <fides/tests source dir>

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include "TestUtilities.h"

#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/ArrayHandleXGCCoordinates.h>
#include <viskores/cont/CellSetExtrude.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/DataSetBuilderUniform.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

using fides_test::Check;

namespace
{

/// Number of items in the IR and whether they are named (a collection).
conduit::index_t NumberOfItems(const fides::OutputBuilder& ir)
{
  const conduit::Node& root = ir.GetOutputNode();
  return root.has_child("items") ? root["items"].number_of_children() : 0;
}

bool HasNamedItems(const fides::OutputBuilder& ir)
{
  return NumberOfItems(ir) > 0 && ir.GetOutputNode()["items"][0].has_child("name");
}

bool TestStructured(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/structured.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  ok &= Check(NumberOfItems(*ir) == 1 && !HasNamedItems(*ir), "structured: single unnamed item");
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() == 2, "structured: two partitions");
  if (pds.GetNumberOfPartitions() < 1)
  {
    return false;
  }
  const auto& ds = pds.GetPartition(0);
  ok &= Check(ds.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
              "structured: CellSetStructured<3>");
  if (ds.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
  {
    auto cs = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
    auto dims = cs.GetPointDimensions();
    ok &= Check(dims[0] == 6 && dims[1] == 6 && dims[2] == 9, "structured: dims 6 6 9");
  }
  ok &= Check(ds.HasPointField("density"), "structured: density point field");
  ok &= Check(ds.GetNumberOfPoints() == 6 * 6 * 9, "structured: point count");

  // A single item is also a collection of one.
  auto coll = fides::ToViskoresCollection(*ir);
  ok &= Check(coll.size() == 1 && coll[0].GetNumberOfPartitions() == 2,
              "structured: ToViskoresCollection gives the one item");
  return ok;
}

bool TestUniform(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/cartesian.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() >= 1, "uniform: partitions");
  for (viskores::Id i = 0; i < pds.GetNumberOfPartitions(); ++i)
  {
    const auto& ds = pds.GetPartition(i);
    ok &= Check(ds.GetCoordinateSystem()
                  .GetData()
                  .IsType<viskores::cont::ArrayHandleUniformPointCoordinates>(),
                "uniform: ArrayHandleUniformPointCoordinates");
    ok &= Check(ds.HasPointField("density"), "uniform: density point field");
    // The block start is folded into the local origin.
    const conduit::Node& part = ir->GetOutputNode()["items"][0]["partitions"][i];
    if (part.has_path("cell_set/start"))
    {
      const conduit::int64* start = part["cell_set/start"].as_int64_ptr();
      const double* spacing = part["coordinate_system/spacing"].as_float64_ptr();
      auto coords = ds.GetCoordinateSystem()
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
      auto origin = coords.ReadPortal().GetOrigin();
      ok &= Check(std::abs(origin[0] - static_cast<double>(start[0]) * spacing[0]) < 1e-6,
                  "uniform: start folded into local origin");
    }
  }
  return ok;
}

bool TestSingleType(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/vtk-uns-grid-2.json");
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = src + "/data/tris-blocks.bp";
  reader.ReadMetaData(paths);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() >= 1, "single_type: partitions");
  if (pds.GetNumberOfPartitions() < 1)
  {
    return false;
  }
  const auto& ds = pds.GetPartition(0);
  ok &= Check(ds.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>(),
              "single_type: CellSetSingleType");
  ok &= Check(ds.GetNumberOfCells() > 0, "single_type: has cells");
  ok &= Check(ds.HasPointField("dpot") && ds.HasPointField("dpot2"), "single_type: fields");
  return ok;
}

bool TestCollection(const std::string& src)
{
  bool ok = true;
  const std::string file = src + "/data/pdc-collection.bp";
  fides::io::DataSetReader reader(file, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", file } };
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  ok &= Check(NumberOfItems(*ir) == 2 && HasNamedItems(*ir), "collection: two named items");
  auto coll = fides::ToViskoresCollection(*ir);
  ok &= Check(coll.size() == 2, "collection: two PartitionedDataSets");
  for (const auto& pds : coll)
  {
    ok &= Check(pds.GetNumberOfPartitions() >= 1, "collection: item has partitions");
  }
  // ToViskores is the first item.
  if (coll.size() == 2)
  {
    ok &= Check(fides::ToViskores(*ir).GetNumberOfPartitions() == coll[0].GetNumberOfPartitions(),
                "collection: ToViskores gives the first item");
  }
  return ok;
}

// Named Viskores data sets -> collection IR -> Viskores again.
bool TestCollectionFromViskores()
{
  bool ok = true;
  auto makeItem = [](viskores::Id nx, viskores::FloatDefault value) {
    auto ds = viskores::cont::DataSetBuilderUniform::Create(
      viskores::Id3(nx, 2, 2), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
    std::vector<viskores::FloatDefault> values(static_cast<size_t>(ds.GetNumberOfPoints()), value);
    ds.AddPointField("rho", values);
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);
    return pds;
  };
  const std::vector<std::string> names = { "inner", "outer" };
  const std::vector<viskores::cont::PartitionedDataSet> datasets = { makeItem(2, 1.0f),
                                                                     makeItem(3, 2.0f) };

  fides::OutputBuilder builder;
  fides::FromViskoresCollection(names, datasets, builder);
  const conduit::Node& items = builder.GetOutputNode()["items"];
  ok &= Check(items.number_of_children() == 2, "from-collection: two items");
  if (items.number_of_children() != 2)
  {
    return false;
  }
  ok &= Check(items[0]["name"].as_string() == "inner" && items[1]["name"].as_string() == "outer",
              "from-collection: item names in order");

  auto coll = fides::ToViskoresCollection(builder);
  ok &= Check(coll.size() == 2, "from-collection: two PartitionedDataSets back");
  if (coll.size() == 2)
  {
    ok &= Check(coll[0].GetPartition(0).GetNumberOfPoints() == 8 &&
                  coll[1].GetPartition(0).GetNumberOfPoints() == 12,
                "from-collection: each item keeps its own mesh");
    ok &= Check(coll[0].GetPartition(0).HasPointField("rho") &&
                  coll[1].GetPartition(0).HasPointField("rho"),
                "from-collection: fields kept");
  }

  bool threw = false;
  try
  {
    fides::OutputBuilder other;
    fides::FromViskoresCollection({ "only-one-name" }, datasets, other);
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  ok &= Check(threw, "from-collection: names and data sets must pair up");
  return ok;
}

// A custom type the importer does not know is refused with an error naming
// it, whether it is that of the coordinate system, of the cell set or of a
// field's custom block (docs/dev/ir.md, "Custom types and partitioning").
bool TestUnknownCustomTypes()
{
  bool ok = true;
  const std::vector<double> xyz = { 0, 0, 0, 1, 0, 0, 0, 1, 0 };
  const std::vector<int64_t> conn = { 0, 1, 2 };
  const std::vector<double> values = { 1, 2, 3 };
  auto build =
    [&](const std::string& coordType, const std::string& cellType, const std::string& fieldType) {
      auto ir = std::make_shared<fides::OutputBuilder>();
      conduit::Node& part = ir->AddPartition(ir->AddItem());
      part["coordinate_system/type"] = coordType;
      ir->BindBuffer(part["coordinate_system"], "values", fides_test::WrapVec<double>(xyz, 3));
      part["cell_set/type"] = cellType;
      part["cell_set/shape"] = "triangle";
      part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
      ir->BindBuffer(part["cell_set"], "connectivity", fides_test::WrapVec<int64_t>(conn));
      conduit::Node& field = part["fields"].append();
      field["name"] = "f";
      field["association"] = "points";
      ir->BindBuffer(field, "values", fides_test::WrapVec<double>(values));
      if (!fieldType.empty())
      {
        field["custom/type"] = fieldType;
      }
      return ir;
    };
  auto errorOf = [](const fides::OutputBuilder& ir) {
    try
    {
      fides::ToViskores(ir);
    }
    catch (const std::exception& e)
    {
      return std::string(e.what());
    }
    return std::string();
  };

  auto known = build("array", "single_type", "");
  ok &= Check(errorOf(*known).empty(), "custom types: the plain partition materializes");
  const std::string coords = errorOf(*build("acme/thing", "single_type", ""));
  ok &= Check(coords.find("acme/thing") != std::string::npos &&
                coords.find("coordinate_system") != std::string::npos,
              "custom types: an unknown coordinate system type is refused: " + coords);
  const std::string cells = errorOf(*build("array", "acme/cells", ""));
  ok &= Check(cells.find("acme/cells") != std::string::npos &&
                cells.find("cell_set") != std::string::npos,
              "custom types: an unknown cell set type is refused: " + cells);
  const std::string field = errorOf(*build("array", "single_type", "acme/field"));
  ok &=
    Check(field.find("acme/field") != std::string::npos && field.find("'f'") != std::string::npos,
          "custom types: an unknown field custom type is refused: " + field);
  const std::string following =
    errorOf(*build("array", "single_type", "fides/xgc_field_following"));
  ok &= Check(following.find("fides/xgc") != std::string::npos,
              "custom types: a field-following field needs XGC coordinates: " + following);

  // A fusion type needs the same type for the coordinate system and the
  // cell set (an XGC cell set completes itself from XGC coordinates).
  const std::vector<std::pair<std::string, std::string>> mismatched{
    { "array", "fides/xgc" },    { "fides/xgc", "single_type" }, { "fides/gtc", "fides/gx" },
    { "fides/gx", "fides/gtc" }, { "fides/xgc", "fides/gtc" },   { "fides/gtc", "fides/xgc" },
    { "array", "fides/gtc" },    { "fides/gx", "explicit" },
  };
  for (const auto& pair : mismatched)
  {
    const std::string error = errorOf(*build(pair.first, pair.second, ""));
    ok &= Check(error.find("'" + pair.first + "'") != std::string::npos &&
                  error.find("'" + pair.second + "'") != std::string::npos &&
                  error.find("needs the same type for both") != std::string::npos,
                "custom types: coordinates " + pair.first + " with cells " + pair.second +
                  " are refused: " + error);
  }
  return ok;
}

// --- Hand-built fusion IRs ---------------------------------------------------

/// The message of the std::exception \c f throws, or "" when it throws
/// nothing.
template <typename F>
std::string ErrorOf(F&& f)
{
  try
  {
    f();
  }
  catch (const std::exception& e)
  {
    return e.what();
  }
  return std::string();
}

bool Contains(const std::string& s, const std::string& part)
{
  return s.find(part) != std::string::npos;
}

using XGCEdit =
  std::function<void(fides::OutputBuilder& ir, conduit::Node& item, conduit::Node& part)>;

/// A hand-built fides/xgc item: \c total planes of a three-point plane (one
/// triangle at r = 1..2, z = 0..1), one partition per (start, count) of
/// \c groups, the units recorded without overlap and wrap. \c edit changes
/// each partition once it is built.
std::shared_ptr<fides::OutputBuilder> XGCIR(int64_t total,
                                            const std::vector<std::pair<int64_t, int64_t>>& groups,
                                            const XGCEdit& edit = {})
{
  auto ir = std::make_shared<fides::OutputBuilder>();
  conduit::Node& item = ir->AddItem();
  for (const auto& group : groups)
  {
    conduit::Node& part = ir->AddPartition(item);
    conduit::Node& cs = part["coordinate_system"];
    cs["type"] = "fides/xgc";
    ir->BindBuffer(cs, "rz_values", fides_test::WrapVec<double>({ 1, 0, 2, 0, 1, 1 }));
    cs["is_cylindrical"] = static_cast<conduit::uint8>(0);
    part["cell_set/type"] = "fides/xgc";
    ir->BindBuffer(part["cell_set"], "connectivity", fides_test::WrapVec<int32_t>({ 0, 1, 2 }));
    part["units/start"] = static_cast<conduit::int64>(group.first);
    part["units/count"] = static_cast<conduit::int64>(group.second);
    part["units/total"] = static_cast<conduit::int64>(total);
    part["units/partitions"] = static_cast<conduit::int64>(groups.size());
    if (edit)
    {
      edit(*ir, item, part);
    }
  }
  return ir;
}

/// Adds a field-following point field "dpot" to \c part holding its
/// planes and the next one, with identity mapping tables of width 1.
void AddFieldFollowing(fides::OutputBuilder& ir, conduit::Node& part)
{
  const int64_t planes = part["units/count"].to_int64() + 1;
  conduit::Node& field = part["fields"].append();
  field["name"] = "dpot";
  field["association"] = "points";
  const std::vector<double> values(static_cast<size_t>(3 * planes), 1);
  ir.BindBuffer(field, "values", fides_test::WrapVec<double>(values));
  field["values_units/start"] = part["units/start"].to_int64();
  field["values_units/count"] = static_cast<conduit::int64>(planes);
  conduit::Node& custom = field["custom"];
  custom["type"] = "fides/xgc_field_following";
  for (const char* key : { "forward_indices", "reverse_indices" })
  {
    ir.BindBuffer(custom, key, fides_test::WrapVec<int32_t>({ 1, 2, 3 }));
  }
  for (const char* key : { "forward_weights", "reverse_weights" })
  {
    ir.BindBuffer(custom, key, fides_test::WrapVec<double>({ 1, 1, 1 }));
  }
}

/// The points of an XGC data set (rotated: basic; otherwise XGC storage).
std::vector<viskores::Vec3f_64> PointsOf(const viskores::cont::DataSet& ds)
{
  using Basic = viskores::cont::ArrayHandle<viskores::Vec3f_64>;
  using XGC = viskores::cont::ArrayHandleXGCCoordinates<double>;
  std::vector<viskores::Vec3f_64> result;
  const auto data = ds.GetCoordinateSystem().GetData();
  auto copy = [&result](const auto& portal) {
    for (viskores::Id i = 0; i < portal.GetNumberOfValues(); ++i)
    {
      result.push_back(portal.Get(i));
    }
  };
  if (data.IsType<Basic>())
  {
    copy(data.AsArrayHandle<Basic>().ReadPortal());
  }
  else
  {
    copy(data.AsArrayHandle<XGC>().ReadPortal());
  }
  return result;
}

/// The toroidal angle of the first point of each plane (3 points) of \c ds, in turns
/// of 2 pi / \c total planes (so plane k without rotation is k).
std::vector<double> PlaneAngles(const viskores::cont::DataSet& ds, viskores::Id total)
{
  std::vector<double> result;
  const auto points = PointsOf(ds);
  for (size_t i = 0; i < points.size(); i += 3)
  {
    const auto& p = points[i];
    double angle = std::atan2(p[1], p[0]);
    if (angle < -1e-9)
    {
      angle += 2 * M_PI;
    }
    result.push_back(angle * static_cast<double>(total) / (2 * M_PI));
  }
  return result;
}

bool Near(const std::vector<double>& a, const std::vector<double>& b)
{
  if (a.size() != b.size())
  {
    return false;
  }
  for (size_t i = 0; i < a.size(); ++i)
  {
    if (std::abs(a[i] - b[i]) > 1e-9)
    {
      return false;
    }
  }
  return true;
}

/// The XGC mesh is rotated by half a plane when the data model declares a
/// field-following field (items/[i]/custom_types), whether or not the
/// partition has one; without custom_types (a hand-built IR), when the
/// partition has one.
bool TestXGCPlaneOffset()
{
  bool ok = true;
  auto anglesOf = [](const std::shared_ptr<fides::OutputBuilder>& ir) {
    return PlaneAngles(fides::ToViskores(*ir).GetPartition(0), 4);
  };
  auto declare = [](conduit::Node& item, std::vector<std::string> types) {
    if (item.has_child("custom_types"))
    {
      item.remove_child("custom_types");
    }
    for (const auto& type : types)
    {
      item["custom_types"].append().set(type);
    }
  };
  const std::vector<double> unrotated{ 0, 1, 2, 3 };
  const std::vector<double> rotated{ 0.5, 1.5, 2.5, 3.5 };
  ok &= Check(Near(anglesOf(XGCIR(4,
                                  { { 0, 4 } },
                                  [&](fides::OutputBuilder&, conduit::Node& item, conduit::Node&) {
                                    declare(item, { "fides/xgc" });
                                  })),
                   unrotated),
              "XGC offset: a data model without a field-following field is not rotated");
  ok &= Check(Near(anglesOf(XGCIR(4,
                                  { { 0, 4 } },
                                  [&](fides::OutputBuilder&, conduit::Node& item, conduit::Node&) {
                                    declare(item, { "fides/xgc", "fides/xgc_field_following" });
                                  })),
                   rotated),
              "XGC offset: a declared field-following field rotates the mesh, unread");
  ok &= Check(
    Near(anglesOf(XGCIR(4,
                        { { 0, 4 } },
                        [&](fides::OutputBuilder& ir, conduit::Node& item, conduit::Node& part) {
                          declare(item, { "fides/xgc" });
                          AddFieldFollowing(ir, part);
                        })),
         unrotated),
    "XGC offset: custom_types decides, not the partition's fields");
  ok &= Check(Near(anglesOf(XGCIR(4, { { 0, 4 } })), unrotated),
              "XGC offset: without custom_types or a field-following field, no rotation");
  ok &=
    Check(Near(anglesOf(XGCIR(4,
                              { { 0, 4 } },
                              [](fides::OutputBuilder& ir, conduit::Node&, conduit::Node& part) {
                                AddFieldFollowing(ir, part);
                              })),
               rotated),
          "XGC offset: without custom_types, a field-following field rotates the mesh");
  return ok;
}

/// The cell layers (k for the cells from plane k to the next) of every
/// partition of \c pds, from the planes each holds.
std::vector<int64_t> CellLayers(const viskores::cont::PartitionedDataSet& pds, viskores::Id total)
{
  std::vector<int64_t> layers;
  for (viskores::Id p = 0; p < pds.GetNumberOfPartitions(); ++p)
  {
    const auto& ds = pds.GetPartition(p);
    const auto angles = PlaneAngles(ds, total);
    const auto cells = static_cast<size_t>(ds.GetNumberOfCells());
    for (size_t k = 0; k < cells; ++k)
    {
      layers.push_back(std::llround(angles[k % angles.size()]) % total);
    }
  }
  std::sort(layers.begin(), layers.end());
  return layers;
}

/// XGC unit groups: the importer needs each group to hold the next one's
/// first plane, wrapped (units/overlap 1, units/wrap 1), refuses other
/// values with several groups, and puts every cell layer of the torus in
/// exactly one partition when the groups have different sizes.
bool TestXGCUnitGroups()
{
  bool ok = true;
  auto recorded = [](int64_t overlap, int64_t wrap) {
    return [=](fides::OutputBuilder&, conduit::Node&, conduit::Node& part) {
      part["units/overlap"] = static_cast<conduit::int64>(overlap);
      part["units/wrap"] = static_cast<conduit::uint8>(wrap);
    };
  };
  const std::string overlap0 = ErrorOf([&] {
    fides::ToViskores(*XGCIR(4, { { 0, 2 }, { 2, 2 } }, recorded(0, 1)));
  });
  ok &= Check(Contains(overlap0, "overlap of 0") && Contains(overlap0, "\"overlap\": 1"),
              "XGC groups: overlap 0 is refused: " + overlap0);
  const std::string overlap2 = ErrorOf([&] {
    fides::ToViskores(*XGCIR(4, { { 0, 4 }, { 2, 4 } }, recorded(2, 1)));
  });
  ok &= Check(Contains(overlap2, "overlap of 2"), "XGC groups: overlap 2 is refused: " + overlap2);
  const std::string noWrap = ErrorOf([&] {
    fides::ToViskores(*XGCIR(4, { { 0, 3 }, { 2, 2 } }, recorded(1, 0)));
  });
  ok &= Check(Contains(noWrap, "without wrap") && Contains(noWrap, "\"wrap\": true"),
              "XGC groups: no wrap is refused: " + noWrap);
  ok &= Check(ErrorOf([&] {
                fides::ToViskores(*XGCIR(4, { { 0, 4 } }, recorded(0, 0)));
              }).empty(),
              "XGC groups: a single group needs no overlap or wrap");
  ok &= Check(ErrorOf([&] {
                fides::ToViskores(*XGCIR(4, { { 0, 3 }, { 2, 3 } }));
              }).empty(),
              "XGC groups: an IR without overlap and wrap is taken to have overlap 1 and wrap");

  // 5 planes in groups of 2 (the first group gets the remainder): units
  // (0, 4) and (3, 3) with overlap 1 and wrap, as the reader records them.
  const auto unequal = XGCIR(5, { { 0, 4 }, { 3, 3 } }, recorded(1, 1));
  const auto periodic = fides::ToViskores(*unequal);
  ok &= Check(periodic.GetNumberOfPartitions() == 2 &&
                periodic.GetPartition(0).GetNumberOfPoints() == 12 &&
                periodic.GetPartition(1).GetNumberOfPoints() == 9 &&
                periodic.GetPartition(0).GetNumberOfCells() == 3 &&
                periodic.GetPartition(1).GetNumberOfCells() == 2,
              "XGC groups: unequal groups keep their planes, periodic");
  ok &= Check(Near(PlaneAngles(periodic.GetPartition(1), 5), { 3, 4, 0 }),
              "XGC groups: the last group ends with plane 0 again");
  ok &= Check(CellLayers(periodic, 5) == std::vector<int64_t>{ 0, 1, 2, 3, 4 },
              "XGC groups: every cell layer once, closing the torus");
  fides::metadata::MetaData open;
  open.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(false));
  const auto nonPeriodic = fides::ToViskores(*unequal, open);
  ok &= Check(nonPeriodic.GetPartition(1).GetNumberOfPoints() == 6 &&
                nonPeriodic.GetPartition(1).GetNumberOfCells() == 1 &&
                CellLayers(nonPeriodic, 5) == std::vector<int64_t>{ 0, 1, 2, 3 },
              "XGC groups: non-periodic, the last group drops plane 0");
  return ok;
}

/// A point field "p" of \c values doubles, with values_units of \c units
/// units when \c units >= 0, as tuples of \c components components.
XGCEdit PointField(size_t values, int64_t units = -1, int components = 1)
{
  return [=](fides::OutputBuilder& ir, conduit::Node&, conduit::Node& part) {
    conduit::Node& field = part["fields"].append();
    field["name"] = "p";
    field["association"] = "points";
    ir.BindBuffer(
      field, "values", fides_test::WrapVec<double>(std::vector<double>(values, 1), components));
    if (units >= 0)
    {
      field["values_units/start"] = part["units/start"].to_int64();
      field["values_units/count"] = static_cast<conduit::int64>(units);
    }
  };
}

/// A hand-built fides/gx partition: one surface of two Fourier amplitudes,
/// 4 x 3 (theta, zeta) points per field period, 2 field periods.
std::shared_ptr<fides::OutputBuilder> GXIR(
  const std::function<void(fides::OutputBuilder& ir, conduit::Node& cs)>& edit = {})
{
  auto ir = std::make_shared<fides::OutputBuilder>();
  conduit::Node& part = ir->AddPartition(ir->AddItem());
  conduit::Node& cs = part["coordinate_system"];
  cs["type"] = "fides/gx";
  ir->BindBuffer(cs, "xm_values", fides_test::WrapVec<double>({ 0, 1 }));
  ir->BindBuffer(cs, "xn_values", fides_test::WrapVec<double>({ 0, 0 }));
  ir->BindBuffer(cs, "nfp_values", fides_test::WrapVec<int32_t>({ 2 }));
  ir->BindBuffer(cs, "rmnc_values", fides_test::WrapVec<double>({ 2, 0.5 }, 2));
  ir->BindBuffer(cs, "zmns_values", fides_test::WrapVec<double>({ 0, 0.5 }, 2));
  ir->BindBuffer(cs, "lmns_values", fides_test::WrapVec<double>({ 0, 0.1 }, 2));
  cs["num_theta"] = static_cast<conduit::int64>(4);
  cs["num_zeta"] = static_cast<conduit::int64>(3);
  part["cell_set/type"] = "fides/gx";
  if (edit)
  {
    edit(*ir, cs);
  }
  return ir;
}

/// The importer checks the sizes and types of the fusion arrays and values
/// it reads, with a clear error instead of reading out of bounds or
/// misreading them.
bool TestFusionSizesAndTypes()
{
  bool ok = true;
  auto errorOf = [](const std::shared_ptr<fides::OutputBuilder>& ir,
                    const fides::metadata::MetaData& options = {}) {
    return ErrorOf([&] { fides::ToViskores(*ir, options); });
  };
  const std::vector<std::pair<int64_t, int64_t>> whole{ { 0, 4 } };

  // XGC point fields: one plane, or the partition's planes.
  ok &= Check(errorOf(XGCIR(4, whole, PointField(3))).empty() &&
                errorOf(XGCIR(4, whole, PointField(12))).empty() &&
                errorOf(XGCIR(4, whole, PointField(12, 4))).empty(),
              "XGC fields: one plane, every plane, and a plane per unit are read");
  // A plane is a 1 x N block, which "is_vector": "auto" reads as one tuple
  // of N components: the field is still one value per mesh point.
  const auto tuples = fides::ToViskores(*XGCIR(4, whole, PointField(12, 4, 3)));
  const auto tupleField = tuples.GetPartition(0).GetField("p").GetData();
  ok &= Check(tupleField.GetNumberOfValues() == 12 && tupleField.GetNumberOfComponentsFlat() == 1,
              "XGC fields: a plane read as one tuple is a value per point");
  const std::string fieldSize = errorOf(XGCIR(4, whole, PointField(7)));
  ok &= Check(Contains(fieldSize, "point field 'p'") && Contains(fieldSize, "7 values") &&
                Contains(fieldSize, "one plane (3 values)"),
              "XGC fields: a point field of another size is refused: " + fieldSize);
  const std::string unitsSize = errorOf(XGCIR(4, whole, PointField(9, 4)));
  ok &= Check(Contains(unitsSize, "9 values for 4 units"),
              "XGC fields: values that do not fill values_units are refused: " + unitsSize);
  const std::string fewUnits = errorOf(XGCIR(4, whole, PointField(6, 2)));
  ok &= Check(Contains(fewUnits, "at least the partition's 4 planes"),
              "XGC fields: fewer units than planes are refused: " + fewUnits);
  fides::metadata::MetaData open;
  open.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(false));
  const auto dropped = fides::ToViskores(*XGCIR(4, { { 0, 3 }, { 2, 3 } }, PointField(9, 3)), open);
  ok &= Check(dropped.GetPartition(1).GetField("p").GetNumberOfValues() == 6,
              "XGC fields: a non-periodic import drops the last plane's values");

  // Psi needs a plane of psi_values and a numeric psi_x.
  fides::metadata::MetaData psi;
  psi.Set(fides::keys::fusion::ADD_PSI_FIELD(), fides::metadata::Bool(true));
  auto withPsi = [](std::vector<double> values, bool numericX) {
    return [=](fides::OutputBuilder& ir, conduit::Node&, conduit::Node& part) {
      ir.BindBuffer(part["coordinate_system"], "psi_values", fides_test::WrapVec<double>(values));
      if (numericX)
      {
        part["coordinate_system/psi_x"] = 2.0;
      }
      else
      {
        part["coordinate_system/psi_x"] = "2";
      }
    };
  };
  ok &= Check(errorOf(XGCIR(4, whole, withPsi({ 1, 2, 3 }, true)), psi).empty(),
              "XGC Psi: a plane of psi_values is read");
  const std::string psiSize = errorOf(XGCIR(4, whole, withPsi({ 1, 2 }, true)), psi);
  ok &= Check(Contains(psiSize, "psi_values") && Contains(psiSize, "has 2 values") &&
                Contains(psiSize, "3 points"),
              "XGC Psi: psi_values of another size is refused: " + psiSize);
  const std::string psiX = errorOf(XGCIR(4, whole, withPsi({ 1, 2, 3 }, false)), psi);
  ok &= Check(Contains(psiX, "psi_x must be a single number"),
              "XGC Psi: a string psi_x is refused: " + psiX);

  // Flags and numbers given as strings (a JSON "true" in quotes) are
  // refused, not read as 0.
  auto setString = [](const std::string& path) {
    return [=](fides::OutputBuilder&, conduit::Node&, conduit::Node& part) { part[path] = "true"; };
  };
  for (const std::string path :
       { "cell_set/periodic", "coordinate_system/is_cylindrical", "coordinate_system/delta_phi" })
  {
    const std::string error = errorOf(XGCIR(4, whole, setString(path)));
    ok &= Check(Contains(error, path + " must be a single number or boolean") &&
                  Contains(error, "char8_str"),
                "XGC values: a string " + path + " is refused: " + error);
  }

  // Units that are not planes of the stored ones, and connectivity outside
  // a plane.
  const std::string units = errorOf(XGCIR(4, { { 4, 1 } }));
  ok &= Check(Contains(units, "are not planes of the stored ones"),
              "XGC units: a start past the stored planes is refused: " + units);
  auto connectivity = [](std::vector<int32_t> conn) {
    return [=](fides::OutputBuilder& ir, conduit::Node&, conduit::Node& part) {
      ir.BindBuffer(part["cell_set"], "connectivity", fides_test::WrapVec<int32_t>(conn));
    };
  };
  for (const auto& conn : std::vector<std::vector<int32_t>>{ { 0, 1, 3 }, { 0, 1, -1 }, { 0, 1 } })
  {
    const std::string error = errorOf(XGCIR(4, whole, connectivity(conn)));
    ok &= Check(Contains(error, "is not triangles of the 3 points of a plane"),
                "XGC connectivity outside a plane is refused: " + error);
  }

  // GX.
  ok &= Check(errorOf(GXIR()).empty(), "GX: the hand-built partition is read");
  using GXEdit = std::function<void(fides::OutputBuilder&, conduit::Node&)>;
  const std::vector<std::pair<GXEdit, std::string>> gxCases{
    { [](fides::OutputBuilder&, conduit::Node& cs) { cs["num_theta"] = 1; },
      "num_theta and num_zeta must be at least 2" },
    { [](fides::OutputBuilder&, conduit::Node& cs) { cs["num_zeta"] = "20"; },
      "num_zeta must be a single number" },
    { [](fides::OutputBuilder&, conduit::Node& cs) { cs["full_torus"] = "false"; },
      "full_torus must be a single number" },
    { [](fides::OutputBuilder& ir, conduit::Node& cs) {
       ir.BindBuffer(cs, "nfp_values", fides_test::WrapVec<int32_t>({ 0 }));
     },
      "nfp_values must be positive" },
    { [](fides::OutputBuilder& ir, conduit::Node& cs) {
       ir.BindBuffer(cs, "rmnc_values", fides_test::WrapVec<float>({ 2, 0.5 }, 2));
     },
      "rmnc_values must be float64" },
  };
  for (const auto& gxCase : gxCases)
  {
    const std::string error = errorOf(GXIR(gxCase.first));
    ok &=
      Check(Contains(error, gxCase.second), "GX: expected '" + gxCase.second + "', got: " + error);
  }
  return ok;
}

/// A hand-built fides/gtc partition: 2 planes of 7 points, two poloidal
/// contours (igrid 1, 4, 8: points 0-1 and 3-5, each closed by a repeated
/// first point), and a point field "b".
std::shared_ptr<fides::OutputBuilder> GTCIR(
  const std::function<void(fides::OutputBuilder& ir, conduit::Node& part)>& edit = {})
{
  auto ir = std::make_shared<fides::OutputBuilder>();
  conduit::Node& part = ir->AddPartition(ir->AddItem());
  std::vector<double> x, y, z;
  const std::vector<double> radius{ 1, 1, 1, 2, 2, 2, 2 };
  const std::vector<double> angle{ 0, 2, 0, 0, 1.5, 3, 0 };
  for (int plane = 0; plane < 2; ++plane)
  {
    for (size_t i = 0; i < radius.size(); ++i)
    {
      x.push_back((3 + radius[i] * std::cos(angle[i])) * std::cos(plane * M_PI));
      y.push_back((3 + radius[i] * std::cos(angle[i])) * std::sin(plane * M_PI));
      z.push_back(radius[i] * std::sin(angle[i]));
    }
  }
  conduit::Node& cs = part["coordinate_system"];
  cs["type"] = "fides/gtc";
  ir->BindBuffer(cs, "x_values", fides_test::WrapVec<double>(x));
  ir->BindBuffer(cs, "y_values", fides_test::WrapVec<double>(y));
  ir->BindBuffer(cs, "z_values", fides_test::WrapVec<double>(z));
  conduit::Node& cells = part["cell_set"];
  cells["type"] = "fides/gtc";
  ir->BindBuffer(cells, "igrid", fides_test::WrapVec<int32_t>({ 1, 4, 8 }));
  ir->BindBuffer(cells, "index_shift", fides_test::WrapVec<int32_t>({ 0, 1 }));
  cells["num_planes"] = static_cast<conduit::int64>(2);
  cells["num_pts_per_plane"] = static_cast<conduit::int64>(7);
  conduit::Node& field = part["fields"].append();
  field["name"] = "b";
  field["association"] = "points";
  ir->BindBuffer(field, "values", fides_test::WrapVec<double>(std::vector<double>(14, 1)));
  if (edit)
  {
    edit(*ir, part);
  }
  return ir;
}

/// The GTC importer checks the sizes of what it reads before building the
/// connectivity from it.
bool TestGTCSizes()
{
  bool ok = true;
  auto errorOf = [](const std::shared_ptr<fides::OutputBuilder>& ir) {
    return ErrorOf([&] { fides::ToViskores(*ir); });
  };
  ok &= Check(errorOf(GTCIR()).empty(), "GTC: the hand-built partition is read");
  using GTCEdit = std::function<void(fides::OutputBuilder&, conduit::Node&)>;
  auto bind = [](const std::string& parent, const std::string& key, std::vector<int32_t> v) {
    return [=](fides::OutputBuilder& ir, conduit::Node& part) {
      ir.BindBuffer(part[parent], key, fides_test::WrapVec<int32_t>(v));
    };
  };
  const std::vector<std::pair<GTCEdit, std::string>> cases{
    { [](fides::OutputBuilder&, conduit::Node& part) { part["cell_set/num_planes"] = 3; },
      "has 14 points, but num_planes (3) x num_pts_per_plane (7)" },
    { [](fides::OutputBuilder&, conduit::Node& part) { part["cell_set/num_planes"] = "2"; },
      "num_planes must be a single number" },
    { [](fides::OutputBuilder& ir, conduit::Node& part) {
       ir.BindBuffer(part["coordinate_system"], "y_values", fides_test::WrapVec<double>({ 1, 2 }));
     },
      "must have the same length and type" },
    { bind("cell_set", "igrid", { 1 }), "igrid (1 values) must be at least two increasing" },
    { bind("cell_set", "igrid", { 4, 1, 8 }), "igrid (3 values) must be at least two increasing" },
    { bind("cell_set", "igrid", { 1, 4, 20 }), "within the 7 points of a plane" },
    { bind("cell_set", "index_shift", { 0 }), "index_shift must have a shift" },
    { bind("cell_set", "index_shift", { 0, 4 }), "index_shift must have a shift" },
    { [](fides::OutputBuilder& ir, conduit::Node& part) {
       ir.BindBuffer(
         part["fields"][0], "values", fides_test::WrapVec<double>(std::vector<double>(13, 1)));
     },
      "point field 'b' of 13 values for 14 points" },
  };
  for (const auto& gtcCase : cases)
  {
    const std::string error = errorOf(GTCIR(gtcCase.first));
    ok &= Check(Contains(error, gtcCase.second),
                "GTC: expected '" + gtcCase.second + "', got: " + error);
  }
  return ok;
}

/// A simulation wedge: delta_phi gives the planes of a full turn, of which
/// the IR stores fewer. Such data is not periodic (unless the option says
/// so), and its planes keep their angles instead of being spread around
/// the torus. A delta_phi that does not divide a turn, is not positive, or
/// gives fewer planes than are stored is refused, as is an XGC partition
/// without units.
bool TestXGCWedge()
{
  bool ok = true;
  auto withDeltaPhi = [](double deltaPhi) {
    return [=](fides::OutputBuilder&, conduit::Node&, conduit::Node& part) {
      part["coordinate_system/delta_phi"] = deltaPhi;
    };
  };
  fides::metadata::MetaData phi;
  phi.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));
  const auto wedge = fides::ToViskores(*XGCIR(4, { { 0, 4 } }, withDeltaPhi(2 * M_PI / 8)), phi);
  const auto& ds = wedge.GetPartition(0);
  ok &= Check(Near(PlaneAngles(ds, 8), { 0, 1, 2, 3 }),
              "XGC wedge: 4 of 8 planes, at their own angles");
  ok &=
    Check(ds.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>().GetIsPeriodic() == false &&
            ds.GetNumberOfCells() == 3,
          "XGC wedge: not periodic, 3 cell layers");
  const auto phiValues = ds.GetField("Phi")
                           .GetData()
                           .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                           .ReadPortal();
  bool phiOk = phiValues.GetNumberOfValues() == 12;
  for (viskores::Id i = 0; phiOk && i < phiValues.GetNumberOfValues(); ++i)
  {
    phiOk = std::abs(phiValues.Get(i) - static_cast<double>(i / 3) * 2 * M_PI / 8) < 1e-12;
  }
  ok &= Check(phiOk, "XGC wedge: Phi spans 0 to 3/8 of a turn");

  // A full torus told not to be periodic, and a wedge whose delta_phi is a
  // full torus of its stored planes.
  fides::metadata::MetaData open;
  open.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(false));
  const auto opened = fides::ToViskores(*XGCIR(4, { { 0, 4 } }), open);
  ok &= Check(opened.GetPartition(0).GetNumberOfCells() == 3,
              "XGC: FUSION_PERIODIC_CELLSET false opens a full torus");
  const auto turn = fides::ToViskores(*XGCIR(4, { { 0, 4 } }, withDeltaPhi(2 * M_PI / 4)));
  ok &= Check(turn.GetPartition(0).GetNumberOfCells() == 4,
              "XGC: a delta_phi of a turn over the stored planes is periodic");

  auto errorOf = [](const std::shared_ptr<fides::OutputBuilder>& ir) {
    return ErrorOf([&] { fides::ToViskores(*ir); });
  };
  for (const double deltaPhi : { 2 * M_PI / 7.5, 1.0 })
  {
    const std::string error = errorOf(XGCIR(4, { { 0, 4 } }, withDeltaPhi(deltaPhi)));
    ok &= Check(Contains(error, "integral number of planes"),
                "XGC: a delta_phi that does not divide a turn is refused: " + error);
  }
  for (const double deltaPhi : { 0.0, -2 * M_PI / 8 })
  {
    const std::string error = errorOf(XGCIR(4, { { 0, 4 } }, withDeltaPhi(deltaPhi)));
    ok &= Check(Contains(error, "delta_phi must be positive"),
                "XGC: a delta_phi <= 0 is refused: " + error);
  }
  const std::string fewer = errorOf(XGCIR(4, { { 0, 4 } }, withDeltaPhi(2 * M_PI / 3)));
  ok &= Check(Contains(fewer, "integral number of planes"),
              "XGC: a turn of fewer planes than are stored is refused: " + fewer);
  const std::string noUnits =
    errorOf(XGCIR(4, { { 0, 4 } }, [](fides::OutputBuilder&, conduit::Node&, conduit::Node& part) {
      part.remove_child("units");
    }));
  ok &= Check(Contains(noUnits, "has no units") && Contains(noUnits, "partitioning"),
              "XGC: a partition without units is refused: " + noUnits);
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  int rc = 0;
  if (argc < 2)
  {
    std::cerr << "Usage: " << argv[0] << " <fides/tests source dir>" << std::endl;
    rc = 1;
  }
  else
  {
    const std::string src = argv[1];
    bool ok = true;
    try
    {
      ok &= TestStructured(src);
      ok &= TestUniform(src);
      ok &= TestSingleType(src);
      ok &= TestCollection(src);
      ok &= TestCollectionFromViskores();
      ok &= TestUnknownCustomTypes();
      ok &= TestXGCPlaneOffset();
      ok &= TestXGCUnitGroups();
      ok &= TestFusionSizesAndTypes();
      ok &= TestGTCSizes();
      ok &= TestXGCWedge();
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL: exception: " << e.what() << std::endl;
      ok = false;
    }
    if (ok)
    {
      std::cout << "test-viskores-ir-adapter passed" << std::endl;
    }
    else
    {
      std::cerr << "test-viskores-ir-adapter FAILED" << std::endl;
      rc = 1;
    }
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
