//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Shared helpers for the cell-grid write tests: build small DG cell_grid
// partitions in the IR whose values encode where they came from (cell type,
// cell, offset), and check a partition read back against the options it was
// built from (docs/dev/ir.md, "Cell grids"); build the partitions VTK gives
// for grids made by vtkUnstructuredGridToCellGrid, and check a partition
// read back against the partition written.

#ifndef fides_tests_CellGridIRTestUtils_H_
#define fides_tests_CellGridIRTestUtils_H_

#include <fides/DataSetReader.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace cgir
{

using fides_test::Check;
using fides_test::RemoveBP;
using fides_test::WrapVec;

/// Run \c fn and report whether it threw a std::exception whose message
/// contains \c expected.
inline bool Throws(const std::function<void()>& fn,
                   const std::string& expected,
                   const std::string& label)
{
  try
  {
    fn();
  }
  catch (const std::exception& e)
  {
    const std::string what = e.what();
    return Check(what.find(expected) != std::string::npos,
                 label + ": error does not mention '" + expected + "': " + what);
  }
  return Check(false, label + ": expected an exception mentioning '" + expected + "'");
}

inline int NodesPerCell(const std::string& cellType)
{
  return cellType == "vtkDGTet" ? 4 : 8;
}

/// What AddCellGridPartition makes. Every cell has its own corner points
/// (no sharing between cells), translated along x by 2 * cell index +
/// Offset. Each scalar is a discontinuous attribute with one value per
/// corner, stored as one tuple of NodesPerCell components per cell.
struct CellGridOptions
{
  std::vector<std::string> CellTypes{ "vtkDGHex" };
  int CellsPerType = 2;
  double Offset = 0.0;
  int ShapeOrder = 1;
  std::vector<std::string> Scalars{ "scalar0" };
  bool FloatScalars = false;
  /// Per cell type cell counts overriding CellsPerType, when not empty.
  std::vector<int> CellCounts;
  /// (scalar, cell type) pairs on which the scalar is not defined.
  std::set<std::pair<std::string, std::string>> Omit;
  /// List the cell types, the attributes and the per-cell-type entries of
  /// each attribute in reverse order, with the same values: the same grid
  /// as another producer (a copy of a vtkCellGrid, say) may list it.
  bool Reversed = false;
};

inline int CellsOf(const CellGridOptions& o, size_t ct)
{
  return o.CellCounts.empty() ? o.CellsPerType : o.CellCounts[ct];
}

/// Value of corner \c k of cell \c cell of cell type number \c ct for
/// scalar number \c s.
inline double ScalarValue(const CellGridOptions& o, size_t s, size_t ct, int cell, int k)
{
  return o.Offset + 1000.0 * static_cast<double>(s) + 100.0 * static_cast<double>(ct) +
    cell * NodesPerCell(o.CellTypes[ct]) + k;
}

inline void CornerOf(const std::string& cellType, int k, double xyz[3])
{
  if (cellType == "vtkDGTet")
  {
    xyz[0] = k == 1 ? 1.0 : 0.0;
    xyz[1] = k == 2 ? 1.0 : 0.0;
    xyz[2] = k == 3 ? 1.0 : 0.0;
    return;
  }
  xyz[0] = (k & 1) ? 1.0 : 0.0;
  xyz[1] = (k & 2) ? 1.0 : 0.0;
  xyz[2] = (k & 4) ? 1.0 : 0.0;
}

inline std::string ShapeNameOf(const std::string& cellType)
{
  return cellType == "vtkDGTet" ? "tetrahedron" : "hexahedron";
}

/// Add an item, named unless \c name is empty.
inline conduit::Node& AddItem(fides::OutputBuilder& b, const std::string& name = "")
{
  conduit::Node& item = b.AddItem();
  if (!name.empty())
  {
    item["name"] = name;
  }
  return item;
}

inline void AddRole(fides::OutputBuilder& b,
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

inline void AddCellGridPartition(fides::OutputBuilder& b,
                                 conduit::Node& item,
                                 const CellGridOptions& o)
{
  conduit::Node& cg = b.AddPartition(item)["cell_grid"];

  // The order in which the cell types are listed; the values of cell type
  // t do not depend on it.
  std::vector<size_t> order;
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    order.push_back(t);
  }
  if (o.Reversed)
  {
    std::reverse(order.begin(), order.end());
  }

  // All cell types share one points array (DOF sharing on "coordinates").
  std::vector<double> points;
  std::vector<std::vector<int32_t>> conns(o.CellTypes.size());
  for (const size_t t : order)
  {
    const std::string& ct = o.CellTypes[t];
    conduit::Node& entry = cg["cell_types"].append();
    entry["cell_type_name"] = ct;
    entry["shape_name"] = ShapeNameOf(ct);
    for (int c = 0; c < CellsOf(o, t); ++c)
    {
      for (int k = 0; k < NodesPerCell(ct); ++k)
      {
        double xyz[3];
        CornerOf(ct, k, xyz);
        conns[t].push_back(static_cast<int32_t>(points.size() / 3));
        points.push_back(xyz[0] + 2.0 * c + o.Offset);
        points.push_back(xyz[1]);
        points.push_back(xyz[2]);
      }
    }
  }
  const fides::Buffer pointsBuf = WrapVec(points, 3);

  // The shape first and the scalars in order, or all of them reversed.
  conduit::Node* shapeNode = nullptr;
  std::vector<conduit::Node*> scalars(o.Scalars.size(), nullptr);
  auto addShape = [&]() {
    conduit::Node& shape = cg["attributes"].append();
    shape["name"] = "shape";
    shape["space"] = "\xE2\x84\x9D\xC2\xB3"; // ℝ³
    shape["components"] = static_cast<conduit::int32>(3);
    shape["is_shape"] = static_cast<conduit::uint8>(1);
    shapeNode = &shape;
  };
  auto addScalar = [&](size_t s) {
    conduit::Node& attr = cg["attributes"].append();
    attr["name"] = o.Scalars[s];
    attr["space"] = "\xE2\x84\x9D\xC2\xB9"; // ℝ¹
    attr["components"] = static_cast<conduit::int32>(1);
    attr["is_shape"] = static_cast<conduit::uint8>(0);
    scalars[s] = &attr;
  };
  if (!o.Reversed)
  {
    addShape();
  }
  for (size_t i = 0; i < o.Scalars.size(); ++i)
  {
    addScalar(o.Reversed ? o.Scalars.size() - 1 - i : i);
  }
  if (o.Reversed)
  {
    addShape();
  }
  conduit::Node& shape = *shapeNode;

  for (const size_t t : order)
  {
    const std::string& ct = o.CellTypes[t];
    const int npc = NodesPerCell(ct);
    conduit::Node& shapeType = shape["per_cell_type"].append();
    shapeType["cell_type_name"] = ct;
    shapeType["function_space"] = "HGRAD";
    shapeType["basis"] = "C";
    shapeType["order"] = static_cast<conduit::int32>(o.ShapeOrder);
    shapeType["dof_sharing"] = "coordinates";
    AddRole(b, shapeType, "values", "coordinates", "dg points", pointsBuf);
    AddRole(b, shapeType, "connectivity", ct, "conn", WrapVec(conns[t], npc));

    for (size_t s = 0; s < o.Scalars.size(); ++s)
    {
      if (o.Omit.count({ o.Scalars[s], ct }) > 0)
      {
        continue;
      }
      std::vector<double> values;
      for (int c = 0; c < CellsOf(o, t); ++c)
      {
        for (int k = 0; k < npc; ++k)
        {
          values.push_back(ScalarValue(o, s, t, c, k));
        }
      }
      conduit::Node& perType = (*scalars[s])["per_cell_type"].append();
      perType["cell_type_name"] = ct;
      perType["function_space"] = "HGRAD";
      perType["basis"] = "C";
      perType["order"] = static_cast<conduit::int32>(1);
      perType["dof_sharing"] = "";
      if (o.FloatScalars)
      {
        std::vector<float> f(values.begin(), values.end());
        AddRole(b, perType, "values", o.Scalars[s], ct, WrapVec(f, npc));
      }
      else
      {
        AddRole(b, perType, "values", o.Scalars[s], ct, WrapVec(values, npc));
      }
    }
  }
}

/// An item of cell-grid partitions, one per entry of \c opts.
inline void AddCellGridItem(fides::OutputBuilder& b,
                            const std::string& name,
                            const std::vector<CellGridOptions>& opts)
{
  conduit::Node& item = AddItem(b, name);
  if (!item.has_child("partitions"))
  {
    item["partitions"].set(conduit::DataType::list());
  }
  for (const auto& o : opts)
  {
    AddCellGridPartition(b, item, o);
  }
}

inline const conduit::Node* FindNamed(const conduit::Node& list,
                                      const std::string& key,
                                      const std::string& name)
{
  for (conduit::index_t i = 0; i < list.number_of_children(); ++i)
  {
    if (list[i].has_child(key) && list[i][key].as_string() == name)
    {
      return &list[i];
    }
  }
  return nullptr;
}

/// Whether the buffer bound at \c parent[key] holds \c tuples tuples of
/// \c components components each.
inline bool HasShape(const fides::OutputBuilder& ir,
                     const conduit::Node& parent,
                     const std::string& key,
                     int tuples,
                     int components)
{
  const fides::Buffer b = fides::BufferFromNode(ir, parent, key);
  return b.HasType() && b.NumValues == static_cast<size_t>(tuples) && b.NumComponents == components;
}

/// The values of the buffer bound at \c parent[key] as doubles.
inline std::vector<double> Values(const fides::OutputBuilder& ir,
                                  const conduit::Node& parent,
                                  const std::string& key)
{
  std::vector<double> out;
  fides::Buffer b = fides::BufferFromNode(ir, parent, key);
  if (!b.IsValid())
  {
    return out;
  }
  const size_t n = b.NumValues * static_cast<size_t>(b.NumComponents);
  for (size_t i = 0; i < n; ++i)
  {
    switch (b.Type)
    {
      case fides::DataType::Float32:
        out.push_back(b.GetPointer<float>()[i]);
        break;
      case fides::DataType::Float64:
        out.push_back(b.GetPointer<double>()[i]);
        break;
      case fides::DataType::Int32:
        out.push_back(b.GetPointer<int32_t>()[i]);
        break;
      case fides::DataType::Int64:
        out.push_back(static_cast<double>(b.GetPointer<int64_t>()[i]));
        break;
      default:
        out.push_back(std::nan(""));
        break;
    }
  }
  return out;
}

/// Check one cell_grid partition read back against \c o. The points are
/// checked against \c pointOffset when given (a static shape read in a
/// later step keeps the points of the first), against o.Offset otherwise.
/// A cell type with no cells in \c o must be missing, with its attribute
/// entries: the reader leaves out cell types a partition has no cells of.
inline bool CheckCellGrid(const fides::OutputBuilder& ir,
                          const conduit::Node& part,
                          const CellGridOptions& o,
                          const std::string& label,
                          std::optional<double> pointOffset = std::nullopt)
{
  if (!Check(part.has_child("cell_grid"), label + ": partition is not a cell_grid"))
  {
    return false;
  }
  const double xOffset = pointOffset ? *pointOffset : o.Offset;
  const conduit::Node& cg = part["cell_grid"];
  size_t typesWithCells = 0;
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    typesWithCells += CellsOf(o, t) > 0 ? 1 : 0;
  }
  const conduit::index_t numTypes =
    cg.has_child("cell_types") ? cg["cell_types"].number_of_children() : 0;
  bool ok = Check(numTypes == static_cast<conduit::index_t>(typesWithCells),
                  label + ": expected " + std::to_string(typesWithCells) + " cell types, got " +
                    std::to_string(numTypes));
  ok = Check(cg["attributes"].number_of_children() ==
               static_cast<conduit::index_t>(o.Scalars.size() + 1),
             label + ": expected " + std::to_string(o.Scalars.size() + 1) +
               " cell attributes, got " + std::to_string(cg["attributes"].number_of_children())) &&
    ok;
  const conduit::Node* shape = FindNamed(cg["attributes"], "name", "shape");
  if (!Check(shape != nullptr, label + ": missing shape attribute"))
  {
    return false;
  }
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    const std::string& ct = o.CellTypes[t];
    const int npc = NodesPerCell(ct);
    const int cells = CellsOf(o, t);
    const std::string where = label + " " + ct;
    if (cells == 0)
    {
      ok = Check(numTypes == 0 || FindNamed(cg["cell_types"], "cell_type_name", ct) == nullptr,
                 where + ": cell type without cells was read back") &&
        ok;
      for (conduit::index_t a = 0; a < cg["attributes"].number_of_children(); ++a)
      {
        const conduit::Node& attr = cg["attributes"][a];
        ok = Check(!attr.has_child("per_cell_type") ||
                     FindNamed(attr["per_cell_type"], "cell_type_name", ct) == nullptr,
                   where + ": " + attr["name"].as_string() +
                     " defined on a cell type without cells") &&
          ok;
      }
      continue;
    }
    const conduit::Node* shapeType = FindNamed((*shape)["per_cell_type"], "cell_type_name", ct);
    if (!Check(shapeType && shapeType->has_path("roles/connectivity") &&
                 shapeType->has_path("roles/values"),
               where + ": shape connectivity or values missing"))
    {
      ok = false;
      continue;
    }
    ok =
      Check((*shapeType)["order"].to_int32() == o.ShapeOrder, where + ": shape order mismatch") &&
      ok;
    const auto conn = Values(ir, (*shapeType)["roles/connectivity"], "data");
    const auto points = Values(ir, (*shapeType)["roles/values"], "data");
    ok = Check(HasShape(ir, (*shapeType)["roles/connectivity"], "data", cells, npc),
               where + ": connectivity has " + std::to_string(conn.size()) + " entries, or not " +
                 std::to_string(npc) + " components") &&
      ok;
    // The first corner of the last cell sits at x = 2 * (cells - 1) + offset.
    const int c = cells - 1;
    const size_t index = static_cast<size_t>(c * npc);
    if (Check(index < conn.size() && 3 * static_cast<size_t>(conn[index]) < points.size(),
              where + ": connectivity out of range"))
    {
      const double x = points[3 * static_cast<size_t>(conn[index])];
      ok = Check(std::abs(x - (2.0 * c + xOffset)) < 1e-12,
                 where + ": point x is " + std::to_string(x) + ", expected " +
                   std::to_string(2.0 * c + xOffset)) &&
        ok;
    }
    else
    {
      ok = false;
    }

    for (size_t s = 0; s < o.Scalars.size(); ++s)
    {
      const conduit::Node* attr = FindNamed(cg["attributes"], "name", o.Scalars[s]);
      const conduit::Node* perType =
        attr ? FindNamed((*attr)["per_cell_type"], "cell_type_name", ct) : nullptr;
      if (!Check(perType && perType->has_path("roles/values"),
                 where + ": missing attribute " + o.Scalars[s]))
      {
        ok = false;
        continue;
      }
      const auto values = Values(ir, (*perType)["roles/values"], "data");
      if (!Check(HasShape(ir, (*perType)["roles/values"], "data", cells, npc),
                 where + ": " + o.Scalars[s] + " values have the wrong shape"))
      {
        ok = false;
        continue;
      }
      bool match = true;
      for (int cell = 0; cell < cells && match; ++cell)
      {
        for (int k = 0; k < npc && match; ++k)
        {
          match = std::abs(values[static_cast<size_t>(cell * npc + k)] -
                           ScalarValue(o, s, t, cell, k)) < 1e-6;
        }
      }
      ok = Check(match, where + ": " + o.Scalars[s] + " values mismatch") && ok;
    }
  }
  return ok;
}

inline std::unordered_map<std::string, std::string> Paths(const std::string& filename)
{
  return { { "source", filename } };
}

/// Read a whole file (BPFile schema), optionally restricted to some
/// collection items.
inline std::shared_ptr<fides::OutputBuilder> ReadIR(const std::string& filename,
                                                    const std::vector<std::string>& items = {})
{
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  fides::metadata::MetaData selections;
  if (!items.empty())
  {
    std::vector<fides::metadata::String> names(items.begin(), items.end());
    selections.Set(fides::keys::DATASET_SELECTION(),
                   fides::metadata::Vector<fides::metadata::String>(names));
  }
  return reader.ReadDataSet(Paths(filename), selections);
}

/// NUMBER_OF_BLOCKS reported by ReadMetaData for \c item ("" for a single
/// dataset).
inline size_t NumberOfBlocks(const std::string& filename, const std::string& item = "")
{
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  auto md = reader.ReadMetaData(Paths(filename), item);
  if (!md.Has(fides::keys::NUMBER_OF_BLOCKS()))
  {
    return 0;
  }
  return md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems;
}

/// The items of an IR (an empty node when there are none).
inline const conduit::Node& Items(const fides::OutputBuilder& ir)
{
  static const conduit::Node empty;
  const conduit::Node& root = ir.GetOutputNode();
  return root.has_child("items") ? root["items"] : empty;
}

inline conduit::index_t NumberOfPartitions(const conduit::Node& item)
{
  return item.has_child("partitions") ? item["partitions"].number_of_children() : 0;
}

/// Add the cell_grid partition that VTK's IO/Fides module gives the writer
/// for a grid made by vtkUnstructuredGridToCellGrid (ParaView's "Convert To
/// Cell Grid"): one cube per character of \c kinds, along x from \c x0, as a
/// hexahedron ('h') or as six tetrahedra ('t'), from an unstructured grid
/// with a point array "pointwave" and a cell array "cellvalue". The cubes do
/// not share points. Unlike the partitions of AddCellGridPartition, the
/// cell types of a grid with both share one array of each field (of all its
/// points or cells) and the points: the shape is HGRAD C1 with values
/// "coordinates/Points" and connectivity "<type>/conn" (int64, one tuple per
/// cell), "pointwave" is HGRAD C1 over the shape's connectivity, and
/// "cellvalue" is constant C0. The converter puts a shared field array in
/// the group of one of the cell types, and the IR names it after each cell
/// type using it ("<type>/cellvalue", "<type>/pointwave"), as a grid of one
/// cell type names its own.
inline void AddConvertedPartition(fides::OutputBuilder& b,
                                  conduit::Node& item,
                                  const std::string& kinds,
                                  double x0)
{
  static const double corners[8][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 },
                                        { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
  static const int64_t tets[6][4] = { { 0, 1, 2, 6 }, { 0, 2, 3, 6 }, { 0, 3, 7, 6 },
                                      { 0, 7, 4, 6 }, { 0, 4, 5, 6 }, { 0, 5, 1, 6 } };
  std::vector<double> points;
  std::vector<double> pointwave;
  std::vector<double> cellvalue;
  std::vector<int64_t> hexConn;
  std::vector<int64_t> tetConn;
  for (size_t c = 0; c < kinds.size(); ++c)
  {
    int64_t ids[8];
    for (int k = 0; k < 8; ++k)
    {
      const double x = x0 + 2.0 * static_cast<double>(c) + corners[k][0];
      ids[k] = static_cast<int64_t>(points.size() / 3);
      points.push_back(x);
      points.push_back(corners[k][1]);
      points.push_back(corners[k][2]);
      pointwave.push_back(x + 0.1 * corners[k][1] + 0.01 * corners[k][2]);
    }
    if (kinds[c] == 'h')
    {
      hexConn.insert(hexConn.end(), ids, ids + 8);
      cellvalue.push_back(x0 + static_cast<double>(cellvalue.size()));
      continue;
    }
    for (const auto& tet : tets)
    {
      for (const int64_t k : tet)
      {
        tetConn.push_back(ids[k]);
      }
      cellvalue.push_back(x0 + static_cast<double>(cellvalue.size()));
    }
  }

  const fides::Buffer pointsBuf = WrapVec(std::move(points), 3);
  const fides::Buffer pointwaveBuf = WrapVec(std::move(pointwave));
  const fides::Buffer cellvalueBuf = WrapVec(std::move(cellvalue));
  struct TypeOf
  {
    std::string Name;
    fides::Buffer Conn;
  };
  std::vector<TypeOf> types;
  if (!hexConn.empty())
  {
    types.push_back({ "vtkDGHex", WrapVec(std::move(hexConn), 8) });
  }
  if (!tetConn.empty())
  {
    types.push_back({ "vtkDGTet", WrapVec(std::move(tetConn), 4) });
  }

  conduit::Node& cg = b.AddPartition(item)["cell_grid"];
  for (const auto& type : types)
  {
    conduit::Node& entry = cg["cell_types"].append();
    entry["cell_type_name"] = type.Name;
    entry["shape_name"] = ShapeNameOf(type.Name);
  }
  auto addAttribute = [&](const std::string& name, const std::string& space, int components) {
    conduit::Node& attr = cg["attributes"].append();
    attr["name"] = name;
    attr["space"] = space;
    attr["components"] = static_cast<conduit::int32>(components);
    attr["is_shape"] = static_cast<conduit::uint8>(name == "shape" ? 1 : 0);
    return &attr;
  };
  conduit::Node* shape = addAttribute("shape", "\xE2\x84\x9D\xC2\xB3", 3); // ℝ³
  conduit::Node* cellAttr = addAttribute("cellvalue", "\xE2\x84\x9D\xC2\xB9", 1);
  conduit::Node* pointAttr = addAttribute("pointwave", "\xE2\x84\x9D\xC2\xB9", 1);
  auto addPerType = [&](conduit::Node& attr,
                        const TypeOf& type,
                        const std::string& space,
                        int order,
                        const std::string& sharing) {
    conduit::Node& perType = attr["per_cell_type"].append();
    perType["cell_type_name"] = type.Name;
    perType["function_space"] = space;
    perType["basis"] = "C";
    perType["order"] = static_cast<conduit::int32>(order);
    perType["dof_sharing"] = sharing;
    return &perType;
  };
  for (const auto& type : types)
  {
    conduit::Node* s = addPerType(*shape, type, "HGRAD", 1, "CG");
    AddRole(b, *s, "values", "coordinates", "Points", pointsBuf);
    AddRole(b, *s, "connectivity", type.Name, "conn", type.Conn);
    conduit::Node* cv = addPerType(*cellAttr, type, "constant", 0, "");
    AddRole(b, *cv, "values", type.Name, "cellvalue", cellvalueBuf);
    AddRole(b, *cv, "connectivity", type.Name, "conn", type.Conn);
    conduit::Node* pw = addPerType(*pointAttr, type, "HGRAD", 1, "CG");
    AddRole(b, *pw, "values", type.Name, "pointwave", pointwaveBuf);
    AddRole(b, *pw, "connectivity", type.Name, "conn", type.Conn);
  }
}

/// Check that the cell_grid partition \c readPart of \c read is the one
/// \c writtenPart of \c written: the same cell types with the same cell
/// counts, the same cell attributes, and for each cell attribute and cell
/// type the same roles, each with an array of the size (tuples and
/// components) and values of the array written. Arrays are compared
/// through the attributes, not by variable: an array the cell types of a
/// grid share is written, and read back, once per cell type using it.
inline bool SameCellGrid(const fides::OutputBuilder& written,
                         const conduit::Node& writtenPart,
                         const fides::OutputBuilder& read,
                         const conduit::Node& readPart,
                         const std::string& where)
{
  if (!Check(readPart.has_child("cell_grid"), where + ": not a cell_grid"))
  {
    return false;
  }
  const conduit::Node& w = writtenPart["cell_grid"];
  const conduit::Node& r = readPart["cell_grid"];
  auto typeNames = [](const conduit::Node& cg) {
    std::vector<std::string> names;
    if (cg.has_child("cell_types"))
    {
      for (conduit::index_t i = 0; i < cg["cell_types"].number_of_children(); ++i)
      {
        names.push_back(cg["cell_types"][i]["cell_type_name"].as_string());
      }
    }
    std::sort(names.begin(), names.end());
    return names;
  };
  const auto types = typeNames(w);
  if (!Check(types == typeNames(r), where + ": cell types differ from those written"))
  {
    return false;
  }
  auto cellsOf =
    [](const fides::OutputBuilder& ir, const conduit::Node& cg, const std::string& ct) {
      for (conduit::index_t a = 0; a < cg["attributes"].number_of_children(); ++a)
      {
        const conduit::Node& attr = cg["attributes"][a];
        if (attr["is_shape"].to_uint8() == 0)
        {
          continue;
        }
        const conduit::Node* perType = FindNamed(attr["per_cell_type"], "cell_type_name", ct);
        if (perType && perType->has_path("roles/connectivity"))
        {
          const fides::Buffer conn =
            fides::BufferFromNode(ir, (*perType)["roles/connectivity"], "data");
          return static_cast<int64_t>(conn.NumValues);
        }
      }
      return static_cast<int64_t>(-1);
    };
  bool ok = true;
  for (const auto& type : types)
  {
    const auto cells = cellsOf(written, w, type);
    const auto readCells = cellsOf(read, r, type);
    ok = Check(cells == readCells,
               where + ": wrote " + std::to_string(cells) + " cells of " + type + ", read " +
                 std::to_string(readCells)) &&
      ok;
  }
  const conduit::Node& attributes = w["attributes"];
  ok = Check(attributes.number_of_children() == r["attributes"].number_of_children(),
             where + ": wrote " + std::to_string(attributes.number_of_children()) +
               " cell attributes, read " + std::to_string(r["attributes"].number_of_children())) &&
    ok;
  size_t compared = 0;
  for (conduit::index_t a = 0; a < attributes.number_of_children(); ++a)
  {
    const std::string name = attributes[a]["name"].as_string();
    const conduit::Node* readAttribute = FindNamed(r["attributes"], "name", name);
    if (!Check(readAttribute != nullptr, where + ": cell attribute '" + name + "' was not read"))
    {
      ok = false;
      continue;
    }
    for (const auto& type : types)
    {
      const conduit::Node* info = FindNamed(attributes[a]["per_cell_type"], "cell_type_name", type);
      const conduit::Node* readInfo =
        FindNamed((*readAttribute)["per_cell_type"], "cell_type_name", type);
      const conduit::index_t roles =
        info && info->has_child("roles") ? (*info)["roles"].number_of_children() : 0;
      const conduit::index_t readRoles =
        readInfo && readInfo->has_child("roles") ? (*readInfo)["roles"].number_of_children() : 0;
      ok = Check(roles == readRoles,
                 where + ": cell attribute '" + name + "' on " + type + " has " +
                   std::to_string(readRoles) + " roles, wrote " + std::to_string(roles)) &&
        ok;
      for (conduit::index_t k = 0; k < roles; ++k)
      {
        const std::string role = (*info)["roles"][k].name();
        const std::string what = where + ": role '" + role + "' of '" + name + "' on " + type;
        const fides::Buffer writtenArray =
          fides::BufferFromNode(written, (*info)["roles"][k], "data");
        const fides::Buffer readArray = readInfo && readInfo->has_path("roles/" + role)
          ? fides::BufferFromNode(read, (*readInfo)["roles"][role], "data")
          : fides::Buffer{};
        if (!Check(writtenArray.IsValid() && readArray.IsValid() &&
                     readArray.NumValues == writtenArray.NumValues &&
                     readArray.NumComponents == writtenArray.NumComponents,
                   what + " was not read with the size written"))
        {
          ok = false;
          continue;
        }
        ok = Check(Values(read, (*readInfo)["roles"][role], "data") ==
                     Values(written, (*info)["roles"][k], "data"),
                   what + " does not have the values written") &&
          ok;
        ++compared;
      }
    }
  }
  // At least the points, a connectivity and the two fields.
  ok =
    Check(compared >= 4, where + ": only " + std::to_string(compared) + " arrays were compared") &&
    ok;
  return ok;
}

} // namespace cgir

#endif // fides_tests_CellGridIRTestUtils_H_
