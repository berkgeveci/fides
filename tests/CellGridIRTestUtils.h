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
// built from (docs/dev/ir.md, "Cell grids").

#ifndef fides_tests_CellGridIRTestUtils_H_
#define fides_tests_CellGridIRTestUtils_H_

#include <fides/DataSetReader.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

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

  // All cell types share one points array (DOF sharing on "coordinates").
  std::vector<double> points;
  std::vector<std::vector<int32_t>> conns(o.CellTypes.size());
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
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

  conduit::Node& shape = cg["attributes"].append();
  shape["name"] = "shape";
  shape["space"] = "\xE2\x84\x9D\xC2\xB3"; // ℝ³
  shape["components"] = static_cast<conduit::int32>(3);
  shape["is_shape"] = static_cast<conduit::uint8>(1);
  std::vector<conduit::Node*> scalars;
  for (const auto& s : o.Scalars)
  {
    conduit::Node& attr = cg["attributes"].append();
    attr["name"] = s;
    attr["space"] = "\xE2\x84\x9D\xC2\xB9"; // ℝ¹
    attr["components"] = static_cast<conduit::int32>(1);
    attr["is_shape"] = static_cast<conduit::uint8>(0);
  }
  for (size_t s = 0; s < o.Scalars.size(); ++s)
  {
    scalars.push_back(&cg["attributes"][static_cast<conduit::index_t>(s + 1)]);
  }

  for (size_t t = 0; t < o.CellTypes.size(); ++t)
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
  bool ok = Check(cg["cell_types"].number_of_children() ==
                    static_cast<conduit::index_t>(o.CellTypes.size()),
                  label + ": expected " + std::to_string(o.CellTypes.size()) + " cell types, got " +
                    std::to_string(cg["cell_types"].number_of_children()));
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
    const std::string where = label + " " + ct;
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
    ok = Check(conn.size() == static_cast<size_t>(o.CellsPerType * npc),
               where + ": connectivity has " + std::to_string(conn.size()) + " entries") &&
      ok;
    // The first corner of the last cell sits at x = 2 * (cells - 1) + offset.
    const int c = o.CellsPerType - 1;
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
      bool match = values.size() == static_cast<size_t>(o.CellsPerType * npc);
      for (int cell = 0; cell < o.CellsPerType && match; ++cell)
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

} // namespace cgir

#endif // fides_tests_CellGridIRTestUtils_H_
