//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Helpers for tests of the reader's and the writer's rules that build data
// sets in the IR by hand (docs/dev/ir.md) and check what a read returns:
//   - MPI: the rank and size of MPI_COMM_WORLD, agreement of a result over
//     the ranks, rank 0's result on every rank, a DataSetWriter on the
//     world communicator (or without one on a single rank);
//   - building: uniform, rectilinear and curvilinear (structured) partitions,
//     explicit points with single-type, explicit or polydata cells, fields;
//   - reading: items by name, fields by name and association, the points,
//     cells and number of points and cells of a data-set or cell-grid
//     partition, a buffer's values as doubles, and a one-line signature of
//     a partition (its shape, size, position and fields) for comparing what
//     was written with what was read.
// The cell-grid builders and checks are in CellGridIRTestUtils.h, which this
// header includes.

#ifndef fides_tests_IRTestUtils_H_
#define fides_tests_IRTestUtils_H_

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace irtest
{

using cgir::AddItem;
using cgir::FindNamed;
using cgir::Items;
using cgir::NumberOfPartitions;
using cgir::Paths;
using cgir::Throws;
using fides_test::Check;
using fides_test::RemoveBP;
using fides_test::WrapVec;

//----------------------------------------------------------------------------
// MPI

/// The rank of this process in MPI_COMM_WORLD (0 without MPI).
inline int Rank()
{
  int rank = 0;
#if FIDES_USE_MPI
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
  return rank;
}

/// The size of MPI_COMM_WORLD (1 without MPI).
inline int Size()
{
  int size = 1;
#if FIDES_USE_MPI
  MPI_Comm_size(MPI_COMM_WORLD, &size);
#endif
  return size;
}

/// True on every rank when \c ok is true on every rank (collective).
inline bool AllRanks(bool ok)
{
#if FIDES_USE_MPI
  int mine = ok ? 1 : 0;
  int all = mine;
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return all != 0;
#else
  return ok;
#endif
}

inline void Barrier()
{
#if FIDES_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/// Remove \c filename on rank 0, between barriers (collective).
inline void RemoveBPOnRank0(const std::string& filename)
{
  Barrier();
  if (Rank() == 0)
  {
    RemoveBP(filename);
  }
  Barrier();
}

/// Rank 0's \c ok, on every rank (collective).
inline bool FromRank0(bool ok)
{
#if FIDES_USE_MPI
  int value = ok ? 1 : 0;
  MPI_Bcast(&value, 1, MPI_INT, 0, MPI_COMM_WORLD);
  return value == 1;
#else
  return ok;
#endif
}

/// A DataSetWriter on MPI_COMM_WORLD (without a communicator without MPI).
/// With \c serialWithoutComm, a run on one rank creates it without a
/// communicator too, as a build without MPI does.
inline std::unique_ptr<fides::io::DataSetWriter> MakeWriter(const std::string& filename,
                                                            const std::string& engine = "BP5",
                                                            bool serialWithoutComm = false)
{
#if FIDES_USE_MPI
  if (!serialWithoutComm || Size() > 1)
  {
    return std::make_unique<fides::io::DataSetWriter>(filename, MPI_COMM_WORLD, engine);
  }
#else
  (void)serialWithoutComm;
#endif
  return std::make_unique<fides::io::DataSetWriter>(filename, engine);
}

/// \c fn must throw on every rank, with a message containing \c expected
/// (collective).
inline bool ThrowsOnAllRanks(const std::function<void()>& fn,
                             const std::string& expected,
                             const std::string& label)
{
  bool ok = false;
  try
  {
    fn();
    Check(false, label + ": expected an exception mentioning '" + expected + "'");
  }
  catch (const std::exception& e)
  {
    const std::string what = e.what();
    ok = Check(what.find(expected) != std::string::npos,
               label + ": error does not mention '" + expected + "': " + what);
  }
  return AllRanks(ok);
}

//----------------------------------------------------------------------------
// Building

/// A cell: its VTK cell type (the numbering of fides::CellShape and of the
/// explicit cell_types the writer stores) and its point ids.
struct Cell
{
  int Type;
  std::vector<int64_t> Ids;

  bool operator==(const Cell& other) const
  {
    return this->Type == other.Type && this->Ids == other.Ids;
  }
};

// VTK cell types that fides::CellShape does not name, for polydata cells.
constexpr int PolyVertexType = 2;
constexpr int PolyLineType = 4;
constexpr int TriangleStripType = 6;
constexpr int PolygonType = 7;

/// The geometry of a partition (H1 of order 1), made when absent.
inline conduit::Node& Geometry(conduit::Node& part)
{
  conduit::Node& geometry = part["geometry"];
  geometry["space/family"] = "H1";
  geometry["space/order"] = static_cast<conduit::int32>(1);
  return geometry;
}

/// The partition's one cell entry, the list made when absent.
inline conduit::Node& OneCellEntry(conduit::Node& part)
{
  conduit::Node& cells = part["cells"];
  cells.set(conduit::DataType::list());
  return cells.append();
}

/// A structured entry of \c dims points.
inline void SetStructuredEntry(conduit::Node& part,
                               const std::vector<int64_t>& dims,
                               const std::vector<int64_t>& start)
{
  int axes = 0;
  for (int64_t d : dims)
  {
    axes += d > 1 ? 1 : 0;
  }
  static const char* shapes[] = { "vertex", "line", "quad", "hexahedron" };
  conduit::Node& entry = OneCellEntry(part);
  entry["shape"] = shapes[axes];
  entry["structured/dims"].set(dims.data(), 3);
  entry["structured/start"].set(start.data(), 3);
}

/// Stored points: \c xyz holds x, y, z of each point.
template <typename T>
void SetExplicitPoints(fides::OutputBuilder& b, conduit::Node& part, std::vector<T> xyz)
{
  b.BindBuffer(Geometry(part), "values", WrapVec(std::move(xyz), 3));
}

/// An image of \c dims points and its structured cells. \c origin is the
/// whole grid's and \c start the partition's first point in it, so the
/// partition's origin is origin + start * spacing.
inline void SetUniform(fides::OutputBuilder& b,
                       conduit::Node& part,
                       const std::vector<int64_t>& dims,
                       const std::vector<double>& origin,
                       const std::vector<double>& spacing,
                       const std::vector<int64_t>& start = { 0, 0, 0 })
{
  (void)b;
  conduit::Node& values = Geometry(part)["values"];
  values["kind"] = "uniform";
  values["dtype"] = "float64";
  values["num_tuples"] = static_cast<conduit::int64>(dims[0] * dims[1] * dims[2]);
  values["num_components"] = static_cast<conduit::int64>(3);
  values["dims"].set(dims.data(), 3);
  std::vector<double> local(3);
  for (int a = 0; a < 3; ++a)
  {
    local[a] = origin[a] + static_cast<double>(start[a]) * spacing[a];
  }
  values["origin"].set(local.data(), 3);
  values["spacing"].set(spacing.data(), 3);
  SetStructuredEntry(part, dims, start);
}

/// A rectilinear grid (a cartesian descriptor of three axes) and its
/// structured cells.
template <typename T>
void SetRectilinear(fides::OutputBuilder& b,
                    conduit::Node& part,
                    std::vector<T> x,
                    std::vector<T> y,
                    std::vector<T> z,
                    const std::vector<int64_t>& start = { 0, 0, 0 })
{
  const std::vector<int64_t> dims = { static_cast<int64_t>(x.size()),
                                      static_cast<int64_t>(y.size()),
                                      static_cast<int64_t>(z.size()) };
  conduit::Node& values = Geometry(part)["values"];
  values["kind"] = "cartesian";
  values["dtype"] = fides::DataTypeName(fides::GetDataType<T>());
  values["num_tuples"] = static_cast<conduit::int64>(dims[0] * dims[1] * dims[2]);
  values["num_components"] = static_cast<conduit::int64>(3);
  conduit::Node& axes = values["axes"];
  b.BindBuffer(axes.append(), "values", WrapVec(std::move(x)));
  b.BindBuffer(axes.append(), "values", WrapVec(std::move(y)));
  b.BindBuffer(axes.append(), "values", WrapVec(std::move(z)));
  SetStructuredEntry(part, dims, start);
}

/// A curvilinear grid: stored points and structured cells of \c dims points,
/// x fastest.
template <typename T>
void SetStructuredPoints(fides::OutputBuilder& b,
                         conduit::Node& part,
                         const std::vector<int64_t>& dims,
                         std::vector<T> xyz,
                         const std::vector<int64_t>& start = { 0, 0, 0 })
{
  SetExplicitPoints(b, part, std::move(xyz));
  SetStructuredEntry(part, dims, start);
}

/// Cells of one \c shape: a row of corners each. Without cells the
/// connectivity is a typed empty leaf, and the shape is kept.
inline void SetSingleTypeCells(fides::OutputBuilder& b,
                               conduit::Node& part,
                               const std::string& shape,
                               std::vector<int64_t> connectivity)
{
  conduit::Node& entry = OneCellEntry(part);
  entry["shape"] = shape;
  const int corners = fides::GetCellShapeNumberOfPoints(fides::ConvertStringToCellShape(shape));
  b.BindBuffer(entry, "connectivity", WrapVec(std::move(connectivity), corners));
}

/// VTK's explicit cells: a mixed entry (cell types, offsets, connectivity).
/// Without cells, the types and connectivity are typed empty leaves.
inline void SetExplicitCells(fides::OutputBuilder& b,
                             conduit::Node& part,
                             const std::vector<Cell>& cells)
{
  std::vector<uint8_t> types;
  std::vector<int64_t> offsets{ 0 };
  std::vector<int64_t> connectivity;
  for (const auto& cell : cells)
  {
    types.push_back(static_cast<uint8_t>(cell.Type));
    connectivity.insert(connectivity.end(), cell.Ids.begin(), cell.Ids.end());
    offsets.push_back(static_cast<int64_t>(connectivity.size()));
  }
  conduit::Node& entry = OneCellEntry(part);
  entry["shape"] = "mixed";
  b.BindBuffer(entry, "cell_types", WrapVec(std::move(types)));
  b.BindBuffer(entry, "offsets", WrapVec(std::move(offsets)));
  b.BindBuffer(entry, "connectivity", WrapVec(std::move(connectivity)));
}

/// The polydata kind ("verts", "lines", "polys" or "strips") of a cell type.
inline std::string PolyDataKind(int type)
{
  if (type == static_cast<int>(fides::CellShape::Vertex) || type == PolyVertexType)
  {
    return "verts";
  }
  if (type == static_cast<int>(fides::CellShape::Line) || type == PolyLineType)
  {
    return "lines";
  }
  if (type == TriangleStripType)
  {
    return "strips";
  }
  return "polys";
}

/// The cell entry's shape of a polydata kind.
inline std::string PolyDataShape(const std::string& kind)
{
  if (kind == "verts")
  {
    return "poly_vertex";
  }
  if (kind == "lines")
  {
    return "polyline";
  }
  return kind == "strips" ? "triangle_strip" : "polygon";
}

/// vtkPolyData's cells, which must be in polydata order (verts, lines,
/// polys, strips): an entry for each kind with cells; without cells, none.
inline void SetPolyDataCells(fides::OutputBuilder& b,
                             conduit::Node& part,
                             const std::vector<Cell>& cells)
{
  conduit::Node& list = part["cells"];
  list.set(conduit::DataType::list());
  for (const std::string kind : { "verts", "lines", "polys", "strips" })
  {
    std::vector<int64_t> offsets{ 0 };
    std::vector<int64_t> connectivity;
    for (const auto& cell : cells)
    {
      if (PolyDataKind(cell.Type) == kind)
      {
        connectivity.insert(connectivity.end(), cell.Ids.begin(), cell.Ids.end());
        offsets.push_back(static_cast<int64_t>(connectivity.size()));
      }
    }
    if (offsets.size() > 1)
    {
      conduit::Node& entry = list.append();
      entry["shape"] = PolyDataShape(kind);
      b.BindBuffer(entry, "offsets", WrapVec(std::move(offsets)));
      b.BindBuffer(entry, "connectivity", WrapVec(std::move(connectivity)));
    }
  }
}

/// The number of cells of each cell entry of a partition.
inline std::vector<size_t> EntryCellCounts(const fides::OutputBuilder& ir,
                                           const conduit::Node& part);

/// Add field \c name to a partition: point data H1 of order 1, cell data L2
/// of order 0 (one array over the cell entries, a view of it each), the
/// whole data set's whole_dataset. \c values may be typed empty (the cell
/// field of a partition without cells). Add the cells first.
inline conduit::Node& AddField(fides::OutputBuilder& b,
                               conduit::Node& part,
                               const std::string& name,
                               fides::FieldAssociation association,
                               const fides::Buffer& values)
{
  conduit::Node& field = part["fields"].append();
  field["name"] = name;
  if (association == fides::FieldAssociation::Points)
  {
    field["space/family"] = "H1";
    field["space/order"] = static_cast<conduit::int32>(1);
    b.BindBuffer(field, "values", values);
  }
  else if (association == fides::FieldAssociation::WholeDataSet)
  {
    field["space/family"] = "whole_dataset";
    b.BindBuffer(field, "values", values);
  }
  else
  {
    field["space/family"] = "L2";
    field["space/order"] = static_cast<conduit::int32>(0);
    conduit::Node& blocks = field["cell_blocks"];
    blocks.set(conduit::DataType::list());
    const auto counts = EntryCellCounts(b, part);
    if (counts.size() <= 1)
    {
      b.BindBuffer(blocks.append(), "values", values);
    }
    else
    {
      size_t at = 0;
      for (size_t n : counts)
      {
        fides::Buffer view = values;
        if (values.Data)
        {
          const size_t bytes =
            at * static_cast<size_t>(values.NumComponents) * fides::SizeOfDataType(values.Type);
          view.Data =
            std::shared_ptr<void>(values.Data, static_cast<char*>(values.Data.get()) + bytes);
        }
        view.NumValues = n;
        b.BindBuffer(blocks.append(), "values", view);
        at += n;
      }
    }
  }
  return field;
}

template <typename T>
conduit::Node& AddField(fides::OutputBuilder& b,
                        conduit::Node& part,
                        const std::string& name,
                        fides::FieldAssociation association,
                        std::vector<T> values,
                        int numComponents = 1)
{
  return AddField(b, part, name, association, WrapVec(std::move(values), numComponents));
}

//----------------------------------------------------------------------------
// Reading

/// The name of an item ("" when it has none).
inline std::string ItemName(const conduit::Node& item)
{
  return item.has_child("name") ? item["name"].as_string() : std::string();
}

/// The item named \c name, or nullptr.
inline const conduit::Node* FindItem(const fides::OutputBuilder& ir, const std::string& name)
{
  return FindNamed(Items(ir), "name", name);
}

/// The partitions of an item (an empty node when it has none).
inline const conduit::Node& Partitions(const conduit::Node& item)
{
  static const conduit::Node empty;
  return item.has_child("partitions") ? item["partitions"] : empty;
}

/// The association of a field of the tack layout's IR by its space: H1 and
/// points are "points", L2 and cells "cells", whole_dataset itself.
inline std::string AssociationOf(const conduit::Node& field)
{
  const std::string family = field["space/family"].as_string();
  if (family == "H1" || family == "points")
  {
    return "points";
  }
  if (family == "L2" || family == "cells")
  {
    return "cells";
  }
  return family;
}

/// Field \c name of a partition, with \c association ("points", "cells",
/// "whole_dataset") when not empty, or nullptr.
inline const conduit::Node* FindField(const conduit::Node& part,
                                      const std::string& name,
                                      const std::string& association = "")
{
  if (!part.has_child("fields"))
  {
    return nullptr;
  }
  for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
  {
    const conduit::Node& field = part["fields"][k];
    if (field["name"].as_string() == name &&
        (association.empty() || AssociationOf(field) == association))
    {
      return &field;
    }
  }
  return nullptr;
}

/// Every value of a buffer (all components, interleaved) as doubles; empty
/// for an absent or typed empty buffer.
inline std::vector<double> AsDoubles(const fides::Buffer& b)
{
  std::vector<double> out;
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
        out.push_back(b.GetValue<float>(i));
        break;
      case fides::DataType::Float64:
        out.push_back(b.GetValue<double>(i));
        break;
      case fides::DataType::Int8:
        out.push_back(b.GetValue<int8_t>(i));
        break;
      case fides::DataType::Int16:
        out.push_back(b.GetValue<int16_t>(i));
        break;
      case fides::DataType::Int32:
        out.push_back(b.GetValue<int32_t>(i));
        break;
      case fides::DataType::Int64:
        out.push_back(static_cast<double>(b.GetValue<int64_t>(i)));
        break;
      case fides::DataType::UInt8:
        out.push_back(b.GetValue<uint8_t>(i));
        break;
      case fides::DataType::UInt16:
        out.push_back(b.GetValue<uint16_t>(i));
        break;
      case fides::DataType::UInt32:
        out.push_back(b.GetValue<uint32_t>(i));
        break;
      case fides::DataType::UInt64:
        out.push_back(static_cast<double>(b.GetValue<uint64_t>(i)));
        break;
    }
  }
  return out;
}

/// The values of the leaf \c parent[key] as doubles (flattened).
inline std::vector<double> LeafValues(const fides::OutputBuilder& ir,
                                      const conduit::Node& parent,
                                      const std::string& key)
{
  return AsDoubles(fides::FlatBufferFromNode(ir, parent, key));
}

/// Whether \c buffer holds \c expected (all components, interleaved).
inline bool SameValues(const fides::Buffer& buffer,
                       const std::vector<double>& expected,
                       const std::string& label,
                       double tolerance = 1e-12)
{
  const auto got = AsDoubles(buffer);
  if (!Check(got.size() == expected.size(),
             label + ": " + std::to_string(got.size()) + " values, expected " +
               std::to_string(expected.size())))
  {
    return false;
  }
  for (size_t i = 0; i < got.size(); ++i)
  {
    if (std::abs(got[i] - expected[i]) > tolerance)
    {
      return Check(false,
                   label + ": value " + std::to_string(i) + " is " + std::to_string(got[i]) +
                     ", expected " + std::to_string(expected[i]));
    }
  }
  return true;
}

/// The cell_grid shape attribute of a cell-grid partition, or nullptr.
inline const conduit::Node* CellGridShape(const conduit::Node& cellGrid)
{
  if (!cellGrid.has_child("attributes"))
  {
    return nullptr;
  }
  for (conduit::index_t j = 0; j < cellGrid["attributes"].number_of_children(); ++j)
  {
    const conduit::Node& attr = cellGrid["attributes"][j];
    if (attr.has_child("is_shape") && attr["is_shape"].to_int32() != 0)
    {
      return &attr;
    }
  }
  return FindNamed(cellGrid["attributes"], "name", "shape");
}

/// The array of a partition's geometry (or other slot) as values: a leaf,
/// or a descriptor computed.
inline std::vector<double> SlotValues(const fides::OutputBuilder& ir,
                                      const conduit::Node& parent,
                                      const std::string& key)
{
  if (fides::IsArrayDescriptor(parent, key))
  {
    return AsDoubles(fides::MaterializeArray(ir, parent, key));
  }
  return LeafValues(ir, parent, key);
}

/// The number of points of a data-set partition: of its geometry (0
/// without one).
inline size_t NumberOfPoints(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  if (!part.has_child("geometry"))
  {
    return 0;
  }
  const conduit::Node& geometry = part["geometry"];
  if (fides::IsArrayDescriptor(geometry, "values"))
  {
    return static_cast<size_t>(geometry["values/num_tuples"].to_int64());
  }
  return fides::BufferFromNode(ir, geometry, "values").NumValues;
}

/// The points of a data-set partition: x, y, z of each.
inline std::vector<double> Points(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  if (!part.has_child("geometry"))
  {
    return {};
  }
  return SlotValues(ir, part["geometry"], "values");
}

/// A cell entry's shape ("" without one).
inline std::string EntryShape(const conduit::Node& entry)
{
  return entry.has_child("shape") ? entry["shape"].as_string() : std::string();
}

/// Whether \c shape is a polydata kind's (cells of any size).
inline bool VariableShape(const std::string& shape)
{
  return shape == "poly_vertex" || shape == "polyline" || shape == "polygon" ||
    shape == "triangle_strip";
}

inline std::vector<size_t> EntryCellCounts(const fides::OutputBuilder& ir,
                                           const conduit::Node& part)
{
  std::vector<size_t> counts;
  if (!part.has_child("cells"))
  {
    return counts;
  }
  const conduit::Node& cells = part["cells"];
  for (conduit::index_t b = 0; b < cells.number_of_children(); ++b)
  {
    const conduit::Node& entry = cells.child(b);
    const std::string shape = EntryShape(entry);
    if (entry.has_child("structured"))
    {
      int64_t dims[3];
      fides::ReadInt64Triple(entry["structured/dims"], dims);
      size_t n = 1;
      for (int64_t d : dims)
      {
        n *= d < 1 ? 0 : static_cast<size_t>(d > 1 ? d - 1 : 1);
      }
      counts.push_back(n);
    }
    else if (shape == "mixed" || VariableShape(shape))
    {
      const size_t offsets = fides::FlatBufferFromNode(ir, entry, "offsets").NumValues;
      counts.push_back(offsets > 0 ? offsets - 1 : 0);
    }
    else
    {
      const fides::Buffer rows = fides::BufferFromNode(ir, entry, "connectivity");
      const size_t corners = rows.NumComponents > 1 || shape.empty()
        ? static_cast<size_t>(rows.NumComponents)
        : static_cast<size_t>(
            fides::GetCellShapeNumberOfPoints(fides::ConvertStringToCellShape(shape)));
      counts.push_back(rows.HasType() && corners > 0
                         ? rows.NumValues * static_cast<size_t>(rows.NumComponents) / corners
                         : 0);
    }
  }
  return counts;
}

/// The number of cells of a partition: of its cell entries, or the cells of
/// every cell type of its cell grid (the tuples of the shape connectivity).
inline size_t NumberOfCells(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  if (part.has_child("cell_grid"))
  {
    const conduit::Node* shape = CellGridShape(part["cell_grid"]);
    size_t cells = 0;
    if (shape && shape->has_child("per_cell_type"))
    {
      const conduit::Node& perType = (*shape)["per_cell_type"];
      for (conduit::index_t k = 0; k < perType.number_of_children(); ++k)
      {
        if (perType[k].has_path("roles/connectivity"))
        {
          cells += fides::BufferFromNode(ir, perType[k]["roles/connectivity"], "data").NumValues;
        }
      }
    }
    return cells;
  }
  size_t cells = 0;
  for (size_t n : EntryCellCounts(ir, part))
  {
    cells += n;
  }
  return cells;
}

/// The cells of a partition's entries of one shape, mixed entries and
/// polydata's kinds. Polydata cells have the cell type a vtkPolyData gives
/// them (from their kind and number of points).
inline std::vector<Cell> Cells(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  std::vector<Cell> cells;
  if (!part.has_child("cells"))
  {
    return cells;
  }
  const conduit::Node& list = part["cells"];
  for (conduit::index_t b = 0; b < list.number_of_children(); ++b)
  {
    const conduit::Node& entry = list.child(b);
    const std::string shape = EntryShape(entry);
    if (entry.has_child("structured") || shape.empty())
    {
      continue;
    }
    const auto conn = SlotValues(ir, entry, "connectivity");
    if (shape == "mixed" || VariableShape(shape))
    {
      const auto offsets = SlotValues(ir, entry, "offsets");
      const auto types =
        shape == "mixed" ? SlotValues(ir, entry, "cell_types") : std::vector<double>{};
      for (size_t c = 0; c + 1 < offsets.size(); ++c)
      {
        Cell cell{ 0, {} };
        for (auto v = static_cast<size_t>(offsets[c]);
             v < static_cast<size_t>(offsets[c + 1]) && v < conn.size();
             ++v)
        {
          cell.Ids.push_back(static_cast<int64_t>(conn[v]));
        }
        const size_t n = cell.Ids.size();
        if (shape == "mixed")
        {
          cell.Type = c < types.size() ? static_cast<int>(types[c]) : 0;
        }
        else if (shape == "poly_vertex")
        {
          cell.Type = n == 1 ? static_cast<int>(fides::CellShape::Vertex) : PolyVertexType;
        }
        else if (shape == "polyline")
        {
          cell.Type = n == 2 ? static_cast<int>(fides::CellShape::Line) : PolyLineType;
        }
        else if (shape == "triangle_strip")
        {
          cell.Type = TriangleStripType;
        }
        else
        {
          cell.Type = n == 3 ? static_cast<int>(fides::CellShape::Triangle)
                             : (n == 4 ? static_cast<int>(fides::CellShape::Quad) : PolygonType);
        }
        cells.push_back(cell);
      }
      continue;
    }
    const int type = static_cast<int>(fides::ConvertStringToCellShape(shape));
    const size_t perCell = static_cast<size_t>(
      fides::GetCellShapeNumberOfPoints(fides::ConvertStringToCellShape(shape)));
    for (size_t c = 0; perCell > 0 && c + perCell <= conn.size(); c += perCell)
    {
      Cell cell{ type, {} };
      for (size_t v = c; v < c + perCell; ++v)
      {
        cell.Ids.push_back(static_cast<int64_t>(conn[v]));
      }
      cells.push_back(cell);
    }
  }
  return cells;
}

/// A field's values: its own, or its cell entries' joined.
inline std::vector<double> FieldValues(const fides::OutputBuilder& ir,
                                       const conduit::Node& field,
                                       int* components = nullptr)
{
  if (field.has_child("cell_blocks"))
  {
    std::vector<double> all;
    for (conduit::index_t b = 0; b < field["cell_blocks"].number_of_children(); ++b)
    {
      const conduit::Node& entry = field["cell_blocks"].child(b);
      const auto part = SlotValues(ir, entry, "values");
      all.insert(all.end(), part.begin(), part.end());
      if (components && entry.has_child("values"))
      {
        *components = fides::BufferFromNode(ir, entry, "values").NumComponents;
      }
    }
    return all;
  }
  if (components && field.has_child("values"))
  {
    *components = fides::BufferFromNode(ir, field, "values").NumComponents;
  }
  return SlotValues(ir, field, "values");
}

/// A partition's kind of geometry ("uniform", "cartesian", "soa" or
/// "array") and of cells (an entry's shape, "structured", or polydata's
/// kinds joined by '+').
inline std::string GeometryKind(const conduit::Node& part)
{
  if (!part.has_child("geometry"))
  {
    return "none";
  }
  const conduit::Node& geometry = part["geometry"];
  return fides::IsArrayDescriptor(geometry, "values") ? geometry["values/kind"].as_string()
                                                      : std::string("array");
}

inline std::string CellsKind(const conduit::Node& part)
{
  if (!part.has_child("cells"))
  {
    return "none";
  }
  std::string kind;
  const conduit::Node& cells = part["cells"];
  for (conduit::index_t b = 0; b < cells.number_of_children(); ++b)
  {
    const conduit::Node& entry = cells.child(b);
    kind += (b ? "+" : "") +
      (entry.has_child("structured") ? std::string("structured") : EntryShape(entry));
  }
  return kind.empty() ? "empty" : kind;
}

/// What identifies a data-set partition after a round trip: its kinds of
/// geometry and cells, numbers of points and cells, smallest x, and every
/// field with values (in name order, so the order of the fields does not
/// matter), with its number of tuples and components and a weighted sum of
/// its values. Fields without values (the typed empty cell field of a
/// partition without cells) are left out.
inline std::string Signature(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  std::ostringstream os;
  if (part.has_child("cell_grid"))
  {
    os << "cell_grid ncells=" << NumberOfCells(ir, part);
    return os.str();
  }
  const auto points = Points(ir, part);
  double xmin = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < points.size(); i += 3)
  {
    xmin = std::min(xmin, points[i]);
  }
  os << GeometryKind(part) << "/" << CellsKind(part) << " npts=" << NumberOfPoints(ir, part)
     << " ncells=" << NumberOfCells(ir, part) << " xmin=" << xmin;
  for (const std::string association : { "points", "cells", "whole_dataset" })
  {
    std::vector<std::string> entries;
    if (part.has_child("fields"))
    {
      for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
      {
        const conduit::Node& field = part["fields"][k];
        if (AssociationOf(field) != association)
        {
          continue;
        }
        int components = 1;
        const auto v = FieldValues(ir, field, &components);
        if (v.empty())
        {
          continue;
        }
        const auto comps = static_cast<size_t>(std::max(components, 1));
        double sum = 0.0;
        for (size_t i = 0; i < v.size(); ++i)
        {
          sum += v[i] * static_cast<double>(i / comps + 1) * static_cast<double>(i % comps + 1);
        }
        std::ostringstream entry;
        entry << field["name"].as_string() << ":" << v.size() / comps << "x" << comps << ":" << sum
              << ";";
        entries.push_back(entry.str());
      }
    }
    std::sort(entries.begin(), entries.end());
    os << " " << association << "{";
    for (const auto& entry : entries)
    {
      os << entry;
    }
    os << "}";
  }
  return os.str();
}

/// Read step \c step of a reader by random access (STEP_SELECTION), with
/// \c selections otherwise.
inline std::shared_ptr<fides::OutputBuilder> ReadStep(
  fides::io::DataSetReader& reader,
  const std::unordered_map<std::string, std::string>& paths,
  size_t step,
  fides::metadata::MetaData selections = fides::metadata::MetaData())
{
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
  return reader.ReadDataSet(paths, selections);
}

} // namespace irtest

#endif // fides_tests_IRTestUtils_H_
