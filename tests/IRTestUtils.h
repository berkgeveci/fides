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

/// "array" coordinates: \c xyz holds x, y, z of each point.
template <typename T>
void SetExplicitPoints(fides::OutputBuilder& b, conduit::Node& part, std::vector<T> xyz)
{
  part["coordinate_system/type"] = "array";
  b.BindBuffer(part["coordinate_system"], "values", WrapVec(std::move(xyz), 3));
}

/// "uniform" coordinates and "structured" cells of \c dims points.
inline void SetUniform(fides::OutputBuilder& b,
                       conduit::Node& part,
                       const std::vector<int64_t>& dims,
                       const std::vector<double>& origin,
                       const std::vector<double>& spacing,
                       const std::vector<int64_t>& start = { 0, 0, 0 })
{
  (void)b;
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set(dims.data(), 3);
  part["coordinate_system/origin"].set(origin.data(), 3);
  part["coordinate_system/spacing"].set(spacing.data(), 3);
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims.data(), 3);
  part["cell_set/start"].set(start.data(), 3);
}

/// "rectilinear" coordinates and "structured" cells.
template <typename T>
void SetRectilinear(fides::OutputBuilder& b,
                    conduit::Node& part,
                    std::vector<T> x,
                    std::vector<T> y,
                    std::vector<T> z,
                    const std::vector<int64_t>& start = { 0, 0, 0 })
{
  const int64_t dims[3] = { static_cast<int64_t>(x.size()),
                            static_cast<int64_t>(y.size()),
                            static_cast<int64_t>(z.size()) };
  part["coordinate_system/type"] = "rectilinear";
  b.BindBuffer(part["coordinate_system"], "x_values", WrapVec(std::move(x)));
  b.BindBuffer(part["coordinate_system"], "y_values", WrapVec(std::move(y)));
  b.BindBuffer(part["coordinate_system"], "z_values", WrapVec(std::move(z)));
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims, 3);
  part["cell_set/start"].set(start.data(), 3);
}

/// A curvilinear grid: "array" coordinates and "structured" cells of
/// \c dims points, x fastest.
template <typename T>
void SetStructuredPoints(fides::OutputBuilder& b,
                         conduit::Node& part,
                         const std::vector<int64_t>& dims,
                         std::vector<T> xyz,
                         const std::vector<int64_t>& start = { 0, 0, 0 })
{
  SetExplicitPoints(b, part, std::move(xyz));
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims.data(), 3);
  part["cell_set/start"].set(start.data(), 3);
}

/// "single_type" cells of \c shape. Without cells the connectivity is a
/// typed empty leaf, and the shape is kept.
inline void SetSingleTypeCells(fides::OutputBuilder& b,
                               conduit::Node& part,
                               const std::string& shape,
                               std::vector<int64_t> connectivity)
{
  conduit::Node& cs = part["cell_set"];
  cs["type"] = "single_type";
  cs["shape"] = shape;
  cs["verts_per_cell"] = static_cast<conduit::int32>(
    fides::GetCellShapeNumberOfPoints(fides::ConvertStringToCellShape(shape)));
  b.BindBuffer(cs, "connectivity", WrapVec(std::move(connectivity)));
}

/// "explicit" cells. Without cells, every array is a typed empty leaf.
inline void SetExplicitCells(fides::OutputBuilder& b,
                             conduit::Node& part,
                             const std::vector<Cell>& cells)
{
  std::vector<uint8_t> types;
  std::vector<int32_t> counts;
  std::vector<int64_t> connectivity;
  for (const auto& cell : cells)
  {
    types.push_back(static_cast<uint8_t>(cell.Type));
    counts.push_back(static_cast<int32_t>(cell.Ids.size()));
    connectivity.insert(connectivity.end(), cell.Ids.begin(), cell.Ids.end());
  }
  conduit::Node& cs = part["cell_set"];
  cs["type"] = "explicit";
  b.BindBuffer(cs, "cell_types", WrapVec(std::move(types)));
  b.BindBuffer(cs, "number_of_vertices", WrapVec(std::move(counts)));
  b.BindBuffer(cs, "connectivity", WrapVec(std::move(connectivity)));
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

/// "polydata" cells, which must be in polydata order (verts, lines, polys,
/// strips). A kind without cells is left out (the partition has no cells of
/// that kind); without cells, the cell set has only its type.
inline void SetPolyDataCells(fides::OutputBuilder& b,
                             conduit::Node& part,
                             const std::vector<Cell>& cells)
{
  conduit::Node& cs = part["cell_set"];
  cs["type"] = "polydata";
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
      b.BindBuffer(cs[kind], "offsets", WrapVec(std::move(offsets)));
      b.BindBuffer(cs[kind], "connectivity", WrapVec(std::move(connectivity)));
    }
  }
}

/// Add field \c name to a partition. \c values may be typed empty (the cell
/// field of a partition without cells).
inline conduit::Node& AddField(fides::OutputBuilder& b,
                               conduit::Node& part,
                               const std::string& name,
                               fides::FieldAssociation association,
                               const fides::Buffer& values)
{
  conduit::Node& field = part["fields"].append();
  field["name"] = name;
  field["association"] = fides::FieldAssociationToString(association);
  b.BindBuffer(field, "values", values);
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
        (association.empty() || field["association"].as_string() == association))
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

/// The number of points of a data-set partition: of its coordinate system
/// (0 without one).
inline size_t NumberOfPoints(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  if (!part.has_child("coordinate_system"))
  {
    return 0;
  }
  const conduit::Node& cs = part["coordinate_system"];
  const std::string type = cs["type"].as_string();
  if (type == "uniform")
  {
    int64_t dims[3];
    fides::ReadInt64Triple(cs["dims"], dims);
    return static_cast<size_t>(std::max<int64_t>(dims[0] * dims[1] * dims[2], 0));
  }
  if (type == "rectilinear")
  {
    return fides::BufferFromNode(ir, cs, "x_values").NumValues *
      fides::BufferFromNode(ir, cs, "y_values").NumValues *
      fides::BufferFromNode(ir, cs, "z_values").NumValues;
  }
  if (type == "composite")
  {
    return fides::BufferFromNode(ir, cs, "x_values").NumValues;
  }
  return fides::BufferFromNode(ir, cs, "values").NumValues;
}

/// The points of a data-set partition: x, y, z of each.
inline std::vector<double> Points(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  std::vector<double> xyz;
  if (!part.has_child("coordinate_system"))
  {
    return xyz;
  }
  const conduit::Node& cs = part["coordinate_system"];
  const std::string type = cs["type"].as_string();
  if (type == "uniform")
  {
    int64_t dims[3];
    int64_t start[3] = { 0, 0, 0 };
    double origin[3];
    double spacing[3];
    fides::ReadInt64Triple(cs["dims"], dims);
    fides::ReadFloat64Triple(cs["origin"], origin);
    fides::ReadFloat64Triple(cs["spacing"], spacing);
    if (part.has_child("cell_set"))
    {
      fides::ReadCellSetStart(part["cell_set"], start);
    }
    for (int64_t k = 0; k < dims[2]; ++k)
    {
      for (int64_t j = 0; j < dims[1]; ++j)
      {
        for (int64_t i = 0; i < dims[0]; ++i)
        {
          const int64_t ijk[3] = { i, j, k };
          for (int c = 0; c < 3; ++c)
          {
            xyz.push_back(origin[c] + static_cast<double>(start[c] + ijk[c]) * spacing[c]);
          }
        }
      }
    }
    return xyz;
  }
  if (type == "rectilinear")
  {
    const auto x = LeafValues(ir, cs, "x_values");
    const auto y = LeafValues(ir, cs, "y_values");
    const auto z = LeafValues(ir, cs, "z_values");
    for (double zk : z)
    {
      for (double yj : y)
      {
        for (double xi : x)
        {
          xyz.insert(xyz.end(), { xi, yj, zk });
        }
      }
    }
    return xyz;
  }
  if (type == "composite")
  {
    const auto x = LeafValues(ir, cs, "x_values");
    const auto y = LeafValues(ir, cs, "y_values");
    const auto z = LeafValues(ir, cs, "z_values");
    for (size_t i = 0; i < x.size() && i < y.size() && i < z.size(); ++i)
    {
      xyz.insert(xyz.end(), { x[i], y[i], z[i] });
    }
    return xyz;
  }
  return LeafValues(ir, cs, "values");
}

/// The number of cells of a partition: of its cell set, or the cells of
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
  if (!part.has_child("cell_set"))
  {
    return 0;
  }
  const conduit::Node& cs = part["cell_set"];
  const std::string type = cs["type"].as_string();
  if (type == "structured")
  {
    int64_t dims[3];
    fides::ReadInt64Triple(cs["dims"], dims);
    size_t cells = 1;
    for (int64_t d : dims)
    {
      if (d < 1)
      {
        return 0;
      }
      cells *= static_cast<size_t>(d > 1 ? d - 1 : 1);
    }
    return cells;
  }
  if (type == "single_type")
  {
    const size_t n = fides::FlatBufferFromNode(ir, cs, "connectivity").NumValues;
    const size_t perCell = cs.has_child("verts_per_cell") ? cs["verts_per_cell"].to_uint64() : 0;
    return perCell > 0 ? n / perCell : 0;
  }
  if (type == "explicit")
  {
    return fides::BufferFromNode(ir, cs, "number_of_vertices").NumValues;
  }
  if (type == "polydata")
  {
    size_t cells = 0;
    for (const std::string kind : { "verts", "lines", "polys", "strips" })
    {
      if (cs.has_child(kind))
      {
        const size_t offsets = fides::FlatBufferFromNode(ir, cs[kind], "offsets").NumValues;
        cells += offsets > 0 ? offsets - 1 : 0;
      }
    }
    return cells;
  }
  return 0;
}

/// The cells of a single-type, explicit or polydata partition. Polydata
/// cells have the cell type a vtkPolyData gives them (from their kind and
/// number of points).
inline std::vector<Cell> Cells(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  std::vector<Cell> cells;
  if (!part.has_child("cell_set"))
  {
    return cells;
  }
  const conduit::Node& cs = part["cell_set"];
  const std::string type = cs["type"].as_string();
  if (type == "single_type")
  {
    const auto conn = LeafValues(ir, cs, "connectivity");
    const size_t perCell = cs["verts_per_cell"].to_uint64();
    const int shape = static_cast<int>(fides::ConvertStringToCellShape(cs["shape"].as_string()));
    for (size_t c = 0; perCell > 0 && c + perCell <= conn.size(); c += perCell)
    {
      Cell cell{ shape, {} };
      for (size_t v = c; v < c + perCell; ++v)
      {
        cell.Ids.push_back(static_cast<int64_t>(conn[v]));
      }
      cells.push_back(cell);
    }
  }
  else if (type == "explicit")
  {
    const auto counts = LeafValues(ir, cs, "number_of_vertices");
    const auto conn = LeafValues(ir, cs, "connectivity");
    std::vector<double> types;
    if (cs["cell_types"].has_child("constant"))
    {
      types.assign(counts.size(), cs["cell_types/value"].to_double());
    }
    else
    {
      types = LeafValues(ir, cs, "cell_types");
    }
    size_t at = 0;
    for (size_t c = 0; c < counts.size() && c < types.size(); ++c)
    {
      Cell cell{ static_cast<int>(types[c]), {} };
      for (size_t v = 0; v < static_cast<size_t>(counts[c]) && at < conn.size(); ++v)
      {
        cell.Ids.push_back(static_cast<int64_t>(conn[at++]));
      }
      cells.push_back(cell);
    }
  }
  else if (type == "polydata")
  {
    for (const std::string kind : { "verts", "lines", "polys", "strips" })
    {
      if (!cs.has_child(kind))
      {
        continue;
      }
      const auto offsets = LeafValues(ir, cs[kind], "offsets");
      const auto conn = LeafValues(ir, cs[kind], "connectivity");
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
        if (kind == "verts")
        {
          cell.Type = n == 1 ? static_cast<int>(fides::CellShape::Vertex) : PolyVertexType;
        }
        else if (kind == "lines")
        {
          cell.Type = n == 2 ? static_cast<int>(fides::CellShape::Line) : PolyLineType;
        }
        else if (kind == "strips")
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
    }
  }
  return cells;
}

/// What identifies a data-set partition after a round trip: its coordinate
/// and cell types, numbers of points and cells, smallest x, and every field
/// with values (in name order, so the order of the fields does not matter),
/// with its number of tuples and components and a weighted sum of its
/// values. Fields without values (the typed empty cell field of a partition
/// without cells) are left out.
inline std::string Signature(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  std::ostringstream os;
  if (part.has_child("cell_grid"))
  {
    os << "cell_grid ncells=" << NumberOfCells(ir, part);
    return os.str();
  }
  const std::string coordType =
    part.has_path("coordinate_system/type") ? part["coordinate_system/type"].as_string() : "none";
  const std::string cellType =
    part.has_path("cell_set/type") ? part["cell_set/type"].as_string() : "none";
  const auto points = Points(ir, part);
  double xmin = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < points.size(); i += 3)
  {
    xmin = std::min(xmin, points[i]);
  }
  os << coordType << "/" << cellType << " npts=" << NumberOfPoints(ir, part)
     << " ncells=" << NumberOfCells(ir, part) << " xmin=" << xmin;
  for (const std::string association : { "points", "cells", "whole_dataset" })
  {
    std::vector<std::string> entries;
    if (part.has_child("fields"))
    {
      for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
      {
        const conduit::Node& field = part["fields"][k];
        if (field["association"].as_string() != association)
        {
          continue;
        }
        const fides::Buffer values = fides::BufferFromNode(ir, field, "values");
        if (!values.IsValid())
        {
          continue;
        }
        const auto v = AsDoubles(values);
        const auto comps = static_cast<size_t>(values.NumComponents);
        double sum = 0.0;
        for (size_t i = 0; i < v.size(); ++i)
        {
          sum += v[i] * static_cast<double>(i / comps + 1) * static_cast<double>(i % comps + 1);
        }
        std::ostringstream entry;
        entry << field["name"].as_string() << ":" << values.NumValues << "x" << values.NumComponents
              << ":" << sum << ";";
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
