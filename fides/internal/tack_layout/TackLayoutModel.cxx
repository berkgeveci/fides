//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/tack_layout/TackLayoutModel.h>

#include <fides/DataSource.h>
#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/ArrayDescriptor.h>
#include <fides/internal/ReadPlan.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>

namespace fides
{
namespace datamodel
{

/// A named basis: a solver's nodes, per shape and order, in a data source of
/// its own (`bases`). Read once.
struct TackLayoutBasis
{
  std::string Name;
  std::string Source;
  std::string Identity;
  std::string Where;
  std::map<std::string, std::map<std::string, arrays::ArraySpec>> Nodes;
};

struct TackLayoutStatic
{
  /// A static variable's blocks (copies), by its read without the step.
  ReadResultMap Arrays;
  /// Its block count, (data source, variable).
  std::map<std::pair<std::string, std::string>, size_t> Counts;
  /// The named bases, by name, resolved on the first read that names one.
  std::map<std::string, TackLayoutBasis> Bases;
  bool BasesResolved = false;
};

namespace
{

using arrays::ArraySpec;
using arrays::Param;

/// Every error names the place in the schema (or the data) it is about.
[[noreturn]] void Fail(const std::string& where, const std::string& what)
{
  throw std::runtime_error(where + ": " + what);
}

std::string Join(const std::string& path, const std::string& child)
{
  return path.empty() ? child : path + "/" + child;
}

// --- Trees -------------------------------------------------------------------
//
// The schema's body and the attributes a pointer names are read into one kind
// of tree, a conduit::Node, so a slot or an entry parses the same way from
// either.

/// Copies a JSON value into \c out: objects to objects (member names taken
/// literally), arrays of numbers to numeric arrays, other arrays to lists.
void FromJson(const rapidjson::Value& value, conduit::Node& out)
{
  if (value.IsObject())
  {
    out.set(conduit::DataType::object());
    for (auto it = value.MemberBegin(); it != value.MemberEnd(); ++it)
    {
      FromJson(it->value, out.add_child(it->name.GetString()));
    }
  }
  else if (value.IsArray())
  {
    const auto array = value.GetArray();
    const bool numbers =
      !array.Empty() && std::all_of(array.begin(), array.end(), [](const rapidjson::Value& v) {
        return v.IsNumber();
      });
    if (numbers)
    {
      const bool integers = std::all_of(
        array.begin(), array.end(), [](const rapidjson::Value& v) { return v.IsInt64(); });
      if (integers)
      {
        std::vector<conduit::int64> values;
        for (const auto& v : array)
        {
          values.push_back(v.GetInt64());
        }
        out.set(values);
      }
      else
      {
        std::vector<conduit::float64> values;
        for (const auto& v : array)
        {
          values.push_back(v.GetDouble());
        }
        out.set(values);
      }
      return;
    }
    out.set(conduit::DataType::list());
    for (const auto& v : array)
    {
      FromJson(v, out.append());
    }
  }
  else if (value.IsString())
  {
    out.set(std::string(value.GetString()));
  }
  else if (value.IsBool())
  {
    out.set(static_cast<conduit::int64>(value.GetBool() ? 1 : 0));
  }
  else if (value.IsInt64())
  {
    out.set(static_cast<conduit::int64>(value.GetInt64()));
  }
  else if (value.IsNumber())
  {
    out.set(value.GetDouble());
  }
}

/// Whether \c node is a pointer into the data: `{"attribute": "path"}`.
/// A pointer may name the data source its attributes are in:
/// `{"attribute": "path", "data_source": "name"}`.
bool IsPointer(const conduit::Node& node)
{
  if (!node.dtype().is_object() || !node.has_child("attribute") ||
      !node["attribute"].dtype().is_string())
  {
    return false;
  }
  return node.number_of_children() == 1 ||
    (node.number_of_children() == 2 && node.has_child("data_source") &&
     node["data_source"].dtype().is_string());
}

/// The data source a pointer names, or "" (the reader's choice).
std::string PointerSource(const conduit::Node& pointer)
{
  return pointer.has_child("data_source") ? pointer["data_source"].as_string() : std::string();
}

/// Whether \c node is a list: a Conduit list, or an object whose children are
/// named 0, 1, ... (the flattened form of ADIOS2 attributes).
bool IsList(const conduit::Node& node)
{
  if (node.dtype().is_list())
  {
    return true;
  }
  if (!node.dtype().is_object() || node.number_of_children() == 0)
  {
    return false;
  }
  for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
  {
    if (!node.has_child(std::to_string(i)))
    {
      return false;
    }
  }
  return true;
}

/// The entries of a list, in order.
std::vector<const conduit::Node*> Items(const conduit::Node& node)
{
  std::vector<const conduit::Node*> result;
  for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
  {
    result.push_back(node.dtype().is_list() ? &node.child(i) : &node[std::to_string(i)]);
  }
  return result;
}

/// Loads the attributes at a path into a tree, from a data source ("" for the
/// loader's own); throws when there are none.
using Loader =
  std::function<void(const std::string& source, const std::string& path, conduit::Node& out)>;

/// Replaces every pointer under \c node with what it points to, which may
/// point further into the data.
void ResolvePointers(conduit::Node& node, const Loader& load, const std::string& where, int depth)
{
  if (depth > 16)
  {
    Fail(where, "pointers into the data nest too deep (a cycle?).");
  }
  if (IsPointer(node))
  {
    conduit::Node loaded;
    load(PointerSource(node), node["attribute"].as_string(), loaded);
    node.set(loaded);
    ResolvePointers(node, load, where, depth + 1);
    return;
  }
  if (node.dtype().is_object() || node.dtype().is_list())
  {
    for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
    {
      const std::string name =
        node.dtype().is_list() ? std::to_string(i) : node.child_names()[static_cast<size_t>(i)];
      ResolvePointers(node.child(i), load, Join(where, name), depth);
    }
  }
}

/// Replaces \c node, while it is a pointer, with what it points to (its entries'
/// own pointers are left for their own data sources), then each entry's pointers
/// with the loader of the entry's data source.
void ResolveEntries(conduit::Node& node,
                    const Loader& top,
                    const std::function<Loader(const conduit::Node&, const std::string&)>& loaderOf,
                    const std::string& where)
{
  for (int depth = 0; IsPointer(node); ++depth)
  {
    if (depth > 16)
    {
      Fail(where, "pointers into the data nest too deep (a cycle?).");
    }
    conduit::Node loaded;
    top(PointerSource(node), node["attribute"].as_string(), loaded);
    node.set(loaded);
  }
  if (!node.dtype().is_object() && !node.dtype().is_list())
  {
    return;
  }
  for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
  {
    const std::string name =
      node.dtype().is_list() ? std::to_string(i) : node.child_names()[static_cast<size_t>(i)];
    const std::string at = Join(where, name);
    ResolvePointers(node.child(i), loaderOf(node.child(i), at), at, 0);
  }
}

/// A string child, or "" when absent.
std::string OptionalString(const conduit::Node& node,
                           const std::string& key,
                           const std::string& where)
{
  if (!node.has_child(key))
  {
    return {};
  }
  if (!node[key].dtype().is_string())
  {
    Fail(Join(where, key), "must be a string.");
  }
  return node[key].as_string();
}

std::string RequiredString(const conduit::Node& node,
                           const std::string& key,
                           const std::string& where)
{
  const std::string value = OptionalString(node, key, where);
  if (value.empty())
  {
    Fail(where, "needs '" + key + "'.");
  }
  return value;
}

/// Checks that \c node has no keys but \c known.
void OnlyKeys(const conduit::Node& node,
              const std::set<std::string>& known,
              const std::string& where)
{
  for (const auto& key : node.child_names())
  {
    if (known.count(key) == 0)
    {
      Fail(where, "has no key '" + key + "'.");
    }
  }
}

/// A descriptor-style parameter: the name of a variable or numbers.
Param ParamOf(const conduit::Node& node, const std::string& where)
{
  Param param;
  if (node.dtype().is_string())
  {
    param.Variable = node.as_string();
    return param;
  }
  if (node.dtype().is_number())
  {
    conduit::Node values;
    node.to_float64_array(values);
    const conduit::float64_array array = values.value();
    for (conduit::index_t i = 0; i < array.number_of_elements(); ++i)
    {
      param.Literal.push_back(array[i]);
    }
  }
  if (!param.Present())
  {
    Fail(where, "must be numbers or the name of a variable.");
  }
  return param;
}

/// A yes-or-no key (`static`): absent is no; a number (JSON's true is 1) or
/// "true" or "false" (an attribute).
bool OptionalFlag(const conduit::Node& node, const std::string& key, const std::string& where)
{
  if (!node.has_child(key))
  {
    return false;
  }
  const conduit::Node& value = node[key];
  if (value.dtype().is_number() && value.dtype().number_of_elements() == 1)
  {
    return value.to_int64() != 0;
  }
  if (value.dtype().is_string() && (value.as_string() == "true" || value.as_string() == "false"))
  {
    return value.as_string() == "true";
  }
  Fail(Join(where, key), "must be true or false.");
}

// --- Slots -------------------------------------------------------------------

/// Where an array goes: one array (\c Whole: over all points, or all cells in
/// cell order), or one per cell entry (\c Blocks, \c PerBlock; an empty spec
/// for an entry without values).
struct Slot
{
  ArraySpec Whole;
  std::vector<ArraySpec> Blocks;
  bool PerBlock = false;

  bool Absent() const { return !this->PerBlock && this->Whole.Empty(); }
};

bool IsTemplate(const std::string& s)
{
  return s.find("{block}") != std::string::npos || s.find("{index}") != std::string::npos;
}

std::string Expand(std::string s, const std::string& block, size_t index)
{
  for (const auto& [key, value] : { std::make_pair(std::string("{block}"), block),
                                    std::make_pair(std::string("{index}"), std::to_string(index)) })
  {
    for (size_t at = s.find(key); at != std::string::npos; at = s.find(key, at + value.size()))
    {
      s.replace(at, key.size(), value);
    }
  }
  return s;
}

/// Variables named by a template, (data source, name): a block whose
/// variable is missing has no values there.
using Optional = std::set<std::pair<std::string, std::string>>;

/// Parses a slot: a string (one array, or a template giving each entry's),
/// an object with a kind (a descriptor) or a list (one per entry, in the
/// order of the cells).
Slot ParseSlot(const conduit::Node* node,
               const std::string& where,
               const std::vector<std::string>& blockNames,
               const std::string& source,
               Optional& optional)
{
  Slot slot;
  if (!node || node->dtype().is_empty())
  {
    return slot;
  }
  if (node->dtype().is_string() && IsTemplate(node->as_string()))
  {
    slot.PerBlock = true;
    for (size_t b = 0; b < blockNames.size(); ++b)
    {
      ArraySpec spec;
      spec.Kind = "stored";
      spec.Variable = Expand(node->as_string(), blockNames[b], b);
      spec.Path = where;
      optional.insert({ source, spec.Variable });
      slot.Blocks.push_back(std::move(spec));
    }
    return slot;
  }
  if (IsList(*node))
  {
    const auto items = Items(*node);
    if (items.size() != blockNames.size())
    {
      Fail(where,
           "has " + std::to_string(items.size()) + " entries; the cells have " +
             std::to_string(blockNames.size()) + " (one per cell entry, in order).");
    }
    slot.PerBlock = true;
    for (size_t b = 0; b < items.size(); ++b)
    {
      slot.Blocks.push_back(arrays::ParseArraySpec(*items[b], Join(where, std::to_string(b))));
    }
    return slot;
  }
  slot.Whole = arrays::ParseArraySpec(*node, where);
  return slot;
}

// --- Spaces, cells and parts -------------------------------------------------

struct SpaceInfo
{
  std::string Family; // H1, L2, points, cells
  int Order = -1;     // -1: not given
  bool PerCell = false;
  std::string Basis;
  std::string NodeOrder;
  /// A nodal basis's nodes: shape -> order -> slot (one array, or one per
  /// partition).
  std::map<std::string, std::map<std::string, ArraySpec>> Nodes;
  /// A named basis (`nodes` a name), and the identity the space expects of it
  /// (or, once resolved, the basis's own).
  std::string NodesName;
  std::string NodesIdentity;
  /// Where a named basis's nodes are read from (static); "" for the part's own.
  std::string NodesSource;

  /// Its values are on the points (or the geometry's nodes), not per cell.
  bool PointHeld() const { return this->Family == "H1" || this->Family == "points"; }
  /// Its values are the whole data set's (VTK's field data): any number.
  bool WholeDataSet() const { return this->Family == "whole_dataset"; }
  /// Exactly one value per point.
  bool OnePerPoint() const
  {
    return this->Family == "points" || (this->Family == "H1" && !this->PerCell && this->Order <= 1);
  }
  /// Exactly one value per cell.
  bool OnePerCell() const
  {
    return this->Family == "cells" || (this->Family == "L2" && !this->PerCell && this->Order == 0);
  }
};

/// A nodal basis's nodes: {shape: {order: array}}.
std::map<std::string, std::map<std::string, ArraySpec>> ParseNodes(const conduit::Node& nodes,
                                                                   const std::string& where)
{
  std::map<std::string, std::map<std::string, ArraySpec>> result;
  if (!nodes.dtype().is_object())
  {
    Fail(where, "must be an object, {shape: {order: array}}, or a basis's name.");
  }
  for (const auto& shape : nodes.child_names())
  {
    ConvertStringToCellShape(shape); // throws for an unknown shape
    const conduit::Node& perOrder = nodes[shape];
    if (!perOrder.dtype().is_object())
    {
      Fail(Join(where, shape), "must be an object: {order: array}.");
    }
    for (const auto& order : perOrder.child_names())
    {
      result[shape][order] =
        arrays::ParseArraySpec(perOrder[order], Join(Join(where, shape), order));
    }
  }
  return result;
}

SpaceInfo ParseSpace(const conduit::Node& node, const std::string& where)
{
  if (!node.dtype().is_object())
  {
    Fail(where, "must be an object with a 'family'.");
  }
  OnlyKeys(node, { "family", "order", "basis", "node_order", "nodes", "nodes_identity" }, where);
  SpaceInfo space;
  space.Family = RequiredString(node, "family", where);
  if (space.Family == "constant")
  {
    space.Family = "L2";
    space.Order = 0;
  }
  if (space.Family != "H1" && space.Family != "L2" && space.Family != "points" &&
      space.Family != "cells" && space.Family != "whole_dataset")
  {
    Fail(Join(where, "family"),
         "is '" + space.Family +
           "'; it is one of H1, L2, points, cells, whole_dataset (or constant).");
  }
  if (node.has_child("order"))
  {
    const conduit::Node& order = node["order"];
    if (order.dtype().is_string() && order.as_string() == "per_cell")
    {
      space.PerCell = true;
    }
    else if (order.dtype().is_number() && order.dtype().number_of_elements() == 1 &&
             order.to_float64() >= 0 && std::floor(order.to_float64()) == order.to_float64())
    {
      space.Order = static_cast<int>(order.to_int64());
    }
    else
    {
      Fail(Join(where, "order"), "must be a non-negative integer or \"per_cell\".");
    }
  }
  space.Basis = OptionalString(node, "basis", where);
  space.NodeOrder = OptionalString(node, "node_order", where);
  space.NodesIdentity = OptionalString(node, "nodes_identity", where);
  if (node.has_child("nodes"))
  {
    if (node["nodes"].dtype().is_string())
    {
      space.NodesName = node["nodes"].as_string(); // a named basis
    }
    else
    {
      space.Nodes = ParseNodes(node["nodes"], Join(where, "nodes"));
    }
  }
  if (!space.NodesIdentity.empty() && space.NodesName.empty())
  {
    Fail(Join(where, "nodes_identity"), "is given, but 'nodes' names no basis.");
  }
  return space;
}

/// Shapes whose cells have any number of points (vtkPolyData's kinds):
/// an entry of them has offsets and a flat connectivity.
bool VariableShape(const std::string& shape)
{
  return shape == "poly_vertex" || shape == "polyline" || shape == "polygon" ||
    shape == "triangle_strip";
}

enum class CellKind
{
  Fixed,      // one shape, connectivity (cells, corners)
  Mixed,      // VTK's cell types, offsets and connectivity
  Variable,   // cells of one kind and any size: offsets and connectivity
  Structured, // a grid's cells, implicit
  Boxes       // an AMR hierarchy's boxes, by cell index (hi inclusive) and level
};

struct Cells
{
  std::string Name;
  std::string Shape;
  std::string Source;
  std::string Where;
  CellKind Kind = CellKind::Fixed;
  int Corners = 0;
  ArraySpec Connectivity;
  ArraySpec CellTypes;
  ArraySpec Offsets;
  ArraySpec Ghosts;
  ArraySpec GlobalIds;
  Param Dims;
  Param Start;
  ArraySpec BoxLo;
  ArraySpec BoxHi;
  ArraySpec BoxLevel;
  Param GhostLayers;
  /// A structured grid of octree roots refined (`refined: {kind: octree,
  /// tree, level, key}`): its cells are the nodes, every one stored, in
  /// pre-order; `hidden` hides a node.
  bool Octree = false;
  ArraySpec Tree;
  ArraySpec NodeLevel;
  ArraySpec Key;
  ArraySpec Hidden;
  bool Static = false;
};

/// The geometry, or a field.
struct Part
{
  std::string Name;
  std::string Source;
  std::string Units;
  std::string Where;
  SpaceInfo Space;
  Slot Values;
  Slot Orders;
  Slot DofTable;
  Param NumPoints; // the geometry's, optional
  /// The geometry's: one per point (its first num_points values above order 1).
  ArraySpec Ghosts;
  ArraySpec GlobalIds;
  bool Static = false;
  /// An AMR field's components: "blocked" (a box's components one after
  /// another, as AMReX's) with their count, or interleaved (the default).
  bool Blocked = false;
  int Components = 0;
};

/// What the schema and the data say, resolved for one read.
/// A named set of the mesh: points by id, or cells or faces (a cell and its
/// local face) per cell entry, by the cell's index in its entry.
struct NamedSet
{
  std::string Name;
  std::string On; // points, cells, faces
  std::string SideOrder;
  std::string Source;
  std::string Where;
  ArraySpec Ids;
  Slot Cells;
  Slot Sides;
  bool Static = false;
};

struct Description
{
  /// A block-structured AMR hierarchy (`hierarchy: {kind: amr, ratios}`):
  /// its one cell entry holds boxes.
  bool Amr = false;
  Param Ratios;
  std::vector<Cells> CellEntries;
  Part Geometry;
  std::vector<Part> Fields;
  std::vector<NamedSet> Sets;
  Optional OptionalVariables;
};

Cells ParseCells(const conduit::Node& entry,
                 size_t index,
                 const std::string& where,
                 const std::string& source,
                 Optional& optional,
                 const std::set<std::string>& optionalKeys)
{
  if (!entry.dtype().is_object())
  {
    Fail(where, "must be an object with a 'shape'.");
  }
  OnlyKeys(entry,
           { "name",
             "shape",
             "connectivity",
             "cell_types",
             "offsets",
             "structured",
             "ghosts",
             "global_ids",
             "data_source",
             "static",
             "boxes",
             "ghost_layers",
             "refined",
             "hidden" },
           where);
  Cells cells;
  cells.Where = where;
  cells.Static = OptionalFlag(entry, "static", where);
  cells.Name = OptionalString(entry, "name", where);
  cells.Shape = RequiredString(entry, "shape", where);
  cells.Source =
    entry.has_child("data_source") ? RequiredString(entry, "data_source", where) : source;
  // A string slot may be a template naming the entry ({block}, {index}).
  auto slot = [&](const std::string& key) -> ArraySpec {
    if (!entry.has_child(key))
    {
      return {};
    }
    const conduit::Node& node = entry[key];
    if (node.dtype().is_string())
    {
      conduit::Node expanded;
      expanded.set(Expand(node.as_string(), cells.Name, index));
      ArraySpec spec = arrays::ParseArraySpec(expanded, Join(where, key));
      if (optionalKeys.count(key) > 0 && IsTemplate(node.as_string()))
      {
        optional.insert({ cells.Source, spec.Variable });
      }
      return spec;
    }
    return arrays::ParseArraySpec(node, Join(where, key));
  };
  cells.Ghosts = slot("ghosts");
  cells.GlobalIds = slot("global_ids");
  if (entry.has_child("boxes"))
  {
    // An AMR hierarchy's boxes: cell indices, hi inclusive (AMReX's and VTK's
    // convention), a level each; a 2D box's missing axis is lo 0, hi -1.
    const conduit::Node& boxes = entry["boxes"];
    const std::string at = Join(where, "boxes");
    if (!boxes.dtype().is_object() || !boxes.has_child("lo") || !boxes.has_child("hi"))
    {
      Fail(at, "must be an object with 'lo' and 'hi' (and 'level').");
    }
    OnlyKeys(boxes, { "lo", "hi", "level" }, at);
    if (cells.Shape != "hexahedron" && cells.Shape != "quad")
    {
      Fail(Join(where, "shape"), "is '" + cells.Shape + "'; boxes hold hexahedra or quads.");
    }
    cells.Kind = CellKind::Boxes;
    cells.BoxLo = arrays::ParseArraySpec(boxes["lo"], Join(at, "lo"));
    cells.BoxHi = arrays::ParseArraySpec(boxes["hi"], Join(at, "hi"));
    if (boxes.has_child("level"))
    {
      cells.BoxLevel = arrays::ParseArraySpec(boxes["level"], Join(at, "level"));
    }
    for (const auto* spec : { &cells.BoxLo, &cells.BoxHi, &cells.BoxLevel })
    {
      if (!spec->Empty() && !spec->IsStored())
      {
        Fail(spec->Path, "must be a variable: a box list is read whole.");
      }
    }
    if (entry.has_child("ghost_layers"))
    {
      cells.GhostLayers = ParamOf(entry["ghost_layers"], Join(where, "ghost_layers"));
    }
    for (const char* key :
         { "connectivity", "cell_types", "offsets", "structured", "ghosts", "global_ids" })
    {
      if (entry.has_child(key))
      {
        Fail(where, std::string("has boxes; they have no '") + key + "'.");
      }
    }
    return cells;
  }
  if (entry.has_child("ghost_layers"))
  {
    Fail(Join(where, "ghost_layers"), "is for boxes.");
  }
  if (entry.has_child("refined") && !entry.has_child("structured"))
  {
    Fail(Join(where, "refined"), "refines a structured grid of roots ('structured').");
  }
  if (entry.has_child("structured"))
  {
    const conduit::Node& grid = entry["structured"];
    const std::string at = Join(where, "structured");
    if (!grid.dtype().is_object() || !grid.has_child("dims"))
    {
      Fail(at, "must be an object with 'dims' (and an optional 'start').");
    }
    OnlyKeys(grid, { "dims", "start" }, at);
    cells.Kind = CellKind::Structured;
    cells.Dims = ParamOf(grid["dims"], Join(at, "dims"));
    if (entry.has_child("refined"))
    {
      // The roots' octrees: a node is its tree (root cell, x fastest), its
      // level (0 at the root) and its Morton key at that level.
      const conduit::Node& refined = entry["refined"];
      const std::string r = Join(where, "refined");
      if (!refined.dtype().is_object())
      {
        Fail(r, "must be an object: {kind: octree, tree, level, key}.");
      }
      OnlyKeys(refined, { "kind", "tree", "level", "key" }, r);
      const std::string kind = RequiredString(refined, "kind", r);
      if (kind != "octree")
      {
        Fail(Join(r, "kind"), "is '" + kind + "'; it is octree.");
      }
      if (cells.Shape != "hexahedron" && cells.Shape != "quad")
      {
        Fail(Join(where, "shape"), "is '" + cells.Shape + "'; octrees refine hexahedra or quads.");
      }
      for (const auto& [key, spec] : { std::make_pair("tree", &cells.Tree),
                                       std::make_pair("level", &cells.NodeLevel),
                                       std::make_pair("key", &cells.Key) })
      {
        if (!refined.has_child(key))
        {
          Fail(r, std::string("needs '") + key + "': one a node.");
        }
        *spec = arrays::ParseArraySpec(refined[key], Join(r, key));
      }
      cells.Octree = true;
      if (entry.has_child("hidden"))
      {
        cells.Hidden = arrays::ParseArraySpec(entry["hidden"], Join(where, "hidden"));
      }
    }
    else if (entry.has_child("hidden"))
    {
      Fail(Join(where, "hidden"), "is for an octree's nodes ('refined').");
    }
    if (grid.has_child("start"))
    {
      cells.Start = ParamOf(grid["start"], Join(at, "start"));
    }
    if (entry.has_child("connectivity") || entry.has_child("cell_types") ||
        entry.has_child("offsets"))
    {
      Fail(where, "has 'structured' cells; they have no connectivity, cell types or offsets.");
    }
    return cells;
  }
  if (VariableShape(cells.Shape))
  {
    cells.Kind = CellKind::Variable;
    cells.Offsets = slot("offsets");
    cells.Connectivity = slot("connectivity");
    if (cells.Offsets.Empty() || cells.Connectivity.Empty())
    {
      Fail(where,
           "has " + cells.Shape + " cells, of any size: they need 'offsets' and 'connectivity'.");
    }
    if (entry.has_child("cell_types"))
    {
      Fail(where, "has " + cells.Shape + " cells; 'cell_types' is for \"mixed\" cells.");
    }
    return cells;
  }
  if (cells.Shape == "mixed")
  {
    cells.Kind = CellKind::Mixed;
    cells.CellTypes = slot("cell_types");
    cells.Offsets = slot("offsets");
    cells.Connectivity = slot("connectivity");
    if (cells.CellTypes.Empty() || cells.Offsets.Empty() || cells.Connectivity.Empty())
    {
      Fail(where, "has mixed cells; they need 'cell_types', 'offsets' and 'connectivity'.");
    }
    return cells;
  }
  cells.Corners = GetCellShapeNumberOfPoints(ConvertStringToCellShape(cells.Shape));
  cells.Connectivity = slot("connectivity");
  if (cells.Connectivity.Empty())
  {
    Fail(where, "needs 'connectivity'.");
  }
  if (entry.has_child("cell_types") || entry.has_child("offsets"))
  {
    Fail(where, "has one shape; 'cell_types' and 'offsets' are for \"mixed\" cells.");
  }
  return cells;
}

std::vector<Cells> ParseCellEntries(const conduit::Node& node,
                                    const std::string& source,
                                    Optional& optional)
{
  std::vector<Cells> result;
  if (node.dtype().is_empty())
  {
    return result; // no cells (an empty node: a list without entries)
  }
  if (IsList(node))
  {
    const auto items = Items(node);
    for (size_t i = 0; i < items.size(); ++i)
    {
      result.push_back(
        ParseCells(*items[i], i, "cells/" + std::to_string(i), source, optional, {}));
    }
    return result;
  }
  if (node.dtype().is_object() && node.has_child("blocks"))
  {
    // The block list (each entry's name, shape and any of its own slots),
    // and what every entry adds by template.
    OnlyKeys(node, { "blocks", "each", "data_source", "static" }, "cells");
    const std::string from =
      node.has_child("data_source") ? RequiredString(node, "data_source", "cells") : source;
    if (!IsList(node["blocks"]))
    {
      Fail("cells/blocks", "must be a list of cell entries ({name, shape}).");
    }
    const conduit::Node* each = node.has_child("each") ? &node["each"] : nullptr;
    if (each && !each->dtype().is_object())
    {
      Fail("cells/each", "must be an object of slots.");
    }
    const auto items = Items(node["blocks"]);
    for (size_t i = 0; i < items.size(); ++i)
    {
      const std::string where = "cells/blocks/" + std::to_string(i);
      if (!items[i]->dtype().is_object())
      {
        Fail(where, "must be an object with a 'name' and a 'shape'.");
      }
      conduit::Node entry;
      entry.set(*items[i]);
      if (each)
      {
        for (const auto& key : each->child_names())
        {
          if (!entry.has_child(key))
          {
            entry[key].set((*each)[key]);
          }
        }
      }
      if (node.has_child("static") && !entry.has_child("static"))
      {
        entry["static"].set(node["static"]);
      }
      result.push_back(ParseCells(entry, i, where, from, optional, { "ghosts", "global_ids" }));
    }
    return result;
  }
  Fail("cells",
       "must be a list of cell entries, {blocks, each}, or a pointer into the data "
       "({\"attribute\": path}).");
}

Part ParsePart(const conduit::Node& node,
               const std::string& where,
               const std::string& source,
               const std::vector<std::string>& blockNames,
               bool isGeometry,
               Optional& optional)
{
  if (!node.dtype().is_object())
  {
    Fail(where, "must be an object.");
  }
  std::set<std::string> known = { "space",     "units",       "values", "orders",
                                  "dof_table", "data_source", "static" };
  if (isGeometry)
  {
    known.insert({ "num_points", "ghosts", "global_ids" });
  }
  else
  {
    known.insert({ "name", "components", "component_layout" });
  }
  OnlyKeys(node, known, where);
  Part part;
  part.Where = where;
  part.Source = source;
  if (!isGeometry)
  {
    part.Name = RequiredString(node, "name", where);
  }
  part.Units = OptionalString(node, "units", where);
  part.Static = OptionalFlag(node, "static", where);
  const std::string layout = OptionalString(node, "component_layout", where);
  if (!layout.empty() && layout != "blocked" && layout != "interleaved")
  {
    Fail(Join(where, "component_layout"), "is '" + layout + "'; it is blocked or interleaved.");
  }
  part.Blocked = layout == "blocked";
  if (node.has_child("components"))
  {
    const conduit::Node& c = node["components"];
    if (!c.dtype().is_number() || c.to_int64() < 1)
    {
      Fail(Join(where, "components"), "must be a positive integer.");
    }
    part.Components = static_cast<int>(c.to_int64());
  }
  if (part.Blocked && part.Components == 0)
  {
    Fail(where, "has blocked components; give 'components', how many.");
  }
  if (node.has_child("space"))
  {
    part.Space = ParseSpace(node["space"], Join(where, "space"));
  }
  else if (isGeometry)
  {
    part.Space.Family = "H1";
    part.Space.Order = 1;
  }
  else
  {
    Fail(where, "needs a 'space' ({\"family\": \"H1\", \"order\": 1} for point data).");
  }
  if (isGeometry && part.Space.Family != "H1")
  {
    Fail(Join(where, "space"), "is " + part.Space.Family + "; a geometry is H1.");
  }
  if (isGeometry && node.has_child("num_points"))
  {
    part.NumPoints = ParamOf(node["num_points"], Join(where, "num_points"));
  }
  // The points' ghost marks and global ids: one array over the points.
  for (auto [key, spec] :
       { std::make_pair("ghosts", &part.Ghosts), std::make_pair("global_ids", &part.GlobalIds) })
  {
    if (isGeometry && node.has_child(key))
    {
      if (IsList(node[key]) || (node[key].dtype().is_string() && IsTemplate(node[key].as_string())))
      {
        Fail(Join(where, key), "is one array over the points, not one per cell entry.");
      }
      *spec = arrays::ParseArraySpec(node[key], Join(where, key));
    }
  }
  auto slot = [&](const std::string& key) {
    return ParseSlot(
      node.has_child(key) ? &node[key] : nullptr, Join(where, key), blockNames, source, optional);
  };
  part.Values = slot("values");
  part.Orders = slot("orders");
  part.DofTable = slot("dof_table");
  if (part.Values.Absent())
  {
    Fail(where, "needs 'values'.");
  }
  const SpaceInfo& space = part.Space;
  if (space.WholeDataSet() &&
      (part.Values.PerBlock || !part.Orders.Absent() || !part.DofTable.Absent()))
  {
    Fail(where, "is the whole data set's: one array, without orders or a dof table.");
  }
  if (space.PointHeld() && part.Values.PerBlock)
  {
    Fail(Join(where, "values"),
         "is one per cell entry, but a " + space.Family +
           " field's values are on the points: "
           "give one array.");
  }
  if (!part.Orders.Absent() && !space.PerCell)
  {
    Fail(Join(where, "orders"), "is given, but the space's order is not \"per_cell\".");
  }
  if (space.PerCell && part.Orders.Absent())
  {
    Fail(where, "needs 'orders' (its space has an order per cell).");
  }
  if (!part.DofTable.Absent() && space.Family != "H1")
  {
    Fail(Join(where, "dof_table"), "is given, but only H1 has a dof table.");
  }
  return part;
}

/// The fields of a resolved `fields`: a list of entries, or an object keyed
/// by field name (a field's name is then its key).
std::vector<Part> ParseFields(const conduit::Node& node,
                              const std::string& source,
                              const std::vector<std::string>& blockNames,
                              const std::function<std::string(const conduit::Node&)>& sourceOf,
                              Optional& optional)
{
  std::vector<Part> result;
  if (node.dtype().is_empty())
  {
    return result;
  }
  if (IsList(node))
  {
    const auto items = Items(node);
    for (size_t i = 0; i < items.size(); ++i)
    {
      result.push_back(ParsePart(*items[i],
                                 "fields/" + std::to_string(i),
                                 sourceOf(*items[i]),
                                 blockNames,
                                 false,
                                 optional));
    }
    return result;
  }
  if (!node.dtype().is_object())
  {
    Fail("fields", "must be a list of fields, an object of them by name, or a pointer.");
  }
  for (const auto& name : node.child_names())
  {
    conduit::Node entry;
    entry.set(node[name]);
    if (!entry.dtype().is_object())
    {
      Fail("fields/" + name, "must be an object.");
    }
    if (!entry.has_child("name"))
    {
      entry["name"] = name;
    }
    result.push_back(
      ParsePart(entry, "fields/" + name, sourceOf(entry), blockNames, false, optional));
  }
  (void)source;
  return result;
}

NamedSet ParseSet(const conduit::Node& node,
                  const std::string& where,
                  const std::string& source,
                  const std::vector<std::string>& blockNames,
                  Optional& optional)
{
  if (!node.dtype().is_object())
  {
    Fail(where, "must be an object with a 'name' and 'on'.");
  }
  OnlyKeys(
    node, { "name", "on", "side_order", "ids", "cells", "sides", "data_source", "static" }, where);
  NamedSet set;
  set.Where = where;
  set.Source = source;
  set.Static = OptionalFlag(node, "static", where);
  set.Name = RequiredString(node, "name", where);
  set.On = RequiredString(node, "on", where);
  set.SideOrder = OptionalString(node, "side_order", where);
  if (set.On != "points" && set.On != "cells" && set.On != "faces")
  {
    Fail(Join(where, "on"), "is '" + set.On + "'; a set is on points, cells or faces.");
  }
  if (!set.SideOrder.empty() && set.SideOrder != "vtk" && set.SideOrder != "cgns")
  {
    Fail(Join(where, "side_order"), "is '" + set.SideOrder + "'; it is vtk or cgns.");
  }
  auto slot = [&](const std::string& key) {
    return ParseSlot(
      node.has_child(key) ? &node[key] : nullptr, Join(where, key), blockNames, source, optional);
  };
  if (set.On == "points")
  {
    if (!node.has_child("ids") || node.has_child("cells") || node.has_child("sides"))
    {
      Fail(where, "is a point set: it has 'ids' (and no 'cells' or 'sides').");
    }
    set.Ids = arrays::ParseArraySpec(node["ids"], Join(where, "ids"));
    return set;
  }
  if (node.has_child("ids"))
  {
    Fail(where,
         "is a " + set.On.substr(0, set.On.size() - 1) +
           " set: its members are 'cells' per cell entry, not 'ids'.");
  }
  set.Cells = slot("cells");
  if (set.Cells.Absent())
  {
    Fail(where, "needs 'cells', a cell's index in its entry, per cell entry.");
  }
  if (set.On == "faces")
  {
    set.Sides = slot("sides");
    if (set.Sides.Absent())
    {
      Fail(where, "is a face set: it needs 'sides', a local face per member.");
    }
  }
  else if (node.has_child("sides"))
  {
    Fail(where, "is a cell set: it has no 'sides'.");
  }
  if (!set.Cells.PerBlock && blockNames.size() > 1)
  {
    Fail(Join(where, "cells"), "is one array: give one per cell entry.");
  }
  return set;
}

fides::FieldAssociation AssociationOf(const SpaceInfo& space)
{
  if (space.WholeDataSet())
  {
    return fides::FieldAssociation::WholeDataSet;
  }
  return space.PointHeld() ? fides::FieldAssociation::Points : fides::FieldAssociation::Cells;
}

// --- Reads -------------------------------------------------------------------

/// A copy of \c array in memory of its own: a static array outlives the step
/// it came from, and a Conduit node's or ADIOS2's inline engine's memory
/// need not. Device memory is kept as it is.
fides::RawArray OwnCopy(const fides::RawArray& array)
{
  if (array.Space != fides::MemorySpace::Host || !array.Data)
  {
    return array;
  }
  const size_t bytes =
    array.NumValues * static_cast<size_t>(array.NumComponents) * SizeOfDataType(array.Type);
  std::shared_ptr<void> data(new char[bytes], [](void* p) { delete[] static_cast<char*>(p); });
  std::memcpy(data.get(), array.Data.get(), bytes);
  return fides::RawArray(std::move(data), array.NumValues, array.NumComponents, array.Type);
}

/// The variables one read needs, their blocks in the file, and the read.
/// Every variable has one block per partition, or one block for all of
/// them (a whole grid's origin, say), which every partition shares.
///
/// A variable only static parts use is read once and kept (\c TackLayoutStatic,
/// by data source, variable and block selection); later reads take it from
/// there without asking the data source, which need not have it any more.
class Reads
{
public:
  using Key = std::pair<std::string, std::string>; // data source, variable

  explicit Reads(TackLayoutStatic* kept)
    : Kept(kept)
  {
  }

  /// Notes that \c variable of \c source is used, by a static part or not;
  /// returns its block count (0 when the source does not have it).
  size_t Use(fides::io::DataSource& source,
             const std::string& sourceName,
             const std::string& variable,
             bool isStatic)
  {
    const Key key{ sourceName, variable };
    Usage& usage = this->Uses[key];
    usage.Dynamic = usage.Dynamic || !isStatic;
    if (usage.Count && !(usage.Dynamic && usage.CountKept))
    {
      return *usage.Count;
    }
    if (!usage.Dynamic && this->Kept)
    {
      auto kept = this->Kept->Counts.find(key);
      if (kept != this->Kept->Counts.end())
      {
        usage.Count = kept->second;
        usage.CountKept = true;
        return *usage.Count;
      }
    }
    usage.Count = source.GetNumberOfBlocks(variable);
    usage.CountKept = false;
    return *usage.Count;
  }

  /// The partitions: the most blocks a variable has (1 when none has more,
  /// or when no variable is read).
  size_t Blocks() const
  {
    size_t n = 1;
    for (const auto& u : this->Uses)
    {
      n = std::max(n, *u.second.Count);
    }
    return n;
  }

  void Check() const
  {
    const size_t n = this->Blocks();
    for (const auto& [key, usage] : this->Uses)
    {
      const size_t count = *usage.Count;
      // 0: a template's variable that is not there, left out.
      if (count != n && count != 1 && count != 0)
      {
        throw std::runtime_error("variable '" + key.second + "' of data source '" + key.first +
                                 "' has " + std::to_string(count) + " blocks, but others have " +
                                 std::to_string(n) +
                                 "; a variable has one block per partition, or one for all.");
      }
    }
  }

  void Execute(const std::unordered_map<std::string, std::string>& paths,
               DataSourcesType& sources,
               const fides::metadata::MetaData& selections)
  {
    const size_t n = this->Blocks();
    std::vector<ReadRequest> requests;
    std::vector<ReadRequest> firstStatic;
    for (const auto& [key, usage] : this->Uses)
    {
      const size_t count = *usage.Count;
      if (count == 0)
      {
        continue;
      }
      const bool isStatic = !usage.Dynamic && this->Kept;
      ReadRequest req;
      req.DataSourceName = key.first;
      req.VariableName = key.second;
      req.IsVector = fides::io::IsVector::Auto;
      req.MultiBlock = false;
      req.Selection = SelectionKey::From(selections, isStatic);
      if (n > 1 && count == 1)
      {
        // Shared by every partition: read whole, whatever blocks are selected.
        req.Selection.HasBlockSelection = false;
        req.Selection.BlockSelection.clear();
        this->Shared.insert(key);
      }
      this->Requests[key] = req;
      if (isStatic)
      {
        this->StaticKeys.insert(key);
        if (this->Kept->Arrays.count(req) == 0)
        {
          firstStatic.push_back(req);
        }
        continue;
      }
      requests.push_back(req);
    }
    // Static variables not kept yet: read now and completed (an ADIOS2 read
    // is deferred to the end of the step otherwise), then copied and kept.
    if (!firstStatic.empty())
    {
      const auto read = ReadPlan::Execute(firstStatic, paths, sources, selections);
      std::set<std::string> used;
      for (const auto& req : firstStatic)
      {
        used.insert(req.DataSourceName);
      }
      for (const auto& name : used)
      {
        sources.at(name)->DoAllReads();
      }
      for (const auto& req : firstStatic)
      {
        std::vector<fides::RawArray> copies;
        for (const auto& block : read.at(req))
        {
          copies.push_back(OwnCopy(block));
        }
        this->Kept->Arrays.emplace(req, std::move(copies));
        this->Kept->Counts[{ req.DataSourceName, req.VariableName }] =
          *this->Uses.at({ req.DataSourceName, req.VariableName }).Count;
      }
    }
    this->Results = ReadPlan::Execute(requests, paths, sources, selections);
    // The reads are completed now, not at the end of the step: numbers in the
    // data (a grid's dims, a descriptor's origin) are read here.
    std::set<std::string> used;
    for (const auto& req : requests)
    {
      used.insert(req.DataSourceName);
    }
    for (const auto& name : used)
    {
      sources.at(name)->DoAllReads();
    }
    for (const auto& key : this->StaticKeys)
    {
      const ReadRequest& req = this->Requests.at(key);
      this->Results[req] = this->Kept->Arrays.at(req);
    }
    this->Partitions = this->Requests.empty() ? 1 : 0;
    bool first = true;
    for (const auto& [key, req] : this->Requests)
    {
      if (this->Shared.count(key) > 0)
      {
        continue;
      }
      const size_t got = this->Results.at(req).size();
      if (!first && got != this->Partitions)
      {
        throw std::runtime_error("variable '" + key.second + "' gave " + std::to_string(got) +
                                 " blocks where others gave " + std::to_string(this->Partitions) +
                                 ".");
      }
      this->Partitions = got;
      first = false;
    }
  }

  const fides::RawArray& Get(const std::string& source, const std::string& variable, size_t j) const
  {
    const Key key{ source, variable };
    auto req = this->Requests.find(key);
    if (req == this->Requests.end())
    {
      throw std::runtime_error("variable '" + variable + "' of data source '" + source +
                               "' was not read.");
    }
    const auto& blocks = this->Results.at(req->second);
    const size_t at = this->Shared.count(key) > 0 ? 0 : j;
    if (at >= blocks.size())
    {
      throw std::runtime_error("variable '" + variable + "' has no block " + std::to_string(at) +
                               ".");
    }
    return blocks[at];
  }

  size_t Partitions = 0;

private:
  struct Usage
  {
    bool Dynamic = false;        // a part that is not static uses it
    std::optional<size_t> Count; // its blocks
    bool CountKept = false;      // the count is the static read's
  };

  TackLayoutStatic* Kept;
  std::map<Key, Usage> Uses;
  std::map<Key, ReadRequest> Requests;
  std::set<Key> Shared;
  std::set<Key> StaticKeys;
  ReadResultMap Results;
};

/// A partition's view of \c tuples tuples of \c array from tuple \c start,
/// sharing its memory.
fides::RawArray Slice(const fides::RawArray& array, size_t start, size_t tuples)
{
  const size_t bytes =
    start * static_cast<size_t>(array.NumComponents) * SizeOfDataType(array.Type);
  std::shared_ptr<void> data(array.Data, static_cast<char*>(array.Data.get()) + bytes);
  return fides::RawArray(std::move(data), tuples, array.NumComponents, array.Type, array.Space);
}

std::vector<double> ParamValues(const Param& param, const arrays::BlockOf& block)
{
  if (!param.Variable.empty())
  {
    return arrays::ToDoubles(block(param.Variable));
  }
  return param.Literal;
}

std::vector<conduit::int64> Triple(const Param& param,
                                   const arrays::BlockOf& block,
                                   conduit::int64 fallback,
                                   const std::string& where)
{
  if (!param.Present())
  {
    return { fallback, fallback, fallback };
  }
  const auto values = ParamValues(param, block);
  if (values.empty() || values.size() > 3)
  {
    Fail(where, "must have 1 to 3 values.");
  }
  std::vector<conduit::int64> result(3, fallback);
  for (size_t i = 0; i < values.size(); ++i)
  {
    if (std::floor(values[i]) != values[i])
    {
      Fail(where, "must be integers.");
    }
    result[i] = static_cast<conduit::int64>(values[i]);
  }
  return result;
}

/// How many functions the space of order \c p on \c shape has (Tack's: Q_p on
/// lines, quadrilaterals and hexahedra, P_p on triangles and tetrahedra, their
/// product on a wedge); 0 for a shape not checked: a vertex, a polygon, and a
/// pyramid, whose count depends on the basis (Tack's 18 nodes at order 2, as
/// VTK's; Bergot's 14 for a producer's nodal basis).
size_t NodalCount(const std::string& shape, size_t p)
{
  if (shape == "line")
  {
    return p + 1;
  }
  if (shape == "quad")
  {
    return (p + 1) * (p + 1);
  }
  if (shape == "hexahedron")
  {
    return (p + 1) * (p + 1) * (p + 1);
  }
  if (shape == "triangle")
  {
    return (p + 1) * (p + 2) / 2;
  }
  if (shape == "tetrahedron")
  {
    return (p + 1) * (p + 2) * (p + 3) / 6;
  }
  if (shape == "wedge")
  {
    return (p + 1) * (p + 1) * (p + 2) / 2;
  }
  return 0;
}

/// The values of \c parent[key] in the IR (a leaf or a descriptor), and how
/// many components a tuple has.
std::pair<size_t, size_t> ValuesIn(const conduit::Node& parent, const std::string& key)
{
  if (fides::IsArrayDescriptor(parent, key))
  {
    const conduit::Node& d = parent[key];
    const size_t tuples = static_cast<size_t>(d["num_tuples"].to_int64());
    const size_t components =
      d.has_child("num_components") ? static_cast<size_t>(d["num_components"].to_int64()) : 1;
    return { tuples * components, components };
  }
  const size_t values = static_cast<size_t>(parent[key].dtype().number_of_elements());
  const std::string width = key + "_num_components";
  const size_t components =
    parent.has_child(width) ? static_cast<size_t>(parent[width].to_int64()) : 1;
  return { values, components };
}

/// A block's AMR boxes: cell indices, hi inclusive, three a box; a level each.
struct BoxList
{
  std::vector<conduit::int64> Lo;
  std::vector<conduit::int64> Hi;
  std::vector<conduit::int64> Level;
};

/// Whole numbers from \c array, or an error at \c where.
std::vector<conduit::int64> Integers(const fides::RawArray& array, const std::string& where)
{
  std::vector<conduit::int64> result;
  for (double v : arrays::ToDoubles(array))
  {
    if (std::floor(v) != v)
    {
      Fail(where, "must hold integers.");
    }
    result.push_back(static_cast<conduit::int64>(v));
  }
  return result;
}

/// Every block's boxes, whatever blocks are selected (the hierarchy is all of
/// them, and small), read and completed now; kept for a static entry.
std::vector<BoxList> ReadBoxes(const Cells& entry,
                               const std::unordered_map<std::string, std::string>& paths,
                               DataSourcesType& sources,
                               const fides::metadata::MetaData& selections,
                               TackLayoutStatic& kept)
{
  std::vector<const ArraySpec*> specs{ &entry.BoxLo, &entry.BoxHi };
  if (!entry.BoxLevel.Empty())
  {
    specs.push_back(&entry.BoxLevel);
  }
  std::vector<ReadRequest> requests;
  std::vector<ReadRequest> toRead;
  for (const auto* spec : specs)
  {
    ReadRequest req;
    req.DataSourceName = entry.Source;
    req.VariableName = spec->Variable;
    req.IsVector = fides::io::IsVector::Auto;
    req.MultiBlock = false;
    req.Selection = SelectionKey::From(selections, entry.Static);
    req.Selection.HasBlockSelection = false;
    req.Selection.BlockSelection.clear();
    requests.push_back(req);
    if (!entry.Static || kept.Arrays.count(req) == 0)
    {
      toRead.push_back(req);
    }
  }
  ReadResultMap got;
  if (!toRead.empty())
  {
    got = ReadPlan::Execute(toRead, paths, sources, selections);
    sources.at(entry.Source)->DoAllReads();
    if (entry.Static)
    {
      for (const auto& req : toRead)
      {
        std::vector<fides::RawArray> copies;
        for (const auto& block : got.at(req))
        {
          copies.push_back(OwnCopy(block));
        }
        kept.Arrays.emplace(req, std::move(copies));
      }
    }
  }
  for (const auto& req : requests)
  {
    if (got.count(req) == 0)
    {
      got[req] = kept.Arrays.at(req);
    }
  }
  const std::string at = Join(entry.Where, "boxes");
  const auto& lo = got.at(requests[0]);
  const auto& hi = got.at(requests[1]);
  const auto* level = requests.size() > 2 ? &got.at(requests[2]) : nullptr;
  if (lo.size() != hi.size() || (level && level->size() != lo.size()))
  {
    Fail(at, "lo, hi and level have different numbers of blocks.");
  }
  std::vector<BoxList> result;
  for (size_t b = 0; b < lo.size(); ++b)
  {
    BoxList list;
    list.Lo = Integers(lo[b], Join(at, "lo"));
    list.Hi = Integers(hi[b], Join(at, "hi"));
    if (list.Lo.size() % 3 != 0 || list.Lo.size() != list.Hi.size())
    {
      Fail(at,
           "lo and hi have three numbers a box, for as many boxes (block " + std::to_string(b) +
             ").");
    }
    const size_t n = list.Lo.size() / 3;
    list.Level =
      level ? Integers((*level)[b], Join(at, "level")) : std::vector<conduit::int64>(n, 0);
    if (list.Level.size() != n)
    {
      Fail(Join(at, "level"),
           "has " + std::to_string(list.Level.size()) + " levels for " + std::to_string(n) +
             " boxes (block " + std::to_string(b) + ").");
    }
    for (size_t k = 0; k < 3 * n; ++k)
    {
      const bool missing = list.Lo[k] == 0 && list.Hi[k] == -1; // a 2D box's third axis
      if (list.Hi[k] < list.Lo[k] && !missing)
      {
        Fail(at,
             "box " + std::to_string(k / 3) + " of block " + std::to_string(b) +
               " has hi below lo (hi is inclusive; a missing axis is lo 0, hi -1).");
      }
    }
    for (auto l : list.Level)
    {
      if (l < 0)
      {
        Fail(Join(at, "level"), "has a negative level.");
      }
    }
    result.push_back(std::move(list));
  }
  return result;
}

// --- The model ---------------------------------------------------------------

/// Everything one read needs: the description resolved from the schema and
/// the data, and the variables it reads.
struct TackLayoutRead
{
  explicit TackLayoutRead(TackLayoutStatic* kept)
    : Variables(kept)
  {
  }

  Description What;
  Reads Variables;
};

/// Resolves the schema's pointers with the data sources' attributes and
/// parses the result, then sizes the reads. The sources must be open.
void Resolve(const TackLayoutModel& model,
             DataSourcesType& sources,
             TackLayoutRead& out,
             const std::set<std::string>* selectedFields)
{
  auto sourceNamed = [&](const std::string& name) -> fides::io::DataSource& {
    auto it = sources.find(name);
    if (it == sources.end() || !it->second)
    {
      throw std::runtime_error("unknown data source '" + name + "'.");
    }
    return *it->second;
  };
  auto loaderFor = [&](const std::string& sourceName) -> Loader {
    return [&, sourceName](const std::string& named, const std::string& path, conduit::Node& node) {
      const std::string& from = named.empty() ? sourceName : named;
      if (!sourceNamed(from).ReadAttributeTree(path, node))
      {
        throw std::runtime_error("the data source '" + from + "' has no attribute '" + path +
                                 "', which the schema points to.");
      }
    };
  };
  // A part's data source: its own, else \c fallback (a list's, else the
  // first). A pointer naming one counts: what it loads reads from there.
  auto partSource =
    [&](const conduit::Node& node, const std::string& where, const std::string& fallback) {
      return node.dtype().is_object() && node.has_child("data_source")
        ? RequiredString(node, "data_source", where)
        : fallback;
    };

  Description& what = out.What;
  Optional& optional = what.OptionalVariables;
  TackLayoutStatic& kept = *model.Static;

  // Cells first: their entries name the blocks every per-block slot follows.
  conduit::Node cells;
  cells.set(model.Schema["cells"]);
  const std::string cellsSource = partSource(cells, "cells", model.DefaultSource);
  ResolvePointers(cells, loaderFor(cellsSource), "cells", 0);
  what.CellEntries = ParseCellEntries(cells, cellsSource, optional);
  std::vector<std::string> blockNames;
  for (size_t b = 0; b < what.CellEntries.size(); ++b)
  {
    blockNames.push_back(what.CellEntries[b].Name.empty() ? std::to_string(b)
                                                          : what.CellEntries[b].Name);
  }

  conduit::Node geometry;
  geometry.set(model.Schema["geometry"]);
  const std::string geometrySource = partSource(geometry, "geometry", model.DefaultSource);
  ResolvePointers(geometry, loaderFor(geometrySource), "geometry", 0);
  what.Geometry = ParsePart(geometry, "geometry", geometrySource, blockNames, true, optional);

  // A hierarchy: block-structured AMR, its one cell entry the boxes.
  const bool boxes = std::any_of(what.CellEntries.begin(),
                                 what.CellEntries.end(),
                                 [](const Cells& c) { return c.Kind == CellKind::Boxes; });
  if (model.Schema.has_child("hierarchy"))
  {
    conduit::Node hierarchy;
    hierarchy.set(model.Schema["hierarchy"]);
    ResolvePointers(hierarchy, loaderFor(model.DefaultSource), "hierarchy", 0);
    if (!hierarchy.dtype().is_object())
    {
      Fail("hierarchy", "must be an object: {kind: amr, ratios}.");
    }
    OnlyKeys(hierarchy, { "kind", "ratios" }, "hierarchy");
    const std::string kind = RequiredString(hierarchy, "kind", "hierarchy");
    if (kind != "amr")
    {
      Fail("hierarchy/kind", "is '" + kind + "'; it is amr.");
    }
    if (what.CellEntries.size() != 1 || !boxes)
    {
      Fail("hierarchy", "is AMR: 'cells' is one entry with 'boxes'.");
    }
    what.Amr = true;
    if (hierarchy.has_child("ratios"))
    {
      what.Ratios = ParamOf(hierarchy["ratios"], "hierarchy/ratios");
    }
  }
  else if (boxes)
  {
    Fail("cells", "has boxes; give the 'hierarchy' ({kind: amr, ratios}).");
  }
  if (what.Geometry.Space.Order > 1 || !what.Geometry.DofTable.Absent())
  {
    if (what.Amr)
    {
      Fail("geometry", "is level 0's lattice under AMR: H1 of order 1, a uniform descriptor.");
    }
  }
  if (what.Amr && (!what.Geometry.Ghosts.Empty() || !what.Geometry.GlobalIds.Empty()))
  {
    Fail("geometry", "is level 0's lattice under AMR: it has no ghosts or global ids.");
  }

  // A pointer to a list (fields, sets, bases) is read from the data source it
  // names, else the first; each entry's own pointers from the entry's data
  // source, which defaults to the list's.
  auto entryLoaderFrom = [&](const std::string& listSource) {
    return [&, listSource](const conduit::Node& entry, const std::string& where) {
      return loaderFor(partSource(entry, where, listSource));
    };
  };
  conduit::Node fields;
  fields.set(model.Schema["fields"]);
  const std::string fieldsSource = partSource(fields, "fields", model.DefaultSource);
  if (IsPointer(fields) && fields.has_child("data_source"))
  {
    fields.remove("data_source");
  }
  ResolveEntries(fields, loaderFor(fieldsSource), entryLoaderFrom(fieldsSource), "fields");
  what.Fields = ParseFields(
    fields,
    fieldsSource,
    blockNames,
    [&](const conduit::Node& entry) { return partSource(entry, "fields", fieldsSource); },
    optional);
  if (selectedFields)
  {
    what.Fields.erase(
      std::remove_if(what.Fields.begin(),
                     what.Fields.end(),
                     [&](const Part& f) { return selectedFields->count(f.Name) == 0; }),
      what.Fields.end());
  }

  // Named bases: resolved on the first read that names one, then kept.
  std::vector<Part*> parts{ &what.Geometry };
  for (auto& field : what.Fields)
  {
    parts.push_back(&field);
  }
  const bool named = std::any_of(
    parts.begin(), parts.end(), [](const Part* p) { return !p->Space.NodesName.empty(); });
  if (named && !kept.BasesResolved)
  {
    if (!model.Schema.has_child("bases"))
    {
      Fail("bases", "is not given, but a space names a basis.");
    }
    conduit::Node bases;
    bases.set(model.Schema["bases"]);
    const std::string basesSource = partSource(bases, "bases", model.DefaultSource);
    if (IsPointer(bases) && bases.has_child("data_source"))
    {
      bases.remove("data_source");
    }
    ResolveEntries(bases, loaderFor(basesSource), entryLoaderFrom(basesSource), "bases");
    std::vector<std::pair<std::string, const conduit::Node*>> entries;
    if (IsList(bases))
    {
      const auto items = Items(bases);
      for (size_t i = 0; i < items.size(); ++i)
      {
        entries.emplace_back("bases/" + std::to_string(i), items[i]);
      }
    }
    else if (bases.dtype().is_object())
    {
      for (const auto& name : bases.child_names())
      {
        entries.emplace_back("bases/" + name, &bases[name]);
      }
    }
    else
    {
      Fail("bases", "must be a list of bases, an object of them by name, or a pointer.");
    }
    for (const auto& [where, entry] : entries)
    {
      if (!entry->dtype().is_object())
      {
        Fail(where, "must be an object with a 'name' and 'nodes'.");
      }
      OnlyKeys(*entry, { "name", "data_source", "identity", "nodes" }, where);
      TackLayoutBasis basis;
      basis.Where = where;
      basis.Name = entry->has_child("name") ? RequiredString(*entry, "name", where)
                                            : where.substr(std::string("bases/").size());
      basis.Source = partSource(*entry, where, basesSource);
      sourceNamed(basis.Source); // an unknown source is an error here
      basis.Identity = OptionalString(*entry, "identity", where);
      if (!entry->has_child("nodes"))
      {
        Fail(where, "needs 'nodes': {shape: {order: array}}.");
      }
      basis.Nodes = ParseNodes((*entry)["nodes"], Join(where, "nodes"));
      if (!kept.Bases.emplace(basis.Name, basis).second)
      {
        Fail(where, "names basis '" + basis.Name + "' again.");
      }
    }
    kept.BasesResolved = true;
  }
  for (Part* part : parts)
  {
    SpaceInfo& space = part->Space;
    if (space.NodesName.empty())
    {
      continue;
    }
    const std::string at = Join(Join(part->Where, "space"), "nodes");
    auto found = kept.Bases.find(space.NodesName);
    if (found == kept.Bases.end())
    {
      Fail(at, "names basis '" + space.NodesName + "', which 'bases' does not define.");
    }
    const TackLayoutBasis& basis = found->second;
    if (!space.NodesIdentity.empty() && space.NodesIdentity != basis.Identity)
    {
      Fail(Join(Join(part->Where, "space"), "nodes_identity"),
           "expects basis '" + basis.Name + "' to be '" + space.NodesIdentity + "', but " +
             basis.Where + " defines it as '" + basis.Identity + "'.");
    }
    space.Nodes = basis.Nodes;
    space.NodesSource = basis.Source;
    space.NodesIdentity = basis.Identity;
  }

  // AMR fields: values on every box's cells or points, end to end in box
  // order (a box's grown by its ghost layers), one array a partition.
  const bool octree = std::any_of(
    what.CellEntries.begin(), what.CellEntries.end(), [](const Cells& c) { return c.Octree; });
  if (octree && what.CellEntries.size() != 1)
  {
    Fail("cells", "refines its roots into octrees: it is one entry.");
  }
  for (const auto& field : what.Fields)
  {
    const SpaceInfo& space = field.Space;
    if (octree && !space.WholeDataSet() &&
        !(space.Family == "cells" || (space.Family == "L2" && space.Order <= 0 && !space.PerCell)))
    {
      Fail(field.Where, "is on an octree's nodes: cell data (L2 of order 0, cells), one a node.");
    }
    if (!what.Amr)
    {
      if (field.Blocked)
      {
        Fail(Join(field.Where, "component_layout"), "is for AMR fields, a box's at a time.");
      }
      continue;
    }
    if (space.WholeDataSet())
    {
      continue;
    }
    const bool simple = space.Family == "points" || space.Family == "cells" ||
      (space.Family == "H1" && space.Order <= 1 && !space.PerCell) ||
      (space.Family == "L2" && space.Order <= 0 && !space.PerCell);
    if (!simple || !field.Orders.Absent() || !field.DofTable.Absent() || field.Values.PerBlock)
    {
      Fail(field.Where,
           "is an AMR field: point data (H1 of order 1, points) or cell data (L2 of order 0, "
           "cells), one array a partition.");
    }
  }

  // Sets: a list, an object keyed by name, or a pointer to either.
  if (model.Schema.has_child("sets"))
  {
    conduit::Node sets;
    sets.set(model.Schema["sets"]);
    const std::string setsSource = partSource(sets, "sets", model.DefaultSource);
    if (IsPointer(sets) && sets.has_child("data_source"))
    {
      sets.remove("data_source");
    }
    ResolveEntries(sets, loaderFor(setsSource), entryLoaderFrom(setsSource), "sets");
    std::vector<std::pair<std::string, conduit::Node>> entries;
    if (IsList(sets))
    {
      const auto items = Items(sets);
      for (size_t i = 0; i < items.size(); ++i)
      {
        conduit::Node entry;
        entry.set(*items[i]);
        entries.emplace_back("sets/" + std::to_string(i), entry);
      }
    }
    else if (sets.dtype().is_object())
    {
      for (const auto& name : sets.child_names())
      {
        conduit::Node entry;
        entry.set(sets[name]);
        if (entry.dtype().is_object() && !entry.has_child("name"))
        {
          entry["name"] = name;
        }
        entries.emplace_back("sets/" + name, entry);
      }
    }
    else if (!sets.dtype().is_empty())
    {
      Fail("sets", "must be a list of sets, an object of them by name, or a pointer.");
    }
    for (auto& [where, entry] : entries)
    {
      what.Sets.push_back(
        ParseSet(entry, where, partSource(entry, where, setsSource), blockNames, optional));
    }
    if (what.Amr && !what.Sets.empty())
    {
      Fail("sets", "are not read for an AMR hierarchy yet.");
    }
    if (octree && !what.Sets.empty())
    {
      Fail("sets", "are not read for octrees yet.");
    }
  }

  // The variables: a template's missing variable leaves its block without
  // values; any other missing variable is an error.
  auto use =
    [&](const std::string& source, ArraySpec& spec, const std::string& what_, bool isStatic) {
      if (spec.Empty())
      {
        return;
      }
      std::vector<std::string> variables;
      spec.CollectVariables(variables);
      for (const auto& variable : variables)
      {
        if (out.Variables.Use(sourceNamed(source), source, variable, isStatic) > 0)
        {
          continue;
        }
        if (spec.IsStored() && optional.count({ source, variable }) > 0)
        {
          spec = ArraySpec{};
          return;
        }
        Fail(spec.Path.empty() ? what_ : spec.Path,
             "variable '" + variable + "' is not in data source '" + source + "'.");
      }
    };
  auto useParam =
    [&](const std::string& source, const Param& param, const std::string& where, bool isStatic) {
      if (!param.Variable.empty() &&
          out.Variables.Use(sourceNamed(source), source, param.Variable, isStatic) == 0)
      {
        Fail(where, "variable '" + param.Variable + "' is not in data source '" + source + "'.");
      }
    };
  auto useSlot =
    [&](const std::string& source, Slot& slot, const std::string& where, bool isStatic) {
      use(source, slot.Whole, where, isStatic);
      for (auto& spec : slot.Blocks)
      {
        use(source, spec, where, isStatic);
      }
    };
  auto usePart = [&](Part& part) {
    const bool s = part.Static;
    useSlot(part.Source, part.Values, Join(part.Where, "values"), s);
    useSlot(part.Source, part.Orders, Join(part.Where, "orders"), s);
    useSlot(part.Source, part.DofTable, Join(part.Where, "dof_table"), s);
    useParam(part.Source, part.NumPoints, Join(part.Where, "num_points"), s);
    use(part.Source, part.Ghosts, Join(part.Where, "ghosts"), s);
    use(part.Source, part.GlobalIds, Join(part.Where, "global_ids"), s);
    const bool named = !part.Space.NodesSource.empty();
    for (auto& perShape : part.Space.Nodes)
    {
      for (auto& perOrder : perShape.second)
      {
        use(named ? part.Space.NodesSource : part.Source,
            perOrder.second,
            Join(part.Where, "space/nodes"),
            s || named);
      }
    }
  };
  for (auto& cellsEntry : what.CellEntries)
  {
    for (auto* spec : { &cellsEntry.Connectivity,
                        &cellsEntry.CellTypes,
                        &cellsEntry.Offsets,
                        &cellsEntry.Ghosts,
                        &cellsEntry.GlobalIds,
                        &cellsEntry.BoxLo,
                        &cellsEntry.BoxHi,
                        &cellsEntry.BoxLevel,
                        &cellsEntry.Tree,
                        &cellsEntry.NodeLevel,
                        &cellsEntry.Key,
                        &cellsEntry.Hidden })
    {
      use(cellsEntry.Source, *spec, cellsEntry.Where, cellsEntry.Static);
    }
    useParam(cellsEntry.Source,
             cellsEntry.Dims,
             Join(cellsEntry.Where, "structured/dims"),
             cellsEntry.Static);
    useParam(cellsEntry.Source,
             cellsEntry.Start,
             Join(cellsEntry.Where, "structured/start"),
             cellsEntry.Static);
    useParam(cellsEntry.Source,
             cellsEntry.GhostLayers,
             Join(cellsEntry.Where, "ghost_layers"),
             cellsEntry.Static);
  }
  usePart(what.Geometry);
  for (auto& field : what.Fields)
  {
    usePart(field);
  }
  useParam(model.DefaultSource, what.Ratios, "hierarchy/ratios", true);
  for (auto& set : what.Sets)
  {
    use(set.Source, set.Ids, Join(set.Where, "ids"), set.Static);
    useSlot(set.Source, set.Cells, Join(set.Where, "cells"), set.Static);
    useSlot(set.Source, set.Sides, Join(set.Where, "sides"), set.Static);
  }
  out.Variables.Check();
}

std::vector<fides::metadata::FieldInformation> FieldInfoOf(const Description& what)
{
  std::vector<fides::metadata::FieldInformation> result;
  for (const auto& field : what.Fields)
  {
    result.emplace_back(field.Name, AssociationOf(field.Space));
  }
  return result;
}

void OpenAll(const TackLayoutModel& model,
             const std::unordered_map<std::string, std::string>& paths,
             DataSourcesType& sources)
{
  (void)model;
  for (auto& [name, source] : sources)
  {
    if (source)
    {
      source->OpenSource(paths, name);
    }
  }
}

void EmitSpace(const SpaceInfo& space, conduit::Node& node)
{
  node["family"] = space.Family;
  if (space.PerCell)
  {
    node["order"] = "per_cell";
  }
  else if (space.Order >= 0)
  {
    node["order"] = static_cast<conduit::int32>(space.Order);
  }
  if (!space.Basis.empty())
  {
    node["basis"] = space.Basis;
  }
  if (!space.NodeOrder.empty())
  {
    node["node_order"] = space.NodeOrder;
  }
  if (!space.NodesName.empty())
  {
    node["nodes_name"] = space.NodesName;
    if (!space.NodesIdentity.empty())
    {
      node["nodes_identity"] = space.NodesIdentity;
    }
  }
}

} // anonymous namespace

TackLayoutModel::TackLayoutModel() = default;
TackLayoutModel::~TackLayoutModel() = default;

void TackLayoutModel::ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources)
{
  for (const char* key : { "geometry", "cells", "fields" })
  {
    if (!root.HasMember(key))
    {
      throw std::runtime_error(std::string("a body with geometry, cells and fields needs '") + key +
                               "' too.");
    }
  }
  this->Schema.reset();
  this->Static = std::make_unique<TackLayoutStatic>();
  for (const char* key : { "geometry", "cells", "fields" })
  {
    FromJson(root[key], this->Schema[key]);
  }
  for (const char* key : { "sets", "bases", "hierarchy" })
  {
    if (root.HasMember(key))
    {
      FromJson(root[key], this->Schema[key]);
    }
  }
  // The first data source the schema lists, which a part reads when it
  // names none. A datasets[] entry's body has none of its own: the first of
  // the reader's.
  this->DefaultSource.clear();
  if (root.HasMember("data_sources") && root["data_sources"].IsArray() &&
      !root["data_sources"].GetArray().Empty())
  {
    const auto& first = root["data_sources"].GetArray()[0];
    if (first.IsObject() && first.HasMember("name") && first["name"].IsString())
    {
      this->DefaultSource = first["name"].GetString();
    }
  }
  if (this->DefaultSource.empty())
  {
    if (sources.size() != 1)
    {
      throw std::runtime_error("a body with geometry, cells and fields reads its parts from the "
                               "first data source it lists; it lists none.");
    }
    this->DefaultSource = sources.begin()->first;
  }
  if (sources.find(this->DefaultSource) == sources.end())
  {
    throw std::runtime_error("unknown data source '" + this->DefaultSource + "'.");
  }
}

size_t TackLayoutModel::GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                                          DataSourcesType& sources,
                                          const std::string& fidesNotUsed(groupName))
{
  OpenAll(*this, paths, sources);
  TackLayoutRead read(this->Static.get());
  Resolve(*this, sources, read, nullptr);
  this->KnownFields = FieldInfoOf(read.What);
  return read.Variables.Blocks();
}

std::set<std::string> TackLayoutModel::GetGroupNames(
  const std::unordered_map<std::string, std::string>& fidesNotUsed(paths),
  DataSourcesType& fidesNotUsed(sources))
{
  return {};
}

std::vector<fides::metadata::FieldInformation> TackLayoutModel::CollectFieldInformation(
  std::shared_ptr<fides::predefined::InternalMetadataSource>& fidesNotUsed(metadataSource),
  DataSourcesType& fidesNotUsed(sources))
{
  if (!this->KnownFields.empty())
  {
    return this->KnownFields;
  }
  // Before any read: the fields the schema lists itself.
  std::vector<fides::metadata::FieldInformation> result;
  const conduit::Node& fields = this->Schema["fields"];
  if (!IsList(fields))
  {
    return result;
  }
  for (const auto* entry : Items(fields))
  {
    if (entry->dtype().is_object() && entry->has_child("name") &&
        entry->fetch_existing("name").dtype().is_string() && entry->has_child("space") &&
        entry->fetch_existing("space").dtype().is_object() &&
        entry->fetch_existing("space").has_child("family"))
    {
      SpaceInfo space;
      space.Family = entry->fetch_existing("space/family").as_string();
      result.emplace_back(entry->fetch_existing("name").as_string(), AssociationOf(space));
    }
  }
  return result;
}

void TackLayoutModel::Read(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections,
                           fides::OutputBuilder& builder,
                           conduit::Node& item)
{
  OpenAll(*this, paths, sources);
  std::set<std::string> selected;
  const bool hasSelection = selections.Has(fides::keys::FIELDS());
  if (hasSelection)
  {
    for (const auto& f :
         selections
           .Get<fides::metadata::Vector<fides::metadata::FieldInformation>>(fides::keys::FIELDS())
           .Data)
    {
      selected.insert(f.Name);
    }
  }
  TackLayoutRead read(this->Static.get());
  Resolve(*this, sources, read, hasSelection ? &selected : nullptr);
  if (!hasSelection)
  {
    this->KnownFields = FieldInfoOf(read.What);
  }
  read.Variables.Execute(paths, sources, selections);
  const Description& what = read.What;
  const Reads& reads = read.Variables;

  // AMR: every block's boxes make the item's hierarchy; a partition is the
  // file block BLOCK_SELECTION names (or the next one).
  std::vector<BoxList> blockBoxes;
  std::vector<size_t> blockIds;
  if (what.Amr)
  {
    const Cells& entry = what.CellEntries.front();
    blockBoxes = ReadBoxes(entry, paths, sources, selections, *this->Static);
    if (selections.Has(fides::keys::BLOCK_SELECTION()))
    {
      blockIds =
        selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    }
    else
    {
      blockIds.resize(blockBoxes.size());
      std::iota(blockIds.begin(), blockIds.end(), size_t(0));
    }
    if (blockIds.size() != reads.Partitions)
    {
      Fail(Join(entry.Where, "boxes"),
           "has " + std::to_string(blockBoxes.size()) + " blocks, but the fields give " +
             std::to_string(reads.Partitions) + " partitions.");
    }
    for (size_t id : blockIds)
    {
      if (id >= blockBoxes.size())
      {
        Fail(Join(entry.Where, "boxes"), "has no block " + std::to_string(id) + ".");
      }
    }
    conduit::Node& hierarchy = item["hierarchy"];
    hierarchy["kind"] = "amr";
    size_t levels = 0;
    if (what.Ratios.Present())
    {
      // One ratio a pair of levels, or three (one an axis: a variable of
      // three components).
      std::vector<conduit::int64> values;
      int width = 1;
      if (what.Ratios.Variable.empty())
      {
        for (double v : what.Ratios.Literal)
        {
          values.push_back(static_cast<conduit::int64>(v));
          if (std::floor(v) != v)
          {
            Fail("hierarchy/ratios", "must hold integers.");
          }
        }
      }
      else
      {
        const fides::RawArray& raw = reads.Get(this->DefaultSource, what.Ratios.Variable, 0);
        values = Integers(raw, "hierarchy/ratios");
        width = raw.NumComponents;
      }
      for (auto r : values)
      {
        if (r < 1)
        {
          Fail("hierarchy/ratios", "must be whole numbers of at least 1.");
        }
      }
      hierarchy["ratios"].set(values);
      if (width > 1)
      {
        hierarchy["ratios_num_components"] = static_cast<conduit::int64>(width);
      }
      levels = values.size() / static_cast<size_t>(width) + 1;
    }
    std::vector<conduit::int64> lo, hi, level, block;
    for (size_t b = 0; b < blockBoxes.size(); ++b)
    {
      const BoxList& list = blockBoxes[b];
      lo.insert(lo.end(), list.Lo.begin(), list.Lo.end());
      hi.insert(hi.end(), list.Hi.begin(), list.Hi.end());
      level.insert(level.end(), list.Level.begin(), list.Level.end());
      block.insert(block.end(), list.Level.size(), static_cast<conduit::int64>(b));
    }
    for (auto l : level)
    {
      if (static_cast<size_t>(l) >= std::max<size_t>(levels, 1))
      {
        Fail(Join(entry.Where, "boxes/level"),
             "has level " + std::to_string(l) + ", but the hierarchy has " +
               std::to_string(std::max<size_t>(levels, 1)) +
               " level(s): a ratio refines each level into the next.");
      }
    }
    hierarchy["boxes/lo"].set(lo);
    hierarchy["boxes/lo_num_components"] = static_cast<conduit::int64>(3);
    hierarchy["boxes/hi"].set(hi);
    hierarchy["boxes/hi_num_components"] = static_cast<conduit::int64>(3);
    hierarchy["boxes/level"].set(level);
    hierarchy["boxes/block"].set(block);
  }

  for (size_t j = 0; j < reads.Partitions; ++j)
  {
    conduit::Node& partition = builder.AddPartition(item);
    auto blockOf = [&reads, j](const std::string& source) -> arrays::BlockOf {
      return [&reads, source, j](const std::string& variable) -> const fides::RawArray& {
        return reads.Get(source, variable, j);
      };
    };
    auto requireTuples = [](const arrays::Shape& shape, size_t expected, const std::string& what_) {
      if (shape.Tuples != expected)
      {
        Fail(what_,
             "has " + std::to_string(shape.Tuples) + " tuples, expected " +
               std::to_string(expected) + ".");
      }
    };

    // Cells.
    std::vector<size_t> cellCounts;
    // AMR: each box's cells and points, grown by its ghost layers.
    std::vector<size_t> boxCells;
    std::vector<size_t> boxPoints;
    for (const auto& cells : what.CellEntries)
    {
      const auto block = blockOf(cells.Source);
      conduit::Node& node = partition["cells"].append();
      if (!cells.Name.empty())
      {
        node["name"] = cells.Name;
      }
      node["shape"] = cells.Shape;
      size_t count = 0;
      if (cells.Kind == CellKind::Structured)
      {
        const auto dims = Triple(cells.Dims, block, 1, Join(cells.Where, "structured/dims"));
        const auto start = Triple(cells.Start, block, 0, Join(cells.Where, "structured/start"));
        node["structured/dims"].set(dims);
        node["structured/start"].set(start);
        count = 1;
        for (auto d : dims)
        {
          if (d > 1)
          {
            count *= static_cast<size_t>(d - 1);
          }
        }
        if (cells.Octree)
        {
          // The cells are the nodes: every one, refined ones included.
          conduit::Node& refined = node["refined"];
          refined["kind"] = "octree";
          const auto tree =
            arrays::Emit(builder, refined, "tree", cells.Tree, block, std::nullopt, 0);
          count = tree.Tuples;
          requireTuples(arrays::Emit(builder, refined, "level", cells.NodeLevel, block, count, 0),
                        count,
                        Join(cells.Where, "refined/level"));
          requireTuples(arrays::Emit(builder, refined, "key", cells.Key, block, count, 0),
                        count,
                        Join(cells.Where, "refined/key"));
          if (!cells.Hidden.Empty())
          {
            requireTuples(arrays::Emit(builder, node, "hidden", cells.Hidden, block, count, 0),
                          count,
                          Join(cells.Where, "hidden"));
          }
        }
      }
      else if (cells.Kind == CellKind::Boxes)
      {
        // The partition's boxes, as the file has them; their counts from the
        // values read whole.
        const BoxList& list = blockBoxes[blockIds[j]];
        conduit::Node& boxes = node["boxes"];
        arrays::Emit(builder, boxes, "lo", cells.BoxLo, block, std::nullopt, 3);
        arrays::Emit(builder, boxes, "hi", cells.BoxHi, block, std::nullopt, 3);
        if (!cells.BoxLevel.Empty())
        {
          arrays::Emit(builder, boxes, "level", cells.BoxLevel, block, std::nullopt, 0);
        }
        else
        {
          boxes["level"].set(list.Level);
        }
        conduit::int64 ghosts = 0;
        if (cells.GhostLayers.Present())
        {
          const auto g = ParamValues(cells.GhostLayers, block);
          if (g.size() != 1 || g[0] < 0 || std::floor(g[0]) != g[0])
          {
            Fail(Join(cells.Where, "ghost_layers"), "must be one whole number.");
          }
          ghosts = static_cast<conduit::int64>(g[0]);
        }
        node["ghost_layers"] = ghosts;
        for (size_t k = 0; k < list.Level.size(); ++k)
        {
          size_t c = 1;
          size_t p = 1;
          for (size_t a = 0; a < 3; ++a)
          {
            const conduit::int64 lo = list.Lo[3 * k + a];
            const conduit::int64 hi = list.Hi[3 * k + a];
            if (lo == 0 && hi == -1)
            {
              continue; // a 2D box's missing axis
            }
            const auto n = static_cast<size_t>(hi - lo + 1 + 2 * ghosts);
            c *= n;
            p *= n + 1;
          }
          boxCells.push_back(c);
          boxPoints.push_back(p);
          count += c;
        }
      }
      else if (cells.Kind == CellKind::Variable)
      {
        const auto offsets =
          arrays::Emit(builder, node, "offsets", cells.Offsets, block, std::nullopt, 0);
        if (offsets.Tuples == 0)
        {
          Fail(Join(cells.Where, "offsets"), "is empty; it has one more entry than the cells.");
        }
        count = offsets.Tuples - 1;
        arrays::Emit(builder, node, "connectivity", cells.Connectivity, block, std::nullopt, 0);
      }
      else if (cells.Kind == CellKind::Mixed)
      {
        const auto offsets =
          arrays::Emit(builder, node, "offsets", cells.Offsets, block, std::nullopt, 0);
        if (offsets.Tuples == 0)
        {
          Fail(Join(cells.Where, "offsets"), "is empty; it has one more entry than the cells.");
        }
        count = offsets.Tuples - 1;
        const auto types =
          arrays::Emit(builder, node, "cell_types", cells.CellTypes, block, count, 0);
        requireTuples(types, count, Join(cells.Where, "cell_types"));
        arrays::Emit(builder, node, "connectivity", cells.Connectivity, block, std::nullopt, 0);
      }
      else
      {
        const auto connectivity = arrays::Emit(
          builder, node, "connectivity", cells.Connectivity, block, std::nullopt, cells.Corners);
        if (connectivity.Components != cells.Corners)
        {
          Fail(Join(cells.Where, "connectivity"),
               "has rows of " + std::to_string(connectivity.Components) + "; a " + cells.Shape +
                 " has " + std::to_string(cells.Corners) + " corners.");
        }
        count = connectivity.Tuples;
      }
      if (!cells.Ghosts.Empty())
      {
        requireTuples(arrays::Emit(builder, node, "ghosts", cells.Ghosts, block, count, 0),
                      count,
                      Join(cells.Where, "ghosts"));
      }
      if (!cells.GlobalIds.Empty())
      {
        requireTuples(arrays::Emit(builder, node, "global_ids", cells.GlobalIds, block, count, 0),
                      count,
                      Join(cells.Where, "global_ids"));
      }
      cellCounts.push_back(count);
    }

    // The geometry and the fields: the same parts but for a name.
    std::optional<size_t> points;
    auto emitPart = [&](const Part& part, conduit::Node& node, bool isGeometry) {
      const auto block = blockOf(part.Source);
      const SpaceInfo& space = part.Space;
      if (!isGeometry)
      {
        node["name"] = part.Name;
      }
      if (!part.Units.empty())
      {
        node["units"] = part.Units;
      }
      conduit::Node& spaceNode = node["space"];
      EmitSpace(space, spaceNode);
      const auto nodesBlock = space.NodesSource.empty() ? block : blockOf(space.NodesSource);
      for (const auto& [shape, perOrder] : space.Nodes)
      {
        for (const auto& [order, spec] : perOrder)
        {
          if (!spec.Empty())
          {
            arrays::Emit(
              builder, spaceNode["nodes"][shape], order, spec, nodesBlock, std::nullopt, 0);
          }
        }
      }
      if (space.WholeDataSet())
      {
        // The whole data set's: one array, of any length.
        arrays::Emit(builder, node, "values", part.Values.Whole, block, std::nullopt, 0);
        return;
      }
      if (what.Amr && !isGeometry)
      {
        // Every box's values end to end, in box order: one array, and the
        // offsets of each box's first tuple (and the end), from its extent.
        const bool cellHeld = !space.PointHeld();
        const auto& perBox = cellHeld ? boxCells : boxPoints;
        std::vector<conduit::int64> offsets{ 0 };
        for (size_t n : perBox)
        {
          offsets.push_back(offsets.back() + static_cast<conduit::int64>(n));
        }
        const auto total = static_cast<size_t>(offsets.back());
        conduit::Node* at = &node;
        if (cellHeld)
        {
          node["cell_blocks"].set(conduit::DataType::list());
          at = &node["cell_blocks"].append();
          at->set(conduit::DataType::object());
        }
        const std::string where = Join(part.Where, "values");
        if (part.Blocked)
        {
          // A box's components one after another (AMReX's): a flat array.
          const auto shape =
            arrays::Emit(builder, *at, "values", part.Values.Whole, block, std::nullopt, 0);
          const size_t values = shape.Tuples * static_cast<size_t>(shape.Components);
          if (values != total * static_cast<size_t>(part.Components))
          {
            Fail(where,
                 "has " + std::to_string(values) + " values; the boxes need " +
                   std::to_string(total) + " tuples of " + std::to_string(part.Components) +
                   " blocked components.");
          }
          (*at)["components"] = static_cast<conduit::int64>(part.Components);
          (*at)["component_layout"] = "blocked";
        }
        else
        {
          requireTuples(
            arrays::Emit(builder, *at, "values", part.Values.Whole, block, total, 0), total, where);
        }
        (*at)["offsets"].set(offsets);
        return;
      }
      if (space.PointHeld())
      {
        const bool onePerPoint = space.OnePerPoint() && points.has_value();
        const auto values = arrays::Emit(builder,
                                         node,
                                         "values",
                                         part.Values.Whole,
                                         block,
                                         onePerPoint ? points : std::nullopt,
                                         0);
        if (onePerPoint)
        {
          requireTuples(values, *points, Join(part.Where, "values"));
        }
        if (isGeometry)
        {
          if (part.NumPoints.Present())
          {
            const auto n = ParamValues(part.NumPoints, block);
            if (n.size() != 1 || n[0] < 0 || std::floor(n[0]) != n[0] ||
                static_cast<size_t>(n[0]) > values.Tuples)
            {
              Fail(Join(part.Where, "num_points"),
                   "must be one integer, at most the geometry's values.");
            }
            points = static_cast<size_t>(n[0]);
            node["num_points"] = static_cast<conduit::int64>(*points);
          }
          else if (space.OnePerPoint())
          {
            points = values.Tuples;
          }
          for (auto [key, spec] : { std::make_pair("ghosts", &part.Ghosts),
                                    std::make_pair("global_ids", &part.GlobalIds) })
          {
            if (spec->Empty())
            {
              continue;
            }
            if (!points)
            {
              Fail(Join(part.Where, key),
                   "is one per point, but the geometry's points are not known: above order 1 "
                   "give 'num_points'.");
            }
            requireTuples(arrays::Emit(builder, node, key, *spec, block, points, 0),
                          *points,
                          Join(part.Where, key));
          }
        }
      }
      // Per cell entry: values (cell-held spaces), orders, dof tables.
      // A dof table is a row per cell: a flat array is regrouped.
      auto perEntry =
        [&](const Slot& slot, const std::string& key, bool onePerCell, const std::string& what_) {
          const bool rows = key == "dof_table";
          auto regroupOf = [&](const ArraySpec& spec, size_t cells) -> int {
            if (!rows || cells == 0)
            {
              return 0;
            }
            const auto own = arrays::Evaluate(spec, block, std::nullopt);
            return own.Components == 1 ? static_cast<int>(own.Tuples / cells) : 0;
          };
          if (slot.Absent())
          {
            return;
          }
          if (!slot.PerBlock && cellCounts.size() > 1 && !onePerCell)
          {
            Fail(what_,
                 "is one array, but its values are not one per cell: give one per cell entry.");
          }
          if (!slot.PerBlock && cellCounts.size() > 1 && !slot.Whole.IsStored())
          {
            Fail(what_, "is a descriptor over every cell entry: give one per cell entry.");
          }
          size_t start = 0;
          for (size_t b = 0; b < cellCounts.size(); ++b)
          {
            conduit::Node& entry = node["cell_blocks"].child(static_cast<conduit::index_t>(b));
            const size_t cells = cellCounts[b];
            if (slot.PerBlock)
            {
              if (!slot.Blocks[b].Empty())
              {
                const auto shape =
                  arrays::Emit(builder,
                               entry,
                               key,
                               slot.Blocks[b],
                               block,
                               onePerCell ? std::optional<size_t>(cells) : std::nullopt,
                               regroupOf(slot.Blocks[b], cells));
                if (onePerCell || rows)
                {
                  requireTuples(shape, cells, Join(what_, std::to_string(b)));
                }
              }
              continue;
            }
            if (cellCounts.size() == 1)
            {
              const auto shape =
                arrays::Emit(builder,
                             entry,
                             key,
                             slot.Whole,
                             block,
                             onePerCell ? std::optional<size_t>(cells) : std::nullopt,
                             regroupOf(slot.Whole, cells));
              if (onePerCell || rows)
              {
                requireTuples(shape, cells, what_);
              }
              continue;
            }
            // One array over every entry's cells, in order: a view per entry.
            const fides::RawArray& whole = block(slot.Whole.Variable);
            if (b == 0)
            {
              size_t total = 0;
              for (size_t c : cellCounts)
              {
                total += c;
              }
              if (whole.NumValues != total)
              {
                Fail(what_,
                     "has " + std::to_string(whole.NumValues) + " tuples; the cells number " +
                       std::to_string(total) + ".");
              }
            }
            builder.BindBuffer(entry, key, Slice(whole, start, cells));
            start += cells;
          }
        };
      const bool anyPerEntry =
        !space.PointHeld() || !part.Orders.Absent() || !part.DofTable.Absent();
      if (anyPerEntry)
      {
        conduit::Node& blocks = node["cell_blocks"];
        blocks.set(conduit::DataType::list());
        for (size_t b = 0; b < cellCounts.size(); ++b)
        {
          blocks.append().set(conduit::DataType::object());
        }
      }
      if (!space.PointHeld())
      {
        perEntry(part.Values, "values", space.OnePerCell(), Join(part.Where, "values"));
      }
      perEntry(part.Orders, "orders", true, Join(part.Where, "orders"));
      perEntry(part.DofTable, "dof_table", false, Join(part.Where, "dof_table"));

      // Counts against the space, per cell entry of one shape: an L2 field's
      // values (its order's, or each cell's), an H1 dof table's row width.
      const bool checkValues = space.Family == "L2" && (space.PerCell || space.Order > 0);
      const bool checkTable = !part.DofTable.Absent() && !space.PerCell && space.Order >= 1;
      for (size_t b = 0; (checkValues || checkTable) && b < cellCounts.size(); ++b)
      {
        const Cells& cells = what.CellEntries[b];
        if (cells.Kind == CellKind::Mixed || NodalCount(cells.Shape, 1) == 0)
        {
          continue;
        }
        const conduit::Node& entry = node["cell_blocks"].child(static_cast<conduit::index_t>(b));
        const std::string at = Join(part.Where, "cell_blocks/" + std::to_string(b));
        if (checkValues && entry.has_child("values"))
        {
          size_t expected = 0;
          if (space.PerCell)
          {
            if (!entry.has_child("orders"))
            {
              continue;
            }
            const auto orders = fides::MaterializeArray(builder, entry, "orders");
            for (size_t c = 0; c < orders.NumValues; ++c)
            {
              expected += NodalCount(cells.Shape, GetRawArrayValueAs<size_t>(orders, c));
            }
          }
          else
          {
            expected = cellCounts[b] * NodalCount(cells.Shape, static_cast<size_t>(space.Order));
          }
          const size_t got = ValuesIn(entry, "values").first;
          if (got != expected)
          {
            Fail(Join(part.Where, "values"),
                 "has " + std::to_string(got) + " values for cell entry " + std::to_string(b) +
                   " (" + cells.Shape + "); its cells' orders need " + std::to_string(expected) +
                   ".");
          }
        }
        if (checkTable && entry.has_child("dof_table"))
        {
          const size_t width = ValuesIn(entry, "dof_table").second;
          const size_t expected = NodalCount(cells.Shape, static_cast<size_t>(space.Order));
          if (width != expected)
          {
            Fail(Join(part.Where, "dof_table"),
                 "has rows of " + std::to_string(width) + " for cell entry " + std::to_string(b) +
                   "; a " + cells.Shape + " of order " + std::to_string(space.Order) + " has " +
                   std::to_string(expected) + " nodes.");
          }
        }
      }
    };

    emitPart(what.Geometry, partition["geometry"], true);
    if (what.Amr)
    {
      // The fields' point data are the boxes' points, not the lattice's.
      points = std::accumulate(boxPoints.begin(), boxPoints.end(), size_t(0));
    }
    for (const auto& field : what.Fields)
    {
      emitPart(field, partition["fields"].append(), false);
    }

    // Sets: a point set's ids; a cell or face set's members per cell entry
    // (an entry without members has an empty entry).
    for (const auto& set : what.Sets)
    {
      const auto block = blockOf(set.Source);
      conduit::Node& node = partition["sets"].append();
      node["name"] = set.Name;
      node["on"] = set.On;
      if (!set.SideOrder.empty())
      {
        node["side_order"] = set.SideOrder;
      }
      if (set.On == "points")
      {
        arrays::Emit(builder, node, "ids", set.Ids, block, std::nullopt, 0);
        continue;
      }
      conduit::Node& entries = node["cell_blocks"];
      entries.set(conduit::DataType::list());
      for (size_t b = 0; b < cellCounts.size(); ++b)
      {
        conduit::Node& entry = entries.append();
        entry.set(conduit::DataType::object());
        const ArraySpec& cells = set.Cells.PerBlock ? set.Cells.Blocks[b] : set.Cells.Whole;
        if (cells.Empty())
        {
          continue;
        }
        const auto members = arrays::Emit(builder, entry, "cells", cells, block, std::nullopt, 0);
        if (set.On == "faces")
        {
          const ArraySpec& sides = set.Sides.PerBlock ? set.Sides.Blocks[b] : set.Sides.Whole;
          if (sides.Empty())
          {
            Fail(Join(set.Where, "sides"), "has no sides for an entry with members.");
          }
          requireTuples(arrays::Emit(builder, entry, "sides", sides, block, members.Tuples, 0),
                        members.Tuples,
                        Join(set.Where, "sides"));
        }
      }
    }
  }
}

}
}
