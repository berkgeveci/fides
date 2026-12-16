//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/ArrayDescriptor.h>

#include <fides/IRDecode.h>
#include <fides/OutputBuilder.h>

#include <conduit.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <set>
#include <stdexcept>

namespace fides
{
namespace datamodel
{
namespace arrays
{

namespace
{

/// What each kind holds: its single children (in order), its list child,
/// and its required and optional parameters.
struct KindRule
{
  std::vector<std::string> Single;
  std::string List;
  size_t ListMin = 0;
  size_t ListMax = 0;
  std::set<std::string> Required;
  std::set<std::string> Optional;
  bool HasDType = false;
};

const std::map<std::string, KindRule>& Rules()
{
  static const size_t many = std::numeric_limits<size_t>::max();
  static const std::map<std::string, KindRule> rules = {
    { "soa", { {}, "components", 1, many, {}, {}, false } },
    { "constant", { {}, "", 0, 0, { "value" }, { "size" }, true } },
    { "counting", { {}, "", 0, 0, {}, { "start", "step", "size" }, true } },
    { "uniform",
      { {}, "", 0, 0, { "dims" }, { "origin", "spacing", "direction", "start" }, false } },
    { "cartesian", { {}, "axes", 3, 3, {}, {}, false } },
    { "view", { { "base" }, "", 0, 0, { "start" }, { "size" }, false } },
    { "strided", { { "base" }, "", 0, 0, { "stride" }, { "offset", "size" }, false } },
    { "permutation", { { "base", "ids" }, "", 0, 0, {}, {}, false } },
    { "concatenate", { {}, "parts", 1, many, {}, {}, false } },
  };
  return rules;
}

[[noreturn]] void Fail(const ArraySpec& spec, const std::string& what)
{
  throw std::runtime_error("array descriptor at '" + spec.Path + "': " + what);
}

/// Whether \c node is a list: a Conduit list, or an object whose children
/// are named 0, 1, ... (the flattened form of ADIOS2 attributes).
bool IsListNode(const conduit::Node& node)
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

/// The slots of the list at \c node: a list of variable names, or a list
/// (or an object with children 0, 1, ...) of slots.
std::vector<ArraySpec> ParseList(const conduit::Node& node, const std::string& path)
{
  std::vector<ArraySpec> result;
  if (!IsListNode(node))
  {
    throw std::runtime_error("array descriptor list at '" + path +
                             "' must be a list (or have entries named 0, 1, ...).");
  }
  for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
  {
    const conduit::Node& entry = node.dtype().is_list() ? node.child(i) : node[std::to_string(i)];
    result.push_back(ParseArraySpec(entry, path + "/" + std::to_string(i)));
  }
  return result;
}

/// Numbers at \c node as doubles; empty when it holds none.
std::vector<double> NumbersOf(const conduit::Node& node)
{
  std::vector<double> result;
  if (node.dtype().is_list())
  {
    for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
    {
      const conduit::Node& child = node.child(i);
      if (!child.dtype().is_number() || child.dtype().number_of_elements() != 1)
      {
        return {};
      }
      result.push_back(child.to_float64());
    }
    return result;
  }
  if (node.dtype().is_number())
  {
    conduit::Node values;
    node.to_float64_array(values);
    const conduit::float64_array array = values.value();
    for (conduit::index_t i = 0; i < array.number_of_elements(); ++i)
    {
      result.push_back(array[i]);
    }
  }
  return result;
}

} // namespace

/// Every value of \c array (tuples flattened) as doubles.
std::vector<double> ToDoubles(const fides::RawArray& array)
{
  const size_t n = array.NumValues * static_cast<size_t>(array.NumComponents);
  std::vector<double> result(n);
  auto copy = [&](auto tag) {
    using T = decltype(tag);
    const T* from = array.GetPointer<T>();
    for (size_t i = 0; i < n; ++i)
    {
      result[i] = static_cast<double>(from[i]);
    }
  };
  switch (array.Type)
  {
    case DataType::Float32:
      copy(float{});
      break;
    case DataType::Float64:
      copy(double{});
      break;
    case DataType::Int8:
      copy(std::int8_t{});
      break;
    case DataType::Int16:
      copy(std::int16_t{});
      break;
    case DataType::Int32:
      copy(std::int32_t{});
      break;
    case DataType::Int64:
      copy(std::int64_t{});
      break;
    case DataType::UInt8:
      copy(std::uint8_t{});
      break;
    case DataType::UInt16:
      copy(std::uint16_t{});
      break;
    case DataType::UInt32:
      copy(std::uint32_t{});
      break;
    case DataType::UInt64:
      copy(std::uint64_t{});
      break;
  }
  return result;
}

namespace
{

/// The values of parameter \c key in this partition; empty when absent.
std::vector<double> ParamValues(const ArraySpec& spec, const std::string& key, const BlockOf& block)
{
  auto it = spec.Params.find(key);
  if (it == spec.Params.end() || !it->second.Present())
  {
    return {};
  }
  if (!it->second.Variable.empty())
  {
    return ToDoubles(block(it->second.Variable));
  }
  return it->second.Literal;
}

/// A non-negative integer parameter, or \c fallback when absent.
std::optional<size_t> CountParam(const ArraySpec& spec,
                                 const std::string& key,
                                 const BlockOf& block,
                                 std::optional<size_t> fallback = std::nullopt)
{
  const auto values = ParamValues(spec, key, block);
  if (values.empty())
  {
    return fallback;
  }
  if (values.size() != 1 || values[0] < 0 || std::floor(values[0]) != values[0])
  {
    Fail(spec, "'" + key + "' must be one non-negative integer.");
  }
  return static_cast<size_t>(values[0]);
}

double NumberParam(const ArraySpec& spec, const std::string& key, const BlockOf& block, double dflt)
{
  const auto values = ParamValues(spec, key, block);
  if (values.empty())
  {
    return dflt;
  }
  if (values.size() != 1)
  {
    Fail(spec, "'" + key + "' must be one number.");
  }
  return values[0];
}

std::vector<double> VectorParam(const ArraySpec& spec,
                                const std::string& key,
                                const BlockOf& block,
                                size_t n,
                                double dflt)
{
  auto values = ParamValues(spec, key, block);
  if (values.empty())
  {
    return std::vector<double>(n, dflt);
  }
  if (values.size() != n)
  {
    Fail(spec, "'" + key + "' must have " + std::to_string(n) + " values.");
  }
  return values;
}

bool IsInteger(DataType type)
{
  return type != DataType::Float32 && type != DataType::Float64;
}

DataType LiteralType(const ArraySpec& spec)
{
  return spec.DType.empty() ? DataType::Float64 : DataTypeFromName(spec.DType);
}

std::optional<size_t> SizeOf(const ArraySpec& spec,
                             const BlockOf& block,
                             std::optional<size_t> count)
{
  auto size = CountParam(spec, "size", block);
  if (!size)
  {
    size = count;
  }
  return size;
}

Shape Regroup(Shape shape, int regroup, const ArraySpec& spec)
{
  if (regroup <= 1 || shape.Components == regroup)
  {
    return shape;
  }
  if (shape.Components != 1 || shape.Tuples % static_cast<size_t>(regroup) != 0)
  {
    Fail(spec,
         "has " + std::to_string(shape.Tuples) + " tuples of " + std::to_string(shape.Components) +
           " components, which cannot be regrouped into " + std::to_string(regroup) + "-tuples.");
  }
  shape.Tuples /= static_cast<size_t>(regroup);
  shape.Components = regroup;
  return shape;
}

/// Sets \c node to \c values converted to \c type.
void SetLiteral(conduit::Node& node, const std::vector<double>& values, DataType type)
{
  auto set = [&](auto tag) {
    using T = decltype(tag);
    std::vector<T> converted(values.begin(), values.end());
    node.set(converted);
  };
  switch (type)
  {
    case DataType::Float32:
      set(float{});
      break;
    case DataType::Float64:
      set(double{});
      break;
    case DataType::Int8:
      set(std::int8_t{});
      break;
    case DataType::Int16:
      set(std::int16_t{});
      break;
    case DataType::Int32:
      set(std::int32_t{});
      break;
    case DataType::Int64:
      set(std::int64_t{});
      break;
    case DataType::UInt8:
      set(std::uint8_t{});
      break;
    case DataType::UInt16:
      set(std::uint16_t{});
      break;
    case DataType::UInt32:
      set(std::uint32_t{});
      break;
    case DataType::UInt64:
      set(std::uint64_t{});
      break;
  }
}

} // namespace

std::string ArraySpec::Describe() const
{
  if (this->IsStored())
  {
    return "variable '" + this->Variable + "'";
  }
  return "the " + this->Kind + " at '" + this->Path + "'";
}

void ArraySpec::CollectVariables(std::vector<std::string>& out) const
{
  if (this->IsStored())
  {
    out.push_back(this->Variable);
    return;
  }
  for (const auto& param : this->Params)
  {
    if (!param.second.Variable.empty())
    {
      out.push_back(param.second.Variable);
    }
  }
  for (const auto& child : this->Children)
  {
    child.CollectVariables(out);
  }
}

ArraySpec ParseArraySpec(const conduit::Node& node, const std::string& path)
{
  ArraySpec spec;
  spec.Path = path;
  if (node.dtype().is_empty())
  {
    return spec; // absent
  }
  if (node.dtype().is_string())
  {
    spec.Kind = "stored";
    spec.Variable = node.as_string();
    if (spec.Variable.empty())
    {
      spec.Kind.clear(); // "": absent
    }
    return spec;
  }
  if (!node.dtype().is_object() || !node.has_child("kind") || !node["kind"].dtype().is_string())
  {
    Fail(spec, "is neither a variable name nor a descriptor (it has no 'kind').");
  }
  spec.Kind = node["kind"].as_string();
  auto rule = Rules().find(spec.Kind);
  if (rule == Rules().end())
  {
    Fail(spec,
         "has unknown kind '" + spec.Kind +
           "' (one of soa, constant, counting, uniform, cartesian, view, strided, permutation, "
           "concatenate).");
  }
  const KindRule& r = rule->second;
  for (const auto& key : node.child_names())
  {
    const bool known = key == "kind" || (key == "dtype" && r.HasDType) || key == r.List ||
      std::find(r.Single.begin(), r.Single.end(), key) != r.Single.end() ||
      r.Required.count(key) > 0 || r.Optional.count(key) > 0;
    if (!known)
    {
      Fail(spec, "a " + spec.Kind + " has no key '" + key + "'.");
    }
  }
  if (r.HasDType && node.has_child("dtype"))
  {
    if (!node["dtype"].dtype().is_string())
    {
      Fail(spec, "'dtype' must be the name of an element type.");
    }
    spec.DType = node["dtype"].as_string();
    DataTypeFromName(spec.DType); // throws for an unknown name
  }
  std::set<std::string> params = r.Required;
  params.insert(r.Optional.begin(), r.Optional.end());
  for (const auto& key : params)
  {
    if (!node.has_child(key))
    {
      if (r.Required.count(key) > 0)
      {
        Fail(spec, "a " + spec.Kind + " needs '" + key + "'.");
      }
      continue;
    }
    const conduit::Node& value = node[key];
    Param param;
    if (value.dtype().is_string())
    {
      param.Variable = value.as_string();
    }
    else
    {
      param.Literal = NumbersOf(value);
    }
    if (!param.Present())
    {
      Fail(spec, "'" + key + "' must be numbers or the name of a variable.");
    }
    spec.Params[key] = std::move(param);
  }
  for (const auto& key : r.Single)
  {
    ArraySpec child =
      node.has_child(key) ? ParseArraySpec(node[key], path + "/" + key) : ArraySpec{};
    if (child.Empty())
    {
      Fail(spec, "a " + spec.Kind + " needs '" + key + "'.");
    }
    spec.Children.push_back(std::move(child));
  }
  if (!r.List.empty())
  {
    if (!node.has_child(r.List))
    {
      Fail(spec, "a " + spec.Kind + " needs '" + r.List + "'.");
    }
    spec.Children = ParseList(node[r.List], path + "/" + r.List);
    if (spec.Children.size() < r.ListMin || spec.Children.size() > r.ListMax)
    {
      Fail(spec,
           "'" + r.List + "' has " + std::to_string(spec.Children.size()) + " arrays" +
             (r.ListMin == r.ListMax ? "; it needs " + std::to_string(r.ListMin) + "."
                                     : "; it needs at least " + std::to_string(r.ListMin) + "."));
    }
  }
  return spec;
}

Shape Evaluate(const ArraySpec& spec, const BlockOf& block, std::optional<size_t> count)
{
  const std::string& kind = spec.Kind;
  if (spec.IsStored())
  {
    const auto& array = block(spec.Variable);
    return { array.NumValues, array.NumComponents, array.Type };
  }
  if (kind == "soa" || kind == "cartesian")
  {
    Shape result;
    result.Components = static_cast<int>(spec.Children.size());
    result.Tuples = 1;
    for (size_t i = 0; i < spec.Children.size(); ++i)
    {
      const Shape part =
        Evaluate(spec.Children[i], block, kind == "soa" ? count : std::optional<size_t>());
      if (part.Components != 1)
      {
        Fail(spec, spec.Children[i].Describe() + " is not scalar.");
      }
      if (i > 0 && part.Type != result.Type)
      {
        Fail(spec, "its arrays have different element types.");
      }
      if (kind == "soa" && i > 0 && part.Tuples != result.Tuples)
      {
        Fail(spec, "its components have different lengths.");
      }
      result.Type = part.Type;
      result.Tuples = kind == "soa" ? part.Tuples : result.Tuples * part.Tuples;
    }
    return result;
  }
  if (kind == "constant")
  {
    Shape result;
    const auto& value = spec.Params.at("value");
    if (!value.Variable.empty())
    {
      const auto& array = block(value.Variable);
      result.Components = static_cast<int>(array.NumValues) * array.NumComponents;
      result.Type = array.Type;
    }
    else
    {
      result.Components = static_cast<int>(value.Literal.size());
      result.Type = LiteralType(spec);
    }
    if (result.Components < 1)
    {
      Fail(spec, "its value is empty.");
    }
    const auto size = SizeOf(spec, block, count);
    if (!size)
    {
      Fail(spec, "needs a 'size' here: the slot does not fix its length.");
    }
    result.Tuples = *size;
    return result;
  }
  if (kind == "counting")
  {
    const auto size = SizeOf(spec, block, count);
    if (!size)
    {
      Fail(spec, "needs a 'size' here: the slot does not fix its length.");
    }
    return { *size, 1, LiteralType(spec) };
  }
  if (kind == "uniform")
  {
    const auto dims = VectorParam(spec, "dims", block, 3, 1);
    size_t tuples = 1;
    for (double d : dims)
    {
      if (d < 0 || std::floor(d) != d)
      {
        Fail(spec, "'dims' must be non-negative integers.");
      }
      tuples *= static_cast<size_t>(d);
    }
    VectorParam(spec, "origin", block, 3, 0);
    VectorParam(spec, "spacing", block, 3, 1);
    VectorParam(spec, "direction", block, 9, 0);
    VectorParam(spec, "start", block, 3, 0);
    return { tuples, 3, DataType::Float64 };
  }
  if (kind == "view" || kind == "strided")
  {
    const Shape base = Evaluate(spec.Children[0], block, std::nullopt);
    const bool view = kind == "view";
    const size_t start = *CountParam(spec, view ? "start" : "offset", block, size_t(0));
    const size_t stride = view ? 1 : *CountParam(spec, "stride", block);
    if (stride == 0)
    {
      Fail(spec, "'stride' must be at least 1.");
    }
    auto size = SizeOf(spec, block, count);
    if (!size)
    {
      size = base.Tuples > start ? (base.Tuples - start - 1) / stride + 1 : 0;
    }
    if (*size > 0 && start + (*size - 1) * stride >= base.Tuples)
    {
      Fail(spec,
           "reads " + std::to_string(*size) + " tuples from " + std::to_string(start) +
             (view ? "" : " by " + std::to_string(stride)) + ", past the end of " +
             spec.Children[0].Describe() + " (" + std::to_string(base.Tuples) + " tuples).");
    }
    return { *size, base.Components, base.Type };
  }
  if (kind == "permutation")
  {
    const Shape base = Evaluate(spec.Children[0], block, std::nullopt);
    const Shape ids = Evaluate(spec.Children[1], block, count);
    if (ids.Components != 1 || !IsInteger(ids.Type))
    {
      Fail(spec, "its ids, " + spec.Children[1].Describe() + ", must be scalar integers.");
    }
    return { ids.Tuples, base.Components, base.Type };
  }
  if (kind == "concatenate")
  {
    Shape result;
    result.Tuples = 0;
    for (size_t i = 0; i < spec.Children.size(); ++i)
    {
      const Shape part = Evaluate(spec.Children[i], block, std::nullopt);
      if (i > 0 && (part.Components != result.Components || part.Type != result.Type))
      {
        Fail(spec, "its parts have different element types or component counts.");
      }
      result.Components = part.Components;
      result.Type = part.Type;
      result.Tuples += part.Tuples;
    }
    return result;
  }
  Fail(spec, "has unknown kind '" + kind + "'.");
}

Shape Emit(OutputBuilder& builder,
           conduit::Node& parent,
           const std::string& key,
           const ArraySpec& spec,
           const BlockOf& block,
           std::optional<size_t> count,
           int regroup)
{
  if (spec.IsStored())
  {
    fides::RawArray array = block(spec.Variable);
    if (regroup > 1 && array.NumComponents != regroup)
    {
      const size_t total = array.NumValues * static_cast<size_t>(array.NumComponents);
      if (total % static_cast<size_t>(regroup) != 0)
      {
        throw std::runtime_error("variable '" + spec.Variable + "' has " + std::to_string(total) +
                                 " values, not a whole number of " + std::to_string(regroup) +
                                 "-tuples.");
      }
      array.NumComponents = regroup;
      array.NumValues = total / static_cast<size_t>(regroup);
    }
    builder.BindBuffer(parent, key, array);
    return { array.NumValues, array.NumComponents, array.Type };
  }

  const Shape own = Evaluate(spec, block, count);
  const Shape shape = Regroup(own, regroup, spec);
  if (parent.has_child(key + "_num_components"))
  {
    parent.remove(key + "_num_components");
  }
  conduit::Node& node = parent[key];
  node.reset();
  node["kind"] = spec.Kind;
  node["dtype"] = DataTypeName(shape.Type);
  node["num_tuples"] = static_cast<conduit::int64>(shape.Tuples);
  node["num_components"] = static_cast<conduit::int64>(shape.Components);

  const std::string& kind = spec.Kind;
  auto emitList = [&](const std::string& list, std::optional<size_t> childCount) {
    conduit::Node& entries = node[list];
    for (const auto& child : spec.Children)
    {
      Emit(builder, entries.append(), "values", child, block, childCount, 0);
    }
  };
  if (kind == "soa")
  {
    emitList("components", own.Tuples);
  }
  else if (kind == "cartesian")
  {
    emitList("axes", std::nullopt);
  }
  else if (kind == "concatenate")
  {
    emitList("parts", std::nullopt);
  }
  else if (kind == "constant")
  {
    node["size"] = static_cast<conduit::int64>(own.Tuples);
    const auto& value = spec.Params.at("value");
    if (!value.Variable.empty())
    {
      fides::RawArray one = block(value.Variable);
      one.NumComponents = own.Components;
      one.NumValues = 1;
      builder.BindBuffer(node, "value", one);
    }
    else
    {
      SetLiteral(node["value"], value.Literal, own.Type);
      if (own.Components != 1)
      {
        node["value_num_components"] = static_cast<conduit::int64>(own.Components);
      }
    }
  }
  else if (kind == "counting")
  {
    node["size"] = static_cast<conduit::int64>(own.Tuples);
    node["start"] = NumberParam(spec, "start", block, 0);
    node["step"] = NumberParam(spec, "step", block, 1);
  }
  else if (kind == "uniform")
  {
    std::vector<conduit::int64> dims;
    for (double d : VectorParam(spec, "dims", block, 3, 1))
    {
      dims.push_back(static_cast<conduit::int64>(d));
    }
    node["dims"].set(dims);
    // With a start (the index of the partition's first point in the whole
    // grid), the origin is the whole grid's: the partition's is moved by
    // start * spacing, along the direction's axes when there is one.
    auto origin = VectorParam(spec, "origin", block, 3, 0);
    const auto spacing = VectorParam(spec, "spacing", block, 3, 1);
    const auto start = VectorParam(spec, "start", block, 3, 0);
    const bool hasDirection = spec.Params.count("direction") > 0;
    const auto direction = hasDirection ? VectorParam(spec, "direction", block, 9, 0)
                                        : std::vector<double>{ 1, 0, 0, 0, 1, 0, 0, 0, 1 };
    for (int row = 0; row < 3; ++row)
    {
      for (int axis = 0; axis < 3; ++axis)
      {
        origin[row] += direction[row * 3 + axis] * start[axis] * spacing[axis];
      }
    }
    node["origin"].set(origin);
    node["spacing"].set(spacing);
    if (hasDirection)
    {
      node["direction"].set(direction);
    }
  }
  else if (kind == "view" || kind == "strided")
  {
    Emit(builder, node, "base", spec.Children[0], block, std::nullopt, 0);
    node["size"] = static_cast<conduit::int64>(own.Tuples);
    if (kind == "view")
    {
      node["start"] = static_cast<conduit::int64>(*CountParam(spec, "start", block));
    }
    else
    {
      node["offset"] = static_cast<conduit::int64>(*CountParam(spec, "offset", block, size_t(0)));
      node["stride"] = static_cast<conduit::int64>(*CountParam(spec, "stride", block));
    }
  }
  else if (kind == "permutation")
  {
    Emit(builder, node, "base", spec.Children[0], block, std::nullopt, 0);
    Emit(builder, node, "ids", spec.Children[1], block, own.Tuples, 0);
  }
  return shape;
}

}
}
}
