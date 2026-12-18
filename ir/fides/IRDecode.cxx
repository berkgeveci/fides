//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/IRDecode.h>

#include <fides/OutputBuilder.h>

#include <conduit.hpp>

#include <cstring>
#include <memory>
#include <stdexcept>
#include <vector>

namespace fides
{

namespace
{

/// The path of \c node for an error message; "the IR root" for the root.
std::string Where(const conduit::Node& node)
{
  const std::string path = node.path();
  return path.empty() ? std::string("the IR root") : path;
}

/// The first three values of a numeric leaf of element type \c T, read with
/// the layout the leaf declares. Conduit leaves can be strided (a numpy
/// slice) or in a byte order other than the machine's; indexing the raw
/// pointer as a native contiguous array would read the wrong values.
template <typename T>
void ReadTripleValues(const conduit::Node& node, T out[3])
{
  const conduit::DataType& dt = node.dtype();
  if (dt.stride() == dt.element_bytes() && dt.endianness_matches_machine())
  {
    const T* p = static_cast<const T*>(node.element_ptr(0));
    out[0] = p[0];
    out[1] = p[1];
    out[2] = p[2];
    return;
  }
  conduit::Node compact;
  node.compact_to(compact);
  if (!compact.dtype().endianness_matches_machine())
  {
    compact.endian_swap_to_machine_default();
  }
  const T* p = static_cast<const T*>(compact.element_ptr(0));
  out[0] = p[0];
  out[1] = p[1];
  out[2] = p[2];
}

} // anonymous namespace

const conduit::Node& RequireChild(const conduit::Node& node, const std::string& key)
{
  if (!node.has_child(key))
  {
    throw std::runtime_error("Fides IR: " + Where(node) + " is missing the required child '" + key +
                             "'.");
  }
  return node[key];
}

void ReadInt64Triple(const conduit::Node& node, int64_t out[3])
{
  if (!node.dtype().is_int64() || node.dtype().number_of_elements() < 3)
  {
    throw std::runtime_error("Fides IR: " + Where(node) + " must be an int64 triple, found " +
                             node.dtype().name() + "[" +
                             std::to_string(node.dtype().number_of_elements()) + "].");
  }
  ReadTripleValues(node, out);
}

void ReadFloat64Triple(const conduit::Node& node, double out[3])
{
  if (!node.dtype().is_float64() || node.dtype().number_of_elements() < 3)
  {
    throw std::runtime_error("Fides IR: " + Where(node) + " must be a float64 triple, found " +
                             node.dtype().name() + "[" +
                             std::to_string(node.dtype().number_of_elements()) + "].");
  }
  ReadTripleValues(node, out);
}

void ReadCellSetStart(const conduit::Node& cellSet, int64_t out[3])
{
  out[0] = out[1] = out[2] = 0;
  if (cellSet.has_child("start"))
  {
    ReadInt64Triple(cellSet["start"], out);
  }
}

Buffer RequireBuffer(const OutputBuilder& builder,
                     const conduit::Node& parent,
                     const std::string& key)
{
  RequireChild(parent, key);
  Buffer buffer = BufferFromNode(builder, parent, key);
  if (!buffer.HasType())
  {
    throw std::runtime_error("Fides IR: " + Where(parent[key]) + " must be a numeric array.");
  }
  return buffer;
}

Buffer FlatBufferFromNode(const OutputBuilder& builder,
                          const conduit::Node& parent,
                          const std::string& key)
{
  Buffer buffer = BufferFromNode(builder, parent, key);
  if (buffer.NumComponents > 1)
  {
    buffer.NumValues *= static_cast<size_t>(buffer.NumComponents);
    buffer.NumComponents = 1;
  }
  return buffer;
}

bool IsFusionType(const std::string& type)
{
  return type.rfind("fides/", 0) == 0;
}

namespace
{

struct TypeName
{
  DataType Type;
  const char* Name;
};

const TypeName TypeNames[] = {
  { DataType::Float32, "float32" }, { DataType::Float64, "float64" },
  { DataType::Int8, "int8" },       { DataType::Int16, "int16" },
  { DataType::Int32, "int32" },     { DataType::Int64, "int64" },
  { DataType::UInt8, "uint8" },     { DataType::UInt16, "uint16" },
  { DataType::UInt32, "uint32" },   { DataType::UInt64, "uint64" },
};

/// Calls \c f with a value of the C++ type of \c type.
template <typename F>
void WithType(DataType type, F&& f)
{
  switch (type)
  {
    case DataType::Float32:
      f(float{});
      break;
    case DataType::Float64:
      f(double{});
      break;
    case DataType::Int8:
      f(std::int8_t{});
      break;
    case DataType::Int16:
      f(std::int16_t{});
      break;
    case DataType::Int32:
      f(std::int32_t{});
      break;
    case DataType::Int64:
      f(std::int64_t{});
      break;
    case DataType::UInt8:
      f(std::uint8_t{});
      break;
    case DataType::UInt16:
      f(std::uint16_t{});
      break;
    case DataType::UInt32:
      f(std::uint32_t{});
      break;
    case DataType::UInt64:
      f(std::uint64_t{});
      break;
  }
}

/// Scalar \c i of \c buffer (tuples flattened) as an int64 or a double.
std::int64_t Int64At(const Buffer& buffer, size_t i)
{
  std::int64_t result = 0;
  WithType(buffer.Type, [&](auto tag) {
    using T = decltype(tag);
    result = static_cast<std::int64_t>(buffer.GetPointer<T>()[i]);
  });
  return result;
}

/// A new Buffer of \c tuples x \c components values of \c type, or a typed
/// empty one for no tuples.
Buffer Allocate(size_t tuples, int components, DataType type)
{
  const size_t bytes = tuples * static_cast<size_t>(components) * SizeOfDataType(type);
  std::shared_ptr<void> data;
  if (bytes > 0)
  {
    data = std::shared_ptr<void>(new char[bytes], std::default_delete<char[]>());
  }
  return Buffer(data, tuples, components, type);
}

std::int64_t Int64Child(const conduit::Node& node, const std::string& key)
{
  return RequireChild(node, key).to_int64();
}

/// The children of a list \c key of \c node (components, axes, parts),
/// each an entry with \c values, materialized.
std::vector<Buffer> ListChildren(const OutputBuilder& builder,
                                 const conduit::Node& node,
                                 const std::string& key)
{
  const conduit::Node& list = RequireChild(node, key);
  std::vector<Buffer> result;
  for (conduit::index_t i = 0; i < list.number_of_children(); ++i)
  {
    result.push_back(MaterializeArray(builder, list.child(i), "values"));
  }
  return result;
}

/// Copies \c count tuples of \c tupleBytes bytes from \c from (tuple
/// \c first) to \c to (tuple \c at).
void CopyTuples(const Buffer& from, size_t first, Buffer& to, size_t at, size_t count)
{
  if (count == 0)
  {
    return;
  }
  const size_t tupleBytes = static_cast<size_t>(to.NumComponents) * SizeOfDataType(to.Type);
  std::memcpy(static_cast<char*>(to.Data.get()) + at * tupleBytes,
              static_cast<const char*>(from.Data.get()) + first * tupleBytes,
              count * tupleBytes);
}

void RequireLike(const Buffer& part, const Buffer& out, const conduit::Node& node)
{
  if (part.Type != out.Type || part.NumComponents != out.NumComponents)
  {
    throw std::runtime_error("Fides IR: " + Where(node) +
                             " combines arrays of different element types or component counts.");
  }
}

/// The values of descriptor \c node, before num_tuples / num_components
/// regroups them.
Buffer ComputeDescriptor(const OutputBuilder& builder, const conduit::Node& node)
{
  const std::string kind = RequireChild(node, "kind").as_string();
  const DataType type = DataTypeFromName(RequireChild(node, "dtype").as_string());

  if (kind == "soa" || kind == "cartesian")
  {
    const auto parts = ListChildren(builder, node, kind == "soa" ? "components" : "axes");
    if (parts.empty())
    {
      throw std::runtime_error("Fides IR: " + Where(node) + " has no arrays.");
    }
    size_t tuples = 1;
    for (const auto& part : parts)
    {
      if (part.Type != type || part.NumComponents != 1)
      {
        throw std::runtime_error("Fides IR: " + Where(node) + " needs scalar arrays of its dtype.");
      }
      tuples = kind == "soa" ? part.NumValues : tuples * part.NumValues;
      if (kind == "soa" && part.NumValues != parts.front().NumValues)
      {
        throw std::runtime_error("Fides IR: " + Where(node) +
                                 "'s components have different lengths.");
      }
    }
    const int components = static_cast<int>(parts.size());
    Buffer out = Allocate(tuples, components, type);
    const size_t es = SizeOfDataType(type);
    char* to = static_cast<char*>(out.Data.get());
    for (size_t t = 0; t < tuples; ++t)
    {
      size_t rest = t;
      for (int c = 0; c < components; ++c)
      {
        size_t index = t;
        if (kind == "cartesian")
        {
          // The first axis fastest.
          index = rest % parts[c].NumValues;
          rest /= parts[c].NumValues;
        }
        std::memcpy(to + (t * components + c) * es,
                    static_cast<const char*>(parts[c].Data.get()) + index * es,
                    es);
      }
    }
    return out;
  }
  if (kind == "constant")
  {
    const Buffer value = MaterializeArray(builder, node, "value");
    const size_t size = static_cast<size_t>(Int64Child(node, "size"));
    const int components = static_cast<int>(value.NumValues) * value.NumComponents;
    if (value.Type != type || components < 1)
    {
      throw std::runtime_error("Fides IR: " + Where(node) + " needs a value of its dtype.");
    }
    Buffer out = Allocate(size, components, type);
    Buffer one = value;
    one.NumComponents = components;
    one.NumValues = 1;
    for (size_t t = 0; t < size; ++t)
    {
      CopyTuples(one, 0, out, t, 1);
    }
    return out;
  }
  if (kind == "counting")
  {
    const size_t size = static_cast<size_t>(Int64Child(node, "size"));
    const double start = RequireChild(node, "start").to_float64();
    const double step = RequireChild(node, "step").to_float64();
    Buffer out = Allocate(size, 1, type);
    WithType(type, [&](auto tag) {
      using T = decltype(tag);
      T* to = out.GetWritePointer<T>();
      for (size_t k = 0; k < size; ++k)
      {
        to[k] = static_cast<T>(start + static_cast<double>(k) * step);
      }
    });
    return out;
  }
  if (kind == "uniform")
  {
    int64_t dims[3];
    double origin[3] = { 0, 0, 0 };
    double spacing[3] = { 1, 1, 1 };
    ReadInt64Triple(RequireChild(node, "dims"), dims);
    if (node.has_child("origin"))
    {
      ReadFloat64Triple(node["origin"], origin);
    }
    if (node.has_child("spacing"))
    {
      ReadFloat64Triple(node["spacing"], spacing);
    }
    double direction[9] = { 1, 0, 0, 0, 1, 0, 0, 0, 1 };
    if (node.has_child("direction"))
    {
      conduit::Node values;
      node["direction"].to_float64_array(values);
      if (values.dtype().number_of_elements() != 9)
      {
        throw std::runtime_error("Fides IR: " + Where(node) + "/direction needs 9 values.");
      }
      for (int i = 0; i < 9; ++i)
      {
        direction[i] = values.as_float64_ptr()[i];
      }
    }
    const size_t nx = static_cast<size_t>(dims[0]);
    const size_t ny = static_cast<size_t>(dims[1]);
    const size_t tuples = nx * ny * static_cast<size_t>(dims[2]);
    Buffer out = Allocate(tuples, 3, DataType::Float64);
    double* to = out.GetWritePointer<double>();
    for (size_t t = 0; t < tuples; ++t)
    {
      const double ijk[3] = { static_cast<double>(t % nx) * spacing[0],
                              static_cast<double>((t / nx) % ny) * spacing[1],
                              static_cast<double>(t / (nx * ny)) * spacing[2] };
      for (int r = 0; r < 3; ++r)
      {
        to[t * 3 + r] = origin[r] + direction[r * 3] * ijk[0] + direction[r * 3 + 1] * ijk[1] +
          direction[r * 3 + 2] * ijk[2];
      }
    }
    return out;
  }
  if (kind == "view" || kind == "strided")
  {
    const Buffer base = MaterializeArray(builder, node, "base");
    const size_t size = static_cast<size_t>(Int64Child(node, "size"));
    const size_t start = static_cast<size_t>(Int64Child(node, kind == "view" ? "start" : "offset"));
    const size_t stride = kind == "view" ? 1 : static_cast<size_t>(Int64Child(node, "stride"));
    if (size > 0 && start + (size - 1) * stride >= base.NumValues)
    {
      throw std::runtime_error("Fides IR: " + Where(node) + " reads past the end of its base (" +
                               std::to_string(base.NumValues) + " tuples).");
    }
    Buffer out = Allocate(size, base.NumComponents, base.Type);
    RequireLike(base, out, node);
    for (size_t k = 0; k < size; ++k)
    {
      CopyTuples(base, start + k * stride, out, k, 1);
    }
    return out;
  }
  if (kind == "permutation")
  {
    const Buffer base = MaterializeArray(builder, node, "base");
    const Buffer ids = MaterializeArray(builder, node, "ids");
    const size_t n = ids.NumValues * static_cast<size_t>(ids.NumComponents);
    Buffer out = Allocate(n, base.NumComponents, base.Type);
    for (size_t k = 0; k < n; ++k)
    {
      const std::int64_t id = Int64At(ids, k);
      if (id < 0 || static_cast<size_t>(id) >= base.NumValues)
      {
        throw std::runtime_error("Fides IR: " + Where(node) + " has id " + std::to_string(id) +
                                 " at " + std::to_string(k) + ", outside its base (" +
                                 std::to_string(base.NumValues) + " tuples).");
      }
      CopyTuples(base, static_cast<size_t>(id), out, k, 1);
    }
    return out;
  }
  if (kind == "concatenate")
  {
    const auto parts = ListChildren(builder, node, "parts");
    if (parts.empty())
    {
      throw std::runtime_error("Fides IR: " + Where(node) + " has no parts.");
    }
    size_t tuples = 0;
    for (const auto& part : parts)
    {
      tuples += part.NumValues;
    }
    Buffer out = Allocate(tuples, parts.front().NumComponents, parts.front().Type);
    size_t at = 0;
    for (const auto& part : parts)
    {
      RequireLike(part, out, node);
      CopyTuples(part, 0, out, at, part.NumValues);
      at += part.NumValues;
    }
    return out;
  }
  throw std::runtime_error("Fides IR: " + Where(node) + " has unknown kind '" + kind + "'.");
}

} // namespace

std::string DataTypeName(DataType type)
{
  for (const auto& entry : TypeNames)
  {
    if (entry.Type == type)
    {
      return entry.Name;
    }
  }
  throw std::runtime_error("Unknown DataType");
}

DataType DataTypeFromName(const std::string& name)
{
  for (const auto& entry : TypeNames)
  {
    if (name == entry.Name)
    {
      return entry.Type;
    }
  }
  throw std::runtime_error("Unknown element type '" + name +
                           "' (one of float32, float64, int8, int16, int32, int64, uint8, uint16, "
                           "uint32, uint64).");
}

bool IsArrayDescriptor(const conduit::Node& parent, const std::string& key)
{
  if (!parent.dtype().is_object() || !parent.has_child(key))
  {
    return false;
  }
  const conduit::Node& node = parent[key];
  return node.dtype().is_object() && node.has_child("kind");
}

Buffer MaterializeArray(const OutputBuilder& builder,
                        const conduit::Node& parent,
                        const std::string& key)
{
  if (!IsArrayDescriptor(parent, key))
  {
    return BufferFromNode(builder, parent, key);
  }
  const conduit::Node& node = parent[key];
  Buffer values = ComputeDescriptor(builder, node);
  const size_t tuples = static_cast<size_t>(Int64Child(node, "num_tuples"));
  const int components = static_cast<int>(Int64Child(node, "num_components"));
  const size_t total = values.NumValues * static_cast<size_t>(values.NumComponents);
  if (components < 1 || tuples * static_cast<size_t>(components) != total)
  {
    throw std::runtime_error("Fides IR: " + Where(node) + " computes " + std::to_string(total) +
                             " values, not " + std::to_string(tuples) + " tuples of " +
                             std::to_string(components) + ".");
  }
  values.NumValues = tuples;
  values.NumComponents = components;
  return values;
}

} // namespace fides
