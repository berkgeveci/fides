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

#include <stdexcept>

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

bool IsCustomType(const std::string& type)
{
  return type.find('/') != std::string::npos;
}

} // namespace fides
