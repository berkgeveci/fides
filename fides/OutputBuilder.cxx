//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/OutputBuilder.h>

#include <cstring>
#include <stdexcept>

namespace fides
{

std::string FieldAssociationToString(FieldAssociation a)
{
  switch (a)
  {
    case FieldAssociation::Points:
      return "points";
    case FieldAssociation::Cells:
      return "cells";
    case FieldAssociation::WholeDataSet:
      return "whole_dataset";
    case FieldAssociation::CellGrid:
      return "cellgrid";
  }
  return "";
}

FieldAssociation FieldAssociationFromString(const std::string& s)
{
  if (s == "points")
  {
    return FieldAssociation::Points;
  }
  // The IR layer canonically uses "cells", but the schema layer has
  // historically used "cell_set" for the same association. Accept both
  // so code crossing the two layers (e.g. reading an association out of
  // the schema JSON and feeding it to the IR) works without a separate
  // translator. FieldAssociationToString emits only "cells".
  if (s == "cells" || s == "cell_set")
  {
    return FieldAssociation::Cells;
  }
  if (s == "whole_dataset")
  {
    return FieldAssociation::WholeDataSet;
  }
  if (s == "cellgrid")
  {
    return FieldAssociation::CellGrid;
  }
  throw std::runtime_error("FieldAssociationFromString: unknown association: " + s);
}

namespace
{

DataType ConduitDtypeToFidesDataType(const conduit::DataType& dt)
{
  switch (dt.id())
  {
    case conduit::DataType::FLOAT32_ID:
      return DataType::Float32;
    case conduit::DataType::FLOAT64_ID:
      return DataType::Float64;
    case conduit::DataType::INT8_ID:
      return DataType::Int8;
    case conduit::DataType::INT16_ID:
      return DataType::Int16;
    case conduit::DataType::INT32_ID:
      return DataType::Int32;
    case conduit::DataType::INT64_ID:
      return DataType::Int64;
    case conduit::DataType::UINT8_ID:
      return DataType::UInt8;
    case conduit::DataType::UINT16_ID:
      return DataType::UInt16;
    case conduit::DataType::UINT32_ID:
      return DataType::UInt32;
    case conduit::DataType::UINT64_ID:
      return DataType::UInt64;
    default:
      throw std::runtime_error("BufferFromNode: unsupported Conduit dtype id: " +
                               std::to_string(dt.id()));
  }
}

/// True when the leaf's elements sit back to back in native byte order,
/// i.e. when element_ptr(0) can be handed out as a plain array. A dtype
/// offset is fine (element_ptr accounts for it); a stride wider than the
/// element or a foreign byte order is not.
bool IsContiguousNative(const conduit::DataType& dt)
{
  return dt.stride() == dt.element_bytes() && dt.endianness_matches_machine();
}

} // anonymous namespace

Buffer BufferFromNode(const OutputBuilder& builder,
                      const conduit::Node& parent,
                      const std::string& key)
{
  if (!parent.has_child(key))
  {
    return Buffer{};
  }
  const conduit::Node& node = parent[key];
  const auto& dt = node.dtype();
  const DataType type = ConduitDtypeToFidesDataType(dt);
  const size_t total = static_cast<size_t>(dt.number_of_elements());
  int numComponents = 1;
  const std::string compsKey = key + "_num_components";
  if (parent.has_child(compsKey))
  {
    numComponents = parent[compsKey].to_int32();
    if (numComponents < 1)
    {
      throw std::runtime_error("BufferFromNode: '" + compsKey + "' must be at least 1, got " +
                               std::to_string(numComponents) + ".");
    }
  }
  if (total % static_cast<size_t>(numComponents) != 0)
  {
    throw std::runtime_error("BufferFromNode: '" + key + "' holds " + std::to_string(total) +
                             " values, which is not a multiple of its " +
                             std::to_string(numComponents) + " components.");
  }
  const size_t numValues = total / static_cast<size_t>(numComponents);
  if (total == 0)
  {
    return Buffer(nullptr, 0, numComponents, type, MemorySpace::Host);
  }

  if (!IsContiguousNative(dt))
  {
    // A Buffer is a plain contiguous array, which a strided (or byte
    // swapped) Conduit leaf is not: hand out a compacted copy that the
    // Buffer owns. This is the one case where reading the IR copies.
    conduit::Node compact;
    node.compact_to(compact);
    if (!compact.dtype().endianness_matches_machine())
    {
      compact.endian_swap_to_machine_default();
    }
    const size_t numBytes = total * SizeOfDataType(type);
    std::shared_ptr<void> copy(new char[numBytes], [](void* p) { delete[] static_cast<char*>(p); });
    std::memcpy(copy.get(), compact.element_ptr(0), numBytes);
    return Buffer(std::move(copy), numValues, numComponents, type, MemorySpace::Host);
  }

  // element_ptr(0) rather than data_ptr(): leaves of a compacted tree share
  // one allocation and are told apart by their dtype offset.
  void* ptr = const_cast<void*>(node.element_ptr(0));
  auto sharedPtr = builder.LookupBufferLifetime(ptr);
  if (!sharedPtr)
  {
    // Not bound through BindBuffer (for example data the
    // node itself owns after node.set(...)): a non-owning view, valid as
    // long as the node is.
    sharedPtr = std::shared_ptr<void>(ptr, [](void*) {});
  }
  return Buffer(sharedPtr, numValues, numComponents, type, MemorySpace::Host);
}

conduit::Node& OutputBuilder::AddItem()
{
  return this->Output["items"].append();
}

conduit::Node& OutputBuilder::AddPartition(conduit::Node& item)
{
  return item["partitions"].append();
}

void OutputBuilder::BindBuffer(conduit::Node& parent, const std::string& key, const Buffer& buffer)
{
  if (!buffer.IsValid())
  {
    return;
  }
  // Keep the buffer alive for the lifetime of the IR. Binding the same
  // raw pointer twice is idempotent as long as both Buffers share one
  // shared_ptr control block (e.g. one was copied from the other,
  // possibly through BufferFromNode). Two independent shared_ptrs that
  // happen to own the same memory are a programmer error that cannot be
  // detected here: both would race to free the allocation.
  this->BufferLifetimes[buffer.Data.get()] = buffer.Data;

  // IR buffers are logically read-only views into whatever memory backs
  // them. Conduit's set_external takes a non-const pointer because
  // Conduit doesn't carry const in its data model; the const_cast is a
  // representational concession, not a license for consumers to write
  // through the IR.
  const size_t total = buffer.NumValues * static_cast<size_t>(buffer.NumComponents);
  conduit::Node& dst = parent[key];
  switch (buffer.Type)
  {
    case DataType::Float32:
      dst.set_external(const_cast<float*>(buffer.GetPointer<float>()), total);
      break;
    case DataType::Float64:
      dst.set_external(const_cast<double*>(buffer.GetPointer<double>()), total);
      break;
    case DataType::Int8:
      dst.set_external(const_cast<int8_t*>(buffer.GetPointer<int8_t>()), total);
      break;
    case DataType::Int16:
      dst.set_external(const_cast<int16_t*>(buffer.GetPointer<int16_t>()), total);
      break;
    case DataType::Int32:
      dst.set_external(const_cast<int32_t*>(buffer.GetPointer<int32_t>()), total);
      break;
    case DataType::Int64:
      dst.set_external(const_cast<int64_t*>(buffer.GetPointer<int64_t>()), total);
      break;
    case DataType::UInt8:
      dst.set_external(const_cast<uint8_t*>(buffer.GetPointer<uint8_t>()), total);
      break;
    case DataType::UInt16:
      dst.set_external(const_cast<uint16_t*>(buffer.GetPointer<uint16_t>()), total);
      break;
    case DataType::UInt32:
      dst.set_external(const_cast<uint32_t*>(buffer.GetPointer<uint32_t>()), total);
      break;
    case DataType::UInt64:
      dst.set_external(const_cast<uint64_t*>(buffer.GetPointer<uint64_t>()), total);
      break;
  }
  // The component count of a previous binding of this leaf must not
  // survive it: a scalar rebinding would otherwise be read back with the
  // old tuple shape.
  const std::string componentsKey = key + "_num_components";
  if (buffer.NumComponents != 1)
  {
    parent[componentsKey] = buffer.NumComponents;
  }
  else if (parent.has_child(componentsKey))
  {
    parent.remove(componentsKey);
  }
}

void OutputBuilder::SetAssembly(const conduit::Node& tree)
{
  // Replacing any prior /assembly/ entry is intentional: the caller is
  // the authority on collection structure.
  this->Output["assembly"] = tree;
}

std::shared_ptr<void> OutputBuilder::LookupBufferLifetime(void* rawPtr) const
{
  auto it = this->BufferLifetimes.find(rawPtr);
  if (it == this->BufferLifetimes.end())
  {
    return nullptr;
  }
  return it->second;
}

void OutputBuilder::Reset()
{
  // Clear the IR tree first so no Conduit node still holds an external
  // pointer into memory that the BufferLifetimes drop is about to free.
  this->Output.reset();
  this->BufferLifetimes.clear();
}

} // end namespace fides
