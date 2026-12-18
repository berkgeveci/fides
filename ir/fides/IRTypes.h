//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_IRTypes_H_
#define fides_IRTypes_H_

/// \file
/// The vocabulary of the Fides intermediate representation (IR,
/// docs/dev/ir.md), part of the fides_ir library: element types, the Buffer
/// that carries an array and its owner, cell shapes and field associations.
/// fides_ir depends on Conduit only, so that any code can build or read an
/// IR without the rest of Fides.

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <fides/fides_ir_export.h>

namespace fides
{

/// Reserved: the name of the assembly subtree a reader adds itself, with
/// one leaf per item named after it (docs/dev/ir.md, "Assembly"). An
/// IR's own assembly may not use it.
FIDES_IR_EXPORT extern const char* const kAutoNamesAssemblySubtree;

/// Fides-owned field association enum. Used in the output builder interface
/// so that core code does not depend on Viskores or VTK enums.
///
/// \c CellGrid identifies attributes that live on a vtkCellGrid (DG finite
/// element data); they don't fit the points/cells/whole-dataset triad and need
/// to be surfaced separately so consumers can offer their own selection UI for
/// them.
enum class FieldAssociation
{
  Points,
  Cells,
  WholeDataSet,
  CellGrid
};

/// Fides-owned cell shape enum. Values match VTK and Viskores cell type constants
/// so that conversion is a simple cast rather than a per-cell switch.
enum class CellShape : uint8_t
{
  Vertex = 1,
  Line = 3,
  Triangle = 5,
  Quad = 9,
  Tetra = 10,
  Hexahedron = 12,
  Wedge = 13,
  Pyramid = 14
};

/// Fides-owned data type enum for RawArray.
enum class DataType
{
  Float32,
  Float64,
  Int8,
  Int16,
  Int32,
  Int64,
  UInt8,
  UInt16,
  UInt32,
  UInt64
};

/// Returns the size in bytes of a single element of the given DataType.
inline size_t SizeOfDataType(DataType type)
{
  switch (type)
  {
    case DataType::Float32:
      return sizeof(float);
    case DataType::Float64:
      return sizeof(double);
    case DataType::Int8:
      return sizeof(int8_t);
    case DataType::Int16:
      return sizeof(int16_t);
    case DataType::Int32:
      return sizeof(int32_t);
    case DataType::Int64:
      return sizeof(int64_t);
    case DataType::UInt8:
      return sizeof(uint8_t);
    case DataType::UInt16:
      return sizeof(uint16_t);
    case DataType::UInt32:
      return sizeof(uint32_t);
    case DataType::UInt64:
      return sizeof(uint64_t);
    default:
      throw std::runtime_error("Unknown DataType");
  }
}

/// Returns the DataType enum corresponding to the C++ type T.
/// Uses if-constexpr to handle platform-specific type aliases
/// (e.g., char, long, unsigned long may be distinct from stdint types).
template <typename T>
inline DataType GetDataType()
{
  if constexpr (std::is_same_v<T, float>)
    return DataType::Float32;
  else if constexpr (std::is_same_v<T, double>)
    return DataType::Float64;
  else if constexpr (std::is_integral_v<T>)
  {
    if constexpr (std::is_signed_v<T>)
    {
      if constexpr (sizeof(T) == 1)
        return DataType::Int8;
      else if constexpr (sizeof(T) == 2)
        return DataType::Int16;
      else if constexpr (sizeof(T) == 4)
        return DataType::Int32;
      else if constexpr (sizeof(T) == 8)
        return DataType::Int64;
    }
    else
    {
      if constexpr (sizeof(T) == 1)
        return DataType::UInt8;
      else if constexpr (sizeof(T) == 2)
        return DataType::UInt16;
      else if constexpr (sizeof(T) == 4)
        return DataType::UInt32;
      else if constexpr (sizeof(T) == 8)
        return DataType::UInt64;
    }
  }
}

/// Memory address space a Buffer's data pointer is valid in. Today every
/// pointer Fides handles is Host memory; the enum exists so the type is
/// forward-compatible with device-resident buffers (CUDA / HIP) without
/// API churn when those land.
enum class MemorySpace
{
  Host,
  // CudaDevice,
  // HipDevice,
};

/// A neutral buffer type for exchanging array data between DataSource,
/// the intermediate representation (see fides/OutputBuilder.h) and the
/// backend builders. Replaces viskores::cont::UnknownArrayHandle in the
/// core data flow.
///
/// The shared_ptr<void> is the lifetime mechanism: for zero-copy reads
/// (ADIOS inline engine, Conduit nodes) the deleter is a no-op that pins
/// the producer's handle; for synchronous reads it is the default
/// delete[].
///
/// A Buffer is in one of three states:
/// - \e absent: default-constructed, no element type (HasType() is false).
///   It stands for an array that is not there.
/// - \e typed \e empty: no values (NumValues == 0), but an element type and
///   a component count, for example \c Buffer(nullptr, 0, 3,
///   DataType::Float64). It stands for an array of zero tuples: the
///   connectivity of a cell set without cells, an empty block read from a
///   file. HasType() is true and IsValid() is false.
/// - \e valid: data and at least one value (IsValid()).
/// Every Buffer built with the full constructor has a type, so is typed
/// empty when it has no values.
struct FIDES_IR_EXPORT Buffer
{
  /// Refcounted buffer holding the array data.
  std::shared_ptr<void> Data;

  /// Number of elements (not bytes).
  size_t NumValues = 0;

  /// 1 for scalar, 2 or 3 for vector components.
  int NumComponents = 1;

  /// Element data type.
  DataType Type = DataType::Float32;

  /// Memory address space the \c Data pointer is valid in.
  MemorySpace Space = MemorySpace::Host;

  /// Whether \c Type was given (see HasType). Set by the full constructor;
  /// false for a default-constructed (absent) Buffer.
  bool TypeKnown = false;

  Buffer() = default;

  Buffer(std::shared_ptr<void> data,
         size_t numValues,
         int numComponents,
         DataType type,
         MemorySpace space = MemorySpace::Host)
    : Data(std::move(data))
    , NumValues(numValues)
    , NumComponents(numComponents)
    , Type(type)
    , Space(space)
    , TypeKnown(true)
  {
  }

  /// Typed pointer access. Caller must ensure T matches Type.
  template <typename T>
  const T* GetPointer() const
  {
    return static_cast<const T*>(Data.get());
  }

  /// Typed mutable pointer access.
  template <typename T>
  T* GetWritePointer()
  {
    return static_cast<T*>(Data.get());
  }

  /// Get a single element value. Caller must ensure T matches Type and index is valid.
  template <typename T>
  T GetValue(size_t index) const
  {
    return GetPointer<T>()[index];
  }

  /// Total size in bytes.
  size_t GetNumberOfBytes() const
  {
    return NumValues * static_cast<size_t>(NumComponents) * SizeOfDataType(Type);
  }

  /// Whether this Buffer has data: a data pointer and at least one value.
  bool IsValid() const { return Data != nullptr && NumValues > 0; }

  /// Whether this Buffer has an element type and a component count: true
  /// for a valid Buffer and for a typed empty one, false for an absent one.
  /// A Buffer with data is typed even when its members were assigned one
  /// by one.
  bool HasType() const { return TypeKnown || Data != nullptr; }

  /// Whether this Buffer is an array of zero tuples with a known element
  /// type (HasType() and NumValues == 0).
  bool IsTypedEmpty() const { return NumValues == 0 && HasType(); }
};

/// Previous name of Buffer. Kept as an alias while the internal data
/// model layer migrates; new code should use Buffer.
using RawArray = Buffer;

/// Helper to allocate a host Buffer of the given type and size.
template <typename T>
Buffer AllocateBuffer(size_t numValues, int numComponents = 1)
{
  size_t totalElements = numValues * static_cast<size_t>(numComponents);
  std::shared_ptr<void> buf(new T[totalElements], [](void* p) { delete[] static_cast<T*>(p); });
  return Buffer(
    std::move(buf), numValues, numComponents, fides::GetDataType<T>(), MemorySpace::Host);
}

/// Previous name of AllocateBuffer. Kept while the internal data model
/// layer migrates; new code should use AllocateBuffer.
template <typename T>
Buffer AllocateRawArray(size_t numValues, int numComponents = 1)
{
  return AllocateBuffer<T>(numValues, numComponents);
}

/// Converts a fides cell name string to a CellShape enum value.
/// Throws a runtime error for unsupported cell types.
CellShape FIDES_IR_EXPORT ConvertStringToCellShape(const std::string& cellShapeName);

/// Converts a CellShape enum to its fides string name.
std::string FIDES_IR_EXPORT ConvertCellShapeToString(CellShape shape);

/// Returns the number of vertices per cell for the given CellShape.
int FIDES_IR_EXPORT GetCellShapeNumberOfPoints(CellShape shape);

/// Stable string form of a FieldAssociation, used as the
/// /items/[*]/partitions/[*]/fields/[*]/association value in the IR.
FIDES_IR_EXPORT std::string FieldAssociationToString(FieldAssociation a);

/// Inverse of \c FieldAssociationToString. Also accepts the schema
/// spelling "cell_set" for FieldAssociation::Cells. Throws on unknown
/// strings.
FIDES_IR_EXPORT FieldAssociation FieldAssociationFromString(const std::string& s);

} // namespace fides

#endif // fides_IRTypes_H_
