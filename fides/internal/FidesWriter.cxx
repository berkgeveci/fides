//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/FidesWriter.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <fides/internal/AssemblyNodeName.h>
#include <fides/internal/MpiHelper.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>

#include <adios2.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
#include FIDES_RAPIDJSON(rapidjson/prettywriter.h)
#include FIDES_RAPIDJSON(rapidjson/stringbuffer.h)
#include FIDES_RAPIDJSON(rapidjson/writer.h)
// clang-format on

#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#if SIZE_MAX == UCHAR_MAX
#define FIDES_MPI_SIZE_T MPI_UNSIGNED_CHAR
#elif SIZE_MAX == USHRT_MAX
#define FIDES_MPI_SIZE_T MPI_UNSIGNED_SHORT
#elif SIZE_MAX == UINT_MAX
#define FIDES_MPI_SIZE_T MPI_UNSIGNED
#elif SIZE_MAX == ULONG_MAX
#define FIDES_MPI_SIZE_T MPI_UNSIGNED_LONG
#elif SIZE_MAX == ULLONG_MAX
#define FIDES_MPI_SIZE_T MPI_UNSIGNED_LONG_LONG
#else
#define FIDES_MPI_SIZE_T MPI_UNSIGNED_LONG
#endif

namespace fides
{

namespace
{

/// Helper: write a typed buffer to ADIOS with selection. Throws when the
/// variable is not defined with element type \c T: dropping the block would
/// shift the blocks of the later partitions onto the earlier ones on read.
/// The planning phase checks the element types of every array before
/// anything is put (see CheckArrayTypesOf and CheckArrayTypesAgreed), so
/// this is only a guard.
template <typename T>
void PutTypedArray(adios2::IO& io,
                   adios2::Engine& engine,
                   const std::string& name,
                   const void* data,
                   const std::vector<size_t>& shape,
                   const std::vector<size_t>& offset,
                   const std::vector<size_t>& count)
{
  auto var = io.InquireVariable<T>(name);
  if (!var)
  {
    const std::string defined = io.VariableType(name);
    throw std::runtime_error("FidesWriter: cannot put an array of element type " +
                             adios2::GetType<T>() + " to the variable '" + name + "', which " +
                             (defined.empty() ? std::string("is not defined")
                                              : "is defined with element type " + defined) +
                             ".");
  }
  var.SetShape(shape);
  adios2::Box<adios2::Dims> sel(offset, count);
  var.SetSelection(sel);
  engine.Put<T>(var, static_cast<const T*>(data));
}

/// Dispatch PutTypedArray based on DataType.
void PutRawArray(adios2::IO& io,
                 adios2::Engine& engine,
                 const std::string& name,
                 const RawArray& raw,
                 const std::vector<size_t>& shape,
                 const std::vector<size_t>& offset,
                 const std::vector<size_t>& count)
{
  switch (raw.Type)
  {
    case DataType::Float32:
      PutTypedArray<float>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::Float64:
      PutTypedArray<double>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::Int8:
      PutTypedArray<int8_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::Int16:
      PutTypedArray<int16_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::Int32:
      PutTypedArray<int32_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::Int64:
      PutTypedArray<int64_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::UInt8:
      PutTypedArray<uint8_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::UInt16:
      PutTypedArray<uint16_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::UInt32:
      PutTypedArray<uint32_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    case DataType::UInt64:
      PutTypedArray<uint64_t>(io, engine, name, raw.Data.get(), shape, offset, count);
      break;
    default:
      throw std::runtime_error("PutRawArray: unsupported DataType");
  }
}

/// Put an empty block of an already-defined global variable of element type
/// \c T at \c offset in its first dimension, whose global size is \c total,
/// keeping its other dimensions (the components). Returns false when the
/// variable is not defined with that type.
template <typename T>
bool PutEmptyTypedBlock(adios2::IO& io,
                        adios2::Engine& engine,
                        const std::string& name,
                        size_t total,
                        size_t offset)
{
  auto var = io.InquireVariable<T>(name);
  if (!var)
  {
    return false;
  }
  adios2::Dims shape = var.Shape();
  adios2::Dims start(shape.size(), 0);
  adios2::Dims count = var.Count();
  shape[0] = total;
  start[0] = offset;
  count[0] = 0;
  var.SetShape(shape);
  var.SetSelection({ start, count });
  engine.Put<T>(var, static_cast<const T*>(nullptr));
  return true;
}

/// Put an empty block of the global variable \c name, for a partition that
/// has none of its values (a partition with points but no cells, without
/// cells of one polydata kind, or without a field that other partitions
/// have), so that the variable keeps one block per partition: the reader
/// pairs blocks with partitions by position. The element type is the one
/// the variable was defined with, which the partition may not know. Only
/// the BP5 and SST engines read such a block back (see
/// EngineReadsEmptyBlocks).
void PutEmptyBlock(adios2::IO& io,
                   adios2::Engine& engine,
                   const std::string& name,
                   size_t total,
                   size_t offset)
{
  const bool put = PutEmptyTypedBlock<float>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<double>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<int8_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<int16_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<int32_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<int64_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<uint8_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<uint16_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<uint32_t>(io, engine, name, total, offset) ||
    PutEmptyTypedBlock<uint64_t>(io, engine, name, total, offset);
  if (!put)
  {
    throw std::runtime_error("FidesWriter: variable '" + name + "' is not defined.");
  }
}

/// Define an ADIOS variable based on DataType.
template <typename T>
void DefineTypedVariable(adios2::IO& io,
                         const std::string& name,
                         const std::vector<size_t>& shape,
                         const std::vector<size_t>& offset,
                         const std::vector<size_t>& count)
{
  io.DefineVariable<T>(name, shape, offset, count);
}

void DefineVariable(adios2::IO& io,
                    const std::string& name,
                    DataType type,
                    const std::vector<size_t>& shape,
                    const std::vector<size_t>& offset,
                    const std::vector<size_t>& count)
{
  switch (type)
  {
    case DataType::Float32:
      DefineTypedVariable<float>(io, name, shape, offset, count);
      break;
    case DataType::Float64:
      DefineTypedVariable<double>(io, name, shape, offset, count);
      break;
    case DataType::Int8:
      DefineTypedVariable<int8_t>(io, name, shape, offset, count);
      break;
    case DataType::Int16:
      DefineTypedVariable<int16_t>(io, name, shape, offset, count);
      break;
    case DataType::Int32:
      DefineTypedVariable<int32_t>(io, name, shape, offset, count);
      break;
    case DataType::Int64:
      DefineTypedVariable<int64_t>(io, name, shape, offset, count);
      break;
    case DataType::UInt8:
      DefineTypedVariable<uint8_t>(io, name, shape, offset, count);
      break;
    case DataType::UInt16:
      DefineTypedVariable<uint16_t>(io, name, shape, offset, count);
      break;
    case DataType::UInt32:
      DefineTypedVariable<uint32_t>(io, name, shape, offset, count);
      break;
    case DataType::UInt64:
      DefineTypedVariable<uint64_t>(io, name, shape, offset, count);
      break;
    default:
      throw std::runtime_error("DefineVariable: unsupported DataType");
  }
}

/// Put an already-defined ADIOS2 local variable: resize its block to
/// \c numTuples (× \c numComp when > 1) and Put the buffer. Local variables
/// write one block per engine.Put call, which is what the cellgrid reader
/// iterates via BlocksInfo (one block per partition).
///
/// Multi-component data is stored as a 2-D block [numTuples, numComp] so
/// the per-tuple stride is preserved on read. The reader counts tuples
/// (e.g. cells via the connectivity variable's outer dimension), so a
/// flat 1-D block would mis-report the cell count.
template <typename T>
void PutLocalTyped(adios2::IO& io,
                   adios2::Engine& engine,
                   const std::string& name,
                   const void* data,
                   size_t numTuples,
                   size_t numComp = 1)
{
  auto var = io.InquireVariable<T>(name);
  if (!var)
  {
    // A dropped Put would leave this variable a block short, and the
    // reader pairs blocks with partitions by position.
    throw std::runtime_error("FidesWriter: variable '" + name +
                             "' was not defined with this element type.");
  }
  if (numComp > 1)
  {
    var.SetSelection({ {}, { numTuples, numComp } });
  }
  else
  {
    var.SetSelection({ {}, { numTuples } });
  }
  engine.Put<T>(var, static_cast<const T*>(data));
}

/// Dispatch PutLocalTyped based on DataType.
void PutLocalRawArray(adios2::IO& io,
                      adios2::Engine& engine,
                      const std::string& name,
                      const RawArray& raw)
{
  const size_t nComp = raw.NumComponents > 1 ? static_cast<size_t>(raw.NumComponents) : 1;
  switch (raw.Type)
  {
    case DataType::Float32:
      PutLocalTyped<float>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::Float64:
      PutLocalTyped<double>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::Int8:
      PutLocalTyped<int8_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::Int16:
      PutLocalTyped<int16_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::Int32:
      PutLocalTyped<int32_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::Int64:
      PutLocalTyped<int64_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::UInt8:
      PutLocalTyped<uint8_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::UInt16:
      PutLocalTyped<uint16_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::UInt32:
      PutLocalTyped<uint32_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    case DataType::UInt64:
      PutLocalTyped<uint64_t>(io, engine, name, raw.Data.get(), raw.NumValues, nComp);
      break;
    default:
      throw std::runtime_error("PutLocalRawArray: unsupported DataType");
  }
}

/// Define a local (one-block-per-Put) ADIOS2 variable of the given
/// DataType. The block count is set per-Put via PutLocalRawArray, so
/// the count passed at definition time is just a placeholder.
void DefineLocalVariable(adios2::IO& io, const std::string& name, DataType type)
{
  const std::vector<size_t> empty{};
  const std::vector<size_t> one{ 1 };
  switch (type)
  {
    case DataType::Float32:
      io.DefineVariable<float>(name, empty, empty, one);
      break;
    case DataType::Float64:
      io.DefineVariable<double>(name, empty, empty, one);
      break;
    case DataType::Int8:
      io.DefineVariable<int8_t>(name, empty, empty, one);
      break;
    case DataType::Int16:
      io.DefineVariable<int16_t>(name, empty, empty, one);
      break;
    case DataType::Int32:
      io.DefineVariable<int32_t>(name, empty, empty, one);
      break;
    case DataType::Int64:
      io.DefineVariable<int64_t>(name, empty, empty, one);
      break;
    case DataType::UInt8:
      io.DefineVariable<uint8_t>(name, empty, empty, one);
      break;
    case DataType::UInt16:
      io.DefineVariable<uint16_t>(name, empty, empty, one);
      break;
    case DataType::UInt32:
      io.DefineVariable<uint32_t>(name, empty, empty, one);
      break;
    case DataType::UInt64:
      io.DefineVariable<uint64_t>(name, empty, empty, one);
      break;
    default:
      throw std::runtime_error("DefineLocalVariable: unsupported DataType");
  }
}

/// Build the full ADIOS2 variable name "group/arrayName" that goes into
/// the per-(attr,ct) /values and /connectivity ADIOS2 attributes. If
/// the group is empty the name is just the array name; if the array
/// name is also empty the variable is omitted from the schema.
std::string CellGridVariableName(const std::string& group, const std::string& name)
{
  if (group.empty())
  {
    return name;
  }
  return group + "/" + name;
}

/// Validate that a PartitionInfo has the required fields for its type combination.
void ValidatePartitionInfo(const PartitionInfo& info)
{
  // An array that says it has values must have the buffer they are put from.
  auto requireBuffer = [](const RawArray& array, const char* name) {
    if (array.NumValues > 0 && !array.Data)
    {
      throw std::runtime_error(std::string("The ") + name + " of a partition have " +
                               std::to_string(array.NumValues) + " values but no data buffer.");
    }
  };
  if (info.Coordinates == PartitionInfo::CoordType::Rectilinear)
  {
    requireBuffer(info.XCoords, "XCoords");
    requireBuffer(info.YCoords, "YCoords");
    requireBuffer(info.ZCoords, "ZCoords");
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit)
  {
    requireBuffer(info.ExplicitCoords, "ExplicitCoords");
    // They are put as NumValues points of 3 coordinates each.
    if (info.ExplicitCoords.NumValues > 0 && info.ExplicitCoords.NumComponents != 3)
    {
      throw std::runtime_error("The ExplicitCoords of a partition must have 3 components, not " +
                               std::to_string(info.ExplicitCoords.NumComponents) + ".");
    }
  }
  if (info.Cells == PartitionInfo::CellType::SingleType)
  {
    requireBuffer(info.SingleTypeConnectivity, "SingleTypeConnectivity");
  }
  else if (info.Cells == PartitionInfo::CellType::Explicit)
  {
    requireBuffer(info.ExplicitCellTypes, "ExplicitCellTypes");
    requireBuffer(info.ExplicitNumVerts, "ExplicitNumVerts");
    requireBuffer(info.ExplicitConnectivity, "ExplicitConnectivity");
  }
  else if (info.Cells == PartitionInfo::CellType::PolyData)
  {
    requireBuffer(info.PolyDataVertsOffsets, "PolyDataVertsOffsets");
    requireBuffer(info.PolyDataVertsConnectivity, "PolyDataVertsConnectivity");
    requireBuffer(info.PolyDataLinesOffsets, "PolyDataLinesOffsets");
    requireBuffer(info.PolyDataLinesConnectivity, "PolyDataLinesConnectivity");
    requireBuffer(info.PolyDataPolysOffsets, "PolyDataPolysOffsets");
    requireBuffer(info.PolyDataPolysConnectivity, "PolyDataPolysConnectivity");
    requireBuffer(info.PolyDataStripsOffsets, "PolyDataStripsOffsets");
    requireBuffer(info.PolyDataStripsConnectivity, "PolyDataStripsConnectivity");
  }

  // Uniform and rectilinear coordinates are written as the grid they
  // describe, whose cells are implied: the file has no variables for other
  // cells with them, and the reader no data model.
  if (info.Coordinates != PartitionInfo::CoordType::Explicit &&
      info.Cells != PartitionInfo::CellType::Structured)
  {
    const bool uniform = info.Coordinates == PartitionInfo::CoordType::Uniform;
    throw std::runtime_error(
      std::string("A partition has ") + (uniform ? "uniform" : "rectilinear") +
      " coordinates but cells that are not structured (single-type, explicit or polydata). " +
      (uniform ? "Uniform" : "Rectilinear") +
      " coordinates can only be written with structured cells; give the points of such a "
      "partition as explicit coordinates.");
  }

  if (info.Coordinates == PartitionInfo::CoordType::Uniform &&
      info.Cells == PartitionInfo::CellType::Structured)
  {
    if (info.Dims[0] == 0 || info.Dims[1] == 0 || info.Dims[2] == 0)
    {
      throw std::runtime_error("Uniform/Structured partition requires non-zero Dims.");
    }
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Rectilinear &&
           info.Cells == PartitionInfo::CellType::Structured)
  {
    if (info.XCoords.NumValues == 0 || info.YCoords.NumValues == 0 || info.ZCoords.NumValues == 0)
    {
      throw std::runtime_error(
        "Rectilinear/Structured partition requires non-empty XCoords, YCoords, ZCoords.");
    }
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit &&
           info.Cells == PartitionInfo::CellType::Structured)
  {
    if (info.ExplicitCoords.NumValues == 0)
    {
      throw std::runtime_error("Explicit/Structured partition requires non-empty ExplicitCoords.");
    }
    if (info.Dims[0] == 0 || info.Dims[1] == 0 || info.Dims[2] == 0)
    {
      throw std::runtime_error("Explicit/Structured partition requires non-zero Dims.");
    }
    // The reader lays the points out by the dims, and the writer puts the
    // fields by the number of points.
    const size_t fromDims = info.Dims[0] * info.Dims[1] * info.Dims[2];
    if (info.ExplicitCoords.NumValues != fromDims)
    {
      throw std::runtime_error("Explicit/Structured partition has " +
                               std::to_string(info.ExplicitCoords.NumValues) +
                               " points but its Dims (" + std::to_string(info.Dims[0]) + " x " +
                               std::to_string(info.Dims[1]) + " x " + std::to_string(info.Dims[2]) +
                               ") call for " + std::to_string(fromDims) + ".");
    }
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit &&
           info.Cells == PartitionInfo::CellType::SingleType)
  {
    if (info.ExplicitCoords.NumValues == 0)
    {
      throw std::runtime_error("Explicit/SingleType partition requires non-empty ExplicitCoords.");
    }
    // Empty connectivity is a partition with points but no cells.
    if (info.SingleTypeConnectivity.NumValues > 0 && info.VertsPerCell <= 0)
    {
      throw std::runtime_error("Explicit/SingleType partition requires VertsPerCell > 0.");
    }
    // The cells are counted from the connectivity: a remainder would be
    // put, and read back as part of no cell.
    if (info.VertsPerCell > 0 &&
        info.SingleTypeConnectivity.NumValues % static_cast<size_t>(info.VertsPerCell) != 0)
    {
      throw std::runtime_error("Explicit/SingleType partition has " +
                               std::to_string(info.SingleTypeConnectivity.NumValues) +
                               " connectivity entries, which is not a whole number of cells of " +
                               std::to_string(info.VertsPerCell) + " vertices.");
    }
    // The schema names the cell shape, also when the partition has no cells.
    try
    {
      ConvertCellShapeToString(info.SingleCellShape);
    }
    catch (const std::exception&)
    {
      throw std::runtime_error("Explicit/SingleType partition has an unknown SingleCellShape (" +
                               std::to_string(static_cast<long long>(info.SingleCellShape)) + ").");
    }
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit &&
           info.Cells == PartitionInfo::CellType::Explicit)
  {
    if (info.ExplicitCoords.NumValues == 0)
    {
      throw std::runtime_error("Explicit/Explicit partition requires non-empty ExplicitCoords.");
    }
    // Empty ExplicitCellTypes is a partition with points but no cells.
    if (info.ExplicitNumVerts.NumValues != info.ExplicitCellTypes.NumValues)
    {
      throw std::runtime_error(
        "Explicit/Explicit partition requires one ExplicitNumVerts value per cell.");
    }
    if (info.ExplicitCellTypes.NumValues > 0 && info.ExplicitConnectivity.NumValues == 0)
    {
      throw std::runtime_error(
        "Explicit/Explicit partition requires non-empty ExplicitConnectivity.");
    }
  }
}

// --- What "has data" means ---
//
// A partition without data is dropped before anything else looks at it, and
// a target (the partitioned dataset of Write, or a collection item) has data
// in a step when one of its partitions on some rank has. These two functions
// are the only definition of it.

/// A data set partition has data when it has at least one point. (The VTK
/// and Viskores extraction already drop partitions without points.)
bool HasData(const PartitionInfo& p)
{
  return p.NumberOfPoints() > 0;
}

/// A cell-grid partition has data when it has cells: when the connectivity
/// of its shape attribute is not empty for one of its cell types. A cell
/// type whose shape attribute has no connectivity role counts when any of
/// its shape roles has data.
bool HasData(const CellGridPartitionInfo& p)
{
  for (const auto& attr : p.Attributes)
  {
    if (!attr.IsShape)
    {
      continue;
    }
    for (const auto& perType : attr.PerCellType)
    {
      auto conn = perType.Roles.find("connectivity");
      if (conn != perType.Roles.end())
      {
        if (conn->second.Data.NumValues > 0)
        {
          return true;
        }
        continue;
      }
      for (const auto& role : perType.Roles)
      {
        if (role.second.Data.NumValues > 0)
        {
          return true;
        }
      }
    }
  }
  return false;
}

/// The partitions of \c partitions that have data.
template <typename T>
std::vector<T> WithData(const std::vector<T>& partitions)
{
  std::vector<T> out;
  for (const auto& p : partitions)
  {
    if (HasData(p))
    {
      out.push_back(p);
    }
  }
  return out;
}

/// Check data set partitions (with data) before any collective call: each
/// must be valid, and all must share one coordinate type and cell type, and,
/// those with cells of a single type, one cell shape.
/// \c itemName names the collection item they belong to, if any. Returns
/// the error, or an empty string when the partitions can be written.
std::string CheckDataSetPartitions(const std::vector<PartitionInfo>& partitions,
                                   const std::string& itemName)
{
  try
  {
    for (const auto& p : partitions)
    {
      ValidatePartitionInfo(p);
    }
  }
  catch (const std::exception& e)
  {
    return e.what();
  }
  for (size_t i = 1; i < partitions.size(); ++i)
  {
    if (partitions[i].Coordinates != partitions[0].Coordinates ||
        partitions[i].Cells != partitions[0].Cells)
    {
      const std::string which = itemName.empty()
        ? "All partitions must have the same CoordType and CellType"
        : "All partitions of dataset '" + itemName + "' must share CoordType and CellType";
      return which + ". Partition 0 has " + partitions[0].GetDataModelTypeString() +
        " but partition " + std::to_string(i) + " has " + partitions[i].GetDataModelTypeString() +
        ".";
    }
  }
  // The schema names one cell shape for a single-type cell set.
  const PartitionInfo* withCells = nullptr;
  size_t withCellsIndex = 0;
  for (size_t i = 0; i < partitions.size(); ++i)
  {
    const auto& p = partitions[i];
    if (p.Cells != PartitionInfo::CellType::SingleType || p.NumberOfCells() == 0)
    {
      continue;
    }
    if (!withCells)
    {
      withCells = &p;
      withCellsIndex = i;
    }
    else if (p.SingleCellShape != withCells->SingleCellShape ||
             p.VertsPerCell != withCells->VertsPerCell)
    {
      auto describe = [](const PartitionInfo& info) {
        return "cell shape " + std::to_string(static_cast<long long>(info.SingleCellShape)) +
          " with " + std::to_string(info.VertsPerCell) + " vertices per cell";
      };
      const std::string which = itemName.empty()
        ? "All partitions must have cells of the same shape"
        : "All partitions of dataset '" + itemName + "' must have cells of the same shape";
      return which + ". Partition " + std::to_string(withCellsIndex) + " has " +
        describe(*withCells) + " but partition " + std::to_string(i) + " has " + describe(p) + ".";
    }
  }
  return {};
}

/// Whether a data-set partition can hold a field of \c association:
/// point and cell fields, and whole-dataset fields, which are written as
/// field data. (Cell-grid attributes have no place in a data set.)
bool IsDataSetFieldAssociation(FieldAssociation association)
{
  return association == FieldAssociation::Points || association == FieldAssociation::Cells ||
    association == FieldAssociation::WholeDataSet;
}

/// The ADIOS2 variable of a data-set field (without the collection item
/// prefix): "points/<name>" for a point field, "cells/<name>" for a cell
/// field, "field_data/<name>" for a whole-dataset field. The prefix keeps
/// the fields out of the names of the variables the writer defines itself
/// (none of which has a '/') and out of each other's way, so a field may
/// have any name, and fields of different associations may share one. The
/// schema names this variable in the field's "array"; the field's name
/// stays its own.
std::string FieldVariableName(const std::string& name, FieldAssociation association)
{
  switch (association)
  {
    case FieldAssociation::Points:
      return "points/" + name;
    case FieldAssociation::WholeDataSet:
      return "field_data/" + name;
    default:
      return "cells/" + name;
  }
}

/// A data-set field as its ADIOS2 variable is defined and the schema lists
/// it. A field is identified by its name and association (it is written to
/// the variable of FieldVariableName); its element type and number of
/// components are the same on every partition, rank and step (rule 7).
struct FieldDefinition
{
  std::string Name;
  FieldAssociation Association = FieldAssociation::Points;
  DataType Type = DataType::Float64;
  int NumComponents = 1;

  static FieldDefinition Of(const FieldInfo& field)
  {
    return { field.Name, field.Association, field.Data.Type, field.Data.NumComponents };
  }
  bool SameField(const FieldInfo& field) const
  {
    return this->Name == field.Name && this->Association == field.Association;
  }
  bool SameField(const FieldDefinition& field) const
  {
    return this->Name == field.Name && this->Association == field.Association;
  }
  bool SameDefinition(const FieldDefinition& field) const
  {
    return this->Type == field.Type && this->NumComponents == field.NumComponents;
  }
  bool OnPoints() const { return this->Association == FieldAssociation::Points; }
  /// A whole-dataset field: one array of any length per partition, written
  /// as field data to a local variable (see DefineFieldVariables).
  bool OnWholeDataSet() const { return this->Association == FieldAssociation::WholeDataSet; }
  /// "point", "cell" or "whole-dataset"
  std::string AssociationName() const { return this->Pick("point", "cell", "whole-dataset"); }
  /// \c onPoints, \c onCells or \c onWholeDataSet, by the field's association.
  const char* Pick(const char* onPoints, const char* onCells, const char* onWholeDataSet) const
  {
    if (this->OnPoints())
    {
      return onPoints;
    }
    return this->OnWholeDataSet() ? onWholeDataSet : onCells;
  }
  /// "the point field 'name'"
  std::string Label() const
  {
    return "the " + this->AssociationName() + " field '" + this->Name + "'";
  }
  /// "double with 3 component(s)"
  std::string DefinitionString() const
  {
    return ConvertDataTypeToString(this->Type) + " with " + std::to_string(this->NumComponents) +
      " component(s)";
  }
};

/// The number of points of \c p, for a point field, or of cells.
size_t NumberOfElements(const PartitionInfo& p, FieldAssociation association)
{
  return association == FieldAssociation::Points ? p.NumberOfPoints() : p.NumberOfCells();
}

/// Whether \c p (with data) has room for a field of \c association, that
/// is, puts a block of it with values or an empty one (see WriteFields):
/// every partition for a whole-dataset field, which has any length; one
/// with points (with cells) for a point (cell) field.
bool HoldsField(const PartitionInfo& p, FieldAssociation association)
{
  return association == FieldAssociation::WholeDataSet || NumberOfElements(p, association) > 0;
}

/// The "fields" member of a schema body: \c fields, agreed among the
/// partitions and ranks (see FieldDefinition).
void AddFieldsMember(const std::vector<FieldDefinition>& fields,
                     rapidjson::Document::AllocatorType& alloc,
                     rapidjson::Value& body)
{
  rapidjson::Value fieldsArr(rapidjson::kArrayType);
  for (const auto& field : fields)
  {
    rapidjson::Value fieldObj(rapidjson::kObjectType);
    fieldObj.AddMember("name", fides::predefined::SetString(alloc, field.Name), alloc);
    const std::string assocStr = field.Pick("points", "cell_set", "field_data");
    fieldObj.AddMember("association", fides::predefined::SetString(alloc, assocStr), alloc);
    rapidjson::Value arrObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc,
                                        arrObj,
                                        "source",
                                        FieldVariableName(field.Name, field.Association),
                                        false,
                                        "basic",
                                        (field.NumComponents > 1) ? "true" : "");
    fieldObj.AddMember("array", arrObj, alloc);
    fieldsArr.PushBack(fieldObj, alloc);
  }
  body.AddMember("fields", fieldsArr, alloc);
}

/// Whether a partition without cells (of some kind) still puts a block of
/// its cell variables and cell fields: an unstructured or polydata one
/// does, so that the blocks of these variables pair with the partitions.
/// (Structured cells have no cell variables.)
bool HasCellBlocks(const PartitionInfo& p)
{
  return p.Cells == PartitionInfo::CellType::SingleType ||
    p.Cells == PartitionInfo::CellType::Explicit || p.Cells == PartitionInfo::CellType::PolyData;
}

/// The kinds of polydata cells, in the order of vtkPolyData's cell arrays
/// (see GetPolyDataRole), and the prefixes of their variables.
constexpr std::array<const char*, 4> kPolyDataKinds = { "verts", "lines", "polys", "strips" };

/// The element types of the variables of the cell types and of the number
/// of vertices per cell of explicit cells, fixed by the writer (they are
/// those of VTK and Viskores). A partition's arrays must have them.
constexpr DataType kExplicitCellTypes = DataType::UInt8;
constexpr DataType kExplicitNumVerts = DataType::Int32;

/// Fill a schema body object with coordinate_system + cell_set + fields
/// (+ step_variable when hasTime). The variable references are bare; on
/// read they are prefixed by the dataset/group name. Shared by the
/// single-dataset and multi-dataset (datasets[]) schema generators.
/// \c fields are those agreed among the partitions and ranks, which \c info
/// may not all have; when null, the body gets no "fields" (see
/// GenerateCollectionSchemaJSON, which adds them).
void FillDataSetBody(const PartitionInfo& info,
                     const std::vector<FieldDefinition>* fields,
                     bool hasTime,
                     rapidjson::Document::AllocatorType& alloc,
                     rapidjson::Value& body,
                     const std::array<bool, 4>* polyDataKinds = nullptr)
{
  // coordinate_system
  if (info.Coordinates == PartitionInfo::CoordType::Uniform)
  {
    fides::predefined::CreateArrayUniformPointCoordinates(
      alloc, body, "dims", "origin", "spacing", "start");
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Rectilinear)
  {
    fides::predefined::CreateArrayRectilinearPointCoordinates(
      alloc, body, "x_array", "y_array", "z_array");
  }
  else
  {
    fides::predefined::CreateArrayUnstructuredPointCoordinates(alloc, body, "coordinates");
  }

  // cell_set
  if (info.Cells == PartitionInfo::CellType::Structured)
  {
    // The global point index of each block's first point: uniform
    // coordinates carry it themselves, rectilinear and explicit ones do not,
    // so the cell set names the variable "start" (readers that predate it
    // ignore it).
    fides::predefined::CreateStructuredCellset(
      alloc, body, "dims", info.Coordinates == PartitionInfo::CoordType::Uniform ? "" : "start");
  }
  else if (info.Cells == PartitionInfo::CellType::SingleType)
  {
    std::string cellStr = ConvertCellShapeToString(info.SingleCellShape);
    fides::predefined::CreateUnstructuredSingleTypeCellset(alloc, body, "connectivity", cellStr);
  }
  else if (info.Cells == PartitionInfo::CellType::PolyData)
  {
    rapidjson::Value cellSetObj(rapidjson::kObjectType);
    cellSetObj.AddMember("cell_set_type", "polydata", alloc);

    // Emit a role object only when the corresponding _offsets / _connectivity
    // variables exist on disk. Empty roles are simply absent from the
    // schema; the reader treats absence as "no cells of that kind".
    auto addRole = [&](const char* roleKey, bool present) {
      if (!present)
      {
        return;
      }
      rapidjson::Value roleObj(rapidjson::kObjectType);
      rapidjson::Value offsetsObj(rapidjson::kObjectType);
      std::string offName = std::string(roleKey) + "_offsets";
      fides::predefined::CreateArrayBasic(alloc, offsetsObj, "source", offName);
      roleObj.AddMember("offsets", offsetsObj, alloc);
      rapidjson::Value connObj(rapidjson::kObjectType);
      std::string connName = std::string(roleKey) + "_connectivity";
      fides::predefined::CreateArrayBasic(alloc, connObj, "source", connName);
      roleObj.AddMember("connectivity", connObj, alloc);
      rapidjson::Value roleKeyVal;
      roleKeyVal.SetString(roleKey, alloc);
      cellSetObj.AddMember(roleKeyVal, roleObj, alloc);
    };
    // \c polyDataKinds, when given, are the kinds agreed among all
    // partitions, some of which \c info may not have.
    auto has = [&](size_t kind, const RawArray& offsets) {
      return polyDataKinds ? (*polyDataKinds)[kind] : offsets.IsValid();
    };
    addRole("verts", has(0, info.PolyDataVertsOffsets));
    addRole("lines", has(1, info.PolyDataLinesOffsets));
    addRole("polys", has(2, info.PolyDataPolysOffsets));
    addRole("strips", has(3, info.PolyDataStripsOffsets));

    body.AddMember("cell_set", cellSetObj, alloc);
  }
  else
  {
    rapidjson::Value cellSetObj(rapidjson::kObjectType);
    cellSetObj.AddMember("cell_set_type", "explicit", alloc);
    rapidjson::Value cellTypesObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, cellTypesObj, "source", "cell_types");
    cellSetObj.AddMember("cell_types", cellTypesObj, alloc);
    rapidjson::Value numVertsObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, numVertsObj, "source", "num_verts");
    cellSetObj.AddMember("number_of_vertices", numVertsObj, alloc);
    rapidjson::Value connObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, connObj, "source", "connectivity");
    cellSetObj.AddMember("connectivity", connObj, alloc);
    body.AddMember("cell_set", cellSetObj, alloc);
  }

  if (fields)
  {
    AddFieldsMember(*fields, alloc, body);
  }

  if (hasTime)
  {
    rapidjson::Value timeObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, timeObj, "source", "time");
    body.AddMember("step_variable", timeObj, alloc);
  }
}

/// Generate a Fides schema JSON from PartitionInfo metadata.
std::string GenerateSchemaJSON(const PartitionInfo& info,
                               const std::vector<FieldDefinition>& fields,
                               bool hasTime = false,
                               const std::array<bool, 4>* polyDataKinds = nullptr)
{
  rapidjson::Document doc;
  doc.SetObject();
  auto& alloc = doc.GetAllocator();

  // The schema must be wrapped: { "ModelName": { ... } }
  rapidjson::Value inner(rapidjson::kObjectType);

  rapidjson::Value dsArr(rapidjson::kArrayType);
  rapidjson::Value dsObj(rapidjson::kObjectType);
  dsObj.AddMember("name", "source", alloc);
  dsObj.AddMember("filename_mode", "input", alloc);
  dsArr.PushBack(dsObj, alloc);
  inner.AddMember("data_sources", dsArr, alloc);

  // step_information. When the writer's been told a time via SetCurrentTime
  // we name the per-step "time" variable so the reader populates TIME_ARRAY
  // (and consumers like ParaView surface real time values, not 0..N-1).
  rapidjson::Value stepInfo(rapidjson::kObjectType);
  stepInfo.AddMember("data_source", "source", alloc);
  if (hasTime)
  {
    stepInfo.AddMember("variable", "time", alloc);
  }
  inner.AddMember("step_information", stepInfo, alloc);

  FillDataSetBody(info, &fields, hasTime, alloc, inner, polyDataKinds);

  doc.AddMember("Fides_Generated", inner, alloc);

  rapidjson::StringBuffer buf;
  rapidjson::PrettyWriter<rapidjson::StringBuffer> writer(buf);
  doc.Accept(writer);
  return buf.GetString();
}

/// Recursively translate an AssemblyNode into the schema's "assembly"
/// JSON shape (name / datasets / children). Mirror of the reader's
/// ParseAssemblyTree.
void AppendAssemblyJSON(const fides::AssemblyNode& node,
                        rapidjson::Document::AllocatorType& alloc,
                        rapidjson::Value& out)
{
  if (!node.Name.empty())
  {
    out.AddMember("name", fides::predefined::SetString(alloc, node.Name), alloc);
  }
  if (!node.Datasets.empty())
  {
    rapidjson::Value dsArr(rapidjson::kArrayType);
    for (const auto& d : node.Datasets)
    {
      dsArr.PushBack(fides::predefined::SetString(alloc, d), alloc);
    }
    out.AddMember("datasets", dsArr, alloc);
  }
  if (!node.Children.empty())
  {
    rapidjson::Value childArr(rapidjson::kArrayType);
    for (const auto& c : node.Children)
    {
      rapidjson::Value childObj(rapidjson::kObjectType);
      AppendAssemblyJSON(c, alloc, childObj);
      childArr.PushBack(childObj, alloc);
    }
    out.AddMember("children", childArr, alloc);
  }
}

/// A copy of \c node without its references to the items of \c leftOut
/// (rule 2: items left out of the schema), which the reader would refuse.
/// The references dropped are added to \c dropped. Nodes left without
/// datasets are kept: the reader accepts them.
fides::AssemblyNode PruneAssembly(const fides::AssemblyNode& node,
                                  const std::set<std::string>& leftOut,
                                  std::set<std::string>& dropped)
{
  fides::AssemblyNode out;
  out.Name = node.Name;
  for (const auto& d : node.Datasets)
  {
    if (leftOut.count(d) > 0)
    {
      dropped.insert(d);
    }
    else
    {
      out.Datasets.push_back(d);
    }
  }
  for (const auto& c : node.Children)
  {
    out.Children.push_back(PruneAssembly(c, leftOut, dropped));
  }
  return out;
}

/// The reader's checks of a schema assembly (see ParseAssemblyTree in
/// DataSetReader.cxx), and only those, on the assembly the writer would
/// write: a node name, when there is one, must be a valid vtkDataAssembly
/// node name and not the name of the subtree the reader adds itself; a
/// node's datasets must be items of the schema (\c declared), each at most
/// once. Returns the error, or an empty string.
std::string CheckAssembly(const fides::AssemblyNode& node, const std::set<std::string>& declared)
{
  if (!node.Name.empty())
  {
    if (!IsValidAssemblyNodeName(node.Name))
    {
      return "WriteCollection: assembly node name '" + node.Name +
        "' is not a valid vtkDataAssembly node name, and the reader would refuse it. Names must "
        "start with a letter or underscore; subsequent characters may be letters, digits, "
        "underscores, hyphens, or periods; and the name \"dataset\" is reserved by VTK.";
    }
    if (node.Name == fides::kAutoNamesAssemblySubtree)
    {
      return "WriteCollection: assembly node name '" + node.Name +
        "' is reserved by Fides for the subtree the reader adds itself.";
    }
  }
  std::set<std::string> seenHere;
  for (const auto& d : node.Datasets)
  {
    if (declared.count(d) == 0)
    {
      return "WriteCollection: assembly node '" + node.Name + "' references '" + d +
        "', which is not an item of the collection.";
    }
    if (!seenHere.insert(d).second)
    {
      return "WriteCollection: assembly node '" + node.Name + "' lists item '" + d +
        "' twice. Each item may appear at most once per node.";
    }
  }
  for (const auto& c : node.Children)
  {
    std::string error = CheckAssembly(c, declared);
    if (!error.empty())
    {
      return error;
    }
  }
  return {};
}

/// Serialize a schema fragment (a datasets[] entry body) so it can be
/// broadcast from the rank that has the data it describes.
std::string ToJSON(const rapidjson::Value& value)
{
  rapidjson::StringBuffer buf;
  rapidjson::Writer<rapidjson::StringBuffer> writer(buf);
  value.Accept(writer);
  return buf.GetString();
}

/// One datasets[] entry of a collection schema. \c Body is the serialized
/// data_set or cell_grid body, \c Kind its key ("data_set" or "cell_grid").
/// \c Fields, agreed among the ranks, go into the body's "fields" (the
/// body comes from one rank, which does not know them when it builds it).
struct CollectionSchemaEntry
{
  std::string Name;
  std::string Kind;
  std::string Body;
  std::vector<FieldDefinition> Fields;
};

/// Generate a multi-dataset (datasets[]) schema: shared data_sources +
/// step_information at the top, one datasets[] entry per item, and an
/// optional assembly tree.
std::string GenerateCollectionSchemaJSON(const std::vector<CollectionSchemaEntry>& entries,
                                         bool hasTime,
                                         const fides::AssemblyNode* assembly)
{
  rapidjson::Document doc;
  doc.SetObject();
  auto& alloc = doc.GetAllocator();
  rapidjson::Value inner(rapidjson::kObjectType);

  rapidjson::Value dsArr(rapidjson::kArrayType);
  rapidjson::Value dsObj(rapidjson::kObjectType);
  dsObj.AddMember("name", "source", alloc);
  dsObj.AddMember("filename_mode", "input", alloc);
  dsArr.PushBack(dsObj, alloc);
  inner.AddMember("data_sources", dsArr, alloc);

  // Same time-variable naming as the single-dataset path.
  rapidjson::Value stepInfo(rapidjson::kObjectType);
  stepInfo.AddMember("data_source", "source", alloc);
  if (hasTime)
  {
    stepInfo.AddMember("variable", "time", alloc);
  }
  inner.AddMember("step_information", stepInfo, alloc);

  if (assembly)
  {
    rapidjson::Value assemblyObj(rapidjson::kObjectType);
    AppendAssemblyJSON(*assembly, alloc, assemblyObj);
    inner.AddMember("assembly", assemblyObj, alloc);
  }

  rapidjson::Value datasetsArr(rapidjson::kArrayType);
  for (const auto& e : entries)
  {
    rapidjson::Document bodyDoc;
    bodyDoc.Parse(e.Body.c_str());
    if (bodyDoc.HasParseError() || !bodyDoc.IsObject())
    {
      throw std::runtime_error("FidesWriter: malformed schema body for collection item '" + e.Name +
                               "'.");
    }
    rapidjson::Value entry(rapidjson::kObjectType);
    entry.AddMember("name", fides::predefined::SetString(alloc, e.Name), alloc);
    rapidjson::Value body(bodyDoc, alloc);
    if (e.Kind == "data_set")
    {
      AddFieldsMember(e.Fields, alloc, body);
    }
    entry.AddMember(fides::predefined::SetString(alloc, e.Kind), body, alloc);
    datasetsArr.PushBack(entry, alloc);
  }
  inner.AddMember("datasets", datasetsArr, alloc);

  doc.AddMember("Fides_Generated", inner, alloc);

  rapidjson::StringBuffer buf;
  rapidjson::PrettyWriter<rapidjson::StringBuffer> writer(buf);
  doc.Accept(writer);
  return buf.GetString();
}

/// Key of one ADIOS2 attribute of the cell-grid layout: "<ct>/<field>"
/// when \c Attribute is empty, "<attr>/<field>" when \c CellType is
/// empty, and "<attr>/<ct>/<field>" otherwise. Kept in parts so a
/// collection can tell which items read a key.
struct CellGridAttributeKey
{
  std::string Attribute;
  std::string CellType;
  std::string Field;

  std::string AdiosName() const
  {
    if (this->Attribute.empty())
    {
      return this->CellType + "/" + this->Field;
    }
    if (this->CellType.empty())
    {
      return this->Attribute + "/" + this->Field;
    }
    return this->Attribute + "/" + this->CellType + "/" + this->Field;
  }

  bool operator<(const CellGridAttributeKey& other) const
  {
    return std::tie(this->Attribute, this->CellType, this->Field) <
      std::tie(other.Attribute, other.CellType, other.Field);
  }
};

/// The value of one string or int32 cell-grid attribute.
struct CellGridAttributeValue
{
  bool IsInt = false;
  std::string String;
  std::int32_t Int = 0;

  static CellGridAttributeValue FromString(const std::string& s)
  {
    CellGridAttributeValue v;
    v.String = s;
    return v;
  }
  static CellGridAttributeValue FromInt(std::int32_t i)
  {
    CellGridAttributeValue v;
    v.IsInt = true;
    v.Int = i;
    return v;
  }
  bool operator==(const CellGridAttributeValue& other) const
  {
    return this->IsInt == other.IsInt && this->String == other.String && this->Int == other.Int;
  }
  std::string ToString() const
  {
    return this->IsInt ? std::to_string(this->Int) : "'" + this->String + "'";
  }
};

/// Element type and component count of one cell-grid variable.
struct CellGridVariableType
{
  DataType Type = DataType::Float64;
  int Components = 1;

  bool operator==(const CellGridVariableType& other) const
  {
    return this->Type == other.Type && this->Components == other.Components;
  }
  std::string ToString() const
  {
    return ConvertDataTypeToString(this->Type) + " with " + std::to_string(this->Components) +
      " component(s)";
  }
};

/// What a cell-grid write defines once for the whole file: the cell types,
/// the attributes the schema lists, the file-scope ADIOS2 attributes, and
/// the type of every variable. It is the union over the partitions of a
/// write and the MPI ranks: a partition may lack cell types (and the
/// attributes and variables only they use), but where two partitions
/// describe the same thing they must agree, since the attributes are
/// written once. Every partition puts a block of every variable, an empty
/// one where it has no data, since the reader pairs the blocks of every
/// variable with partitions by position.
struct CellGridStructure
{
  std::vector<std::pair<std::string, std::string>> CellTypes; // name, shape
  std::vector<std::pair<std::string, bool>> Attributes;       // name, is shape
  std::map<CellGridAttributeKey, CellGridAttributeValue> AdiosAttributes;
  std::map<std::string, CellGridVariableType> Variables; // bare "group/array" names

  std::string Serialize() const;
  static CellGridStructure Deserialize(const std::string& in);
};

void AppendToken(std::string& out, const std::string& token)
{
  out += std::to_string(token.size());
  out += ':';
  out += token;
}

std::string NextToken(const std::string& in, size_t& pos)
{
  const size_t colon = in.find(':', pos);
  if (colon == std::string::npos)
  {
    throw std::runtime_error("FidesWriter: malformed cell-grid structure message.");
  }
  const size_t len = std::stoull(in.substr(pos, colon - pos));
  if (colon + 1 + len > in.size())
  {
    throw std::runtime_error("FidesWriter: malformed cell-grid structure message.");
  }
  pos = colon + 1 + len;
  return in.substr(colon + 1, len);
}

size_t NextCount(const std::string& in, size_t& pos)
{
  return std::stoull(NextToken(in, pos));
}

/// The fields of one data set target on one rank in one step (see
/// CollectFields): the written fields of its partitions with data and, for
/// each, whether some partition with points (with cells, for a cell field)
/// has values of it (\c On), and whether some has none (\c Off).
struct RankFields
{
  bool HasData = false;
  /// Some partition has cells.
  bool HasCells = false;
  std::vector<FieldDefinition> Fields;
  std::vector<bool> On;
  std::vector<bool> Off;

  std::string Serialize() const
  {
    std::string out;
    AppendToken(out, this->HasData ? "1" : "0");
    AppendToken(out, this->HasCells ? "1" : "0");
    AppendToken(out, std::to_string(this->Fields.size()));
    for (size_t k = 0; k < this->Fields.size(); ++k)
    {
      const auto& f = this->Fields[k];
      AppendToken(out, f.Name);
      AppendToken(out, std::to_string(static_cast<int>(f.Association)));
      AppendToken(out, std::to_string(static_cast<int>(f.Type)));
      AppendToken(out, std::to_string(f.NumComponents));
      const bool on = k < this->On.size() && this->On[k];
      const bool off = k < this->Off.size() && this->Off[k];
      AppendToken(out, std::string(1, on ? '1' : '0') + (off ? '1' : '0'));
    }
    return out;
  }

  static RankFields Deserialize(const std::string& in)
  {
    RankFields out;
    size_t pos = 0;
    out.HasData = NextToken(in, pos) == "1";
    out.HasCells = NextToken(in, pos) == "1";
    const size_t n = NextCount(in, pos);
    for (size_t k = 0; k < n; ++k)
    {
      FieldDefinition f;
      f.Name = NextToken(in, pos);
      f.Association = static_cast<FieldAssociation>(std::stoi(NextToken(in, pos)));
      f.Type = static_cast<DataType>(std::stoi(NextToken(in, pos)));
      f.NumComponents = std::stoi(NextToken(in, pos));
      const std::string onOff = NextToken(in, pos);
      out.Fields.push_back(f);
      out.On.push_back(onOff.size() == 2 && onOff[0] == '1');
      out.Off.push_back(onOff.size() == 2 && onOff[1] == '1');
    }
    return out;
  }
};

/// The fields of \c partitions (with data) for a data set target, on this
/// rank. \c written tells the fields that are written (point and cell
/// fields that pass the field filter). In the target's first step
/// (\c agreed null) they are the fields of the partitions, in order of first
/// appearance, and a field that two partitions define differently is an
/// error. In a later step they are the \c agreed fields of the first step,
/// and a field that is not among them, or that is defined differently, is
/// an error. An empty array (the cell field of a partition without cells)
/// defines its field but has no values. Returns the error, or an empty
/// string; \c out is then set.
template <typename Written>
std::string CollectFieldsOf(const std::vector<PartitionInfo>& partitions,
                            const std::vector<FieldDefinition>* agreed,
                            const std::string& label,
                            Written written,
                            RankFields& out)
{
  out = RankFields();
  out.HasData = !partitions.empty();
  if (agreed)
  {
    out.Fields = *agreed;
  }
  // In the first step, the partition each field was first found on.
  std::vector<size_t> foundOn;
  for (size_t i = 0; i < partitions.size(); ++i)
  {
    const auto& p = partitions[i];
    out.HasCells = out.HasCells || p.NumberOfCells() > 0;
    for (const auto& f : p.Fields)
    {
      if (!written(f))
      {
        continue;
      }
      const FieldDefinition def = FieldDefinition::Of(f);
      // A field with values has one per point (or cell) of its partition,
      // which is how many are put, and the buffer they are put from. A
      // whole-dataset field may have any number of values.
      if (f.Data.NumValues > 0)
      {
        const size_t elements = NumberOfElements(p, f.Association);
        if (!f.Data.Data)
        {
          return label + ": " + def.Label() + " has " + std::to_string(f.Data.NumValues) +
            " values but no data buffer on partition " + std::to_string(i) + ".";
        }
        if (!def.OnWholeDataSet() && f.Data.NumValues != elements)
        {
          return label + ": " + def.Label() + " has " + std::to_string(f.Data.NumValues) +
            " values on partition " + std::to_string(i) + ", which has " +
            std::to_string(elements) + (def.OnPoints() ? " points." : " cells.");
        }
      }
      auto it = std::find_if(out.Fields.begin(),
                             out.Fields.end(),
                             [&](const FieldDefinition& known) { return known.SameField(def); });
      if (it == out.Fields.end())
      {
        if (agreed)
        {
          return label + ": " + def.Label() + " is on partition " + std::to_string(i) +
            " but was not in the first step written. The schema is written once, with the fields "
            "of the first step, so a field cannot be added in a later step.";
        }
        out.Fields.push_back(def);
        foundOn.push_back(i);
      }
      else if (!it->SameDefinition(def))
      {
        if (agreed)
        {
          return label + ": " + def.Label() + " is " + def.DefinitionString() + " on partition " +
            std::to_string(i) + " but was " + it->DefinitionString() +
            " in the first step written. A field cannot change between steps.";
        }
        return label + ": " + def.Label() + " is " + it->DefinitionString() + " on partition " +
          std::to_string(foundOn[static_cast<size_t>(it - out.Fields.begin())]) + " but " +
          def.DefinitionString() + " on partition " + std::to_string(i) +
          ". A field is written to one ADIOS2 variable, so it must have the same element type and "
          "number of components on every partition.";
      }
    }
  }
  out.On.assign(out.Fields.size(), false);
  out.Off.assign(out.Fields.size(), false);
  for (const auto& p : partitions)
  {
    for (size_t k = 0; k < out.Fields.size(); ++k)
    {
      const auto& def = out.Fields[k];
      if (!HoldsField(p, def.Association))
      {
        continue;
      }
      const bool has = std::any_of(p.Fields.begin(), p.Fields.end(), [&](const FieldInfo& f) {
        return def.SameField(f) && f.Data.IsValid();
      });
      (has ? out.On : out.Off)[k] = true;
    }
  }
  return {};
}

/// Merge the fields of the ranks with data in \c ranks (rank, its fields;
/// in rank order) into \c fields, in order of first appearance, and set,
/// per field, the lowest rank with a partition that has values of it
/// (\c on) and without them (\c off), or -1. Every rank that merges the
/// same input gets the same result. Returns an error when two ranks define
/// a field differently.
std::string MergeRankFields(const std::vector<std::pair<int, RankFields>>& ranks,
                            const std::string& label,
                            std::vector<FieldDefinition>& fields,
                            std::vector<int>& on,
                            std::vector<int>& off)
{
  fields.clear();
  std::vector<int> definedOn;
  for (const auto& [rank, mine] : ranks)
  {
    if (!mine.HasData)
    {
      continue;
    }
    for (const auto& def : mine.Fields)
    {
      auto it = std::find_if(fields.begin(), fields.end(), [&](const FieldDefinition& known) {
        return known.SameField(def);
      });
      if (it == fields.end())
      {
        fields.push_back(def);
        definedOn.push_back(rank);
      }
      else if (!it->SameDefinition(def))
      {
        return label + ": " + def.Label() + " is " + it->DefinitionString() + " on MPI rank " +
          std::to_string(definedOn[static_cast<size_t>(it - fields.begin())]) + " but " +
          def.DefinitionString() + " on MPI rank " + std::to_string(rank) +
          ". A field is written to one ADIOS2 variable, so it must have the same element type and "
          "number of components on every partition of every MPI rank.";
      }
    }
  }
  on.assign(fields.size(), -1);
  off.assign(fields.size(), -1);
  for (const auto& [rank, mine] : ranks)
  {
    if (!mine.HasData)
    {
      continue;
    }
    for (size_t k = 0; k < fields.size(); ++k)
    {
      auto it = std::find_if(mine.Fields.begin(),
                             mine.Fields.end(),
                             [&](const FieldDefinition& def) { return def.SameField(fields[k]); });
      bool hasOn = false;
      // A rank without the field has none of it on every partition with
      // points (with cells, for a cell field; every partition, for a
      // whole-dataset field).
      bool hasOff = fields[k].Association != FieldAssociation::Cells || mine.HasCells;
      if (it != mine.Fields.end())
      {
        const auto j = static_cast<size_t>(it - mine.Fields.begin());
        hasOn = mine.On[j];
        hasOff = mine.Off[j];
      }
      if (hasOn && on[k] < 0)
      {
        on[k] = rank;
      }
      if (hasOff && off[k] < 0)
      {
        off[k] = rank;
      }
    }
  }
  return {};
}

std::string CellGridStructure::Serialize() const
{
  std::string out;
  AppendToken(out, std::to_string(this->CellTypes.size()));
  for (const auto& ct : this->CellTypes)
  {
    AppendToken(out, ct.first);
    AppendToken(out, ct.second);
  }
  AppendToken(out, std::to_string(this->Attributes.size()));
  for (const auto& attr : this->Attributes)
  {
    AppendToken(out, attr.first);
    AppendToken(out, attr.second ? "1" : "0");
  }
  AppendToken(out, std::to_string(this->AdiosAttributes.size()));
  for (const auto& [key, value] : this->AdiosAttributes)
  {
    AppendToken(out, key.Attribute);
    AppendToken(out, key.CellType);
    AppendToken(out, key.Field);
    AppendToken(out, value.IsInt ? "i" : "s");
    AppendToken(out, value.IsInt ? std::to_string(value.Int) : value.String);
  }
  AppendToken(out, std::to_string(this->Variables.size()));
  for (const auto& [name, type] : this->Variables)
  {
    AppendToken(out, name);
    AppendToken(out, std::to_string(static_cast<int>(type.Type)));
    AppendToken(out, std::to_string(type.Components));
  }
  return out;
}

CellGridStructure CellGridStructure::Deserialize(const std::string& in)
{
  CellGridStructure s;
  size_t pos = 0;
  for (size_t n = NextCount(in, pos); n > 0; --n)
  {
    std::string name = NextToken(in, pos);
    std::string shape = NextToken(in, pos);
    s.CellTypes.emplace_back(std::move(name), std::move(shape));
  }
  for (size_t n = NextCount(in, pos); n > 0; --n)
  {
    std::string name = NextToken(in, pos);
    const bool isShape = NextToken(in, pos) == "1";
    s.Attributes.emplace_back(std::move(name), isShape);
  }
  for (size_t n = NextCount(in, pos); n > 0; --n)
  {
    CellGridAttributeKey key;
    key.Attribute = NextToken(in, pos);
    key.CellType = NextToken(in, pos);
    key.Field = NextToken(in, pos);
    const bool isInt = NextToken(in, pos) == "i";
    const std::string value = NextToken(in, pos);
    s.AdiosAttributes[key] = isInt
      ? CellGridAttributeValue::FromInt(static_cast<std::int32_t>(std::stol(value)))
      : CellGridAttributeValue::FromString(value);
  }
  for (size_t n = NextCount(in, pos); n > 0; --n)
  {
    std::string name = NextToken(in, pos);
    CellGridVariableType type;
    type.Type = static_cast<DataType>(std::stoi(NextToken(in, pos)));
    type.Components = std::stoi(NextToken(in, pos));
    s.Variables[name] = type;
  }
  return s;
}

/// The first difference found between two cell-grid structures: \c What
/// describes it (empty when there is none), and \c Key names the cell type,
/// cell attribute or variable that differs, as CellGridOrigins does.
struct CellGridDifference
{
  std::string What;
  std::string Key;
};

/// Who each cell type ("type:<name>"), cell attribute ("attr:<name>") and
/// variable ("var:<name>") of a merged structure came from first: the index
/// of a partition, or an MPI rank. For messages only.
using CellGridOrigins = std::map<std::string, size_t>;

std::string ShapeAttributeOf(const CellGridStructure& s)
{
  for (const auto& attr : s.Attributes)
  {
    if (attr.second)
    {
      return attr.first;
    }
  }
  return {};
}

/// Compare \c b with \c a where both describe the same thing: the shape
/// attribute, each cell type both have (its shape, and everything every
/// cell attribute defines on it, the variables of its roles included), the
/// settings of each cell attribute both have, and the element type of each
/// variable both write. A cell type, cell attribute or variable that only
/// one of them has is not a difference, since partitions may lack cell
/// types. With \c bMustBeInA it is one when \c b has it and \c a does not:
/// a later step cannot add to what the first step defined.
CellGridDifference DescribeCellGridDifference(const CellGridStructure& a,
                                              const CellGridStructure& b,
                                              bool bMustBeInA)
{
  const std::string shapeA = ShapeAttributeOf(a);
  const std::string shapeB = ShapeAttributeOf(b);
  if (!shapeA.empty() && !shapeB.empty() && shapeA != shapeB)
  {
    return { "the shape attribute is '" + shapeA + "' vs '" + shapeB + "'", "attr:" + shapeA };
  }

  // The first ADIOS2 attribute that \c select picks and that is set
  // differently, or on one side only.
  auto keyDifference = [&a, &b](const auto& select) -> std::string {
    for (const auto& [key, value] : a.AdiosAttributes)
    {
      if (!select(key))
      {
        continue;
      }
      auto it = b.AdiosAttributes.find(key);
      if (it == b.AdiosAttributes.end())
      {
        return "'" + key.AdiosName() + "' is " + value.ToString() + " vs not set";
      }
      if (!(it->second == value))
      {
        return "'" + key.AdiosName() + "' is " + value.ToString() + " vs " + it->second.ToString();
      }
    }
    for (const auto& [key, value] : b.AdiosAttributes)
    {
      if (select(key) && a.AdiosAttributes.find(key) == a.AdiosAttributes.end())
      {
        return "'" + key.AdiosName() + "' is not set vs " + value.ToString();
      }
    }
    return {};
  };

  for (const auto& ct : b.CellTypes)
  {
    const std::string key = "type:" + ct.first;
    auto same = [&ct](const std::pair<std::string, std::string>& c) { return c.first == ct.first; };
    if (std::none_of(a.CellTypes.begin(), a.CellTypes.end(), same))
    {
      if (bMustBeInA)
      {
        return { "cell type '" + ct.first + "' is new", key };
      }
      continue;
    }
    const std::string diff =
      keyDifference([&ct](const CellGridAttributeKey& k) { return k.CellType == ct.first; });
    if (!diff.empty())
    {
      return { diff, key };
    }
  }

  for (const auto& attr : b.Attributes)
  {
    const std::string key = "attr:" + attr.first;
    auto same = [&attr](const std::pair<std::string, bool>& x) { return x.first == attr.first; };
    if (std::none_of(a.Attributes.begin(), a.Attributes.end(), same))
    {
      if (bMustBeInA)
      {
        return { "cell attribute '" + attr.first + "' is new", key };
      }
      continue;
    }
    const std::string diff = keyDifference([&attr](const CellGridAttributeKey& k) {
      return k.CellType.empty() && k.Attribute == attr.first;
    });
    if (!diff.empty())
    {
      return { diff, key };
    }
  }

  for (const auto& [name, type] : b.Variables)
  {
    const std::string key = "var:" + name;
    auto it = a.Variables.find(name);
    if (it == a.Variables.end())
    {
      if (bMustBeInA)
      {
        return { "variable '" + name + "' is new", key };
      }
      continue;
    }
    if (!(it->second == type))
    {
      return { "variable '" + name + "' is " + it->second.ToString() + " vs " + type.ToString(),
               key };
    }
  }
  return {};
}

/// Add to \c a what \c b has and \c a lacks, noting in \c origins that it
/// came from \c origin. Call it once DescribeCellGridDifference found no
/// difference: what both have is then the same.
void AddCellGridStructure(CellGridStructure& a,
                          CellGridOrigins& origins,
                          const CellGridStructure& b,
                          size_t origin)
{
  for (const auto& ct : b.CellTypes)
  {
    if (origins.emplace("type:" + ct.first, origin).second)
    {
      a.CellTypes.push_back(ct);
    }
  }
  for (const auto& attr : b.Attributes)
  {
    if (origins.emplace("attr:" + attr.first, origin).second)
    {
      a.Attributes.push_back(attr);
    }
  }
  for (const auto& variable : b.Variables)
  {
    origins.emplace("var:" + variable.first, origin);
  }
  std::sort(a.CellTypes.begin(), a.CellTypes.end());
  std::sort(a.Attributes.begin(), a.Attributes.end());
  a.AdiosAttributes.insert(b.AdiosAttributes.begin(), b.AdiosAttributes.end());
  a.Variables.insert(b.Variables.begin(), b.Variables.end());
}

/// What the partitions of a cell grid must have in common, for messages.
const char* const kCellGridPartitionsRule =
  "Partitions may have different cell types, but where they have the same cell type or cell "
  "attribute they must define it the same way (function space, basis, order, array names, "
  "element types), and all must use the same shape attribute. This includes a cell type "
  "registered without cells: define it as the partitions with cells of it do, or do not "
  "register it.";

/// The cell types of \c part that have cells: as in HasData, those for
/// which the connectivity of the shape attribute is not empty (any of its
/// shape roles, without a connectivity role). A cell type on which the
/// shape attribute is not defined has cells when any of its roles has data.
std::set<std::string> CellTypesWithCells(const CellGridPartitionInfo& part)
{
  std::set<std::string> withCells;
  std::set<std::string> inShape;
  auto anyData = [](const CellGridPartitionInfo::AttributePerType& perType) {
    return std::any_of(perType.Roles.begin(), perType.Roles.end(), [](const auto& role) {
      return role.second.Data.NumValues > 0;
    });
  };
  for (const auto& attr : part.Attributes)
  {
    if (!attr.IsShape)
    {
      continue;
    }
    for (const auto& perType : attr.PerCellType)
    {
      inShape.insert(perType.CellTypeName);
      auto conn = perType.Roles.find("connectivity");
      if (conn != perType.Roles.end() ? conn->second.Data.NumValues > 0 : anyData(perType))
      {
        withCells.insert(perType.CellTypeName);
      }
    }
  }
  for (const auto& attr : part.Attributes)
  {
    for (const auto& perType : attr.PerCellType)
    {
      if (inShape.count(perType.CellTypeName) == 0 && anyData(perType))
      {
        withCells.insert(perType.CellTypeName);
      }
    }
  }
  return withCells;
}

/// What one partition puts: the array of each variable it has data for
/// (from the first role naming the variable), and the cell types it has
/// cells of. It puts an empty block of every other variable of the agreed
/// structure. \c Index is its place among the partitions given to the write.
struct CellGridPartitionArrays
{
  size_t Index = 0;
  std::map<std::string, const RawArray*> Arrays;
  std::set<std::string> CellTypesWithCells;
};

/// Read the structure of \c part, a partition with data (see HasData),
/// into \c out and its arrays into \c arrays, leaving out the attributes
/// \c keep rejects (the shape attribute is always kept). Throws when the
/// partition cannot be written: a role with data but no array name, or a
/// cell type with cells but a role without data. A cell type without cells
/// may have roles without data: its variables get empty blocks, and it
/// reads back as not registered in this partition, as a cell type the
/// partition does not register at all does.
template <typename KeepAttribute>
void BuildCellGridStructure(const CellGridPartitionInfo& part,
                            const KeepAttribute& keep,
                            CellGridStructure& out,
                            CellGridPartitionArrays& arrays)
{
  out = CellGridStructure{};
  arrays.Arrays.clear();
  arrays.CellTypesWithCells = CellTypesWithCells(part);
  for (const auto& ct : part.CellTypes)
  {
    out.CellTypes.emplace_back(ct.CellTypeName, ct.ShapeName);
    out.AdiosAttributes[{ "", ct.CellTypeName, "shape" }] =
      CellGridAttributeValue::FromString(ct.ShapeName);
  }

  std::string emptyRole;
  for (const auto& attr : part.Attributes)
  {
    if (!attr.IsShape && !keep(attr.Name))
    {
      continue;
    }
    out.Attributes.emplace_back(attr.Name, attr.IsShape);
    out.AdiosAttributes[{ attr.Name, "", "space" }] =
      CellGridAttributeValue::FromString(attr.Space);
    out.AdiosAttributes[{ attr.Name, "", "components" }] =
      CellGridAttributeValue::FromInt(attr.Components);
    out.AdiosAttributes[{ attr.Name, "", "is_shape" }] =
      CellGridAttributeValue::FromInt(attr.IsShape ? 1 : 0);

    for (const auto& perType : attr.PerCellType)
    {
      auto set = [&](const std::string& field, const CellGridAttributeValue& value) {
        out.AdiosAttributes[{ attr.Name, perType.CellTypeName, field }] = value;
      };
      set("function_space", CellGridAttributeValue::FromString(perType.FunctionSpace));
      set("basis", CellGridAttributeValue::FromString(perType.Basis));
      set("order", CellGridAttributeValue::FromInt(perType.Order));
      set("dof_sharing", CellGridAttributeValue::FromString(perType.DOFSharing));
      // vtkDGCell source-spec scalars, emitted only when non-default
      // (matching vtkDGIOResponder); the reader defaults to 0 / false.
      if (perType.Offset != 0)
      {
        set("offset", CellGridAttributeValue::FromInt(static_cast<std::int32_t>(perType.Offset)));
      }
      if (perType.Blanked)
      {
        set("blanked", CellGridAttributeValue::FromInt(1));
      }

      // One <attr>/<ct>/<role> attribute per array role, holding the
      // variable name the reader resolves the role's data through.
      for (const auto& [role, array] : perType.Roles)
      {
        const std::string varName = CellGridVariableName(array.Group, array.ArrayName);
        const std::string where = "role '" + role + "' of cell attribute '" + attr.Name +
          "' on cell type '" + perType.CellTypeName + "'";
        if (varName.empty())
        {
          if (array.Data.NumValues == 0)
          {
            continue;
          }
          throw std::runtime_error("The " + where + " has data but no array name.");
        }
        if (array.Data.NumValues > 0)
        {
          arrays.Arrays.emplace(varName, &array.Data);
        }
        else if (emptyRole.empty() && arrays.CellTypesWithCells.count(perType.CellTypeName) > 0)
        {
          emptyRole = where + " (variable '" + varName + "')";
        }
        set(role, CellGridAttributeValue::FromString(varName));

        CellGridVariableType type;
        type.Type = array.Data.Type;
        type.Components = std::max(array.Data.NumComponents, 1);
        auto inserted = out.Variables.emplace(varName, type);
        if (!inserted.second && !(inserted.first->second == type))
        {
          throw std::runtime_error("Variable '" + varName + "' is used by two roles as " +
                                   inserted.first->second.ToString() + " and as " +
                                   type.ToString() + ".");
        }
      }
    }
  }

  // vtkCellGrid keeps its cell types and attributes in unordered maps, so
  // the order they come in depends on how each grid was built. Sort them
  // so that partitions with the same content compare equal.
  std::sort(out.CellTypes.begin(), out.CellTypes.end());
  std::sort(out.Attributes.begin(), out.Attributes.end());

  if (!emptyRole.empty())
  {
    throw std::runtime_error(
      "The " + emptyRole +
      " has no data, but the partition has cells of that cell type. A cell type with cells "
      "needs data in every role; only a cell type without cells may have roles without data.");
  }
}

/// Fill a cell_grid schema body with its cell_attributes. Inside a
/// collection the cell-grid items share the file-scope ADIOS2 attributes,
/// whose "cell_types" lists the cell types of all items, so each item also
/// lists its own cell types (\c cellTypeFilter), which the reader uses as a
/// filter. Attributes are marked static only when the caller asked for it
/// (\c staticAttributes): the reader then reuses the first step's arrays,
/// which is wrong for a deforming mesh. Structural metadata (cell types,
/// function spaces, array names) is recovered by the reader from the
/// ADIOS2 attributes.
void FillCellGridBody(const CellGridStructure& structure,
                      bool cellTypeFilter,
                      const std::set<std::string>& staticAttributes,
                      rapidjson::Document::AllocatorType& alloc,
                      rapidjson::Value& body)
{
  if (cellTypeFilter)
  {
    rapidjson::Value typesArr(rapidjson::kArrayType);
    for (const auto& ct : structure.CellTypes)
    {
      typesArr.PushBack(fides::predefined::SetString(alloc, ct.first), alloc);
    }
    body.AddMember("cell_types", typesArr, alloc);
  }

  rapidjson::Value attrsArr(rapidjson::kArrayType);
  for (const auto& attr : structure.Attributes)
  {
    rapidjson::Value attrObj(rapidjson::kObjectType);
    attrObj.AddMember("name", fides::predefined::SetString(alloc, attr.first), alloc);
    attrObj.AddMember("data_source", "source", alloc);
    if (staticAttributes.count(attr.first) > 0)
    {
      attrObj.AddMember("static", true, alloc);
    }
    attrsArr.PushBack(attrObj, alloc);
  }
  body.AddMember("cell_attributes", attrsArr, alloc);
}

/// Build the single-item cell_grid schema.
std::string GenerateCellGridSchemaJSON(const CellGridStructure& structure,
                                       const std::set<std::string>& staticAttributes,
                                       bool hasTime)
{
  rapidjson::Document doc;
  doc.SetObject();
  auto& alloc = doc.GetAllocator();

  rapidjson::Value inner(rapidjson::kObjectType);

  // data_sources
  rapidjson::Value dsArr(rapidjson::kArrayType);
  rapidjson::Value dsObj(rapidjson::kObjectType);
  dsObj.AddMember("name", "source", alloc);
  dsObj.AddMember("filename_mode", "input", alloc);
  dsArr.PushBack(dsObj, alloc);
  inner.AddMember("data_sources", dsArr, alloc);

  // step_information / step_variable -- only when SetCurrentTime was ever
  // called on the writer. Without them the reader can't surface ADIOS2
  // steps as VTK time steps even though they're present in the file.
  // The "variable" field is required so the reader knows which ADIOS
  // variable holds the per-step time values; "step_variable" is the
  // companion array-shape block consumed by the same lookup path.
  if (hasTime)
  {
    rapidjson::Value stepInfo(rapidjson::kObjectType);
    stepInfo.AddMember("data_source", "source", alloc);
    stepInfo.AddMember("variable", "time", alloc);
    inner.AddMember("step_information", stepInfo, alloc);
  }

  FillCellGridBody(structure, /*cellTypeFilter=*/false, staticAttributes, alloc, inner);

  if (hasTime)
  {
    rapidjson::Value timeObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, timeObj, "source", "time");
    inner.AddMember("step_variable", timeObj, alloc);
  }

  doc.AddMember("cell_grid", inner, alloc);

  rapidjson::StringBuffer buf;
  rapidjson::PrettyWriter<rapidjson::StringBuffer> writer(buf);
  doc.Accept(writer);
  return buf.GetString();
}

/// Accessor for one of vtkPolyData's four cell-array roles on a
/// PartitionInfo, by role index 0..3 (verts, lines, polys, strips).
/// Returns a (offsets, connectivity) pair of references. Both members
/// of the pair will be invalid (default-constructed) when the role
/// has no cells in this partition.
struct PolyDataRoleRef
{
  const RawArray& Offsets;
  const RawArray& Connectivity;
};
PolyDataRoleRef GetPolyDataRole(const PartitionInfo& p, int roleIdx)
{
  switch (roleIdx)
  {
    case 0:
      return { p.PolyDataVertsOffsets, p.PolyDataVertsConnectivity };
    case 1:
      return { p.PolyDataLinesOffsets, p.PolyDataLinesConnectivity };
    case 2:
      return { p.PolyDataPolysOffsets, p.PolyDataPolysConnectivity };
    case 3:
      return { p.PolyDataStripsOffsets, p.PolyDataStripsConnectivity };
    default:
      throw std::runtime_error("GetPolyDataRole: invalid role index");
  }
}

} // end anon namespace

struct FidesWriter::Impl
{
  Impl(const std::string& outputFile, const std::string& outputMode)
    : OutputFile(outputFile)
    , OutputMode(outputMode)
#if FIDES_USE_MPI
    , Comm(MPI_COMM_NULL)
#endif
  {
    FIDES_SAFE_MPI(this->Comm, MPI_Comm_rank(this->Comm, &this->Rank));
    FIDES_SAFE_MPI(this->Comm, MPI_Comm_size(this->Comm, &this->NumRanks));
  }

#if FIDES_USE_MPI
  Impl(const std::string& outputFile, MPI_Comm comm, const std::string& outputMode)
    : OutputFile(outputFile)
    , OutputMode(outputMode)
    , Comm(comm)
  {
    FIDES_SAFE_MPI(this->Comm, MPI_Comm_rank(this->Comm, &this->Rank));
    FIDES_SAFE_MPI(this->Comm, MPI_Comm_size(this->Comm, &this->NumRanks));
  }
#endif

  void EnsureEngineOpen()
  {
    if (this->EngineOpen)
    {
      return;
    }

    // Create the ADIOS instance once (deferred so SetAdiosConfigFile can be called first)
    if (!this->AdiosCreated)
    {
      if (!this->AdiosConfigFile.empty())
      {
#if FIDES_USE_MPI
        this->Adios = adios2::ADIOS(this->AdiosConfigFile, this->Comm);
#else
        this->Adios = adios2::ADIOS(this->AdiosConfigFile);
#endif
      }
      else
      {
#if FIDES_USE_MPI
        this->Adios = adios2::ADIOS(this->Comm);
#else
        this->Adios = adios2::ADIOS();
#endif
      }
      this->AdiosCreated = true;
    }

    if (!this->AdiosConfigFile.empty())
    {
      this->IO = this->Adios.DeclareIO("fides-write-io");
    }
    else if (!this->OutputMode.empty())
    {
      this->IO = this->Adios.DeclareIO("fides-write-io");
      this->IO.SetEngine(this->OutputMode);
    }
    else
    {
      throw std::runtime_error("Error: No output mode or adios config file provided.");
    }

    if (!this->EngineParams.empty())
    {
      this->IO.SetParameters(this->EngineParams);
    }

    this->Engine = this->IO.Open(this->OutputFile, adios2::Mode::Write);
    this->EngineOpen = true;
  }

  // Defined with the planning phase below.
  struct DataSetTypes;
  struct DataSetPlan;

  /// Prefix an ADIOS2 variable name with the current collection item's
  /// name (the variable group). Empty prefix (single-dataset write) leaves
  /// the name bare, so legacy output is byte-identical.
  std::string PrefixedName(const std::string& base) const
  {
    return this->ItemPrefix.empty() ? base : this->ItemPrefix + "/" + base;
  }
  std::string ItemPrefix;

  void ComputeGlobalBlockInfo(const std::vector<PartitionInfo>& partitions,
                              PartitionInfo::CoordType coordType,
                              PartitionInfo::CellType cellType)
  {
    this->NumberOfDataSets = partitions.size();

    this->DataSetsPerRank.clear();
    this->DataSetsPerRank.resize(static_cast<size_t>(this->NumRanks), 0);
    this->DataSetsPerRank[static_cast<size_t>(this->Rank)] = this->NumberOfDataSets;

    FIDES_SAFE_MPI(this->Comm,
                   MPI_Allreduce(MPI_IN_PLACE,
                                 this->DataSetsPerRank.data(),
                                 this->NumRanks,
                                 FIDES_MPI_SIZE_T,
                                 MPI_SUM,
                                 this->Comm));

    this->TotalNumberOfDataSets =
      std::accumulate(this->DataSetsPerRank.begin(), this->DataSetsPerRank.end(), size_t{ 0 });

    this->DataSetOffset = 0;
    for (size_t i = 0; i < static_cast<size_t>(this->Rank); i++)
    {
      this->DataSetOffset += this->DataSetsPerRank[i];
    }

    // Compute point and cell offsets
    std::vector<size_t> numPoints(static_cast<size_t>(this->NumRanks), 0);
    std::vector<size_t> numCells(static_cast<size_t>(this->NumRanks), 0);

    for (const auto& p : partitions)
    {
      numPoints[static_cast<size_t>(this->Rank)] += p.NumberOfPoints();
      numCells[static_cast<size_t>(this->Rank)] += p.NumberOfCells();
    }

    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numPoints.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCells.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));

    this->TotalNumberOfPoints = std::accumulate(numPoints.begin(), numPoints.end(), size_t{ 0 });
    this->TotalNumberOfCells = std::accumulate(numCells.begin(), numCells.end(), size_t{ 0 });

    this->DataSetPointsOffset = 0;
    this->DataSetCellsOffset = 0;
    for (size_t i = 0; i < static_cast<size_t>(this->Rank); i++)
    {
      this->DataSetPointsOffset += numPoints[i];
      this->DataSetCellsOffset += numCells[i];
    }

    // The types the ranks agreed on (see PlanDataSet); a rank without
    // partitions writes nothing but must define the same variables.
    this->GlobalCoordType = coordType;
    this->GlobalCellType = cellType;

    // For rectilinear: compute per-axis coordinate totals
    if (this->GlobalCoordType == PartitionInfo::CoordType::Rectilinear)
    {
      this->ComputeRectilinearGlobalInfo(partitions);
    }
    // For single-type unstructured: compute connectivity totals
    else if (this->GlobalCellType == PartitionInfo::CellType::SingleType)
    {
      this->ComputeSingleTypeGlobalInfo(partitions);
    }
    // For explicit unstructured: compute connectivity totals
    else if (this->GlobalCellType == PartitionInfo::CellType::Explicit)
    {
      this->ComputeExplicitGlobalInfo(partitions);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::PolyData)
    {
      this->ComputePolyDataGlobalInfo(partitions);
    }
    // For explicit coords + structured cells (not uniform, not rectilinear)
    else if (this->GlobalCoordType == PartitionInfo::CoordType::Explicit &&
             this->GlobalCellType == PartitionInfo::CellType::Structured)
    {
      // Coordinates offset same as points offset, already computed
      this->TotalNumberOfCoords = this->TotalNumberOfPoints;
      this->CoordOffset = this->DataSetPointsOffset;
    }
  }

  void ComputeRectilinearGlobalInfo(const std::vector<PartitionInfo>& partitions)
  {
    std::vector<size_t> numCoords(static_cast<size_t>(this->NumRanks) * 3, 0);

    this->NumXCoords = 0;
    this->NumYCoords = 0;
    this->NumZCoords = 0;
    for (const auto& p : partitions)
    {
      this->NumXCoords += p.XCoords.NumValues;
      this->NumYCoords += p.YCoords.NumValues;
      this->NumZCoords += p.ZCoords.NumValues;
    }
    numCoords[static_cast<size_t>(this->Rank) * 3 + 0] = this->NumXCoords;
    numCoords[static_cast<size_t>(this->Rank) * 3 + 1] = this->NumYCoords;
    numCoords[static_cast<size_t>(this->Rank) * 3 + 2] = this->NumZCoords;

    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCoords.data(), this->NumRanks * 3, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));

    this->TotalXCoords = 0;
    this->TotalYCoords = 0;
    this->TotalZCoords = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      this->TotalXCoords += numCoords[static_cast<size_t>(i) * 3 + 0];
      this->TotalYCoords += numCoords[static_cast<size_t>(i) * 3 + 1];
      this->TotalZCoords += numCoords[static_cast<size_t>(i) * 3 + 2];
    }

    this->XCoordsOffset = 0;
    this->YCoordsOffset = 0;
    this->ZCoordsOffset = 0;
    for (int i = 0; i < this->Rank; i++)
    {
      this->XCoordsOffset += numCoords[static_cast<size_t>(i) * 3 + 0];
      this->YCoordsOffset += numCoords[static_cast<size_t>(i) * 3 + 1];
      this->ZCoordsOffset += numCoords[static_cast<size_t>(i) * 3 + 2];
    }
  }

  void ComputeSingleTypeGlobalInfo(const std::vector<PartitionInfo>& partitions)
  {
    std::vector<size_t> numCoords(static_cast<size_t>(this->NumRanks), 0);
    std::vector<size_t> numConns(static_cast<size_t>(this->NumRanks), 0);

    size_t localCoords = 0;
    size_t localConns = 0;

    for (const auto& p : partitions)
    {
      localCoords += p.NumberOfPoints();
      localConns += p.SingleTypeConnectivity.NumValues;
    }

    numCoords[static_cast<size_t>(this->Rank)] = localCoords;
    numConns[static_cast<size_t>(this->Rank)] = localConns;

    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCoords.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numConns.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));

    this->TotalNumberOfCoords = 0;
    this->TotalNumberOfConnIds = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      this->TotalNumberOfCoords += numCoords[static_cast<size_t>(i)];
      this->TotalNumberOfConnIds += numConns[static_cast<size_t>(i)];
    }

    this->CoordOffset = 0;
    this->ConnOffset = 0;
    for (int i = 0; i < this->Rank; i++)
    {
      this->CoordOffset += numCoords[static_cast<size_t>(i)];
      this->ConnOffset += numConns[static_cast<size_t>(i)];
    }
  }

  void ComputeExplicitGlobalInfo(const std::vector<PartitionInfo>& partitions)
  {
    std::vector<size_t> numCoords(static_cast<size_t>(this->NumRanks), 0);
    std::vector<size_t> numCells(static_cast<size_t>(this->NumRanks), 0);
    std::vector<size_t> numConns(static_cast<size_t>(this->NumRanks), 0);

    size_t localCoords = 0;
    size_t localCells = 0;
    size_t localConns = 0;
    for (const auto& p : partitions)
    {
      localCoords += p.NumberOfPoints();
      localCells += p.NumberOfCells();
      localConns += p.ExplicitConnectivity.NumValues;
    }

    numCoords[static_cast<size_t>(this->Rank)] = localCoords;
    numCells[static_cast<size_t>(this->Rank)] = localCells;
    numConns[static_cast<size_t>(this->Rank)] = localConns;

    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCoords.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCells.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numConns.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));

    this->TotalNumberOfCoords = 0;
    this->TotalExplicitCells = 0;
    this->TotalExplicitConns = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      this->TotalNumberOfCoords += numCoords[static_cast<size_t>(i)];
      this->TotalExplicitCells += numCells[static_cast<size_t>(i)];
      this->TotalExplicitConns += numConns[static_cast<size_t>(i)];
    }

    this->CoordOffset = 0;
    this->CellOffset = 0;
    this->ConnOffset = 0;
    for (int i = 0; i < this->Rank; i++)
    {
      this->CoordOffset += numCoords[static_cast<size_t>(i)];
      this->CellOffset += numCells[static_cast<size_t>(i)];
      this->ConnOffset += numConns[static_cast<size_t>(i)];
    }
  }

  void ComputePolyDataGlobalInfo(const std::vector<PartitionInfo>& partitions)
  {
    // Coords totals (same shape as the other explicit-coords paths).
    std::vector<size_t> numCoords(static_cast<size_t>(this->NumRanks), 0);
    size_t localCoords = 0;
    for (const auto& p : partitions)
    {
      localCoords += p.NumberOfPoints();
    }
    numCoords[static_cast<size_t>(this->Rank)] = localCoords;
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCoords.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    this->TotalNumberOfCoords = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      this->TotalNumberOfCoords += numCoords[static_cast<size_t>(i)];
    }
    this->CoordOffset = 0;
    for (int i = 0; i < this->Rank; i++)
    {
      this->CoordOffset += numCoords[static_cast<size_t>(i)];
    }

    // Per-role stream totals. Two streams per role (offsets, connectivity).
    // Pack into one 8-wide MPI exchange for compactness.
    constexpr int kRoles = 4;
    std::vector<size_t> rankCounts(static_cast<size_t>(this->NumRanks) * kRoles * 2, 0);
    for (int r = 0; r < kRoles; r++)
    {
      auto& role = this->PolyDataRoles[static_cast<size_t>(r)];
      role.LocalOffsets = 0;
      role.LocalConn = 0;
      for (const auto& p : partitions)
      {
        auto ref = GetPolyDataRole(p, r);
        role.LocalOffsets += ref.Offsets.NumValues;
        role.LocalConn += ref.Connectivity.NumValues;
      }
      rankCounts[static_cast<size_t>(this->Rank) * kRoles * 2 + r * 2 + 0] = role.LocalOffsets;
      rankCounts[static_cast<size_t>(this->Rank) * kRoles * 2 + r * 2 + 1] = role.LocalConn;
    }
    FIDES_SAFE_MPI(this->Comm,
                   MPI_Allreduce(MPI_IN_PLACE,
                                 rankCounts.data(),
                                 this->NumRanks * kRoles * 2,
                                 FIDES_MPI_SIZE_T,
                                 MPI_SUM,
                                 this->Comm));
    for (int r = 0; r < kRoles; r++)
    {
      auto& role = this->PolyDataRoles[static_cast<size_t>(r)];
      role.TotalOffsets = 0;
      role.TotalConn = 0;
      role.OffsetsRankStart = 0;
      role.ConnRankStart = 0;
      for (int i = 0; i < this->NumRanks; i++)
      {
        const size_t off = rankCounts[static_cast<size_t>(i) * kRoles * 2 + r * 2 + 0];
        const size_t con = rankCounts[static_cast<size_t>(i) * kRoles * 2 + r * 2 + 1];
        role.TotalOffsets += off;
        role.TotalConn += con;
        if (i < this->Rank)
        {
          role.OffsetsRankStart += off;
          role.ConnRankStart += con;
        }
      }
    }
  }

  /// Define the variables of a data set target in its first step, on every
  /// rank, a rank without partitions included: it may write to them in a
  /// later step. The element types of the coordinate and cell arrays, and
  /// the fields, come from \c plan, agreed among the ranks (those of the
  /// lowest rank with such arrays), since a rank (or a partition) without
  /// them has none of its own; CheckArrayTypesOf and CheckArrayTypesAgreed
  /// hold every partition, on every rank and in every step, to them.
  void DefineVariables(const std::vector<PartitionInfo>& partitions, const DataSetPlan& plan)
  {
    if (partitions.empty() && this->TotalNumberOfDataSets == 0)
    {
      return;
    }

    const DataSetTypes& types = plan.Types;
    if (this->GlobalCoordType == PartitionInfo::CoordType::Uniform)
    {
      this->DefineUniformVariables();
    }
    else if (this->GlobalCoordType == PartitionInfo::CoordType::Rectilinear)
    {
      this->DefineRectilinearVariables(types.CoordinateArrays);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::Structured)
    {
      this->DefineStructuredExplicitVariables(types.CoordinateArrays);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::SingleType)
    {
      this->DefineSingleTypeVariables(types.CoordinateArrays, types.Connectivity);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::Explicit)
    {
      this->DefineExplicitVariables(types.CoordinateArrays, types.Connectivity);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::PolyData)
    {
      this->DefinePolyDataVariables(types);
    }

    // Define field variables
    this->DefineFieldVariables(partitions, plan.Fields);
  }

  void DefineUniformVariables()
  {
    std::vector<size_t> shape = { 3 * this->TotalNumberOfDataSets };
    std::vector<size_t> offset = { 3 * this->DataSetOffset };
    std::vector<size_t> size = { 3 * this->NumberOfDataSets };

    this->IO.DefineVariable<size_t>(this->PrefixedName("dims"), shape, offset, size);
    this->IO.DefineVariable<double>(this->PrefixedName("origin"), shape, offset, size);
    this->IO.DefineVariable<double>(this->PrefixedName("spacing"), shape, offset, size);
    this->IO.DefineVariable<int64_t>(this->PrefixedName("start"), shape, offset, size);
  }

  void DefineStructuredExplicitVariables(DataType coordType)
  {
    // Coordinates: Nx3
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    // Dims and start: 3 values per block
    shape = { 3 * this->TotalNumberOfDataSets };
    offset = { 3 * this->DataSetOffset };
    count = { 3 * this->NumberOfDataSets };
    this->IO.DefineVariable<size_t>(this->PrefixedName("dims"), shape, offset, count);
    this->IO.DefineVariable<int64_t>(this->PrefixedName("start"), shape, offset, count);
  }

  void DefineRectilinearVariables(DataType coordType)
  {
    std::vector<size_t> shape, offset, size;

    shape = { 3 * this->TotalNumberOfDataSets };
    offset = { 3 * this->DataSetOffset };
    size = { 3 * this->NumberOfDataSets };
    this->IO.DefineVariable<size_t>(this->PrefixedName("dims"), shape, offset, size);
    this->IO.DefineVariable<int64_t>(this->PrefixedName("start"), shape, offset, size);

    shape = { this->TotalXCoords };
    offset = { this->XCoordsOffset };
    size = { this->NumXCoords };
    DefineVariable(this->IO, this->PrefixedName("x_array"), coordType, shape, offset, size);

    shape = { this->TotalYCoords };
    offset = { this->YCoordsOffset };
    size = { this->NumYCoords };
    DefineVariable(this->IO, this->PrefixedName("y_array"), coordType, shape, offset, size);

    shape = { this->TotalZCoords };
    offset = { this->ZCoordsOffset };
    size = { this->NumZCoords };
    DefineVariable(this->IO, this->PrefixedName("z_array"), coordType, shape, offset, size);
  }

  void DefineSingleTypeVariables(DataType coordType, DataType connType)
  {
    // Coordinates: Nx3
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    // Connectivity
    shape = { this->TotalNumberOfConnIds };
    offset = { this->ConnOffset };
    count = { this->LocalConns };
    DefineVariable(this->IO, this->PrefixedName("connectivity"), connType, shape, offset, count);
  }

  /// The cell types and vertex counts of explicit cells are always uint8
  /// and int32 (see kExplicitCellTypes); the connectivity is agreed.
  void DefineExplicitVariables(DataType coordType, DataType connType)
  {
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    DefineVariable(this->IO,
                   this->PrefixedName("cell_types"),
                   kExplicitCellTypes,
                   { this->TotalExplicitCells },
                   { this->CellOffset },
                   { this->LocalCells });
    DefineVariable(this->IO,
                   this->PrefixedName("num_verts"),
                   kExplicitNumVerts,
                   { this->TotalExplicitCells },
                   { this->CellOffset },
                   { this->LocalCells });

    shape = { this->TotalExplicitConns };
    offset = { this->ConnOffset };
    count = { this->LocalConns };
    DefineVariable(this->IO, this->PrefixedName("connectivity"), connType, shape, offset, count);
  }

  void DefinePolyDataVariables(const DataSetTypes& types)
  {
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(
      this->IO, this->PrefixedName("coordinates"), types.CoordinateArrays, shape, offset, count);

    // Define two 1-D streams per kind of cells, but only for the kinds
    // some partition has (agreed among the ranks, with the element types of
    // the lowest rank that has them); the reader takes the absence of the
    // variables for "no cells of this kind".
    for (size_t r = 0; r < this->PolyDataRoles.size(); ++r)
    {
      if (!types.Kinds[r])
      {
        continue;
      }
      const auto& role = this->PolyDataRoles[r];
      DefineVariable(this->IO,
                     this->PrefixedName(role.Name + "_offsets"),
                     types.KindOffsets[r],
                     { role.TotalOffsets },
                     { role.OffsetsRankStart },
                     { role.LocalOffsets });
      DefineVariable(this->IO,
                     this->PrefixedName(role.Name + "_connectivity"),
                     types.KindConnectivity[r],
                     { role.TotalConn },
                     { role.ConnRankStart },
                     { role.LocalConn });
    }
  }

  /// Define the variables of the fields agreed among the partitions and
  /// ranks (see DataSetPlan::Fields), on every rank, so that a rank without
  /// data in the target's first step can write them later.
  void DefineFieldVariables(const std::vector<PartitionInfo>& partitions,
                            const std::vector<FieldDefinition>& fields)
  {
    size_t localPoints = 0;
    size_t localCells = 0;
    for (const auto& p : partitions)
    {
      localPoints += p.NumberOfPoints();
      localCells += p.NumberOfCells();
    }

    for (const auto& field : fields)
    {
      // A whole-dataset field has any number of values in each partition:
      // a local variable takes one block of its own size per put, and needs
      // no global layout (nor the collective calls that would agree on it).
      if (field.OnWholeDataSet())
      {
        DefineLocalVariable(this->IO,
                            this->PrefixedName(FieldVariableName(field.Name, field.Association)),
                            field.Type);
        continue;
      }
      const size_t numComp = static_cast<size_t>(field.NumComponents);
      const bool points = field.OnPoints();
      std::vector<size_t> shape = { points ? this->TotalNumberOfPoints : this->TotalNumberOfCells };
      std::vector<size_t> offset = { points ? this->DataSetPointsOffset
                                            : this->DataSetCellsOffset };
      std::vector<size_t> count = { points ? localPoints : localCells };
      if (numComp > 1)
      {
        shape.push_back(numComp);
        offset.push_back(0);
        count.push_back(numComp);
      }
      DefineVariable(this->IO,
                     this->PrefixedName(FieldVariableName(field.Name, field.Association)),
                     field.Type,
                     shape,
                     offset,
                     count);
    }
  }

  void WriteSchema(const std::vector<PartitionInfo>& partitions, const DataSetPlan& plan)
  {
    const DataSetTypes& types = plan.Types;
    // Find first rank that has data
    int rankWithDS = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      if (this->DataSetsPerRank[static_cast<size_t>(i)] > 0)
      {
        rankWithDS = i;
        break;
      }
    }

    if (this->Rank == rankWithDS && !partitions.empty())
    {
      std::string schema = GenerateSchemaJSON(
        SchemaPartition(partitions[0], types), plan.Fields, this->SchemaHasTime(), &types.Kinds);
      this->IO.DefineAttribute<std::string>("fides/schema", schema);

      // Also write the data model type as an attribute
      std::string modelType = partitions[0].GetDataModelTypeString();
      this->IO.DefineAttribute<std::string>("Fides_Data_Model", modelType);
    }
  }

  void WriteCoordinates(const std::vector<PartitionInfo>& partitions)
  {
    if (this->GlobalCoordType == PartitionInfo::CoordType::Uniform)
    {
      this->WriteUniformCoordinates(partitions);
    }
    else if (this->GlobalCoordType == PartitionInfo::CoordType::Rectilinear)
    {
      this->WriteRectilinearCoordinates(partitions);
    }
    else
    {
      this->WriteExplicitCoordinates(partitions);
      if (this->GlobalCellType == PartitionInfo::CellType::Structured)
      {
        this->WriteStructuredDims(partitions);
      }
    }
  }

  void WriteUniformCoordinates(const std::vector<PartitionInfo>& partitions)
  {
    size_t n = partitions.size();
    this->DimsBuffer.resize(n * 3);
    this->OriginsBuffer.resize(n * 3);
    this->SpacingsBuffer.resize(n * 3);
    this->StartBuffer.resize(n * 3);

    auto dimsVar = this->IO.InquireVariable<size_t>(this->PrefixedName("dims"));
    auto originVar = this->IO.InquireVariable<double>(this->PrefixedName("origin"));
    auto spacingVar = this->IO.InquireVariable<double>(this->PrefixedName("spacing"));
    auto startVar = this->IO.InquireVariable<int64_t>(this->PrefixedName("start"));

    std::vector<size_t> shape = { 3 * this->TotalNumberOfDataSets };
    dimsVar.SetShape(shape);
    originVar.SetShape(shape);
    spacingVar.SetShape(shape);
    startVar.SetShape(shape);

    for (size_t i = 0; i < n; i++)
    {
      const auto& p = partitions[i];
      for (int j = 0; j < 3; j++)
      {
        this->DimsBuffer[i * 3 + static_cast<size_t>(j)] = p.Dims[j];
        this->OriginsBuffer[i * 3 + static_cast<size_t>(j)] = p.Origin[j];
        this->SpacingsBuffer[i * 3 + static_cast<size_t>(j)] = p.Spacing[j];
        this->StartBuffer[i * 3 + static_cast<size_t>(j)] = p.Start[j];
      }

      adios2::Box<adios2::Dims> sel({ i * 3 + (3 * this->DataSetOffset) }, { 3 });
      dimsVar.SetSelection(sel);
      originVar.SetSelection(sel);
      spacingVar.SetSelection(sel);
      startVar.SetSelection(sel);
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3], adios2::Mode::Sync);
      this->Engine.Put<double>(originVar, &this->OriginsBuffer[i * 3], adios2::Mode::Sync);
      this->Engine.Put<double>(spacingVar, &this->SpacingsBuffer[i * 3], adios2::Mode::Sync);
      this->Engine.Put<int64_t>(startVar, &this->StartBuffer[i * 3], adios2::Mode::Sync);
    }
  }

  void WriteRectilinearCoordinates(const std::vector<PartitionInfo>& partitions)
  {
    size_t xcOff = this->XCoordsOffset;
    size_t ycOff = this->YCoordsOffset;
    size_t zcOff = this->ZCoordsOffset;

    size_t n = partitions.size();
    this->DimsBuffer.resize(n * 3);
    this->StartBuffer.resize(n * 3);

    auto dimsVar = this->IO.InquireVariable<size_t>(this->PrefixedName("dims"));
    dimsVar.SetShape({ 3 * this->TotalNumberOfDataSets });
    auto startVar = this->IO.InquireVariable<int64_t>(this->PrefixedName("start"));
    startVar.SetShape({ 3 * this->TotalNumberOfDataSets });

    for (size_t i = 0; i < n; i++)
    {
      const auto& p = partitions[i];
      size_t nx = p.XCoords.NumValues;
      size_t ny = p.YCoords.NumValues;
      size_t nz = p.ZCoords.NumValues;

      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("x_array"),
                  p.XCoords,
                  { this->TotalXCoords },
                  { xcOff },
                  { nx });
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("y_array"),
                  p.YCoords,
                  { this->TotalYCoords },
                  { ycOff },
                  { ny });
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("z_array"),
                  p.ZCoords,
                  { this->TotalZCoords },
                  { zcOff },
                  { nz });

      adios2::Box<adios2::Dims> sel({ i * 3 + (3 * this->DataSetOffset) }, { 3 });
      dimsVar.SetSelection(sel);
      this->DimsBuffer[i * 3 + 0] = nx;
      this->DimsBuffer[i * 3 + 1] = ny;
      this->DimsBuffer[i * 3 + 2] = nz;
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3], adios2::Mode::Sync);
      startVar.SetSelection(sel);
      for (size_t j = 0; j < 3; j++)
      {
        this->StartBuffer[i * 3 + j] = p.Start[j];
      }
      this->Engine.Put<int64_t>(startVar, &this->StartBuffer[i * 3], adios2::Mode::Sync);

      xcOff += nx;
      ycOff += ny;
      zcOff += nz;
    }
  }

  void WriteExplicitCoordinates(const std::vector<PartitionInfo>& partitions)
  {
    size_t cOff = this->CoordOffset;
    for (const auto& p : partitions)
    {
      if (!p.ExplicitCoords.IsValid())
      {
        continue;
      }
      size_t nPts = p.ExplicitCoords.NumValues;
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("coordinates"),
                  p.ExplicitCoords,
                  { this->TotalNumberOfCoords, 3 },
                  { cOff, 0 },
                  { nPts, 3 });
      cOff += nPts;
    }
  }

  void WriteStructuredDims(const std::vector<PartitionInfo>& partitions)
  {
    size_t n = partitions.size();
    this->DimsBuffer.resize(n * 3);
    this->StartBuffer.resize(n * 3);

    auto dimsVar = this->IO.InquireVariable<size_t>(this->PrefixedName("dims"));
    dimsVar.SetShape({ 3 * this->TotalNumberOfDataSets });
    auto startVar = this->IO.InquireVariable<int64_t>(this->PrefixedName("start"));
    startVar.SetShape({ 3 * this->TotalNumberOfDataSets });

    for (size_t i = 0; i < n; i++)
    {
      const auto& p = partitions[i];
      for (size_t j = 0; j < 3; j++)
      {
        this->DimsBuffer[i * 3 + j] = p.Dims[j];
        this->StartBuffer[i * 3 + j] = p.Start[j];
      }

      adios2::Box<adios2::Dims> sel({ i * 3 + (3 * this->DataSetOffset) }, { 3 });
      dimsVar.SetSelection(sel);
      startVar.SetSelection(sel);
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3], adios2::Mode::Sync);
      this->Engine.Put<int64_t>(startVar, &this->StartBuffer[i * 3], adios2::Mode::Sync);
    }
  }

  void WriteCells(const std::vector<PartitionInfo>& partitions)
  {
    if (this->GlobalCellType == PartitionInfo::CellType::Structured)
    {
      // Nothing to write for structured cells
      return;
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::SingleType)
    {
      this->WriteSingleTypeCells(partitions);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::PolyData)
    {
      this->WritePolyDataCells(partitions);
    }
    else
    {
      this->WriteExplicitCells(partitions);
    }
  }

  void WriteSingleTypeCells(const std::vector<PartitionInfo>& partitions)
  {
    size_t connOff = this->ConnOffset;
    for (const auto& p : partitions)
    {
      // A partition with points but no cells.
      if (!p.SingleTypeConnectivity.IsValid())
      {
        PutEmptyBlock(this->IO,
                      this->Engine,
                      this->PrefixedName("connectivity"),
                      this->TotalNumberOfConnIds,
                      connOff);
        continue;
      }
      size_t n = p.SingleTypeConnectivity.NumValues;
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("connectivity"),
                  p.SingleTypeConnectivity,
                  { this->TotalNumberOfConnIds },
                  { connOff },
                  { n });
      connOff += n;
    }
  }

  void WriteExplicitCells(const std::vector<PartitionInfo>& partitions)
  {
    size_t cellOff = this->CellOffset;
    size_t connOff = this->ConnOffset;

    for (const auto& p : partitions)
    {
      size_t nCells = p.NumberOfCells();
      // A partition with points but no cells.
      if (nCells == 0)
      {
        PutEmptyBlock(this->IO,
                      this->Engine,
                      this->PrefixedName("cell_types"),
                      this->TotalExplicitCells,
                      cellOff);
        PutEmptyBlock(this->IO,
                      this->Engine,
                      this->PrefixedName("num_verts"),
                      this->TotalExplicitCells,
                      cellOff);
        PutEmptyBlock(this->IO,
                      this->Engine,
                      this->PrefixedName("connectivity"),
                      this->TotalExplicitConns,
                      connOff);
        continue;
      }

      // A partition with cells has one cell type and one vertex count per
      // cell, and connectivity (ValidatePartitionInfo).
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("cell_types"),
                  p.ExplicitCellTypes,
                  { this->TotalExplicitCells },
                  { cellOff },
                  { nCells });
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("num_verts"),
                  p.ExplicitNumVerts,
                  { this->TotalExplicitCells },
                  { cellOff },
                  { nCells });
      const size_t nConns = p.ExplicitConnectivity.NumValues;
      PutRawArray(this->IO,
                  this->Engine,
                  this->PrefixedName("connectivity"),
                  p.ExplicitConnectivity,
                  { this->TotalExplicitConns },
                  { connOff },
                  { nConns });
      connOff += nConns;

      cellOff += nCells;
    }
  }

  void WritePolyDataCells(const std::vector<PartitionInfo>& partitions)
  {
    // Per-role write. Each role has its own running offset into the
    // global offsets+connectivity streams; we advance them as we walk
    // partitions on this rank. Every partition puts a block of each kind of
    // cells in the schema, empty when it has no cells of that kind, so that
    // blocks pair with partitions by position; other kinds have no variable.
    constexpr int kRoles = 4;
    std::array<size_t, kRoles> offsetsCursor;
    std::array<size_t, kRoles> connCursor;
    for (int r = 0; r < kRoles; r++)
    {
      offsetsCursor[r] = this->PolyDataRoles[r].OffsetsRankStart;
      connCursor[r] = this->PolyDataRoles[r].ConnRankStart;
    }
    const auto& kinds = this->DataSetTargets.at(this->ItemPrefix).Kinds;

    for (const auto& p : partitions)
    {
      for (int r = 0; r < kRoles; r++)
      {
        const auto& role = this->PolyDataRoles[r];
        if (!kinds[static_cast<size_t>(r)])
        {
          continue;
        }
        auto ref = GetPolyDataRole(p, r);
        if (!ref.Offsets.IsValid())
        {
          PutEmptyBlock(this->IO,
                        this->Engine,
                        this->PrefixedName(role.Name + "_offsets"),
                        role.TotalOffsets,
                        offsetsCursor[r]);
          PutEmptyBlock(this->IO,
                        this->Engine,
                        this->PrefixedName(role.Name + "_connectivity"),
                        role.TotalConn,
                        connCursor[r]);
          continue;
        }
        const size_t nOffsets = ref.Offsets.NumValues;
        PutRawArray(this->IO,
                    this->Engine,
                    this->PrefixedName(role.Name + "_offsets"),
                    ref.Offsets,
                    { role.TotalOffsets },
                    { offsetsCursor[r] },
                    { nOffsets });
        offsetsCursor[r] += nOffsets;
        // Cells without vertices have offsets but no connectivity; the
        // variable still gets a block for the partition.
        if (!ref.Connectivity.IsValid())
        {
          PutEmptyBlock(this->IO,
                        this->Engine,
                        this->PrefixedName(role.Name + "_connectivity"),
                        role.TotalConn,
                        connCursor[r]);
          continue;
        }
        const size_t n = ref.Connectivity.NumValues;
        PutRawArray(this->IO,
                    this->Engine,
                    this->PrefixedName(role.Name + "_connectivity"),
                    ref.Connectivity,
                    { role.TotalConn },
                    { connCursor[r] },
                    { n });
        connCursor[r] += n;
      }
    }
  }

  /// Put a block of each agreed field (\c plan.Fields) for each partition,
  /// so that the blocks pair with the partitions on read. A field that no
  /// partition on any rank has in this step is not written: it reads back
  /// as absent. A partition without a field that others have puts an empty
  /// block of it, and reads back without it (CheckFieldsOnPartitions allows
  /// this only on engines that read empty blocks back).
  void WriteFields(const std::vector<PartitionInfo>& partitions, const DataSetPlan& plan)
  {
    for (size_t k = 0; k < plan.Fields.size(); ++k)
    {
      const auto& field = plan.Fields[k];
      if (plan.FieldOn[k] < 0)
      {
        continue;
      }
      const std::string name = this->PrefixedName(FieldVariableName(field.Name, field.Association));
      if (field.OnWholeDataSet())
      {
        // Field data: one block of the partition's own length per partition
        // (see DefineFieldVariables), an empty one where it is missing.
        for (const auto& p : partitions)
        {
          auto f = std::find_if(p.Fields.begin(), p.Fields.end(), [&](const FieldInfo& candidate) {
            return field.SameField(candidate) && candidate.Data.IsValid();
          });
          PutLocalRawArray(
            this->IO,
            this->Engine,
            name,
            f != p.Fields.end() ? f->Data : RawArray(nullptr, 0, field.NumComponents, field.Type));
        }
        continue;
      }
      const bool points = field.OnPoints();
      const size_t total = points ? this->TotalNumberOfPoints : this->TotalNumberOfCells;
      size_t start = points ? this->DataSetPointsOffset : this->DataSetCellsOffset;
      for (const auto& p : partitions)
      {
        const size_t n = NumberOfElements(p, field.Association);
        if (n == 0)
        {
          // An unstructured partition with points but no cells puts an
          // empty block, as it does for its cell variables.
          if (!points && HasCellBlocks(p))
          {
            PutEmptyBlock(this->IO, this->Engine, name, total, start);
          }
          continue;
        }
        auto f = std::find_if(p.Fields.begin(), p.Fields.end(), [&](const FieldInfo& candidate) {
          return field.SameField(candidate) && candidate.Data.IsValid();
        });
        const size_t nComp = static_cast<size_t>(field.NumComponents);
        if (f == p.Fields.end())
        {
          PutEmptyBlock(this->IO, this->Engine, name, total, start);
        }
        else if (nComp == 1)
        {
          PutRawArray(this->IO, this->Engine, name, f->Data, { total }, { start }, { n });
        }
        else
        {
          PutRawArray(
            this->IO, this->Engine, name, f->Data, { total, nComp }, { start, 0 }, { n, nComp });
        }
        start += n;
      }
    }
  }

  bool ShouldWriteField(const std::string& name) const
  {
    if (this->WriteAll)
    {
      return true;
    }
    return this->FieldsToWrite.find(name) != this->FieldsToWrite.end();
  }

  // --- Planning: agreement across ranks and the write rules ---
  //
  // Each write (DoWrite, DoWriteCellGrid, DoWriteCollection) plans before it
  // defines or puts anything: (a) it drops the partitions without data,
  // classifies its targets and runs the local checks, keeping an error
  // message instead of throwing; (b) the ranks agree on what they found in
  // one collective call (Agree, a reduction: what a rank sends and gets back
  // does not grow with the number of ranks), and a local failure is thrown
  // on every rank with the message of the lowest rank that failed; (c) the
  // agreed result is checked against what the first step fixed. Every rank
  // sees the same inputs in (c), so all of them throw or none does. Only then
  // (d) are the ADIOS2 variables and attributes defined and the data put. The
  // rules themselves are listed in FidesWriter.h.

  using Kind = FidesWriter::WriteKind;

  static std::string KindName(Kind kind)
  {
    switch (kind)
    {
      case Kind::DataSet:
        return "data sets";
      case Kind::CellGrid:
        return "cell grids";
      case Kind::Collection:
        return "a collection";
      default:
        return "nothing";
    }
  }

  /// "No value" in a row of Agree: smaller than anything a rank sends.
  static constexpr long long kNone = std::numeric_limits<long long>::min();

  /// One collective call: the element-wise maximum of the rows of all ranks
  /// (\c mine has the same length on every rank). Without a communicator it
  /// is \c mine. The entries are made by RankIf and AppendValue, so that a
  /// maximum answers "which is the lowest rank that ..." and "do the ranks
  /// hold the same value".
  std::vector<long long> Agree(const std::vector<long long>& mine) const
  {
    std::vector<long long> all = mine;
#if FIDES_USE_MPI
    if (this->Comm != MPI_COMM_NULL && this->NumRanks > 1)
    {
      MPI_Allreduce(
        mine.data(), all.data(), static_cast<int>(mine.size()), MPI_LONG_LONG, MPI_MAX, this->Comm);
    }
#endif
    return all;
  }

  /// A row entry that agrees to the lowest rank for which \c flag holds
  /// (see LowestRank).
  long long RankIf(bool flag) const { return flag ? -static_cast<long long>(this->Rank) : kNone; }

  /// The lowest rank that set a RankIf entry, or -1 when none did.
  static int LowestRank(long long agreed)
  {
    return agreed == kNone ? -1 : static_cast<int>(-agreed);
  }

  /// The values a RankPayload entry carries are 0 .. kPayloads - 1.
  static constexpr long long kPayloads = 256;

  /// A row entry that agrees to the \c payload of the lowest rank for which
  /// \c has holds (see LowestRankPayload): the maximum of -rank * kPayloads
  /// + payload is that of the lowest rank. Like RankIf, it also tells
  /// whether any rank has one.
  long long RankPayload(bool has, long long payload) const
  {
    return has ? -static_cast<long long>(this->Rank) * kPayloads + payload : kNone;
  }

  /// The payload of the lowest rank that set a RankPayload entry, or -1
  /// when none did.
  static long long LowestRankPayload(long long agreed)
  {
    return agreed == kNone ? -1 : ((agreed % kPayloads) + kPayloads) % kPayloads;
  }

  /// Two row entries by which the ranks find out whether those that have a
  /// \c value (0 or more) have the same one (see SameValue): the value and
  /// its negative, whose maxima are the largest and the smallest value.
  static void AppendValue(std::vector<long long>& row, bool has, long long value)
  {
    row.push_back(has ? value : kNone);
    row.push_back(has ? -value : kNone);
  }

  /// Whether no two ranks gave different values to the AppendValue entries
  /// at \c column. The value, when some rank gave one, is agreed[column].
  static bool SameValue(const std::vector<long long>& agreed, size_t column)
  {
    return agreed[column] == kNone || agreed[column] == -agreed[column + 1];
  }

  /// A hash of \c s that fits AppendValue.
  static long long HashValue(const std::string& s)
  {
    return static_cast<long long>(std::hash<std::string>{}(s)&0x3fffffffffffffffULL);
  }

  /// One collective call: the rows of all ranks (\c mine has the same length
  /// on every rank), concatenated in rank order. Without a communicator it
  /// is \c mine. Every rank gets a row per rank, so this is only for naming
  /// the ranks in the message of a write that Agree found to be refused.
  std::vector<long long> GatherRows(const std::vector<long long>& mine) const
  {
    std::vector<long long> all = mine;
#if FIDES_USE_MPI
    if (this->Comm != MPI_COMM_NULL && this->NumRanks > 1)
    {
      const int width = static_cast<int>(mine.size());
      all.resize(mine.size() * static_cast<size_t>(this->NumRanks));
      MPI_Allgather(
        mine.data(), width, MPI_LONG_LONG, all.data(), width, MPI_LONG_LONG, this->Comm);
    }
#endif
    return all;
  }

  /// The lowest rank whose \c mine differs from that of rank 0, when the
  /// ranks found (with AppendValue entries) that they do not all hold the
  /// same value; \c first gets the value of rank 0 and \c other that of
  /// the rank returned. One more collective call, which gets a value per
  /// rank, so this is only for naming the ranks in the message of a write
  /// that is refused. Identical on every rank.
  int FirstRankThatDiffers(long long mine, long long& first, long long& other) const
  {
    const auto values = this->GatherRows({ mine });
    first = other = values[0];
    for (size_t r = 1; r < values.size(); ++r)
    {
      if (values[r] != values[0])
      {
        other = values[r];
        return static_cast<int>(r);
      }
    }
    return 0;
  }

  /// Throw on every rank when some rank failed: \c agreed is the agreed
  /// RankIf entry of the ranks' failures. The lowest such rank throws
  /// \c localError, and broadcasts it so that the others throw
  /// "MPI rank <r> failed: <its message>". All ranks see the same entry, so
  /// all enter the broadcast or none does.
  void ThrowIfFailed(long long agreed, const std::string& localError) const
  {
    const int root = LowestRank(agreed);
    if (root < 0)
    {
      return;
    }
    std::string message = localError;
    this->BroadcastString(message, root);
    if (this->Rank == root)
    {
      throw std::runtime_error(localError);
    }
    throw std::runtime_error("MPI rank " + std::to_string(root) + " failed: " + message);
  }

  /// See FidesWriter::ThrowIfAnyRankFailed. One collective call.
  void ThrowIfAnyRankFailed(const std::string& localError) const
  {
    this->ThrowIfFailed(this->Agree({ this->RankIf(!localError.empty()) })[0], localError);
  }

  /// The row entries by which the ranks agree on whether the step being
  /// written has a time (see CheckTimeAgreed).
  void AppendTime(std::vector<long long>& row) const
  {
    AppendValue(row, true, this->TimeSet ? 1 : 0);
  }

  /// The time of a step is written, and named in the schema, by every rank,
  /// and decides what the checks below do (CheckStepWithoutVariables,
  /// CheckTimeName), so the ranks must agree on whether the step has one.
  /// \c column is where AppendTime put its entries. Identical on every rank.
  static void CheckTimeAgreed(const std::vector<long long>& agreed, size_t column)
  {
    if (!SameValue(agreed, column))
    {
      throw std::runtime_error(
        "FidesWriter: SetCurrentTime() was called on some MPI ranks only for this step. Every "
        "rank must set the time of a step, or none.");
    }
  }

  /// See FidesWriter::NegotiateWriteKind. One collective call. When no
  /// rank writes anything, the kind fixed by the file's first step is
  /// returned, so that a step without data takes the file's write path.
  Kind NegotiateWriteKind(Kind local, const std::string& localError) const
  {
    std::vector<long long> row{ this->RankIf(!localError.empty()) };
    AppendValue(row, local != Kind::None, static_cast<long long>(local));
    row.push_back(local == Kind::None ? 1 : 0);
    const auto agreed = this->Agree(row);
    this->ThrowIfFailed(agreed[0], localError);
    if (!SameValue(agreed, 1))
    {
      throw std::runtime_error(
        "The MPI ranks disagree on what this step writes (data sets, cell grids or a "
        "collection). Every rank must write the same kind of data.");
    }
    if (agreed[1] == kNone)
    {
      return this->FileKind;
    }
    const auto kind = static_cast<Kind>(agreed[1]);
    if (kind == Kind::Collection && agreed[3] != 0)
    {
      throw std::runtime_error(
        "Some MPI ranks write a collection and others carry no items. Every rank must list "
        "the same named items, without partitions where it has none.");
    }
    return kind;
  }

  /// Throw on every rank when an entry of \c errors (one per rank, the
  /// same on every rank, as gathered) is not empty, as ThrowIfFailed
  /// does: the lowest such rank throws its message, and the others throw
  /// "MPI rank <r> failed: <its message>".
  void ThrowGatheredError(const std::vector<std::string>& errors) const
  {
    for (size_t r = 0; r < errors.size(); ++r)
    {
      if (errors[r].empty())
      {
        continue;
      }
      if (static_cast<size_t>(this->Rank) == r || errors.size() == 1)
      {
        throw std::runtime_error(errors[r]);
      }
      throw std::runtime_error("MPI rank " + std::to_string(r) + " failed: " + errors[r]);
    }
  }

  /// Broadcast \c s from rank \c root to every rank. Two MPI calls: the
  /// size, then the text.
  void BroadcastString(std::string& s, int root) const
  {
#if FIDES_USE_MPI
    if (this->Comm == MPI_COMM_NULL || this->NumRanks < 2)
    {
      return;
    }
    unsigned long long size = s.size();
    MPI_Bcast(&size, 1, MPI_UNSIGNED_LONG_LONG, root, this->Comm);
    s.resize(static_cast<size_t>(size));
    if (size > 0)
    {
      MPI_Bcast(s.data(), static_cast<int>(size), MPI_CHAR, root, this->Comm);
    }
#else
    (void)s;
    (void)root;
#endif
  }

  /// Every rank's \c mine, in rank order. Two collective calls (the
  /// lengths, then the text), and every rank gets the text of all of them,
  /// so this is only for what a target's first step shares once per file.
  /// MPI counts the gathered text with an int: more than that is refused,
  /// on every rank (all see the same lengths), before the second call.
  std::vector<std::string> GatherStrings(const std::string& mine) const
  {
#if FIDES_USE_MPI
    if (this->Comm != MPI_COMM_NULL && this->NumRanks > 1)
    {
      const size_t n = static_cast<size_t>(this->NumRanks);
      unsigned long long myLength = mine.size();
      std::vector<unsigned long long> allLengths(n, 0);
      MPI_Allgather(&myLength,
                    1,
                    MPI_UNSIGNED_LONG_LONG,
                    allLengths.data(),
                    1,
                    MPI_UNSIGNED_LONG_LONG,
                    this->Comm);
      const unsigned long long total = std::accumulate(allLengths.begin(), allLengths.end(), 0ULL);
      if (total > static_cast<unsigned long long>(std::numeric_limits<int>::max()))
      {
        throw std::runtime_error("FidesWriter: what the MPI ranks share to write the schema (" +
                                 std::to_string(total) + " bytes over " + std::to_string(n) +
                                 " ranks) is more than one MPI call can gather.");
      }
      const int length = static_cast<int>(myLength);
      std::vector<int> lengths(allLengths.begin(), allLengths.end());
      std::vector<int> displacements(n, 0);
      for (size_t r = 1; r < n; ++r)
      {
        displacements[r] = displacements[r - 1] + lengths[r - 1];
      }
      std::string all(static_cast<size_t>(total), '\0');
      MPI_Allgatherv(mine.data(),
                     length,
                     MPI_CHAR,
                     all.data(),
                     lengths.data(),
                     displacements.data(),
                     MPI_CHAR,
                     this->Comm);
      std::vector<std::string> out;
      out.reserve(n);
      for (size_t r = 0; r < n; ++r)
      {
        out.push_back(
          all.substr(static_cast<size_t>(displacements[r]), static_cast<size_t>(lengths[r])));
      }
      return out;
    }
#endif
    return { mine };
  }

  /// The checks every write makes first, on what all ranks share: a step
  /// is open, nothing was written in it yet (a second write would put a
  /// second set of blocks to the same variables), and the write has the
  /// kind the file's first step fixed (rule 5). Identical on every rank, so
  /// all throw or none.
  void CheckWriteKind(Kind kind) const
  {
    this->ThrowIfFirstStepFailed();
    if (!this->InStep)
    {
      throw std::logic_error("BeginStep() must be called before Write().");
    }
    if (this->EngineInStep)
    {
      throw std::logic_error("FidesWriter: this step was already written. A step takes one "
                             "write: call EndStep() and BeginStep() before the next.");
    }
    if (this->FileKind != Kind::None && this->FileKind != kind)
    {
      throw std::runtime_error("FidesWriter: cannot mix writes of " + KindName(kind) +
                               " with writes of " + KindName(this->FileKind) +
                               " on the same engine. The file's first step wrote " +
                               KindName(this->FileKind) + ".");
    }
  }

  /// After the first step failed past its checks (see RunPutPhase), the
  /// file has no usable schema, and nothing more can be written to it.
  /// Identical on every rank.
  void ThrowIfFirstStepFailed() const
  {
    if (this->EngineFailed)
    {
      throw std::runtime_error(
        "FidesWriter: the ADIOS2 engine could not begin a step on some MPI rank; this file "
        "cannot be continued. Close the writer and write a new file.");
    }
    if (this->FirstStepFailed)
    {
      throw std::runtime_error(
        "FidesWriter: the first step failed before the schema was written; this file cannot be "
        "continued. Close the writer and write a new file.");
    }
  }

  /// Rule 4: the first step of the file must have data, since the schema
  /// is written once, from it.
  [[noreturn]] static void ThrowFirstStepWithoutData(const std::string& label)
  {
    throw std::runtime_error(
      label +
      " has no data on any MPI rank in the first step written. The schema is written "
      "once, from the first step, so the first step must have data.");
  }

  /// Whether the engine reads back what BP4 cannot: a block without
  /// elements, and a step without variables. As far as we know, only BP5
  /// and SST do. Identical on every rank.
  bool EngineReadsEmptyBlocks() const
  {
    const std::string type = this->Engine.Type();
    return type == "BP5Writer" || type == "SstWriter";
  }

  /// Rule 1, engines: a step in which the writer puts no variable at all
  /// cannot be read back from a BP4 file (ADIOS2 crashes opening it), nor,
  /// as far as we know, from engines other than BP5 and SST. \c label names
  /// the target without data.
  void CheckStepWithoutVariables(const std::string& label) const
  {
    if (this->TimeSet)
    {
      return; // the "time" variable is put
    }
    if (this->EngineReadsEmptyBlocks())
    {
      return;
    }
    throw std::runtime_error(
      label +
      " has no data on any MPI rank in this step, so the step would hold no variable. "
      "The " +
      this->Engine.Type() +
      " engine cannot read such a step back; use the BP5 engine to write steps without data "
      "(or set a time for the step).");
  }

  // --- Data sets ---

  /// The arrays of a data set partition whose variables are defined with an
  /// element type agreed among the ranks in the target's first step (see
  /// DataSetTypes), each in a column of DataSetPlan::HighestType. Those of
  /// a column all go to one variable, or, for rectilinear coordinates, to
  /// three variables of one element type. The other variables of a data set
  /// have fixed element types: uniform coordinates and dims, and the cell
  /// types and vertex counts of explicit cells (see kExplicitCellTypes).
  enum ArrayColumn : size_t
  {
    kCoordinateArrays = 0,       // explicit coordinates, or rectilinear x, y and z
    kConnectivityArray = 1,      // of a single-type or explicit cell set
    kKindOffsetsArrays = 2,      // 4: of each kind of polydata cells
    kKindConnectivityArrays = 6, // 4: of each kind of polydata cells
    kArrays = 10
  };

  /// One array of a partition (see ArrayColumn).
  struct TypedArray
  {
    size_t Column;
    std::string Name;
    const RawArray* Array;
  };

  /// The arrays of \c p with values, by ArrayColumn.
  static std::vector<TypedArray> ArraysOf(const PartitionInfo& p)
  {
    std::vector<TypedArray> arrays;
    if (p.Coordinates == PartitionInfo::CoordType::Rectilinear)
    {
      arrays = { { kCoordinateArrays, "x coordinates", &p.XCoords },
                 { kCoordinateArrays, "y coordinates", &p.YCoords },
                 { kCoordinateArrays, "z coordinates", &p.ZCoords } };
    }
    else if (p.Coordinates == PartitionInfo::CoordType::Explicit)
    {
      arrays = { { kCoordinateArrays, "coordinates", &p.ExplicitCoords } };
    }
    if (p.Cells == PartitionInfo::CellType::SingleType)
    {
      arrays.push_back({ kConnectivityArray, "connectivity", &p.SingleTypeConnectivity });
    }
    else if (p.Cells == PartitionInfo::CellType::Explicit)
    {
      arrays.push_back({ kConnectivityArray, "connectivity", &p.ExplicitConnectivity });
    }
    else if (p.Cells == PartitionInfo::CellType::PolyData)
    {
      for (size_t r = 0; r < 4; ++r)
      {
        auto ref = GetPolyDataRole(p, static_cast<int>(r));
        const std::string kind = std::string("polydata ") + kPolyDataKinds[r];
        arrays.push_back({ kKindOffsetsArrays + r, kind + " offsets", &ref.Offsets });
        arrays.push_back(
          { kKindConnectivityArrays + r, kind + " connectivity", &ref.Connectivity });
      }
    }
    arrays.erase(std::remove_if(arrays.begin(),
                                arrays.end(),
                                [](const TypedArray& a) { return !a.Array->IsValid(); }),
                 arrays.end());
    return arrays;
  }

  /// What rule 7 fixes for a data set target in its first step: the
  /// coordinate and cell types, the shape of the cells of a single-type
  /// cell set, and the kinds of cells of polydata, which the schema names,
  /// and the element types its variables are defined with.
  struct DataSetTypes
  {
    PartitionInfo::CoordType Coordinates = PartitionInfo::CoordType::Uniform;
    PartitionInfo::CellType Cells = PartitionInfo::CellType::Structured;
    /// Of a single-type cell set with cells; VertsPerCell is 0 otherwise.
    long long Shape = 0;
    long long VertsPerCell = 0;
    /// Of polydata: the kinds of cells (see kPolyDataKinds) some partition
    /// has, on any rank.
    std::array<bool, 4> Kinds{};
    /// The element types of the arrays (see ArraysOf), those of the lowest
    /// rank with such an array. The rank with data first has coordinates
    /// (of uniform coordinates, Float64 stands for none). The connectivity
    /// of a single-type or explicit cell set is that of the lowest rank
    /// with cells (Int64 when none has), and so are, per kind of polydata
    /// cells, the offsets and connectivity of the lowest rank with such
    /// cells (Int64 when none has).
    DataType CoordinateArrays = DataType::Float64;
    DataType Connectivity = DataType::Int64;
    std::array<DataType, 4> KindOffsets{
      { DataType::Int64, DataType::Int64, DataType::Int64, DataType::Int64 }
    };
    std::array<DataType, 4> KindConnectivity{
      { DataType::Int64, DataType::Int64, DataType::Int64, DataType::Int64 }
    };

    std::string ToString() const
    {
      PartitionInfo p;
      p.Coordinates = this->Coordinates;
      p.Cells = this->Cells;
      return "'" + p.GetDataModelTypeString() + "'";
    }
    std::string ShapeString() const
    {
      return "cell shape " + std::to_string(this->Shape) + " with " +
        std::to_string(this->VertsPerCell) + " vertices per cell";
    }
    bool SameTypes(const DataSetTypes& other) const
    {
      return this->Coordinates == other.Coordinates && this->Cells == other.Cells;
    }
    /// False only when both have cells of a single type, and these differ.
    bool SameShape(const DataSetTypes& other) const
    {
      return this->VertsPerCell == 0 || other.VertsPerCell == 0 ||
        (this->Shape == other.Shape && this->VertsPerCell == other.VertsPerCell);
    }
  };

  /// The types of this rank's \c partitions (with data, and alike: see
  /// CheckDataSetPartitions), which must not be empty.
  static DataSetTypes TypesOf(const std::vector<PartitionInfo>& partitions)
  {
    DataSetTypes types;
    types.Coordinates = partitions[0].Coordinates;
    types.Cells = partitions[0].Cells;
    for (const auto& p : partitions)
    {
      if (p.Cells == PartitionInfo::CellType::SingleType && p.NumberOfCells() > 0)
      {
        types.Shape = static_cast<long long>(p.SingleCellShape);
        types.VertsPerCell = static_cast<long long>(p.VertsPerCell);
        break;
      }
    }
    return types;
  }

  /// What the ranks agreed on for one data set target.
  struct DataSetPlan
  {
    bool HasData = false;
    /// The lowest rank with data, or -1.
    int Root = -1;
    DataSetTypes Types;
    /// The ranks with data do not have the same types (or cell shape).
    bool Differs = false;
    /// Of polydata, per kind of cells: the lowest rank with a partition
    /// without them, or -1.
    std::array<int, 4> LacksKind{ { -1, -1, -1, -1 } };
    /// Per array of ArrayColumn: the largest and the smallest element type
    /// that the ranks with such an array have, or -1 when none has. A rank
    /// without the array (without data, or without cells) has no element
    /// type of its own, and every rank defines its variable, in the target's
    /// first step, with that of the lowest rank with it (see DataSetTypes);
    /// every rank that has it must have that one (CheckArrayTypesAgreed).
    std::array<long long, kArrays> HighestType{};
    std::array<long long, kArrays> LowestType{};
    /// The fields of the target: in its first step, those of all
    /// partitions of all ranks (see ShareFirstStepFields), later those of
    /// its first step. Per field, the lowest rank with a partition that has
    /// values of it in this step (\c FieldOn), and with a partition with
    /// points (with cells, for a cell field) that has none (\c FieldOff), or
    /// -1.
    std::vector<FieldDefinition> Fields;
    std::vector<int> FieldOn;
    std::vector<int> FieldOff;
    /// In the target's first step: the ranks with data do not all have the
    /// same fields (RankFields), and some rank has no data.
    bool FieldsDiffer = false;
    bool SomeRankWithoutData = false;
  };

  /// \c rep, the partition the schema of a data set target is written from,
  /// with what the ranks agreed on in \c types that \c rep may not have: the
  /// cell shape of a single-type cell set (\c rep may have no cells).
  static PartitionInfo SchemaPartition(const PartitionInfo& rep, const DataSetTypes& types)
  {
    PartitionInfo out = rep;
    if (types.VertsPerCell > 0)
    {
      out.SingleCellShape = static_cast<CellShape>(types.Shape);
      out.VertsPerCell = static_cast<int64_t>(types.VertsPerCell);
    }
    return out;
  }

  /// This rank's element type of each array of ArrayColumn: that of its
  /// first partition with such an array (they all have the same one, see
  /// CheckArrayTypesOf), or -1 when it has none.
  static std::array<long long, kArrays> ArrayTypesOf(const std::vector<PartitionInfo>& partitions)
  {
    std::array<long long, kArrays> types;
    types.fill(-1);
    for (const auto& p : partitions)
    {
      for (const auto& array : ArraysOf(p))
      {
        if (types[array.Column] < 0)
        {
          types[array.Column] = static_cast<long long>(array.Array->Type);
        }
      }
    }
    return types;
  }

  /// The entries of a data set target in the row of Agree, from its first
  /// column: AppendValue pairs of the types that must agree (rule 7), then
  /// the RankIf and RankPayload entries, then an AppendValue pair of the
  /// element type of each array of ArrayColumn. After the target's first
  /// step, two RankIf entries per field of the first step follow them.
  enum DataSetColumn : size_t
  {
    kHasData = 0,          // RankIf: has data
    kCoordinates = 1,      // AppendValue: coordinate type
    kCells = 3,            // AppendValue: cell type
    kShape = 5,            // AppendValue: single-type cell shape (with cells)
    kVertsPerCell = 7,     // AppendValue: single-type vertices per cell
    kConnectivity = 9,     // RankPayload: connectivity element type
    kKinds = 10,           // 4 RankPayload: has polydata cells of a kind, and
                           //   the element types of its offsets and connectivity
    kLacksKind = 14,       // 4 RankIf: a polydata partition without cells of a kind
    kFieldsHash = 18,      // AppendValue: hash of the rank's fields (first step)
    kWithoutData = 20,     // RankIf: has no data (first step)
    kCoordinateType = 21,  // RankPayload: coordinate element type
    kArrayTypes = 22,      // kArrays AppendValue: element type of each ArrayColumn
    kDataSetRowWidth = 42, // the number of entries before those of the fields
    kFieldOn = 0,          // per field, from kDataSetRowWidth + 2 * field: RankIf,
                           //   a partition has values of it
    kFieldOff = 1          //   RankIf, a partition with points (cells) has none
  };
  static_assert(kArrayTypes + 2 * kArrays == kDataSetRowWidth, "row layout");

  /// The number of entries of a data set target with \c numFields fields
  /// of its first step in the row of Agree.
  static size_t DataSetRowWidth(size_t numFields) { return kDataSetRowWidth + 2 * numFields; }

  /// This rank's row entries for a data set target (see DataSetColumn).
  /// \c fields are this rank's fields (CollectFields); in the target's
  /// first step (\c first), their hash goes in the row, later the entries
  /// of each of the \c numFields fields of the first step.
  void AppendDataSetRow(const std::vector<PartitionInfo>& partitions,
                        const RankFields& fields,
                        bool first,
                        size_t numFields,
                        std::vector<long long>& row) const
  {
    const bool has = !partitions.empty();
    const DataSetTypes types = has ? TypesOf(partitions) : DataSetTypes();
    row.push_back(this->RankIf(has));
    AppendValue(row, has, static_cast<long long>(types.Coordinates));
    AppendValue(row, has, static_cast<long long>(types.Cells));
    AppendValue(row, types.VertsPerCell > 0, types.Shape);
    AppendValue(row, types.VertsPerCell > 0, types.VertsPerCell);
    const auto arrayTypes = ArrayTypesOf(partitions);
    const long long conn = arrayTypes[kConnectivityArray];
    row.push_back(this->RankPayload(conn >= 0, conn));
    // The kinds of polydata cells are merged (a maximum of RankIf-like
    // entries is "some rank has"), not compared: each partition puts an
    // empty block of the kinds it lacks.
    std::array<long long, 4> kinds;
    std::array<long long, 4> lacks;
    for (size_t r = 0; r < 4; ++r)
    {
      bool lack = false;
      for (const auto& p : partitions)
      {
        lack = lack ||
          (p.Cells == PartitionInfo::CellType::PolyData &&
           !GetPolyDataRole(p, static_cast<int>(r)).Offsets.IsValid());
      }
      // Cells without vertices have offsets but no connectivity.
      const long long offsets = arrayTypes[kKindOffsetsArrays + r];
      const long long conns = arrayTypes[kKindConnectivityArrays + r];
      const long long payload =
        offsets * 16 + (conns >= 0 ? conns : static_cast<long long>(DataType::Int64));
      kinds[r] = this->RankPayload(offsets >= 0, payload);
      lacks[r] = this->RankIf(lack);
    }
    row.insert(row.end(), kinds.begin(), kinds.end());
    row.insert(row.end(), lacks.begin(), lacks.end());
    // In the first step, the ranks find out whether those with data have
    // the same fields, which they then hold already (ShareFirstStepFields).
    AppendValue(row, first && has, first ? HashValue(fields.Serialize()) : 0);
    row.push_back(this->RankIf(first && !has));
    // The element types of the arrays: that of the lowest rank with
    // coordinates defines their variables, and all ranks must have the same
    // ones (CheckArrayTypesAgreed).
    const long long coords = arrayTypes[kCoordinateArrays];
    row.push_back(this->RankPayload(coords >= 0, coords));
    for (size_t a = 0; a < kArrays; ++a)
    {
      AppendValue(row, arrayTypes[a] >= 0, arrayTypes[a]);
    }
    // Later, whether each field of the first step is on some partition, and
    // missing from some.
    for (size_t k = 0; k < numFields; ++k)
    {
      const bool known = !first && k < fields.On.size() && k < fields.Off.size();
      row.push_back(this->RankIf(known && fields.On[k]));
      row.push_back(this->RankIf(known && fields.Off[k]));
    }
  }

  /// Read a data set target's agreement off the agreed row (its entries
  /// start at \c column). \c fields are those of the target's first step,
  /// or null in its first step. Identical on every rank.
  static DataSetPlan ReadDataSetRow(const std::vector<long long>& agreed,
                                    size_t column,
                                    const std::vector<FieldDefinition>* fields)
  {
    DataSetPlan plan;
    plan.HighestType.fill(-1);
    plan.LowestType.fill(-1);
    plan.Root = LowestRank(agreed[column + kHasData]);
    plan.HasData = plan.Root >= 0;
    if (fields)
    {
      plan.Fields = *fields;
      for (size_t k = 0; k < fields->size(); ++k)
      {
        const size_t c = column + kDataSetRowWidth + 2 * k;
        plan.FieldOn.push_back(LowestRank(agreed[c + kFieldOn]));
        plan.FieldOff.push_back(LowestRank(agreed[c + kFieldOff]));
      }
    }
    if (!plan.HasData)
    {
      return plan;
    }
    plan.FieldsDiffer = !SameValue(agreed, column + kFieldsHash);
    plan.SomeRankWithoutData = LowestRank(agreed[column + kWithoutData]) >= 0;
    for (size_t c : { kCoordinates, kCells, kShape, kVertsPerCell })
    {
      plan.Differs = plan.Differs || !SameValue(agreed, column + c);
    }
    plan.Types.Coordinates = static_cast<PartitionInfo::CoordType>(agreed[column + kCoordinates]);
    plan.Types.Cells = static_cast<PartitionInfo::CellType>(agreed[column + kCells]);
    if (agreed[column + kShape] != kNone)
    {
      plan.Types.Shape = agreed[column + kShape];
      plan.Types.VertsPerCell = agreed[column + kVertsPerCell];
    }
    const long long coords = LowestRankPayload(agreed[column + kCoordinateType]);
    if (coords >= 0)
    {
      plan.Types.CoordinateArrays = static_cast<DataType>(coords);
    }
    const long long conn = LowestRankPayload(agreed[column + kConnectivity]);
    if (conn >= 0)
    {
      plan.Types.Connectivity = static_cast<DataType>(conn);
    }
    for (size_t r = 0; r < 4; ++r)
    {
      const long long types = LowestRankPayload(agreed[column + kKinds + r]);
      plan.Types.Kinds[r] = types >= 0;
      if (types >= 0)
      {
        plan.Types.KindOffsets[r] = static_cast<DataType>(types / 16);
        plan.Types.KindConnectivity[r] = static_cast<DataType>(types % 16);
      }
      plan.LacksKind[r] = LowestRank(agreed[column + kLacksKind + r]);
    }
    for (size_t a = 0; a < kArrays; ++a)
    {
      const size_t c = column + kArrayTypes + 2 * a;
      plan.HighestType[a] = agreed[c] == kNone ? -1 : agreed[c];
      plan.LowestType[a] = agreed[c] == kNone ? -1 : -agreed[c + 1];
    }
    // The lowest rank with polydata cells of a kind may have only cells
    // without vertices, and so no connectivity of its own (its RankPayload
    // says int64): the connectivity takes the element type of the ranks
    // that have some (CheckArrayTypesAgreed refuses ranks that differ).
    for (size_t r = 0; r < 4; ++r)
    {
      const long long conns = plan.HighestType[kKindConnectivityArrays + r];
      if (plan.Types.Kinds[r] && conns >= 0)
      {
        plan.Types.KindConnectivity[r] = static_cast<DataType>(conns);
      }
    }
    return plan;
  }

  /// Rule 7, among the ranks: throw when those with data for a target do not
  /// have the same types (\c plan.Differs, the same on every rank). Naming
  /// the ranks takes one more collective call, which gets a row per rank,
  /// but only for a write that is refused.
  void CheckDataSetRanksAgree(const DataSetPlan& plan,
                              const std::vector<PartitionInfo>& partitions,
                              const std::string& label) const
  {
    if (!plan.Differs)
    {
      return;
    }
    const bool has = !partitions.empty();
    const DataSetTypes mine = has ? TypesOf(partitions) : DataSetTypes();
    const size_t width = 5;
    const auto rows = this->GatherRows({ has ? 1 : 0,
                                         static_cast<long long>(mine.Coordinates),
                                         static_cast<long long>(mine.Cells),
                                         mine.Shape,
                                         mine.VertsPerCell });
    auto typesOf = [&rows](size_t r) {
      DataSetTypes types;
      types.Coordinates = static_cast<PartitionInfo::CoordType>(rows[r * width + 1]);
      types.Cells = static_cast<PartitionInfo::CellType>(rows[r * width + 2]);
      types.Shape = rows[r * width + 3];
      types.VertsPerCell = rows[r * width + 4];
      return types;
    };
    const auto root = static_cast<size_t>(plan.Root);
    const DataSetTypes first = typesOf(root);
    for (size_t r = root + 1; r < rows.size() / width; ++r)
    {
      if (rows[r * width] == 0)
      {
        continue;
      }
      const DataSetTypes types = typesOf(r);
      if (!first.SameTypes(types))
      {
        throw std::runtime_error(label + ": all ranks must have the same CoordType and CellType (" +
                                 first.ToString() + " vs " + types.ToString() + " on rank " +
                                 std::to_string(r) + ").");
      }
    }
    // The first rank with cells is not always the first with data.
    DataSetTypes withCells;
    size_t withCellsRank = 0;
    for (size_t r = root; r < rows.size() / width; ++r)
    {
      const DataSetTypes types = typesOf(r);
      if (rows[r * width] == 0 || types.VertsPerCell == 0)
      {
        continue;
      }
      if (withCells.VertsPerCell == 0)
      {
        withCells = types;
        withCellsRank = r;
      }
      else if (!withCells.SameShape(types))
      {
        throw std::runtime_error(
          label + ": all ranks must have cells of the same shape (" + withCells.ShapeString() +
          " on rank " + std::to_string(withCellsRank) + " vs " + types.ShapeString() + " on rank " +
          std::to_string(r) + "). The schema names one cell shape for a single-type cell set.");
      }
    }
    throw std::runtime_error(label + ": all ranks must have the same CoordType and CellType.");
  }

  /// Rule 7: a data set target keeps the coordinate and cell types, and the
  /// cell shape, of its first step. \c key is "" for Write, the item name
  /// for a collection.
  void CheckDataSetTypes(const std::string& key,
                         const DataSetPlan& plan,
                         const std::string& label) const
  {
    auto it = this->DataSetTargets.find(key);
    if (!plan.HasData || it == this->DataSetTargets.end())
    {
      return;
    }
    if (!it->second.SameTypes(plan.Types))
    {
      throw std::runtime_error(label + " has " + plan.Types.ToString() +
                               " partitions in this step but had " + it->second.ToString() +
                               " partitions in the first step written. The schema is written once, "
                               "so the coordinate and cell types cannot change between steps.");
    }
    if (!it->second.SameShape(plan.Types))
    {
      throw std::runtime_error(label + " has " + plan.Types.ShapeString() +
                               " in this step but had " + it->second.ShapeString() +
                               " in the first step written. The schema is written once, so the "
                               "cell shape cannot change between steps.");
    }
    for (size_t r = 0; r < 4; ++r)
    {
      if (plan.Types.Kinds[r] && !it->second.Kinds[r])
      {
        throw std::runtime_error(
          label + " has polydata " + kPolyDataKinds[r] +
          " cells in this step, but had none in the first step written. The schema is written "
          "once, and lists only the kinds of polydata cells (verts, lines, polys, strips) that "
          "some partition had in the first step.");
      }
    }
  }

  /// The element type, as ArrayTypesOf gives it, of the variable of each
  /// array of ArrayColumn as \c types defines it.
  static long long DefinedType(const DataSetTypes& types, size_t column)
  {
    if (column == kCoordinateArrays)
    {
      return static_cast<long long>(types.CoordinateArrays);
    }
    if (column == kConnectivityArray)
    {
      return static_cast<long long>(types.Connectivity);
    }
    if (column < kKindConnectivityArrays)
    {
      return static_cast<long long>(types.KindOffsets[column - kKindOffsetsArrays]);
    }
    return static_cast<long long>(types.KindConnectivity[column - kKindConnectivityArrays]);
  }

  /// The name of the arrays of \c column in messages.
  static std::string ArrayName(size_t column)
  {
    if (column == kCoordinateArrays)
    {
      return "coordinates";
    }
    if (column == kConnectivityArray)
    {
      return "connectivity";
    }
    if (column < kKindConnectivityArrays)
    {
      return std::string("polydata ") + kPolyDataKinds[column - kKindOffsetsArrays] + " offsets";
    }
    return std::string("polydata ") + kPolyDataKinds[column - kKindConnectivityArrays] +
      " connectivity";
  }

  static std::string TypeName(long long type)
  {
    return ConvertDataTypeToString(static_cast<DataType>(type));
  }

  /// The element types of the coordinate and cell arrays, within this
  /// rank's \c partitions: each array of ArrayColumn has the same element
  /// type in every partition (the x, y and z coordinates of a rectilinear
  /// grid too, which have one element type in the schema), and the cell
  /// types and vertex counts of explicit cells have the fixed ones (see
  /// kExplicitCellTypes). CheckArrayTypesAgreed compares them among the
  /// ranks and with the first step. Local to the rank; returns the error.
  std::string CheckArrayTypesOf(const std::vector<PartitionInfo>& partitions,
                                const std::string& label) const
  {
    std::array<long long, kArrays> firstType;
    firstType.fill(-1);
    std::array<std::string, kArrays> firstName;
    std::array<size_t, kArrays> firstIndex{};
    for (size_t i = 0; i < partitions.size(); ++i)
    {
      const auto& p = partitions[i];
      const std::string where = label + ", partition " + std::to_string(i) +
        (this->NumRanks > 1 ? " on MPI rank " + std::to_string(this->Rank) : std::string());
      for (const auto& array : ArraysOf(p))
      {
        const size_t c = array.Column;
        const auto type = static_cast<long long>(array.Array->Type);
        if (firstType[c] < 0)
        {
          firstType[c] = type;
          firstName[c] = array.Name;
          firstIndex[c] = i;
        }
        else if (firstType[c] != type)
        {
          return where + ": the " + array.Name + " have elements of type " + TypeName(type) +
            ", but the " + firstName[c] + " of partition " + std::to_string(firstIndex[c]) +
            " have " + TypeName(firstType[c]) + "." + kSameElementType;
        }
      }
      if (p.Cells == PartitionInfo::CellType::Explicit && p.NumberOfCells() > 0)
      {
        for (const auto& [array, type, name] :
             { std::make_tuple(&p.ExplicitCellTypes, kExplicitCellTypes, "cell types"),
               std::make_tuple(&p.ExplicitNumVerts, kExplicitNumVerts, "vertex counts") })
        {
          if (array->Type != type)
          {
            return where + ": the " + name + " of its explicit cells have elements of type " +
              ConvertDataTypeToString(array->Type) + ", but they must be " +
              ConvertDataTypeToString(type) + ".";
          }
        }
      }
    }
    return {};
  }

  /// What every message about the element type of an array ends with.
  static constexpr const char* kSameElementType = " Every partition, on every rank and in every "
                                                  "step, must use the same element type for it.";

  /// The element types of the coordinate and cell arrays among the ranks
  /// (each rank's partitions agree, see CheckArrayTypesOf): every rank that
  /// has an array of ArrayColumn must have the element type of the others,
  /// and, after the target's first step, that of its variable (see
  /// DataSetTypes), which the first step defined. \c key is "" for Write,
  /// the item name for a collection. Identical on every rank.
  void CheckArrayTypesAgreed(const std::string& key,
                             const DataSetPlan& plan,
                             const std::string& label) const
  {
    auto it = this->DataSetTargets.find(key);
    const DataSetTypes* defined = it == this->DataSetTargets.end() ? nullptr : &it->second;
    for (size_t c = 0; c < kArrays; ++c)
    {
      const long long type = plan.HighestType[c];
      if (type < 0)
      {
        continue;
      }
      if (plan.LowestType[c] != type)
      {
        throw std::runtime_error(label + ": the MPI ranks have " + ArrayName(c) +
                                 " of different element types (" + TypeName(plan.LowestType[c]) +
                                 " and " + TypeName(type) + ")." + kSameElementType);
      }
      if (!defined || DefinedType(*defined, c) == type)
      {
        continue;
      }
      // A kind of polydata cells that the first step did not have is
      // refused by CheckDataSetTypes.
      if (c >= kKindOffsetsArrays)
      {
        const size_t r =
          c < kKindConnectivityArrays ? c - kKindOffsetsArrays : c - kKindConnectivityArrays;
        if (!defined->Kinds[r])
        {
          continue;
        }
      }
      throw std::runtime_error(
        label + " has " + ArrayName(c) + " of element type " + TypeName(type) +
        " in this step, but its variable was defined with " + TypeName(DefinedType(*defined, c)) +
        " in the first step written (that of the lowest MPI rank with such "
        "an array then, or int64 when there was none)." +
        kSameElementType);
    }
  }

  /// A polydata partition without cells of a kind the schema lists puts an
  /// empty block of its variables (see WritePolyDataCells), which only some
  /// engines read back (see EngineReadsEmptyBlocks). \c kinds are those of
  /// the schema. Identical on every rank. (A partition without any cells is
  /// refused before, by CheckEmptyBlocksSupported.)
  void CheckPolyDataKindBlocks(const DataSetPlan& plan,
                               const std::array<bool, 4>& kinds,
                               const std::string& label) const
  {
    if (!plan.HasData || this->EngineReadsEmptyBlocks())
    {
      return;
    }
    for (size_t r = 0; r < 4; ++r)
    {
      if (kinds[r] && plan.LacksKind[r] >= 0)
      {
        throw std::runtime_error(
          label + " has a partition without polydata " + kPolyDataKinds[r] +
          " cells, which other partitions have (the first on MPI rank " +
          std::to_string(plan.LacksKind[r]) + "), so it needs empty blocks of the " +
          kPolyDataKinds[r] +
          " variables. Only the BP5 and SST engines read empty blocks back, and this file is "
          "written with the " +
          this->Engine.Type() +
          " engine. Use BP5, or give every partition cells of the same kinds.");
      }
    }
  }

  /// Rule 7, in a data set target's first step: the schema names the cell
  /// shape of a single-type cell set, so some partition must have cells
  /// then. (Single-type partitions without cells take no part in the shape:
  /// see TypesOf.) Identical on every rank.
  static void CheckFirstStepShape(const DataSetPlan& plan, const std::string& label)
  {
    if (!plan.HasData || plan.Types.Cells != PartitionInfo::CellType::SingleType ||
        plan.Types.VertsPerCell > 0)
    {
      return;
    }
    throw std::runtime_error(
      label +
      " is written with a single-type cell set but has no cells on any MPI rank in the first "
      "step written, so the cell shape, which the schema names, is unknown. Give some partition "
      "cells in the first step, or use an explicit cell set.");
  }

  /// An unstructured or polydata partition with points but no cells puts
  /// an empty block of each of its cell variables and cell fields (see
  /// WriteCells and WriteFields), which only some engines read back (see
  /// EngineReadsEmptyBlocks). Local to the rank; returns the error.
  std::string CheckEmptyBlocksSupported(const std::vector<PartitionInfo>& partitions,
                                        const std::string& label) const
  {
    if (this->EngineReadsEmptyBlocks())
    {
      return {};
    }
    for (size_t i = 0; i < partitions.size(); ++i)
    {
      if (HasCellBlocks(partitions[i]) && partitions[i].NumberOfCells() == 0)
      {
        return label + ", partition " + std::to_string(i) +
          ": has points but no cells, so it needs empty blocks of its cell variables and cell "
          "fields. Only the BP5 and SST engines read empty blocks back, and this file is written "
          "with the " +
          this->Engine.Type() + " engine. Use BP5, or leave out partitions without cells.";
      }
      for (int r = 0; partitions[i].Cells == PartitionInfo::CellType::PolyData && r < 4; ++r)
      {
        auto ref = GetPolyDataRole(partitions[i], r);
        if (ref.Offsets.IsValid() && !ref.Connectivity.IsValid())
        {
          return label + ", partition " + std::to_string(i) + ": has polydata " +
            kPolyDataKinds[static_cast<size_t>(r)] +
            " cells without vertices, so it needs an empty block of their connectivity. Only the "
            "BP5 and SST engines read empty blocks back, and this file is written with the " +
            this->Engine.Type() + " engine. Use BP5.";
        }
      }
    }
    return {};
  }

  /// Whether \c field is written (see DefineFieldVariables): a point,
  /// cell or whole-dataset field that the field filter lets through.
  bool IsWrittenField(const FieldInfo& field) const
  {
    return IsDataSetFieldAssociation(field.Association) && this->ShouldWriteField(field.Name);
  }

  /// Two fields of one association with one name in a partition would be
  /// written to one variable: the first step would fail in ADIOS2 after it
  /// has started (the variable is defined twice), and a later one would put
  /// the wrong field. Local to the rank; returns the error.
  std::string CheckFieldsUnique(const std::vector<PartitionInfo>& partitions,
                                const std::string& label) const
  {
    for (const auto& p : partitions)
    {
      std::set<std::pair<std::string, FieldAssociation>> fields;
      for (const auto& field : p.Fields)
      {
        if (this->IsWrittenField(field) && !fields.emplace(field.Name, field.Association).second)
        {
          return label + " has two " + FieldDefinition::Of(field).AssociationName() +
            " fields named '" + field.Name +
            "' in one partition. They would be written to one variable, so the fields of one "
            "association must have unique names.";
        }
      }
    }
    return {};
  }

  // --- Data-set fields ---
  //
  // Each field is one ADIOS2 variable with one block per partition, and the
  // reader pairs the blocks with the partitions by position. The schema and
  // the field variables are written once, in the target's first step, from
  // the fields of all partitions of all ranks then; later steps may not add
  // or change a field. In every step, a field on no partition is not
  // written (it reads back as absent), and a field on some partitions gets
  // an empty block on the others, which read back without it. Only BP5 and
  // SST read empty blocks back, so with other engines a field must be on
  // every partition with points (with cells, for a cell field; every
  // partition, for a whole-dataset field) or on none. A whole-dataset field
  // is a local variable instead, with a block of any length per partition.

  /// This rank's fields of a data set target (see CollectFieldsOf): in the
  /// target's first step (\c key not yet a target) those of its
  /// partitions, later those of the first step. Local to the rank; returns
  /// the error.
  std::string CollectFields(const std::string& key,
                            const std::vector<PartitionInfo>& partitions,
                            const std::string& label,
                            RankFields& out) const
  {
    auto it = this->DataSetFields.find(key);
    auto types = this->DataSetTargets.find(key);
    if (it != this->DataSetFields.end() && types != this->DataSetTargets.end() &&
        !partitions.empty() && !types->second.SameTypes(TypesOf(partitions)))
    {
      // Refused for its types (CheckDataSetTypes), which says more.
      out = RankFields();
      out.HasData = true;
      return {};
    }
    return CollectFieldsOf(
      partitions,
      it == this->DataSetFields.end() ? nullptr : &it->second,
      label,
      [this](const FieldInfo& f) { return this->IsWrittenField(f); },
      out);
  }

  /// The number of fields of a data set target's first step, which have
  /// entries in the row of Agree after it; 0 in its first step.
  size_t NumberOfAgreedFields(const std::string& key) const
  {
    auto it = this->DataSetFields.find(key);
    return it == this->DataSetFields.end() ? 0 : it->second.size();
  }

  /// The fields of the first step of a data set target that will be
  /// written, or null in its first step.
  const std::vector<FieldDefinition>* AgreedFields(const std::string& key) const
  {
    auto it = this->DataSetFields.find(key);
    return it == this->DataSetFields.end() ? nullptr : &it->second;
  }

  /// Set the fields of \c plan, in a data set target's first step, from
  /// those of all ranks with data: \c gathered, every rank's RankFields
  /// (serialized, in rank order), when the ranks' fields differ
  /// (\c plan.FieldsDiffer); otherwise every rank with data has the same
  /// fields, \c mine, and gives them to those without data. Throws, on
  /// every rank, when two ranks define a field differently.
  void MergeFirstStepFields(DataSetPlan& plan,
                            const RankFields& mine,
                            const std::vector<std::string>& gathered,
                            const std::string& label) const
  {
    std::vector<std::pair<int, RankFields>> ranks;
    if (plan.FieldsDiffer)
    {
      for (size_t r = 0; r < gathered.size(); ++r)
      {
        ranks.emplace_back(static_cast<int>(r), RankFields::Deserialize(gathered[r]));
      }
    }
    else
    {
      ranks.emplace_back(plan.Root,
                         gathered.empty() ? mine : RankFields::Deserialize(gathered.front()));
    }
    const std::string error =
      MergeRankFields(ranks, label, plan.Fields, plan.FieldOn, plan.FieldOff);
    if (!error.empty())
    {
      throw std::runtime_error(error);
    }
  }

  /// In a data set target's first step, give every rank the fields of all
  /// partitions of all ranks (see MergeFirstStepFields). When the ranks with
  /// data have the same fields (the hash of the row of Agree), they hold
  /// them already, and the lowest of them broadcasts them to the ranks
  /// without data, if any; only when they differ are they gathered from
  /// every rank. Collective, unless every rank has the same fields.
  void ShareFirstStepFields(DataSetPlan& plan,
                            const RankFields& mine,
                            const std::string& label) const
  {
    std::vector<std::string> gathered;
    if (plan.FieldsDiffer)
    {
      gathered = this->GatherStrings(mine.Serialize());
    }
    else if (plan.SomeRankWithoutData)
    {
      std::string message = this->Rank == plan.Root ? mine.Serialize() : std::string();
      this->BroadcastString(message, plan.Root);
      gathered.push_back(message);
    }
    this->MergeFirstStepFields(plan, mine, gathered, label);
  }

  /// A partition with points (with cells, for a cell field) without a
  /// field that other partitions have in the step puts an empty block of it
  /// (see WriteFields), which only some engines read back (see
  /// EngineReadsEmptyBlocks); with other engines, a field must be on every
  /// such partition or on none. Identical on every rank.
  void CheckFieldsOnPartitions(const DataSetPlan& plan, const std::string& label) const
  {
    if (this->EngineReadsEmptyBlocks())
    {
      return;
    }
    for (size_t k = 0; k < plan.Fields.size(); ++k)
    {
      if (plan.FieldOn[k] < 0 || plan.FieldOff[k] < 0)
      {
        continue;
      }
      const auto& field = plan.Fields[k];
      const std::string elements = field.Pick("points", "cells", "data");
      const std::string where = this->NumRanks > 1
        ? " (the first on MPI rank " + std::to_string(plan.FieldOn[k]) +
          ") but not on others (the first on MPI rank " + std::to_string(plan.FieldOff[k]) + ")"
        : " but not on others";
      throw std::runtime_error(
        label + ": " + field.Label() + " is on some partitions with " + elements + where +
        " in this step, so the others need empty blocks of it. Only the BP5 and SST engines read "
        "empty blocks back, and this file is written with the " +
        this->Engine.Type() + " engine. Use BP5, or put the field on every partition with " +
        elements + " or on none.");
    }
  }

  /// Compute the global block layout of a data set's partitions and this
  /// rank's counts, for defining and putting its variables. Collective.
  void ComputeBlocks(const std::vector<PartitionInfo>& partitions, const DataSetTypes& types)
  {
    this->ComputeGlobalBlockInfo(partitions, types.Coordinates, types.Cells);
    this->LocalPoints = 0;
    this->LocalCells = 0;
    this->LocalConns = 0;
    for (const auto& p : partitions)
    {
      this->LocalPoints += p.NumberOfPoints();
      this->LocalCells += p.NumberOfCells();
      if (this->GlobalCellType == PartitionInfo::CellType::SingleType)
      {
        this->LocalConns += p.SingleTypeConnectivity.NumValues;
      }
      else if (this->GlobalCellType == PartitionInfo::CellType::Explicit)
      {
        this->LocalConns += p.ExplicitConnectivity.NumValues;
      }
    }
  }

  void DoWrite(const std::vector<PartitionInfo>& input)
  {
    const std::string label = "The partitioned dataset";
    this->CheckWriteKind(Kind::DataSet);

    // (a) Local: drop partitions without data, check the rest.
    const std::vector<PartitionInfo> partitions = WithData(input);
    std::string error = CheckDataSetPartitions(partitions, "");
    if (error.empty())
    {
      error = this->CheckFieldsUnique(partitions, label);
    }
    if (error.empty())
    {
      error = this->CheckArrayTypesOf(partitions, label);
    }
    if (error.empty())
    {
      error = this->CheckEmptyBlocksSupported(partitions, label);
    }
    RankFields fields;
    if (error.empty())
    {
      error = this->CollectFields("", partitions, label, fields);
    }

    // (b) One collective call.
    const bool first = this->FileKind == Kind::None;
    std::vector<long long> row{ this->RankIf(!error.empty()) };
    this->AppendTime(row);
    const size_t dataSetColumn = row.size();
    this->AppendDataSetRow(partitions, fields, first, this->NumberOfAgreedFields(""), row);
    const auto agreed = this->Agree(row);
    this->ThrowIfFailed(agreed[0], error);
    CheckTimeAgreed(agreed, 1);
    DataSetPlan plan = ReadDataSetRow(agreed, dataSetColumn, this->AgreedFields(""));
    this->CheckDataSetRanksAgree(plan, partitions, label);

    // (c) Against the first step.
    if (!plan.HasData)
    {
      if (first)
      {
        ThrowFirstStepWithoutData(label);
      }
      this->CheckStepWithoutVariables(label);
    }
    if (first)
    {
      CheckFirstStepShape(plan, label);
    }
    this->CheckDataSetTypes("", plan, label);
    this->CheckArrayTypesAgreed("", plan, label);
    this->CheckPolyDataKindBlocks(
      plan, first ? plan.Types.Kinds : this->DataSetTargets.at("").Kinds, label);
    if (first)
    {
      this->ShareFirstStepFields(plan, fields, label);
    }
    this->CheckFieldsOnPartitions(plan, label);

    // (d) Define and put. Laying out the blocks is collective but leaves
    // nothing in the file, so it comes before the step is committed.
    if (plan.HasData)
    {
      this->ComputeBlocks(partitions, plan.Types);
    }
    this->CommitStep();
    this->FileKind = Kind::DataSet;
    if (first)
    {
      this->DataSetTargets[""] = plan.Types;
      this->DataSetFields[""] = plan.Fields;
    }
    this->RunPutPhase([&](std::string& putError) {
      Attempt(putError, [&]() {
        if (plan.HasData)
        {
          if (first)
          {
            this->DefineVariables(partitions, plan);
            this->WriteSchema(partitions, plan);
          }
          this->WriteCoordinates(partitions);
          this->WriteCells(partitions);
          this->WriteFields(partitions, plan);
        }
        this->PutTime();
        this->Engine.PerformPuts();
      });
    });
  }

  // --- Cell grids ---

  /// What the first step fixed for a cell-grid target: the structure the
  /// ranks agreed on (rule 7), and the cell types that each of this rank's
  /// partitions with data had cells of then, in order (rule 8).
  struct CellGridTarget
  {
    CellGridStructure Structure;
    std::vector<std::set<std::string>> PartitionCellTypes;
  };

  /// The partitions of one cell-grid write that have data, the union of
  /// their structures, and the partition each part of it came from first.
  struct CellGridPartitions
  {
    std::vector<CellGridPartitionArrays> Written;
    CellGridStructure Structure;
    CellGridOrigins Origins;
  };

  /// Collect the partitions that have data and merge their structures,
  /// which must agree where they overlap. This is local to the rank, so it
  /// returns the error message instead of throwing; the caller fails on
  /// every rank together.
  std::string PrepareCellGridPartitions(const std::vector<CellGridPartitionInfo>& partitions,
                                        const std::string& label,
                                        CellGridPartitions& out) const
  {
    auto keep = [this](const std::string& name) { return this->ShouldWriteField(name); };
    for (size_t i = 0; i < partitions.size(); ++i)
    {
      if (!HasData(partitions[i]))
      {
        continue;
      }
      CellGridStructure structure;
      CellGridPartitionArrays arrays;
      arrays.Index = i;
      try
      {
        BuildCellGridStructure(partitions[i], keep, structure, arrays);
      }
      catch (const std::exception& e)
      {
        return label + ", partition " + std::to_string(i) + ": " + e.what();
      }
      const auto diff = DescribeCellGridDifference(out.Structure, structure, false);
      if (!diff.What.empty())
      {
        const size_t origin = out.Origins.at(diff.Key);
        // Say so when the cell type that differs has no cells in one of the
        // two partitions: it is then usually registered half-defined.
        std::string hint;
        if (diff.Key.compare(0, 5, "type:") == 0)
        {
          const std::string cellType = diff.Key.substr(5);
          auto first =
            std::find_if(out.Written.begin(),
                         out.Written.end(),
                         [origin](const CellGridPartitionArrays& w) { return w.Index == origin; });
          for (const auto* part : { first != out.Written.end() ? &*first : nullptr, &arrays })
          {
            if (part && part->CellTypesWithCells.count(cellType) == 0)
            {
              hint = " Partition " + std::to_string(part->Index) + " registers cell type '" +
                cellType + "' without cells.";
              break;
            }
          }
        }
        return label + ": partitions " + std::to_string(origin) + " and " + std::to_string(i) +
          " differ: " + diff.What + "." + hint + " " + kCellGridPartitionsRule;
      }
      AddCellGridStructure(out.Structure, out.Origins, structure, i);
      out.Written.push_back(std::move(arrays));
    }
    return {};
  }

  /// Rule 7 for a cell grid after its first step: the partitions of this
  /// rank may lack cell types of the structure \c fixed then, but not add
  /// to it or change it, since the attributes and variables are defined
  /// once. Local to the rank; returns the error.
  static std::string CheckCellGridAgainstFirstStep(const CellGridStructure& fixed,
                                                   const CellGridPartitions& local,
                                                   const std::string& label)
  {
    if (local.Written.empty())
    {
      return {};
    }
    const auto diff = DescribeCellGridDifference(fixed, local.Structure, true);
    if (diff.What.empty())
    {
      return {};
    }
    auto origin = local.Origins.find(diff.Key);
    return label + " differs from the first step written: " + diff.What +
      (origin != local.Origins.end() ? " (partition " + std::to_string(origin->second) + ")"
                                     : std::string()) +
      ". The structure cannot change between steps; a later step may leave out cell types, but "
      "not add or change anything.";
  }

  /// Every partition written puts a block of every variable of
  /// \c structure, an empty one of each variable it has no data for (those
  /// of a cell type it has no cells of), which only some engines read back
  /// (see EngineReadsEmptyBlocks). Local to the rank; returns the error.
  std::string CheckCellGridEmptyBlocks(const CellGridPartitions& local,
                                       const CellGridStructure& structure,
                                       const std::string& label) const
  {
    if (this->EngineReadsEmptyBlocks())
    {
      return {};
    }
    auto isRole = [](const std::string& field) {
      return field != "function_space" && field != "basis" && field != "dof_sharing";
    };
    for (const auto& part : local.Written)
    {
      for (const auto& variable : structure.Variables)
      {
        const std::string& name = variable.first;
        if (part.Arrays.count(name) > 0)
        {
          continue;
        }
        // Name the cell type the variable belongs to, when the partition
        // has no cells of it.
        std::string missing = "no data for variable '" + name + "'";
        for (const auto& [key, value] : structure.AdiosAttributes)
        {
          if (!key.Attribute.empty() && !key.CellType.empty() && isRole(key.Field) &&
              !value.IsInt && value.String == name &&
              part.CellTypesWithCells.count(key.CellType) == 0)
          {
            missing = "no cells of cell type '" + key.CellType + "'";
            break;
          }
        }
        return label + ", partition " + std::to_string(part.Index) + ": has " + missing +
          ", so it needs an empty block of variable '" + name +
          "'. Only the BP5 and SST engines read empty blocks back, and this file is written "
          "with the " +
          this->Engine.Type() +
          " engine. Use BP5, or give every partition cells of every cell type that any "
          "partition has.";
      }
    }
    return {};
  }

  /// Rule 7 among the ranks, in a cell grid's first step, when the ranks
  /// with data do not all have the same structure: merge those they sent
  /// (\c structures, per rank, serialized; empty for a rank without data)
  /// in rank order into their union, and throw when two ranks differ in
  /// what both have, naming them. Every rank has the same \c structures,
  /// so every rank gets the same union, or throws the same message.
  static CellGridStructure MergeRankStructures(const std::vector<std::string>& structures,
                                               const std::string& label)
  {
    CellGridStructure merged;
    CellGridOrigins origins;
    for (size_t r = 0; r < structures.size(); ++r)
    {
      if (structures[r].empty())
      {
        continue;
      }
      const CellGridStructure structure = CellGridStructure::Deserialize(structures[r]);
      const auto diff = DescribeCellGridDifference(merged, structure, false);
      if (!diff.What.empty())
      {
        throw std::runtime_error(
          label + " differs between MPI rank " + std::to_string(origins.at(diff.Key)) +
          " and rank " + std::to_string(r) + ": " + diff.What + ". " + kCellGridPartitionsRule);
      }
      AddCellGridStructure(merged, origins, structure, r);
    }
    return merged;
  }

  /// Whether the schema marks some attribute of \c structure static.
  bool AnyStatic(const CellGridStructure& structure) const
  {
    return std::any_of(structure.Attributes.begin(),
                       structure.Attributes.end(),
                       [this](const std::pair<std::string, bool>& attr) {
                         return this->StaticCellAttributes.count(attr.first) > 0;
                       });
  }

  /// The row entries by which the ranks agree on the static cell
  /// attributes (see CheckStaticAgreed).
  void AppendStatic(std::vector<long long>& row) const
  {
    AppendValue(row, true, this->StaticHash());
  }

  /// A hash of the names given to SetStaticCellAttributes.
  long long StaticHash() const
  {
    std::string names;
    for (const auto& name : this->StaticCellAttributes)
    {
      AppendToken(names, name);
    }
    return HashValue(names);
  }

  /// Every rank writes the schema, which marks the static attributes, and
  /// which rank's the file keeps depends on the engine; rule 8 is checked
  /// by each rank with them too. So the ranks must give the same names to
  /// SetStaticCellAttributes. \c column is where AppendStatic put its
  /// entries. Identical on every rank; naming the ranks takes one more
  /// collective call, for a write that is refused.
  void CheckStaticAgreed(const std::vector<long long>& agreed, size_t column) const
  {
    if (SameValue(agreed, column))
    {
      return;
    }
    long long first = 0;
    long long other = 0;
    const int rank = this->FirstRankThatDiffers(this->StaticHash(), first, other);
    throw std::runtime_error(
      "FidesWriter: SetStaticCellAttributes() was given different attribute names on MPI rank "
      "0 and rank " +
      std::to_string(rank) +
      ". The schema, which marks the static attributes, is written by every rank, so every "
      "rank must give the same names.");
  }

  /// The cell types that each partition written has cells of, in order.
  static std::vector<std::set<std::string>> PartitionCellTypesOf(const CellGridPartitions& local)
  {
    std::vector<std::set<std::string>> cellTypes;
    cellTypes.reserve(local.Written.size());
    for (const auto& part : local.Written)
    {
      cellTypes.push_back(part.CellTypesWithCells);
    }
    return cellTypes;
  }

  /// Rule 8: static attributes are read once and reused for every later
  /// step, by block index and cell type, which only holds while every rank
  /// keeps the partitions it had in the first step, each with cells of the
  /// cell types it had cells of then: check that this rank has as many
  /// partitions (\c local) as then in \c target, with the same cell types.
  /// A total over the ranks would miss partitions that move from one rank to
  /// another. A partition that gained a cell type would read back without
  /// its cells (the static blocks of that cell type are empty), and one that
  /// lost a cell type with static arrays for cells it no longer has. This
  /// covers a step without data on any rank: a cell grid with a static
  /// attribute cannot be empty in a later step, since the reader would read
  /// the static arrays anyway. Local to the rank; returns the error.
  std::string CheckStaticPartitions(const CellGridTarget& target,
                                    const CellGridPartitions& local,
                                    const std::string& label) const
  {
    if (!this->AnyStatic(target.Structure))
    {
      return {};
    }
    const size_t count = local.Written.size();
    if (count != target.PartitionCellTypes.size())
    {
      return label +
        " has static cell attributes, so its partitions cannot change or disappear between "
        "steps, but this MPI rank has " +
        std::to_string(count) + " partitions in this step and had " +
        std::to_string(target.PartitionCellTypes.size()) +
        " in the first. The reader reuses static attributes from the first step.";
    }
    auto list = [](const std::set<std::string>& names) {
      std::string out;
      for (const auto& name : names)
      {
        out += (out.empty() ? "" : ", ") + name;
      }
      return "[" + out + "]";
    };
    for (size_t i = 0; i < count; ++i)
    {
      const auto& now = local.Written[i].CellTypesWithCells;
      const auto& then = target.PartitionCellTypes[i];
      if (now != then)
      {
        return label +
          " has static cell attributes, so each of its partitions must keep the cell types it "
          "had cells of in the first step, but partition " +
          std::to_string(local.Written[i].Index) + " has cells of " + list(now) +
          " in this step and had cells of " + list(then) +
          " in the first. The reader reuses static attributes from the first step, for each "
          "partition and cell type.";
      }
    }
    return {};
  }

  /// The variable "time" holds the step's time (SetCurrentTime), so no
  /// variable of the target may have that name in a step with a time.
  /// \c hasTimeVariable is agreed among the ranks. The variables of a cell
  /// grid are named after its arrays (see CellGridVariableName), so an array
  /// "time" without a group would be that variable.
  void CheckTimeName(bool hasTimeVariable, const std::string& what) const
  {
    if (!this->TimeSet || !hasTimeVariable)
    {
      return;
    }
    throw std::runtime_error(what +
                             " named 'time', the variable the writer puts the step's time "
                             "in (SetCurrentTime). Rename it, or do not set a time.");
  }

  void DoWriteCellGrid(const std::vector<CellGridPartitionInfo>& partitions)
  {
    const std::string label = "Cell grid";
    this->CheckWriteKind(Kind::CellGrid);
    const bool first = this->FileKind == Kind::None;

    // (a) Local: drop partitions without data, build and merge the
    // structures of the rest, after the first step compare the result with
    // the structure the first step fixed (rule 7), and check that the
    // engine reads back the empty blocks the partitions need (those other
    // ranks make them need in the first step are checked below).
    CellGridPartitions local;
    std::string error = this->PrepareCellGridPartitions(partitions, label, local);
    const CellGridTarget* fixed = first ? nullptr : &this->CellGridTargets.at("");
    if (error.empty() && fixed)
    {
      error = CheckCellGridAgainstFirstStep(fixed->Structure, local, label);
    }
    if (error.empty())
    {
      error =
        this->CheckCellGridEmptyBlocks(local, fixed ? fixed->Structure : local.Structure, label);
    }

    if (error.empty() && fixed)
    {
      // Also on a step without data on this rank (a count of 0).
      error = this->CheckStaticPartitions(*fixed, local, label);
    }

    // (b) One collective call: failures, the time, the static attributes,
    // who has data, and in the first step whether the ranks with data have
    // the same structure. The static attributes are checked before the
    // failures, since a rank's rule 8 check (above) depends on them.
    std::vector<long long> row{ this->RankIf(!error.empty()),
                                this->RankIf(!local.Written.empty()) };
    this->AppendTime(row);
    this->AppendStatic(row);
    const bool sendsHash = first && !local.Written.empty();
    AppendValue(row, sendsHash, sendsHash ? HashValue(local.Structure.Serialize()) : 0);
    const auto agreedRow = this->Agree(row);
    this->CheckStaticAgreed(agreedRow, 4);
    this->ThrowIfFailed(agreedRow[0], error);
    CheckTimeAgreed(agreedRow, 2);
    const int root = LowestRank(agreedRow[1]);

    // (c) Against the first step.
    if (root < 0)
    {
      if (first)
      {
        ThrowFirstStepWithoutData(label);
      }
      this->CheckStepWithoutVariables(label);
    }
    else if (first)
    {
      CellGridStructure agreed;
      if (SameValue(agreedRow, 6))
      {
        // The ranks with data have one structure, which the lowest of them
        // gives to those without: a broadcast (two MPI calls: the size,
        // then the text), in the first step only.
        std::string message = this->Rank == root ? local.Structure.Serialize() : std::string();
        this->BroadcastString(message, root);
        agreed = CellGridStructure::Deserialize(message);
      }
      else
      {
        // The structures differ (ranks lack cell types that others have,
        // or disagree): every rank sends its own, and all merge them into
        // the same union, or throw the same message. Only a rank itself
        // sees whether its partitions then need empty blocks that the
        // engine cannot read back, so the ranks agree on that too.
        const auto structures =
          this->GatherStrings(local.Written.empty() ? std::string() : local.Structure.Serialize());
        agreed = MergeRankStructures(structures, label);
        if (!this->EngineReadsEmptyBlocks())
        {
          this->ThrowIfAnyRankFailed(this->CheckCellGridEmptyBlocks(local, agreed, label));
        }
      }
      local.Structure = std::move(agreed);
    }
    this->CheckTimeName((fixed ? fixed->Structure : local.Structure).Variables.count("time") > 0,
                        label + " has an array");

    // (d) Define and put.
    this->CommitStep();
    this->FileKind = Kind::CellGrid;
    if (first)
    {
      this->CellGridTargets[""] =
        CellGridTarget{ std::move(local.Structure), PartitionCellTypesOf(local) };
    }
    const CellGridStructure& agreed = this->CellGridTargets.at("").Structure;
    this->RunPutPhase([&](std::string& putError) {
      Attempt(putError, [&]() {
        if (first)
        {
          this->IO.DefineAttribute<std::string>(
            "fides/schema",
            GenerateCellGridSchemaJSON(agreed, this->StaticCellAttributes, this->SchemaHasTime()));
          this->IO.DefineAttribute<std::string>("Fides_Data_Model", "cell_grid");
          this->DefineCellGridAttributes(agreed.CellTypes, agreed.AdiosAttributes);
          this->DefineCellGridVariables(agreed);
        }
        this->PutCellGridVariables(local, agreed);
        this->PutTime();
        this->Engine.PerformPuts();
      });
    });
  }

  /// Define the file-scope ADIOS2 attributes of a cell-grid layout. Every
  /// rank defines them, from the agreed structure, so they do not depend
  /// on which ranks have data.
  void DefineCellGridAttributes(
    const std::vector<std::pair<std::string, std::string>>& cellTypes,
    const std::map<CellGridAttributeKey, CellGridAttributeValue>& attributes)
  {
    std::vector<std::string> cellTypeNames;
    cellTypeNames.reserve(cellTypes.size());
    for (const auto& ct : cellTypes)
    {
      cellTypeNames.push_back(ct.first);
    }
    if (!cellTypeNames.empty())
    {
      this->IO.DefineAttribute<std::string>(
        "cell_types", cellTypeNames.data(), cellTypeNames.size());
    }
    for (const auto& [key, value] : attributes)
    {
      if (value.IsInt)
      {
        this->IO.DefineAttribute<std::int32_t>(key.AdiosName(), value.Int);
      }
      else
      {
        this->IO.DefineAttribute<std::string>(key.AdiosName(), value.String);
      }
    }
  }

  /// Define one ADIOS2 local variable per variable of the structure, with
  /// the agreed element type, under the current item prefix. Each variable
  /// is local (no global shape) so per-partition Puts each create a new
  /// block, which is what CellGridModel iterates via BlocksInfo on the read
  /// side. Every rank defines all of them, so a rank without data in the
  /// first step can still write in a later one.
  void DefineCellGridVariables(const CellGridStructure& structure)
  {
    for (const auto& [name, type] : structure.Variables)
    {
      DefineLocalVariable(this->IO, this->PrefixedName(name), type.Type);
    }
  }

  /// Put one ADIOS2 block of every variable of \c structure per partition,
  /// under the current item prefix. Variable count is set per-Put via
  /// SetSelection so partitions with different per-block sizes still
  /// produce one block each, and a variable the partition has no data for
  /// (one of a cell type it has no cells of) gets an empty block, so that
  /// the reader can pair the blocks of every variable with partitions by
  /// position. A variable shared by several roles (e.g. the shape and
  /// every scalar sharing "vtkDGHex/conn") is put once per partition.
  void PutCellGridVariables(const CellGridPartitions& partitions,
                            const CellGridStructure& structure)
  {
    for (const auto& part : partitions.Written)
    {
      for (const auto& [name, type] : structure.Variables)
      {
        auto it = part.Arrays.find(name);
        const RawArray data =
          it != part.Arrays.end() ? *it->second : RawArray(nullptr, 0, type.Components, type.Type);
        PutLocalRawArray(this->IO, this->Engine, this->PrefixedName(name), data);
      }
    }
  }

  /// Whether the schema names a step-time variable: a written step had a
  /// time, or the write being planned has one. A time set in a step that
  /// is then refused or left without a write does not count (see
  /// CommitStep, AbandonStep and EndStep), so that such a step leaves
  /// nothing behind.
  bool SchemaHasTime() const { return this->TimeEverSet || this->TimeSet; }

  void PutTime()
  {
    if (this->TimeSet)
    {
      auto timeVar = this->IO.InquireVariable<double>("time");
      if (!timeVar)
      {
        timeVar = this->IO.DefineVariable<double>("time");
      }
      this->Engine.Put(timeVar, this->CurrentTime);
      this->TimeSet = false;
    }
  }


  // --- Collections ---

  /// The entries of a collection item's cell grids in the row of Agree,
  /// after those of its data sets (see DataSetColumn), whose RankIf entry
  /// kHasData gives the lowest rank with data-set partitions for the item.
  enum CellGridItemColumn : size_t
  {
    kHasCellGrids = 0,     // RankIf: has cell-grid partitions with data
    kStructureHash = 1,    // AppendValue: hash of their structure
    kCellGridItemWidth = 3 // the number of entries
  };

  /// This rank's row entries for the cell grids of a collection item (see
  /// CellGridItemColumn).
  void AppendCellGridItemRow(const CellGridPartitions& cellGrids, std::vector<long long>& row) const
  {
    const bool has = !cellGrids.Written.empty();
    row.push_back(this->RankIf(has));
    AppendValue(row, has, has ? HashValue(cellGrids.Structure.Serialize()) : 0);
  }

  /// The file-scope ADIOS2 attributes of the cell-grid items of a
  /// collection: the union of their cell types, in item order, and their
  /// attributes.
  struct MergedCellGridAttributes
  {
    std::vector<std::pair<std::string, std::string>> CellTypes;
    std::map<CellGridAttributeKey, CellGridAttributeValue> Attributes;
  };

  /// Merge the agreed structures of the cell-grid items of a collection
  /// (\c names and \c structures, in item order) into the attributes the
  /// file defines once. The attributes are not prefixed by the item name
  /// (only the variables are), and the reader reads them as they are, for
  /// every item that has the cell attribute and cell type they name. So a
  /// key must have one value across items, and no item may see a key that
  /// another item defines for a cell attribute and cell type the first item
  /// also has: the reader would take it for its own. Deterministic, from
  /// what every rank has, so every rank throws or none does.
  static MergedCellGridAttributes MergeCellGridItems(
    const std::vector<std::string>& names,
    const std::vector<const CellGridStructure*>& structures)
  {
    MergedCellGridAttributes merged;
    std::map<CellGridAttributeKey, std::string> owner;
    for (size_t i = 0; i < names.size(); ++i)
    {
      const std::string& name = names[i];
      for (const auto& ct : structures[i]->CellTypes)
      {
        auto same = [&](const std::pair<std::string, std::string>& c) {
          return c.first == ct.first;
        };
        if (std::find_if(merged.CellTypes.begin(), merged.CellTypes.end(), same) ==
            merged.CellTypes.end())
        {
          merged.CellTypes.push_back(ct);
        }
      }
      for (const auto& [key, value] : structures[i]->AdiosAttributes)
      {
        auto it = merged.Attributes.find(key);
        if (it == merged.Attributes.end())
        {
          merged.Attributes[key] = value;
          owner[key] = name;
        }
        else if (!(it->second == value))
        {
          throw std::runtime_error(
            "WriteCollection: cell-grid items '" + owner[key] + "' and '" + name +
            "' cannot share a file: '" + key.AdiosName() + "' is " + it->second.ToString() +
            " in '" + owner[key] + "' but " + value.ToString() + " in '" + name +
            "'. Cell-grid items share their (unprefixed) ADIOS2 attributes, so items with the "
            "same cell attribute on the same cell type must define it identically; rename the "
            "cell attribute in one of them, or make the definitions match.");
        }
      }
    }

    for (size_t i = 0; i < names.size(); ++i)
    {
      const std::string& name = names[i];
      const CellGridStructure& structure = *structures[i];
      std::set<std::string> itemCellTypes;
      std::set<std::string> itemAttributes;
      for (const auto& ct : structure.CellTypes)
      {
        itemCellTypes.insert(ct.first);
      }
      for (const auto& attr : structure.Attributes)
      {
        itemAttributes.insert(attr.first);
      }
      for (const auto& entry : merged.Attributes)
      {
        const CellGridAttributeKey& key = entry.first;
        const bool readByItem = key.Attribute.empty() ? itemCellTypes.count(key.CellType) > 0
                                                      : itemAttributes.count(key.Attribute) > 0 &&
            (key.CellType.empty() || itemCellTypes.count(key.CellType) > 0);
        if (readByItem && structure.AdiosAttributes.count(key) == 0)
        {
          throw std::runtime_error(
            "WriteCollection: cell-grid items '" + owner[key] + "' and '" + name +
            "' cannot share a file: '" + key.AdiosName() + "' (from '" + owner[key] +
            "') would be read as part of '" + name +
            "', which does not define it. Cell-grid items share their (unprefixed) ADIOS2 "
            "attributes, so items with the same cell attribute on the same cell type must "
            "define it identically; rename the cell attribute in one of them, or make the "
            "definitions match.");
        }
      }
    }
    return merged;
  }

  /// The kind the schema gives a collection item (rule 5): DataSet or
  /// CellGrid, or None when the item is not in the schema (rule 2).
  Kind SchemaItemKind(const std::string& name) const
  {
    if (this->DataSetTargets.count(name) > 0)
    {
      return Kind::DataSet;
    }
    if (this->CellGridTargets.count(name) > 0)
    {
      return Kind::CellGrid;
    }
    return Kind::None;
  }

  void DoWriteCollection(const std::vector<CollectionItem>& items, const AssemblyNode* assembly)
  {
    this->CheckWriteKind(Kind::Collection);
    const bool first = this->FileKind == Kind::None;

    // (a) Local: duplicate names, and each item's partitions with data.
    // Each item's name becomes its ADIOS variable group prefix; duplicates
    // would silently overwrite the first item's variables.
    std::string error;
    {
      std::set<std::string> seenNames;
      for (const auto& item : items)
      {
        if (!seenNames.insert(item.Name).second)
        {
          error = "WriteCollection: duplicate item name '" + item.Name +
            "'. Each item in a collection must have a unique name.";
          break;
        }
        // The name is the item's variable group prefix and its datasets[]
        // name, which the reader requires to be non-empty.
        if (item.Name.empty())
        {
          error = "WriteCollection: an item has an empty name. Each item in a collection must "
                  "have a name.";
          break;
        }
        // The item's variables are "<item>/<variable>", where a variable
        // may have a '/' itself ("points/<field>", or a field name with a
        // '/'): with a '/' in item names, two items could put one variable,
        // such as an item "a" with a point field "dims" and an item
        // "a/points" with uniform coordinates ("a/points/dims").
        if (item.Name.find('/') != std::string::npos)
        {
          error = "WriteCollection: item name '" + item.Name +
            "' has a '/'. The variables of an item are named '<item>/<variable>', so a '/' in "
            "item names could make two items write one variable. Rename the item.";
          break;
        }
      }
    }
    // An item holds data sets or cell grids. Its cell grids are checked as
    // those of DoWriteCellGrid are: one structure for all its partitions,
    // and, after the first step, the structure the first step fixed for the
    // item (rule 7) and this rank's partition count (rule 8).
    std::vector<std::vector<PartitionInfo>> partitions(items.size());
    std::vector<RankFields> fields(items.size());
    std::vector<CellGridPartitions> cellGrids(items.size());
    for (size_t i = 0; i < items.size(); ++i)
    {
      const std::string label = "Collection item '" + items[i].Name + "'";
      partitions[i] = WithData(items[i].Partitions);
      if (error.empty() && !items[i].Partitions.empty() && !items[i].CellGrids.empty())
      {
        error = label +
          " holds both data-set partitions and cell-grid partitions. An item must hold one "
          "kind; put the data sets and the cell grids in separate items.";
      }
      if (error.empty())
      {
        error = CheckDataSetPartitions(partitions[i], items[i].Name);
      }
      if (error.empty())
      {
        error = this->CheckFieldsUnique(partitions[i], label);
      }
      if (error.empty())
      {
        error = this->CheckArrayTypesOf(partitions[i], label);
      }
      if (error.empty())
      {
        error = this->CheckEmptyBlocksSupported(partitions[i], label);
      }
      // An item that is not in the schema after the first step has no
      // fields; with data, it is refused below (rule 2).
      if (error.empty() && (first || this->DataSetTargets.count(items[i].Name) > 0))
      {
        error = this->CollectFields(items[i].Name, partitions[i], label, fields[i]);
      }
      if (error.empty())
      {
        error = this->PrepareCellGridPartitions(items[i].CellGrids, label, cellGrids[i]);
      }
      auto fixed = this->CellGridTargets.find(items[i].Name);
      if (error.empty() && fixed != this->CellGridTargets.end())
      {
        error = CheckCellGridAgainstFirstStep(fixed->second.Structure, cellGrids[i], label);
      }
      if (error.empty())
      {
        error = this->CheckCellGridEmptyBlocks(
          cellGrids[i],
          fixed != this->CellGridTargets.end() ? fixed->second.Structure : cellGrids[i].Structure,
          label);
      }
      // Also without data on this rank (a count of 0). A rank with data
      // sets for a cell-grid item is refused below, as an item that changes
      // kind (rule 5), which says more.
      if (error.empty() && fixed != this->CellGridTargets.end() && partitions[i].empty())
      {
        error = this->CheckStaticPartitions(fixed->second, cellGrids[i], label);
      }
    }

    // (b) Two collective calls. The first agrees on failures, on the time,
    // on the assembly, on the static attributes when some rank has a
    // cell-grid item, and on the item names and order: VTK's PDC contract is
    // that the names and order are the same on all ranks, but VTK does not
    // enforce it, and the per-item entries of the second call (has data,
    // types) only line up when they are. Disagreement on names or order
    // would otherwise be silent corruption: each rank would put under a
    // different variable prefix.
    std::string names;
    for (const auto& item : items)
    {
      names += item.Name;
      names += '\0'; // separator makes the hash sensitive to order
    }
    // The schema, with the assembly, is one attribute that every rank
    // defines, and which rank's the file keeps depends on the engine, so
    // the ranks must pass the same assembly (or none) in the first step,
    // the only one that writes it: they compare a hash of it, 0 for none.
    // (The items left out of the schema, whose references the assembly
    // loses below, are the same on every rank.)
    long long assemblyHash = 0;
    if (first && assembly)
    {
      rapidjson::Document tree;
      tree.SetObject();
      AppendAssemblyJSON(*assembly, tree.GetAllocator(), tree);
      assemblyHash = HashValue(ToJSON(tree)) + 1;
    }
    // The static attributes matter to cell-grid items only (rule 8 above,
    // and the schema), so the ranks compare them when some rank has a
    // cell-grid item, which a rank without data for the item may not know:
    // every rank sends its names, and whether it knows of one.
    bool hasCellGrids = !this->CellGridTargets.empty();
    for (const auto& item : items)
    {
      hasCellGrids = hasCellGrids || !item.CellGrids.empty();
    }
    std::vector<long long> header{ this->RankIf(!error.empty()) };
    this->AppendTime(header);
    AppendValue(header, true, static_cast<long long>(items.size()));
    AppendValue(header, true, HashValue(names));
    AppendValue(header, true, assemblyHash);
    header.push_back(this->RankIf(hasCellGrids));
    this->AppendStatic(header);
    const auto agreedHeader = this->Agree(header);
    // Before the failures, since a rank's rule 8 check (above) depends on
    // the static attributes.
    if (LowestRank(agreedHeader[9]) >= 0)
    {
      this->CheckStaticAgreed(agreedHeader, 10);
    }
    this->ThrowIfFailed(agreedHeader[0], error);
    CheckTimeAgreed(agreedHeader, 1);
    if (!SameValue(agreedHeader, 3))
    {
      throw std::runtime_error(
        "WriteCollection: item count differs across ranks (from " +
        std::to_string(-agreedHeader[4]) + " to " + std::to_string(agreedHeader[3]) +
        "). vtkPartitionedDataSetCollection structure must be identical on all ranks.");
    }
    if (!SameValue(agreedHeader, 5))
    {
      throw std::runtime_error(
        "WriteCollection: item names or order differ across ranks. "
        "vtkPartitionedDataSetCollection items must be identically named and "
        "ordered on all ranks.");
    }
    // Thrown below, after the errors of the ranks' own assemblies, which
    // say more.
    const bool assemblyDiffers = !SameValue(agreedHeader, 7);
    // Per item, the entries of its data sets, then those of its cell grids.
    std::vector<long long> row;
    std::vector<size_t> columns(items.size(), 0);
    std::vector<size_t> cellGridColumns(items.size(), 0);
    for (size_t i = 0; i < items.size(); ++i)
    {
      columns[i] = row.size();
      this->AppendDataSetRow(
        partitions[i], fields[i], first, this->NumberOfAgreedFields(items[i].Name), row);
      cellGridColumns[i] = row.size();
      this->AppendCellGridItemRow(cellGrids[i], row);
    }
    const auto agreed = this->Agree(row);
    std::vector<DataSetPlan> plans(items.size());
    // Per item: its kind (None when no rank has data for it), the lowest
    // rank with data for it, and, for a cell-grid item, whether the ranks
    // with data have different structures.
    std::vector<Kind> kinds(items.size(), Kind::None);
    std::vector<int> roots(items.size(), -1);
    std::vector<bool> structuresDiffer(items.size(), false);
    bool anyData = false;
    for (size_t i = 0; i < items.size(); ++i)
    {
      const std::string label = "Collection item '" + items[i].Name + "'";
      plans[i] = ReadDataSetRow(agreed, columns[i], this->AgreedFields(items[i].Name));
      const int cellGridRoot = LowestRank(agreed[cellGridColumns[i] + kHasCellGrids]);
      // A rank holds one kind for an item (checked in (a)), so the ranks
      // with data hold different kinds when both kinds have a lowest rank.
      if (plans[i].HasData && cellGridRoot >= 0)
      {
        throw std::runtime_error(
          label + " holds data-set partitions on MPI rank " + std::to_string(plans[i].Root) +
          " and cell-grid partitions on rank " + std::to_string(cellGridRoot) +
          ". The two are written differently, so an item must hold one kind on all ranks.");
      }
      if (plans[i].HasData)
      {
        kinds[i] = Kind::DataSet;
        roots[i] = plans[i].Root;
      }
      else if (cellGridRoot >= 0)
      {
        kinds[i] = Kind::CellGrid;
        roots[i] = cellGridRoot;
        structuresDiffer[i] = !SameValue(agreed, cellGridColumns[i] + kStructureHash);
      }
      this->CheckDataSetRanksAgree(plans[i], partitions[i], label);
      anyData = anyData || kinds[i] != Kind::None;
    }

    // (c) Against the first step.
    std::vector<std::string> itemNames;
    itemNames.reserve(items.size());
    for (const auto& item : items)
    {
      itemNames.push_back(item.Name);
    }
    if (first)
    {
      if (!anyData)
      {
        ThrowFirstStepWithoutData("The collection (no item)");
      }
      for (size_t i = 0; i < items.size(); ++i)
      {
        const std::string label = "Collection item '" + items[i].Name + "'";
        CheckFirstStepShape(plans[i], label);
        this->CheckArrayTypesAgreed(items[i].Name, plans[i], label);
        this->CheckPolyDataKindBlocks(plans[i], plans[i].Types.Kinds, label);
      }
    }
    else
    {
      // Rule 6: the schema lists the items of the first step, in order.
      if (itemNames != this->CollectionItemNames)
      {
        auto list = [](const std::vector<std::string>& v) {
          std::string out;
          for (const auto& n : v)
          {
            out += (out.empty() ? "'" : ", '") + n + "'";
          }
          return "[" + out + "]";
        };
        throw std::runtime_error("WriteCollection: the items " + list(itemNames) +
                                 " differ from the items of the first step written " +
                                 list(this->CollectionItemNames) +
                                 ". The schema is written once, so the item names and their "
                                 "order cannot change between steps.");
      }
      for (size_t i = 0; i < items.size(); ++i)
      {
        const std::string label = "Collection item '" + items[i].Name + "'";
        const Kind schemaKind = this->SchemaItemKind(items[i].Name);
        // Rule 5: the schema names each item a data set or a cell grid.
        if (kinds[i] != Kind::None && schemaKind != Kind::None && kinds[i] != schemaKind)
        {
          throw std::runtime_error(label + " holds " + KindName(kinds[i]) +
                                   " in this step but held " + KindName(schemaKind) +
                                   " in the first step written. The collection schema is written "
                                   "once and names each item a data set or a cell grid, so an "
                                   "item cannot change kind between steps.");
        }
        // Rule 2: an item without data in the first step is not in the
        // schema, so data it gets later would never be read.
        if (kinds[i] != Kind::None && schemaKind == Kind::None)
        {
          throw std::runtime_error(label +
                                   " has data, but had none in the first step written. The "
                                   "collection schema is written once and lists only the items "
                                   "with data in the first step, so this item must stay empty.");
        }
        this->CheckDataSetTypes(items[i].Name, plans[i], label);
        this->CheckArrayTypesAgreed(items[i].Name, plans[i], label);
        if (plans[i].HasData)
        {
          this->CheckPolyDataKindBlocks(
            plans[i], this->DataSetTargets.at(items[i].Name).Kinds, label);
          this->CheckFieldsOnPartitions(plans[i], label);
        }
      }
      if (!anyData)
      {
        this->CheckStepWithoutVariables("The collection (no item)");
      }
    }

    // The schema's datasets[] entries: an item's body comes from the lowest
    // rank with data for it, a data-set item's as JSON, a cell-grid item's
    // as its structure, which every rank needs to define the item's
    // attributes and variables. Two more collective calls, in the first
    // step, which also give every rank each data-set item's fields (see
    // ShareFirstStepFields): the lowest rank with data for the item sends
    // its fields, and when the ranks' fields differ, every rank does. Every
    // rank also sends its structure of a cell-grid item whose structures
    // differ among the ranks, to name the ranks that differ.
    std::vector<CollectionSchemaEntry> entries;
    fides::AssemblyNode prunedAssembly;
    std::vector<CellGridStructure> cellGridStructures(items.size());
    MergedCellGridAttributes merged;
    if (first)
    {
      std::set<std::string> leftOut;
      for (size_t i = 0; i < items.size(); ++i)
      {
        if (roots[i] < 0)
        {
          leftOut.insert(items[i].Name); // rule 2: left out of the schema
        }
      }
      // Building a body can fail on its rank alone. The error goes first in
      // what the rank sends, so that the ranks agree on it in the same
      // collective call, before anything is written, instead of leaving the
      // others waiting in it.
      std::string bodies;
      std::string bodyError;
      try
      {
        for (size_t i = 0; i < items.size(); ++i)
        {
          if (kinds[i] == Kind::CellGrid)
          {
            // A rank without cell grids for the item sends an empty token.
            if (roots[i] == this->Rank || structuresDiffer[i])
            {
              AppendToken(bodies,
                          cellGrids[i].Written.empty() ? std::string()
                                                       : cellGrids[i].Structure.Serialize());
            }
            continue;
          }
          if (roots[i] == this->Rank)
          {
            rapidjson::Document body;
            body.SetObject();
            // The fields are added to the body once they are agreed on.
            FillDataSetBody(SchemaPartition(partitions[i].front(), plans[i].Types),
                            nullptr,
                            this->SchemaHasTime(),
                            body.GetAllocator(),
                            body,
                            &plans[i].Types.Kinds);
            AppendToken(bodies, ToJSON(body));
          }
          if (roots[i] >= 0 && (roots[i] == this->Rank || plans[i].FieldsDiffer))
          {
            AppendToken(bodies, fields[i].Serialize());
          }
        }
      }
      catch (const std::exception& e)
      {
        bodyError =
          std::string("WriteCollection: cannot describe an item in the schema: ") + e.what();
        bodies.clear();
      }
      // The reader refuses an assembly that references an item missing
      // from the schema, so the references to the items left out go; what
      // is left must pass the reader's checks, which this rank makes on its
      // own assembly, with the same agreement as the bodies.
      std::set<std::string> dropped;
      if (assembly)
      {
        prunedAssembly = PruneAssembly(*assembly, leftOut, dropped);
        assembly = &prunedAssembly;
        if (bodyError.empty())
        {
          std::set<std::string> declared;
          for (size_t i = 0; i < items.size(); ++i)
          {
            if (roots[i] >= 0)
            {
              declared.insert(items[i].Name);
            }
          }
          bodyError = CheckAssembly(*assembly, declared);
        }
      }
      std::string mine;
      AppendToken(mine, bodyError);
      mine += bodies;
      const auto gathered = this->GatherStrings(mine);
      std::vector<size_t> positions(gathered.size(), 0);
      std::vector<std::string> errors;
      errors.reserve(gathered.size());
      for (size_t r = 0; r < gathered.size(); ++r)
      {
        errors.push_back(NextToken(gathered[r], positions[r]));
      }
      this->ThrowGatheredError(errors);
      if (assemblyDiffers)
      {
        // One more collective call, to name the ranks.
        long long rank0 = 0;
        long long other = 0;
        const int rank = this->FirstRankThatDiffers(assemblyHash, rank0, other);
        const auto describe = [](long long hash) {
          return hash == 0 ? std::string("none") : std::string("an assembly");
        };
        throw std::runtime_error("WriteCollection: the assembly differs between MPI rank 0 (" +
                                 describe(rank0) + ") and rank " + std::to_string(rank) + " (" +
                                 describe(other) +
                                 (rank0 != 0 && other != 0 ? ", with other nodes or items" : "") +
                                 "). Every rank must pass the same assembly, or none.");
      }
      // Each rank sent, per item in order: for a data-set item, the body
      // when it is the item's root, then the item's fields when it is its
      // root or they differ; for a cell-grid item, its structure when it is
      // the item's root or the structures differ.
      std::vector<std::string> cellGridNames;
      std::vector<const CellGridStructure*> cellGridItems;
      for (size_t i = 0; i < items.size(); ++i)
      {
        if (roots[i] < 0)
        {
          continue;
        }
        const std::string label = "Collection item '" + items[i].Name + "'";
        const auto root = static_cast<size_t>(roots[i]);
        if (kinds[i] == Kind::CellGrid)
        {
          std::vector<std::string> structures(gathered.size());
          for (size_t r = 0; r < gathered.size(); ++r)
          {
            if (r == root || structuresDiffer[i])
            {
              structures[r] = NextToken(gathered[r], positions[r]);
            }
          }
          // The union of the ranks' structures, which must agree where
          // they overlap (rule 7): that of the root when all are the same.
          cellGridStructures[i] = structuresDiffer[i]
            ? MergeRankStructures(structures, label)
            : CellGridStructure::Deserialize(structures[root]);
          rapidjson::Document body;
          body.SetObject();
          FillCellGridBody(cellGridStructures[i],
                           /*cellTypeFilter=*/true,
                           this->StaticCellAttributes,
                           body.GetAllocator(),
                           body);
          entries.push_back({ items[i].Name, "cell_grid", ToJSON(body), {} });
          cellGridNames.push_back(items[i].Name);
          cellGridItems.push_back(&cellGridStructures[i]);
          continue;
        }
        std::string body;
        std::vector<std::string> itemFields;
        for (size_t r = 0; r < gathered.size(); ++r)
        {
          if (r == root)
          {
            body = NextToken(gathered[r], positions[r]);
          }
          if (r == root || plans[i].FieldsDiffer)
          {
            itemFields.push_back(NextToken(gathered[r], positions[r]));
          }
        }
        this->MergeFirstStepFields(plans[i], fields[i], itemFields, label);
        this->CheckFieldsOnPartitions(plans[i], label);
        entries.push_back({ items[i].Name, "data_set", body, plans[i].Fields });
      }
      // Only a rank itself sees whether its partitions need empty blocks
      // of what other ranks have for an item, which the engine may not read
      // back: one more collective call, with such an engine and structures
      // that differ among the ranks only.
      if (!this->EngineReadsEmptyBlocks() &&
          std::count(structuresDiffer.begin(), structuresDiffer.end(), true) > 0)
      {
        std::string blocksError;
        for (size_t i = 0; i < items.size() && blocksError.empty(); ++i)
        {
          if (structuresDiffer[i])
          {
            blocksError = this->CheckCellGridEmptyBlocks(
              cellGrids[i], cellGridStructures[i], "Collection item '" + items[i].Name + "'");
          }
        }
        this->ThrowIfAnyRankFailed(blocksError);
      }
      // The cell-grid items share the file-scope attributes: check that
      // they can, from the agreed structures, before anything is written.
      merged = MergeCellGridItems(cellGridNames, cellGridItems);
      if (!dropped.empty() && this->Rank == 0)
      {
        std::string list;
        for (const auto& d : dropped)
        {
          list += (list.empty() ? "'" : ", '") + d + "'";
        }
        std::cerr << "FidesWriter: dropped the assembly's references to collection item(s) " << list
                  << ", which have no data in the first step and are left out of the schema."
                  << std::endl;
      }
    }

    // (d) Define and put.
    this->CommitStep();
    this->FileKind = Kind::Collection;
    if (first)
    {
      this->CollectionItemNames = itemNames;
      for (size_t i = 0; i < items.size(); ++i)
      {
        if (kinds[i] == Kind::DataSet)
        {
          this->DataSetTargets[items[i].Name] = plans[i].Types;
          this->DataSetFields[items[i].Name] = plans[i].Fields;
        }
        else if (kinds[i] == Kind::CellGrid)
        {
          this->CellGridTargets[items[i].Name] =
            CellGridTarget{ std::move(cellGridStructures[i]), PartitionCellTypesOf(cellGrids[i]) };
        }
      }
    }
    // Laying out a data-set item's blocks is collective, so every rank does
    // it for every data-set item with data, even after a failure on this
    // rank. Cell-grid items make no collective call here.
    this->RunPutPhase([&](std::string& putError) {
      for (size_t i = 0; i < items.size(); ++i)
      {
        // An item without data on any rank puts nothing, and reads back
        // with no partitions in this step (rule 1).
        if (kinds[i] != Kind::DataSet)
        {
          continue;
        }
        this->ItemPrefix = items[i].Name;
        this->ComputeBlocks(partitions[i], plans[i].Types);
        Attempt(putError, [&]() {
          if (first)
          {
            this->DefineVariables(partitions[i], plans[i]);
          }
          this->WriteCoordinates(partitions[i]);
          this->WriteCells(partitions[i]);
          this->WriteFields(partitions[i], plans[i]);
        });
      }
      // Every rank defines the cell-grid attributes, once, and the
      // variables of every cell-grid item in the schema, from the agreed
      // structures, so that a rank without data now can write later.
      if (first && std::count(kinds.begin(), kinds.end(), Kind::CellGrid) > 0)
      {
        Attempt(putError, [&]() {
          this->DefineCellGridAttributes(merged.CellTypes, merged.Attributes);
          for (size_t i = 0; i < items.size(); ++i)
          {
            if (kinds[i] == Kind::CellGrid)
            {
              this->ItemPrefix = items[i].Name;
              this->DefineCellGridVariables(this->CellGridTargets.at(items[i].Name).Structure);
            }
          }
        });
      }
      for (size_t i = 0; i < items.size(); ++i)
      {
        if (kinds[i] != Kind::CellGrid)
        {
          continue;
        }
        this->ItemPrefix = items[i].Name;
        Attempt(putError, [&]() {
          this->PutCellGridVariables(cellGrids[i],
                                     this->CellGridTargets.at(items[i].Name).Structure);
        });
      }
      this->ItemPrefix.clear();
      Attempt(putError, [&]() {
        if (first)
        {
          this->IO.DefineAttribute<std::string>(
            "fides/schema", GenerateCollectionSchemaJSON(entries, this->SchemaHasTime(), assembly));
          this->IO.DefineAttribute<std::string>("Fides_Data_Model", "collection");
        }
        this->PutTime();
        this->Engine.PerformPuts();
      });
    });
  }

  // --- Step lifecycle ---
  //
  // ADIOS2 cannot drop a step: once the engine's BeginStep has been called,
  // EndStep and Close both commit whatever was put. So BeginStep only opens
  // the step in Fides, and a write opens the engine's step (CommitStep)
  // once its planning phase has passed, before it defines attributes or
  // puts anything. The planning phase changes none of the writer's state,
  // so a write refused there leaves nothing behind, in the file or in the
  // writer: the step is dropped, and the file's steps are those written.

  /// Open the engine's step: from here on, what the write defines and puts
  /// goes into the file. Every rank gets here together, since each check
  /// before it fails on every rank or on none. Attributes are defined only
  /// after this: with BP5 they are marshaled as soon as they are defined.
  ///
  /// The engine's BeginStep can fail on some ranks only, so the ranks agree
  /// on it (one more collective call) before any of them goes on. Nothing
  /// has been put then, but the ranks' engines no longer agree on whether
  /// a step is open, and any collective ADIOS2 call could wait forever
  /// (EndStep, and Close, which ends an open step). The writer therefore
  /// leaves the engine alone from then on: the step is not ended, every
  /// later BeginStep and write throws, and Close and the destructor do not
  /// close the engine (ADIOS2 releases it without a collective call when
  /// the writer is destroyed; the steps written before stay readable).
  void CommitStep()
  {
    // The write passed its checks, so its time becomes part of the file.
    this->TimeEverSet = this->TimeEverSet || this->TimeSet;
    if (this->EngineInStep)
    {
      return;
    }
    std::string error;
    try
    {
      this->Engine.BeginStep();
      this->EngineInStep = true;
    }
    catch (const std::exception& e)
    {
      error = std::string("FidesWriter: the ADIOS2 engine could not begin a step: ") + e.what();
    }
    catch (...)
    {
      error = "FidesWriter: the ADIOS2 engine could not begin a step";
    }
    try
    {
      this->ThrowIfAnyRankFailed(error);
    }
    catch (...)
    {
      this->EngineInStep = false;
      this->EngineFailed = true;
      throw;
    }
  }

  /// Run \c putPhase, the part of a write after CommitStep, then fail on
  /// every rank if it failed on any. The planning phase leaves nothing
  /// here that should fail, so this guards against ADIOS2 errors, which can
  /// fail on one rank only; the ranks must then still end the step
  /// together. \c putPhase gets the error to record into (see Attempt), and
  /// must make its collective calls whether or not something failed before
  /// them.
  ///
  /// The first step defines the schema and the variables. When it fails
  /// here, the file is left without a usable schema and its step cannot be
  /// dropped, so the writer refuses every later step (FirstStepFailed). The
  /// failure is thrown on every rank, so all of them get there.
  template <typename F>
  void RunPutPhase(F&& putPhase)
  {
    std::string error;
    putPhase(error);
    try
    {
      this->ThrowIfAnyRankFailed(error);
    }
    catch (...)
    {
      if (!this->FirstStepWritten)
      {
        this->FirstStepFailed = true;
      }
      throw;
    }
    this->FirstStepWritten = true;
  }

  /// Run \c f unless an earlier part of the put phase failed, and record a
  /// failure in \c error instead of throwing.
  template <typename F>
  static void Attempt(std::string& error, F&& f)
  {
    if (!error.empty())
    {
      return;
    }
    try
    {
      f();
    }
    catch (const std::exception& e)
    {
      error = e.what();
      if (error.empty())
      {
        error = "FidesWriter: write failed";
      }
    }
    catch (...)
    {
      error = "FidesWriter: write failed with an unknown exception";
    }
  }

  /// Run a call that is part of the current step (a write, or a collective
  /// check made for one), and end the step if it throws: the caller cannot
  /// tell what was written, and would otherwise be left inside the step.
  template <typename F>
  auto RunInStep(F&& f) -> decltype(f())
  {
    if (!this->InStep)
    {
      return f();
    }
    try
    {
      return f();
    }
    catch (...)
    {
      this->AbandonStep();
      throw;
    }
  }

  /// End the current step after a failed call. It runs while an exception
  /// is in flight, so it must not throw. Every rank gets here together
  /// (failures are agreed before they are thrown), so the collective
  /// EndStep below cannot leave a rank waiting.
  void AbandonStep() noexcept
  {
    this->ItemPrefix.clear();
    this->TimeSet = false;
    this->InStep = false;
    this->StepAbandoned = true;
    if (this->EngineInStep)
    {
      // What the write of this step put (before a second one was refused,
      // or before it failed itself after CommitStep) cannot be taken back:
      // ADIOS2 has no way to drop a step, and closing the engine commits it
      // too.
      // Ending it now keeps the writer usable.
      this->EngineInStep = false;
      try
      {
        this->Engine.EndStep();
      }
      // An exception is already in flight; this one cannot be reported.
      // NOLINTNEXTLINE(bugprone-empty-catch)
      catch (...)
      {
      }
    }
  }

  // --- Member data ---
  std::string OutputFile;
  std::string OutputMode;
  std::string AdiosConfigFile;
  std::map<std::string, std::string> EngineParams;

#if FIDES_USE_MPI
  MPI_Comm Comm = MPI_COMM_NULL;
#endif
  adios2::ADIOS Adios;
  adios2::IO IO;
  adios2::Engine Engine;
  bool AdiosCreated = false;
  bool EngineOpen = false;
  // --- What the file's first step fixed (see the planning phase) ---
  // The kind of the file: None until a write has passed its checks.
  FidesWriter::WriteKind FileKind = FidesWriter::WriteKind::None;
  // Coordinate and cell types of each data set target: "" for Write, the
  // item name for a collection item in the schema.
  std::map<std::string, DataSetTypes> DataSetTargets;
  // The fields of each data set target, agreed among the partitions and
  // ranks in its first step (see DataSetPlan::Fields).
  std::map<std::string, std::vector<FieldDefinition>> DataSetFields;
  // The items of a collection, in order.
  std::vector<std::string> CollectionItemNames;
  // The structure and this rank's partition count of each cell-grid target
  // in its first step: "" for Write, the item name for a collection item in
  // the schema. A collection item in the schema is in exactly one of
  // DataSetTargets and CellGridTargets, which is the kind the schema gives
  // it (rule 5).
  std::map<std::string, CellGridTarget> CellGridTargets;
  // Cell attributes the schema marks static, in every cell-grid target.
  std::set<std::string> StaticCellAttributes;
  bool CloseCalled = false;
  // A step is open in Fides (BeginStep, not yet ended or abandoned).
  bool InStep = false;
  // The engine's step is open (see CommitStep).
  bool EngineInStep = false;
  // A failed write ended the step; EndStep is then a no-op.
  bool StepAbandoned = false;
  // The put phase of a write succeeded, so the schema is in the file.
  bool FirstStepWritten = false;
  // The first step failed after its checks: nothing more can be written.
  bool FirstStepFailed = false;
  // The engine could not begin a step on some rank (see CommitStep): it is
  // left alone, neither stepped nor closed.
  bool EngineFailed = false;


  // Field filtering
  std::set<std::string> FieldsToWrite;
  bool WriteAll = true;

  // Time support
  double CurrentTime = 0.0;
  bool TimeSet = false;
  bool TimeEverSet = false;

  // MPI info
  int Rank = 0;
  int NumRanks = 1;

  // Global block info
  std::vector<size_t> DataSetsPerRank;
  size_t TotalNumberOfDataSets = 0;
  size_t TotalNumberOfPoints = 0;
  size_t TotalNumberOfCells = 0;
  size_t NumberOfDataSets = 0;
  size_t DataSetOffset = 0;
  size_t DataSetPointsOffset = 0;
  size_t DataSetCellsOffset = 0;

  // Local counts (computed per write)
  size_t LocalPoints = 0;
  size_t LocalCells = 0;
  size_t LocalConns = 0;

  // Type info
  PartitionInfo::CoordType GlobalCoordType = PartitionInfo::CoordType::Uniform;
  PartitionInfo::CellType GlobalCellType = PartitionInfo::CellType::Structured;

  // Rectilinear-specific
  size_t NumXCoords = 0, NumYCoords = 0, NumZCoords = 0;
  size_t TotalXCoords = 0, TotalYCoords = 0, TotalZCoords = 0;
  size_t XCoordsOffset = 0, YCoordsOffset = 0, ZCoordsOffset = 0;

  // Single-type unstructured-specific
  size_t TotalNumberOfCoords = 0;
  size_t TotalNumberOfConnIds = 0;
  size_t CoordOffset = 0;
  size_t ConnOffset = 0;

  // Explicit unstructured-specific
  size_t TotalExplicitCells = 0;
  size_t TotalExplicitConns = 0;
  size_t CellOffset = 0;

  // Polydata-specific. One (offsets, connectivity) stream per vtkPolyData
  // cell-array role. Roles that no partition had in the first step -- the
  // kinds of cells the schema does not list -- get no ADIOS2 variable.
  struct PolyDataRoleTotals
  {
    std::string Name;        // "verts", "lines", "polys", "strips"
    size_t LocalOffsets = 0; // this rank's offsets-array contribution
    size_t LocalConn = 0;    // this rank's connectivity-array contribution
    size_t TotalOffsets = 0; // global offsets count summed across ranks
    size_t TotalConn = 0;    // global connectivity count summed across ranks
    size_t OffsetsRankStart = 0;
    size_t ConnRankStart = 0;
  };
  std::array<PolyDataRoleTotals, 4> PolyDataRoles = {
    PolyDataRoleTotals{ kPolyDataKinds[0], 0, 0, 0, 0, 0, 0 },
    PolyDataRoleTotals{ kPolyDataKinds[1], 0, 0, 0, 0, 0, 0 },
    PolyDataRoleTotals{ kPolyDataKinds[2], 0, 0, 0, 0, 0, 0 },
    PolyDataRoleTotals{ kPolyDataKinds[3], 0, 0, 0, 0, 0, 0 }
  };

  // Buffers for uniform/rectilinear writes. They are reused by every
  // collection item of a step, so what is put from them is put with
  // Mode::Sync: a deferred put would still point into them at PerformPuts,
  // after a later item has resized and overwritten them.
  std::vector<size_t> DimsBuffer;
  std::vector<double> OriginsBuffer;
  std::vector<double> SpacingsBuffer;
  std::vector<int64_t> StartBuffer;
};

// --- FidesWriter public API ---

FidesWriter::FidesWriter(const std::string& outputFile, const std::string& outputMode)
  : PImpl(new Impl(outputFile, outputMode))
{
}

#if FIDES_USE_MPI
FidesWriter::FidesWriter(const std::string& outputFile,
                         MPI_Comm comm,
                         const std::string& outputMode)
  : PImpl(new Impl(outputFile, comm, outputMode))
{
}
#endif

FidesWriter::~FidesWriter()
{
  if (!this->PImpl || !this->PImpl->EngineOpen || this->PImpl->CloseCalled ||
      this->PImpl->EngineFailed)
  {
    return;
  }
  // A destructor must not throw, and may run while an exception unwinds.
  try
  {
    this->PImpl->CloseCalled = true;
    // Commit a step left open after a successful write, as Close would; a
    // step with nothing written is dropped.
    if (this->PImpl->EngineInStep)
    {
      this->PImpl->EngineInStep = false;
      this->PImpl->Engine.EndStep();
    }
    this->PImpl->InStep = false;
    this->PImpl->Engine.Close();
  }
  // A destructor must not throw.
  // NOLINTNEXTLINE(bugprone-empty-catch)
  catch (...)
  {
  }
}

void FidesWriter::BeginStep()
{
  if (this->PImpl->InStep)
  {
    throw std::logic_error("EndStep() must be called before the next BeginStep().");
  }
  this->PImpl->ThrowIfFirstStepFailed();
  this->PImpl->EnsureEngineOpen();
  // The engine's step is opened by the first write that passes its checks
  // (see Impl::CommitStep), so that a refused write leaves no step behind.
  this->PImpl->InStep = true;
  this->PImpl->StepAbandoned = false;
}

FidesWriter::WriteKind FidesWriter::NegotiateWriteKind(WriteKind local,
                                                       const std::string& localError)
{
  return this->PImpl->RunInStep(
    [&]() { return this->PImpl->NegotiateWriteKind(local, localError); });
}

void FidesWriter::ThrowIfAnyRankFailed(const std::string& localError)
{
  this->PImpl->RunInStep([&]() { this->PImpl->ThrowIfAnyRankFailed(localError); });
}

void FidesWriter::Write(const std::vector<PartitionInfo>& partitions)
{
  this->PImpl->RunInStep([&]() { this->PImpl->DoWrite(partitions); });
}

void FidesWriter::Write(const std::vector<CellGridPartitionInfo>& partitions)
{
  this->PImpl->RunInStep([&]() { this->PImpl->DoWriteCellGrid(partitions); });
}

void FidesWriter::WriteCollection(const std::vector<CollectionItem>& items,
                                  const AssemblyNode* assembly)
{
  this->PImpl->RunInStep([&]() { this->PImpl->DoWriteCollection(items, assembly); });
}

void FidesWriter::EndStep()
{
  if (!this->PImpl->InStep)
  {
    // The step was ended when a write failed; ending it again is harmless.
    if (this->PImpl->StepAbandoned)
    {
      this->PImpl->StepAbandoned = false;
      return;
    }
    throw std::logic_error("BeginStep() must be called before EndStep().");
  }
  this->PImpl->InStep = false;
  // The file's steps are those written: a step in which nothing was written
  // never opened the engine's step, and is dropped.
  if (this->PImpl->EngineInStep)
  {
    this->PImpl->EngineInStep = false;
    this->PImpl->Engine.EndStep();
  }
  // A time no write of this step put belongs to no step.
  this->PImpl->TimeSet = false;
}

void FidesWriter::Close()
{
  if (this->PImpl->InStep)
  {
    throw std::logic_error("EndStep() must be called before Close().");
  }
  // After the engine failed to begin a step (see Impl::CommitStep), it is
  // not closed: the ranks no longer agree on its state.
  if (this->PImpl->EngineOpen && !this->PImpl->CloseCalled && !this->PImpl->EngineFailed)
  {
    this->PImpl->CloseCalled = true;
    this->PImpl->Engine.Close();
  }
}

bool FidesWriter::IsStepOpen() const
{
  return this->PImpl->InStep;
}

void FidesWriter::SetAdiosConfigFile(const std::string& configFile)
{
  if (this->PImpl->EngineOpen)
  {
    throw std::logic_error("SetAdiosConfigFile() must be called before the first BeginStep().");
  }
  this->PImpl->AdiosConfigFile = configFile;
}

void FidesWriter::SetEngineParameters(const std::map<std::string, std::string>& params)
{
  if (this->PImpl->EngineOpen)
  {
    throw std::logic_error("SetEngineParameters() must be called before the first BeginStep().");
  }
  this->PImpl->EngineParams = params;
}

void FidesWriter::SetCurrentTime(double t)
{
  this->PImpl->CurrentTime = t;
  this->PImpl->TimeSet = true;
}

void FidesWriter::SetWriteFields(const std::set<std::string>& fields)
{
  if (this->PImpl->EngineOpen)
  {
    throw std::logic_error("SetWriteFields() must be called before the first BeginStep().");
  }
  this->PImpl->FieldsToWrite = fields;
  this->PImpl->WriteAll = false;
}

void FidesWriter::SetWriteAllFields(bool writeAll)
{
  if (this->PImpl->EngineOpen)
  {
    throw std::logic_error("SetWriteAllFields() must be called before the first BeginStep().");
  }
  this->PImpl->FieldsToWrite.clear();
  this->PImpl->WriteAll = writeAll;
}

void FidesWriter::SetStaticCellAttributes(const std::set<std::string>& attributeNames)
{
  if (this->PImpl->EngineOpen)
  {
    throw std::logic_error(
      "SetStaticCellAttributes() must be called before the first BeginStep().");
  }
  this->PImpl->StaticCellAttributes = attributeNames;
}

std::string FidesWriter::GenerateSchema(const std::vector<PartitionInfo>& partitions)
{
  if (partitions.empty())
  {
    return "{}";
  }
  // The fields of all partitions, as the first step of a write lists them.
  RankFields fields;
  std::string error = CollectFieldsOf(
    partitions,
    nullptr,
    "FidesWriter::GenerateSchema",
    [](const FieldInfo& f) { return IsDataSetFieldAssociation(f.Association); },
    fields);
  if (!error.empty())
  {
    throw std::runtime_error(error);
  }
  return GenerateSchemaJSON(partitions[0], fields.Fields);
}

} // namespace fides
