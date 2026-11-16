//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/FidesWriter.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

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

/// Helper: write a typed buffer to ADIOS with selection.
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
    return;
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
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit &&
           info.Cells == PartitionInfo::CellType::SingleType)
  {
    if (info.ExplicitCoords.NumValues == 0)
    {
      throw std::runtime_error("Explicit/SingleType partition requires non-empty ExplicitCoords.");
    }
    if (info.SingleTypeConnectivity.NumValues == 0)
    {
      throw std::runtime_error(
        "Explicit/SingleType partition requires non-empty SingleTypeConnectivity.");
    }
    if (info.VertsPerCell <= 0)
    {
      throw std::runtime_error("Explicit/SingleType partition requires VertsPerCell > 0.");
    }
  }
  else if (info.Coordinates == PartitionInfo::CoordType::Explicit &&
           info.Cells == PartitionInfo::CellType::Explicit)
  {
    if (info.ExplicitCoords.NumValues == 0)
    {
      throw std::runtime_error("Explicit/Explicit partition requires non-empty ExplicitCoords.");
    }
    if (info.ExplicitCellTypes.NumValues == 0)
    {
      throw std::runtime_error("Explicit/Explicit partition requires non-empty ExplicitCellTypes.");
    }
    if (info.ExplicitNumVerts.NumValues == 0)
    {
      throw std::runtime_error("Explicit/Explicit partition requires non-empty ExplicitNumVerts.");
    }
    if (info.ExplicitConnectivity.NumValues == 0)
    {
      throw std::runtime_error(
        "Explicit/Explicit partition requires non-empty ExplicitConnectivity.");
    }
  }
}

/// Fill a schema body object with coordinate_system + cell_set + fields
/// (+ step_variable when hasTime). The variable references are bare; on
/// read they are prefixed by the dataset/group name. Shared by the
/// single-dataset and multi-dataset (datasets[]) schema generators.
void FillDataSetBody(const PartitionInfo& info,
                     const std::set<std::string>& fieldsToWrite,
                     bool hasTime,
                     bool writeAll,
                     rapidjson::Document::AllocatorType& alloc,
                     rapidjson::Value& body)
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
    fides::predefined::CreateStructuredCellset(alloc, body, "dims");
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
    addRole("verts", info.PolyDataVertsOffsets.IsValid());
    addRole("lines", info.PolyDataLinesOffsets.IsValid());
    addRole("polys", info.PolyDataPolysOffsets.IsValid());
    addRole("strips", info.PolyDataStripsOffsets.IsValid());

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

  // fields
  rapidjson::Value fieldsArr(rapidjson::kArrayType);
  for (const auto& field : info.Fields)
  {
    if (!writeAll && fieldsToWrite.find(field.Name) == fieldsToWrite.end())
    {
      continue;
    }
    rapidjson::Value fieldObj(rapidjson::kObjectType);
    fieldObj.AddMember("name", fides::predefined::SetString(alloc, field.Name), alloc);
    std::string assocStr = (field.Association == FieldAssociation::Points) ? "points" : "cell_set";
    fieldObj.AddMember("association", fides::predefined::SetString(alloc, assocStr), alloc);
    rapidjson::Value arrObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc,
                                        arrObj,
                                        "source",
                                        field.Name,
                                        false,
                                        "basic",
                                        (field.Data.NumComponents > 1) ? "true" : "");
    fieldObj.AddMember("array", arrObj, alloc);
    fieldsArr.PushBack(fieldObj, alloc);
  }
  body.AddMember("fields", fieldsArr, alloc);

  if (hasTime)
  {
    rapidjson::Value timeObj(rapidjson::kObjectType);
    fides::predefined::CreateArrayBasic(alloc, timeObj, "source", "time");
    body.AddMember("step_variable", timeObj, alloc);
  }
}

/// Generate a Fides schema JSON from PartitionInfo metadata.
std::string GenerateSchemaJSON(const PartitionInfo& info,
                               const std::set<std::string>& fieldsToWrite,
                               bool hasTime = false,
                               bool writeAll = true)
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

  FillDataSetBody(info, fieldsToWrite, hasTime, writeAll, alloc, inner);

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
struct CollectionSchemaEntry
{
  std::string Name;
  std::string Kind;
  std::string Body;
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

/// What a cell-grid write defines once for the whole file, read off one
/// partition: the cell types, the attributes the schema lists, the
/// file-scope ADIOS2 attributes, and the type of every variable. The
/// partitions of a write and the MPI ranks must all agree on it, since
/// the attributes are written once and the reader pairs the blocks of
/// every variable with partitions by position.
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

/// Describe the first difference between two structures, or return an
/// empty string when they match.
std::string DescribeCellGridDifference(const CellGridStructure& a, const CellGridStructure& b)
{
  auto cellTypes = [](const CellGridStructure& s) {
    std::string out;
    for (const auto& ct : s.CellTypes)
    {
      out += (out.empty() ? "" : ", ") + ct.first + " (" + ct.second + ")";
    }
    return "[" + out + "]";
  };
  auto attributes = [](const CellGridStructure& s) {
    std::string out;
    for (const auto& attr : s.Attributes)
    {
      out += (out.empty() ? "" : ", ") + attr.first;
    }
    return "[" + out + "]";
  };
  if (a.CellTypes != b.CellTypes)
  {
    return "cell types " + cellTypes(a) + " vs " + cellTypes(b);
  }
  if (a.Attributes != b.Attributes)
  {
    return "cell attributes " + attributes(a) + " vs " + attributes(b);
  }
  for (const auto& [key, value] : a.AdiosAttributes)
  {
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
    if (a.AdiosAttributes.find(key) == a.AdiosAttributes.end())
    {
      return "'" + key.AdiosName() + "' is not set vs " + value.ToString();
    }
  }
  for (const auto& [name, type] : a.Variables)
  {
    auto it = b.Variables.find(name);
    if (it == b.Variables.end())
    {
      return "variable '" + name + "' is " + type.ToString() + " vs not written";
    }
    if (!(it->second == type))
    {
      return "variable '" + name + "' is " + type.ToString() + " vs " + it->second.ToString();
    }
  }
  for (const auto& [name, type] : b.Variables)
  {
    if (a.Variables.find(name) == a.Variables.end())
    {
      return "variable '" + name + "' is not written vs " + type.ToString();
    }
  }
  return {};
}

/// Read the structure of \c part into \c out, leaving out the attributes
/// \c keep rejects (the shape attribute is always kept). Returns false for
/// an empty partition, one without data in any role; it is not written.
/// Throws when the partition cannot be written: a role with data but no
/// array name, or data in some roles but not others. Every variable needs
/// a block from every partition written, and ADIOS2 cannot read an empty
/// block back.
template <typename KeepAttribute>
bool BuildCellGridStructure(const CellGridPartitionInfo& part,
                            const KeepAttribute& keep,
                            CellGridStructure& out)
{
  out = CellGridStructure{};
  for (const auto& ct : part.CellTypes)
  {
    out.CellTypes.emplace_back(ct.CellTypeName, ct.ShapeName);
    out.AdiosAttributes[{ "", ct.CellTypeName, "shape" }] =
      CellGridAttributeValue::FromString(ct.ShapeName);
  }

  bool anyData = false;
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
        if (array.Data.NumValues == 0)
        {
          if (emptyRole.empty())
          {
            emptyRole = where + " (variable '" + varName + "')";
          }
        }
        else
        {
          anyData = true;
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

  if (!anyData)
  {
    return false;
  }
  if (!emptyRole.empty())
  {
    throw std::runtime_error(
      "The " + emptyRole +
      " has no data while other roles of the same partition do. Each variable is written as one "
      "block per partition and empty blocks cannot be read back, so a partition must have "
      "cells of every cell type it registers.");
  }
  return true;
}

/// Fill a cell_grid schema body with its cell_attributes. Attributes are
/// marked static only when the caller asked for it (\c staticAttributes):
/// the reader then reuses the first step's arrays, which is wrong for a
/// deforming mesh. Structural metadata (cell types, function spaces,
/// array names) is recovered by the reader from the ADIOS2 attributes.
void FillCellGridBody(const CellGridStructure& structure,
                      const std::set<std::string>& staticAttributes,
                      rapidjson::Document::AllocatorType& alloc,
                      rapidjson::Value& body)
{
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

  FillCellGridBody(structure, staticAttributes, alloc, inner);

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

  /// Prefix an ADIOS2 variable name with the current collection item's
  /// name (the variable group). Empty prefix (single-dataset write) leaves
  /// the name bare, so legacy output is byte-identical.
  std::string PrefixedName(const std::string& base) const
  {
    return this->ItemPrefix.empty() ? base : this->ItemPrefix + "/" + base;
  }
  std::string ItemPrefix;

  void ComputeGlobalBlockInfo(const std::vector<PartitionInfo>& partitions)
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

    // Type-specific global info
    if (!partitions.empty())
    {
      this->GlobalCoordType = partitions[0].Coordinates;
      this->GlobalCellType = partitions[0].Cells;
    }

#if FIDES_USE_MPI
    // Validate that all ranks agree on coord/cell types.
    // Empty ranks (no partitions) use sentinel values so they don't
    // affect the MIN/MAX comparison, then adopt the consensus type.
    {
      bool hasData = !partitions.empty();
      // Empty ranks use INT_MAX for MIN and INT_MIN for MAX so they
      // don't affect either reduction among non-empty ranks.
      int localCoordForMin = hasData ? static_cast<int>(this->GlobalCoordType) : INT_MAX;
      int localCellForMin = hasData ? static_cast<int>(this->GlobalCellType) : INT_MAX;
      int localCoordForMax = hasData ? static_cast<int>(this->GlobalCoordType) : INT_MIN;
      int localCellForMax = hasData ? static_cast<int>(this->GlobalCellType) : INT_MIN;

      int minCoord = localCoordForMin;
      int maxCoord = localCoordForMax;
      int minCell = localCellForMin;
      int maxCell = localCellForMax;

      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(&localCoordForMin, &minCoord, 1, MPI_INT, MPI_MIN, this->Comm));
      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(&localCoordForMax, &maxCoord, 1, MPI_INT, MPI_MAX, this->Comm));
      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(&localCellForMin, &minCell, 1, MPI_INT, MPI_MIN, this->Comm));
      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(&localCellForMax, &maxCell, 1, MPI_INT, MPI_MAX, this->Comm));

      if (minCoord != maxCoord || minCell != maxCell)
      {
        throw std::runtime_error("All ranks must have the same CoordType and CellType.");
      }

      // Empty ranks adopt the consensus type from ranks that have data
      if (!hasData && minCoord != INT_MAX)
      {
        this->GlobalCoordType = static_cast<PartitionInfo::CoordType>(minCoord);
        this->GlobalCellType = static_cast<PartitionInfo::CellType>(minCell);
      }
    }
#endif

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
    std::vector<size_t> numPtsInCell(static_cast<size_t>(this->NumRanks), 0);
    std::vector<size_t> cellShape(static_cast<size_t>(this->NumRanks), 0);

    size_t localCoords = 0;
    size_t localConns = 0;
    this->GlobalVertsPerCell = 0;

    for (const auto& p : partitions)
    {
      localCoords += p.NumberOfPoints();
      localConns += p.SingleTypeConnectivity.NumValues;
      if (p.NumberOfCells() > 0 && this->GlobalVertsPerCell == 0)
      {
        this->GlobalVertsPerCell = static_cast<size_t>(p.VertsPerCell);
        this->GlobalCellShape = p.SingleCellShape;
      }
    }

    numCoords[static_cast<size_t>(this->Rank)] = localCoords;
    numConns[static_cast<size_t>(this->Rank)] = localConns;
    numPtsInCell[static_cast<size_t>(this->Rank)] = this->GlobalVertsPerCell;
    cellShape[static_cast<size_t>(this->Rank)] = static_cast<size_t>(this->GlobalCellShape);

    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numCoords.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numConns.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, numPtsInCell.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    FIDES_SAFE_MPI(
      this->Comm,
      MPI_Allreduce(
        MPI_IN_PLACE, cellShape.data(), this->NumRanks, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));

    this->TotalNumberOfCoords = 0;
    this->TotalNumberOfConnIds = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      this->TotalNumberOfCoords += numCoords[static_cast<size_t>(i)];
      this->TotalNumberOfConnIds += numConns[static_cast<size_t>(i)];
      // Pick up verts/cell from a rank that has cells
      if (numConns[static_cast<size_t>(i)] > 0 && this->GlobalVertsPerCell == 0)
      {
        this->GlobalVertsPerCell = numPtsInCell[static_cast<size_t>(i)];
        this->GlobalCellShape = static_cast<CellShape>(cellShape[static_cast<size_t>(i)]);
      }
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
        if (ref.Offsets.IsValid())
        {
          role.OffsetsType = ref.Offsets.Type;
        }
        if (ref.Connectivity.IsValid())
        {
          role.ConnType = ref.Connectivity.Type;
        }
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

  void DefineVariables(const std::vector<PartitionInfo>& partitions)
  {
    if (partitions.empty() && this->TotalNumberOfDataSets == 0)
    {
      return;
    }

    // Get a representative partition (from any rank that has one)
    const PartitionInfo* rep = partitions.empty() ? nullptr : partitions.data();

    if (this->GlobalCoordType == PartitionInfo::CoordType::Uniform)
    {
      this->DefineUniformVariables();
    }
    else if (this->GlobalCoordType == PartitionInfo::CoordType::Rectilinear)
    {
      this->DefineRectilinearVariables(rep);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::Structured)
    {
      this->DefineStructuredExplicitVariables(rep);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::SingleType)
    {
      this->DefineSingleTypeVariables(rep);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::Explicit)
    {
      this->DefineExplicitVariables(rep);
    }
    else if (this->GlobalCellType == PartitionInfo::CellType::PolyData)
    {
      this->DefinePolyDataVariables(rep);
    }

    // Define field variables
    this->DefineFieldVariables(partitions);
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

  void DefineStructuredExplicitVariables(const PartitionInfo* rep)
  {
    // Coordinates: Nx3
    DataType coordType =
      (rep && rep->ExplicitCoords.IsValid()) ? rep->ExplicitCoords.Type : DataType::Float64;
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    // Dims: 3 values per block
    shape = { 3 * this->TotalNumberOfDataSets };
    offset = { 3 * this->DataSetOffset };
    count = { 3 * this->NumberOfDataSets };
    this->IO.DefineVariable<size_t>(this->PrefixedName("dims"), shape, offset, count);
  }

  void DefineRectilinearVariables(const PartitionInfo* rep)
  {
    std::vector<size_t> shape, offset, size;

    shape = { 3 * this->TotalNumberOfDataSets };
    offset = { 3 * this->DataSetOffset };
    size = { 3 * this->NumberOfDataSets };
    this->IO.DefineVariable<size_t>(this->PrefixedName("dims"), shape, offset, size);

    DataType coordType = (rep && rep->XCoords.IsValid()) ? rep->XCoords.Type : DataType::Float64;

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

  void DefineSingleTypeVariables(const PartitionInfo* rep)
  {
    // Coordinates: Nx3
    DataType coordType =
      (rep && rep->ExplicitCoords.IsValid()) ? rep->ExplicitCoords.Type : DataType::Float64;
    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    // Connectivity
    DataType connType = (rep && rep->SingleTypeConnectivity.IsValid())
      ? rep->SingleTypeConnectivity.Type
      : DataType::Int64;
    shape = { this->TotalNumberOfConnIds };
    offset = { this->ConnOffset };
    count = { this->LocalConns };
    DefineVariable(this->IO, this->PrefixedName("connectivity"), connType, shape, offset, count);
  }

  void DefineExplicitVariables(const PartitionInfo* rep)
  {
    DataType coordType =
      (rep && rep->ExplicitCoords.IsValid()) ? rep->ExplicitCoords.Type : DataType::Float64;

    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    this->IO.DefineVariable<uint8_t>(this->PrefixedName("cell_types"),
                                     { this->TotalExplicitCells },
                                     { this->CellOffset },
                                     { this->LocalCells });
    this->IO.DefineVariable<int32_t>(this->PrefixedName("num_verts"),
                                     { this->TotalExplicitCells },
                                     { this->CellOffset },
                                     { this->LocalCells });

    DataType connType = (rep && rep->ExplicitConnectivity.IsValid())
      ? rep->ExplicitConnectivity.Type
      : DataType::Int64;
    shape = { this->TotalExplicitConns };
    offset = { this->ConnOffset };
    count = { this->LocalConns };
    DefineVariable(this->IO, this->PrefixedName("connectivity"), connType, shape, offset, count);
  }

  void DefinePolyDataVariables(const PartitionInfo* rep)
  {
    DataType coordType =
      (rep && rep->ExplicitCoords.IsValid()) ? rep->ExplicitCoords.Type : DataType::Float64;

    std::vector<size_t> shape = { this->TotalNumberOfCoords, 3 };
    std::vector<size_t> offset = { this->CoordOffset, 0 };
    std::vector<size_t> count = { this->LocalPoints, 3 };
    DefineVariable(this->IO, this->PrefixedName("coordinates"), coordType, shape, offset, count);

    // Define two 1-D streams per role, but only when the role has any
    // cells globally; this lets readers detect "no cells of this kind"
    // by the absence of the variable.
    for (const auto& role : this->PolyDataRoles)
    {
      if (role.TotalOffsets == 0)
      {
        continue;
      }
      DefineVariable(this->IO,
                     this->PrefixedName(role.Name + "_offsets"),
                     role.OffsetsType,
                     { role.TotalOffsets },
                     { role.OffsetsRankStart },
                     { role.LocalOffsets });
      DefineVariable(this->IO,
                     this->PrefixedName(role.Name + "_connectivity"),
                     role.ConnType,
                     { role.TotalConn },
                     { role.ConnRankStart },
                     { role.LocalConn });
    }
  }

  void DefineFieldVariables(const std::vector<PartitionInfo>& partitions)
  {
    if (partitions.empty())
    {
      return;
    }

    const auto& rep = partitions[0];
    size_t localPoints = 0;
    size_t localCells = 0;
    for (const auto& p : partitions)
    {
      localPoints += p.NumberOfPoints();
      localCells += p.NumberOfCells();
    }

    this->PointFieldNames.clear();
    this->CellFieldNames.clear();

    for (const auto& field : rep.Fields)
    {
      if (!this->ShouldWriteField(field.Name))
      {
        continue;
      }

      size_t numComp = static_cast<size_t>(field.Data.NumComponents);
      std::vector<size_t> shape, offset, count;

      if (field.Association == FieldAssociation::Points)
      {
        if (numComp == 1)
        {
          shape = { this->TotalNumberOfPoints };
          offset = { this->DataSetPointsOffset };
          count = { localPoints };
        }
        else
        {
          shape = { this->TotalNumberOfPoints, numComp };
          offset = { this->DataSetPointsOffset, 0 };
          count = { localPoints, numComp };
        }
        DefineVariable(
          this->IO, this->PrefixedName(field.Name), field.Data.Type, shape, offset, count);
        this->PointFieldNames.push_back(field.Name);
      }
      else if (field.Association == FieldAssociation::Cells)
      {
        if (numComp == 1)
        {
          shape = { this->TotalNumberOfCells };
          offset = { this->DataSetCellsOffset };
          count = { localCells };
        }
        else
        {
          shape = { this->TotalNumberOfCells, numComp };
          offset = { this->DataSetCellsOffset, 0 };
          count = { localCells, numComp };
        }
        DefineVariable(
          this->IO, this->PrefixedName(field.Name), field.Data.Type, shape, offset, count);
        this->CellFieldNames.push_back(field.Name);
      }
    }
  }

  void WriteSchema(const std::vector<PartitionInfo>& partitions)
  {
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
      std::string schema =
        GenerateSchemaJSON(partitions[0], this->FieldsToWrite, this->TimeEverSet, this->WriteAll);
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
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3]);
      this->Engine.Put<double>(originVar, &this->OriginsBuffer[i * 3]);
      this->Engine.Put<double>(spacingVar, &this->SpacingsBuffer[i * 3]);
      this->Engine.Put<int64_t>(startVar, &this->StartBuffer[i * 3]);
    }
  }

  void WriteRectilinearCoordinates(const std::vector<PartitionInfo>& partitions)
  {
    size_t xcOff = this->XCoordsOffset;
    size_t ycOff = this->YCoordsOffset;
    size_t zcOff = this->ZCoordsOffset;

    size_t n = partitions.size();
    this->DimsBuffer.resize(n * 3);

    auto dimsVar = this->IO.InquireVariable<size_t>(this->PrefixedName("dims"));
    dimsVar.SetShape({ 3 * this->TotalNumberOfDataSets });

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
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3]);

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

    auto dimsVar = this->IO.InquireVariable<size_t>(this->PrefixedName("dims"));
    dimsVar.SetShape({ 3 * this->TotalNumberOfDataSets });

    for (size_t i = 0; i < n; i++)
    {
      const auto& p = partitions[i];
      this->DimsBuffer[i * 3 + 0] = p.Dims[0];
      this->DimsBuffer[i * 3 + 1] = p.Dims[1];
      this->DimsBuffer[i * 3 + 2] = p.Dims[2];

      adios2::Box<adios2::Dims> sel({ i * 3 + (3 * this->DataSetOffset) }, { 3 });
      dimsVar.SetSelection(sel);
      this->Engine.Put<size_t>(dimsVar, &this->DimsBuffer[i * 3]);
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
      if (!p.SingleTypeConnectivity.IsValid())
      {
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

    auto shapesVar = this->IO.InquireVariable<uint8_t>(this->PrefixedName("cell_types"));
    auto vertsVar = this->IO.InquireVariable<int32_t>(this->PrefixedName("num_verts"));

    shapesVar.SetShape({ this->TotalExplicitCells });
    vertsVar.SetShape({ this->TotalExplicitCells });

    for (const auto& p : partitions)
    {
      size_t nCells = p.NumberOfCells();
      if (nCells == 0)
      {
        continue;
      }

      // Cell types
      if (p.ExplicitCellTypes.IsValid())
      {
        adios2::Box<adios2::Dims> sel({ cellOff }, { nCells });
        shapesVar.SetSelection(sel);
        this->Engine.Put<uint8_t>(shapesVar, p.ExplicitCellTypes.GetPointer<uint8_t>());
      }

      // Num verts
      if (p.ExplicitNumVerts.IsValid())
      {
        adios2::Box<adios2::Dims> sel({ cellOff }, { nCells });
        vertsVar.SetSelection(sel);
        this->Engine.Put<int32_t>(vertsVar, p.ExplicitNumVerts.GetPointer<int32_t>());
      }

      // Connectivity
      if (p.ExplicitConnectivity.IsValid())
      {
        size_t nConns = p.ExplicitConnectivity.NumValues;
        PutRawArray(this->IO,
                    this->Engine,
                    this->PrefixedName("connectivity"),
                    p.ExplicitConnectivity,
                    { this->TotalExplicitConns },
                    { connOff },
                    { nConns });
        connOff += nConns;
      }

      cellOff += nCells;
    }
  }

  void WritePolyDataCells(const std::vector<PartitionInfo>& partitions)
  {
    // Per-role write. Each role has its own running offset into the
    // global offsets+connectivity streams; we advance them as we walk
    // partitions on this rank. Skip roles with zero global cells (no
    // variable was defined for them).
    constexpr int kRoles = 4;
    std::array<size_t, kRoles> offsetsCursor;
    std::array<size_t, kRoles> connCursor;
    for (int r = 0; r < kRoles; r++)
    {
      offsetsCursor[r] = this->PolyDataRoles[r].OffsetsRankStart;
      connCursor[r] = this->PolyDataRoles[r].ConnRankStart;
    }

    for (const auto& p : partitions)
    {
      for (int r = 0; r < kRoles; r++)
      {
        if (this->PolyDataRoles[r].TotalOffsets == 0)
        {
          continue;
        }
        auto ref = GetPolyDataRole(p, r);
        if (ref.Offsets.IsValid())
        {
          const size_t n = ref.Offsets.NumValues;
          PutRawArray(this->IO,
                      this->Engine,
                      this->PrefixedName(this->PolyDataRoles[r].Name + "_offsets"),
                      ref.Offsets,
                      { this->PolyDataRoles[r].TotalOffsets },
                      { offsetsCursor[r] },
                      { n });
          offsetsCursor[r] += n;
        }
        if (ref.Connectivity.IsValid())
        {
          const size_t n = ref.Connectivity.NumValues;
          PutRawArray(this->IO,
                      this->Engine,
                      this->PrefixedName(this->PolyDataRoles[r].Name + "_connectivity"),
                      ref.Connectivity,
                      { this->PolyDataRoles[r].TotalConn },
                      { connCursor[r] },
                      { n });
          connCursor[r] += n;
        }
      }
    }
  }

  void WriteFields(const std::vector<PartitionInfo>& partitions)
  {
    for (const auto& varName : this->PointFieldNames)
    {
      size_t ptsOff = this->DataSetPointsOffset;
      for (const auto& p : partitions)
      {
        size_t nPts = p.NumberOfPoints();
        if (nPts == 0)
        {
          continue;
        }

        for (const auto& f : p.Fields)
        {
          if (f.Name == varName && f.Data.IsValid())
          {
            size_t nComp = static_cast<size_t>(f.Data.NumComponents);
            if (nComp == 1)
            {
              PutRawArray(this->IO,
                          this->Engine,
                          this->PrefixedName(varName),
                          f.Data,
                          { this->TotalNumberOfPoints },
                          { ptsOff },
                          { nPts });
            }
            else
            {
              PutRawArray(this->IO,
                          this->Engine,
                          this->PrefixedName(varName),
                          f.Data,
                          { this->TotalNumberOfPoints, nComp },
                          { ptsOff, 0 },
                          { nPts, nComp });
            }
            break;
          }
        }
        ptsOff += nPts;
      }
    }

    for (const auto& varName : this->CellFieldNames)
    {
      size_t cellsOff = this->DataSetCellsOffset;
      for (const auto& p : partitions)
      {
        size_t nCells = p.NumberOfCells();
        if (nCells == 0)
        {
          continue;
        }

        for (const auto& f : p.Fields)
        {
          if (f.Name == varName && f.Data.IsValid())
          {
            size_t nComp = static_cast<size_t>(f.Data.NumComponents);
            if (nComp == 1)
            {
              PutRawArray(this->IO,
                          this->Engine,
                          this->PrefixedName(varName),
                          f.Data,
                          { this->TotalNumberOfCells },
                          { cellsOff },
                          { nCells });
            }
            else
            {
              PutRawArray(this->IO,
                          this->Engine,
                          this->PrefixedName(varName),
                          f.Data,
                          { this->TotalNumberOfCells, nComp },
                          { cellsOff, 0 },
                          { nCells, nComp });
            }
            break;
          }
        }
        cellsOff += nCells;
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

  void DoWrite(const std::vector<PartitionInfo>& partitions)
  {
    if (!this->InStep)
    {
      throw std::logic_error("BeginStep() must be called before Write().");
    }
    if (this->CurrentWriteMode == WriteMode::CellGrid ||
        this->CurrentWriteMode == WriteMode::Collection)
    {
      throw std::runtime_error("FidesWriter: cannot mix vtkDataSet writes with "
                               "vtkCellGrid or WriteCollection on the same engine.");
    }
    // Validate each partition before doing any ADIOS operations
    for (const auto& p : partitions)
    {
      ValidatePartitionInfo(p);
    }

    // Validate all local partitions share the same coord/cell types
    if (!partitions.empty())
    {
      auto coordType = partitions[0].Coordinates;
      auto cellType = partitions[0].Cells;
      for (size_t i = 1; i < partitions.size(); ++i)
      {
        if (partitions[i].Coordinates != coordType || partitions[i].Cells != cellType)
        {
          throw std::runtime_error("All partitions must have the same CoordType and CellType. "
                                   "Partition 0 has " +
                                   partitions[0].GetDataModelTypeString() + " but partition " +
                                   std::to_string(i) + " has " +
                                   partitions[i].GetDataModelTypeString() + ".");
        }
      }
    }

    this->CurrentWriteMode = WriteMode::DataSet;

    this->ComputeGlobalBlockInfo(partitions);

    // Store local counts for variable definition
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

    bool firstTime = false;
    if (!this->VariablesDefined)
    {
      this->DefineVariables(partitions);
      this->VariablesDefined = true;
      firstTime = true;
    }

    if (firstTime)
    {
      this->WriteSchema(partitions);
    }

    this->WriteCoordinates(partitions);
    this->WriteCells(partitions);
    this->WriteFields(partitions);
    this->PutTime();

    this->Engine.PerformPuts();
  }

  // --- MPI agreement helpers ---

  /// See FidesWriter::NegotiateWriteKind.
  FidesWriter::WriteKind NegotiateWriteKind(FidesWriter::WriteKind local) const
  {
#if FIDES_USE_MPI
    if (this->Comm == MPI_COMM_NULL || this->NumRanks < 2)
    {
      return local;
    }
    using Kind = FidesWriter::WriteKind;
    const int mine = static_cast<int>(local);
    // One MIN reduction: the smallest kind over all ranks, the smallest
    // over the ranks that write something, and (negated) the largest.
    int send[3] = { mine, local == Kind::None ? INT_MAX : mine, -mine };
    int recv[3] = { send[0], send[1], send[2] };
    FIDES_SAFE_MPI(this->Comm, MPI_Allreduce(send, recv, 3, MPI_INT, MPI_MIN, this->Comm));
    const int smallest = recv[0];
    const int smallestWriting = recv[1];
    const int largest = -recv[2];
    if (largest == static_cast<int>(Kind::None))
    {
      return Kind::None;
    }
    if (smallestWriting != largest)
    {
      throw std::runtime_error(
        "The MPI ranks disagree on what this step writes (data sets, cell grids or a "
        "collection). Every rank must write the same kind of data.");
    }
    if (largest == static_cast<int>(Kind::Collection) && smallest == static_cast<int>(Kind::None))
    {
      throw std::runtime_error(
        "Some MPI ranks write a collection and others carry no items. Every rank must list "
        "the same named items, without partitions where it has none.");
    }
    return static_cast<Kind>(largest);
#else
    return local;
#endif
  }

  /// Throw on every rank when any rank failed a local check, so that no
  /// rank is left waiting in a later collective call. \c localError is
  /// this rank's message (empty when its check passed); the ranks that
  /// passed throw \c remoteError.
  void ThrowIfAnyRankFailed(const std::string& localError, const std::string& remoteError) const
  {
    int ok = localError.empty() ? 1 : 0;
    int allOk = ok;
    FIDES_SAFE_MPI(this->Comm, MPI_Allreduce(&ok, &allOk, 1, MPI_INT, MPI_MIN, this->Comm));
    if (!localError.empty())
    {
      throw std::runtime_error(localError);
    }
    if (!allOk)
    {
      throw std::runtime_error(remoteError);
    }
  }

  /// The lowest rank for which \c has is true, or INT_MAX when there is none.
  int LowestRankWith(bool has) const
  {
    int mine = has ? this->Rank : INT_MAX;
    int lowest = mine;
    FIDES_SAFE_MPI(this->Comm, MPI_Allreduce(&mine, &lowest, 1, MPI_INT, MPI_MIN, this->Comm));
    return lowest;
  }

  /// Broadcast \c s from rank \c root to every rank.
  void BroadcastString(std::string& s, int root) const
  {
#if FIDES_USE_MPI
    if (this->Comm == MPI_COMM_NULL)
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

  // --- CellGrid write path ---

  /// The partitions of one cell-grid write (a partitioned dataset, or one
  /// collection item) that have data, and the structure they share.
  struct CellGridPartitions
  {
    std::vector<const CellGridPartitionInfo*> Written;
    CellGridStructure Structure;
  };

  /// Collect the partitions that have data and check that they share one
  /// structure. This is local to the rank, so it returns the error
  /// message instead of throwing; the caller fails on every rank together.
  std::string PrepareCellGridPartitions(const std::vector<CellGridPartitionInfo>& partitions,
                                        const std::string& label,
                                        CellGridPartitions& out) const
  {
    auto keep = [this](const std::string& name) { return this->ShouldWriteField(name); };
    size_t first = 0;
    for (size_t i = 0; i < partitions.size(); ++i)
    {
      CellGridStructure structure;
      bool hasData = false;
      try
      {
        hasData = BuildCellGridStructure(partitions[i], keep, structure);
      }
      catch (const std::exception& e)
      {
        return label + ", partition " + std::to_string(i) + ": " + e.what();
      }
      if (!hasData)
      {
        continue;
      }
      if (out.Written.empty())
      {
        out.Structure = std::move(structure);
        first = i;
      }
      else
      {
        const std::string diff = DescribeCellGridDifference(out.Structure, structure);
        if (!diff.empty())
        {
          return label + ": partitions " + std::to_string(first) + " and " + std::to_string(i) +
            " differ: " + diff +
            ". All partitions must share cell types, cell attributes, function spaces, array "
            "names and element types.";
        }
      }
      out.Written.push_back(&partitions[i]);
    }
    return {};
  }

  /// Agree with the other ranks on the structure of a cell-grid write. The
  /// lowest rank with data broadcasts its structure and every other rank
  /// with data checks its own against it; ranks without data learn what
  /// to define. Returns false, on every rank, when no rank has data.
  bool AgreeOnCellGridStructure(const CellGridPartitions& local,
                                const std::string& label,
                                CellGridStructure& agreed) const
  {
    const bool hasData = !local.Written.empty();
    const int root = this->LowestRankWith(hasData);
    if (root == INT_MAX)
    {
      return false;
    }
    std::string message = this->Rank == root ? local.Structure.Serialize() : std::string();
    this->BroadcastString(message, root);
    agreed = CellGridStructure::Deserialize(message);

    std::string error;
    if (hasData && this->Rank != root)
    {
      const std::string diff = DescribeCellGridDifference(agreed, local.Structure);
      if (!diff.empty())
      {
        error = label + " differs between MPI rank " + std::to_string(root) + " and rank " +
          std::to_string(this->Rank) + ": " + diff + ".";
      }
    }
    this->ThrowIfAnyRankFailed(
      error, label + " differs across MPI ranks; see the error on the rank that reported it.");
    return true;
  }

  /// Check a later step's partitions against the structure agreed on when
  /// the variables were defined, failing on every rank together.
  void CheckCellGridStructure(const CellGridPartitions& local,
                              const CellGridStructure& agreed,
                              const std::string& label) const
  {
    std::string error;
    if (!local.Written.empty())
    {
      const std::string diff = DescribeCellGridDifference(agreed, local.Structure);
      if (!diff.empty())
      {
        error = label + " differs from the first step written: " + diff +
          ". The structure cannot change between steps.";
      }
    }
    this->ThrowIfAnyRankFailed(error, label + " changed between steps on another MPI rank.");
  }

  /// Static attributes are read once and reused for every later step,
  /// which only holds while the partitions stay the same: check that the
  /// number of partitions over all ranks matches the step that defined the
  /// variables (\c count, set when \c first).
  void CheckStaticPartitionCount(const CellGridPartitions& local,
                                 const CellGridStructure& agreed,
                                 bool first,
                                 size_t& count,
                                 const std::string& label) const
  {
    auto isStatic = [this](const std::pair<std::string, bool>& attr) {
      return this->StaticCellAttributes.count(attr.first) > 0;
    };
    if (std::none_of(agreed.Attributes.begin(), agreed.Attributes.end(), isStatic))
    {
      return;
    }
    size_t mine = local.Written.size();
    size_t total = mine;
    FIDES_SAFE_MPI(this->Comm,
                   MPI_Allreduce(&mine, &total, 1, FIDES_MPI_SIZE_T, MPI_SUM, this->Comm));
    if (first)
    {
      count = total;
    }
    else if (total != count)
    {
      throw std::runtime_error(label + " has static cell attributes but " + std::to_string(total) +
                               " partitions in this step and " + std::to_string(count) +
                               " in the first. The reader reuses static attributes from the "
                               "first step, so the partitions cannot change.");
    }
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

  /// Put one ADIOS2 block per partition for each unique variable name
  /// referenced by any (attr, ct, role) tuple in that partition, under the
  /// current item prefix. Variable count is set per-Put via SetSelection so
  /// partitions with different per-block sizes still produce one block
  /// each.
  ///
  /// Within a single partition the same connectivity variable is
  /// frequently referenced by many attributes (e.g. shape and every
  /// scalar/vector field share "vtkDGHex/conn"). Without per-partition
  /// dedup each shared variable would get N Puts, producing N stacked
  /// blocks of identical data; the reader's "one block per partition"
  /// assumption (anchored on the values variable) then disagrees with
  /// the connectivity block count.
  void PutCellGridVariables(const CellGridPartitions& partitions)
  {
    for (const auto* part : partitions.Written)
    {
      std::set<std::string> putThisPartition;
      for (const auto& attr : part->Attributes)
      {
        if (!attr.IsShape && !this->ShouldWriteField(attr.Name))
        {
          continue;
        }
        for (const auto& perType : attr.PerCellType)
        {
          for (const auto& rolePair : perType.Roles)
          {
            const auto& role = rolePair.second;
            // Only unnamed roles without data are empty here; the
            // structure check rejected the rest.
            const std::string varName = CellGridVariableName(role.Group, role.ArrayName);
            if (role.Data.NumValues == 0 || varName.empty() ||
                !putThisPartition.insert(varName).second)
            {
              continue;
            }
            PutLocalRawArray(this->IO, this->Engine, this->PrefixedName(varName), role.Data);
          }
        }
      }
    }
  }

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

  /// The datasets[] entries of the collection schema, identical on every
  /// rank: an item's body comes from the lowest rank with a partition of
  /// it. Items without data on any rank are left out.
  std::vector<CollectionSchemaEntry> BuildCollectionSchemaEntries(
    const std::vector<CollectionItem>& items) const
  {
    std::vector<CollectionSchemaEntry> entries;
    for (const auto& item : items)
    {
      const int root = this->LowestRankWith(!item.Partitions.empty());
      if (root == INT_MAX)
      {
        continue;
      }
      std::string bodyJSON;
      if (this->Rank == root)
      {
        rapidjson::Document body;
        body.SetObject();
        FillDataSetBody(item.Partitions.front(),
                        this->FieldsToWrite,
                        this->TimeEverSet,
                        this->WriteAll,
                        body.GetAllocator(),
                        body);
        bodyJSON = ToJSON(body);
      }
      this->BroadcastString(bodyJSON, root);
      entries.push_back({ item.Name, "data_set", bodyJSON });
    }
    return entries;
  }

  /// Write a multi-dataset (PDC) collection: each item's partitions are
  /// written under the item name as a variable group prefix, and a single
  /// datasets[] schema (with optional assembly) is emitted once.
  void DoWriteCollection(const std::vector<CollectionItem>& items, const AssemblyNode* assembly)
  {
    if (!this->InStep)
    {
      throw std::logic_error("BeginStep() must be called before Write().");
    }
    if (this->CurrentWriteMode == WriteMode::DataSet ||
        this->CurrentWriteMode == WriteMode::CellGrid)
    {
      throw std::runtime_error("FidesWriter: cannot mix WriteCollection with vtkDataSet "
                               "or vtkCellGrid writes on the same engine.");
    }

    // Each item's name becomes its ADIOS variable group prefix; duplicates
    // would silently overwrite the first item's variables. Reject early
    // with a clear error.
    {
      std::string error;
      std::set<std::string> seenNames;
      for (const auto& item : items)
      {
        if (!seenNames.insert(item.Name).second)
        {
          error = "WriteCollection: duplicate item name '" + item.Name +
            "'. Each item in a collection must have a unique name.";
          break;
        }
      }
      this->ThrowIfAnyRankFailed(error,
                                 "WriteCollection: duplicate item name on another MPI rank.");
    }

    // Cross-rank consensus on the collection structure. The per-item loop
    // below makes collective calls (ComputeGlobalBlockInfo and the Puts
    // inside Write*), so any disagreement on item count would deadlock.
    // Disagreement on names or order is silent corruption: each rank
    // would route Puts under a different ADIOS variable group prefix at
    // the same loop index. VTK's PDC contract is that the outer
    // structure (count, names, order) is identical across ranks, but
    // VTK doesn't enforce this and the lower-level WriteCollection API
    // accepts arbitrary item vectors; verify it here. Both values are
    // packed into one Allreduce(MIN)/(MAX) pair to keep this two
    // collectives total.
    {
      std::string concat;
      for (const auto& item : items)
      {
        concat += item.Name;
        concat += '\0'; // separator makes the hash sensitive to order
      }
      size_t local[2] = { items.size(), std::hash<std::string>{}(concat) };
      size_t mins[2] = { local[0], local[1] };
      size_t maxs[2] = { local[0], local[1] };
      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(local, mins, 2, FIDES_MPI_SIZE_T, MPI_MIN, this->Comm));
      FIDES_SAFE_MPI(this->Comm,
                     MPI_Allreduce(local, maxs, 2, FIDES_MPI_SIZE_T, MPI_MAX, this->Comm));
      if (mins[0] != maxs[0])
      {
        throw std::runtime_error(
          "WriteCollection: item count differs across ranks (min=" + std::to_string(mins[0]) +
          ", max=" + std::to_string(maxs[0]) +
          "). vtkPartitionedDataSetCollection structure must be identical on all ranks.");
      }
      if (mins[1] != maxs[1])
      {
        throw std::runtime_error(
          "WriteCollection: item names or order differ across ranks. "
          "vtkPartitionedDataSetCollection items must be identically named and "
          "ordered on all ranks.");
      }
    }

    this->CurrentWriteMode = WriteMode::Collection;

    for (size_t idx = 0; idx < items.size(); ++idx)
    {
      const auto& item = items[idx];
      const auto& partitions = item.Partitions;
      this->ItemPrefix = item.Name;

      for (const auto& p : partitions)
      {
        ValidatePartitionInfo(p);
      }
      if (!partitions.empty())
      {
        auto coordType = partitions[0].Coordinates;
        auto cellType = partitions[0].Cells;
        for (size_t i = 1; i < partitions.size(); ++i)
        {
          if (partitions[i].Coordinates != coordType || partitions[i].Cells != cellType)
          {
            throw std::runtime_error("All partitions of dataset '" + item.Name +
                                     "' must share CoordType and CellType.");
          }
        }
      }

      this->ComputeGlobalBlockInfo(partitions);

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

      if (this->DefinedItemPrefixes.insert(item.Name).second)
      {
        this->DefineVariables(partitions);
      }
      this->WriteCoordinates(partitions);
      this->WriteCells(partitions);
      this->WriteFields(partitions);
    }
    this->ItemPrefix.clear();

    // Emit the datasets[] schema once (attributes are write-once). Every
    // rank defines the same schema, built from what the ranks agreed on.
    if (!this->CollectionSchemaWritten)
    {
      std::string schema = GenerateCollectionSchemaJSON(
        this->BuildCollectionSchemaEntries(items), this->TimeEverSet, assembly);
      this->IO.DefineAttribute<std::string>("fides/schema", schema);
      this->IO.DefineAttribute<std::string>("Fides_Data_Model", "collection");
      this->CollectionSchemaWritten = true;
    }

    this->PutTime();
    this->Engine.PerformPuts();
  }

  void DoWriteCellGrid(const std::vector<CellGridPartitionInfo>& partitions)
  {
    if (!this->InStep)
    {
      throw std::logic_error("BeginStep() must be called before Write().");
    }
    if (this->CurrentWriteMode == WriteMode::DataSet ||
        this->CurrentWriteMode == WriteMode::Collection)
    {
      throw std::runtime_error("FidesWriter: cannot mix vtkCellGrid writes with "
                               "vtkDataSet or WriteCollection on the same engine.");
    }

    CellGridPartitions local;
    this->ThrowIfAnyRankFailed(this->PrepareCellGridPartitions(partitions, "Cell grid", local),
                               "Cell grid: invalid partitions on another MPI rank.");
    this->CurrentWriteMode = WriteMode::CellGrid;

    // The first step with data on any rank defines the schema, the ADIOS2
    // attributes and the variables. Attributes are file-scope so they only
    // get written once.
    if (!this->VariablesDefined)
    {
      if (this->AgreeOnCellGridStructure(local, "Cell grid", this->CellGridAgreed))
      {
        this->IO.DefineAttribute<std::string>("fides/schema",
                                              GenerateCellGridSchemaJSON(this->CellGridAgreed,
                                                                         this->StaticCellAttributes,
                                                                         this->TimeEverSet));
        this->IO.DefineAttribute<std::string>("Fides_Data_Model", "cell_grid");
        this->DefineCellGridAttributes(this->CellGridAgreed.CellTypes,
                                       this->CellGridAgreed.AdiosAttributes);
        this->DefineCellGridVariables(this->CellGridAgreed);
        this->VariablesDefined = true;
        this->CheckStaticPartitionCount(
          local, this->CellGridAgreed, true, this->CellGridPartitionCount, "Cell grid");
      }
    }
    else
    {
      this->CheckCellGridStructure(local, this->CellGridAgreed, "Cell grid");
      this->CheckStaticPartitionCount(
        local, this->CellGridAgreed, false, this->CellGridPartitionCount, "Cell grid");
    }

    this->PutCellGridVariables(local);
    this->PutTime();
    this->Engine.PerformPuts();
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
  bool VariablesDefined = false;
  // Multi-dataset (PDC) write state: which item prefixes have had their
  // variables defined, and whether the collection schema was emitted.
  std::set<std::string> DefinedItemPrefixes;
  bool CollectionSchemaWritten = false;
  // Cell-grid structure agreed on when the variables were defined.
  CellGridStructure CellGridAgreed;
  // Cell attributes the schema marks static, and the partition counts
  // (over all ranks) they were first written with.
  std::set<std::string> StaticCellAttributes;
  size_t CellGridPartitionCount = 0;
  bool CloseCalled = false;
  bool InStep = false;

  /// Once one Write overload has been called the engine is locked into
  /// that kind for its lifetime; the schema and variable definitions
  /// would otherwise diverge across steps.
  enum class WriteMode
  {
    Unset,
    DataSet,
    CellGrid,
    Collection
  };
  WriteMode CurrentWriteMode = WriteMode::Unset;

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
  size_t GlobalVertsPerCell = 0;
  CellShape GlobalCellShape = CellShape::Triangle;

  // Explicit unstructured-specific
  size_t TotalExplicitCells = 0;
  size_t TotalExplicitConns = 0;
  size_t CellOffset = 0;

  // Polydata-specific. One (offsets, connectivity) stream per vtkPolyData
  // cell-array role. Empty roles -- those with zero global cells across
  // all ranks -- get no ADIOS2 variable defined.
  struct PolyDataRoleTotals
  {
    std::string Name;        // "verts", "lines", "polys", "strips"
    size_t LocalOffsets = 0; // this rank's offsets-array contribution
    size_t LocalConn = 0;    // this rank's connectivity-array contribution
    size_t TotalOffsets = 0; // global offsets count summed across ranks
    size_t TotalConn = 0;    // global connectivity count summed across ranks
    size_t OffsetsRankStart = 0;
    size_t ConnRankStart = 0;
    DataType OffsetsType = DataType::Int64;
    DataType ConnType = DataType::Int64;
  };
  std::array<PolyDataRoleTotals, 4> PolyDataRoles = {
    PolyDataRoleTotals{ "verts", 0, 0, 0, 0, 0, 0, DataType::Int64, DataType::Int64 },
    PolyDataRoleTotals{ "lines", 0, 0, 0, 0, 0, 0, DataType::Int64, DataType::Int64 },
    PolyDataRoleTotals{ "polys", 0, 0, 0, 0, 0, 0, DataType::Int64, DataType::Int64 },
    PolyDataRoleTotals{ "strips", 0, 0, 0, 0, 0, 0, DataType::Int64, DataType::Int64 }
  };

  // Buffers for uniform/rectilinear writes
  std::vector<size_t> DimsBuffer;
  std::vector<double> OriginsBuffer;
  std::vector<double> SpacingsBuffer;
  std::vector<int64_t> StartBuffer;

  // Field variable names
  std::vector<std::string> PointFieldNames;
  std::vector<std::string> CellFieldNames;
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
  if (this->PImpl && this->PImpl->EngineOpen && !this->PImpl->CloseCalled)
  {
    if (this->PImpl->InStep)
    {
      this->PImpl->Engine.EndStep();
      this->PImpl->InStep = false;
    }
    this->PImpl->Engine.Close();
    this->PImpl->CloseCalled = true;
  }
}

void FidesWriter::BeginStep()
{
  this->PImpl->EnsureEngineOpen();
  this->PImpl->Engine.BeginStep();
  this->PImpl->InStep = true;
}

FidesWriter::WriteKind FidesWriter::NegotiateWriteKind(WriteKind local)
{
  return this->PImpl->NegotiateWriteKind(local);
}

void FidesWriter::Write(const std::vector<PartitionInfo>& partitions)
{
  this->PImpl->DoWrite(partitions);
}

void FidesWriter::Write(const std::vector<CellGridPartitionInfo>& partitions)
{
  this->PImpl->DoWriteCellGrid(partitions);
}

void FidesWriter::WriteCollection(const std::vector<CollectionItem>& items,
                                  const AssemblyNode* assembly)
{
  this->PImpl->DoWriteCollection(items, assembly);
}

void FidesWriter::EndStep()
{
  this->PImpl->Engine.EndStep();
  this->PImpl->InStep = false;
}

void FidesWriter::Close()
{
  if (this->PImpl->InStep)
  {
    throw std::logic_error("EndStep() must be called before Close().");
  }
  if (this->PImpl->EngineOpen && !this->PImpl->CloseCalled)
  {
    this->PImpl->Engine.Close();
    this->PImpl->CloseCalled = true;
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
  this->PImpl->TimeEverSet = true;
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
  std::set<std::string> noFilter;
  return GenerateSchemaJSON(partitions[0], noFilter, false, true);
}

} // namespace fides
