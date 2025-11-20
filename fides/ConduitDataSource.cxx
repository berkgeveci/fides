//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/ConduitDataSource.h>
#include <fides/ConduitNodeRegistry.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/Storage.h>

#include <algorithm>
#include <numeric>

#include <iostream>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

namespace
{
enum class ConduitNodeType
{
  Shape,
  Data,
  DataType,
  Dimensions,
  Attributes,
};

std::string GetConduitPath(ConduitNodeType nodeType,
                           const std::string& varName,
                           const std::shared_ptr<rapidjson::Document> doc)
{
  std::string key;
  std::string defaultPath;

  switch (nodeType)
  {
    case ConduitNodeType::Shape:
      key = "shape_path";
      defaultPath = "variables/" + varName + "/shape";
      break;
    case ConduitNodeType::Data:
      key = "data_path";
      defaultPath = "variables/" + varName + "/data";
      break;
    case ConduitNodeType::DataType:
      key = "dtype_path";
      defaultPath = "variables/" + varName + "/dtype";
      break;
    case ConduitNodeType::Dimensions:
      key = "dimensions_path";
      defaultPath = "variables/" + varName + "/dimensions";
      break;
    case ConduitNodeType::Attributes:
      key = "attributes_path";
      defaultPath = "variables/" + varName + "/attributes";
      break;
    default:
      throw std::runtime_error("Unrecognized conduit node type");
      break;
  }

  auto m = doc->GetObject().begin();
  const auto root = m->value.GetObject();

  if (root.HasMember("variables"))
  {
    auto& val = root["variables"];
    if (val.IsObject() && val.HasMember(varName.c_str()))
    {
      auto& vargroup = val[varName.c_str()];
      if (vargroup.IsObject() && vargroup.HasMember(key.c_str()) &&
          vargroup[key.c_str()].IsString())
      {
        return vargroup[key.c_str()].GetString();
      }
    }
  }

  return defaultPath;
}
}


namespace fides
{
namespace io
{

class ConduitDataSource::InternalImpl
{
public:
  std::shared_ptr<conduit::Node> Node;
  std::string token;
};

ConduitDataSource::ConduitDataSource()
  : Internals(std::make_unique<InternalImpl>())
{
#ifdef FIDES_USE_MPI
  this->Comm = MPI_COMM_WORLD;
#endif
}

#ifdef FIDES_USE_MPI
ConduitDataSource::ConduitDataSource(MPI_Comm comm)
  : Internals(std::make_unique<InternalImpl>())
{
  this->Comm = comm;
}
#endif

ConduitDataSource::~ConduitDataSource() {}

void ConduitDataSource::SetDataSourceParameters(const DataSourceParams& params)
{
  // TODO SetDataSourceParameters
  throw std::runtime_error("SetDataSourceParameters not implemented");
}

void ConduitDataSource::OpenSource(const std::unordered_map<std::string, std::string>& tokens,
                                   const std::string& dataSourceName,
                                   bool useMPI /* = true */)
{
  this->OpenSource(tokens.at(dataSourceName), useMPI);
}

void ConduitDataSource::OpenSource(const std::string& token, bool useMPI /* = true */)
{
  // This gets called by everyone, but the results should never change, so just do it once
  if (this->Internals->Node == nullptr)
  {
    std::cout << "OpenSource(token=" << token << ")" << std::endl;

    this->Internals->token = token;

    // Retrieve the conduit node from the registry and store for other methods
    this->Internals->Node = fides::io::ConduitNodeRegistry::Instance().Get(token);

    std::cout << "ConduitDataSource got the node:" << std::endl;
    this->Internals->Node->print();
    std::cout << std::endl;
  }
}

void ConduitDataSource::Close()
{
  // Probably nothing TODO?
}

void ConduitDataSource::Refresh()
{
  // Probably nothing TODO?
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetVariableDimensions(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO: use selections
  std::string shapePath = GetConduitPath(ConduitNodeType::Shape, varName, this->SchemaDocument);

  conduit::Node& n = *this->Internals->Node;

  if (!n.has_path(shapePath))
  {
    throw std::runtime_error("Missing expected shape node " + shapePath + " for variable " +
                             varName);
  }

  std::vector<size_t> dimensions; // expects [dim0, dim1, ..., start0, start1, ...]

  conduit::Node& nodeShape = n[shapePath];
  if (nodeShape.dtype().is_empty())
  {
    return std::vector<viskores::cont::UnknownArrayHandle>();
  }

  conduit::int64* shape = nodeShape.value();
  for (int i = 0; i < nodeShape.dtype().number_of_elements(); ++i)
  {
    dimensions.push_back(static_cast<size_t>(shape[i]));
  }
  for (int i = 0; i < nodeShape.dtype().number_of_elements(); ++i)
  {
    dimensions.push_back(0); // start is always 0 for conduit
  }

  std::vector<viskores::cont::UnknownArrayHandle> arrays;
  arrays.push_back(viskores::cont::make_ArrayHandle(dimensions, viskores::CopyFlag::On));
  return arrays;
}

#define conduitTemplateMacro(call) \
  switch (conduitType[0])          \
  {                                \
    case 'i':                      \
    {                              \
      using conduit_TT = int64_t;  \
      return call;                 \
      break;                       \
    }                              \
    case 'u':                      \
    {                              \
      using conduit_TT = uint64_t; \
      return call;                 \
      break;                       \
    }                              \
    case 'f':                      \
    {                              \
      using conduit_TT = double;   \
      return call;                 \
      break;                       \
    }                              \
  }

#define fidesTemplateMacro(call)                 \
  switch (type[0])                               \
  {                                              \
    case 'c':                                    \
    {                                            \
      using fides_TT = char;                     \
      conduitTemplateMacro(call);                \
      break;                                     \
    }                                            \
    case 'f':                                    \
    {                                            \
      if (type == "float32")                     \
      {                                          \
        using fides_TT = float;                  \
        conduitTemplateMacro(call);              \
        break;                                   \
      }                                          \
      if (type == "float64")                     \
      {                                          \
        using fides_TT = double;                 \
        conduitTemplateMacro(call);              \
        break;                                   \
      }                                          \
      using fides_TT = float;                    \
      conduitTemplateMacro(call);                \
      break;                                     \
    }                                            \
    case 'd':                                    \
    {                                            \
      using fides_TT = double;                   \
      conduitTemplateMacro(call);                \
      break;                                     \
    }                                            \
    case 'i':                                    \
      if (type == "int")                         \
      {                                          \
        using fides_TT = int;                    \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int8_t")                 \
      {                                          \
        using fides_TT = int8_t;                 \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int16_t")                \
      {                                          \
        using fides_TT = int16_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int32_t")                \
      {                                          \
        using fides_TT = int32_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int64_t")                \
      {                                          \
        using fides_TT = int64_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int8")                   \
      {                                          \
        using fides_TT = int8_t;                 \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int16")                  \
      {                                          \
        using fides_TT = int16_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int32")                  \
      {                                          \
        using fides_TT = int32_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "int64")                  \
      {                                          \
        using fides_TT = int64_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      break;                                     \
    case 'l':                                    \
      if (type == "long long int")               \
      {                                          \
        using fides_TT = long long int;          \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "long int")               \
      {                                          \
        using fides_TT = long int;               \
        conduitTemplateMacro(call);              \
      }                                          \
      break;                                     \
    case 's':                                    \
      if (type == "short")                       \
      {                                          \
        using fides_TT = short;                  \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "signed char")            \
      {                                          \
        using fides_TT = signed char;            \
        conduitTemplateMacro(call);              \
      }                                          \
      break;                                     \
    case 'u':                                    \
      if (type == "unsigned char")               \
      {                                          \
        using fides_TT = unsigned char;          \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "unsigned int")           \
      {                                          \
        using fides_TT = unsigned int;           \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "unsigned long int")      \
      {                                          \
        using fides_TT = unsigned long int;      \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "unsigned long long int") \
      {                                          \
        using fides_TT = unsigned long long int; \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint8_t")                \
      {                                          \
        using fides_TT = uint8_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint16_t")               \
      {                                          \
        using fides_TT = uint16_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint32_t")               \
      {                                          \
        using fides_TT = uint32_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint64_t")               \
      {                                          \
        using fides_TT = uint64_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint8")                  \
      {                                          \
        using fides_TT = uint8_t;                \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint16")                 \
      {                                          \
        using fides_TT = uint16_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint32")                 \
      {                                          \
        using fides_TT = uint32_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      else if (type == "uint64")                 \
      {                                          \
        using fides_TT = uint64_t;               \
        conduitTemplateMacro(call);              \
      }                                          \
      break;                                     \
  }


template <typename ConduitType, typename VariableType>
std::vector<viskores::cont::UnknownArrayHandle> GetScalarVariableInternal(
  const std::string& varName,
  conduit::Node& root,
  const std::string& dataPath,
  const fides::metadata::MetaData& selections)
{
  conduit::Node& nodeData = root[dataPath];
  const std::string& type = nodeData.dtype().name();

  viskores::cont::ArrayHandleBasic<VariableType> basicArray;
  const ConduitType* vecData = nodeData.value();
  const VariableType vecDataCast = static_cast<VariableType>(*vecData);
  basicArray = viskores::cont::make_ArrayHandle(&vecDataCast, 1, viskores::CopyFlag::On);

  return std::vector<viskores::cont::UnknownArrayHandle>{ basicArray };
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetScalarVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO GetScalarVariable
  conduit::Node& n = (*this->Internals->Node);
  std::string dataPath = GetConduitPath(ConduitNodeType::Data, varName, this->SchemaDocument);
  std::string dataTypePath =
    GetConduitPath(ConduitNodeType::DataType, varName, this->SchemaDocument);

  if (!n.has_path(dataPath))
  {
    throw std::runtime_error("Missing expected data node " + dataPath + " for variable " + varName);
  }

  if (!n.has_path(dataTypePath))
  {
    throw std::runtime_error("Missing expected dtype node " + dataTypePath + " for variable " +
                             varName);
  }

  conduit::Node& nodeData = n[dataPath];
  conduit::Node& nodeDataType = n[dataTypePath];

  const std::string& conduitType = nodeData.dtype().name();
  const std::string& type = nodeDataType.as_string();

  fidesTemplateMacro(
    (GetScalarVariableInternal<conduit_TT, fides_TT>(varName, n, dataPath, selections)));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::GetTimeArray(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO GetTimeArray
  //   only called when schema json has "step_information"
  throw std::runtime_error("GetTimeArray not implemented");
  std::vector<viskores::cont::UnknownArrayHandle> v;
  return std::move(v);
}

template <typename ConduitType, typename VariableType>
std::vector<viskores::cont::UnknownArrayHandle> ReadVariableInternal(
  const std::string& varName,
  conduit::Node& root,
  const std::string& shapePath,
  const std::string& dataPath,
  const fides::metadata::MetaData& selections,
  IsVector isit)
{
  conduit::Node& nodeShape = root[shapePath];
  std::vector<size_t> shape;
  if (!nodeShape.dtype().is_empty())
  {
    conduit::int64* shapeVal = nodeShape.value();
    shape.assign(shapeVal, shapeVal + nodeShape.dtype().number_of_elements());
  }

  conduit::Node& nodeData = root[dataPath];
  viskores::cont::ArrayHandleBasic<VariableType> basicArray;
  const ConduitType* vecData = nodeData.value();
  if constexpr (std::is_same_v<ConduitType, VariableType>)
  {
    basicArray = viskores::cont::make_ArrayHandle(
      vecData, nodeData.dtype().number_of_elements(), viskores::CopyFlag::Off);
  }
  else
  {
    std::vector<VariableType> vecDataCast(nodeData.dtype().number_of_elements());
    std::transform(vecData,
                   vecData + nodeData.dtype().number_of_elements(),
                   vecDataCast.begin(),
                   [](ConduitType val) { return static_cast<VariableType>(val); });
    basicArray = viskores::cont::make_ArrayHandle(
      vecDataCast.data(), vecDataCast.size(), viskores::CopyFlag::On);
  }

  bool isVector;
  if (isit == IsVector::Auto)
  {
    // If we are in auto mode, assume all 2D variables are
    // vectors. This is the default.
    isVector = shape.size() == 2;
  }
  else
  {
    // Otherwise, use what the data model says.
    isVector = isit == IsVector::Yes;
  }

  std::vector<viskores::cont::UnknownArrayHandle> arrays;

  if (!isVector)
  {
    // Scalar: can be returned as the basic array.
    arrays.push_back(basicArray);
    return arrays;
  }
  else
  {
    // Vector: the last dimension is assumed to be the vector
    // components. Previous dimensions are collapsed together.
    // Need to wrap the data in a runtime vec.
    const size_t nDims = shape.size();
    const viskores::IdComponent nComponents = shape[nDims - 1];
    arrays.push_back(viskores::cont::make_ArrayHandleRuntimeVec(nComponents, basicArray));
    return arrays;
  }
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::ReadVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  IsVector isit)
{
  // TODO ReadVariable
  // TODO: use selections
  std::string shapePath = GetConduitPath(ConduitNodeType::Shape, varName, this->SchemaDocument);
  std::string dataPath = GetConduitPath(ConduitNodeType::Data, varName, this->SchemaDocument);
  std::string dataTypePath =
    GetConduitPath(ConduitNodeType::DataType, varName, this->SchemaDocument);

  conduit::Node& n = (*this->Internals->Node);

  if (!n.has_path(shapePath))
  {
    throw std::runtime_error("Missing expected shape node " + shapePath + " for variable " +
                             varName);
  }

  if (!n.has_path(dataPath))
  {
    throw std::runtime_error("Missing expected data node " + dataPath + " for variable " + varName);
  }

  if (!n.has_path(dataTypePath))
  {
    throw std::runtime_error("Missing expected dtype node " + dataTypePath + " for variable " +
                             varName);
  }

  conduit::Node& nodeData = n[dataPath];
  conduit::Node& nodeDataType = n[dataTypePath];

  const std::string& conduitType = nodeData.dtype().name();
  const std::string& type = nodeDataType.as_string();

  fidesTemplateMacro((
    ReadVariableInternal<conduit_TT, fides_TT>(varName, n, shapePath, dataPath, selections, isit)));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::vector<viskores::cont::UnknownArrayHandle> ConduitDataSource::ReadMultiBlockVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  // TODO ReadMultiBlockVariable
  // Conduit does not have blocks, so just ReadVariable
  return ReadVariable(varName, selections, IsVector::Auto);
}

size_t ConduitDataSource::GetNumberOfBlocks(const std::string& varName)
{
  return this->GetNumberOfBlocks(varName, "");
}

size_t ConduitDataSource::GetNumberOfBlocks(const std::string& varName, const std::string& group)
{
  // TODO GetNumberOfBlocks
  return 1;
}

std::set<std::string> ConduitDataSource::GetGroupNames(const std::string& name) const
{
  // TODO GetGroupNames
  throw std::runtime_error("GetGroupNames not implemented");
  std::set<std::string> s;
  return std::move(s);
}

size_t ConduitDataSource::GetNumberOfSteps()
{
  // TODO GetNumberOfSteps
  //   only called when schema json has "step_information"
  throw std::runtime_error("GetNumberOfSteps not implemented");
  return 1;
}

void ConduitDataSource::DoAllReads()
{
  // TODO DoAllReads
  // Probably nothing to do?
}

StepStatus ConduitDataSource::BeginStep()
{
  // TODO BeginStep
  throw std::runtime_error("BeginStep not implemented");
  return StepStatus::OK;
}

size_t ConduitDataSource::CurrentStep()
{
  // TODO CurrentStep
  // Probably not needed
  throw std::runtime_error("CurrentStep not implemented");
  return 0;
}

void ConduitDataSource::EndStep()
{
  // TODO EndStep
  // Probably not needed
  throw std::runtime_error("EndStep not implemented");
}

std::vector<size_t> ConduitDataSource::GetVariableShape(std::string& varName)
{
  return this->GetVariableShape(varName, "");
}

std::vector<size_t> ConduitDataSource::GetVariableShape(std::string& varName,
                                                        const std::string& group)
{
  // TODO GetVariableShape

  // TODO: handle group properly
  std::string shapePath = GetConduitPath(ConduitNodeType::Shape, varName, this->SchemaDocument);
  conduit::Node& n = (*this->Internals->Node);

  if (!n.has_path(shapePath))
  {
    throw std::runtime_error("Missing expected shape node " + shapePath + " for variable " +
                             varName);
  }

  conduit::Node& nodeShape = n[shapePath];

  std::vector<size_t> shape;
  if (nodeShape.dtype().is_empty())
  {
    return shape;
  }

  conduit::int64* shapeVal = nodeShape.value();
  shape.assign(shapeVal, shapeVal + nodeShape.dtype().number_of_elements());
  return shape;
}

}
}
