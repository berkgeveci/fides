//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DataModel_H_
#define fides_datamodel_DataModel_H_

#include <fides/DataSource.h>
#include <fides/OutputBuilder.h>

#include <conduit.hpp>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
// clang-format on

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace fides
{
namespace datamodel
{

using DataSourceType = fides::io::DataSource;
using DataSourcesType = std::unordered_map<std::string, std::shared_ptr<DataSourceType>>;

class UnitPartitioning;

/// Transfer the tree under \c src into \c dst without copying bulk data.
/// Leaves bound through OutputBuilder::BindBuffer stay external views of
/// the same memory (their lifetime is held by the builder); owned leaves
/// (type strings, dims triples, flags) are copied. Children of \c src are
/// merged into \c dst in order, so \c dst may already carry children
/// (e.g. a field's \c name and \c association) that then precede them.
void MoveNodeInto(const conduit::Node& src, conduit::Node& dst);

/// Set an int64[3] / float64[3] leaf (dims, origin, spacing, start).
void SetInt64Triple(conduit::Node& node, const int64_t v[3]);
void SetDoubleTriple(conduit::Node& node, const double v[3]);

/// \brief Superclass for all data model classes.
///
/// Data model classes represent different structures that reside
/// in a dataset and that are mapped to different variables
/// read by data sources. This class provides common basic functionality
/// to all data model objects. These can be overriden by subclasses.
struct DataModelBase
{
  DataModelBase() = default;
  DataModelBase(const DataModelBase& other)
  {
    if (this != &other)
    {
      this->ObjectName = other.ObjectName;
      this->DataSourceName = other.DataSourceName;
      this->VariableName = other.VariableName;
      this->IsStatic = other.IsStatic;
      this->Partitioning = other.Partitioning;
    }
  }

  virtual ~DataModelBase() = default;

  class ReadCacheKey
  {
  public:
    ReadCacheKey(const fides::metadata::MetaData& selections,
                 bool isStatic,
                 fides::io::IsVector isItVector);

    bool operator==(const ReadCacheKey& other) const;

  private:
    ReadCacheKey() = delete;

    std::optional<std::vector<size_t>> BlockSelection;
    std::optional<size_t> StepSelection;
    std::optional<std::string> GroupSelection;

    bool ReadAsMultiBlock = false;
    fides::io::IsVector IsVector = fides::io::IsVector::Auto;
  };

  /// Perform basic parsing of the JSON object, filling in
  /// common data members such as the data source and variable
  /// name.
  virtual void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources);

  std::string ObjectName = "";
  std::string DataSourceName = "";
  std::string VariableName = "";
  // Is the variable time dependent or static.
  bool IsStatic = false;

  /// Whether the data source holds the variable this object reads in the
  /// step a read with \c selections is for: the selected step by random
  /// access, the current one when reading step by step, and for a static
  /// object the first step that holds it (any step). Block selections are
  /// ignored. A static object whose read with \c selections is already
  /// cached (\c HasCachedRead) holds it in any step, as the steps after the
  /// one it was read in use the cached value. An object that reads no
  /// variable of its own, or whose source cannot tell, says true, and its
  /// read decides. Used for \c "optional": true entries, which may only be
  /// absent, never fail.
  virtual bool HasVariable(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const fides::metadata::MetaData& selections);

  /// Whether a static object already holds, from an earlier read, what a
  /// read with \c selections returns: the cache of \c ReadSelf or of a
  /// value, for the same group and block selections.
  virtual bool HasCachedRead(const std::unordered_map<std::string, std::string>& paths,
                             DataSourcesType& sources,
                             const fides::metadata::MetaData& selections);

  /// The data model's \c partitioning (Partitioning.h), when it declares
  /// one: the data model sets it on every component after parsing them.
  /// Components that hold others pass it on.
  virtual void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
  {
    this->Partitioning = partitioning;
  }
  std::shared_ptr<UnitPartitioning> Partitioning;

protected:
  std::string FindDataSource(const rapidjson::Value& dataModel, DataSourcesType& sources) const;

  // Data reading usually happens through this method, which works
  // with the data source. This also handles data caching for static
  // variables. RawArray caching works naturally via shared_ptr refcounting.
  std::vector<fides::RawArray> ReadSelf(const std::unordered_map<std::string, std::string>& paths,
                                        DataSourcesType& sources,
                                        const fides::metadata::MetaData& selections,
                                        fides::io::IsVector isItVector = fides::io::IsVector::Auto);

  std::vector<fides::RawArray> Cache;
  std::optional<ReadCacheKey> CacheKey;
};

template <typename T>
T GetRawArrayValueAs(const fides::RawArray& raw, size_t index)
{
  switch (raw.Type)
  {
    case fides::DataType::Float64:
      return static_cast<T>(raw.GetValue<double>(index));
    case fides::DataType::Float32:
      return static_cast<T>(raw.GetValue<float>(index));
    case fides::DataType::Int8:
      return static_cast<T>(raw.GetValue<int8_t>(index));
    case fides::DataType::Int16:
      return static_cast<T>(raw.GetValue<int16_t>(index));
    case fides::DataType::Int32:
      return static_cast<T>(raw.GetValue<int32_t>(index));
    case fides::DataType::Int64:
      return static_cast<T>(raw.GetValue<int64_t>(index));
    case fides::DataType::UInt8:
      return static_cast<T>(raw.GetValue<uint8_t>(index));
    case fides::DataType::UInt16:
      return static_cast<T>(raw.GetValue<uint16_t>(index));
    case fides::DataType::UInt32:
      return static_cast<T>(raw.GetValue<uint32_t>(index));
    case fides::DataType::UInt64:
      return static_cast<T>(raw.GetValue<uint64_t>(index));
    default:
      throw std::runtime_error("GetRawArrayValueAs: unsupported data type");
  }
}
}
}

#endif
