//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_Custom_H_
#define fides_datamodel_Custom_H_

#include <fides/internal/Array.h>
#include <fides/internal/CellSet.h>

#include <memory>
#include <set>
#include <string>
#include <vector>

namespace fides
{
namespace datamodel
{

/// \brief A custom object of the data model: named arrays and values passed
/// into the IR unchanged, under a type tag that only the consumer knows.
///
/// \code
///   { "name": "fides/xgc",
///     "arrays": { "rz_values": { "array_type": "basic", ... } },
///     "values": { "is_cylindrical": false,
///                 "delta_phi": { "source": "scalar", ..., "optional": true } } }
/// \endcode
///
/// Each partition gets one node with \c type set to \c name, every array
/// bound under its key (with its \c _num_components and \c _units siblings
/// renamed after the key), and every value. An array with one block is
/// bound in every partition. A value is a JSON constant (a boolean becomes
/// uint8, an integer int64, a number float64, a string a string) or a Value
/// object read from the data. Arrays and values marked \c "optional": true
/// are left out when they cannot be read. The name must be namespaced
/// ("fides/xgc"): built-in IR types never contain a '/', which is how
/// consumers tell custom types apart (fides::IsCustomType).
class CustomObject
{
public:
  CustomObject();
  ~CustomObject();

  /// \c json has name, arrays and values, and \c typeKey ("array_type",
  /// "cell_set_type") when it is given: any other key is refused.
  void ProcessJSON(const rapidjson::Value& json,
                   DataSourcesType& sources,
                   const std::string& objectName,
                   const std::string& typeKey = std::string());

  const std::string& GetName() const { return this->Name; }

  void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning);

  /// Appends one node per partition to \c blocks.
  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks);

  /// The number of partitions: the partitioning's, or the most blocks of
  /// any array (at least one).
  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName);

  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>& paths,
                                      DataSourcesType& sources);

private:
  struct ArrayEntry;
  struct ValueEntry;
  void ReadValues(const std::unordered_map<std::string, std::string>& paths,
                  DataSourcesType& sources,
                  const fides::metadata::MetaData& selections,
                  conduit::Node& values);

  std::string Name;
  std::string ObjectName;
  std::vector<std::unique_ptr<ArrayEntry>> Arrays;
  std::vector<std::unique_ptr<ValueEntry>> Values;
  std::shared_ptr<UnitPartitioning> Partitioning;
};

/// \brief \c "array_type": "custom": a coordinate system of a custom type.
struct ArrayCustom : public ArrayBase
{
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName = "") override;

  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>& paths,
                                      DataSourcesType& sources) override;

  void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning) override;

private:
  CustomObject Custom;
};

/// \brief \c "cell_set_type": "custom": a cell set of a custom type.
struct CellSetCustom : public CellSetBase
{
  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources) override;

  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            OutputBuilder& builder,
            conduit::Node& blocks) override;

  void SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning) override;

private:
  CustomObject Custom;
};

}
}

#endif
