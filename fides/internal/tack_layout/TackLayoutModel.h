//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_tack_layout_TackLayoutModel_H_
#define fides_datamodel_tack_layout_TackLayoutModel_H_

#include <fides/internal/DataObjectModel.h>

#include <conduit.hpp>

#include <memory>
#include <string>
#include <vector>

namespace fides
{
namespace datamodel
{

/// The arrays of static parts, kept from the read that first needed them.
struct TackLayoutStatic;

/// \brief The tack layout: a data set described by its geometry, cells and
/// fields (docs/dev/tack-layout.md).
///
/// Selected by a schema body that has \c geometry, \c cells and \c fields;
/// there is no keyword for it. The schema says what is the same from run to
/// run and points, with `{"attribute": "path"}`, to what the data holds:
/// a block list, an order, a list of variable names. Everything is resolved
/// when the data is read, so the attributes may change from step to step.
///
/// The model lives in fides/internal/tack_layout/ on its own, apart from the
/// regular data model (DataSetModel), so that it can replace it.
struct TackLayoutModel : public DataObjectModel
{
  TackLayoutModel();
  ~TackLayoutModel() override;

  void ProcessJSON(const rapidjson::Value& root, DataSourcesType& sources) override;

  size_t GetNumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                           DataSourcesType& sources,
                           const std::string& groupName) override;

  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>& paths,
                                      DataSourcesType& sources) override;

  std::vector<fides::metadata::FieldInformation> CollectFieldInformation(
    std::shared_ptr<fides::predefined::InternalMetadataSource>& metadataSource,
    DataSourcesType& sources) override;

  /// A field is chosen by name: its space says where its values are.
  bool SelectsFieldsByName() const override { return true; }

  void Read(const std::unordered_map<std::string, std::string>& paths,
            DataSourcesType& sources,
            const fides::metadata::MetaData& selections,
            fides::OutputBuilder& builder,
            conduit::Node& item) override;

  /// The body's geometry, cells and fields, as the schema gives them
  /// (pointers unresolved).
  conduit::Node Schema;

  /// The data source a part reads from when it names none: the first one
  /// the schema lists.
  std::string DefaultSource;

  /// The fields found by the last read or block count (their names and
  /// families), for metadata when the schema points to them.
  std::vector<fides::metadata::FieldInformation> KnownFields;

  /// The static parts' arrays (copies), read once and shared by later reads.
  std::unique_ptr<TackLayoutStatic> Static;
};

}
}

#endif
