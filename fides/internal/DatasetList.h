//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DatasetList_H_
#define fides_datamodel_DatasetList_H_

#include <conduit.hpp>

#include <memory>
#include <string>
#include <vector>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
// clang-format on

namespace fides
{
namespace datamodel
{
namespace datasets
{

/// Helpers for a `datasets` list described in the data: a group of datasets
/// whose names are in the data (`{name, names, each}`, the `each` entry a
/// template), or the entries themselves (`{"attribute": path}`).

/// Whether \c value is a pointer into the data: `{"attribute": path}`, with
/// an optional `data_source`.
bool IsPointer(const rapidjson::Value& value);

/// A copy of \c value with every `{dataset}` in its strings replaced by
/// \c name.
std::shared_ptr<rapidjson::Document> Expand(const rapidjson::Value& value, const std::string& name);

/// \c node (an attribute tree) as JSON: an object whose children are named
/// 0, 1, ... is an array, as a list is.
std::shared_ptr<rapidjson::Document> ToJson(const conduit::Node& node);

/// The names a group lists: a string, a list of strings, or an object of
/// them named 0, 1, ...
std::vector<std::string> NamesOf(const conduit::Node& node, const std::string& where);

/// The same, from the schema: an array of strings.
std::vector<std::string> NamesOf(const rapidjson::Value& value, const std::string& where);

}
}
}

#endif
