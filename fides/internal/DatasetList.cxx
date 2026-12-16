//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/DatasetList.h>

#include <stdexcept>

namespace fides
{
namespace datamodel
{
namespace datasets
{

namespace
{

void Copy(const rapidjson::Value& from,
          rapidjson::Value& to,
          const std::string& name,
          rapidjson::Document::AllocatorType& alloc)
{
  if (from.IsString())
  {
    std::string s = from.GetString();
    const std::string key = "{dataset}";
    for (size_t at = s.find(key); at != std::string::npos; at = s.find(key, at + name.size()))
    {
      s.replace(at, key.size(), name);
    }
    to.SetString(s.c_str(), static_cast<rapidjson::SizeType>(s.size()), alloc);
  }
  else if (from.IsObject())
  {
    to.SetObject();
    for (auto it = from.MemberBegin(); it != from.MemberEnd(); ++it)
    {
      rapidjson::Value key(it->name, alloc);
      rapidjson::Value value;
      Copy(it->value, value, name, alloc);
      to.AddMember(key, value, alloc);
    }
  }
  else if (from.IsArray())
  {
    to.SetArray();
    for (const auto& item : from.GetArray())
    {
      rapidjson::Value value;
      Copy(item, value, name, alloc);
      to.PushBack(value, alloc);
    }
  }
  else
  {
    to.CopyFrom(from, alloc);
  }
}

/// Whether \c node's children are named 0, 1, ... (a flattened list).
bool IndexedChildren(const conduit::Node& node)
{
  if (!node.dtype().is_object() || node.number_of_children() == 0)
  {
    return false;
  }
  for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
  {
    if (!node.has_child(std::to_string(i)))
    {
      return false;
    }
  }
  return true;
}

void FromNode(const conduit::Node& node,
              rapidjson::Value& out,
              rapidjson::Document::AllocatorType& alloc)
{
  if (node.dtype().is_list() || IndexedChildren(node))
  {
    out.SetArray();
    for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
    {
      const conduit::Node& child = node.dtype().is_list() ? node.child(i) : node[std::to_string(i)];
      rapidjson::Value value;
      FromNode(child, value, alloc);
      out.PushBack(value, alloc);
    }
  }
  else if (node.dtype().is_object())
  {
    out.SetObject();
    for (const auto& name : node.child_names())
    {
      rapidjson::Value key(name.c_str(), static_cast<rapidjson::SizeType>(name.size()), alloc);
      rapidjson::Value value;
      FromNode(node[name], value, alloc);
      out.AddMember(key, value, alloc);
    }
  }
  else if (node.dtype().is_string())
  {
    const std::string s = node.as_string();
    out.SetString(s.c_str(), static_cast<rapidjson::SizeType>(s.size()), alloc);
  }
  else if (node.dtype().is_number())
  {
    // Numbers as int64 or float64, one value or an array of them.
    const bool integer = node.dtype().is_integer();
    conduit::Node wide;
    if (integer)
    {
      node.to_int64_array(wide);
    }
    else
    {
      node.to_float64_array(wide);
    }
    auto at = [&](conduit::index_t i) {
      rapidjson::Value v;
      if (integer)
      {
        v.SetInt64(wide.as_int64_array()[i]);
      }
      else
      {
        v.SetDouble(wide.as_float64_array()[i]);
      }
      return v;
    };
    const conduit::index_t n = node.dtype().number_of_elements();
    if (n == 1)
    {
      out = at(0);
    }
    else
    {
      out.SetArray();
      for (conduit::index_t i = 0; i < n; ++i)
      {
        rapidjson::Value v = at(i);
        out.PushBack(v, alloc);
      }
    }
  }
  else
  {
    out.SetNull();
  }
}

}

bool IsPointer(const rapidjson::Value& value)
{
  if (!value.IsObject() || !value.HasMember("attribute") || !value["attribute"].IsString())
  {
    return false;
  }
  return value.MemberCount() == 1 ||
    (value.MemberCount() == 2 && value.HasMember("data_source") && value["data_source"].IsString());
}

std::shared_ptr<rapidjson::Document> Expand(const rapidjson::Value& value, const std::string& name)
{
  auto doc = std::make_shared<rapidjson::Document>();
  Copy(value, *doc, name, doc->GetAllocator());
  return doc;
}

std::shared_ptr<rapidjson::Document> ToJson(const conduit::Node& node)
{
  auto doc = std::make_shared<rapidjson::Document>();
  FromNode(node, *doc, doc->GetAllocator());
  return doc;
}

std::vector<std::string> NamesOf(const conduit::Node& node, const std::string& where)
{
  std::vector<std::string> names;
  if (node.dtype().is_string())
  {
    names.push_back(node.as_string());
    return names;
  }
  if (node.dtype().is_list() || IndexedChildren(node))
  {
    for (conduit::index_t i = 0; i < node.number_of_children(); ++i)
    {
      const conduit::Node& child = node.dtype().is_list() ? node.child(i) : node[std::to_string(i)];
      if (!child.dtype().is_string())
      {
        throw std::runtime_error(where + ": must be a list of dataset names.");
      }
      names.push_back(child.as_string());
    }
    return names;
  }
  throw std::runtime_error(where + ": must be a list of dataset names.");
}

std::vector<std::string> NamesOf(const rapidjson::Value& value, const std::string& where)
{
  std::vector<std::string> names;
  if (!value.IsArray())
  {
    throw std::runtime_error(where + ": must be a list of dataset names, or a pointer to one.");
  }
  for (const auto& item : value.GetArray())
  {
    if (!item.IsString())
    {
      throw std::runtime_error(where + ": must be a list of dataset names.");
    }
    names.emplace_back(item.GetString());
  }
  return names;
}

}
}
}
