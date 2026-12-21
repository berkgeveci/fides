//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/CoordinateSystem.h>

namespace fides
{
namespace datamodel
{

void CoordinateSystem::ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources)
{
  this->Array.reset();
  if (this->ObjectName.empty())
  {
    this->ObjectName = "coordinate_system";
  }
  if (!json.HasMember("array") || !json["array"].IsObject())
  {
    throw std::runtime_error(this->ObjectName + " must provide an array object.");
  }
  this->Array = std::make_shared<fides::datamodel::Array>();
  // The array's messages name the coordinate system: "coordinate_system must
  // provide a data_source", "coordinate_system array 'x' could not be read".
  this->Array->ObjectName = this->ObjectName;
  this->Array->AllowCustom = true;
  this->Array->ProcessJSON(json["array"], sources);
}

size_t CoordinateSystem::GetNumberOfBlocks(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const std::string& groupName /*=""*/)
{
  // blocks can change per timestep, but it's also possible that the
  // mesh is written once, so we have to handle both situations
  auto nBlocks = this->Array->GetNumberOfBlocks(paths, sources, groupName);
  if (nBlocks > 0)
  {
    this->NumberOfBlocks = nBlocks;
  }
  return this->NumberOfBlocks;
}

std::set<std::string> CoordinateSystem::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources)
{
  return this->Array->GetGroupNames(paths, sources);
}

bool CoordinateSystem::GetBlockSelectionForSpatialBounds(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  const fides::metadata::SpatialBounds& bounds,
  std::vector<size_t>& blocks)
{
  return this->Array->GetBlockSelectionForSpatialBounds(paths, sources, selections, bounds, blocks);
}

void CoordinateSystem::Read(const std::unordered_map<std::string, std::string>& paths,
                            DataSourcesType& sources,
                            const fides::metadata::MetaData& selections,
                            OutputBuilder& builder,
                            conduit::Node& blocks)
{
  conduit::Node arrays;
  this->Array->Read(paths, sources, selections, builder, arrays);
  this->WrapArrays(arrays, blocks);
}

void CoordinateSystem::CollectReadRequests(
  const std::unordered_map<std::string, std::string>& paths,
  DataSourcesType& sources,
  const fides::metadata::MetaData& selections,
  std::vector<ReadRequest>& out)
{
  this->Array->CollectReadRequests(paths, sources, selections, out);
}

void CoordinateSystem::Emit(const std::unordered_map<std::string, std::string>& paths,
                            DataSourcesType& sources,
                            const fides::metadata::MetaData& selections,
                            const ReadResultMap& results,
                            OutputBuilder& builder,
                            conduit::Node& blocks)
{
  conduit::Node arrays;
  this->Array->Emit(paths, sources, selections, results, builder, arrays);
  this->WrapArrays(arrays, blocks);
}

void CoordinateSystem::SetPartitioning(const std::shared_ptr<UnitPartitioning>& partitioning)
{
  this->DataModelBase::SetPartitioning(partitioning);
  if (this->Array)
  {
    this->Array->SetPartitioning(partitioning);
  }
}

void CoordinateSystem::WrapArrays(const conduit::Node& arrays, conduit::Node& blocks)
{
  // Coordinate arrays (uniform, rectilinear, composite, custom) emit a
  // complete coordinate_system node with a "type". A plain array
  // ("array_type": "basic") emits only its values: wrap it as the "array"
  // coordinate system. An empty block of the file is a typed zero-length
  // leaf, so it yields a coordinate system without points; a block without
  // a buffer stays empty and yields no coordinate system.
  for (conduit::index_t i = 0; i < arrays.number_of_children(); ++i)
  {
    const conduit::Node& src = arrays.child(i);
    conduit::Node& cs = blocks.append();
    if (src.number_of_children() > 0 && !src.has_child("type"))
    {
      cs["type"] = "array";
    }
    MoveNodeInto(src, cs);
  }
}
}
}
