//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/ConduitNodeRegistry.h>

#include <mutex>
#include <unordered_map>

namespace fides
{
namespace io
{

class ConduitNodeRegistry::InternalImpl
{
public:
  mutable std::mutex RegistryMutex;
  std::unordered_map<std::string, std::shared_ptr<conduit::Node>> NodeMap;
  uint64_t NodeCount = 0;
};

ConduitNodeRegistry::ConduitNodeRegistry()
  : Internals(std::make_unique<InternalImpl>())
{
}

ConduitNodeRegistry::~ConduitNodeRegistry() = default;

ConduitNodeRegistry& ConduitNodeRegistry::Instance()
{
  static ConduitNodeRegistry registry;
  return registry;
}

std::string ConduitNodeRegistry::Register(std::shared_ptr<conduit::Node> node)
{
  std::lock_guard<std::mutex> guard(this->Internals->RegistryMutex);
  const std::string token = "n-" + std::to_string(this->Internals->NodeCount);
  this->Internals->NodeCount += 1;
  this->Internals->NodeMap[token] = std::move(node);
  return token;
}

std::string ConduitNodeRegistry::RegisterExternal(conduit::Node* node)
{
  return this->Register(std::shared_ptr<conduit::Node>(node, [](conduit::Node*) {}));
}

std::shared_ptr<conduit::Node> ConduitNodeRegistry::Get(const std::string& token) const
{
  std::lock_guard<std::mutex> guard(this->Internals->RegistryMutex);
  auto it = this->Internals->NodeMap.find(token);
  return it == this->Internals->NodeMap.end() ? nullptr : it->second;
}

void ConduitNodeRegistry::Unregister(const std::string& token)
{
  std::lock_guard<std::mutex> guard(this->Internals->RegistryMutex);
  this->Internals->NodeMap.erase(token);
}

}
}
