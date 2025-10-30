//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_io_ConduitNodeRegistry_H_
#define fides_io_ConduitNodeRegistry_H_

#include "conduit.hpp"

#include <memory>
#include <string>

namespace fides
{
namespace io
{

class ConduitNodeRegistry
{
public:
  static ConduitNodeRegistry& Instance();
  ~ConduitNodeRegistry();

  /// Register a conduit node and receive retrieval token. This version transfers
  /// ownership of the node to the registry.
  /// \param node Shared pointer to Conduit node
  /// \return Token that can be used to retrieve the node from the registry
  std::string Register(std::shared_ptr<conduit::Node> node);

  /// Register a conduit node and receive retrieval token. This version keeps a
  /// non-owning pointer to the node, and thus, the caller must keep the node
  /// alive until the registry is deleted.
  /// \param node Raw pointer to Conduit node
  /// \return Token that can be used to retrieve the node from the registry
  std::string RegisterExternal(conduit::Node* node);

  /// Retrieve the previously registered conduit node
  /// @param token Token received at node registration time
  /// @return Associated Conduit node
  std::shared_ptr<conduit::Node> Get(const std::string& token) const;

  /// Unregister previously registered Conduit node
  /// @param token Token received at node registration time
  void Unregister(const std::string& token);

private:
  ConduitNodeRegistry();

  class InternalImpl;
  std::unique_ptr<InternalImpl> Internals;
};

}
}

#endif // fides_io_ConduitNodeRegistry_H_
