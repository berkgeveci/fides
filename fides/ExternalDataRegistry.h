//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_io_ExternalDataRegistry_H_
#define fides_io_ExternalDataRegistry_H_

#include <fides/fides_export.h>

#include <memory>
#include <string>

namespace conduit
{
class Node;
}

namespace fides
{
namespace io
{

class FIDES_EXPORT ExternalDataRegistry
{
public:
  static ExternalDataRegistry& Instance();
  ~ExternalDataRegistry();

  /// Register an in-memory Conduit node and receive a retrieval token.
  /// The token is what a data model's `data_sources[]` path resolves to
  /// when the source is a Conduit node (see fides::io::ConduitDataSource).
  /// The registry shares ownership through the given pointer; pass an
  /// aliasing or no-op-deleter shared_ptr to keep ownership external.
  /// \param node the Conduit node holding the data
  /// \return token that retrieves the node from the registry
  std::string Register(std::shared_ptr<conduit::Node> node);

  /// Register a Conduit node the caller keeps ownership of. The node must
  /// outlive every read through the returned token.
  std::string Register(conduit::Node* node);

  /// Retrieve a previously registered node, or nullptr for an unknown token.
  /// \param token token received at registration time
  std::shared_ptr<conduit::Node> Get(const std::string& token) const;

  /// Unregister previously registered data container
  /// @param token Token received at data registration time
  void Unregister(const std::string& token);

private:
  ExternalDataRegistry();

  class InternalImpl;
  std::unique_ptr<InternalImpl> Internals;
};

}
}

#endif // fides_io_ExternalDataRegistry_H_
