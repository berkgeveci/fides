//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_internal_ArrayDescriptor_H_
#define fides_internal_ArrayDescriptor_H_

#include <fides/FidesTypes.h>

#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace conduit
{
class Node;
}

namespace fides
{
class OutputBuilder;

namespace datamodel
{
namespace arrays
{

/// A descriptor's parameter: literal numbers (the same in every partition
/// and step) or the name of a variable (read per partition and step).
struct Param
{
  std::string Variable;
  std::vector<double> Literal;
  bool Present() const { return !this->Variable.empty() || !this->Literal.empty(); }
};

/// An array slot of a data model (docs/dev/tack-layout.md, "Slots"): absent, a
/// stored variable (a string naming it), or a descriptor (an object with a
/// kind) whose children are array slots themselves.
struct ArraySpec
{
  /// "" when absent, "stored", or a descriptor kind: soa, constant,
  /// counting, uniform, cartesian, view, strided, permutation, concatenate.
  std::string Kind;
  std::string Variable; // stored
  std::string DType;    // constant, counting: the element type of literal values
  std::map<std::string, Param> Params;
  /// base (view, strided), base and ids (permutation), or the list of
  /// components (soa), axes (cartesian) or parts (concatenate).
  std::vector<ArraySpec> Children;
  std::string Path; // the data-source path it is described at, for messages

  bool Empty() const { return this->Kind.empty(); }
  bool IsStored() const { return this->Kind == "stored"; }

  /// "variable 'x'" or "the view at '<path>'", for messages.
  std::string Describe() const;

  /// Every variable the slot reads, its parameters' included, in order.
  void CollectVariables(std::vector<std::string>& out) const;
};

/// Parses the slot at \c node: empty or "" (absent), a string (a stored
/// variable), or an object with a \c kind (a descriptor). A parameter is a
/// variable's name or numbers; a list is a Conduit list or an object with
/// children 0, 1, .... \c path names the slot in messages.
ArraySpec ParseArraySpec(const conduit::Node& node, const std::string& path);

/// A variable's block in the partition being built.
using BlockOf = std::function<const fides::RawArray&(const std::string& variable)>;

/// Every value of \c array (its tuples' components, in order) as doubles.
std::vector<double> ToDoubles(const fides::RawArray& array);

/// A slot's tuples, components and element type in one partition.
struct Shape
{
  size_t Tuples = 0;
  int Components = 1;
  DataType Type = DataType::Float64;
};

/// The shape of \c spec in a partition. \c count is the slot's tuple count
/// when the slot fixes it; a constant, counting, view or strided array
/// without a size takes it. Checks what can be checked without reading
/// values (a view inside its base, axes and components alike).
Shape Evaluate(const ArraySpec& spec, const BlockOf& block, std::optional<size_t> count);

/// Puts \c spec into \c parent[key] for one partition: a stored variable's
/// block with OutputBuilder::BindBuffer, a descriptor as a node with its
/// kind, dtype, num_tuples, num_components and parameters, its arrays bound
/// below it (a base named by several slots is bound to each: one buffer).
/// With \c regroup above 1, scalar values are regrouped into tuples of
/// \c regroup components ([cells, corners] from a flat connectivity).
/// Returns the slot's shape after regrouping.
Shape Emit(OutputBuilder& builder,
           conduit::Node& parent,
           const std::string& key,
           const ArraySpec& spec,
           const BlockOf& block,
           std::optional<size_t> count,
           int regroup);

}
}
}

#endif
