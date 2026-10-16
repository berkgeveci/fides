//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_OutputBuilder_H_
#define fides_OutputBuilder_H_

#include <fides/FidesTypes.h>

#include <conduit.hpp>

#include <memory>
#include <string>
#include <unordered_map>

#include <fides/fides_export.h>

namespace fides
{

/// \brief Container for the Fides intermediate representation (IR): a
/// canonical, backend-agnostic conduit::Node.
///
/// OutputBuilder accumulates the hierarchical inline IR produced by the
/// Fides data model classes (on read) or by a backend extractor (on
/// write) into a single conduit::Node. Backend adapters walk that node
/// and materialize framework-specific data (vtkPartitionedDataSet,
/// viskores::cont::PartitionedDataSet, ...); the writer walks it to
/// produce ADIOS2 output. The full contract, including every node
/// type and key, is documented in docs/dev/ir.md.
///
/// Top-level shape (positional indices):
///   /items/[i]/name                            (optional)
///   /items/[i]/partitions/[j]/coordinate_system/{...}
///                            cell_set/{...}
///                            fields/[k]/{name, association, values, ...}
///                            cell_grid/{...}   (vtkCellGrid alternative)
///   /assembly/{name, children[], datasets[]}   (optional)
///
/// Buffers are bound zero-copy under named keys (e.g. "values",
/// "x_values", "connectivity") via BindBuffer, which also writes a
/// sibling "<key>_num_components" when the buffer is multi-component.
/// An array of zero tuples is a typed zero-length leaf, which keeps its
/// element type and component count; an absent array has no leaf.
class FIDES_EXPORT OutputBuilder
{
public:
  OutputBuilder() = default;
  ~OutputBuilder() = default;

  OutputBuilder(const OutputBuilder&) = delete;
  OutputBuilder& operator=(const OutputBuilder&) = delete;

  // --- Hierarchical inline IR ---

  /// Append a new top-level collection item. Returns a reference to the
  /// item node. Items are integer-indexed positionally; an optional
  /// \c name child identifies the item for the \c /assembly/ tree.
  ///
  /// The returned reference stays valid while further items are appended
  /// (Conduit keeps every child node at a fixed address), until the
  /// builder is reset, adopts another tree with \c SetExternal, or is
  /// destroyed.
  conduit::Node& AddItem();

  /// Append a new partition under \c item. Returns a reference to the
  /// partition node so the caller can build its coordinate_system /
  /// cell_set / fields / cell_grid children directly into it.
  ///
  /// Same lifetime as the reference returned by \c AddItem: appending
  /// more partitions does not invalidate it.
  conduit::Node& AddPartition(conduit::Node& item);

  /// Bind a Buffer into the Conduit tree zero-copy. Sets \c parent[key]
  /// as an external pointer to \c buffer.Data with the matching dtype
  /// and total length (NumValues * NumComponents), and records
  /// \c buffer.Data in the lifetime parking lot so the underlying
  /// memory survives the lifetime of the OutputBuilder. When
  /// \c buffer.NumComponents != 1, writes a sibling node
  /// \c parent[key+"_num_components"] so consumers can recover the
  /// tuple count, and removes a sibling left by an earlier binding of
  /// \c key otherwise.
  ///
  /// A typed empty buffer (Buffer::IsTypedEmpty: no values, but an element
  /// type) is bound as a typed zero-length leaf: \c parent[key] becomes an
  /// array of zero elements of the buffer's dtype, with the
  /// \c _num_components sibling when NumComponents != 1. It replaces
  /// whatever \c key held. The leaf owns its (empty) storage and takes no
  /// entry in the lifetime table, so its data pointer, if any, is dropped.
  /// A buffer without an element type (a default-constructed Buffer), or
  /// one with values but no data, is ignored: no node is created, an
  /// existing one is left as it is.
  ///
  /// IR buffers are logically read-only views into the backing memory.
  /// Conduit's \c set_external API takes non-const pointers; the
  /// implementation \c const_cast's to satisfy that, but mutating
  /// through the IR can corrupt ADIOS engine state, the user's Conduit
  /// Node, or any other producer of the buffer.
  ///
  /// Precondition: \c buffer.Data must point at an allocation of at
  /// least \c NumValues * NumComponents \c T elements (where \c T
  /// matches \c buffer.Type). OutputBuilder cannot validate this; the
  /// Buffer carries the size as a contract, not as runtime-checkable
  /// allocation metadata.
  void BindBuffer(conduit::Node& parent, const std::string& key, const Buffer& buffer);

  /// Copy a pre-built assembly tree into the IR at \c /assembly/. The
  /// tree is shaped:
  /// \code
  ///   /assembly/
  ///     name: <root name>
  ///     children:
  ///       - name: <child name>
  ///         children: [...]            # interior nodes
  ///         datasets: ["a", "b", ...]  # leaves carry dataset names
  /// \endcode
  /// Names reference top-level item identifiers (the \c name child on
  /// each \c /items/[i]/ entry); the backend materializer resolves
  /// them to item indices at \c vtkDataAssembly construction time. A
  /// node may carry both \c children and \c datasets. Multiple
  /// children of the root represent independent hierarchies over the
  /// same item set. Replaces any prior \c /assembly/ entry.
  void SetAssembly(const conduit::Node& tree);

  /// Adopt an IR tree built outside this builder (for example a
  /// `conduit.Node` assembled in Python, or a node produced by another
  /// library) without copying its bulk data. The whole tree is aliased
  /// with `conduit::Node::set_external` and every leaf's first element is
  /// registered in the lifetime table so that BufferFromNode returns
  /// valid Buffers. \c lifetime, when given, is the owner of the memory
  /// behind \c tree (all leaves share it); when empty the leaves are
  /// non-owning and the caller must keep \c tree alive as long as this
  /// builder or any Buffer recovered from it is in use. Replaces the
  /// current contents.
  ///
  /// Any Conduit layout is accepted: leaves of a compacted tree (one
  /// allocation, per-leaf dtype offsets) stay zero-copy; strided or
  /// byte-swapped leaves are compacted into a copy when BufferFromNode
  /// reads them.
  void SetExternal(const conduit::Node& tree, std::shared_ptr<void> lifetime = nullptr);

  /// Recover the shared_ptr<void> that owns the buffer at \c rawPtr,
  /// or a null shared_ptr if \c rawPtr is unknown. Backend adapters
  /// use this to bump their own reference on the buffer when they
  /// materialize from the IR; the typical pattern is to capture the
  /// returned shared_ptr inside the backend array's deleter (Viskores
  /// ArrayHandle Buffer deleter; VTK free-function trampoline).
  std::shared_ptr<void> LookupBufferLifetime(void* rawPtr) const;

  /// Access the canonical Conduit intermediate representation. This is
  /// the single source of truth for the structural state of the build.
  const conduit::Node& GetOutputNode() const { return this->Output; }

  /// Serialize the IR to YAML for debugging. External buffers are
  /// printed by value, so this can be large.
  std::string DumpAsYaml() const { return this->Output.to_yaml(); }

  /// Reset the builder, clearing all stored state.
  void Reset();

private:
  /// Hierarchical inline IR; the single source of truth.
  conduit::Node Output;

  /// Lifetime parking lot for buffers referenced zero-copy from
  /// \c Output. Each BindBuffer call adds an entry mapping raw pointer
  /// -> shared_ptr<void> to keep the underlying buffer alive while the
  /// IR (and anything materialized from it) holds pointers into it.
  /// Backend adapters recover the shared_ptr via LookupBufferLifetime
  /// when wrapping the buffer in framework-specific arrays.
  std::unordered_map<void*, std::shared_ptr<void>> BufferLifetimes;
};

/// Stable string form of a FieldAssociation, used as the
/// /items/[*]/partitions/[*]/fields/[*]/association value in the IR.
FIDES_EXPORT std::string FieldAssociationToString(FieldAssociation a);

/// Inverse of \c FieldAssociationToString. Also accepts the schema
/// spelling "cell_set" for FieldAssociation::Cells. Throws on unknown
/// strings.
FIDES_EXPORT FieldAssociation FieldAssociationFromString(const std::string& s);

/// Reconstruct a Buffer from the IR node \c parent[key]. Reads the
/// node's dtype + length and the optional sibling
/// \c parent[key+"_num_components"] for multi-component buffers, and
/// recovers the shared lifetime handle via
/// \c builder.LookupBufferLifetime so the resulting Buffer keeps its
/// backing storage alive zero-copy.
///
/// Absent and empty leaves are told apart: when \c key isn't present under
/// \c parent (or holds no value at all), the result is an absent Buffer
/// (\c HasType() false). When the leaf is a typed zero-length array (see
/// OutputBuilder::BindBuffer), the result is a typed empty Buffer: no data
/// pointer, \c NumValues == 0, and the leaf's element type and component
/// count (\c IsTypedEmpty() true). Neither is \c IsValid().
///
/// A leaf that was not bound through BindBuffer / SetExternal (data the
/// node owns after \c node.set(...), or a bare \c set_external) yields
/// a non-owning view that is valid as long as the node is. A leaf whose
/// elements are not contiguous in native byte order (a strided or
/// byte-swapped Conduit array) cannot be viewed as a Buffer: the result
/// then owns a compacted copy. Throws if the leaf is not numeric, if
/// \c _num_components is less than 1 or does not divide the element
/// count.
FIDES_EXPORT Buffer BufferFromNode(const OutputBuilder& builder,
                                   const conduit::Node& parent,
                                   const std::string& key);

} // namespace fides

#endif // fides_OutputBuilder_H_
