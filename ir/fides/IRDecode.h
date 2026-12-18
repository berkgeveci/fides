//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_IRDecode_H_
#define fides_IRDecode_H_

#include <fides/IRTypes.h>

#include <cstdint>
#include <string>

#include <fides/fides_ir_export.h>

namespace conduit
{
class Node;
}

namespace fides
{

class OutputBuilder;

/// \file
/// Decoding helpers for the Fides intermediate representation (IR,
/// docs/dev/ir.md), shared by every consumer of the IR: the writer, the
/// Viskores adapter, VTK's IO/Fides module. A consumer walks the Conduit
/// tree itself and uses these to read its leaves, so that every consumer
/// interprets a leaf the same way (layout, element type, ownership).
/// Bulk data is read with fides::BufferFromNode (fides/OutputBuilder.h).
///
/// Errors are std::runtime_error naming the Conduit path of the offending
/// node, in Conduit's notation, for example "Fides IR:
/// items/[0]/partitions/[1]/coordinate_system is missing the required child
/// 'dims'".

/// \c node[key], or an error when \c node has no such child.
FIDES_IR_EXPORT const conduit::Node& RequireChild(const conduit::Node& node,
                                                  const std::string& key);

/// The first three values of an int64 (dims, start) or float64 (origin,
/// spacing) leaf. The leaf may be strided, start at an offset into a larger
/// allocation, or be in the other byte order; it is read with the layout
/// it declares. Errors when the leaf has another element type or fewer than
/// three elements.
FIDES_IR_EXPORT void ReadInt64Triple(const conduit::Node& node, int64_t out[3]);
FIDES_IR_EXPORT void ReadFloat64Triple(const conduit::Node& node, double out[3]);

/// \c cell_set/start of a cell set node, or 0 0 0 when it has none.
FIDES_IR_EXPORT void ReadCellSetStart(const conduit::Node& cellSet, int64_t out[3]);

/// fides::BufferFromNode for a bulk leaf that must be present: errors when
/// the leaf is absent (or holds no value). A typed zero-length leaf is
/// present: it is returned as a typed empty Buffer (Buffer::IsTypedEmpty),
/// so callers that need values check \c IsValid() themselves.
FIDES_IR_EXPORT Buffer RequireBuffer(const OutputBuilder& builder,
                                     const conduit::Node& parent,
                                     const std::string& key);

/// fides::BufferFromNode with the tuples flattened into one stream of
/// values: for connectivity and offsets, which a reader may hand back as
/// [cells, vertices per cell] tuples (a 2-D variable read as a vector).
/// Returns an absent Buffer when the leaf is absent, and a typed empty one
/// (with one component) for a typed zero-length leaf.
FIDES_IR_EXPORT Buffer FlatBufferFromNode(const OutputBuilder& builder,
                                          const conduit::Node& parent,
                                          const std::string& key);

/// Whether a coordinate_system or cell_set type is one of the fusion
/// models' types ("fides/xgc", "fides/gtc", "fides/gx").
FIDES_IR_EXPORT bool IsFusionType(const std::string& type);

/// The Conduit (and numpy) name of a DataType: "float32", "float64", "int8",
/// ..., "uint64".
FIDES_IR_EXPORT std::string DataTypeName(DataType type);

/// The DataType named \c name as DataTypeName gives it; throws for another
/// name.
FIDES_IR_EXPORT DataType DataTypeFromName(const std::string& name);

/// Whether \c parent[key] is an array descriptor (docs/dev/tack-layout.md,
/// "Array descriptors"): an object with a \c kind, which describes values
/// that are computed (constant, counting, uniform, cartesian) or are other
/// arrays' values rearranged (soa, view, strided, permutation, concatenate)
/// instead of being a bulk leaf.
FIDES_IR_EXPORT bool IsArrayDescriptor(const conduit::Node& parent, const std::string& key);

/// The values of the array at \c parent[key], for a consumer that does not
/// handle array descriptors itself. A bulk leaf comes back as
/// fides::BufferFromNode gives it (zero-copy). An array descriptor is
/// computed into a new Buffer of its \c num_tuples tuples of
/// \c num_components components and its \c dtype; the arrays it is made of
/// are not copied by the IR, so this is the first copy. Returns an absent
/// Buffer when \c key is absent. Errors name the descriptor's path, for
/// example when a permutation's id is out of range.
FIDES_IR_EXPORT Buffer MaterializeArray(const OutputBuilder& builder,
                                        const conduit::Node& parent,
                                        const std::string& key);

} // namespace fides

#endif // fides_IRDecode_H_
