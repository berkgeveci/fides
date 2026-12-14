//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_ViskoresBuilder_H_
#define fides_ViskoresBuilder_H_

#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/cont/UnknownArrayHandle.h>

#include <cstddef>
#include <string>
#include <vector>

namespace fides
{

/// \brief Materializes Viskores datasets from the Fides intermediate
/// representation (docs/dev/ir.md).
///
/// The constructor walks every /items/[i]/partitions/[j] of the IR once
/// and builds one viskores::cont::DataSet per partition. Bulk arrays are
/// wrapped zero-copy; each ArrayHandle captures its own reference to the
/// underlying Buffer, so the results outlive both the IR and this builder.
///
/// Fusion partitions are completed here as well: "fides/gtc" gets its
/// plane-inserted coordinates, wedge cell set and optional R / Phi
/// fields, "fides/gx" gets its Fourier-synthesized coordinates and quad
/// cells. Both are driven by the fusion selection keys (PLANE_INSERTION,
/// ADD_R_FIELD, ...), and "fides/xgc" gets its extruded coordinates and
/// cells, per-plane / field-following field completion and the optional
/// R / Phi / Psi fields.
class ViskoresBuilder
{
public:
  explicit ViskoresBuilder(const OutputBuilder& ir,
                           const metadata::MetaData& selections = metadata::MetaData());

  /// Number of top-level items in the IR.
  size_t GetNumberOfItems() const { return this->ItemDataSets.size(); }

  /// True when the IR describes a collection: more than one item, or a
  /// single item carrying a name.
  bool IsMultiItem() const;

  /// Mutable access to item \c item's datasets (one per partition).
  /// Returns an empty vector for a missing item.
  std::vector<viskores::cont::DataSet>& GetDataSets(size_t item = 0);

  /// Assemble a PartitionedDataSet from item \c item's partitions.
  viskores::cont::PartitionedDataSet GetResult(size_t item = 0) const;

  /// One PartitionedDataSet per item (multi-dataset / PDC schemas).
  std::vector<viskores::cont::PartitionedDataSet> GetResultCollection() const;

  /// Wrap a Buffer as a zero-copy UnknownArrayHandle (ArrayHandleBasic,
  /// or ArrayHandleRuntimeVec when the buffer is multi-component).
  static viskores::cont::UnknownArrayHandle MakeHandle(const Buffer& raw);

private:
  std::vector<std::string> ItemNames;
  std::vector<std::vector<viskores::cont::DataSet>> ItemDataSets;
  std::vector<viskores::cont::DataSet> Empty;

  template <typename T>
  static viskores::cont::UnknownArrayHandle MakeViskoresArrayHandle(const Buffer& raw);
};

} // namespace fides

#endif // fides_ViskoresBuilder_H_
