//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_keys_Keys_H_
#define fides_keys_Keys_H_

#include <fides/fides_export.h>

#include <cstdint>

namespace fides
{
namespace keys
{

using KeyType = std::uintptr_t;

/// Key used for storing number of blocks meta-data.
/// Uses fides::metadata::Size
FIDES_EXPORT KeyType NUMBER_OF_BLOCKS();

/// Key used for storing number of steps meta-data.
/// Uses fides::metadata::Size
FIDES_EXPORT KeyType NUMBER_OF_STEPS();

/// Key used for selecting a set of blocks. Uses
/// fides::metadata::Vector<size_t>
FIDES_EXPORT KeyType BLOCK_SELECTION();

/// Key used for selecting blocks whose spatial extents intersect an
/// axis-aligned bounding box. Uses fides::metadata::SpatialBounds.
FIDES_EXPORT KeyType SPATIAL_SELECTION();

/// Key used for available array meta-data and array
/// selection. Uses fides::metadata::Vector<fides::metadata::FieldInformation>
FIDES_EXPORT KeyType FIELDS();

/// Key used for selecting time step.
/// Uses fides::metadata::Index
FIDES_EXPORT KeyType STEP_SELECTION();

/// Key used for selecting a group.
/// Uses fides::metadata::String
FIDES_EXPORT KeyType GROUP_SELECTION();

/// Key used for selecting which datasets (items) of a multi-dataset /
/// multi-group collection to read. Filters both the schema-declared
/// `datasets[]` entries and the auto-iterated ADIOS variable groups by
/// item name. Empty or absent means read all items.
/// Uses fides::metadata::Vector<fides::metadata::String>
FIDES_EXPORT KeyType DATASET_SELECTION();

/// Key used for selecting the blocks to read per item of a multi-dataset /
/// multi-group collection, for collections whose items have different
/// numbers of blocks. Maps an item name (as returned by
/// \c DataSetReader::GetDataSetNames) to the blocks to read for that item;
/// \c ReadMetaData(paths, itemName) reports each item's NUMBER_OF_BLOCKS.
/// An item with an entry reads those blocks instead of \c BLOCK_SELECTION
/// (an empty entry reads no blocks, leaving the item with no partitions).
/// An item without an entry uses \c BLOCK_SELECTION, or all of its blocks
/// when that is absent. An entry whose name is not that of an item of the
/// collection is refused (one for an item that \c DATASET_SELECTION leaves
/// out is ignored).
/// Uses fides::metadata::Map<std::string, std::vector<size_t>>
FIDES_EXPORT KeyType DATASET_BLOCK_SELECTION();

/// Key used for retrieving the time value of a step.
/// Should only be used when streaming.
/// Uses fides::metadata::Time
FIDES_EXPORT KeyType TIME_VALUE();

/// Key used for retreiving the full array of time step values.
/// Used in random access mode
/// Uses fides::metadata::Vector<double>
FIDES_EXPORT KeyType TIME_ARRAY();

/// Key used for selecting planes for XGC data.
/// Should only be used internally.
/// Uses fides::metadata::Set
FIDES_EXPORT KeyType PLANE_SELECTION();

FIDES_EXPORT KeyType READ_AS_MULTIBLOCK();

/// Options of the Viskores importer for the fusion models (XGC, GTC, GX).
/// They are passed to fides::ToViskores (fides/viskores/Adapter.h), which
/// does every fusion transformation; DataSetReader::ReadDataSet ignores
/// them, and the IR it produces does not depend on them.
namespace fusion
{
/// Key used for specifying planes to be inserted
/// for GTC data. XGC data refuses a nonzero count (its field-following
/// interpolation cannot synthesize planes yet).
/// Uses fides::metadata::Size
FIDES_EXPORT KeyType PLANE_INSERTION();

/// Key used for specifying that the Radius field should be added.
/// for GTC and XGC data.
/// Uses fides::metadata::Bool
FIDES_EXPORT KeyType ADD_R_FIELD();

/// Key used for specifying that the mesh should be periodic
/// for GTC and XGC data. Without it, GTC data is periodic and XGC data is
/// when the data model says so and its planes cover the whole torus.
/// Uses fides::metadata::Bool
FIDES_EXPORT KeyType FUSION_PERIODIC_CELLSET();

/// Key used for specifying that the Phi field should be added.
/// for GTC and XGC data.
/// Uses fides::metadata::Bool
FIDES_EXPORT KeyType ADD_PHI_FIELD();

/// Key used for specifying that the Psi field (normalized poloidal flux)
/// should be added, for XGC data only (GTC ignores it). It needs the
/// optional psi_values array (one plane of psi) and psi_x value of the
/// fides/xgc coordinate system, which a hand-written data model gives
/// (see tests/test-xgc.json); the predefined XGC model has neither, so
/// the option is refused for it.
/// Uses fides::metadata::Bool
FIDES_EXPORT KeyType ADD_PSI_FIELD();
}

}
}

#endif
