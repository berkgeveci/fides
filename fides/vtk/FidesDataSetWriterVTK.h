//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Internal header — not installed. Declares the VTK extraction free function
// used by FidesDataSetWriter::Write(VTKCollection).

#ifndef fides_FidesDataSetWriterVTK_H_
#define fides_FidesDataSetWriterVTK_H_

#include <fides/PartitionInfo.h>

#include <set>
#include <string>
#include <vector>

class vtkPartitionedDataSet;

namespace fides
{

/// Extract PartitionInfo from a VTK partitioned dataset.
/// @param dataSets     The VTK dataset to extract from.
/// @param fieldsToWrite  If non-empty, only these fields are extracted.
/// @return A vector of PartitionInfo, one per non-empty VTK partition.
std::vector<PartitionInfo> ExtractVTKPartitions(vtkPartitionedDataSet* dataSets,
                                                const std::set<std::string>& fieldsToWrite);

} // namespace fides

#endif // fides_FidesDataSetWriterVTK_H_
