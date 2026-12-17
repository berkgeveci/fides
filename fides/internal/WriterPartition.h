//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_internal_WriterPartition_H_
#define fides_internal_WriterPartition_H_

#include <fides/internal/PartitionInfo.h>

#include <string>
#include <vector>

namespace fides
{
class OutputBuilder;

namespace internal
{

/// One top-level IR item translated into the writer engine's partition
/// records. Exactly one of DataSets / CellGrids is populated.
struct IRItem
{
  std::string Name;
  std::vector<PartitionInfo> DataSets;
  std::vector<CellGridPartitionInfo> CellGrids;
};

/// Translate every /items/[i] of the IR (docs/dev/ir.md) into writer
/// records. An array descriptor the file cannot hold as such is written as
/// its values. Throws for shapes the ADIOS2 writer cannot represent yet
/// (fusion types, fields of higher order, AMR boxes, octrees) and for items
/// mixing data sets and cell grids.
std::vector<IRItem> ItemsFromIR(const OutputBuilder& ir);

/// Translate the IR's /assembly/ tree. Returns false when the IR has none.
bool AssemblyFromIR(const OutputBuilder& ir, AssemblyNode& out);

} // namespace internal
} // namespace fides

#endif // fides_internal_WriterPartition_H_
