//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads a collection whose items have different numbers of partitions (a
// 2-partition cell grid and a 3-partition unstructured grid): all blocks,
// per-item block selections (DATASET_BLOCK_SELECTION) as a reader splitting
// each item's blocks over 2 and 3 ranks would use them, and the fallback to a
// shared BLOCK_SELECTION.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesTypes.h>

#include <vtkCellGrid.h>
#include <vtkCompositeDataSet.h>
#include <vtkInformation.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace
{

using cgtest::Check;
using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;

const std::string FileName = "pdc-item-blocks.bp";

/// Number of cells of partition \c p of each item: distinct per partition so
/// the check can tell which blocks were read.
vtkIdType CellsOf(size_t p)
{
  return static_cast<vtkIdType>(p + 1);
}

/// Partition \c p of item "grid": a cell grid of CellsOf(p) hexahedra.
cgtest::CellGridOptions GridOptions(size_t p)
{
  cgtest::CellGridOptions o;
  o.CellsPerType = static_cast<int>(CellsOf(p));
  o.Offset = 10.0 * static_cast<double>(p);
  return o;
}

/// A vtkUnstructuredGrid of \c n separate tetrahedra.
vtkSmartPointer<vtkUnstructuredGrid> MakeTets(vtkIdType n, double offset)
{
  auto ug = vtkSmartPointer<vtkUnstructuredGrid>::New();
  auto points = vtkSmartPointer<vtkPoints>::New();
  points->SetDataTypeToDouble();
  ug->SetPoints(points);
  ug->Allocate(n);
  const double corners[4][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
  for (vtkIdType c = 0; c < n; ++c)
  {
    vtkIdType ids[4];
    for (int k = 0; k < 4; ++k)
    {
      ids[k] =
        points->InsertNextPoint(corners[k][0] + offset + 2.0 * c, corners[k][1], corners[k][2]);
    }
    ug->InsertNextCell(VTK_TETRA, 4, ids);
  }
  return ug;
}

void WriteFile()
{
  auto grids = vtkSmartPointer<vtkPartitionedDataSet>::New();
  grids->SetNumberOfPartitions(2);
  for (unsigned int p = 0; p < 2; ++p)
  {
    grids->SetPartition(p, cgtest::BuildCellGrid(GridOptions(p)));
  }
  auto tets = vtkSmartPointer<vtkPartitionedDataSet>::New();
  tets->SetNumberOfPartitions(3);
  for (unsigned int p = 0; p < 3; ++p)
  {
    tets->SetPartition(p, MakeTets(CellsOf(p), 10.0 * p));
  }

  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  pdc->SetPartitionedDataSet(0, grids);
  pdc->GetMetaData(0u)->Set(vtkCompositeDataSet::NAME(), "grid");
  pdc->SetPartitionedDataSet(1, tets);
  pdc->GetMetaData(1u)->Set(vtkCompositeDataSet::NAME(), "tets");

  fides::io::FidesDataSetWriter writer(FileName);
  writer.BeginStep();
  writer.WriteCollection(pdc);
  writer.EndStep();
  writer.Close();
}

vtkIdType NumberOfCells(vtkDataObject* obj)
{
  if (auto* cg = vtkCellGrid::SafeDownCast(obj))
  {
    return cg->GetNumberOfCells();
  }
  if (auto* ds = vtkDataSet::SafeDownCast(obj))
  {
    return ds->GetNumberOfCells();
  }
  std::cerr << "partition is a " << (obj ? obj->GetClassName() : "nullptr") << std::endl;
  return -1;
}

/// Read with \c selections and check that item "grid" holds partitions
/// \c grid and item "tets" partitions \c tets (by their cell counts).
bool CheckRead(const fides::metadata::MetaData& selections,
               const std::vector<size_t>& grid,
               const std::vector<size_t>& tets,
               const std::string& label)
{
  fides::io::DataSetReader reader(FileName, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unique_ptr<fides::DataContainer> container;
  try
  {
    container = reader.ReadDataSet(cgtest::Paths(FileName), selections, fides::DataSetType::VTK);
  }
  catch (const std::exception& e)
  {
    return Check(false, label + ": read threw: " + e.what());
  }
  auto pdc = fides::GetAsVTKPDC(*container);
  if (!Check(pdc != nullptr, label + ": expected a vtkPartitionedDataSetCollection") ||
      !Check(pdc->GetNumberOfPartitionedDataSets() == 2,
             label + ": expected 2 items, got " +
               std::to_string(pdc->GetNumberOfPartitionedDataSets())))
  {
    return false;
  }
  bool ok = true;
  const std::vector<std::pair<std::string, std::vector<size_t>>> expected{ { "grid", grid },
                                                                           { "tets", tets } };
  for (unsigned int i = 0; i < 2; ++i)
  {
    const auto& [name, blocks] = expected[i];
    const std::string where = label + " item '" + name + "'";
    const char* readName =
      pdc->HasMetaData(i) && pdc->GetMetaData(i)->Has(vtkCompositeDataSet::NAME())
      ? pdc->GetMetaData(i)->Get(vtkCompositeDataSet::NAME())
      : "";
    ok &= Check(name == readName, where + ": read back as '" + readName + "'");
    auto* pds = pdc->GetPartitionedDataSet(i);
    const unsigned int nParts = pds ? pds->GetNumberOfPartitions() : 0;
    if (!Check(nParts == blocks.size(),
               where + ": expected " + std::to_string(blocks.size()) + " partitions, got " +
                 std::to_string(nParts)))
    {
      ok = false;
      continue;
    }
    for (unsigned int p = 0; p < nParts; ++p)
    {
      const vtkIdType cells = NumberOfCells(pds->GetPartitionAsDataObject(p));
      ok &= Check(cells == CellsOf(blocks[p]),
                  where + " partition " + std::to_string(p) + ": expected " +
                    std::to_string(CellsOf(blocks[p])) + " cells (block " +
                    std::to_string(blocks[p]) + "), got " + std::to_string(cells));
      if (name == "grid")
      {
        ok &= cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(p),
                                    GridOptions(blocks[p]),
                                    where + " partition " + std::to_string(p));
      }
    }
  }
  return ok;
}

/// The blocks of an item with \c nBlocks blocks that rank \c rank of
/// \c nRanks reads: a contiguous share, nothing for ranks beyond the blocks.
std::vector<size_t> Share(size_t nBlocks, size_t nRanks, size_t rank)
{
  const size_t base = nBlocks / nRanks;
  const size_t extra = nBlocks % nRanks;
  const size_t begin = rank * base + std::min(rank, extra);
  const size_t count = base + (rank < extra ? 1 : 0);
  std::vector<size_t> blocks(count);
  std::iota(blocks.begin(), blocks.end(), begin);
  return blocks;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif
  cgtest::RemoveBP(FileName);
  WriteFile();

  bool ok = true;
  ok &= Check(cgtest::NumberOfBlocks(FileName, "grid") == 2, "grid: NUMBER_OF_BLOCKS != 2");
  ok &= Check(cgtest::NumberOfBlocks(FileName, "tets") == 3, "tets: NUMBER_OF_BLOCKS != 3");

  // All blocks of every item.
  ok &= CheckRead(fides::metadata::MetaData{}, { 0, 1 }, { 0, 1, 2 }, "all blocks");

  // Each item's blocks split over 2 and 3 ranks.
  for (size_t nRanks : { 2u, 3u })
  {
    for (size_t rank = 0; rank < nRanks; ++rank)
    {
      const auto grid = Share(2, nRanks, rank);
      const auto tets = Share(3, nRanks, rank);
      fides::metadata::MetaData sel;
      sel.Set(fides::keys::DATASET_BLOCK_SELECTION(),
              BlockMap({ { "grid", grid }, { "tets", tets } }));
      ok &= CheckRead(
        sel, grid, tets, "rank " + std::to_string(rank) + " of " + std::to_string(nRanks));
    }
  }

  // An item without an entry falls back to BLOCK_SELECTION.
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "tets", { 0, 2 } } }));
    ok &= CheckRead(sel, { 1 }, { 0, 2 }, "fallback to BLOCK_SELECTION");
  }

  // An item without an entry and no BLOCK_SELECTION reads all its blocks.
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "grid", { 1 } } }));
    ok &= CheckRead(sel, { 1 }, { 0, 1, 2 }, "fallback to all blocks");
  }

  // A rank with no blocks of any item still gets every (empty) item.
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "grid", {} }, { "tets", {} } }));
    ok &= CheckRead(sel, {}, {}, "no blocks");
  }

  cgtest::RemoveBP(FileName);
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
