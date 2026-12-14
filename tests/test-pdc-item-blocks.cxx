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
// shared BLOCK_SELECTION. Then the same selections for the groups of a file
// read with a data model of one data set: all groups, and one group picked
// with GROUP_SELECTION. The files are written from IRs built by hand with
// fides::io::DataSetWriter, and the reads are checked in the IR.

#include "IRTestUtils.h"

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace
{

using irtest::Check;
using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;

const std::string FileName = "pdc-item-blocks.bp";

/// Number of cells of partition \c p of each item: distinct per partition so
/// the check can tell which blocks were read.
size_t CellsOf(size_t p)
{
  return p + 1;
}

/// Partition \c p of item "grid": a cell grid of CellsOf(p) hexahedra.
cgir::CellGridOptions GridOptions(size_t p)
{
  cgir::CellGridOptions o;
  o.CellsPerType = static_cast<int>(CellsOf(p));
  o.Offset = 10.0 * static_cast<double>(p);
  return o;
}

/// A partition of \c n separate tetrahedra, as explicit cells (the layout
/// of an unstructured grid).
void AddTets(fides::OutputBuilder& b, conduit::Node& item, size_t n, double offset)
{
  conduit::Node& part = b.AddPartition(item);
  std::vector<double> points;
  std::vector<irtest::Cell> cells;
  const double corners[4][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
  for (size_t c = 0; c < n; ++c)
  {
    irtest::Cell cell{ static_cast<int>(fides::CellShape::Tetra), {} };
    for (int k = 0; k < 4; ++k)
    {
      cell.Ids.push_back(static_cast<int64_t>(points.size() / 3));
      points.insert(
        points.end(),
        { corners[k][0] + offset + 2.0 * static_cast<double>(c), corners[k][1], corners[k][2] });
    }
    cells.push_back(cell);
  }
  irtest::SetExplicitPoints(b, part, std::move(points));
  irtest::SetExplicitCells(b, part, cells);
}

void Write(const std::string& filename, const fides::OutputBuilder& b)
{
  fides::io::DataSetWriter writer(filename);
  writer.BeginStep();
  writer.Write(b);
  writer.EndStep();
  writer.Close();
}

void WriteFile()
{
  fides::OutputBuilder b;
  std::vector<cgir::CellGridOptions> grids;
  for (size_t p = 0; p < 2; ++p)
  {
    grids.push_back(GridOptions(p));
  }
  cgir::AddCellGridItem(b, "grid", grids);
  conduit::Node& tets = irtest::AddItem(b, "tets");
  for (size_t p = 0; p < 3; ++p)
  {
    AddTets(b, tets, CellsOf(p), 10.0 * static_cast<double>(p));
  }
  Write(FileName, b);
}

/// Read with \c selections and check that item "grid" holds partitions
/// \c grid and item "tets" partitions \c tets (by their cell counts).
bool CheckRead(const fides::metadata::MetaData& selections,
               const std::vector<size_t>& grid,
               const std::vector<size_t>& tets,
               const std::string& label)
{
  fides::io::DataSetReader reader(FileName, fides::io::DataSetReader::DataModelInput::BPFile);
  std::shared_ptr<fides::OutputBuilder> ir;
  try
  {
    ir = reader.ReadDataSet(irtest::Paths(FileName), selections);
  }
  catch (const std::exception& e)
  {
    return Check(false, label + ": read threw: " + e.what());
  }
  const conduit::Node& items = irtest::Items(*ir);
  if (!Check(items.number_of_children() == 2,
             label + ": expected 2 items, got " + std::to_string(items.number_of_children())))
  {
    return false;
  }
  bool ok = true;
  const std::vector<std::pair<std::string, std::vector<size_t>>> expected{ { "grid", grid },
                                                                           { "tets", tets } };
  for (conduit::index_t i = 0; i < 2; ++i)
  {
    const auto& [name, blocks] = expected[static_cast<size_t>(i)];
    const std::string where = label + " item '" + name + "'";
    const std::string readName = irtest::ItemName(items[i]);
    ok &= Check(name == readName, where + ": read back as '" + readName + "'");
    const conduit::Node& parts = irtest::Partitions(items[i]);
    const auto nParts = static_cast<size_t>(parts.number_of_children());
    if (!Check(nParts == blocks.size(),
               where + ": expected " + std::to_string(blocks.size()) + " partitions, got " +
                 std::to_string(nParts)))
    {
      ok = false;
      continue;
    }
    for (size_t p = 0; p < nParts; ++p)
    {
      const conduit::Node& part = parts[static_cast<conduit::index_t>(p)];
      const size_t cells = irtest::NumberOfCells(*ir, part);
      ok &= Check(cells == CellsOf(blocks[p]),
                  where + " partition " + std::to_string(p) + ": expected " +
                    std::to_string(CellsOf(blocks[p])) + " cells (block " +
                    std::to_string(blocks[p]) + "), got " + std::to_string(cells));
      if (name == "grid")
      {
        ok &= cgir::CheckCellGrid(
          *ir, part, GridOptions(blocks[p]), where + " partition " + std::to_string(p));
      }
    }
  }
  return ok;
}

const std::string GroupsFileName = "pdc-item-blocks-groups.bp";

/// A data model of one data set of tetrahedra, with the variables FidesWriter
/// gives them. Read with it, a collection file, whose variables are under
/// the item names, is a file of one group per item.
const std::string TetsModel = R"({
  "tets": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "coordinate_system": {
      "array": { "array_type": "basic", "data_source": "source", "variable": "coordinates" }
    },
    "cell_set": {
      "cell_set_type": "single_type",
      "cell_type": "tetrahedron",
      "data_source": "source",
      "variable": "connectivity"
    }
  }
})";

/// Groups "a" and "b", of 2 and 3 blocks of tetrahedra.
void WriteGroupsFile()
{
  fides::OutputBuilder b;
  const std::vector<std::pair<std::string, size_t>> groups{ { "a", 2 }, { "b", 3 } };
  for (const auto& [name, count] : groups)
  {
    conduit::Node& item = irtest::AddItem(b, name);
    for (size_t p = 0; p < count; ++p)
    {
      AddTets(b, item, CellsOf(p), 10.0 * static_cast<double>(p));
    }
  }
  Write(GroupsFileName, b);
}

/// Check that the partitions of \c item are the blocks \c blocks (by their
/// cell counts).
bool CheckBlocks(const fides::OutputBuilder& ir,
                 const conduit::Node* item,
                 const std::vector<size_t>& blocks,
                 const std::string& where)
{
  const size_t nParts =
    item ? static_cast<size_t>(irtest::Partitions(*item).number_of_children()) : 0;
  if (!Check(nParts == blocks.size(),
             where + ": expected " + std::to_string(blocks.size()) + " partitions, got " +
               std::to_string(nParts)))
  {
    return false;
  }
  bool ok = true;
  for (size_t p = 0; p < nParts; ++p)
  {
    const size_t cells =
      irtest::NumberOfCells(ir, irtest::Partitions(*item)[static_cast<conduit::index_t>(p)]);
    ok &= Check(cells == CellsOf(blocks[p]),
                where + " partition " + std::to_string(p) + ": expected " +
                  std::to_string(CellsOf(blocks[p])) + " cells (block " +
                  std::to_string(blocks[p]) + "), got " + std::to_string(cells));
  }
  return ok;
}

/// Read the groups file with \c selections, which do not pick a group: the
/// reader makes an item of each group. Check that group "a" holds blocks
/// \c a and group "b" blocks \c b.
bool CheckGroups(const fides::metadata::MetaData& selections,
                 const std::vector<size_t>& a,
                 const std::vector<size_t>& b,
                 const std::string& label)
{
  fides::io::DataSetReader reader(TetsModel, fides::io::DataSetReader::DataModelInput::JSONString);
  std::shared_ptr<fides::OutputBuilder> ir;
  try
  {
    ir = reader.ReadDataSet(irtest::Paths(GroupsFileName), selections);
  }
  catch (const std::exception& e)
  {
    return Check(false, label + ": read threw: " + e.what());
  }
  const conduit::Node& items = irtest::Items(*ir);
  if (!Check(items.number_of_children() == 2, label + ": expected a collection of 2 items"))
  {
    return false;
  }
  bool ok = true;
  const std::vector<std::pair<std::string, std::vector<size_t>>> expected{ { "a", a }, { "b", b } };
  for (conduit::index_t i = 0; i < 2; ++i)
  {
    const auto& [name, blocks] = expected[static_cast<size_t>(i)];
    const std::string where = label + " group '" + name + "'";
    const std::string readName = irtest::ItemName(items[i]);
    ok &= Check(name == readName, where + ": read back as '" + readName + "'");
    ok &= CheckBlocks(*ir, &items[i], blocks, where);
  }
  return ok;
}

/// Read group \c group of the groups file, picked with GROUP_SELECTION, with
/// \c selections, and check that the data set read holds blocks \c blocks.
bool CheckGroup(fides::metadata::MetaData selections,
                const std::string& group,
                const std::vector<size_t>& blocks,
                const std::string& label)
{
  selections.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(group));
  fides::io::DataSetReader reader(TetsModel, fides::io::DataSetReader::DataModelInput::JSONString);
  std::shared_ptr<fides::OutputBuilder> ir;
  try
  {
    ir = reader.ReadDataSet(irtest::Paths(GroupsFileName), selections);
  }
  catch (const std::exception& e)
  {
    return Check(false, label + ": read threw: " + e.what());
  }
  // One data set: a single item.
  const conduit::Node& items = irtest::Items(*ir);
  if (!Check(items.number_of_children() == 1,
             label + ": expected one data set, got " + std::to_string(items.number_of_children()) +
               " items"))
  {
    return false;
  }
  return CheckBlocks(*ir, &items[0], blocks, label + " group '" + group + "'");
}

/// The per-item block selections for the groups of a file read with a data
/// model of one data set.
bool TestGroups()
{
  irtest::RemoveBP(GroupsFileName);
  WriteGroupsFile();
  const auto shared = fides::metadata::Vector<size_t>({ 1 });
  const BlockMap onlyB({ { "b", { 0, 2 } } });

  bool ok = true;
  // Without a group selected, every group is an item.
  ok &= CheckGroups(fides::metadata::MetaData{}, { 0, 1 }, { 0, 1, 2 }, "groups: all blocks");
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(),
            BlockMap({ { "a", { 1 } }, { "b", { 0, 2 } } }));
    ok &= CheckGroups(sel, { 1 }, { 0, 2 }, "groups: an entry per group");
  }
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::BLOCK_SELECTION(), shared);
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), onlyB);
    ok &= CheckGroups(sel, { 1 }, { 0, 2 }, "groups: fallback to BLOCK_SELECTION");
  }
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), onlyB);
    ok &= CheckGroups(sel, { 0, 1 }, { 0, 2 }, "groups: fallback to all blocks");
  }

  // With a group selected, its entry applies, and not those of other groups.
  ok &= CheckGroup(fides::metadata::MetaData{}, "b", { 0, 1, 2 }, "selected group: all blocks");
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::BLOCK_SELECTION(), shared);
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), onlyB);
    ok &= CheckGroup(sel, "b", { 0, 2 }, "selected group: its entry");
    ok &= CheckGroup(sel, "a", { 1 }, "selected group: fallback to BLOCK_SELECTION");
  }
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), onlyB);
    ok &= CheckGroup(sel, "a", { 0, 1 }, "selected group: fallback to all blocks");
  }
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "b", std::vector<size_t>{} } }));
    ok &= CheckGroup(sel, "b", {}, "selected group: no blocks");
  }
  // An entry that names no group is refused: the group it was meant for
  // would read all of its blocks.
  {
    fides::metadata::MetaData sel;
    sel.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "a", { 1 } }, { "B", { 0 } } }));
    const std::string expected = "DATASET_BLOCK_SELECTION has an entry for 'B', which is not the "
                                 "name of an item to read from (the items are 'a', 'b')";
    auto read = [&](bool selectGroup) {
      fides::metadata::MetaData selections = sel;
      if (selectGroup)
      {
        selections.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String("a"));
      }
      fides::io::DataSetReader reader(TetsModel,
                                      fides::io::DataSetReader::DataModelInput::JSONString);
      reader.ReadDataSet(irtest::Paths(GroupsFileName), selections);
    };
    ok &= irtest::Throws([&]() { read(false); }, expected, "groups: entry for an unknown group");
    ok &=
      irtest::Throws([&]() { read(true); }, expected, "selected group: entry for an unknown group");
  }

  irtest::RemoveBP(GroupsFileName);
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
  irtest::RemoveBP(FileName);
  WriteFile();

  bool ok = true;
  ok &= Check(cgir::NumberOfBlocks(FileName, "grid") == 2, "grid: NUMBER_OF_BLOCKS != 2");
  ok &= Check(cgir::NumberOfBlocks(FileName, "tets") == 3, "tets: NUMBER_OF_BLOCKS != 3");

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

  // An entry that names no item is refused, since the item it was meant for
  // would silently read all of its blocks.
  ok &= irtest::Throws(
    [&]() {
      fides::metadata::MetaData sel;
      sel.Set(fides::keys::DATASET_BLOCK_SELECTION(),
              BlockMap({ { "grid", { 1 } }, { "Tets", { 0, 2 } } }));
      fides::io::DataSetReader reader(FileName, fides::io::DataSetReader::DataModelInput::BPFile);
      reader.ReadDataSet(irtest::Paths(FileName), sel);
    },
    "DATASET_BLOCK_SELECTION has an entry for 'Tets', which is not the name of an item to read "
    "from (the items are 'grid', 'tets')",
    "entry for an unknown item");

  irtest::RemoveBP(FileName);
  ok &= TestGroups();
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
