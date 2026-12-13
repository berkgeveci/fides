//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// MPI tests (3 ranks) for cell_grid writes through fides::io::DataSetWriter,
// for the BP4 and BP5 engines: single items with empty ranks (including rank
// 0), several partitions per rank and ranks that only get data in a later
// step; partitions and ranks without cells of some cell type (BP5 only);
// collections of cell-grid and data-set items spread over the ranks, also of
// the partitions VTK gives for grids made by vtkUnstructuredGridToCellGrid;
// static attributes in collections (rule 8, and the ranks agreeing on their
// names); and mismatches, also ones only one rank can see, that must fail on
// every rank rather than leave some waiting. Files are read back on rank 0
// without MPI.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "IRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#include <mpi.h>

#include <cmath>
#include <functional>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace
{

using cgir::Check;

int Rank()
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

/// Combine a per-rank result: true only when every rank passed.
bool AllRanks(bool ok)
{
  int mine = ok ? 1 : 0;
  int all = 0;
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return all == 1;
}

/// Run \c check on rank 0 only and share its result.
bool OnRankZero(const std::function<bool()>& check)
{
  int ok = 1;
  if (Rank() == 0)
  {
    ok = check() ? 1 : 0;
  }
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
  return ok == 1;
}

void RemoveOnRankZero(const std::string& filename)
{
  if (Rank() == 0)
  {
    cgir::RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);
}

cgir::CellGridOptions Options(double offset)
{
  cgir::CellGridOptions o;
  o.CellTypes = { "vtkDGHex", "vtkDGTet" };
  o.Scalars = { "scalar0", "scalar1" };
  o.Offset = offset;
  return o;
}

/// One uniform partition with a point field density = base + point.
void AddUniformPartition(fides::OutputBuilder& b, conduit::Node& item, double base)
{
  conduit::Node& part = b.AddPartition(item);
  const int64_t dims[3] = { 3, 3, 3 };
  const double origin[3] = { 0.0, 0.0, 0.0 };
  const double spacing[3] = { 0.1, 0.1, 0.1 };
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set(dims, 3);
  part["coordinate_system/origin"].set(origin, 3);
  part["coordinate_system/spacing"].set(spacing, 3);
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims, 3);
  std::vector<double> density(27);
  for (int i = 0; i < 27; ++i)
  {
    density[static_cast<size_t>(i)] = base + i;
  }
  conduit::Node& field = part["fields"].append();
  field["name"] = "density";
  field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
  b.BindBuffer(field, "values", cgir::WrapVec(std::move(density)));
}

/// Per step, the options of this rank's partitions.
using RankSteps = std::vector<std::vector<cgir::CellGridOptions>>;

void WriteSingle(const std::string& filename,
                 const std::string& engine,
                 const RankSteps& steps,
                 const std::set<std::string>& staticAttributes = {})
{
  fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  for (const auto& step : steps)
  {
    fides::OutputBuilder b;
    cgir::AddCellGridItem(b, "", step);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
  }
  writer.Close();
}

/// Write a single item where rank r holds \c perRank[r][step], then check
/// on rank 0 that each step reads back as the partitions of all ranks in
/// rank order.
bool RoundTrip(const std::string& label,
               const std::string& engine,
               const std::vector<RankSteps>& perRank)
{
  const std::string filename = "test-cellgrid-write-mpi-" + label + "-" + engine + ".bp";
  RemoveOnRankZero(filename);
  WriteSingle(filename, engine, perRank[static_cast<size_t>(Rank())]);
  MPI_Barrier(MPI_COMM_WORLD);

  return OnRankZero([&]() {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
    fides::metadata::MetaData selections;
    bool ok = true;
    for (size_t step = 0; step < perRank[0].size(); ++step)
    {
      std::vector<cgir::CellGridOptions> expected;
      for (const auto& rankSteps : perRank)
      {
        expected.insert(expected.end(), rankSteps[step].begin(), rankSteps[step].end());
      }
      const std::string where = label + " (" + engine + ") step " + std::to_string(step);
      if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
                 where + ": PrepareNextStep failed"))
      {
        return false;
      }
      if (expected.empty())
      {
        continue;
      }
      auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
      const conduit::Node& items = cgir::Items(*ir);
      if (!Check(items.number_of_children() == 1 &&
                   cgir::NumberOfPartitions(items[0]) ==
                     static_cast<conduit::index_t>(expected.size()),
                 where + ": expected " + std::to_string(expected.size()) + " partitions"))
      {
        ok = false;
        continue;
      }
      for (size_t p = 0; p < expected.size(); ++p)
      {
        ok = cgir::CheckCellGrid(*ir,
                                 items[0]["partitions"][static_cast<conduit::index_t>(p)],
                                 expected[p],
                                 where + " partition " + std::to_string(p)) &&
          ok;
      }
    }
    return ok;
  });
}

bool TestSingle(const std::string& engine)
{
  bool ok = true;
  // All ranks have data; rank 1 has two partitions.
  ok =
    RoundTrip(
      "all",
      engine,
      { { { Options(0.0) } }, { { Options(100.0), Options(110.0) } }, { { Options(200.0) } } }) &&
    ok;
  // Rank 0 has nothing: the structure and attributes come from rank 1.
  ok = RoundTrip("rank0-empty",
                 engine,
                 { { {} }, { { Options(100.0) } }, { { Options(200.0), Options(210.0) } } }) &&
    ok;
  // The last rank has nothing.
  ok =
    RoundTrip("last-empty", engine, { { { Options(0.0) } }, { { Options(100.0) } }, { {} } }) && ok;
  // Rank 0 and rank 2 get data only in the second step; they must still
  // have the variables defined from the first.
  ok = RoundTrip("late",
                 engine,
                 { { {}, { Options(10.0) } },
                   { { Options(100.0) }, { Options(110.0) } },
                   { {}, { Options(210.0) } } }) &&
    ok;
  if (Rank() == 0 && ok)
  {
    std::cout << "TestSingle (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// Every rank must throw (none may be left waiting in a collective call),
/// and the rank that caused it must say what was wrong.
bool AllRanksThrow(const std::function<void()>& write,
                   int culprit,
                   const std::string& culpritMessage,
                   const std::string& othersMessage,
                   const std::string& label)
{
  const bool ok = cgir::Throws(write,
                               Rank() == culprit ? culpritMessage : othersMessage,
                               label + " on rank " + std::to_string(Rank()));
  return AllRanks(ok);
}

/// Every rank throws the same message, which starts with \c message (no
/// "MPI rank <r> failed: " prefix): the ranks found the error together.
bool AllRanksThrowSame(const std::function<void()>& write,
                       const std::string& message,
                       const std::string& label)
{
  std::string what;
  try
  {
    write();
  }
  catch (const std::exception& e)
  {
    what = e.what();
  }
  const bool ok = Check(what.rfind(message, 0) == 0,
                        label + " on rank " + std::to_string(Rank()) + ": expected an error " +
                          "starting with '" + message + "', got '" + what + "'");
  return AllRanks(ok);
}

bool TestErrors(const std::string& engine)
{
  const std::string filename = "test-cellgrid-write-mpi-errors-" + engine + ".bp";
  bool ok = true;

  auto writeWith = [&](const cgir::CellGridOptions& mine) {
    return [&, mine]() {
      RemoveOnRankZero(filename);
      WriteSingle(filename, engine, { { mine } });
    };
  };

  cgir::CellGridOptions order2 = Options(0.0);
  order2.ShapeOrder = 2;
  // The ranks find a structure that differs together, and name the ranks.
  ok = AllRanksThrowSame(writeWith(Rank() == 1 ? order2 : Options(0.0)),
                         "Cell grid differs between MPI rank 0 and rank 1: "
                         "'shape/vtkDGHex/order' is 1 vs 2",
                         "errors: structure differs on rank 1") &&
    ok;

  cgir::CellGridOptions floats = Options(0.0);
  floats.FloatScalars = true;
  ok = AllRanksThrowSame(writeWith(Rank() == 2 ? floats : Options(0.0)),
                         "Cell grid differs between MPI rank 0 and rank 2: variable "
                         "'scalar0/vtkDGHex'",
                         "errors: element type differs on rank 2") &&
    ok;

  // A partition on rank 1 has a cell type registered without cells. It
  // puts empty blocks of that type's variables (rule 3 of the write rules),
  // which only BP5 and SST read back, and only rank 1 sees that it needs
  // them: BP4 refuses the write on every rank, BP5 writes it, and the
  // partition reads back without the cell type.
  cgir::CellGridOptions noTets = Options(0.0);
  noTets.CellCounts = { 2, 0 };
  if (engine == "BP4")
  {
    ok = AllRanksThrow(writeWith(Rank() == 1 ? noTets : Options(0.0)),
                       1,
                       "Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
                       "MPI rank 1 failed: Cell grid, partition 0: has no cells",
                       "errors: BP4, cell type without cells on rank 1") &&
      ok;
  }
  else
  {
    const std::string label = "errors: cell type without cells on rank 1 (" + engine + ")";
    std::string error;
    try
    {
      writeWith(Rank() == 1 ? noTets : Options(0.0))();
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    ok = AllRanks(Check(error.empty(),
                        label + ": written on rank " + std::to_string(Rank()) + ": " + error)) &&
      ok;
    MPI_Barrier(MPI_COMM_WORLD);
    ok = OnRankZero([&]() {
           auto ir = cgir::ReadIR(filename);
           const conduit::Node& items = cgir::Items(*ir);
           if (!Check(items.number_of_children() == 1 && cgir::NumberOfPartitions(items[0]) == 3,
                      label + ": expected 1 item of 3 partitions"))
           {
             return false;
           }
           bool good = true;
           for (conduit::index_t r : { 0, 1, 2 })
           {
             good = cgir::CheckCellGrid(*ir,
                                        items[0]["partitions"][r],
                                        r == 1 ? noTets : Options(0.0),
                                        label + " partition " + std::to_string(r)) &&
               good;
           }
           return good;
         }) &&
      ok;
  }

  // A static shape cannot be combined with ranks that only get data later.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           WriteSingle(filename,
                       engine,
                       { Rank() == 1 ? std::vector<cgir::CellGridOptions>{ Options(0.0) }
                                     : std::vector<cgir::CellGridOptions>{},
                         { Options(0.0) } },
                       { "shape" });
         },
         -1,
         "",
         "cannot change or disappear between steps, but this MPI rank has 1 partitions in this "
         "step and had 0 in the first",
         "errors: static shape with a changing partition count") &&
    ok;

  // Nor with a partition that moves to another rank: the number of
  // partitions over all ranks stays the same, but the reader would reuse the
  // static arrays of the first step's blocks.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           WriteSingle(filename,
                       engine,
                       { Rank() == 0 ? std::vector<cgir::CellGridOptions>{ Options(0.0) }
                                     : std::vector<cgir::CellGridOptions>{},
                         Rank() == 1 ? std::vector<cgir::CellGridOptions>{ Options(0.0) }
                                     : std::vector<cgir::CellGridOptions>{} },
                       { "shape" });
         },
         -1,
         "",
         "cannot change or disappear between steps, but this MPI rank has 0 partitions in this "
         "step and had 1 in the first",
         "errors: static shape with a partition that moves to another rank") &&
    ok;

  // Rank 2 writes a data set where the others write cell grids.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
           fides::OutputBuilder b;
           conduit::Node& item = cgir::AddItem(b);
           if (Rank() == 2)
           {
             AddUniformPartition(b, item, 0.0);
           }
           else
           {
             cgir::AddCellGridPartition(b, item, Options(0.0));
           }
           writer.BeginStep();
           writer.Write(b);
           writer.EndStep();
         },
         -1,
         "",
         "disagree on what this step writes",
         "errors: data set on one rank, cell grid on the others") &&
    ok;

  if (Rank() == 0 && ok)
  {
    std::cout << "TestErrors (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// One item of a collection test: per step and rank, the offsets of the
/// rank's partitions (cell grids of the item's options, or uniform grids
/// whose density starts at the offset).
struct CollectionItemSpec
{
  std::string Name;
  bool Grid;
  cgir::CellGridOptions Options;
  std::vector<std::vector<std::vector<double>>> Offsets; // [step][rank][partition]
};

cgir::CellGridOptions WithOffset(cgir::CellGridOptions o, double offset)
{
  o.Offset = offset;
  return o;
}

/// Add the items of \c items, with this rank's partitions of step \c step;
/// the cell-grid items only with \c withGrids.
void AddCollectionStep(fides::OutputBuilder& b,
                       const std::vector<CollectionItemSpec>& items,
                       size_t step,
                       bool withGrids = true)
{
  for (const auto& item : items)
  {
    if (item.Grid && !withGrids)
    {
      continue;
    }
    conduit::Node& node = cgir::AddItem(b, item.Name);
    node["partitions"].set(conduit::DataType::list());
    for (const double offset : item.Offsets[step][static_cast<size_t>(Rank())])
    {
      if (item.Grid)
      {
        cgir::AddCellGridPartition(b, node, WithOffset(item.Options, offset));
      }
      else
      {
        AddUniformPartition(b, node, offset);
      }
    }
  }
}

/// Check the items of \c ir against step \c step of \c items: the
/// partitions of all ranks, in rank order.
bool CheckCollectionStep(const fides::OutputBuilder& ir,
                         const std::vector<CollectionItemSpec>& items,
                         size_t step,
                         const std::string& where)
{
  const conduit::Node& readItems = cgir::Items(ir);
  if (!Check(readItems.number_of_children() == static_cast<conduit::index_t>(items.size()),
             where + ": expected " + std::to_string(items.size()) + " items"))
  {
    return false;
  }
  bool ok = true;
  for (size_t i = 0; i < items.size(); ++i)
  {
    const auto& item = items[i];
    const conduit::Node& node = readItems[static_cast<conduit::index_t>(i)];
    const std::string label = where + " item '" + item.Name + "'";
    ok = Check(node.has_child("name") && node["name"].as_string() == item.Name,
               label + ": wrong name") &&
      ok;
    std::vector<double> offsets;
    for (const auto& rank : item.Offsets[step])
    {
      offsets.insert(offsets.end(), rank.begin(), rank.end());
    }
    if (!Check(cgir::NumberOfPartitions(node) == static_cast<conduit::index_t>(offsets.size()),
               label + ": expected " + std::to_string(offsets.size()) + " partitions, got " +
                 std::to_string(cgir::NumberOfPartitions(node))))
    {
      ok = false;
      continue;
    }
    for (size_t p = 0; p < offsets.size(); ++p)
    {
      const conduit::Node& part = node["partitions"][static_cast<conduit::index_t>(p)];
      const std::string at = label + " partition " + std::to_string(p);
      if (item.Grid)
      {
        ok = cgir::CheckCellGrid(ir, part, WithOffset(item.Options, offsets[p]), at) && ok;
        continue;
      }
      const conduit::Node* density =
        part.has_child("fields") ? cgir::FindNamed(part["fields"], "name", "density") : nullptr;
      const auto values = density ? cgir::Values(ir, *density, "values") : std::vector<double>{};
      ok = Check(!values.empty() && std::abs(values[0] - offsets[p]) < 1e-12,
                 at + ": density mismatch") &&
        ok;
    }
  }
  return ok;
}

/// Collections of cell-grid items and a data-set item, with the items'
/// data on different ranks, ranks without anything for an item, a rank
/// with nothing at all (rank 0 included), a rank without data for an item
/// in the first step that writes it later, items whose data is on one rank
/// each (never the same one), and an item without data on any rank in a
/// step (rule 1). Each step reads back by streaming and by random access,
/// with its time.
bool TestCollection(const std::string& engine)
{
  const int rank = Rank();
  // "both" has the cell types of "tets" and more, and shares the shape
  // attribute with it.
  const auto both = Options(0.0);
  cgir::CellGridOptions tets;
  tets.CellTypes = { "vtkDGTet" };
  tets.Scalars = { "temperature" };
  const cgir::CellGridOptions hexes;
  struct Layout
  {
    std::string Label;
    std::vector<CollectionItemSpec> Items;
  };
  // Per layout, [step][rank][partition] for each item.
  const std::vector<Layout> layouts{
    { "spread",
      { { "tets",
          true,
          tets,
          { { {}, {}, { 50.0, 51.0 } }, { { 60.0 }, {}, {} }, { {}, {}, {} } } },
        { "grid",
          false,
          {},
          { { {}, { 100.0 }, { 200.0 } }, { {}, { 110.0 }, {} }, { {}, { 120.0 }, { 220.0 } } } },
        { "both",
          true,
          both,
          { { { 5.0 }, {}, {} }, { {}, { 15.0 }, { 16.0, 17.0 } }, { {}, {}, { 25.0 } } } } } },
    // Rank 0 has nothing in any step: every item's structure and schema
    // body come from other ranks. Rank 2 has no data for "tets" and "grid"
    // in the first step, and writes both later.
    { "rank0-empty",
      { { "tets", true, tets, { { {}, { 50.0 }, {} }, { {}, {}, { 60.0 } } } },
        { "grid", false, {}, { { {}, { 100.0 }, {} }, { {}, { 110.0 }, { 210.0 } } } },
        { "both", true, both, { { {}, { 5.0 }, { 6.0 } }, { {}, {}, {} } } } } },
    // "tets" has data only on rank 2 and "hexes" only on rank 0, so the
    // rank defining an item's schema entry is never the same; the data-set
    // item "grid" is empty on rank 0.
    { "one-rank-each",
      { { "tets", true, tets, { { {}, {}, { 50.0, 50.0 } } } },
        { "grid", false, {}, { { {}, { 100.0 }, { 200.0 } } } },
        { "hexes", true, hexes, { { { 5.0 }, {}, {} } } } } },
  };

  bool ok = true;
  for (const auto& layout : layouts)
  {
    const std::string filename =
      "test-cellgrid-write-mpi-pdc-" + layout.Label + "-" + engine + ".bp";
    const std::string where = "collection " + layout.Label + " (" + engine + ")";
    RemoveOnRankZero(filename);
    const size_t steps = layout.Items[0].Offsets.size();
    try
    {
      fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      for (size_t step = 0; step < steps; ++step)
      {
        fides::OutputBuilder b;
        AddCollectionStep(b, layout.Items, step);
        writer.BeginStep();
        writer.SetCurrentTime(static_cast<double>(step));
        writer.Write(b);
        writer.EndStep();
      }
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, where + " on rank " + std::to_string(rank) + ": write threw " + e.what());
    }
    ok = AllRanks(ok);
    MPI_Barrier(MPI_COMM_WORLD);
    if (!ok)
    {
      break;
    }

    auto readBack = [&]() {
      bool result = true;
      try
      {
        fides::io::DataSetReader reader(
          filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
        fides::metadata::MetaData selections;
        // Streaming a BP4 cell grid whose partition count goes down
        // from one step to the next aborts the reader (an ADIOS2
        // exception escapes it), with a single cell grid too: only
        // random access is checked for BP4.
        for (size_t step = 0; engine != "BP4" && step <= steps; ++step)
        {
          const auto status = reader.PrepareNextStep(cgir::Paths(filename));
          if (step == steps)
          {
            result = Check(status == fides::StepStatus::EndOfStream,
                           where + ": stream: more steps than written") &&
              result;
            break;
          }
          const std::string at = where + ": stream step " + std::to_string(step);
          if (!Check(status == fides::StepStatus::OK, at + ": missing"))
          {
            return false;
          }
          auto md = reader.ReadMetaData(cgir::Paths(filename));
          result = Check(md.Has(fides::keys::TIME_VALUE()) &&
                           md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data ==
                             static_cast<double>(step),
                         at + ": wrong or no time") &&
            result;
          auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
          result = CheckCollectionStep(*ir, layout.Items, step, at) && result;
        }
        for (size_t step = 0; step < steps; ++step)
        {
          fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
          auto m = r.ReadMetaData(cgir::Paths(filename));
          if (step == 0)
          {
            result =
              Check(m.Has(fides::keys::NUMBER_OF_STEPS()) &&
                      m.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems ==
                        steps,
                    where + ": random: wrong number of steps") &&
              result;
          }
          m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
          auto ir = r.ReadDataSet(cgir::Paths(filename), m);
          result = CheckCollectionStep(
                     *ir, layout.Items, step, where + ": random step " + std::to_string(step)) &&
            result;
        }
      }
      catch (const std::exception& e)
      {
        result = Check(false, where + ": read threw " + e.what());
      }
      return result;
    };
    ok = OnRankZero(readBack) && ok;
  }

  if (rank == 0 && ok)
  {
    std::cout << "TestCollection (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// Rule 8 per rank, for a cell-grid item with a static attribute: a step
/// in which a partition moves from rank 1 to rank 0, with the same number
/// of partitions over all ranks, is refused on every rank (the reader pairs
/// the static arrays with the blocks by position, and the blocks are in
/// rank order); the next step, with the partitions back where they were,
/// is written, and the file reads back with the steps written.
bool TestStaticItem(const std::string& engine)
{
  const int rank = Rank();
  const std::string filename = "test-cellgrid-write-mpi-pdc-static-" + engine + ".bp";
  const std::string where = "static item (" + engine + ")";
  RemoveOnRankZero(filename);
  // [step][rank][partition], for the steps written.
  const CollectionItemSpec item{ "x", true, Options(0.0), { { { 0.0 }, { 10.0 }, {} } } };
  const CollectionItemSpec moved{ "x", true, Options(0.0), { { { 0.0, 10.0 }, {}, {} } } };
  auto write = [&](fides::io::DataSetWriter& writer, const CollectionItemSpec& spec) {
    fides::OutputBuilder b;
    AddCollectionStep(b, { spec }, 0);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
  };

  bool ok = true;
  try
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes({ "scalar0" });
    write(writer, item);
    ok = AllRanksThrow([&]() { write(writer, moved); },
                       0,
                       "Collection item 'x' has static cell attributes, so its partitions cannot "
                       "change or disappear between steps, but this MPI rank has 2 partitions in "
                       "this step and had 1 in the first",
                       "MPI rank 0 failed: Collection item 'x' has static cell attributes",
                       where + ": partitions moved between ranks") &&
      ok;
    write(writer, item);
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, where + " on rank " + std::to_string(rank) + ": write threw " + e.what());
  }
  ok = AllRanks(ok);
  MPI_Barrier(MPI_COMM_WORLD);

  auto readBack = [&]() {
    bool result = true;
    try
    {
      for (size_t step = 0; step < 2; ++step)
      {
        fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
        auto m = r.ReadMetaData(cgir::Paths(filename));
        if (step == 0)
        {
          result =
            Check(m.Has(fides::keys::NUMBER_OF_STEPS()) &&
                    m.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems == 2,
                  where + ": random: wrong number of steps") &&
            result;
        }
        m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        auto ir = r.ReadDataSet(cgir::Paths(filename), m);
        result =
          CheckCollectionStep(*ir, { item }, 0, where + ": random step " + std::to_string(step)) &&
          result;
      }
    }
    catch (const std::exception& e)
    {
      result = Check(false, where + ": read threw " + e.what());
    }
    return result;
  };
  ok = OnRankZero(readBack) && ok;

  if (rank == 0 && ok)
  {
    std::cout << "TestStaticItem (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// The ranks must give the same names to SetStaticCellAttributes when a
/// collection has a cell-grid item: every rank writes the schema, which
/// marks the static attributes, and checks rule 8 with its own names. Rank
/// 2 gives other names: the write is refused on every rank, rank 0 (which
/// has no data for the cell-grid item) included, with the same message, and
/// the writer closes. A collection of data-set items only is not concerned
/// and is written. With the same names on every rank, the collection is
/// written and reads back.
bool TestStaticNamesDiffer(const std::string& engine)
{
  const int rank = Rank();
  const std::string filename = "test-cellgrid-write-mpi-static-names-" + engine + ".bp";
  const std::string where = "static names differ (" + engine + ")";
  const std::vector<CollectionItemSpec> items{
    { "x", true, Options(0.0), { { {}, { 10.0 }, { 20.0 } } } },
    { "img", false, {}, { { { 0.0 }, { 1.0 }, { 2.0 } } } },
  };
  auto step = [&](bool withGrid) {
    auto b = std::make_shared<fides::OutputBuilder>();
    AddCollectionStep(*b, items, 0, withGrid);
    return b;
  };
  const std::set<std::string> names{ "scalar0" };
  const std::set<std::string> otherNames{ "scalar0", "scalar1" };

  bool ok = true;
  RemoveOnRankZero(filename);
  try
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(rank == 2 ? otherNames : names);
    writer.BeginStep();
    auto b = step(true);
    ok = AllRanksThrowSame([&]() { writer.Write(*b); },
                           "FidesWriter: SetStaticCellAttributes() was given different attribute "
                           "names on MPI rank 0 and rank 2",
                           where + ": cell-grid item") &&
      ok;
    ok = AllRanks(Check(!writer.IsStepOpen(), where + ": the refused step is still open")) && ok;
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, where + " on rank " + std::to_string(rank) + ": threw " + e.what());
  }
  ok = AllRanks(ok);

  // Data-set items only: the static names do not matter.
  RemoveOnRankZero(filename);
  try
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(rank == 2 ? otherNames : names);
    writer.BeginStep();
    writer.Write(*step(false));
    writer.EndStep();
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false,
               where + ": data sets only, on rank " + std::to_string(rank) + ": threw " + e.what());
  }
  ok = AllRanks(ok);

  // The same names on every rank.
  RemoveOnRankZero(filename);
  try
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(names);
    writer.BeginStep();
    writer.Write(*step(true));
    writer.EndStep();
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok =
      Check(false, where + ": same names, on rank " + std::to_string(rank) + ": threw " + e.what());
  }
  ok = AllRanks(ok);
  MPI_Barrier(MPI_COMM_WORLD);
  ok = OnRankZero([&]() {
         try
         {
           fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
           auto m = r.ReadMetaData(cgir::Paths(filename));
           m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(0));
           auto ir = r.ReadDataSet(cgir::Paths(filename), m);
           return CheckCollectionStep(*ir, items, 0, where + ": same names");
         }
         catch (const std::exception& e)
         {
           return Check(false, where + ": same names, read threw " + std::string(e.what()));
         }
       }) &&
    ok;

  if (rank == 0 && ok)
  {
    std::cout << "TestStaticNamesDiffer (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// One partition made by cgir::AddConvertedPartition: its cubes and x
/// offset.
struct Converted
{
  std::string Kinds;
  double X0;
};

/// The partitions VTK gives for grids made by vtkUnstructuredGridToCellGrid
/// (cgir::AddConvertedPartition) in a collection spread over the ranks: an
/// item of hexes, an item of tets, and an item with both, in which the two
/// cell types share each field's array. The array is named after each cell
/// type using it, so the three items define the attributes they share
/// alike, and the partitions of the item with both, on any rank, agree on
/// their variable names. Every partition of an item has the same cell
/// types. Each step is read back on rank 0 by random access and compared
/// with the same partitions built there.
bool TestConvertedCollection(const std::string& engine)
{
  const int rank = Rank();
  const std::string filename = "test-cellgrid-write-mpi-converted-" + engine + ".bp";
  const std::string where = "converted collection (" + engine + ")";
  RemoveOnRankZero(filename);
  struct Item
  {
    std::string Name;
    std::vector<std::vector<std::vector<Converted>>> Parts; // [step][rank][partition]
  };
  const std::vector<Item> items{
    { "hexes", { { { { "hh", 0.0 } }, {}, { { "h", 10.0 } } }, { {}, { { "hhh", 20.0 } }, {} } } },
    { "tets", { { {}, { { "t", 30.0 } }, { { "tt", 40.0 } } }, { { { "t", 50.0 } }, {}, {} } } },
    { "mix",
      { { { { "ht", 100.0 } }, { { "th", 110.0 }, { "hht", 120.0 } }, {} },
        { {}, { { "tth", 130.0 } }, { { "htt", 140.0 }, { "th", 150.0 } } } } },
  };
  const size_t steps = items[0].Parts.size();

  bool ok = true;
  try
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    for (size_t step = 0; step < steps; ++step)
    {
      fides::OutputBuilder b;
      for (const auto& item : items)
      {
        conduit::Node& node = cgir::AddItem(b, item.Name);
        node["partitions"].set(conduit::DataType::list());
        for (const auto& c : item.Parts[step][static_cast<size_t>(rank)])
        {
          cgir::AddConvertedPartition(b, node, c.Kinds, c.X0);
        }
      }
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    }
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, where + " on rank " + std::to_string(rank) + ": write threw " + e.what());
  }
  ok = AllRanks(ok);
  MPI_Barrier(MPI_COMM_WORLD);
  if (!ok)
  {
    return false;
  }

  ok = OnRankZero([&]() {
    bool result = true;
    try
    {
      for (size_t step = 0; step < steps; ++step)
      {
        const std::string at = where + ": step " + std::to_string(step);
        fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
        auto md = reader.ReadMetaData(cgir::Paths(filename));
        md.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        auto ir = reader.ReadDataSet(cgir::Paths(filename), md);
        const conduit::Node& readItems = cgir::Items(*ir);
        if (!Check(readItems.number_of_children() == static_cast<conduit::index_t>(items.size()),
                   at + ": expected " + std::to_string(items.size()) + " items"))
        {
          return false;
        }
        for (size_t i = 0; i < items.size(); ++i)
        {
          const std::string label = at + " item '" + items[i].Name + "'";
          fides::OutputBuilder expected;
          conduit::Node& expectedItem = cgir::AddItem(expected, items[i].Name);
          for (const auto& parts : items[i].Parts[step])
          {
            for (const auto& c : parts)
            {
              cgir::AddConvertedPartition(expected, expectedItem, c.Kinds, c.X0);
            }
          }
          const conduit::Node& readItem = readItems[static_cast<conduit::index_t>(i)];
          const conduit::index_t count = cgir::NumberOfPartitions(expectedItem);
          if (!Check(cgir::NumberOfPartitions(readItem) == count,
                     label + ": expected " + std::to_string(count) + " partitions"))
          {
            result = false;
            continue;
          }
          for (conduit::index_t p = 0; p < count; ++p)
          {
            result = cgir::SameCellGrid(expected,
                                        expectedItem["partitions"][p],
                                        *ir,
                                        readItem["partitions"][p],
                                        label + " partition " + std::to_string(p)) &&
              result;
          }
        }
      }
    }
    catch (const std::exception& e)
    {
      result = Check(false, where + ": read threw " + e.what());
    }
    return result;
  });

  if (rank == 0 && ok)
  {
    std::cout << "TestConvertedCollection (" << engine << ") passed" << std::endl;
  }
  return ok;
}

cgir::CellGridOptions Only(const std::string& cellType, double offset)
{
  cgir::CellGridOptions o = Options(offset);
  o.CellTypes = { cellType };
  return o;
}

/// vtkDGTet registered, with its attributes, but without cells.
cgir::CellGridOptions ZeroTets(double offset)
{
  cgir::CellGridOptions o = Options(offset);
  o.CellCounts = { 2, 0 };
  return o;
}

/// Partitions without cells of some cell type, on ranks that each see only
/// part of the cell types: every rank must still put a block of every
/// variable, and the structure is the union over all ranks. BP5 only;
/// other engines refuse.
bool TestMissingCellTypes(const std::string& engine)
{
  const int rank = Rank();
  const auto hex = [](double offset) { return Only("vtkDGHex", offset); };
  const auto tet = [](double offset) { return Only("vtkDGTet", offset); };
  const std::vector<cgir::CellGridOptions> empty;
  bool ok = true;

  if (engine != "BP5")
  {
    // Only rank 2 lacks a cell type, and only once it knows what the other
    // ranks have: it tells them, in a single cell grid and in an item.
    const std::string filename = "test-cellgrid-write-mpi-missing-" + engine + ".bp";
    ok = AllRanksThrow(
           [&]() {
             RemoveOnRankZero(filename);
             WriteSingle(filename, engine, { { rank == 2 ? hex(0.0) : Options(0.0) } });
           },
           2,
           "Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
           "MPI rank 2 failed: Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
           "missing types: refused on " + engine) &&
      ok;
    ok = AllRanksThrow(
           [&]() {
             RemoveOnRankZero(filename);
             fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
             fides::OutputBuilder b;
             cgir::AddCellGridItem(b, "x", { rank == 2 ? hex(0.0) : Options(0.0) });
             writer.BeginStep();
             writer.Write(b);
             writer.EndStep();
             writer.Close();
           },
           2,
           "Collection item 'x', partition 0: has no cells of cell type 'vtkDGTet'",
           "MPI rank 2 failed: Collection item 'x', partition 0: has no cells of cell type",
           "missing types: item refused on " + engine) &&
      ok;
  }
  else
  {
    // In the first step, rank 0 has only hexes, rank 1 nothing and rank 2
    // only tets: the ranks with data share no cell type.
    ok = RoundTrip("missing",
                   engine,
                   { { { hex(0.0) }, { Options(10.0) } },
                     { {}, { tet(110.0), ZeroTets(120.0) } },
                     { { tet(200.0) }, { hex(210.0) } } }) &&
      ok;
    ok =
      RoundTrip(
        "zero",
        engine,
        { { { ZeroTets(0.0) } }, { { Options(100.0) } }, { { ZeroTets(200.0), hex(210.0) } } }) &&
      ok;

    // An item whose partitions lack cell types, next to one whose do not.
    const std::string filename = "test-cellgrid-write-mpi-missing-pdc.bp";
    RemoveOnRankZero(filename);
    const std::vector<std::vector<std::vector<cgir::CellGridOptions>>> mixed{
      { { hex(0.0) }, empty, { tet(200.0) } },
      { { tet(10.0) }, { ZeroTets(110.0) }, empty },
    };
    const std::vector<cgir::CellGridOptions> full{ Options(300.0) };
    {
      fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      for (const auto& step : mixed)
      {
        fides::OutputBuilder b;
        cgir::AddCellGridItem(b, "mixed", step[static_cast<size_t>(rank)]);
        cgir::AddCellGridItem(b, "full", rank == 1 ? full : empty);
        writer.BeginStep();
        writer.Write(b);
        writer.EndStep();
      }
      writer.Close();
    }
    MPI_Barrier(MPI_COMM_WORLD);
    auto readBack = [&]() {
      fides::io::DataSetReader reader(
        filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
      fides::metadata::MetaData selections;
      bool result = true;
      for (size_t step = 0; step < mixed.size(); ++step)
      {
        const std::string where = "missing types collection step " + std::to_string(step);
        if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
                   where + ": PrepareNextStep failed"))
        {
          return false;
        }
        auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
        const conduit::Node& readItems = cgir::Items(*ir);
        if (!Check(readItems.number_of_children() == 2, where + ": expected 2 items"))
        {
          result = false;
          continue;
        }
        std::vector<cgir::CellGridOptions> expected;
        for (const auto& perRank : mixed[step])
        {
          expected.insert(expected.end(), perRank.begin(), perRank.end());
        }
        const std::vector<std::vector<cgir::CellGridOptions>> items{ expected, full };
        for (size_t i = 0; i < items.size(); ++i)
        {
          const conduit::Node& item = readItems[static_cast<conduit::index_t>(i)];
          const std::string label = where + " item " + std::to_string(i);
          if (!Check(cgir::NumberOfPartitions(item) ==
                       static_cast<conduit::index_t>(items[i].size()),
                     label + ": wrong partition count"))
          {
            result = false;
            continue;
          }
          for (size_t p = 0; p < items[i].size(); ++p)
          {
            result = cgir::CheckCellGrid(*ir,
                                         item["partitions"][static_cast<conduit::index_t>(p)],
                                         items[i][p],
                                         label + " partition " + std::to_string(p)) &&
              result;
          }
        }
      }
      return result;
    };
    ok = OnRankZero(readBack) && ok;
  }

  // Ranks that both have a cell type must agree on it, also when neither is
  // rank 0: rank 1's tets differ from rank 2's.
  {
    const std::string filename = "test-cellgrid-write-mpi-missing-errors-" + engine + ".bp";
    cgir::CellGridOptions tetOrder2 = tet(0.0);
    tetOrder2.ShapeOrder = 2;
    const cgir::CellGridOptions notRankZero = rank == 1 ? tet(0.0) : tetOrder2;
    ok = AllRanksThrowSame(
           [&]() {
             RemoveOnRankZero(filename);
             WriteSingle(filename, engine, { { rank == 0 ? hex(0.0) : notRankZero } });
           },
           "Cell grid differs between MPI rank 1 and rank 2: 'shape/vtkDGTet/order' is 1 vs 2",
           "missing types: ranks disagree on a cell type") &&
      ok;
  }

  if (rank == 0 && ok)
  {
    std::cout << "TestMissingCellTypes (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// Failures that only one rank can see, found before the writer's first
/// collective call, must still reach every rank. Rank 1 mixes a data set
/// and a cell grid in an item, which DataSetWriter rejects when it
/// translates the IR; rank 2 mixes two data-set types, which the writer
/// rejects. Item kinds and item structures that differ between ranks are
/// refused from the agreed rows, with the same message on every rank.
bool TestLocalErrors(const std::string& engine)
{
  const std::string filename = "test-cellgrid-write-mpi-local-" + engine + ".bp";
  const int rank = Rank();
  bool ok = true;

  // What an item holds on this rank.
  enum class Holds
  {
    Nothing,
    Grid,
    Image,
    MixedKinds,
    MixedTypes,
    GridOrder2,
  };
  auto fill = [](fides::OutputBuilder& b, conduit::Node& item, Holds holds) {
    item["partitions"].set(conduit::DataType::list());
    cgir::CellGridOptions order2 = Options(0.0);
    order2.ShapeOrder = 2;
    switch (holds)
    {
      case Holds::Nothing:
        break;
      case Holds::Grid:
        cgir::AddCellGridPartition(b, item, Options(0.0));
        break;
      case Holds::GridOrder2:
        cgir::AddCellGridPartition(b, item, order2);
        break;
      case Holds::Image:
        AddUniformPartition(b, item, 0.0);
        break;
      case Holds::MixedKinds:
        cgir::AddCellGridPartition(b, item, Options(0.0));
        AddUniformPartition(b, item, 0.0);
        break;
      case Holds::MixedTypes:
      {
        // A uniform grid next to polydata of one point and no cells.
        AddUniformPartition(b, item, 0.0);
        conduit::Node& poly = b.AddPartition(item);
        irtest::SetExplicitPoints(b, poly, std::vector<double>{ 0.0, 0.0, 0.0 });
        irtest::SetPolyDataCells(b, poly, {});
        break;
      }
    }
  };
  // Write one unnamed item (Write of a single data set or cell grid), or
  // one item "x" (a collection).
  // What this rank holds: \c zero on rank 0, \c one on rank 1, \c other on
  // the remaining ranks.
  const auto byRank = [rank](Holds zero, Holds one, Holds other) {
    if (rank == 0)
    {
      return zero;
    }
    return rank == 1 ? one : other;
  };
  auto writeItem = [&](Holds holds, bool collection) {
    return [&, holds, collection]() {
      RemoveOnRankZero(filename);
      fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      fides::OutputBuilder b;
      fill(b, cgir::AddItem(b, collection ? "x" : ""), holds);
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    };
  };

  ok = AllRanksThrow(writeItem(rank == 1 ? Holds::MixedKinds : Holds::Grid, false),
                     1,
                     "DataSetWriter: item '' mixes data set and cell grid partitions",
                     "MPI rank 1 failed: DataSetWriter: item '' mixes data set and cell grid "
                     "partitions",
                     "local errors: Write, kinds mixed on rank 1") &&
    ok;
  ok = AllRanksThrow(writeItem(rank == 1 ? Holds::MixedKinds : Holds::Image, true),
                     1,
                     "DataSetWriter: item 'x' mixes data set and cell grid partitions",
                     "MPI rank 1 failed: DataSetWriter: item 'x' mixes data set and cell grid "
                     "partitions",
                     "local errors: collection, kinds mixed on rank 1") &&
    ok;
  ok = AllRanksThrow(writeItem(rank == 2 ? Holds::MixedTypes : Holds::Image, false),
                     2,
                     "All partitions must have the same CoordType and CellType",
                     "MPI rank 2 failed: All partitions must have the same CoordType",
                     "local errors: Write, data set types differ on rank 2") &&
    ok;
  ok = AllRanksThrow(writeItem(rank == 2 ? Holds::MixedTypes : Holds::Image, true),
                     2,
                     "All partitions of dataset 'x' must share CoordType and CellType",
                     "MPI rank 2 failed: All partitions of dataset 'x'",
                     "local errors: collection, data set types differ on rank 2") &&
    ok;
  // An item holding data sets on some ranks and cell grids on others is
  // refused from the agreed rows, with the same message on every rank.
  ok = AllRanksThrowSame(writeItem(rank == 1 ? Holds::Grid : Holds::Image, true),
                         "Collection item 'x' holds data-set partitions on MPI rank 0 and "
                         "cell-grid partitions on rank 1",
                         "errors: collection, item kinds differ across ranks") &&
    ok;
  // Also when a rank (rank 2) has no partitions for it and the lowest rank
  // with data has cell grids.
  ok = AllRanksThrow(writeItem(byRank(Holds::Grid, Holds::Image, Holds::Nothing), true),
                     -1,
                     "",
                     "holds data-set partitions on MPI rank 1 and cell-grid partitions on rank 0",
                     "errors: collection, item kinds disagree across ranks, rank 2 empty") &&
    ok;
  // So is a cell-grid item whose structure differs between the ranks with
  // data in its first step (rank 0 has none): the message names the lowest
  // rank with data and the lowest rank that differs from it.
  ok = AllRanksThrowSame(writeItem(byRank(Holds::Nothing, Holds::Grid, Holds::GridOrder2), true),
                         "Collection item 'x' differs between MPI rank 1 and rank 2: "
                         "'shape/vtkDGHex/order' is 1 vs 2",
                         "errors: collection, item structure differs on rank 2") &&
    ok;

  if (rank == 0 && ok)
  {
    std::cout << "TestLocalErrors (" << engine << ") passed" << std::endl;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  int size = 0;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  if (size != 3)
  {
    if (Rank() == 0)
    {
      std::cerr << "test-cellgrid-write-mpi must run on 3 MPI ranks" << std::endl;
    }
    MPI_Finalize();
    return 1;
  }

  bool ok = true;
  for (const std::string engine : { "BP4", "BP5" })
  {
    ok = TestSingle(engine) && ok;
    ok = TestErrors(engine) && ok;
    ok = TestLocalErrors(engine) && ok;
    ok = TestCollection(engine) && ok;
    ok = TestStaticItem(engine) && ok;
    ok = TestStaticNamesDiffer(engine) && ok;
    ok = TestConvertedCollection(engine) && ok;
    ok = TestMissingCellTypes(engine) && ok;
  }

  ok = AllRanks(ok);
  MPI_Finalize();
  return ok ? 0 : 1;
}
