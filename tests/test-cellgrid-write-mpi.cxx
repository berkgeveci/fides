//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// MPI tests (3 ranks) for vtkCellGrid writes, for the BP4 and BP5 engines:
// partitioned datasets with empty ranks (including rank 0), several
// partitions per rank and ranks that only get data in a later step;
// partitions and ranks without cells of some cell type (BP5 only);
// collections of cell-grid and data-set items spread over the ranks, also of
// grids made by vtkUnstructuredGridToCellGrid; and
// mismatches that must fail on every rank rather than leave some waiting.
// Files are read back on rank 0 without MPI.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>

#include <vtkCompositeDataSet.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>

#include <mpi.h>

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace
{

using cgtest::Check;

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
    cgtest::RemoveBP(filename);
  }
  MPI_Barrier(MPI_COMM_WORLD);
}

cgtest::CellGridOptions Options(double offset)
{
  cgtest::CellGridOptions o;
  o.CellTypes = { "vtkDGHex", "vtkDGTet" };
  o.Scalars = { "scalar0", "scalar1" };
  o.Offset = offset;
  return o;
}

/// Per step, the options of this rank's partitions.
using RankSteps = std::vector<std::vector<cgtest::CellGridOptions>>;

void WritePDS(const std::string& filename,
              const std::string& engine,
              const RankSteps& steps,
              const std::vector<std::string>& staticAttributes = {})
{
  fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  for (const auto& step : steps)
  {
    std::vector<vtkSmartPointer<vtkCellGrid>> grids;
    grids.reserve(step.size());
    for (const auto& o : step)
    {
      grids.push_back(cgtest::BuildCellGrid(o));
    }
    writer.BeginStep();
    writer.Write(cgtest::MakePDS(grids));
    writer.EndStep();
  }
  writer.Close();
}

/// Write a partitioned dataset where rank r holds \c perRank[r][step], then
/// check on rank 0 that each step reads back as the partitions of all ranks
/// in rank order.
bool RoundTripPDS(const std::string& label,
                  const std::string& engine,
                  const std::vector<RankSteps>& perRank)
{
  const std::string filename = "test-cellgrid-write-mpi-" + label + "-" + engine + ".bp";
  RemoveOnRankZero(filename);
  WritePDS(filename, engine, perRank[static_cast<size_t>(Rank())]);
  MPI_Barrier(MPI_COMM_WORLD);

  return OnRankZero([&]() {
    const size_t numSteps = perRank[0].size();
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
    fides::metadata::MetaData selections;
    bool ok = true;
    for (size_t step = 0; step < numSteps; ++step)
    {
      std::vector<cgtest::CellGridOptions> expected;
      for (const auto& rankSteps : perRank)
      {
        expected.insert(expected.end(), rankSteps[step].begin(), rankSteps[step].end());
      }
      const std::string where = label + " (" + engine + ") step " + std::to_string(step);
      if (!Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
                 where + ": PrepareNextStep failed"))
      {
        return false;
      }
      if (expected.empty())
      {
        continue;
      }
      auto container =
        reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
      auto pds = fides::GetAsVTKPDS(*container);
      if (!Check(pds->GetNumberOfPartitions() == expected.size(),
                 where + ": expected " + std::to_string(expected.size()) + " partitions, got " +
                   std::to_string(pds->GetNumberOfPartitions())))
      {
        ok = false;
        continue;
      }
      for (unsigned int p = 0; p < expected.size(); ++p)
      {
        ok = cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(p),
                                   expected[p],
                                   where + " partition " + std::to_string(p)) &&
          ok;
      }
    }
    return ok;
  });
}

bool TestPDS(const std::string& engine)
{
  bool ok = true;
  // All ranks have data; rank 1 has two partitions.
  ok =
    RoundTripPDS(
      "all",
      engine,
      { { { Options(0.0) } }, { { Options(100.0), Options(110.0) } }, { { Options(200.0) } } }) &&
    ok;
  // Rank 0 has nothing: the structure and attributes come from rank 1.
  ok = RoundTripPDS("rank0-empty",
                    engine,
                    { { {} }, { { Options(100.0) } }, { { Options(200.0), Options(210.0) } } }) &&
    ok;
  // The last rank has nothing.
  ok =
    RoundTripPDS("last-empty", engine, { { { Options(0.0) } }, { { Options(100.0) } }, { {} } }) &&
    ok;
  // Rank 0 and rank 2 get data only in the second step; they must still
  // have the variables defined from the first.
  ok = RoundTripPDS("late",
                    engine,
                    { { {}, { Options(10.0) } },
                      { { Options(100.0) }, { Options(110.0) } },
                      { {}, { Options(210.0) } } }) &&
    ok;
  if (Rank() == 0 && ok)
  {
    std::cout << "TestPDS (" << engine << ") passed" << std::endl;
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
  const bool ok = cgtest::Throws(write,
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

  auto writeWith = [&](const cgtest::CellGridOptions& mine) {
    return [&, mine]() {
      RemoveOnRankZero(filename);
      WritePDS(filename, engine, { { mine } });
    };
  };

  cgtest::CellGridOptions order2 = Options(0.0);
  order2.ShapeOrder = 2;
  // The ranks find a structure that differs together, and name the ranks.
  ok = AllRanksThrowSame(writeWith(Rank() == 1 ? order2 : Options(0.0)),
                         "Cell grid differs between MPI rank 0 and rank 1: "
                         "'shape/vtkDGHex/order' is 1 vs 2",
                         "errors: structure differs on rank 1") &&
    ok;

  cgtest::CellGridOptions floats = Options(0.0);
  floats.FloatScalars = true;
  ok = AllRanksThrowSame(writeWith(Rank() == 2 ? floats : Options(0.0)),
                         "Cell grid differs between MPI rank 0 and rank 2: variable "
                         "'scalar0/vtkDGHex'",
                         "errors: element type differs on rank 2") &&
    ok;

  // Only BP5 reads back the empty blocks of a cell type without cells, and
  // only rank 1 sees that it needs them.
  if (engine == "BP4")
  {
    cgtest::CellGridOptions noTets = Options(0.0);
    noTets.CellCounts = { 2, 0 };
    ok = AllRanksThrow(writeWith(Rank() == 1 ? noTets : Options(0.0)),
                       1,
                       "Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
                       "MPI rank 1 failed: Cell grid, partition 0: has no cells",
                       "errors: BP4, cell type without cells on rank 1") &&
      ok;
  }

  // A static shape cannot be combined with ranks that only get data later.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           WritePDS(filename,
                    engine,
                    { Rank() == 1 ? std::vector<cgtest::CellGridOptions>{ Options(0.0) }
                                  : std::vector<cgtest::CellGridOptions>{},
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
           WritePDS(filename,
                    engine,
                    { Rank() == 0 ? std::vector<cgtest::CellGridOptions>{ Options(0.0) }
                                  : std::vector<cgtest::CellGridOptions>{},
                      Rank() == 1 ? std::vector<cgtest::CellGridOptions>{ Options(0.0) }
                                  : std::vector<cgtest::CellGridOptions>{} },
                    { "shape" });
         },
         -1,
         "",
         "cannot change or disappear between steps, but this MPI rank has 0 partitions in this "
         "step and had 1 in the first",
         "errors: static shape with a partition that moves to another rank") &&
    ok;

  // Rank 2 writes a vtkImageData where the others write cell grids.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
           vtkNew<vtkPartitionedDataSet> pds;
           if (Rank() == 2)
           {
             vtkNew<vtkImageData> image;
             image->SetDimensions(2, 2, 2);
             pds->SetPartition(0, image);
           }
           else
           {
             pds->SetPartition(0, cgtest::BuildCellGrid(Options(0.0)));
           }
           writer.BeginStep();
           writer.Write(pds);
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

vtkSmartPointer<vtkPartitionedDataSet> ImagePDS(double base)
{
  vtkNew<vtkImageData> image;
  image->SetDimensions(3, 3, 3);
  vtkNew<vtkDoubleArray> density;
  density->SetName("density");
  density->SetNumberOfTuples(27);
  for (vtkIdType i = 0; i < 27; ++i)
  {
    density->SetValue(i, base + i);
  }
  image->GetPointData()->AddArray(density);
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetPartition(0, image);
  return pds;
}

vtkSmartPointer<vtkPartitionedDataSet> GridPDS(const std::vector<cgtest::CellGridOptions>& opts)
{
  std::vector<vtkSmartPointer<vtkCellGrid>> grids;
  grids.reserve(opts.size());
  for (const auto& o : opts)
  {
    grids.push_back(cgtest::BuildCellGrid(o));
  }
  return cgtest::MakePDS(grids);
}

vtkSmartPointer<vtkPartitionedDataSetCollection> MakePDC(
  const std::vector<std::pair<std::string, vtkSmartPointer<vtkPartitionedDataSet>>>& items)
{
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  for (unsigned int i = 0; i < items.size(); ++i)
  {
    pdc->SetPartitionedDataSet(i, items[i].second);
    pdc->GetMetaData(i)->Set(vtkCompositeDataSet::NAME(), items[i].first.c_str());
  }
  return pdc;
}

/// One item of TestCollection: per step and rank, the offsets of the rank's
/// partitions (cell grids of the item's options, or images whose density
/// starts at the offset).
struct CollectionItemSpec
{
  std::string Name;
  bool Grid;
  cgtest::CellGridOptions Options;
  std::vector<std::vector<std::vector<double>>> Offsets; // [step][rank][partition]
};

cgtest::CellGridOptions WithOffset(cgtest::CellGridOptions o, double offset)
{
  o.Offset = offset;
  return o;
}

/// Check the items of \c container against step \c step of \c items: the
/// partitions of all ranks, in rank order.
bool CheckCollectionStep(fides::DataContainer& container,
                         const std::vector<CollectionItemSpec>& items,
                         size_t step,
                         const std::string& where)
{
  auto pdc = fides::GetAsVTKPDC(container);
  if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == items.size(),
             where + ": expected " + std::to_string(items.size()) + " items"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int i = 0; i < items.size(); ++i)
  {
    const auto& item = items[i];
    const std::string label = where + " item '" + item.Name + "'";
    const char* name = pdc->GetMetaData(i)->Get(vtkCompositeDataSet::NAME());
    ok = Check(name && item.Name == name, label + ": wrong name") && ok;
    std::vector<double> offsets;
    for (const auto& rank : item.Offsets[step])
    {
      offsets.insert(offsets.end(), rank.begin(), rank.end());
    }
    auto* pds = pdc->GetPartitionedDataSet(i);
    if (!Check(pds && pds->GetNumberOfPartitions() == offsets.size(),
               label + ": expected " + std::to_string(offsets.size()) + " partitions, got " +
                 std::to_string(pds ? pds->GetNumberOfPartitions() : 0)))
    {
      ok = false;
      continue;
    }
    for (unsigned int p = 0; p < offsets.size(); ++p)
    {
      const std::string at = label + " partition " + std::to_string(p);
      if (item.Grid)
      {
        ok = cgtest::CheckCellGrid(
               pds->GetPartitionAsDataObject(p), WithOffset(item.Options, offsets[p]), at) &&
          ok;
        continue;
      }
      auto* image = vtkImageData::SafeDownCast(pds->GetPartition(p));
      auto* d = image ? image->GetPointData()->GetArray("density") : nullptr;
      ok = Check(d && std::abs(d->GetComponent(0, 0) - offsets[p]) < 1e-12,
                 at + ": density mismatch") &&
        ok;
    }
  }
  return ok;
}

/// A collection of cell-grid items and a data-set item, with the items'
/// data on different ranks, ranks without anything for an item, a rank
/// with nothing at all (rank 0 included), a rank without data for an item
/// in the first step that writes it later, and an item without data on
/// any rank in a step (rule 1). Each step reads back by streaming and by
/// random access, with its time.
bool TestCollection(const std::string& engine)
{
  const int rank = Rank();
  // "both" has the cell types of "tets" and more, and shares the shape
  // attribute with it.
  const auto both = Options(0.0);
  cgtest::CellGridOptions tets;
  tets.CellTypes = { "vtkDGTet" };
  tets.Scalars = { "temperature" };
  // Per layout, [step][rank][partition] for "tets", "grid" and "both".
  struct Layout
  {
    std::string Label;
    std::vector<CollectionItemSpec> Items;
  };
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
      fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      for (size_t step = 0; step < steps; ++step)
      {
        std::vector<std::pair<std::string, vtkSmartPointer<vtkPartitionedDataSet>>> items;
        for (const auto& item : layout.Items)
        {
          const auto& mine = item.Offsets[step][static_cast<size_t>(rank)];
          if (item.Grid)
          {
            std::vector<cgtest::CellGridOptions> opts;
            for (double offset : mine)
            {
              opts.push_back(WithOffset(item.Options, offset));
            }
            items.emplace_back(item.Name, GridPDS(opts));
          }
          else
          {
            auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
            for (unsigned int p = 0; p < mine.size(); ++p)
            {
              pds->SetPartition(p, ImagePDS(mine[p])->GetPartition(0));
            }
            items.emplace_back(item.Name, pds);
          }
        }
        writer.BeginStep();
        writer.SetCurrentTime(static_cast<double>(step));
        writer.WriteCollection(MakePDC(items));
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

    ok =
      OnRankZero([&]() {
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
            const auto status = reader.PrepareNextStep(cgtest::Paths(filename));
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
            auto md = reader.ReadMetaData(cgtest::Paths(filename));
            result = Check(md.Has(fides::keys::TIME_VALUE()) &&
                             md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data ==
                               static_cast<double>(step),
                           at + ": wrong or no time") &&
              result;
            auto c =
              reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
            result = CheckCollectionStep(*c, layout.Items, step, at) && result;
          }
          for (size_t step = 0; step < steps; ++step)
          {
            fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
            auto m = r.ReadMetaData(cgtest::Paths(filename));
            if (step == 0)
            {
              result =
                Check(
                  m.Has(fides::keys::NUMBER_OF_STEPS()) &&
                    m.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems ==
                      steps,
                  where + ": random: wrong number of steps") &&
                result;
            }
            m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
            auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
            result = CheckCollectionStep(
                       *c, layout.Items, step, where + ": random step " + std::to_string(step)) &&
              result;
          }
        }
        catch (const std::exception& e)
        {
          result = Check(false, where + ": read threw " + e.what());
        }
        return result;
      }) &&
      ok;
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
  const std::vector<std::vector<double>> moved{ { 0.0, 10.0 }, {}, {} };
  auto write = [&](fides::io::FidesDataSetWriter& writer, const std::vector<double>& mine) {
    std::vector<cgtest::CellGridOptions> opts;
    for (double offset : mine)
    {
      opts.push_back(WithOffset(item.Options, offset));
    }
    writer.BeginStep();
    writer.WriteCollection(MakePDC({ { item.Name, GridPDS(opts) } }));
    writer.EndStep();
  };

  bool ok = true;
  try
  {
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes({ "scalar0" });
    write(writer, item.Offsets[0][static_cast<size_t>(rank)]);
    ok = AllRanksThrow([&]() { write(writer, moved[static_cast<size_t>(rank)]); },
                       0,
                       "Collection item 'x' has static cell attributes, so its partitions cannot "
                       "change or disappear between steps, but this MPI rank has 2 partitions in "
                       "this step and had 1 in the first",
                       "MPI rank 0 failed: Collection item 'x' has static cell attributes",
                       where + ": partitions moved between ranks") &&
      ok;
    write(writer, item.Offsets[0][static_cast<size_t>(rank)]);
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, where + " on rank " + std::to_string(rank) + ": write threw " + e.what());
  }
  ok = AllRanks(ok);
  MPI_Barrier(MPI_COMM_WORLD);

  ok =
    OnRankZero([&]() {
      bool result = true;
      try
      {
        for (size_t step = 0; step < 2; ++step)
        {
          fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
          auto m = r.ReadMetaData(cgtest::Paths(filename));
          if (step == 0)
          {
            result =
              Check(m.Has(fides::keys::NUMBER_OF_STEPS()) &&
                      m.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems ==
                        2,
                    where + ": random: wrong number of steps") &&
              result;
          }
          m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
          auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
          result =
            CheckCollectionStep(*c, { item }, 0, where + ": random step " + std::to_string(step)) &&
            result;
        }
      }
      catch (const std::exception& e)
      {
        result = Check(false, where + ": read threw " + e.what());
      }
      return result;
    }) &&
    ok;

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
  auto pdc = [&](bool withGrid) {
    std::vector<std::pair<std::string, vtkSmartPointer<vtkPartitionedDataSet>>> pdsItems;
    for (const auto& item : items)
    {
      if (item.Grid && !withGrid)
      {
        continue;
      }
      const auto& mine = item.Offsets[0][static_cast<size_t>(rank)];
      if (item.Grid)
      {
        std::vector<cgtest::CellGridOptions> opts;
        for (double offset : mine)
        {
          opts.push_back(WithOffset(item.Options, offset));
        }
        pdsItems.emplace_back(item.Name, GridPDS(opts));
      }
      else
      {
        pdsItems.emplace_back(item.Name, ImagePDS(mine[0]));
      }
    }
    return MakePDC(pdsItems);
  };
  const std::vector<std::string> names{ "scalar0" };
  const std::vector<std::string> otherNames{ "scalar0", "scalar1" };

  bool ok = true;
  RemoveOnRankZero(filename);
  try
  {
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(rank == 2 ? otherNames : names);
    writer.BeginStep();
    ok = AllRanksThrowSame([&]() { writer.WriteCollection(pdc(true)); },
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
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(rank == 2 ? otherNames : names);
    writer.BeginStep();
    writer.WriteCollection(pdc(false));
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
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    writer.SetStaticCellAttributes(names);
    writer.BeginStep();
    writer.WriteCollection(pdc(true));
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
           auto m = r.ReadMetaData(cgtest::Paths(filename));
           m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(0));
           auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
           return CheckCollectionStep(*c, items, 0, where + ": same names");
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

/// One partition made by cgtest::ConvertedGrid: its cubes and x offset.
struct Converted
{
  std::string Kinds;
  double X0;
};

/// Grids made by vtkUnstructuredGridToCellGrid in a collection spread over
/// the ranks: an item of hexes, an item of tets, and an item with both, in
/// which the two cell types share each field's array. The writer names such
/// an array after each cell type using it, so the three items define the
/// attributes they share alike, and the partitions of the item with both,
/// on any rank, agree on their variable names whichever cell type's group
/// VTK places the shared array in. Every partition of an item has the same
/// cell types. Each step is read back on rank 0 by random access and
/// compared with the same grids built there.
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
  auto build = [](const std::vector<Converted>& parts) {
    std::vector<vtkSmartPointer<vtkCellGrid>> grids;
    for (const auto& c : parts)
    {
      grids.push_back(cgtest::ConvertedGrid(c.Kinds, c.X0));
    }
    return grids;
  };
  const size_t steps = items[0].Parts.size();

  bool ok = true;
  try
  {
    fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    for (size_t step = 0; step < steps; ++step)
    {
      std::vector<std::pair<std::string, vtkSmartPointer<vtkPartitionedDataSet>>> pdcItems;
      for (const auto& item : items)
      {
        pdcItems.emplace_back(item.Name,
                              cgtest::MakePDS(build(item.Parts[step][static_cast<size_t>(rank)])));
      }
      writer.BeginStep();
      writer.WriteCollection(MakePDC(pdcItems));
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
        auto md = reader.ReadMetaData(cgtest::Paths(filename));
        md.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        auto c = reader.ReadDataSet(cgtest::Paths(filename), md, fides::DataSetType::VTK);
        auto pdc = fides::GetAsVTKPDC(*c);
        if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == items.size(),
                   at + ": expected " + std::to_string(items.size()) + " items"))
        {
          return false;
        }
        for (unsigned int i = 0; i < items.size(); ++i)
        {
          const std::string label = at + " item '" + items[i].Name + "'";
          std::vector<vtkSmartPointer<vtkCellGrid>> expected;
          for (const auto& parts : items[i].Parts[step])
          {
            const auto grids = build(parts);
            expected.insert(expected.end(), grids.begin(), grids.end());
          }
          auto* pds = pdc->GetPartitionedDataSet(i);
          if (!Check(pds && pds->GetNumberOfPartitions() == expected.size(),
                     label + ": expected " + std::to_string(expected.size()) + " partitions"))
          {
            result = false;
            continue;
          }
          for (unsigned int p = 0; p < expected.size(); ++p)
          {
            result = cgtest::SameCellGrid(expected[p],
                                          pds->GetPartitionAsDataObject(p),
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

cgtest::CellGridOptions Only(const std::string& cellType, double offset)
{
  cgtest::CellGridOptions o = Options(offset);
  o.CellTypes = { cellType };
  return o;
}

/// vtkDGTet registered, with its attributes, but without cells.
cgtest::CellGridOptions ZeroTets(double offset)
{
  cgtest::CellGridOptions o = Options(offset);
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
  const std::vector<cgtest::CellGridOptions> empty;
  bool ok = true;

  if (engine != "BP5")
  {
    // Only rank 2 lacks a cell type, and only once it knows what the other
    // ranks have: it tells them, in a single cell grid and in an item.
    const std::string filename = "test-cellgrid-write-mpi-missing-" + engine + ".bp";
    ok = AllRanksThrow(
           [&]() {
             RemoveOnRankZero(filename);
             WritePDS(filename, engine, { { rank == 2 ? hex(0.0) : Options(0.0) } });
           },
           2,
           "Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
           "MPI rank 2 failed: Cell grid, partition 0: has no cells of cell type 'vtkDGTet'",
           "missing types: refused on " + engine) &&
      ok;
    ok = AllRanksThrow(
           [&]() {
             RemoveOnRankZero(filename);
             fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
             writer.BeginStep();
             writer.WriteCollection(
               MakePDC({ { "x", GridPDS({ rank == 2 ? hex(0.0) : Options(0.0) }) } }));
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
    ok = RoundTripPDS("missing",
                      engine,
                      { { { hex(0.0) }, { Options(10.0) } },
                        { {}, { tet(110.0), ZeroTets(120.0) } },
                        { { tet(200.0) }, { hex(210.0) } } }) &&
      ok;
    ok =
      RoundTripPDS(
        "zero",
        engine,
        { { { ZeroTets(0.0) } }, { { Options(100.0) } }, { { ZeroTets(200.0), hex(210.0) } } }) &&
      ok;

    // An item whose partitions lack cell types, next to one whose do not.
    const std::string filename = "test-cellgrid-write-mpi-missing-pdc.bp";
    RemoveOnRankZero(filename);
    const std::vector<std::vector<std::vector<cgtest::CellGridOptions>>> mixed{
      { { hex(0.0) }, empty, { tet(200.0) } },
      { { tet(10.0) }, { ZeroTets(110.0) }, empty },
    };
    const std::vector<cgtest::CellGridOptions> full{ Options(300.0) };
    {
      fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      for (const auto& step : mixed)
      {
        writer.BeginStep();
        writer.WriteCollection(MakePDC({ { "mixed", GridPDS(step[static_cast<size_t>(rank)]) },
                                         { "full", GridPDS(rank == 1 ? full : empty) } }));
        writer.EndStep();
      }
      writer.Close();
    }
    MPI_Barrier(MPI_COMM_WORLD);
    ok = OnRankZero([&]() {
           fides::io::DataSetReader reader(
             filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
           fides::metadata::MetaData selections;
           bool result = true;
           for (size_t step = 0; step < mixed.size(); ++step)
           {
             const std::string where = "missing types collection step " + std::to_string(step);
             if (!Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
                        where + ": PrepareNextStep failed"))
             {
               return false;
             }
             auto container =
               reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
             auto pdc = fides::GetAsVTKPDC(*container);
             if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == 2,
                        where + ": expected 2 items"))
             {
               result = false;
               continue;
             }
             std::vector<cgtest::CellGridOptions> expected;
             for (const auto& perRank : mixed[step])
             {
               expected.insert(expected.end(), perRank.begin(), perRank.end());
             }
             const std::vector<std::vector<cgtest::CellGridOptions>> items{ expected, full };
             for (unsigned int i = 0; i < items.size(); ++i)
             {
               auto* pds = pdc->GetPartitionedDataSet(i);
               const std::string item = where + " item " + std::to_string(i);
               if (!Check(pds->GetNumberOfPartitions() == items[i].size(),
                          item + ": wrong partition count"))
               {
                 result = false;
                 continue;
               }
               for (unsigned int p = 0; p < items[i].size(); ++p)
               {
                 result = cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(p),
                                                items[i][p],
                                                item + " partition " + std::to_string(p)) &&
                   result;
               }
             }
           }
           return result;
         }) &&
      ok;
  }

  // Ranks that both have a cell type must agree on it, also when neither is
  // rank 0: rank 1's tets differ from rank 2's.
  {
    const std::string filename = "test-cellgrid-write-mpi-missing-errors-" + engine + ".bp";
    cgtest::CellGridOptions tetOrder2 = tet(0.0);
    tetOrder2.ShapeOrder = 2;
    ok = AllRanksThrowSame(
           [&]() {
             RemoveOnRankZero(filename);
             WritePDS(
               filename, engine, { { rank == 0 ? hex(0.0) : rank == 1 ? tet(0.0) : tetOrder2 } });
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
/// and a cell grid, which the VTK extraction rejects; rank 2 mixes two
/// data set types, which the writer rejects; rank 1 puts a cell grid in a
/// collection, which is not supported yet.
bool TestLocalErrors(const std::string& engine)
{
  const std::string filename = "test-cellgrid-write-mpi-local-" + engine + ".bp";
  const int rank = Rank();
  bool ok = true;

  auto mixedKinds = []() {
    auto pds = GridPDS({ Options(0.0) });
    pds->SetPartition(1, ImagePDS(0.0)->GetPartition(0));
    return pds;
  };
  auto mixedTypes = []() {
    vtkNew<vtkPoints> points;
    points->InsertNextPoint(0.0, 0.0, 0.0);
    vtkNew<vtkPolyData> poly;
    poly->SetPoints(points);
    auto pds = ImagePDS(0.0);
    pds->SetPartition(1, poly);
    return pds;
  };
  auto writePDS = [&](vtkSmartPointer<vtkPartitionedDataSet> pds) {
    return [&, pds]() {
      RemoveOnRankZero(filename);
      fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      writer.BeginStep();
      writer.Write(pds);
      writer.EndStep();
    };
  };
  auto writePDC = [&](vtkSmartPointer<vtkPartitionedDataSet> pds) {
    return [&, pds]() {
      RemoveOnRankZero(filename);
      fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, engine);
      writer.BeginStep();
      writer.WriteCollection(MakePDC({ { "x", pds } }));
      writer.EndStep();
    };
  };

  const std::string mixesKinds = "input vtkPartitionedDataSet mixes vtkDataSet and vtkCellGrid";
  ok = AllRanksThrow(writePDS(rank == 1 ? mixedKinds() : GridPDS({ Options(0.0) })),
                     1,
                     mixesKinds,
                     "MPI rank 1 failed: FidesDataSetWriter: " + mixesKinds,
                     "local errors: Write, extraction fails on rank 1") &&
    ok;
  ok = AllRanksThrow(writePDC(rank == 1 ? mixedKinds() : ImagePDS(0.0)),
                     1,
                     mixesKinds,
                     "MPI rank 1 failed: FidesDataSetWriter: " + mixesKinds,
                     "local errors: WriteCollection, extraction fails on rank 1") &&
    ok;
  ok = AllRanksThrow(writePDS(rank == 2 ? mixedTypes() : ImagePDS(0.0)),
                     2,
                     "All partitions must have the same CoordType and CellType",
                     "MPI rank 2 failed: All partitions must have the same CoordType",
                     "local errors: Write, data set types differ on rank 2") &&
    ok;
  ok = AllRanksThrow(writePDC(rank == 2 ? mixedTypes() : ImagePDS(0.0)),
                     2,
                     "All partitions of dataset 'x' must share CoordType and CellType",
                     "MPI rank 2 failed: All partitions of dataset 'x'",
                     "local errors: WriteCollection, data set types differ on rank 2") &&
    ok;
  // An item holding data sets on some ranks and cell grids on others is
  // refused from the agreed rows, with the same message on every rank.
  ok = AllRanksThrowSame(writePDC(rank == 1 ? GridPDS({ Options(0.0) }) : ImagePDS(0.0)),
                         "Collection item 'x' holds data-set partitions on MPI rank 0 and "
                         "cell-grid partitions on rank 1",
                         "errors: WriteCollection, item kinds differ across ranks") &&
    ok;
  // So is a cell-grid item whose structure differs between the ranks with
  // data in its first step (rank 0 has none): the message names the lowest
  // rank with data and the lowest rank that differs from it.
  cgtest::CellGridOptions order2 = Options(0.0);
  order2.ShapeOrder = 2;
  auto structures = [&]() {
    if (rank == 0)
    {
      return GridPDS({});
    }
    return GridPDS({ rank == 1 ? Options(0.0) : order2 });
  };
  ok = AllRanksThrowSame(writePDC(structures()),
                         "Collection item 'x' differs between MPI rank 1 and rank 2: "
                         "'shape/vtkDGHex/order' is 1 vs 2",
                         "errors: WriteCollection, item structure differs on rank 2") &&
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
    ok = TestPDS(engine) && ok;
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
