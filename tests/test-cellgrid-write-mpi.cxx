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
// step; mismatches that must fail on every rank rather than leave some
// waiting; and collections whose items have data on different ranks. Files
// are read back on rank 0 without MPI.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#include <mpi.h>

#include <cmath>
#include <functional>
#include <iostream>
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
    density[i] = base + i;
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
  ok = AllRanksThrow(writeWith(Rank() == 1 ? order2 : Options(0.0)),
                     1,
                     "differs between MPI rank 0 and rank 1",
                     "differs between MPI rank 0 and rank 1",
                     "errors: structure differs on rank 1") &&
    ok;

  cgir::CellGridOptions floats = Options(0.0);
  floats.FloatScalars = true;
  ok = AllRanksThrow(writeWith(Rank() == 2 ? floats : Options(0.0)),
                     2,
                     "variable 'scalar0/vtkDGHex'",
                     "differs between MPI rank 0 and rank 2",
                     "errors: element type differs on rank 2") &&
    ok;

  // A partition on rank 1 has a cell type registered without cells. It
  // puts empty blocks of that type's variables (rule 3 of the write rules),
  // which only BP5 and SST read back: BP4 refuses the write on every rank,
  // BP5 writes it, and the partition reads back without the cell type.
  cgir::CellGridOptions noTets = Options(0.0);
  noTets.CellCounts = { 2, 0 };
  if (engine == "BP4")
  {
    ok = AllRanksThrow(writeWith(Rank() == 1 ? noTets : Options(0.0)),
                       1,
                       "Only the BP5 and SST engines read empty blocks back",
                       "MPI rank 1 failed: ",
                       "errors: invalid partition on rank 1") &&
      ok;
  }
  else
  {
    const std::string label = "errors: invalid partition on rank 1 (" + engine + ")";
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
           cgir::CellGridOptions hexOnly = Options(0.0);
           hexOnly.CellTypes = { "vtkDGHex" };
           bool good = true;
           for (conduit::index_t r = 0; r < 3; ++r)
           {
             good = cgir::CheckCellGrid(*ir,
                                        items[0]["partitions"][r],
                                        r == 1 ? hexOnly : Options(0.0),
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
         "has static cell attributes, so its partitions cannot change or disappear between steps",
         "errors: static shape with a changing partition count") &&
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

/// Item "tets" has data only on rank 2 and item "hexes" only on rank 0, so
/// the rank defining an item's schema entry is never the same; the data
/// set item "grid" is empty on rank 0.
bool TestCollection(const std::string& engine)
{
  const std::string filename = "test-cellgrid-write-mpi-pdc-" + engine + ".bp";
  RemoveOnRankZero(filename);

  cgir::CellGridOptions hexes;
  hexes.Offset = 5.0;
  cgir::CellGridOptions tets;
  tets.CellTypes = { "vtkDGTet" };
  tets.Scalars = { "temperature" };
  tets.Offset = 50.0;
  const int rank = Rank();
  {
    fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
    fides::OutputBuilder b;
    cgir::AddCellGridItem(b,
                          "tets",
                          rank == 2 ? std::vector<cgir::CellGridOptions>{ tets, tets }
                                    : std::vector<cgir::CellGridOptions>{});
    conduit::Node& grid = cgir::AddItem(b, "grid");
    grid["partitions"].set(conduit::DataType::list());
    if (rank != 0)
    {
      AddUniformPartition(b, grid, 100.0 * rank);
    }
    cgir::AddCellGridItem(b,
                          "hexes",
                          rank == 0 ? std::vector<cgir::CellGridOptions>{ hexes }
                                    : std::vector<cgir::CellGridOptions>{});
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }
  MPI_Barrier(MPI_COMM_WORLD);

  bool ok = OnRankZero([&]() {
    auto ir = cgir::ReadIR(filename);
    const conduit::Node& items = cgir::Items(*ir);
    if (!Check(items.number_of_children() == 3, "collection (" + engine + "): expected 3 items"))
    {
      return false;
    }
    bool result = Check(cgir::NumberOfPartitions(items[0]) == 2, "collection: 'tets' partitions");
    for (conduit::index_t p = 0; p < cgir::NumberOfPartitions(items[0]); ++p)
    {
      result =
        cgir::CheckCellGrid(*ir, items[0]["partitions"][p], tets, "collection 'tets'") && result;
    }
    result =
      Check(cgir::NumberOfPartitions(items[1]) == 2, "collection: 'grid' partitions") && result;
    for (conduit::index_t p = 0; p < cgir::NumberOfPartitions(items[1]); ++p)
    {
      const conduit::Node* density =
        cgir::FindNamed(items[1]["partitions"][p]["fields"], "name", "density");
      const auto values = density ? cgir::Values(*ir, *density, "values") : std::vector<double>{};
      result = Check(!values.empty() && std::abs(values[0] - 100.0 * (p + 1)) < 1e-12,
                     "collection: 'grid' partition " + std::to_string(p) + " density mismatch") &&
        result;
    }
    result = Check(cgir::NumberOfPartitions(items[2]) == 1, "collection: 'hexes' partitions") &&
      cgir::CheckCellGrid(*ir, items[2]["partitions"][0], hexes, "collection 'hexes'") && result;
    return result;
  });

  // Item kinds must agree: "x" is a cell grid on rank 0 and a data set on rank 1.
  ok = AllRanksThrow(
         [&]() {
           RemoveOnRankZero(filename);
           fides::io::DataSetWriter writer(filename, MPI_COMM_WORLD, engine);
           fides::OutputBuilder b;
           conduit::Node& x = cgir::AddItem(b, "x");
           x["partitions"].set(conduit::DataType::list());
           if (rank == 0)
           {
             cgir::AddCellGridPartition(b, x, hexes);
           }
           else if (rank == 1)
           {
             AddUniformPartition(b, x, 0.0);
           }
           writer.BeginStep();
           writer.Write(b);
           writer.EndStep();
         },
         -1,
         "",
         "holds data-set partitions on MPI rank 1 and cell-grid partitions on rank 0",
         "collection: item kinds disagree across ranks") &&
    ok;

  if (Rank() == 0 && ok)
  {
    std::cout << "TestCollection (" << engine << ") passed" << std::endl;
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
    ok = TestCollection(engine) && ok;
  }

  ok = AllRanks(ok);
  MPI_Finalize();
  return ok ? 0 : 1;
}
