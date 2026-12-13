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
// and mismatches that must fail on every rank rather than leave some
// waiting. Files are read back on rank 0 without MPI.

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
  ok = AllRanksThrow(writeWith(Rank() == 1 ? order2 : Options(0.0)),
                     1,
                     "differs between MPI rank 0 and rank 1",
                     "MPI rank 1 failed: Cell grid differs between MPI rank 0 and rank 1",
                     "errors: structure differs on rank 1") &&
    ok;

  cgtest::CellGridOptions floats = Options(0.0);
  floats.FloatScalars = true;
  ok = AllRanksThrow(writeWith(Rank() == 2 ? floats : Options(0.0)),
                     2,
                     "variable 'scalar0/vtkDGHex'",
                     "MPI rank 2 failed: Cell grid differs between MPI rank 0 and rank 2",
                     "errors: element type differs on rank 2") &&
    ok;

  // A partition only rank 1 can see is invalid.
  cgtest::CellGridOptions noTets = Options(0.0);
  noTets.CellCounts = { 2, 0 };
  ok = AllRanksThrow(writeWith(Rank() == 1 ? noTets : Options(0.0)),
                     1,
                     "must have cells of every cell type",
                     "MPI rank 1 failed: Cell grid, partition 0",
                     "errors: invalid partition on rank 1") &&
    ok;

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
  const std::string noCellGridItems = "multi-item PDCs containing cellgrids are not yet supported";
  ok = AllRanksThrow(writePDC(rank == 1 ? GridPDS({ Options(0.0) }) : ImagePDS(0.0)),
                     1,
                     noCellGridItems,
                     "MPI rank 1 failed: WriteCollection: dataset 'x' contains vtkCellGrid",
                     "local errors: WriteCollection, cell grid item on rank 1") &&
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
  }

  ok = AllRanks(ok);
  MPI_Finalize();
  return ok ? 0 : 1;
}
