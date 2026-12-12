//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Viskores unstructured partitions: CellSetSingleType and CellSetExplicit
// are written as they are, and the schema stores one layout, and for a
// single-type cell set one cell shape. Partitions or steps that disagree
// are refused on every rank; ones that agree, and partitions with points
// but no cells (on BP5), read back as written. Runs serially, and under MPI
// with the partitions of each step split across the ranks.

#include <fides/DataSetReader.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include <viskores/CellShape.h>
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CoordinateSystem.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <filesystem>
#include <functional>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

namespace
{

int Rank = 0;
int Size = 1;

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL (rank " << Rank << "): " << msg << std::endl;
  }
  return condition;
}

bool AllRanks(bool ok)
{
#if FIDES_USE_MPI
  int mine = ok ? 1 : 0;
  int all = mine;
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return all != 0;
#else
  return ok;
#endif
}

void Barrier()
{
#if FIDES_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

void RemoveBP(const std::string& filename)
{
  Barrier();
  if (Rank == 0)
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
  }
  Barrier();
}

/// How a partition holds its points.
enum class Coords
{
  Explicit,
  Uniform,
  Rectilinear
};

/// A partition: NumPoints points (i, Offset, 0), and cells of the given
/// shapes, each on the first points; single-type or explicit. The points
/// are the same however the partition holds them.
struct Spec
{
  bool SingleType;
  std::vector<viskores::UInt8> Shapes;
  viskores::Id NumPoints;
  double Offset;
  Coords Points = Coords::Explicit;
};

viskores::IdComponent PointsOf(viskores::UInt8 shape)
{
  switch (shape)
  {
    case viskores::CELL_SHAPE_TETRA:
      return 4;
    case viskores::CELL_SHAPE_HEXAHEDRON:
      return 8;
    case viskores::CELL_SHAPE_WEDGE:
      return 6;
    default:
      return 3;
  }
}

Spec SingleTets(double offset)
{
  return { true, { viskores::CELL_SHAPE_TETRA, viskores::CELL_SHAPE_TETRA }, 8, offset };
}

Spec SingleHexes(double offset)
{
  return { true, { viskores::CELL_SHAPE_HEXAHEDRON }, 8, offset };
}

/// Image data or a rectilinear grid whose cells were made unstructured
/// (as Tetrahedralize does) keeps its coordinates.
Spec With(Spec spec, Coords points)
{
  spec.Points = points;
  return spec;
}

Spec SingleNoCells(double offset)
{
  return { true, {}, 4, offset };
}

Spec ExplicitTets(double offset)
{
  return { false, { viskores::CELL_SHAPE_TETRA }, 8, offset };
}

Spec ExplicitMixed(double offset)
{
  return {
    false,
    { viskores::CELL_SHAPE_TETRA, viskores::CELL_SHAPE_HEXAHEDRON, viskores::CELL_SHAPE_WEDGE },
    8,
    offset
  };
}

Spec ExplicitNoCells(double offset)
{
  return { false, {}, 4, offset };
}

/// Cell c uses points c, c+1, ... (mod NumPoints).
std::vector<viskores::Id> Connectivity(const Spec& spec)
{
  std::vector<viskores::Id> conn;
  for (size_t c = 0; c < spec.Shapes.size(); ++c)
  {
    for (viskores::IdComponent v = 0; v < PointsOf(spec.Shapes[c]); ++v)
    {
      conn.push_back((static_cast<viskores::Id>(c) + v) % spec.NumPoints);
    }
  }
  return conn;
}

viskores::cont::DataSet Build(const Spec& spec)
{
  viskores::cont::DataSet ds;
  std::vector<viskores::Vec3f> points;
  std::vector<viskores::Float64> pointField;
  for (viskores::Id i = 0; i < spec.NumPoints; ++i)
  {
    points.emplace_back(static_cast<viskores::FloatDefault>(i),
                        static_cast<viskores::FloatDefault>(spec.Offset),
                        0.0f);
    pointField.push_back(spec.Offset + static_cast<double>(i));
  }
  const auto y = static_cast<viskores::FloatDefault>(spec.Offset);
  if (spec.Points == Coords::Uniform)
  {
    ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
      "coords",
      viskores::cont::ArrayHandleUniformPointCoordinates(
        viskores::Id3(spec.NumPoints, 1, 1), viskores::Vec3f(0, y, 0), viskores::Vec3f(1, 1, 1))));
  }
  else if (spec.Points == Coords::Rectilinear)
  {
    std::vector<viskores::FloatDefault> xs;
    for (viskores::Id i = 0; i < spec.NumPoints; ++i)
    {
      xs.push_back(static_cast<viskores::FloatDefault>(i));
    }
    const std::vector<viskores::FloatDefault> ys{ y };
    const std::vector<viskores::FloatDefault> zs{ 0 };
    ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
      "coords",
      viskores::cont::make_ArrayHandleCartesianProduct(
        viskores::cont::make_ArrayHandle(xs, viskores::CopyFlag::On),
        viskores::cont::make_ArrayHandle(ys, viskores::CopyFlag::On),
        viskores::cont::make_ArrayHandle(zs, viskores::CopyFlag::On))));
  }
  else
  {
    ds.AddCoordinateSystem(viskores::cont::CoordinateSystem(
      "coords", viskores::cont::make_ArrayHandle(points, viskores::CopyFlag::On)));
  }

  const std::vector<viskores::Id> connVec = Connectivity(spec);
  auto conn = viskores::cont::make_ArrayHandle(connVec, viskores::CopyFlag::On);
  if (spec.SingleType)
  {
    viskores::cont::CellSetSingleType<> cellSet;
    const viskores::UInt8 shape =
      spec.Shapes.empty() ? viskores::UInt8(viskores::CELL_SHAPE_TETRA) : spec.Shapes.front();
    cellSet.Fill(spec.NumPoints, shape, PointsOf(shape), conn);
    ds.SetCellSet(cellSet);
  }
  else
  {
    std::vector<viskores::Id> offsets{ 0 };
    for (auto shape : spec.Shapes)
    {
      offsets.push_back(offsets.back() + PointsOf(shape));
    }
    viskores::cont::CellSetExplicit<> cellSet;
    cellSet.Fill(spec.NumPoints,
                 viskores::cont::make_ArrayHandle(spec.Shapes.data(),
                                                  static_cast<viskores::Id>(spec.Shapes.size()),
                                                  viskores::CopyFlag::On),
                 conn,
                 viskores::cont::make_ArrayHandle(offsets, viskores::CopyFlag::On));
    ds.SetCellSet(cellSet);
  }

  ds.AddPointField("pt_val", pointField);
  std::vector<viskores::Float64> cellField;
  for (size_t c = 0; c < spec.Shapes.size(); ++c)
  {
    cellField.push_back(spec.Offset + static_cast<double>(c));
  }
  ds.AddCellField("cell_val", cellField);
  return ds;
}

std::pair<size_t, size_t> MyRange(size_t n)
{
  const size_t r = static_cast<size_t>(Rank);
  const size_t s = static_cast<size_t>(Size);
  return { r * n / s, (r + 1) * n / s };
}

viskores::cont::PartitionedDataSet MyPDS(const std::vector<Spec>& specs)
{
  viskores::cont::PartitionedDataSet pds;
  const auto range = MyRange(specs.size());
  for (size_t i = range.first; i < range.second; ++i)
  {
    pds.AppendPartition(Build(specs[i]));
  }
  return pds;
}

fides::io::ViskoresDataSetWriter MakeWriter(const std::string& filename, const std::string& engine)
{
#if FIDES_USE_MPI
  return fides::io::ViskoresDataSetWriter(filename, MPI_COMM_WORLD, engine);
#else
  return fides::io::ViskoresDataSetWriter(filename, engine);
#endif
}

void WritePDS(const std::string& filename,
              const std::string& engine,
              const std::vector<std::vector<Spec>>& steps)
{
  RemoveBP(filename);
  auto writer = MakeWriter(filename, engine);
  for (const auto& step : steps)
  {
    writer.BeginStep();
    writer.Write(MyPDS(step));
    writer.EndStep();
  }
  writer.Close();
}

using Items = std::vector<std::pair<std::string, std::vector<Spec>>>;

void WritePDC(const std::string& filename,
              const std::string& engine,
              const std::vector<Items>& steps)
{
  RemoveBP(filename);
  auto writer = MakeWriter(filename, engine);
  for (const auto& step : steps)
  {
    std::vector<std::string> names;
    std::vector<viskores::cont::PartitionedDataSet> datasets;
    for (const auto& item : step)
    {
      names.push_back(item.first);
      datasets.push_back(MyPDS(item.second));
    }
    writer.BeginStep();
    writer.Write(names, datasets);
    writer.EndStep();
  }
  writer.Close();
}

bool CheckPartition(const viskores::cont::DataSet& ds, const Spec& spec, const std::string& label)
{
  bool ok = Check(ds.GetNumberOfPoints() == spec.NumPoints,
                  label + ": expected " + std::to_string(spec.NumPoints) + " points, got " +
                    std::to_string(ds.GetNumberOfPoints()));
  ok = Check(ds.GetNumberOfCells() == static_cast<viskores::Id>(spec.Shapes.size()),
             label + ": expected " + std::to_string(spec.Shapes.size()) + " cells, got " +
               std::to_string(ds.GetNumberOfCells())) &&
    ok;
  const bool isSingle = ds.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>();
  const bool isExplicit = ds.GetCellSet().IsType<viskores::cont::CellSetExplicit<>>();
  ok = Check(spec.SingleType ? isSingle : isExplicit, label + ": wrong cell set type") && ok;
  if (!ok)
  {
    return false;
  }
  const auto coords = ds.GetCoordinateSystem().GetDataAsMultiplexer().ReadPortal();
  bool samePoints = true;
  for (viskores::Id i = 0; i < spec.NumPoints; ++i)
  {
    const auto point = coords.Get(i);
    samePoints = samePoints && point[0] == static_cast<viskores::FloatDefault>(i) &&
      point[1] == static_cast<viskores::FloatDefault>(spec.Offset) && point[2] == 0;
  }
  ok = Check(samePoints, label + ": wrong points") && ok;
  const auto expectedConn = Connectivity(spec);
  size_t at = 0;
  for (size_t c = 0; c < spec.Shapes.size(); ++c)
  {
    const viskores::Id id = static_cast<viskores::Id>(c);
    viskores::UInt8 shape = 0;
    std::vector<viskores::Id> ids;
    if (isSingle)
    {
      auto cs = ds.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
      shape = cs.GetCellShape(id);
      ids.resize(static_cast<size_t>(cs.GetNumberOfPointsInCell(id)));
      cs.GetCellPointIds(id, ids.data());
    }
    else
    {
      auto cs = ds.GetCellSet().AsCellSet<viskores::cont::CellSetExplicit<>>();
      shape = cs.GetCellShape(id);
      ids.resize(static_cast<size_t>(cs.GetNumberOfPointsInCell(id)));
      cs.GetCellPointIds(id, ids.data());
    }
    ok = Check(shape == spec.Shapes[c], label + ": wrong shape of cell " + std::to_string(c)) && ok;
    bool same = true;
    for (auto v : ids)
    {
      same = same && at < expectedConn.size() && v == expectedConn[at];
      ++at;
    }
    ok = Check(same, label + ": wrong points of cell " + std::to_string(c)) && ok;
  }
  ok = Check(ds.HasPointField("pt_val"), label + ": missing pt_val") && ok;
  if (!spec.Shapes.empty())
  {
    ok = Check(ds.HasCellField("cell_val") &&
                 ds.GetCellField("cell_val").GetNumberOfValues() ==
                   static_cast<viskores::Id>(spec.Shapes.size()),
               label + ": missing or wrong cell_val") &&
      ok;
  }
  return ok;
}

bool CheckPartitions(const viskores::cont::PartitionedDataSet& pds,
                     const std::vector<Spec>& expected,
                     const std::string& label)
{
  if (!Check(pds.GetNumberOfPartitions() == static_cast<viskores::Id>(expected.size()),
             label + ": expected " + std::to_string(expected.size()) + " partitions, got " +
               std::to_string(pds.GetNumberOfPartitions())))
  {
    return false;
  }
  bool ok = true;
  for (size_t p = 0; p < expected.size(); ++p)
  {
    ok = CheckPartition(pds.GetPartition(static_cast<viskores::Id>(p)),
                        expected[p],
                        label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
}

std::unordered_map<std::string, std::string> Paths(const std::string& filename)
{
  return { { "source", filename } };
}

/// Read \c filename on rank 0 step by step and check every step.
bool CheckSteps(const std::string& filename,
                size_t numSteps,
                const std::function<bool(fides::OutputBuilder&, size_t, const std::string&)>& check,
                const std::string& label)
{
  bool ok = true;
  if (Rank == 0)
  {
    try
    {
#if FIDES_USE_MPI
      fides::io::DataSetReader reader(
        filename, fides::io::DataSetReader::DataModelInput::BPFile, true, MPI_COMM_SELF);
#else
      fides::io::DataSetReader reader(
        filename, fides::io::DataSetReader::DataModelInput::BPFile, true);
#endif
      fides::metadata::MetaData selections;
      for (size_t step = 0; step < numSteps; ++step)
      {
        const std::string where = label + " step " + std::to_string(step);
        if (!Check(reader.PrepareNextStep(Paths(filename)) == fides::StepStatus::OK,
                   where + ": PrepareNextStep failed"))
        {
          ok = false;
          break;
        }
        auto container = reader.ReadDataSet(Paths(filename), selections);
        ok = check(*container, step, where) && ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  return AllRanks(ok);
}

bool ThrowsOnAllRanks(const std::function<void()>& write,
                      const std::string& expected,
                      const std::string& label)
{
  bool ok = false;
  try
  {
    write();
    Check(false, label + ": expected an exception mentioning '" + expected + "'");
  }
  catch (const std::exception& e)
  {
    const std::string what = e.what();
    ok = Check(what.find(expected) != std::string::npos,
               label + ": error does not mention '" + expected + "': " + what);
  }
  return AllRanks(ok);
}

bool Report(bool ok, const std::string& name)
{
  if (ok && Rank == 0)
  {
    std::cout << name << " passed" << std::endl;
  }
  return ok;
}

/// Layouts that agree, with partitions without cells, over several steps.
/// The first step gives each of up to 3 ranks a partition.
bool TestRoundTrip()
{
  const std::vector<std::vector<Spec>> single{
    { SingleTets(0), SingleNoCells(10), SingleTets(20) },
    { SingleNoCells(30) },
    { SingleTets(40), SingleTets(50) },
  };
  WritePDS("test-viskores-ugrid-layout-single.bp", "BP5", single);
  bool ok = CheckSteps(
    "test-viskores-ugrid-layout-single.bp",
    single.size(),
    [&](fides::OutputBuilder& c, size_t step, const std::string& where) {
      return CheckPartitions(fides::ToViskores(c), single[step], where);
    },
    "single");

  const std::vector<std::vector<Spec>> mixed{
    { ExplicitTets(0), ExplicitMixed(10), ExplicitNoCells(20) },
    { ExplicitMixed(30), ExplicitTets(40) },
  };
  WritePDS("test-viskores-ugrid-layout-explicit.bp", "BP5", mixed);
  ok = CheckSteps(
         "test-viskores-ugrid-layout-explicit.bp",
         mixed.size(),
         [&](fides::OutputBuilder& c, size_t step, const std::string& where) {
           return CheckPartitions(fides::ToViskores(c), mixed[step], where);
         },
         "explicit") &&
    ok;

  // Uniform and rectilinear coordinates with unstructured cells are written
  // as explicit coordinates. (The writer took them for a uniform or
  // rectilinear grid, and left the cells out of the file.)
  const std::vector<std::vector<Spec>> grids{
    { With(SingleTets(0), Coords::Uniform),
      With(SingleTets(10), Coords::Rectilinear),
      With(SingleNoCells(20), Coords::Uniform) },
    { With(SingleTets(30), Coords::Rectilinear), SingleTets(40) },
  };
  WritePDS("test-viskores-ugrid-layout-grids.bp", "BP5", grids);
  ok = CheckSteps(
         "test-viskores-ugrid-layout-grids.bp",
         grids.size(),
         [&](fides::OutputBuilder& c, size_t step, const std::string& where) {
           return CheckPartitions(fides::ToViskores(c), grids[step], where);
         },
         "grids") &&
    ok;
  const std::vector<std::vector<Spec>> explicitGrids{
    { With(ExplicitMixed(0), Coords::Uniform),
      With(ExplicitTets(10), Coords::Rectilinear),
      ExplicitMixed(20) },
  };
  WritePDS("test-viskores-ugrid-layout-explicit-grids.bp", "BP5", explicitGrids);
  ok = CheckSteps(
         "test-viskores-ugrid-layout-explicit-grids.bp",
         explicitGrids.size(),
         [&](fides::OutputBuilder& c, size_t step, const std::string& where) {
           return CheckPartitions(fides::ToViskores(c), explicitGrids[step], where);
         },
         "explicit grids") &&
    ok;

  const std::vector<Items> items{
    { { "s", { SingleTets(0), SingleNoCells(10), SingleTets(20) } },
      { "e", { ExplicitNoCells(30), ExplicitMixed(40), ExplicitTets(50) } } },
  };
  WritePDC("test-viskores-ugrid-layout-pdc.bp", "BP5", items);
  auto checkItems = [&](fides::OutputBuilder& c, size_t step, const std::string& where) {
    auto pdc = fides::ToViskoresCollection(c);
    bool good = Check(pdc.size() == 2, where + ": wrong items");
    for (size_t i = 0; good && i < 2; ++i)
    {
      good =
        CheckPartitions(pdc[i], items[step][i].second, where + " item " + items[step][i].first) &&
        good;
    }
    return good;
  };
  ok = CheckSteps("test-viskores-ugrid-layout-pdc.bp", items.size(), checkItems, "pdc") && ok;
  return Report(ok, "TestRoundTrip");
}

/// Disagreeing layouts or single-type cell shapes are refused on every
/// rank, within a step and between steps.
bool TestMismatches()
{
  const std::string filename = "test-viskores-ugrid-layout-errors.bp";
  bool ok = ThrowsOnAllRanks(
    [&]() {
      WritePDS(filename, "BP5", { { SingleTets(0), SingleTets(10), SingleHexes(20) } });
    },
    "cells of the same shape",
    "tets and hexes in one step");
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename,
                    "BP5",
                    { { SingleTets(0), SingleTets(10), SingleTets(20) }, { SingleHexes(30) } });
         },
         "cell shape cannot change between steps",
         "tets then hexes") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP5", { { SingleTets(0), ExplicitTets(10), SingleTets(20) } });
         },
         "CoordType and CellType",
         "single-type and explicit in one step") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename,
                    "BP5",
                    { { SingleTets(0), SingleTets(10), SingleTets(20) }, { ExplicitMixed(30) } });
         },
         "has 'unstructured' partitions in this step but had 'unstructured_single' partitions",
         "single-type then explicit") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(
             filename,
             "BP5",
             { { ExplicitMixed(0), ExplicitMixed(10), ExplicitMixed(20) }, { SingleTets(30) } });
         },
         "has 'unstructured_single' partitions in this step but had 'unstructured' partitions",
         "explicit then single-type") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP5", { { SingleNoCells(0), SingleNoCells(10) } });
         },
         "has no cells on any MPI rank in the first step written",
         "single-type without cells in the first step") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDC(filename, "BP5", { { { "x", { SingleHexes(0), SingleTets(10) } } } });
         },
         "cells of the same shape",
         "collection item tets and hexes") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP4", { { SingleTets(0), SingleNoCells(10), SingleTets(20) } });
         },
         "Use BP5",
         "bp4 points only") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDC(filename,
                    "BP4",
                    { { { "a", { ExplicitTets(0), ExplicitTets(10), ExplicitTets(20) } },
                        { "b", { ExplicitTets(30), ExplicitTets(40), ExplicitNoCells(50) } } } });
         },
         "has points but no cells, so it needs empty blocks",
         "bp4 collection item points only") &&
    ok;
  return Report(ok, "TestMismatches");
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &Rank);
  MPI_Comm_size(MPI_COMM_WORLD, &Size);
#else
  (void)argc;
  (void)argv;
#endif

  bool ok = TestRoundTrip();
  ok = TestMismatches() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
