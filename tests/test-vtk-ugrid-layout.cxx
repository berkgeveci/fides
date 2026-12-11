//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// vtkUnstructuredGrid partitions whose cells differ: one partition with only
// tets next to one with tets and hexes, or with only hexes, in one step or
// from step to step, and partitions with points but no cells. The grids are
// always written with the explicit (mixed) layout, so all of these read back
// as written. A partition without cells writes empty blocks, which only BP5
// and SST can read back; other engines refuse it. Runs serially, under MPI
// with the partitions of each step split across the ranks, and (with the
// argument "sst") streaming over SST.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkDoubleArray.h>
#include <vtkIdList.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <filesystem>
#include <functional>
#include <iostream>
#include <string>
#include <system_error>
#include <thread>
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

/// True on every rank when \c ok is true on every rank.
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

struct Cell
{
  int Type;
  std::vector<vtkIdType> Ids;
};

/// A partition: points (i, Offset, 0), its cells, and a point field and a
/// cell field derived from Offset.
struct Spec
{
  int NumPoints;
  std::vector<Cell> Cells;
  double Offset;
  // Build with SetCells(type, cells), which stores the cell types as a
  // vtkConstantArray instead of a byte array.
  bool OneTypeSetCells = false;
  // Build a vtkPolyData; the cells must be in vtkPolyData's order (verts,
  // lines, polys, strips).
  bool PolyData = false;
};

Spec Tets(double offset)
{
  return { 5, { { VTK_TETRA, { 0, 1, 2, 3 } }, { VTK_TETRA, { 1, 2, 3, 4 } } }, offset };
}

Spec TetsSetCells(double offset)
{
  Spec spec = Tets(offset);
  spec.OneTypeSetCells = true;
  return spec;
}

Spec Hexes(double offset)
{
  return { 12,
           { { VTK_HEXAHEDRON, { 0, 1, 2, 3, 4, 5, 6, 7 } },
             { VTK_HEXAHEDRON, { 4, 5, 6, 7, 8, 9, 10, 11 } } },
           offset };
}

Spec Mixed(double offset)
{
  return { 9,
           { { VTK_TETRA, { 0, 1, 2, 3 } },
             { VTK_HEXAHEDRON, { 0, 1, 2, 3, 4, 5, 6, 7 } },
             { VTK_WEDGE, { 2, 3, 4, 5, 6, 7 } },
             { VTK_PYRAMID, { 4, 5, 6, 7, 8 } } },
           offset };
}

/// A voxel and a pixel next to a tet; they read back as a hex and a quad.
Spec VoxelPixel(double offset)
{
  return { 8,
           { { VTK_VOXEL, { 0, 1, 2, 3, 4, 5, 6, 7 } },
             { VTK_TETRA, { 0, 1, 2, 3 } },
             { VTK_PIXEL, { 4, 5, 6, 7 } } },
           offset };
}

Spec PointsOnly(double offset)
{
  return { 4, {}, offset };
}

Spec Poly(int numPoints, std::vector<Cell> cells, double offset)
{
  Spec spec{ numPoints, std::move(cells), offset };
  spec.PolyData = true;
  return spec;
}

Spec PolyTris(double offset)
{
  return Poly(5, { { VTK_TRIANGLE, { 0, 1, 2 } }, { VTK_TRIANGLE, { 2, 3, 4 } } }, offset);
}

Spec PolyLinesTris(double offset)
{
  return Poly(5, { { VTK_LINE, { 0, 1 } }, { VTK_TRIANGLE, { 2, 3, 4 } } }, offset);
}

Spec PolyVertsLinesStrips(double offset)
{
  return Poly(
    6,
    { { VTK_VERTEX, { 0 } }, { VTK_LINE, { 1, 2 } }, { VTK_TRIANGLE_STRIP, { 2, 3, 4, 5 } } },
    offset);
}

Spec PolyPointsOnly(double offset)
{
  return Poly(4, {}, offset);
}

vtkSmartPointer<vtkPolyData> BuildPolyData(const Spec& spec)
{
  auto pd = vtkSmartPointer<vtkPolyData>::New();
  vtkNew<vtkPoints> points;
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("pt_val");
  for (int i = 0; i < spec.NumPoints; ++i)
  {
    points->InsertNextPoint(static_cast<double>(i), spec.Offset, 0.0);
    pointField->InsertNextValue(spec.Offset + i);
  }
  pd->SetPoints(points);
  pd->GetPointData()->AddArray(pointField);

  vtkNew<vtkCellArray> verts;
  vtkNew<vtkCellArray> lines;
  vtkNew<vtkCellArray> polys;
  vtkNew<vtkCellArray> strips;
  vtkNew<vtkDoubleArray> cellField;
  cellField->SetName("cell_val");
  cellField->SetNumberOfComponents(2);
  for (size_t c = 0; c < spec.Cells.size(); ++c)
  {
    const auto& cell = spec.Cells[c];
    vtkCellArray* target = polys.Get();
    if (cell.Type == VTK_VERTEX)
    {
      target = verts.Get();
    }
    else if (cell.Type == VTK_LINE)
    {
      target = lines.Get();
    }
    else if (cell.Type == VTK_TRIANGLE_STRIP)
    {
      target = strips.Get();
    }
    target->InsertNextCell(static_cast<vtkIdType>(cell.Ids.size()), cell.Ids.data());
    cellField->InsertNextTuple2(spec.Offset + static_cast<double>(c), -spec.Offset);
  }
  pd->SetVerts(verts);
  pd->SetLines(lines);
  pd->SetPolys(polys);
  pd->SetStrips(strips);
  pd->GetCellData()->AddArray(cellField);
  return pd;
}

vtkSmartPointer<vtkDataSet> Build(const Spec& spec)
{
  if (spec.PolyData)
  {
    return BuildPolyData(spec);
  }
  auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
  vtkNew<vtkPoints> points;
  vtkNew<vtkDoubleArray> pointField;
  pointField->SetName("pt_val");
  for (int i = 0; i < spec.NumPoints; ++i)
  {
    points->InsertNextPoint(static_cast<double>(i), spec.Offset, 0.0);
    pointField->InsertNextValue(spec.Offset + i);
  }
  grid->SetPoints(points);
  grid->GetPointData()->AddArray(pointField);

  vtkNew<vtkDoubleArray> cellField;
  cellField->SetName("cell_val");
  cellField->SetNumberOfComponents(2);
  vtkNew<vtkCellArray> cells;
  for (size_t c = 0; c < spec.Cells.size(); ++c)
  {
    const auto& cell = spec.Cells[c];
    if (spec.OneTypeSetCells)
    {
      cells->InsertNextCell(static_cast<vtkIdType>(cell.Ids.size()), cell.Ids.data());
    }
    else
    {
      grid->InsertNextCell(cell.Type,
                           static_cast<vtkIdType>(cell.Ids.size()),
                           const_cast<vtkIdType*>(cell.Ids.data()));
    }
    cellField->InsertNextTuple2(spec.Offset + static_cast<double>(c), -spec.Offset);
  }
  if (spec.OneTypeSetCells)
  {
    grid->SetCells(spec.Cells.front().Type, cells);
  }
  grid->GetCellData()->AddArray(cellField);
  return grid;
}

/// This rank's share of \c n partitions: a contiguous range, so that the
/// blocks read back in the order of the specs.
std::pair<size_t, size_t> MyRange(size_t n)
{
  const size_t r = static_cast<size_t>(Rank);
  const size_t s = static_cast<size_t>(Size);
  return { r * n / s, (r + 1) * n / s };
}

vtkSmartPointer<vtkPartitionedDataSet> MyPDS(const std::vector<Spec>& specs)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  const auto range = MyRange(specs.size());
  for (size_t i = range.first; i < range.second; ++i)
  {
    pds->SetPartition(pds->GetNumberOfPartitions(), Build(specs[i]));
  }
  return pds;
}

using Items = std::vector<std::pair<std::string, std::vector<Spec>>>;

vtkSmartPointer<vtkPartitionedDataSetCollection> MyPDC(const Items& items)
{
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  for (unsigned int i = 0; i < items.size(); ++i)
  {
    pdc->SetPartitionedDataSet(i, MyPDS(items[i].second));
    pdc->GetMetaData(i)->Set(vtkCompositeDataSet::NAME(), items[i].first.c_str());
  }
  return pdc;
}

fides::io::FidesDataSetWriter MakeWriter(const std::string& filename, const std::string& engine)
{
#if FIDES_USE_MPI
  return fides::io::FidesDataSetWriter(filename, MPI_COMM_WORLD, engine);
#else
  return fides::io::FidesDataSetWriter(filename, engine);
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

void WritePDC(const std::string& filename,
              const std::string& engine,
              const std::vector<Items>& steps)
{
  RemoveBP(filename);
  auto writer = MakeWriter(filename, engine);
  for (const auto& step : steps)
  {
    writer.BeginStep();
    writer.WriteCollection(MyPDC(step));
    writer.EndStep();
  }
  writer.Close();
}

int ReadBackType(int type)
{
  if (type == VTK_VOXEL)
  {
    return VTK_HEXAHEDRON;
  }
  if (type == VTK_PIXEL)
  {
    return VTK_QUAD;
  }
  return type;
}

std::vector<vtkIdType> ReadBackIds(const Cell& cell)
{
  std::vector<vtkIdType> ids = cell.Ids;
  if (cell.Type == VTK_VOXEL)
  {
    std::swap(ids[2], ids[3]);
    std::swap(ids[6], ids[7]);
  }
  else if (cell.Type == VTK_PIXEL)
  {
    std::swap(ids[2], ids[3]);
  }
  return ids;
}

bool CheckGrid(vtkDataObject* obj, const Spec& spec, const std::string& label)
{
  vtkDataSet* grid = spec.PolyData ? static_cast<vtkDataSet*>(vtkPolyData::SafeDownCast(obj))
                                   : vtkUnstructuredGrid::SafeDownCast(obj);
  if (!Check(grid != nullptr,
             label + ": not a " + (spec.PolyData ? "vtkPolyData" : "vtkUnstructuredGrid")))
  {
    return false;
  }
  bool ok = Check(grid->GetNumberOfPoints() == spec.NumPoints,
                  label + ": expected " + std::to_string(spec.NumPoints) + " points, got " +
                    std::to_string(grid->GetNumberOfPoints()));
  ok = Check(grid->GetNumberOfCells() == static_cast<vtkIdType>(spec.Cells.size()),
             label + ": expected " + std::to_string(spec.Cells.size()) + " cells, got " +
               std::to_string(grid->GetNumberOfCells())) &&
    ok;
  if (!ok)
  {
    return false;
  }
  for (int i = 0; i < spec.NumPoints; ++i)
  {
    double x[3];
    grid->GetPoint(i, x);
    ok =
      Check(x[0] == i && x[1] == spec.Offset, label + ": wrong point " + std::to_string(i)) && ok;
  }
  auto* pointField = grid->GetPointData()->GetArray("pt_val");
  ok = Check(pointField && pointField->GetNumberOfTuples() == spec.NumPoints,
             label + ": missing or wrong pt_val") &&
    ok;
  for (int i = 0; ok && i < spec.NumPoints; ++i)
  {
    ok = Check(pointField->GetComponent(i, 0) == spec.Offset + i, label + ": wrong pt_val") && ok;
  }
  vtkNew<vtkIdList> ids;
  for (size_t c = 0; c < spec.Cells.size(); ++c)
  {
    const auto& cell = spec.Cells[c];
    const vtkIdType id = static_cast<vtkIdType>(c);
    ok = Check(grid->GetCellType(id) == ReadBackType(cell.Type),
               label + ": cell " + std::to_string(c) + " has type " +
                 std::to_string(grid->GetCellType(id)) + ", expected " +
                 std::to_string(ReadBackType(cell.Type))) &&
      ok;
    grid->GetCellPoints(id, ids);
    const auto expected = ReadBackIds(cell);
    bool same = ids->GetNumberOfIds() == static_cast<vtkIdType>(expected.size());
    for (size_t v = 0; same && v < expected.size(); ++v)
    {
      same = ids->GetId(static_cast<vtkIdType>(v)) == expected[v];
    }
    ok = Check(same, label + ": cell " + std::to_string(c) + " has wrong points") && ok;
  }
  auto* cellField = grid->GetCellData()->GetArray("cell_val");
  if (spec.Cells.empty())
  {
    ok = Check(!cellField || cellField->GetNumberOfTuples() == 0,
               label + ": cell_val should be empty") &&
      ok;
    return ok;
  }
  ok = Check(cellField &&
               cellField->GetNumberOfTuples() == static_cast<vtkIdType>(spec.Cells.size()) &&
               cellField->GetNumberOfComponents() == 2,
             label + ": missing or wrong cell_val") &&
    ok;
  for (size_t c = 0; ok && c < spec.Cells.size(); ++c)
  {
    const vtkIdType id = static_cast<vtkIdType>(c);
    ok = Check(cellField->GetComponent(id, 0) == spec.Offset + static_cast<double>(c) &&
                 cellField->GetComponent(id, 1) == -spec.Offset,
               label + ": wrong cell_val") &&
      ok;
  }
  return ok;
}

bool CheckPartitions(vtkPartitionedDataSet* pds,
                     const std::vector<Spec>& expected,
                     const std::string& label)
{
  if (!Check(pds && pds->GetNumberOfPartitions() == expected.size(),
             label + ": expected " + std::to_string(expected.size()) + " partitions, got " +
               std::to_string(pds ? pds->GetNumberOfPartitions() : 0)))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int p = 0; p < expected.size(); ++p)
  {
    ok = CheckGrid(pds->GetPartitionAsDataObject(p),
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

/// Read \c filename on rank 0, step by step, and check every step with
/// \c check. The result is shared with every rank.
bool CheckSteps(const std::string& filename,
                size_t numSteps,
                const std::function<bool(fides::DataContainer&, const std::string&)>& check,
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
        auto container = reader.ReadDataSet(Paths(filename), selections, fides::DataSetType::VTK);
        ok = check(*container, where) && ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  return AllRanks(ok);
}

bool CheckPDSSteps(const std::string& filename,
                   const std::vector<std::vector<Spec>>& steps,
                   const std::string& label)
{
  size_t step = 0;
  return CheckSteps(
    filename,
    steps.size(),
    [&](fides::DataContainer& container, const std::string& where) {
      return CheckPartitions(fides::GetAsVTKPDS(container), steps[step++], where);
    },
    label);
}

bool CheckPDCSteps(const std::string& filename,
                   const std::vector<Items>& steps,
                   const std::string& label)
{
  size_t step = 0;
  return CheckSteps(
    filename,
    steps.size(),
    [&](fides::DataContainer& container, const std::string& where) {
      const auto& items = steps[step++];
      auto pdc = fides::GetAsVTKPDC(container);
      if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == items.size(),
                 where + ": wrong number of items"))
      {
        return false;
      }
      bool ok = true;
      for (unsigned int i = 0; i < items.size(); ++i)
      {
        ok = CheckPartitions(pdc->GetPartitionedDataSet(i),
                             items[i].second,
                             where + " item '" + items[i].first + "'") &&
          ok;
      }
      return ok;
    },
    label);
}

/// \c write must throw on every rank, with a message containing \c expected.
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

/// Partitions with different cells in one step, on BP4 too: no partition
/// is empty, so no empty blocks are needed.
bool TestOneStep()
{
  bool ok = true;
  for (const std::string engine : { "BP4", "BP5" })
  {
    const std::vector<std::vector<Spec>> tetsMixed{ { Tets(0), Mixed(10), Tets(20) } };
    WritePDS("test-vtk-ugrid-layout-tets-mixed.bp", engine, tetsMixed);
    ok =
      CheckPDSSteps("test-vtk-ugrid-layout-tets-mixed.bp", tetsMixed, engine + " tets+mixed") && ok;

    const std::vector<std::vector<Spec>> tetsHexes{
      { Tets(0), Hexes(10), VoxelPixel(20), TetsSetCells(30) }
    };
    WritePDS("test-vtk-ugrid-layout-tets-hexes.bp", engine, tetsHexes);
    ok =
      CheckPDSSteps("test-vtk-ugrid-layout-tets-hexes.bp", tetsHexes, engine + " tets+hexes") && ok;
  }
  return Report(ok, "TestOneStep");
}

/// The cells change from step to step. The first step of each multi-step
/// test has a partition for each of up to 3 ranks: a rank without
/// partitions in the first step defines no field variables, and so cannot
/// write fields later (a separate issue).
bool TestSteps()
{
  const std::vector<std::vector<Spec>> steps{
    { Tets(0), Tets(10), Tets(15) },
    { Hexes(20), Hexes(30) },
    { Mixed(40), Tets(50), Hexes(60) },
    { Tets(70) },
  };
  WritePDS("test-vtk-ugrid-layout-steps.bp", "BP5", steps);
  const bool ok = CheckPDSSteps("test-vtk-ugrid-layout-steps.bp", steps, "steps");
  return Report(ok, "TestSteps");
}

/// Partitions with points but no cells, among others and alone, in the
/// first step and later ones.
bool TestPointsOnly()
{
  const std::vector<std::vector<Spec>> steps{
    { Tets(0), PointsOnly(10), Hexes(20) },
    { PointsOnly(30) },
    { Mixed(40), PointsOnly(50) },
  };
  WritePDS("test-vtk-ugrid-layout-points-only.bp", "BP5", steps);
  bool ok = CheckPDSSteps("test-vtk-ugrid-layout-points-only.bp", steps, "points only");

  const std::vector<std::vector<Spec>> first{
    { PointsOnly(0), PointsOnly(10), PointsOnly(15) },
    { Tets(20) },
  };
  WritePDS("test-vtk-ugrid-layout-points-only-first.bp", "BP5", first);
  ok =
    CheckPDSSteps("test-vtk-ugrid-layout-points-only-first.bp", first, "points only first") && ok;
  return Report(ok, "TestPointsOnly");
}

bool TestCollection()
{
  const std::vector<Items> steps{
    { { "a", { Tets(0), Hexes(10), Mixed(15) } },
      { "b", { PointsOnly(20), Mixed(30), Tets(35) } } },
    { { "a", { Hexes(40), PointsOnly(50) } }, { "b", { Tets(60) } } },
  };
  WritePDC("test-vtk-ugrid-layout-pdc.bp", "BP5", steps);
  const bool ok = CheckPDCSteps("test-vtk-ugrid-layout-pdc.bp", steps, "pdc");
  return Report(ok, "TestCollection");
}

/// Only BP5 and SST read empty blocks back, so other engines refuse a
/// partition without cells, on every rank.
bool TestBP4Refusal()
{
  const std::string filename = "test-vtk-ugrid-layout-bp4.bp";
  const std::string hint = "has points but no cells, so it needs empty blocks of its cell "
                           "variables and cell fields. Only the BP5 and SST engines read empty "
                           "blocks back";
  bool ok = ThrowsOnAllRanks(
    [&]() {
      WritePDS(filename, "BP4", { { Tets(0), PointsOnly(10), Hexes(20) } });
    },
    hint,
    "bp4 first step");
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP4", { { Tets(0), Hexes(10), Tets(20) }, { PointsOnly(0) } });
         },
         "Use BP5",
         "bp4 later step") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDC(filename, "BP4", { { { "a", { Tets(0) } }, { "b", { PointsOnly(0) } } } });
         },
         "Collection item 'b', partition 0",
         "bp4 collection") &&
    ok;
  return Report(ok, "TestBP4Refusal");
}

/// vtkPolyData partitions that lack some kinds of cells (verts, lines,
/// polys, strips), or have none, write empty blocks for them on BP5, and
/// read back as written. On BP4 such writes are refused; partitions with
/// the same kinds of cells still work there.
bool TestPolyData()
{
  const std::vector<std::vector<Spec>> oneStep{
    { PolyPointsOnly(0), PolyTris(10), PolyLinesTris(20), PolyVertsLinesStrips(30) }
  };
  WritePDS("test-vtk-ugrid-layout-poly.bp", "BP5", oneStep);
  bool ok = CheckPDSSteps("test-vtk-ugrid-layout-poly.bp", oneStep, "poly");

  const std::vector<std::vector<Spec>> steps{
    { PolyLinesTris(0), PolyVertsLinesStrips(10), PolyTris(20) },
    { PolyTris(30), PolyPointsOnly(40) },
    { PolyPointsOnly(50) },
    { PolyVertsLinesStrips(60), PolyLinesTris(70) },
  };
  WritePDS("test-vtk-ugrid-layout-poly-steps.bp", "BP5", steps);
  ok = CheckPDSSteps("test-vtk-ugrid-layout-poly-steps.bp", steps, "poly steps") && ok;

  const std::vector<Items> items{
    { { "p", { PolyPointsOnly(0), PolyTris(10), PolyLinesTris(20) } },
      { "u", { Tets(30), PointsOnly(40), Hexes(50) } } },
    { { "p", { PolyTris(60) } }, { "u", { Mixed(70) } } },
  };
  WritePDC("test-vtk-ugrid-layout-poly-pdc.bp", "BP5", items);
  ok = CheckPDCSteps("test-vtk-ugrid-layout-poly-pdc.bp", items, "poly pdc") && ok;

  const std::vector<std::vector<Spec>> noCells{
    { PolyPointsOnly(0), PolyPointsOnly(10), PolyPointsOnly(20) }
  };
  WritePDS("test-vtk-ugrid-layout-poly-nocells.bp", "BP5", noCells);
  ok = CheckPDSSteps("test-vtk-ugrid-layout-poly-nocells.bp", noCells, "poly no cells") && ok;

  const std::vector<std::vector<Spec>> same{ { PolyTris(0), PolyTris(10), PolyTris(20) } };
  WritePDS("test-vtk-ugrid-layout-poly-bp4.bp", "BP4", same);
  ok = CheckPDSSteps("test-vtk-ugrid-layout-poly-bp4.bp", same, "poly bp4") && ok;

  const std::string filename = "test-vtk-ugrid-layout-poly-errors.bp";
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP4", { { PolyTris(0), PolyLinesTris(10), PolyTris(20) } });
         },
         "without polydata lines cells, which other partitions have",
         "poly bp4 missing lines") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename, "BP4", { { PolyTris(0), PolyPointsOnly(10), PolyTris(20) } });
         },
         "has points but no cells, so it needs empty blocks",
         "poly bp4 points only") &&
    ok;
  ok =
    ThrowsOnAllRanks(
      [&]() {
        WritePDS(filename,
                 "BP4",
                 { { PolyLinesTris(0), PolyLinesTris(10), PolyLinesTris(20) }, { PolyTris(30) } });
      },
      "without polydata lines cells, which other partitions have",
      "poly bp4 missing lines in a later step") &&
    ok;
  ok = ThrowsOnAllRanks(
         [&]() {
           WritePDS(filename,
                    "BP5",
                    { { PolyTris(0), PolyTris(10), PolyTris(20) }, { PolyLinesTris(30) } });
         },
         "has polydata lines cells in this step, but had none in the first step written",
         "poly role added in a later step") &&
    ok;
  return Report(ok, "TestPolyData");
}

/// Partitions without cells streamed over SST, with either marshaling
/// method. Serial only: the writer runs on its own thread, since its Open
/// waits for the reader.
bool TestSST(const std::string& marshal)
{
  const std::string filename = "test-vtk-ugrid-layout-sst-" + marshal;
  const std::vector<std::vector<Spec>> steps{
    { Tets(0), PointsOnly(10), Hexes(20) },
    { PointsOnly(30) },
    { Mixed(40), PointsOnly(50) },
  };
  std::string writeError;
  std::thread writer([&]() {
    try
    {
      fides::io::FidesDataSetWriter w(filename, "SST");
      w.SetEngineParameters({ { "MarshalMethod", marshal } });
      for (const auto& step : steps)
      {
        w.BeginStep();
        w.Write(MyPDS(step));
        w.EndStep();
      }
      w.Close();
    }
    catch (const std::exception& e)
    {
      writeError = e.what();
    }
  });

  const std::string label = "sst (" + marshal + ")";
  bool ok = true;
  try
  {
    fides::DataSourceParams sourceParams{ { "engine_type", "SST" } };
    fides::Params params{ { "source", sourceParams } };
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, true, params);
    fides::metadata::MetaData selections;
    size_t step = 0;
    while (true)
    {
      const auto status = reader.PrepareNextStep(Paths(filename));
      if (status == fides::StepStatus::NotReady)
      {
        continue;
      }
      if (status == fides::StepStatus::EndOfStream)
      {
        break;
      }
      const std::string where = label + " step " + std::to_string(step);
      if (!Check(step < steps.size(), where + ": more steps than written"))
      {
        ok = false;
        break;
      }
      auto container = reader.ReadDataSet(Paths(filename), selections, fides::DataSetType::VTK);
      ok = CheckPartitions(fides::GetAsVTKPDS(*container), steps[step], where) && ok;
      ++step;
    }
    ok = Check(step == steps.size(), label + ": read " + std::to_string(step) + " steps") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": read failed: " + e.what());
  }
  writer.join();
  ok = Check(writeError.empty(), label + ": write failed: " + writeError) && ok;
  return Report(ok, "TestSST(" + marshal + ")");
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &Rank);
  MPI_Comm_size(MPI_COMM_WORLD, &Size);
#endif

  bool ok = true;
  if (argc > 1 && std::string(argv[1]) == "sst")
  {
    ok = TestSST("BP5");
    ok = TestSST("BP") && ok;
  }
  else
  {
    ok = TestOneStep();
    ok = TestSteps() && ok;
    ok = TestPointsOnly() && ok;
    ok = TestCollection() && ok;
    ok = TestBP4Refusal() && ok;
    ok = TestPolyData() && ok;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
