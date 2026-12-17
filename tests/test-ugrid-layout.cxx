// Unstructured partitions whose cells differ: one partition with only tets
// next to one with tets and hexes, or with only hexes, in one step or from
// step to step, and partitions with points but no cells. The partitions are
// built in the IR (docs/dev/tack-layout.md) with explicit cells, the layout in which
// VTK's IO/Fides module writes every vtkUnstructuredGrid, and written with
// fides::io::DataSetWriter, so all of these read back as written. A
// partition without cells writes empty blocks, which only BP5 and SST can
// read back; other engines refuse it. Polydata partitions that lack some
// kinds of cells are written with the polydata cell set. Runs serially, under
// MPI with the partitions of each step split across the ranks, and (with the
// argument "sst") streaming over SST.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#include <conduit.hpp>

#include <filesystem>
#include <functional>
#include <iostream>
#include <string>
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

using irtest::AllRanks;
using irtest::Cell;
using irtest::RemoveBPOnRank0;

constexpr int Vertex = static_cast<int>(fides::CellShape::Vertex);
constexpr int Line = static_cast<int>(fides::CellShape::Line);
constexpr int Triangle = static_cast<int>(fides::CellShape::Triangle);
constexpr int Quad = static_cast<int>(fides::CellShape::Quad);
constexpr int Tetra = static_cast<int>(fides::CellShape::Tetra);
constexpr int Hexahedron = static_cast<int>(fides::CellShape::Hexahedron);
constexpr int Wedge = static_cast<int>(fides::CellShape::Wedge);
constexpr int Pyramid = static_cast<int>(fides::CellShape::Pyramid);
constexpr int TriangleStrip = irtest::TriangleStripType;

/// A partition: points (i, Offset, 0), its cells, and a point field and a
/// cell field derived from Offset.
struct Spec
{
  int NumPoints;
  std::vector<Cell> Cells;
  double Offset;
  // A polydata partition; the cells must be in polydata order (verts, lines,
  // polys, strips).
  bool PolyData = false;
};

Spec Tets(double offset)
{
  return { 5, { { Tetra, { 0, 1, 2, 3 } }, { Tetra, { 1, 2, 3, 4 } } }, offset };
}

Spec Hexes(double offset)
{
  return { 12,
           { { Hexahedron, { 0, 1, 2, 3, 4, 5, 6, 7 } },
             { Hexahedron, { 4, 5, 6, 7, 8, 9, 10, 11 } } },
           offset };
}

Spec Mixed(double offset)
{
  return { 9,
           { { Tetra, { 0, 1, 2, 3 } },
             { Hexahedron, { 0, 1, 2, 3, 4, 5, 6, 7 } },
             { Wedge, { 2, 3, 4, 5, 6, 7 } },
             { Pyramid, { 4, 5, 6, 7, 8 } } },
           offset };
}

/// A hex, a tet and a quad: the explicit cells VTK's IO/Fides module writes
/// for a voxel and a pixel next to a tet (the voxel and the pixel as a hex
/// and a quad, with their points reordered).
Spec HexTetQuad(double offset)
{
  return { 8,
           { { Hexahedron, { 0, 1, 3, 2, 4, 5, 7, 6 } },
             { Tetra, { 0, 1, 2, 3 } },
             { Quad, { 4, 5, 7, 6 } } },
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
  return Poly(5, { { Triangle, { 0, 1, 2 } }, { Triangle, { 2, 3, 4 } } }, offset);
}

Spec PolyLinesTris(double offset)
{
  return Poly(5, { { Line, { 0, 1 } }, { Triangle, { 2, 3, 4 } } }, offset);
}

Spec PolyVertsLinesStrips(double offset)
{
  return Poly(
    6, { { Vertex, { 0 } }, { Line, { 1, 2 } }, { TriangleStrip, { 2, 3, 4, 5 } } }, offset);
}

Spec PolyPointsOnly(double offset)
{
  return Poly(4, {}, offset);
}

/// Add the partition of \c spec to \c item.
void Build(fides::OutputBuilder& b, conduit::Node& item, const Spec& spec)
{
  conduit::Node& part = b.AddPartition(item);
  std::vector<double> points;
  std::vector<double> pointField;
  for (int i = 0; i < spec.NumPoints; ++i)
  {
    points.insert(points.end(), { static_cast<double>(i), spec.Offset, 0.0 });
    pointField.push_back(spec.Offset + i);
  }
  irtest::SetExplicitPoints(b, part, points);
  if (spec.PolyData)
  {
    irtest::SetPolyDataCells(b, part, spec.Cells);
  }
  else
  {
    irtest::SetExplicitCells(b, part, spec.Cells);
  }
  irtest::AddField(b, part, "pt_val", fides::FieldAssociation::Points, pointField);
  std::vector<double> cellField;
  for (size_t c = 0; c < spec.Cells.size(); ++c)
  {
    cellField.insert(cellField.end(), { spec.Offset + static_cast<double>(c), -spec.Offset });
  }
  // Without cells, a typed empty array of two components.
  irtest::AddField(b, part, "cell_val", fides::FieldAssociation::Cells, cellField, 2);
}

/// This rank's share of \c n partitions: a contiguous range, so that the
/// blocks read back in the order of the specs.
std::pair<size_t, size_t> MyRange(size_t n)
{
  const size_t r = static_cast<size_t>(Rank);
  const size_t s = static_cast<size_t>(Size);
  return { r * n / s, (r + 1) * n / s };
}

/// Add this rank's partitions of \c specs to \c item.
void MyPartitions(fides::OutputBuilder& b, conduit::Node& item, const std::vector<Spec>& specs)
{
  const auto range = MyRange(specs.size());
  for (size_t i = range.first; i < range.second; ++i)
  {
    Build(b, item, specs[i]);
  }
}

using Items = std::vector<std::pair<std::string, std::vector<Spec>>>;

void WritePDS(const std::string& filename,
              const std::string& engine,
              const std::vector<std::vector<Spec>>& steps)
{
  RemoveBPOnRank0(filename);
  auto writer = irtest::MakeWriter(filename, engine);
  for (const auto& step : steps)
  {
    writer->BeginStep();
    fides::OutputBuilder b;
    MyPartitions(b, b.AddItem(), step);
    writer->Write(b);
    writer->EndStep();
  }
  writer->Close();
}

void WritePDC(const std::string& filename,
              const std::string& engine,
              const std::vector<Items>& steps)
{
  RemoveBPOnRank0(filename);
  auto writer = irtest::MakeWriter(filename, engine);
  for (const auto& step : steps)
  {
    writer->BeginStep();
    fides::OutputBuilder b;
    for (const auto& [name, specs] : step)
    {
      MyPartitions(b, irtest::AddItem(b, name), specs);
    }
    writer->Write(b);
    writer->EndStep();
  }
  writer->Close();
}

std::string ToString(const std::vector<int64_t>& ids)
{
  std::string s;
  for (auto id : ids)
  {
    s += (s.empty() ? "" : " ") + std::to_string(id);
  }
  return "(" + s + ")";
}

bool CheckGrid(const fides::OutputBuilder& ir,
               const conduit::Node& part,
               const Spec& spec,
               const std::string& label)
{
  // Explicit cells are one mixed entry; polydata's an entry of each kind
  // it has (none without cells).
  const std::string cellSetType = spec.PolyData ? "polydata" : "explicit";
  bool shaped = part.has_child("cells");
  if (shaped && spec.PolyData)
  {
    const conduit::Node& entries = part["cells"];
    for (conduit::index_t b = 0; b < entries.number_of_children(); ++b)
    {
      shaped = shaped && irtest::VariableShape(irtest::EntryShape(entries.child(b)));
    }
  }
  else if (shaped)
  {
    shaped = part["cells"].number_of_children() == 1 &&
      irtest::EntryShape(part["cells"].child(0)) == "mixed";
  }
  if (!Check(shaped, label + ": not a data set of " + cellSetType + " cells"))
  {
    return false;
  }
  const auto numPoints = static_cast<size_t>(spec.NumPoints);
  const size_t gotPoints = irtest::NumberOfPoints(ir, part);
  const size_t gotCells = irtest::NumberOfCells(ir, part);
  bool ok = Check(gotPoints == numPoints,
                  label + ": expected " + std::to_string(spec.NumPoints) + " points, got " +
                    std::to_string(gotPoints));
  ok = Check(gotCells == spec.Cells.size(),
             label + ": expected " + std::to_string(spec.Cells.size()) + " cells, got " +
               std::to_string(gotCells)) &&
    ok;
  if (!ok)
  {
    return false;
  }
  const auto points = irtest::Points(ir, part);
  for (size_t i = 0; i < numPoints; ++i)
  {
    ok = Check(points[3 * i] == static_cast<double>(i) && points[3 * i + 1] == spec.Offset,
               label + ": wrong point " + std::to_string(i)) &&
      ok;
  }
  const conduit::Node* pointField = irtest::FindField(part, "pt_val", "points");
  const fides::Buffer pointValues =
    pointField ? fides::BufferFromNode(ir, *pointField, "values") : fides::Buffer();
  ok = Check(pointValues.IsValid() && pointValues.NumValues == numPoints,
             label + ": missing or wrong pt_val") &&
    ok;
  if (ok)
  {
    const auto values = irtest::AsDoubles(pointValues);
    for (size_t i = 0; ok && i < numPoints; ++i)
    {
      ok = Check(values[i * static_cast<size_t>(pointValues.NumComponents)] ==
                   spec.Offset + static_cast<double>(i),
                 label + ": wrong pt_val") &&
        ok;
    }
  }
  const auto cells = irtest::Cells(ir, part);
  ok = Check(cells.size() == spec.Cells.size(),
             label + ": " + std::to_string(cells.size()) + " cells decoded, expected " +
               std::to_string(spec.Cells.size())) &&
    ok;
  for (size_t c = 0; c < spec.Cells.size() && c < cells.size(); ++c)
  {
    const auto& cell = spec.Cells[c];
    ok = Check(cells[c].Type == cell.Type,
               label + ": cell " + std::to_string(c) + " has type " +
                 std::to_string(cells[c].Type) + ", expected " + std::to_string(cell.Type)) &&
      ok;
    ok = Check(cells[c].Ids == cell.Ids,
               label + ": cell " + std::to_string(c) + " has wrong points " +
                 ToString(cells[c].Ids) + ", expected " + ToString(cell.Ids)) &&
      ok;
  }
  const conduit::Node* cellField = irtest::FindField(part, "cell_val", "cells");
  int cellComponents = 0;
  const auto values =
    cellField ? irtest::FieldValues(ir, *cellField, &cellComponents) : std::vector<double>();
  if (spec.Cells.empty())
  {
    ok = Check(values.empty(), label + ": cell_val should be empty") && ok;
    return ok;
  }
  ok = Check(cellComponents == 2 && values.size() == 2 * spec.Cells.size(),
             label + ": missing or wrong cell_val") &&
    ok;
  if (ok)
  {
    for (size_t c = 0; ok && c < spec.Cells.size(); ++c)
    {
      ok = Check(values[2 * c] == spec.Offset + static_cast<double>(c) &&
                   values[2 * c + 1] == -spec.Offset,
                 label + ": wrong cell_val") &&
        ok;
    }
  }
  return ok;
}

bool CheckPartitions(const fides::OutputBuilder& ir,
                     const conduit::Node* item,
                     const std::vector<Spec>& expected,
                     const std::string& label)
{
  const size_t got = item ? static_cast<size_t>(irtest::Partitions(*item).number_of_children()) : 0;
  if (!Check(item && got == expected.size(),
             label + ": expected " + std::to_string(expected.size()) + " partitions, got " +
               std::to_string(got)))
  {
    return false;
  }
  bool ok = true;
  for (size_t p = 0; p < expected.size(); ++p)
  {
    ok = CheckGrid(ir,
                   irtest::Partitions(*item)[static_cast<conduit::index_t>(p)],
                   expected[p],
                   label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
}

/// The first item of \c ir, or nullptr.
const conduit::Node* FirstItem(const fides::OutputBuilder& ir)
{
  const conduit::Node& items = irtest::Items(ir);
  return items.number_of_children() > 0 ? &items[0] : nullptr;
}

using irtest::Paths;

/// Read \c filename on rank 0, step by step, and check every step with
/// \c check. The result is shared with every rank.
bool CheckSteps(const std::string& filename,
                size_t numSteps,
                const std::function<bool(const fides::OutputBuilder&, const std::string&)>& check,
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
        auto ir = reader.ReadDataSet(Paths(filename), selections);
        ok = check(*ir, where) && ok;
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
    [&](const fides::OutputBuilder& ir, const std::string& where) {
      return CheckPartitions(ir, FirstItem(ir), steps[step++], where);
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
    [&](const fides::OutputBuilder& ir, const std::string& where) {
      const auto& items = steps[step++];
      const conduit::Node& read = irtest::Items(ir);
      if (!Check(static_cast<size_t>(read.number_of_children()) == items.size(),
                 where + ": wrong number of items"))
      {
        return false;
      }
      bool ok = true;
      for (size_t i = 0; i < items.size(); ++i)
      {
        const conduit::Node& item = read[static_cast<conduit::index_t>(i)];
        const std::string itemLabel = where + " item '" + items[i].first + "'";
        ok = Check(irtest::ItemName(item) == items[i].first,
                   itemLabel + ": read back as '" + irtest::ItemName(item) + "'") &&
          ok;
        ok = CheckPartitions(ir, &item, items[i].second, itemLabel) && ok;
      }
      return ok;
    },
    label);
}

using irtest::ThrowsOnAllRanks;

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
    WritePDS("test-ugrid-layout-tets-mixed.bp", engine, tetsMixed);
    ok = CheckPDSSteps("test-ugrid-layout-tets-mixed.bp", tetsMixed, engine + " tets+mixed") && ok;

    // A partition of tets next to one of hexes, one of hexes, tets and
    // quads, and one of tets again (in VTK, a grid with a voxel and a pixel,
    // and a grid whose cell types are a vtkConstantArray: what IO/Fides
    // writes for them).
    const std::vector<std::vector<Spec>> tetsHexes{
      { Tets(0), Hexes(10), HexTetQuad(20), Tets(30) }
    };
    WritePDS("test-ugrid-layout-tets-hexes.bp", engine, tetsHexes);
    ok = CheckPDSSteps("test-ugrid-layout-tets-hexes.bp", tetsHexes, engine + " tets+hexes") && ok;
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
  WritePDS("test-ugrid-layout-steps.bp", "BP5", steps);
  const bool ok = CheckPDSSteps("test-ugrid-layout-steps.bp", steps, "steps");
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
  WritePDS("test-ugrid-layout-points-only.bp", "BP5", steps);
  bool ok = CheckPDSSteps("test-ugrid-layout-points-only.bp", steps, "points only");

  const std::vector<std::vector<Spec>> first{
    { PointsOnly(0), PointsOnly(10), PointsOnly(15) },
    { Tets(20) },
  };
  WritePDS("test-ugrid-layout-points-only-first.bp", "BP5", first);
  ok = CheckPDSSteps("test-ugrid-layout-points-only-first.bp", first, "points only first") && ok;
  return Report(ok, "TestPointsOnly");
}

bool TestCollection()
{
  const std::vector<Items> steps{
    { { "a", { Tets(0), Hexes(10), Mixed(15) } },
      { "b", { PointsOnly(20), Mixed(30), Tets(35) } } },
    { { "a", { Hexes(40), PointsOnly(50) } }, { "b", { Tets(60) } } },
  };
  WritePDC("test-ugrid-layout-pdc.bp", "BP5", steps);
  const bool ok = CheckPDCSteps("test-ugrid-layout-pdc.bp", steps, "pdc");
  return Report(ok, "TestCollection");
}

/// Only BP5 and SST read empty blocks back, so other engines refuse a
/// partition without cells, on every rank.
bool TestBP4Refusal()
{
  const std::string filename = "test-ugrid-layout-bp4.bp";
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

/// Polydata partitions that lack some kinds of cells (verts, lines,
/// polys, strips), or have none, write empty blocks for them on BP5, and
/// read back as written. On BP4 such writes are refused; partitions with
/// the same kinds of cells still work there.
bool TestPolyData()
{
  const std::vector<std::vector<Spec>> oneStep{
    { PolyPointsOnly(0), PolyTris(10), PolyLinesTris(20), PolyVertsLinesStrips(30) }
  };
  WritePDS("test-ugrid-layout-poly.bp", "BP5", oneStep);
  bool ok = CheckPDSSteps("test-ugrid-layout-poly.bp", oneStep, "poly");

  const std::vector<std::vector<Spec>> steps{
    { PolyLinesTris(0), PolyVertsLinesStrips(10), PolyTris(20) },
    { PolyTris(30), PolyPointsOnly(40) },
    { PolyPointsOnly(50) },
    { PolyVertsLinesStrips(60), PolyLinesTris(70) },
  };
  WritePDS("test-ugrid-layout-poly-steps.bp", "BP5", steps);
  ok = CheckPDSSteps("test-ugrid-layout-poly-steps.bp", steps, "poly steps") && ok;

  const std::vector<Items> items{
    { { "p", { PolyPointsOnly(0), PolyTris(10), PolyLinesTris(20) } },
      { "u", { Tets(30), PointsOnly(40), Hexes(50) } } },
    { { "p", { PolyTris(60) } }, { "u", { Mixed(70) } } },
  };
  WritePDC("test-ugrid-layout-poly-pdc.bp", "BP5", items);
  ok = CheckPDCSteps("test-ugrid-layout-poly-pdc.bp", items, "poly pdc") && ok;

  const std::vector<std::vector<Spec>> noCells{
    { PolyPointsOnly(0), PolyPointsOnly(10), PolyPointsOnly(20) }
  };
  WritePDS("test-ugrid-layout-poly-nocells.bp", "BP5", noCells);
  ok = CheckPDSSteps("test-ugrid-layout-poly-nocells.bp", noCells, "poly no cells") && ok;

  const std::vector<std::vector<Spec>> same{ { PolyTris(0), PolyTris(10), PolyTris(20) } };
  WritePDS("test-ugrid-layout-poly-bp4.bp", "BP4", same);
  ok = CheckPDSSteps("test-ugrid-layout-poly-bp4.bp", same, "poly bp4") && ok;

  const std::string filename = "test-ugrid-layout-poly-errors.bp";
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
  const std::string filename = "test-ugrid-layout-sst-" + marshal;
  const std::vector<std::vector<Spec>> steps{
    { Tets(0), PointsOnly(10), Hexes(20) },
    { PointsOnly(30) },
    { Mixed(40), PointsOnly(50) },
  };
  // A contact file left by a killed run would make the reader wait for a dead writer.
  std::error_code ec;
  std::filesystem::remove(filename + ".sst", ec);
  std::string writeError;
  std::thread writer([&]() {
    try
    {
      fides::io::DataSetWriter w(filename, "SST");
      w.SetEngineParameters({ { "MarshalMethod", marshal } });
      for (const auto& step : steps)
      {
        w.BeginStep();
        fides::OutputBuilder b;
        MyPartitions(b, b.AddItem(), step);
        w.Write(b);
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
      auto ir = reader.ReadDataSet(Paths(filename), selections);
      ok = CheckPartitions(*ir, FirstItem(*ir), steps[step], where) && ok;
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
#endif
  Rank = irtest::Rank();
  Size = irtest::Size();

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
