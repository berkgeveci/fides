//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// A write the writer refuses must leave it usable, and leave nothing in the
// file: the next BeginStep, Close and the destructor work, and the file has
// only the steps written. Covers the data-set, cell-grid and collection
// paths, refusals in the first step (which must not fix the schema or the
// variables) and in later steps (which must not leave the blocks of the
// items checked before the refused one), refusals that only one MPI rank
// sees, and failures of DataSetWriter's own front end on one rank: an IR it
// cannot translate (ItemsFromIR, AssemblyFromIR) and a producer that reports
// its failure with FailWrite. The step rules themselves are covered by
// test-write-step-rules. Like vtkFidesWriter, the writes here do not call
// EndStep after a refused write. The IR is built by hand (docs/dev/ir.md)
// and written with fides::io::DataSetWriter; some cases drive the writer
// engine (fides::FidesWriter) directly. Runs serially and on 3 MPI ranks.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/FidesWriter.h>
#include <fides/internal/PartitionInfo.h>

#include "IRTestUtils.h"

#include <conduit.hpp>

#include <adios2.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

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

using fides_test::Check;

int Rank = 0;
int Size = 1;

using irtest::AllRanks;
using irtest::Barrier;

void RemoveBP(const std::string& filename)
{
  irtest::RemoveBPOnRank0(filename);
}

std::unique_ptr<fides::io::DataSetWriter> MakeWriter(const std::string& filename,
                                                     const std::string& engine)
{
  return irtest::MakeWriter(filename, engine);
}

/// The last rank, or the second partition when serial, is the odd one out
/// in a refused step: in parallel only that rank sees the problem.
bool OddOneOut()
{
  return Rank == Size - 1;
}

/// Adds a partition to an item of an IR.
using Part = std::function<void(fides::OutputBuilder&, conduit::Node& item)>;

/// A tetrahedron (explicit cells) whose points have \c floatPoints or double
/// coordinates, with point field "temp" = base + 10 * rank + point index.
Part Tet(double base, bool floatPoints)
{
  return [=](fides::OutputBuilder& b, conduit::Node& item) {
    conduit::Node& part = b.AddPartition(item);
    const std::vector<double> xyz{ 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
    if (floatPoints)
    {
      irtest::SetExplicitPoints(b, part, std::vector<float>(xyz.begin(), xyz.end()));
    }
    else
    {
      irtest::SetExplicitPoints(b, part, xyz);
    }
    irtest::SetExplicitCells(
      b, part, { { static_cast<int>(fides::CellShape::Tetra), { 0, 1, 2, 3 } } });
    std::vector<double> temp;
    temp.reserve(4);
    for (int i = 0; i < 4; ++i)
    {
      temp.push_back(base + 10.0 * Rank + static_cast<double>(i));
    }
    irtest::AddField(b, part, "temp", fides::FieldAssociation::Points, temp);
  };
}

/// A 3x3x3 image (uniform coordinates) with point field "density" = base +
/// 10 * rank + index, stored as float when \c floatField.
Part Image(double base, bool floatField = false)
{
  return [=](fides::OutputBuilder& b, conduit::Node& item) {
    conduit::Node& part = b.AddPartition(item);
    irtest::SetUniform(b, part, { 3, 3, 3 }, { 0.0, 0.0, 0.0 }, { 1.0, 1.0, 1.0 });
    std::vector<double> density;
    density.reserve(27);
    for (int i = 0; i < 27; ++i)
    {
      density.push_back(base + 10.0 * Rank + static_cast<double>(i));
    }
    if (floatField)
    {
      irtest::AddField(b,
                       part,
                       "density",
                       fides::FieldAssociation::Points,
                       std::vector<float>(density.begin(), density.end()));
    }
    else
    {
      irtest::AddField(b, part, "density", fides::FieldAssociation::Points, density);
    }
  };
}

/// A cell grid of options \c o.
Part Grid(const cgir::CellGridOptions& o)
{
  return
    [=](fides::OutputBuilder& b, conduit::Node& item) { cgir::AddCellGridPartition(b, item, o); };
}

/// \c good on this rank, and serially \c good plus \c bad; in parallel,
/// \c bad replaces \c good on the last rank.
std::vector<Part> WithOddOneOut(const Part& good, const Part& bad)
{
  if (Size == 1)
  {
    return { good, bad };
  }
  return { OddOneOut() ? bad : good };
}

/// An IR item named \c name (none when empty) with \c parts.
void AddItem(fides::OutputBuilder& b, const std::string& name, const std::vector<Part>& parts)
{
  conduit::Node& item = irtest::AddItem(b, name);
  for (const auto& p : parts)
  {
    p(b, item);
  }
}

/// Write one unnamed item of \c parts.
void WriteParts(fides::io::DataSetWriter& w, const std::vector<Part>& parts)
{
  fides::OutputBuilder b;
  AddItem(b, "", parts);
  w.Write(b);
}

/// Write a collection of named items.
void WriteItems(fides::io::DataSetWriter& w,
                const std::vector<std::pair<std::string, std::vector<Part>>>& items)
{
  fides::OutputBuilder b;
  for (const auto& item : items)
  {
    AddItem(b, item.first, item.second);
  }
  w.Write(b);
}

/// A step of a test: what to write, and whether the writer must refuse it
/// with an error mentioning \c refusal (on every rank).
struct Step
{
  std::function<void(fides::io::DataSetWriter&)> Write;
  std::string Refusal;
};

/// Write \c steps, checking that refused ones throw on every rank and
/// leave no step open; refused writes are not followed by EndStep.
bool WriteSteps(const std::string& filename,
                const std::string& engine,
                const std::vector<Step>& steps,
                const std::string& label)
{
  RemoveBP(filename);
  bool ok = true;
  auto writer = MakeWriter(filename, engine);
  for (size_t s = 0; s < steps.size(); ++s)
  {
    const std::string where = label + " step " + std::to_string(s);
    try
    {
      writer->BeginStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, where + ": BeginStep threw: " + e.what()) && ok;
      break;
    }
    if (steps[s].Refusal.empty())
    {
      try
      {
        steps[s].Write(*writer);
        writer->EndStep();
      }
      catch (const std::exception& e)
      {
        ok = Check(false, where + ": write threw: " + e.what()) && ok;
      }
      continue;
    }
    ok = cgir::Throws([&]() { steps[s].Write(*writer); }, steps[s].Refusal, where) && ok;
    ok = Check(!writer->IsStepOpen(), where + ": the step is still open after the refusal") && ok;
  }
  try
  {
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": Close threw: " + e.what()) && ok;
  }
  writer.reset();
  return AllRanks(ok);
}

/// The steps in \c filename (0 when it cannot be opened), and its
/// Fides_Data_Model attribute. Rank 0 only.
size_t StepsInFile(const std::string& filename, std::string& model)
{
  try
  {
    adios2::ADIOS adios;
    adios2::IO io = adios.DeclareIO("check");
    adios2::Engine engine = io.Open(filename, adios2::Mode::ReadRandomAccess);
    const size_t steps = engine.Steps();
    auto attr = io.InquireAttribute<std::string>("Fides_Data_Model");
    model = attr ? attr.Data().front() : std::string();
    engine.Close();
    return steps;
  }
  catch (const std::exception& e)
  {
    std::cerr << filename << ": " << e.what() << std::endl;
    return 0;
  }
}

using Expect = std::function<bool(const fides::OutputBuilder&)>;

/// On rank 0, check that \c filename has \c expected.size() steps and data
/// model \c model, and pass each step's IR to \c expected[step].
bool CheckFile(const std::string& filename,
               const std::string& model,
               const std::vector<Expect>& expected,
               const std::string& label)
{
  Barrier();
  bool ok = true;
  if (Rank == 0)
  {
    std::string written;
    const size_t steps = StepsInFile(filename, written);
    ok = Check(steps == expected.size(),
               label + ": expected " + std::to_string(expected.size()) + " steps, got " +
                 std::to_string(steps)) &&
      ok;
    ok = Check(written == model,
               label + ": data model is '" + written + "', expected '" + model + "'") &&
      ok;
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
      for (size_t s = 0; ok && s < expected.size(); ++s)
      {
        const std::string where = label + " step " + std::to_string(s);
        if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
                   where + ": PrepareNextStep failed"))
        {
          ok = false;
          break;
        }
        auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
        ok = Check(expected[s](*ir), where + ": data mismatch") && ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  return AllRanks(ok);
}

/// Item \c index of an IR, or nullptr.
const conduit::Node* ItemAt(const fides::OutputBuilder& ir, conduit::index_t index)
{
  const conduit::Node& items = irtest::Items(ir);
  return index < items.number_of_children() ? &items[index] : nullptr;
}

/// Whether \c item has one partition per rank.
bool OnePerRank(const conduit::Node* item, const std::string& label)
{
  return Check(item && irtest::NumberOfPartitions(*item) == Size,
               label + ": expected " + std::to_string(Size) + " partitions");
}

/// The values of field \c name of association \c association of a
/// partition (empty when it has none).
std::vector<double> FieldValues(const fides::OutputBuilder& ir,
                                const conduit::Node& part,
                                const std::string& name,
                                const std::string& association = "points")
{
  const conduit::Node* field = irtest::FindField(part, name, association);
  return field ? irtest::AsDoubles(fides::BufferFromNode(ir, *field, "values"))
               : std::vector<double>{};
}

/// The x coordinate of the first point of a partition, or NaN.
double FirstX(const fides::OutputBuilder& ir, const conduit::Node& part)
{
  const auto points = irtest::Points(ir, part);
  return points.empty() ? std::nan("") : points[0];
}

/// Partition \c p of \c item holds explicit cells with "temp" written by
/// rank \c p with \c base.
bool CheckTets(const fides::OutputBuilder& ir,
               const conduit::Node* item,
               double base,
               const std::string& label)
{
  if (!OnePerRank(item, label))
  {
    return false;
  }
  bool ok = true;
  for (conduit::index_t p = 0; p < irtest::NumberOfPartitions(*item); ++p)
  {
    const conduit::Node& part = (*item)["partitions"][p];
    const bool grid =
      part.has_path("cell_set/type") && part["cell_set/type"].as_string() == "explicit";
    const auto temp = FieldValues(ir, part, "temp");
    ok = Check(grid && irtest::NumberOfCells(ir, part) == 1 && temp.size() == 4 &&
                 std::abs(temp[3] - (base + 10.0 * static_cast<double>(p) + 3.0)) < 1e-12,
               label + ": partition " + std::to_string(p) + " mismatch" +
                 (grid ? " (" + std::to_string(irtest::NumberOfCells(ir, part)) + " cells, " +
                      std::to_string(irtest::NumberOfPoints(ir, part)) + " points, temp " +
                      (temp.size() == 4 ? std::to_string(temp[3]) : "missing") + ")"
                       : " (not explicit cells)")) &&
      ok;
  }
  return ok;
}

bool CheckImages(const fides::OutputBuilder& ir,
                 const conduit::Node* item,
                 double base,
                 const std::string& label)
{
  if (!OnePerRank(item, label))
  {
    return false;
  }
  bool ok = true;
  for (conduit::index_t p = 0; p < irtest::NumberOfPartitions(*item); ++p)
  {
    const conduit::Node& part = (*item)["partitions"][p];
    const bool image = part.has_path("coordinate_system/type") &&
      part["coordinate_system/type"].as_string() == "uniform";
    const auto density = FieldValues(ir, part, "density");
    ok = Check(image && density.size() == 27 &&
                 std::abs(density[26] - (base + 10.0 * static_cast<double>(p) + 26.0)) < 1e-12,
               label + ": partition " + std::to_string(p) + " mismatch") &&
      ok;
  }
  return ok;
}

bool CheckGrids(const fides::OutputBuilder& ir,
                const conduit::Node* item,
                const cgir::CellGridOptions& o,
                const std::string& label)
{
  if (!OnePerRank(item, label))
  {
    return false;
  }
  bool ok = true;
  for (conduit::index_t p = 0; p < irtest::NumberOfPartitions(*item); ++p)
  {
    ok = cgir::CheckCellGrid(
           ir, (*item)["partitions"][p], o, label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
}

/// Each partition of the only item has one cell, and its first point at x
/// = base + its index (see Triangle); with \c density, the point field
/// "density" of 3 values, the last 2.
bool CheckTriangles(const fides::OutputBuilder& ir,
                    double base,
                    const std::string& label,
                    bool density = false)
{
  const conduit::Node* item = irtest::Items(ir).number_of_children() == 1 ? ItemAt(ir, 0) : nullptr;
  bool result = Check(item && irtest::NumberOfPartitions(*item) == Size,
                      label + ": expected one partition per rank");
  for (conduit::index_t p = 0; result && p < irtest::NumberOfPartitions(*item); ++p)
  {
    const conduit::Node& part = (*item)["partitions"][p];
    const auto values = FieldValues(ir, part, "density");
    result = Check(irtest::NumberOfCells(ir, part) == 1 && irtest::NumberOfPoints(ir, part) == 3 &&
                     FirstX(ir, part) == base + static_cast<double>(p) &&
                     (!density || (values.size() == 3 && values[2] == 2.0)),
                   label + ": partition " + std::to_string(p) + " mismatch") &&
      result;
  }
  return result;
}

cgir::CellGridOptions GridOptions(double offset)
{
  cgir::CellGridOptions o;
  o.CellTypes = { "vtkDGHex", "vtkDGTet" };
  o.Scalars = { "scalar0" };
  o.Offset = offset;
  return o;
}

bool TestDataSet(const std::string& engine)
{
  const std::string label = "data set (" + engine + ")";
  const std::string filename = "test-write-step-error-dataset-" + engine + ".bp";
  auto tets = [](double base) {
    return [=](fides::io::DataSetWriter& w) { WriteParts(w, { Tet(base, false) }); };
  };
  const std::vector<Step> steps = {
    // Refused in the first step, on one rank: the next step must be free to
    // choose another layout.
    { [](fides::io::DataSetWriter& w) {
       WriteParts(w, WithOddOneOut(Image(0.0), Tet(0.0, false)));
     },
      "CoordType and CellType" },
    { tets(100.0), "" },
    // Refused in a later step: the types are fixed by the first step.
    { [](fides::io::DataSetWriter& w) { WriteParts(w, { Image(200.0) }); },
      "cannot change between steps" },
    // A cell grid on one rank: refused by the translation of the IR
    // serially (one item mixing both), by the agreement on what the step
    // writes in parallel.
    { [](fides::io::DataSetWriter& w) {
       WriteParts(w, WithOddOneOut(Tet(250.0, false), Grid(GridOptions(250.0))));
     },
      Size == 1 ? "mixes data set and cell grid partitions" : "disagree on what this step writes" },
    { tets(300.0), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) {
      return CheckTets(ir, ItemAt(ir, 0), base, label + " tets");
    };
  };
  ok = CheckFile(filename, "unstructured", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestDataSet (" << engine << ") passed" << std::endl;
  }
  return ok;
}

bool TestCellGrid(const std::string& engine)
{
  const std::string label = "cell grid (" + engine + ")";
  const std::string filename = "test-write-step-error-cellgrid-" + engine + ".bp";
  auto grids = [](const cgir::CellGridOptions& good, const cgir::CellGridOptions& bad) {
    return
      [=](fides::io::DataSetWriter& w) { WriteParts(w, WithOddOneOut(Grid(good), Grid(bad))); };
  };
  auto valid = [](const cgir::CellGridOptions& o) {
    return [=](fides::io::DataSetWriter& w) { WriteParts(w, { Grid(o) }); };
  };
  cgir::CellGridOptions order2 = GridOptions(0.0);
  order2.ShapeOrder = 2;
  cgir::CellGridOptions extraScalar = GridOptions(200.0);
  extraScalar.Scalars = { "scalar0", "scalar1" };
  const std::vector<Step> steps = {
    { grids(GridOptions(0.0), order2), "'shape/vtkDGHex/order' is 1 vs 2" },
    { valid(GridOptions(100.0)), "" },
    { grids(GridOptions(200.0), extraScalar), "scalar1" },
    { valid(GridOptions(300.0)), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double offset) {
    return [=](const fides::OutputBuilder& ir) {
      return CheckGrids(ir, ItemAt(ir, 0), GridOptions(offset), label);
    };
  };
  ok = CheckFile(filename, "cell_grid", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestCellGrid (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// Items "image" and "image2" pass their checks, and "tets" is refused
/// between them: none of them may be written in that step.
bool TestCollection(const std::string& engine)
{
  const std::string label = "collection (" + engine + ")";
  const std::string filename = "test-write-step-error-pdc-" + engine + ".bp";
  auto write = [](double base, const std::vector<Part>& tets) {
    return [=](fides::io::DataSetWriter& w) {
      WriteItems(
        w, { { "image", { Image(base) } }, { "tets", tets }, { "image2", { Image(base + 1.0) } } });
    };
  };
  auto good = [](double base) { return std::vector<Part>{ Tet(base, false) }; };
  auto bad = [](double base) { return WithOddOneOut(Tet(base, false), Image(base)); };
  const std::vector<Step> steps = {
    { write(0.0, bad(0.0)), "CoordType and CellType" },
    { write(100.0, good(100.0)), "" },
    { write(200.0, bad(200.0)), "CoordType and CellType" },
    { write(300.0, good(300.0)), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) {
      if (!Check(irtest::Items(ir).number_of_children() == 3, label + ": expected 3 items"))
      {
        return false;
      }
      bool result = CheckImages(ir, ItemAt(ir, 0), base, label + " 'image'");
      result = CheckTets(ir, ItemAt(ir, 1), base, label + " 'tets'") && result;
      result = CheckImages(ir, ItemAt(ir, 2), base + 1.0, label + " 'image2'") && result;
      return result;
    };
  };
  ok = CheckFile(filename, "collection", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestCollection (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A file whose only write is refused: Close, a later EndStep and the
/// destructor must not throw (or abort), and nothing is written.
bool TestOnlyRefused(const std::string& engine)
{
  const std::string filename = "test-write-step-error-only-" + engine + ".bp";
  bool ok = true;
  auto refuse = [](fides::io::DataSetWriter& w) {
    WriteParts(w, WithOddOneOut(Tet(0.0, false), Image(0.0)));
  };

  // Close without EndStep, as vtkFidesWriter does after a failed write.
  RemoveBP(filename);
  {
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = cgir::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
    try
    {
      writer->Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, std::string("only refused: Close threw: ") + e.what()) && ok;
    }
  }
  // EndStep after the refusal does nothing; the destructor closes.
  RemoveBP(filename);
  {
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = cgir::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
    try
    {
      writer->EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, std::string("only refused: EndStep threw: ") + e.what()) && ok;
    }
    ok = cgir::Throws([&]() { writer->EndStep(); },
                      "BeginStep() must be called before EndStep()",
                      "only refused: second EndStep") &&
      ok;
  }
  // Neither Close nor EndStep: the destructor alone.
  RemoveBP(filename);
  {
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = cgir::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
  }
  Barrier();
  if (Rank == 0)
  {
    // ADIOS2 writes one empty step into a file closed without any, so the
    // file has no data and no schema.
    std::string model;
    StepsInFile(filename, model);
    ok = Check(model.empty(), "only refused: a data model was written") && ok;
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestOnlyRefused (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A rectilinear partition of 3 x 2 x 2 points, starting at \c base in x.
fides::PartitionInfo Rectilinear(double base)
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
  p.Cells = fides::PartitionInfo::CellType::Structured;
  auto axis = [](size_t n, double start) {
    auto a = fides::AllocateRawArray<double>(n);
    for (size_t i = 0; i < n; ++i)
    {
      a.GetWritePointer<double>()[i] = start + static_cast<double>(i);
    }
    return a;
  };
  p.XCoords = axis(3, base);
  p.YCoords = axis(2, 0.0);
  p.ZCoords = axis(2, 0.0);
  return p;
}

/// A cell-grid partition of one tetrahedron. With \c noBuffer, the values
/// of its shape attribute have no buffer, which no check of the writer
/// looks at (those of a data set's arrays are checked), but ADIOS2 refuses
/// to put.
fides::CellGridPartitionInfo OneTet(bool noBuffer)
{
  fides::CellGridPartitionInfo p;
  p.CellTypes = { { "vtkDGTet", "tetrahedron" } };
  fides::CellGridPartitionInfo::AttributePerType perType;
  perType.CellTypeName = "vtkDGTet";
  perType.FunctionSpace = "HGRAD";
  perType.Basis = "C";
  perType.DOFSharing = "points";
  auto conn = fides::AllocateRawArray<int64_t>(4);
  for (size_t i = 0; i < 4; ++i)
  {
    conn.GetWritePointer<int64_t>()[i] = static_cast<int64_t>(i);
  }
  auto values = fides::AllocateRawArray<double>(4, 3);
  for (size_t i = 0; i < 12; ++i)
  {
    values.GetWritePointer<double>()[i] = static_cast<double>(i % 5);
  }
  if (noBuffer)
  {
    values = fides::RawArray(nullptr, 4, 3, fides::DataType::Float64);
  }
  perType.Roles["connectivity"] = { "vtkDGTet", "conn", conn };
  perType.Roles["values"] = { "coordinates", "points", values };
  fides::CellGridPartitionInfo::Attribute shape;
  shape.Name = "shape";
  shape.Space = "ℝ³";
  shape.Components = 3;
  shape.IsShape = true;
  shape.PerCellType = { perType };
  p.Attributes = { shape };
  return p;
}

/// A first step that fails after its checks leaves a file without a usable
/// schema. Every later BeginStep and write must then throw, on every rank,
/// and Close and the destructor must still work. The failure here is
/// ADIOS2's: a cell-grid partition of a rank (in parallel the last rank
/// only) has an array without a buffer, and ADIOS2 refuses to put it.
/// Through FidesWriter, since an IR leaf always has a buffer. (This used to
/// be a data set array without a buffer, and before that a point field
/// whose number of components differs between two partitions; both are now
/// refused before anything is written.)
bool TestFirstStepFailed(const std::string& engine)
{
  const std::string label = "first step failed (" + engine + ")";
  const std::string filename = "test-write-step-error-first-failed-" + engine + ".bp";
  const std::string cannotContinue = "this file cannot be continued";
  auto partitions = []() {
    std::vector<fides::CellGridPartitionInfo> out{ OneTet(false) };
    if (OddOneOut())
    {
      out.push_back(OneTet(true));
    }
    return out;
  };
  bool ok = true;
  for (const bool close : { true, false })
  {
    RemoveBP(filename);
#if FIDES_USE_MPI
    auto writer = std::make_unique<fides::FidesWriter>(filename, MPI_COMM_WORLD, engine);
#else
    auto writer = std::make_unique<fides::FidesWriter>(filename, engine);
#endif
    writer->BeginStep();
    std::string failure;
    try
    {
      writer->Write(partitions());
    }
    catch (const std::exception& e)
    {
      failure = e.what();
    }
    if (failure.empty())
    {
      // Older ADIOS2 versions may accept the put, so there is nothing to
      // test with them. (Every rank gets here together: the failure of a
      // write is thrown on all ranks or on none.)
      writer->EndStep();
      writer->Close();
      if (Rank == 0)
      {
        std::cout << "TestFirstStepFailed (" << engine
                  << ") skipped: this ADIOS2 puts an array without a buffer" << std::endl;
      }
      return AllRanks(ok);
    }
    ok = Check(failure.find("null pointer") != std::string::npos,
               label + ": first step: error does not mention 'null pointer': " + failure) &&
      ok;
    ok = Check(!writer->IsStepOpen(), label + ": the step is still open") && ok;
    for (int attempt = 0; attempt < 2; ++attempt)
    {
      ok =
        cgir::Throws([&]() { writer->BeginStep(); }, cannotContinue, label + ": BeginStep") && ok;
      ok = Check(!writer->IsStepOpen(), label + ": BeginStep opened a step") && ok;
      ok = cgir::Throws(
             [&]() { writer->Write(std::vector<fides::PartitionInfo>{ Rectilinear(100.0) }); },
             cannotContinue,
             label + ": Write") &&
        ok;
    }
    if (close)
    {
      try
      {
        writer->Close();
      }
      catch (const std::exception& e)
      {
        ok = Check(false, label + ": Close threw: " + e.what()) && ok;
      }
    }
    writer.reset(); // the destructor must not throw
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestFirstStepFailed (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A step with no write (BeginStep then EndStep) leaves no step in the
/// file, before, between and after written steps. BP4 matters most: it
/// cannot read a step without variables back. A file with no written step
/// has no schema (rule 4: the first step written fixes it).
bool TestNoWriteStep(const std::string& engine)
{
  const std::string label = "no-write steps (" + engine + ")";
  const std::string filename = "test-write-step-error-no-write-" + engine + ".bp";
  const Step none{ [](fides::io::DataSetWriter&) {}, "" };
  auto tets = [](double base) {
    return Step{ [=](fides::io::DataSetWriter& w) { WriteParts(w, { Tet(base, false) }); }, "" };
  };
  bool ok = WriteSteps(filename, engine, { none, tets(100.0), none, tets(300.0), none }, label);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) {
      return CheckTets(ir, ItemAt(ir, 0), base, label + " tets");
    };
  };
  ok = CheckFile(filename, "unstructured", { expect(100.0), expect(300.0) }, label) && ok;

  const std::string onlyLabel = "only no-write steps (" + engine + ")";
  const std::string onlyFile = "test-write-step-error-no-write-only-" + engine + ".bp";
  ok = WriteSteps(onlyFile, engine, { none, none }, onlyLabel) && ok;
  Barrier();
  if (Rank == 0)
  {
    std::string model;
    StepsInFile(onlyFile, model);
    ok = Check(model.empty(), onlyLabel + ": a data model was written") && ok;
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestNoWriteStep (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A time set in a step that is refused, or in a step without a write,
/// belongs to no step: when no written step sets a time, the schema names
/// no time variable and the file has none.
bool TestTimeOfDroppedStep(const std::string& engine)
{
  const std::string label = "time of a dropped step (" + engine + ")";
  const std::string filename = "test-write-step-error-droppedtime-" + engine + ".bp";
  RemoveBP(filename);
  bool ok = true;
  auto tets = [](fides::io::DataSetWriter& w, double base) { WriteParts(w, { Tet(base, false) }); };
  try
  {
    auto writer = MakeWriter(filename, engine);
    // Refused first step, with a time.
    writer->BeginStep();
    writer->SetCurrentTime(1.0);
    ok = cgir::Throws([&]() { WriteParts(*writer, WithOddOneOut(Image(0.0), Tet(0.0, false))); },
                      "CoordType and CellType",
                      label) &&
      ok;
    // The file's first step, without a time.
    writer->BeginStep();
    tets(*writer, 100.0);
    writer->EndStep();
    // A step without a write, with a time: dropped, and so is its time.
    writer->BeginStep();
    writer->SetCurrentTime(2.0);
    writer->EndStep();
    writer->BeginStep();
    tets(*writer, 300.0);
    writer->EndStep();
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what());
  }
  ok = AllRanks(ok);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) {
      return CheckTets(ir, ItemAt(ir, 0), base, label + " tets");
    };
  };
  ok = CheckFile(filename, "unstructured", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0)
  {
    try
    {
      adios2::ADIOS adios;
      adios2::IO io = adios.DeclareIO("check-time");
      adios2::Engine reader = io.Open(filename, adios2::Mode::ReadRandomAccess);
      ok =
        Check(!io.InquireVariable<double>("time"), label + ": the file has a time variable") && ok;
      auto schema = io.InquireAttribute<std::string>("fides/schema");
      ok = Check(static_cast<bool>(schema), label + ": no fides/schema attribute") && ok;
      if (schema)
      {
        // step_information names a "variable" only when the file has times.
        const std::string text = schema.Data().front();
        const auto info = text.find("\"step_information\"");
        const auto end = info == std::string::npos ? info : text.find('}', info);
        ok = Check(info != std::string::npos &&
                     text.substr(info, end - info).find("\"variable\"") == std::string::npos,
                   label + ": the schema names a time variable: " + text) &&
          ok;
      }
      reader.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": inspecting the file threw: " + e.what());
    }
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestTimeOfDroppedStep (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A triangle of explicit coordinates, x shifted by \c base + rank, with
/// cell shape \c shape.
fides::PartitionInfo Triangle(double base, fides::CellShape shape)
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  p.Cells = fides::PartitionInfo::CellType::SingleType;
  p.ExplicitCoords = fides::AllocateRawArray<double>(3, 3);
  double* c = p.ExplicitCoords.GetWritePointer<double>();
  const double xyz[9] = { 0, 0, 0, 1, 0, 0, 0, 1, 0 };
  for (int i = 0; i < 9; ++i)
  {
    c[i] = xyz[i] + (i % 3 == 0 ? base + Rank : 0.0);
  }
  p.SingleTypeConnectivity = fides::AllocateRawArray<int64_t>(3);
  int64_t* conn = p.SingleTypeConnectivity.GetWritePointer<int64_t>();
  conn[0] = 0;
  conn[1] = 1;
  conn[2] = 2;
  p.SingleCellShape = shape;
  p.VertsPerCell = 3;
  return p;
}

/// A cell shape the schema cannot name is refused by every rank before
/// anything is written, for a collection item as for Write (TestCellShape),
/// and the writer stays usable. (The ranks of a collection used to find out
/// when the lowest rank with data built the item's schema body, between two
/// collective calls, and the others waited in the next one forever.)
/// Through FidesWriter, which takes any cell shape.
bool TestSchemaBodyFails(const std::string& engine)
{
  const std::string label = "schema body fails (" + engine + ")";
  const std::string filename = "test-write-step-error-schema-body-" + engine + ".bp";
  RemoveBP(filename);
  bool ok = true;
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    // A cell shape that does not exist, on purpose.
    // NOLINTNEXTLINE(clang-analyzer-optin.core.EnumCastOutOfRange)
    const auto bad = static_cast<fides::CellShape>(42);
    writer.BeginStep();
    ok = cgir::Throws(
           [&]() {
             writer.WriteCollection({ { "a", { Triangle(0.0, bad) } } });
           },
           "unknown SingleCellShape",
           label + ": refused step") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    try
    {
      writer.BeginStep();
      writer.WriteCollection({ { "a", { Triangle(100.0, fides::CellShape::Triangle) } } });
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  auto expect = [&](const fides::OutputBuilder& ir) {
    if (!Check(irtest::Items(ir).number_of_children() == 1, label + ": expected 1 item"))
    {
      return false;
    }
    return CheckTriangles(ir, 100.0, label);
  };
  ok = CheckFile(filename, "collection", { expect }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestSchemaBodyFails (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// Rule 7: the schema names one cell shape for a single-type cell set, so
/// the partitions of a write, the ranks and the steps must have the same.
/// A refused step leaves nothing behind, and the writer stays usable.
bool TestCellShape(const std::string& engine)
{
  const std::string label = "cell shape (" + engine + ")";
  const std::string filename = "test-write-step-error-cell-shape-" + engine + ".bp";
  RemoveBP(filename);
  const auto triangle = fides::CellShape::Triangle;
  // Not a shape of 3 vertices; the writer only compares.
  const auto other = fides::CellShape::Quad;
  bool ok = true;
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    // Two partitions of one rank.
    writer.BeginStep();
    ok = cgir::Throws(
           [&]() {
             if (OddOneOut())
             {
               writer.Write({ Triangle(0.0, triangle), Triangle(0.0, other) });
             }
             else
             {
               writer.Write({ Triangle(0.0, triangle) });
             }
           },
           "All partitions must have cells of the same shape",
           label + ": two partitions") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    // A shape that does not exist, on one rank: the schema cannot name it,
    // and the step used to be in the file, without a schema, by the time
    // that was found out.
    // NOLINTNEXTLINE(clang-analyzer-optin.core.EnumCastOutOfRange)
    const auto bad = static_cast<fides::CellShape>(42);
    writer.BeginStep();
    ok = cgir::Throws([&]() { writer.Write({ Triangle(0.0, OddOneOut() ? bad : triangle) }); },
                      "unknown SingleCellShape",
                      label + ": unknown shape") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    // Two ranks.
    if (Size > 1)
    {
      writer.BeginStep();
      ok = cgir::Throws([&]() { writer.Write({ Triangle(0.0, OddOneOut() ? other : triangle) }); },
                        "all ranks must have cells of the same shape",
                        label + ": two ranks") &&
        ok;
      writer.BeginStep();
      ok =
        cgir::Throws(
          [&]() {
            writer.WriteCollection({ { "a", { Triangle(0.0, OddOneOut() ? other : triangle) } } });
          },
          "Collection item 'a': all ranks must have cells of the same shape",
          label + ": two ranks, collection") &&
        ok;
    }
    try
    {
      writer.BeginStep();
      writer.Write({ Triangle(100.0, triangle) });
      writer.EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    // Two steps.
    writer.BeginStep();
    ok = cgir::Throws([&]() { writer.Write({ Triangle(200.0, other) }); },
                      "the cell shape cannot change between steps",
                      label + ": two steps") &&
      ok;
    try
    {
      writer.BeginStep();
      writer.Write({ Triangle(300.0, triangle) });
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) { return CheckTriangles(ir, base, label); };
  };
  ok = CheckFile(filename, "unstructured_single", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestCellShape (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A step takes one write: a second one in the same step would put a
/// second set of blocks to the same variables, so it is refused, on every
/// rank. The step ends with what the first write put.
bool TestOneWritePerStep(const std::string& engine)
{
  const std::string label = "one write per step (" + engine + ")";
  const std::string filename = "test-write-step-error-one-write-" + engine + ".bp";
  RemoveBP(filename);
  const auto triangle = fides::CellShape::Triangle;
  const std::string already = "this step was already written";
  bool ok = true;
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    try
    {
      writer.BeginStep();
      writer.Write({ Triangle(100.0, triangle) });
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    ok = cgir::Throws(
           [&]() { writer.Write({ Triangle(200.0, triangle) }); }, already, label + ": Write") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    try
    {
      writer.BeginStep();
      writer.Write({ Triangle(300.0, triangle) });
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
  }
  {
    // A collection, and a write that is refused for its own reasons too.
    const std::string collection = "test-write-step-error-one-write-pdc-" + engine + ".bp";
    RemoveBP(collection);
#if FIDES_USE_MPI
    fides::FidesWriter writer(collection, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(collection, engine);
#endif
    try
    {
      writer.BeginStep();
      writer.WriteCollection({ { "a", { Triangle(0.0, triangle) } } });
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": collection write threw: " + e.what()) && ok;
    }
    ok = cgir::Throws(
           [&]() {
             writer.WriteCollection({ { "b", { Triangle(0.0, triangle) } } });
           },
           already,
           label + ": WriteCollection") &&
      ok;
    try
    {
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": Close threw: " + e.what()) && ok;
    }
    RemoveBP(collection);
  }
  ok = AllRanks(ok);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) { return CheckTriangles(ir, base, label); };
  };
  ok = CheckFile(filename, "unstructured_single", { expect(100.0), expect(300.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestOneWritePerStep (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A point field of \c values values (one per point of Triangle when 3)
/// and \c components components, without a buffer when \c noBuffer.
fides::FieldInfo PointField(size_t values, int components = 1, bool noBuffer = false)
{
  fides::FieldInfo field;
  field.Name = "density";
  field.Association = fides::FieldAssociation::Points;
  field.Data = fides::AllocateRawArray<double>(values, components);
  double* d = field.Data.GetWritePointer<double>();
  for (size_t i = 0; i < values * static_cast<size_t>(components); ++i)
  {
    d[i] = static_cast<double>(i);
  }
  if (noBuffer)
  {
    field.Data = fides::RawArray(nullptr, values, components, fides::DataType::Float64);
  }
  return field;
}

/// The arrays of a partition are put as they are, so those that would be
/// put wrongly are refused, on every rank, before anything is written: an
/// array or a field with values but no buffer (they used to be left out
/// without a word, or to fail in ADIOS2 after the step had started),
/// explicit coordinates that do not have 3 components (they are put as 3
/// per point), a field that does not have one value per point or cell
/// (as many are put as the partition has points or cells), and uniform or
/// rectilinear coordinates with cells that are not structured (only the
/// coordinate variables were defined, so the put of the cells threw after
/// the step had started, and a first step left the file unusable).
bool TestPartitionArrays(const std::string& engine)
{
  const std::string label = "partition arrays (" + engine + ")";
  const std::string filename = "test-write-step-error-arrays-" + engine + ".bp";
  RemoveBP(filename);
  const auto triangle = fides::CellShape::Triangle;
  using Change = std::function<void(fides::PartitionInfo&)>;
  const std::vector<std::pair<Change, std::string>> refused = {
    { [](fides::PartitionInfo& p) {
       p.ExplicitCoords = fides::RawArray(nullptr, 3, 3, fides::DataType::Float64);
     },
      "ExplicitCoords of a partition have 3 values but no data buffer" },
    { [](fides::PartitionInfo& p) {
       p.SingleTypeConnectivity = fides::RawArray(nullptr, 3, 1, fides::DataType::Int64);
     },
      "SingleTypeConnectivity of a partition have 3 values but no data buffer" },
    { [](fides::PartitionInfo& p) { p.ExplicitCoords = fides::AllocateRawArray<double>(3, 2); },
      "must have 3 components, not 2" },
    { [](fides::PartitionInfo& p) { p.Fields = { PointField(3, 1, true) }; },
      "the point field 'density' has 3 values but no data buffer on partition 0" },
    { [](fides::PartitionInfo& p) { p.Fields = { PointField(2) }; },
      "the point field 'density' has 2 values on partition 0, which has 3 points" },
    { [](fides::PartitionInfo& p) { p.Fields = { PointField(4) }; },
      "the point field 'density' has 4 values on partition 0, which has 3 points" },
    { [](fides::PartitionInfo& p) {
       p.Coordinates = fides::PartitionInfo::CoordType::Uniform;
       p.Dims[0] = 3;
       p.Dims[1] = 1;
       p.Dims[2] = 1;
     },
      "uniform coordinates but cells that are not structured" },
    { [](fides::PartitionInfo& p) {
       p.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
       p.XCoords = fides::AllocateRawArray<double>(3);
       p.YCoords = fides::AllocateRawArray<double>(1);
       p.ZCoords = fides::AllocateRawArray<double>(1);
     },
      "rectilinear coordinates but cells that are not structured" },
  };
  bool ok = true;
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    auto good = [&](double base) {
      auto p = Triangle(base, triangle);
      p.Fields = { PointField(3) };
      return p;
    };
    // In the first step, and against the fields of the first step.
    for (const bool first : { true, false })
    {
      for (size_t i = 0; i < refused.size(); ++i)
      {
        auto p = good(0.0);
        if (OddOneOut())
        {
          refused[i].first(p);
        }
        writer.BeginStep();
        ok = cgir::Throws([&]() { writer.Write({ p }); },
                          refused[i].second,
                          label + ": case " + std::to_string(i)) &&
          ok;
        ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
      }
      writer.BeginStep();
      ok = cgir::Throws(
             [&]() {
               auto p = good(0.0);
               if (OddOneOut())
               {
                 refused[0].first(p);
               }
               writer.WriteCollection({ { "a", { p } } });
             },
             first ? refused[0].second : "cannot mix",
             label + ": collection") &&
        ok;
      try
      {
        writer.BeginStep();
        writer.Write({ good(first ? 100.0 : 200.0) });
        writer.EndStep();
      }
      catch (const std::exception& e)
      {
        ok = Check(false, label + ": write threw: " + e.what()) && ok;
      }
    }
    try
    {
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": Close threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  auto expect = [&](double base) {
    return [=](const fides::OutputBuilder& ir) {
      return CheckTriangles(ir, base, label, /*density=*/true);
    };
  };
  ok = CheckFile(filename, "unstructured_single", { expect(100.0), expect(200.0) }, label) && ok;
  if (Rank == 0 && ok)
  {
    std::cout << "TestPartitionArrays (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A polydata partition of 3 points whose polys are \c cells cells without
/// vertices (and so without connectivity), or one triangle with an int32
/// connectivity when \c cells is 0.
fides::PartitionInfo Polys(size_t cells)
{
  fides::PartitionInfo p = Triangle(0.0, fides::CellShape::Triangle);
  p.Cells = fides::PartitionInfo::CellType::PolyData;
  p.SingleTypeConnectivity = fides::RawArray();
  p.VertsPerCell = 0;
  p.PolyDataPolysOffsets = fides::AllocateRawArray<int64_t>(cells > 0 ? cells + 1 : 2);
  int64_t* offsets = p.PolyDataPolysOffsets.GetWritePointer<int64_t>();
  for (size_t i = 0; i <= cells; ++i)
  {
    offsets[i] = 0;
  }
  if (cells == 0)
  {
    offsets[1] = 3;
    p.PolyDataPolysConnectivity = fides::AllocateRawArray<int32_t>(3);
    int32_t* conn = p.PolyDataPolysConnectivity.GetWritePointer<int32_t>();
    conn[0] = 0;
    conn[1] = 1;
    conn[2] = 2;
  }
  return p;
}

/// The element type of \c variable in \c filename, and its number of
/// blocks in each step. Rank 0 only.
std::string TypeAndBlocks(const std::string& filename, const std::string& variable)
{
  try
  {
    adios2::ADIOS adios;
    adios2::IO io = adios.DeclareIO("check-blocks");
    adios2::Engine engine = io.Open(filename, adios2::Mode::ReadRandomAccess);
    std::string out = io.VariableType(variable);
    auto count = [&](auto var) {
      for (size_t step = 0; var && step < engine.Steps(); ++step)
      {
        out += " " + std::to_string(engine.BlocksInfo(var, step).size());
      }
    };
    count(io.InquireVariable<int32_t>(variable));
    count(io.InquireVariable<int64_t>(variable));
    engine.Close();
    return out;
  }
  catch (const std::exception& e)
  {
    return e.what();
  }
}

/// Rule 7: a polydata connectivity has the element type of the lowest rank
/// with such an array in the first step. A rank whose cells of that kind
/// have no vertices has no such array, and takes no part in it, though it
/// is the lowest rank with cells of the kind: here the first partition
/// (the lowest rank) has two polys without vertices, the last (the last
/// rank) a triangle with an int32 connectivity, and the ranks in between
/// have no data; the two swap in the second step. When no rank has a
/// connectivity in the first step it is int64, and an int32 one is refused
/// later. BP5 only: a partition with cells but no connectivity puts an
/// empty block, which BP4 cannot read back.
bool TestPolyDataConnectivityType()
{
  const std::string label = "polydata connectivity type";
  const std::string filename = "test-write-step-error-polys.bp";
  const std::string later = "test-write-step-error-polys-later.bp";
  RemoveBP(filename);
  RemoveBP(later);
  auto partitions = [](bool swap) {
    std::vector<fides::PartitionInfo> out;
    const bool lowest = Rank == 0;
    const bool last = Rank == Size - 1;
    if (swap ? last : lowest)
    {
      out.push_back(Polys(2));
    }
    if (swap ? lowest : last)
    {
      out.insert(swap ? out.begin() : out.end(), Polys(0));
    }
    return out;
  };
  bool ok = true;
  try
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, "BP5");
#else
    fides::FidesWriter writer(filename, "BP5");
#endif
    for (const bool swap : { false, true })
    {
      writer.BeginStep();
      writer.Write(partitions(swap));
      writer.EndStep();
    }
    writer.Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what()) && ok;
  }
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(later, MPI_COMM_WORLD, "BP5");
#else
    fides::FidesWriter writer(later, "BP5");
#endif
    try
    {
      writer.BeginStep();
      writer.Write({ Polys(2) });
      writer.EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    writer.BeginStep();
    ok = cgir::Throws([&]() { writer.Write({ OddOneOut() ? Polys(0) : Polys(2) }); },
                      "int64_t in the first step written",
                      label + ": int32 connectivity in a later step") &&
      ok;
    try
    {
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": Close threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  Barrier();
  if (Rank == 0)
  {
    const std::string got = TypeAndBlocks(filename, "polys_connectivity");
    ok = Check(got == "int32_t 2 2", label + ": polys_connectivity is '" + got + "'") && ok;
    const std::string offsets = TypeAndBlocks(filename, "polys_offsets");
    ok = Check(offsets == "int64_t 2 2", label + ": polys_offsets is '" + offsets + "'") && ok;
    std::string model;
    ok = Check(StepsInFile(later, model) == 1, label + ": the refused step is in the file") && ok;
  }
  auto expect = [&](bool swap) {
    return [=](const fides::OutputBuilder& ir) {
      const conduit::Node* item = ItemAt(ir, 0);
      if (!Check(item && irtest::NumberOfPartitions(*item) == 2, label + ": expected 2 partitions"))
      {
        return false;
      }
      // The triangle is in the last partition, and in the first once
      // swapped. (The reader gives a kind without connectivity no cells, so
      // the polys without vertices do not come back.)
      bool result = true;
      for (conduit::index_t p = 0; p < 2; ++p)
      {
        const bool triangle = (p == 1) != swap;
        const conduit::Node& part = (*item)["partitions"][p];
        const bool poly =
          part.has_path("cell_set/type") && part["cell_set/type"].as_string() == "polydata";
        const auto cells = irtest::Cells(ir, part);
        result = Check(poly && irtest::NumberOfPoints(ir, part) == 3 &&
                         (!triangle || (cells.size() == 1 && cells[0].Ids.size() == 3)),
                       label + ": partition " + std::to_string(p) + " mismatch") &&
          result;
      }
      return result;
    };
  };
  ok = CheckFile(filename, "polydata", { expect(false), expect(true) }, label) && ok;
  RemoveBP(later);
  if (Rank == 0 && ok)
  {
    std::cout << "TestPolyDataConnectivityType passed" << std::endl;
  }
  return ok;
}

/// The ranks must agree on whether a step has a time: every rank writes it
/// and the checks depend on it. With BP4, a step without data is refused
/// unless it has a time, and the ranks that had set one used to go on while
/// the others threw, and then waited for them forever.
bool TestTimeOnSomeRanks(const std::string& engine)
{
  if (Size == 1)
  {
    return true;
  }
  const std::string label = "time on some ranks (" + engine + ")";
  const std::string filename = "test-write-step-error-time-some-ranks-" + engine + ".bp";
  const std::string refused = "SetCurrentTime() was called on some MPI ranks only";
  RemoveBP(filename);
  bool ok = true;
  {
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    const auto triangle = fides::CellShape::Triangle;
    auto withTime = [&](double t) {
      writer.BeginStep();
      if (Rank == 0)
      {
        writer.SetCurrentTime(t);
      }
    };
    withTime(0.0);
    ok = cgir::Throws(
           [&]() { writer.Write({ Triangle(0.0, triangle) }); }, refused, label + ": first step") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    try
    {
      writer.BeginStep();
      writer.Write({ Triangle(100.0, triangle) });
      writer.EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    // A later step without data.
    withTime(1.0);
    ok = cgir::Throws([&]() { writer.Write(std::vector<fides::PartitionInfo>{}); },
                      refused,
                      label + ": step without data") &&
      ok;
    try
    {
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": Close threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestTimeOnSomeRanks (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// The ranks must give the same names to SetStaticCellAttributes: every
/// rank writes the schema, which marks the static attributes, and checks
/// with its own names that its partitions stay (rule 8). The ranks used to
/// write different schemas, and which one the file kept depended on the
/// engine.
bool TestStaticOnSomeRanks(const std::string& engine)
{
  if (Size == 1)
  {
    return true;
  }
  const std::string label = "static attributes on some ranks (" + engine + ")";
  const std::string filename = "test-write-step-error-static-some-ranks-" + engine + ".bp";
  const std::string refused = "SetStaticCellAttributes() was given different attribute names";
  bool ok = true;
  // The last rank gives no names, then other names.
  for (const std::set<std::string>& odd : { std::set<std::string>{}, { "shape", "other" } })
  {
    RemoveBP(filename);
#if FIDES_USE_MPI
    fides::FidesWriter writer(filename, MPI_COMM_WORLD, engine);
#else
    fides::FidesWriter writer(filename, engine);
#endif
    writer.SetStaticCellAttributes(OddOneOut() ? odd : std::set<std::string>{ "shape" });
    writer.BeginStep();
    ok = cgir::Throws(
           [&]() { writer.Write(std::vector<fides::CellGridPartitionInfo>{ OneTet(false) }); },
           refused + " on MPI rank 0 and rank " + std::to_string(Size - 1),
           label + ": first step") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    try
    {
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": Close threw: " + e.what()) && ok;
    }
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestStaticOnSomeRanks (" << engine << ") passed" << std::endl;
  }
  return ok;
}

/// A tetrahedron with composite (SOA) coordinates, which DataSetWriter
/// cannot translate (ItemsFromIR throws).
Part CompositeTet()
{
  return [](fides::OutputBuilder& b, conduit::Node& item) {
    conduit::Node& part = b.AddPartition(item);
    part["coordinate_system/type"] = "composite";
    b.BindBuffer(part["coordinate_system"],
                 "x_values",
                 fides_test::WrapVec(std::vector<double>{ 0, 1, 0, 0 }));
    b.BindBuffer(part["coordinate_system"],
                 "y_values",
                 fides_test::WrapVec(std::vector<double>{ 0, 0, 1, 0 }));
    b.BindBuffer(part["coordinate_system"],
                 "z_values",
                 fides_test::WrapVec(std::vector<double>{ 0, 0, 0, 1 }));
    irtest::SetExplicitCells(
      b, part, { { static_cast<int>(fides::CellShape::Tetra), { 0, 1, 2, 3 } } });
  };
}

/// Every rank throws a message with \c expected; the ranks other than the
/// odd one out, which failed, throw it after "MPI rank <odd> failed: "
/// (rule 9).
bool ThrowsFromOddOneOut(const std::function<void()>& fn,
                         const std::string& expected,
                         const std::string& label)
{
  std::string error;
  try
  {
    fn();
  }
  catch (const std::exception& e)
  {
    error = e.what();
  }
  bool ok = Check(error.find(expected) != std::string::npos,
                  label + ": expected an error mentioning '" + expected + "', got '" + error + "'");
  if (Size > 1 && !OddOneOut())
  {
    const std::string prefix = "MPI rank " + std::to_string(Size - 1) + " failed: ";
    ok = Check(error.rfind(prefix, 0) == 0,
               label + ": expected the error to start with '" + prefix + "': " + error) &&
      ok;
  }
  return AllRanks(ok);
}

/// DataSetWriter's front end can fail on one rank only: the IR of that rank
/// cannot be translated into the writer's partitions (ItemsFromIR), or its
/// assembly cannot (AssemblyFromIR), or the producer of its IR failed and
/// says so with FailWrite while the other ranks call Write. Every rank must
/// then throw with the message of the rank that failed, and nothing may be
/// left in the file, in the first step (which must not fix the schema) and
/// later; the writer stays usable, and the steps written read back. In
/// parallel only the last rank fails; serially the only rank does.
bool TestFrontEndFailures(const std::string& engine)
{
  bool ok = true;
  const std::string composite = "composite (SOA) coordinates are not supported by the writer yet";
  const std::string producer = "the producer of this rank's IR failed";

  // A data set: FailWrite in the first step, an untranslatable partition
  // in a later one.
  {
    const std::string label = "front end, data set (" + engine + ")";
    const std::string filename = "test-write-step-error-front-end-" + engine + ".bp";
    RemoveBP(filename);
    auto writer = MakeWriter(filename, engine);
    auto writeOrFail = [&](double base) {
      if (OddOneOut())
      {
        writer->FailWrite(producer);
      }
      WriteParts(*writer, { Image(base) });
    };
    writer->BeginStep();
    ok = ThrowsFromOddOneOut([&]() { writeOrFail(0.0); }, producer, label + ": FailWrite") && ok;
    ok = Check(!writer->IsStepOpen(), label + ": the FailWrite step is still open") && ok;
    try
    {
      // The first step written: tets, which a step fixed by the refused
      // images would not take.
      writer->BeginStep();
      WriteParts(*writer, { Tet(100.0, false) });
      writer->EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    writer->BeginStep();
    ok = ThrowsFromOddOneOut(
           [&]() { WriteParts(*writer, { OddOneOut() ? CompositeTet() : Tet(200.0, false) }); },
           composite,
           label + ": ItemsFromIR") &&
      ok;
    ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
    writer->BeginStep();
    ok =
      ThrowsFromOddOneOut([&]() { writeOrFail(250.0); }, producer, label + ": later FailWrite") &&
      ok;
    try
    {
      writer->BeginStep();
      WriteParts(*writer, { Tet(300.0, false) });
      writer->EndStep();
      writer->Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    auto expect = [&](double base) {
      return [=](const fides::OutputBuilder& ir) {
        return CheckTets(ir, ItemAt(ir, 0), base, label + " tets");
      };
    };
    ok = CheckFile(filename, "unstructured", { expect(100.0), expect(300.0) }, label) && ok;
  }

  // A collection with an assembly: an untranslatable partition in the first
  // step, then an assembly that cannot be translated, and FailWrite.
  {
    const std::string label = "front end, collection (" + engine + ")";
    const std::string filename = "test-write-step-error-front-end-pdc-" + engine + ".bp";
    RemoveBP(filename);
    // Items "image" and "tets", with an assembly listing both; the odd one
    // out gets \c tets for its "tets" item, and an assembly whose name is
    // not a string when \c badAssembly.
    auto write = [](fides::io::DataSetWriter& w, double base, const Part& tets, bool badAssembly) {
      fides::OutputBuilder b;
      AddItem(b, "image", { Image(base) });
      AddItem(b, "tets", { OddOneOut() ? tets : Tet(base, false) });
      conduit::Node assembly;
      if (badAssembly && OddOneOut())
      {
        assembly["name"] = static_cast<conduit::int32>(7);
      }
      else
      {
        assembly["name"] = "top";
      }
      conduit::Node& child = assembly["children"].append();
      child["name"] = "both";
      child["datasets"].append() = "image";
      child["datasets"].append() = "tets";
      b.SetAssembly(assembly);
      w.Write(b);
    };
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = ThrowsFromOddOneOut([&]() { write(*writer, 0.0, CompositeTet(), false); },
                             composite,
                             label + ": ItemsFromIR in the first step") &&
      ok;
    ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
    try
    {
      writer->BeginStep();
      write(*writer, 100.0, Tet(100.0, false), false);
      writer->EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    // The odd one out's error is Conduit's: the assembly's name is not a
    // string.
    const std::string assemblyError = "DataType int32 at path assembly/name";
    writer->BeginStep();
    ok = ThrowsFromOddOneOut([&]() { write(*writer, 200.0, Tet(200.0, false), true); },
                             assemblyError,
                             label + ": AssemblyFromIR") &&
      ok;
    ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
    writer->BeginStep();
    ok = ThrowsFromOddOneOut(
           [&]() {
             if (OddOneOut())
             {
               writer->FailWrite(producer);
             }
             write(*writer, 250.0, Tet(250.0, false), false);
           },
           producer,
           label + ": FailWrite") &&
      ok;
    ok = Check(!writer->IsStepOpen(), label + ": the FailWrite step is still open") && ok;
    try
    {
      writer->BeginStep();
      write(*writer, 300.0, Tet(300.0, false), false);
      writer->EndStep();
      writer->Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw: " + e.what()) && ok;
    }
    auto expect = [&](double base) {
      return [=](const fides::OutputBuilder& ir) {
        if (!Check(irtest::Items(ir).number_of_children() == 2, label + ": expected 2 items"))
        {
          return false;
        }
        bool result = CheckImages(ir, ItemAt(ir, 0), base, label + " 'image'");
        result = CheckTets(ir, ItemAt(ir, 1), base, label + " 'tets'") && result;
        const conduit::Node& root = ir.GetOutputNode();
        result =
          Check(root.has_path("assembly/name") && root["assembly/name"].as_string() == "top" &&
                  root.has_path("assembly/children") &&
                  root["assembly/children"].number_of_children() == 1 &&
                  root["assembly/children"][0]["datasets"].number_of_children() == 2,
                label + ": assembly mismatch") &&
          result;
        return result;
      };
    };
    ok = CheckFile(filename, "collection", { expect(100.0), expect(300.0) }, label) && ok;
  }
  ok = AllRanks(ok);
  if (Rank == 0 && ok)
  {
    std::cout << "TestFrontEndFailures (" << engine << ") passed" << std::endl;
  }
  return ok;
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

  bool ok = true;
  for (const std::string engine : { "BP4", "BP5" })
  {
    ok = TestDataSet(engine) && ok;
    ok = TestCellGrid(engine) && ok;
    ok = TestCollection(engine) && ok;
    ok = TestOnlyRefused(engine) && ok;
    ok = TestFirstStepFailed(engine) && ok;
    ok = TestNoWriteStep(engine) && ok;
    ok = TestTimeOfDroppedStep(engine) && ok;
    ok = TestSchemaBodyFails(engine) && ok;
    ok = TestCellShape(engine) && ok;
    ok = TestTimeOnSomeRanks(engine) && ok;
    ok = TestStaticOnSomeRanks(engine) && ok;
    ok = TestOneWritePerStep(engine) && ok;
    ok = TestPartitionArrays(engine) && ok;
    ok = TestFrontEndFailures(engine) && ok;
  }
  ok = TestPolyDataConnectivityType() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
