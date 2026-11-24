//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// The writer's step rules (see FidesWriter.h): which steps without data a
// target may have, which steps are refused, and what reads back. Each
// scenario writes a few steps through FidesDataSetWriter, with a pattern per
// MPI rank and step saying what the rank has, and reads the file back on
// rank 0, by streaming and by random access (STEP_SELECTION).
//
// Run on 1 rank, the writer is created without a communicator, as in a
// build without MPI, where this test runs too. Run on 3 ranks, it uses
// MPI_COMM_WORLD, and the scenarios with per-rank patterns run too.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesWriter.h>
#include <fides/vtk/FidesDataSetWriterVTK.h>

#include <vtkCellGrid.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataAssembly.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkLogger.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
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
  int all = 0;
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return all == 1;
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

/// Rank 0's \c ok, on every rank.
bool FromRank0(bool ok)
{
#if FIDES_USE_MPI
  int value = ok ? 1 : 0;
  MPI_Bcast(&value, 1, MPI_INT, 0, MPI_COMM_WORLD);
  return value == 1;
#else
  return ok;
#endif
}

/// One target (the partitioned dataset of Write, or a collection item).
/// \c Kind is "img" (vtkImageData), "ug" (vtkUnstructuredGrid) or "cg"
/// (vtkCellGrid), or "ugt" (a vtkUnstructuredGrid whose field is named
/// "temp" instead of "density"). \c Patterns has one string per rank (the last one is
/// reused for higher ranks) and one character per step: 'S' data, 'E' no
/// partitions, 'Z' a partition without data (a zero-cell cell grid, or a
/// data set without points), 'I' an image where the kind says otherwise.
struct Target
{
  std::string Name;
  std::string Kind;
  std::vector<std::string> Patterns;

  char At(int rank, size_t step) const
  {
    const auto& p =
      this->Patterns[std::min<size_t>(static_cast<size_t>(rank), this->Patterns.size() - 1)];
    return p[step];
  }
};

struct Scenario
{
  std::string Label;
  std::string Engine = "BP5";
  bool Collection = false;
  std::vector<Target> Targets;
  size_t Steps = 3;
  /// Per step, the order of the collection items written (indices into
  /// Targets), when it is not the default order; empty for the default.
  std::vector<std::vector<size_t>> ItemOrder;
  /// Per step, the message a refused step must throw on every rank (empty
  /// for a step that must be written).
  std::vector<std::string> Refused;
  bool WithTime = false;
  std::vector<std::string> StaticAttributes;
  /// The cell grids keep the same number of cells in every step (needed
  /// with static attributes).
  bool ConstantCells = false;
  /// Run only on more than one rank.
  bool MPIOnly = false;
};

double Marker(size_t step, int rank)
{
  return 100.0 * static_cast<double>(step) + 10.0 * rank + 1.0;
}

int Cells(const Scenario& s, size_t step, int rank)
{
  return s.ConstantCells ? 2 + rank : 1 + static_cast<int>(step) + 3 * rank;
}

void AddDensity(vtkDataSet* ds, double v, const char* name = "density")
{
  vtkNew<vtkDoubleArray> a;
  a->SetName(name);
  a->SetNumberOfTuples(ds->GetNumberOfPoints());
  a->FillValue(v);
  ds->GetPointData()->AddArray(a);
}

vtkSmartPointer<vtkPartitionedDataSet> Build(const Scenario& s, const Target& t, size_t step)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  const char c = t.At(Rank, step);
  if (c == 'E')
  {
    return pds;
  }
  if (t.Kind == "cg" && c != 'I')
  {
    cgtest::CellGridOptions o;
    o.CellsPerType = c == 'Z' ? 0 : Cells(s, step, Rank);
    pds->SetPartition(0, cgtest::BuildCellGrid(o));
    return pds;
  }
  if (c == 'Z')
  {
    pds->SetPartition(0, vtkSmartPointer<vtkUnstructuredGrid>::New());
    return pds;
  }
  const char* field = t.Kind == "ugt" ? "temp" : "density";
  if (t.Kind == "img" || c == 'I')
  {
    vtkNew<vtkImageData> img;
    img->SetDimensions(2, 2, 2);
    AddDensity(img, Marker(step, Rank), field);
    pds->SetPartition(0, img);
    return pds;
  }
  vtkNew<vtkPoints> pts;
  pts->SetDataTypeToDouble();
  pts->InsertNextPoint(0, 0, 0);
  pts->InsertNextPoint(1, 0, 0);
  pts->InsertNextPoint(0, 1, 0);
  pts->InsertNextPoint(0, 0, 1);
  vtkNew<vtkUnstructuredGrid> ug;
  ug->SetPoints(pts);
  vtkIdType ids[4] = { 0, 1, 2, 3 };
  ug->InsertNextCell(VTK_TETRA, 4, ids);
  AddDensity(ug, Marker(step, Rank), field);
  pds->SetPartition(0, ug);
  return pds;
}

/// A FidesWriter on MPI_COMM_WORLD, or without a communicator on one rank.
std::unique_ptr<fides::FidesWriter> MakeFidesWriter(const std::string& filename,
                                                    const std::string& engine = "BP5")
{
#if FIDES_USE_MPI
  if (Size > 1)
  {
    return std::unique_ptr<fides::FidesWriter>(
      new fides::FidesWriter(filename, MPI_COMM_WORLD, engine));
  }
#endif
  return std::unique_ptr<fides::FidesWriter>(new fides::FidesWriter(filename, engine));
}

std::string Join(std::vector<std::string> m)
{
  std::sort(m.begin(), m.end());
  std::string out;
  for (const auto& s : m)
  {
    out += (out.empty() ? "" : ",") + s;
  }
  return "[" + out + "]";
}

/// The partitions a target must read back with in \c step.
std::string Expected(const Scenario& s, const Target& t, size_t step)
{
  std::vector<std::string> m;
  for (int r = 0; r < Size; ++r)
  {
    const char c = t.At(r, step);
    if (c == 'S' && t.Kind == "cg")
    {
      m.push_back("c" + std::to_string(Cells(s, step, r)));
    }
    else if (c == 'S' || c == 'I')
    {
      std::ostringstream os;
      os << "d" << Marker(step, r);
      m.push_back(os.str());
    }
  }
  return Join(m);
}

std::string Describe(vtkPartitionedDataSet* pds)
{
  std::vector<std::string> m;
  for (unsigned int i = 0; pds && i < pds->GetNumberOfPartitions(); ++i)
  {
    auto* obj = pds->GetPartitionAsDataObject(i);
    std::ostringstream os;
    if (auto* cg = vtkCellGrid::SafeDownCast(obj))
    {
      os << "c" << cg->GetNumberOfCells();
    }
    else if (auto* ds = vtkDataSet::SafeDownCast(obj))
    {
      auto* a = ds->GetPointData()->GetArray("density");
      if (!a)
      {
        a = ds->GetPointData()->GetArray("temp");
      }
      if (a && a->GetNumberOfTuples() > 0)
      {
        os << "d" << a->GetComponent(0, 0);
      }
      else
      {
        os << "d?";
      }
    }
    else
    {
      os << "null";
    }
    m.push_back(os.str());
  }
  return Join(m);
}

std::vector<size_t> ItemOrder(const Scenario& s, size_t step)
{
  if (step < s.ItemOrder.size() && !s.ItemOrder[step].empty())
  {
    return s.ItemOrder[step];
  }
  std::vector<size_t> order(s.Targets.size());
  for (size_t i = 0; i < order.size(); ++i)
  {
    order[i] = i;
  }
  return order;
}

std::string RefusedAt(const Scenario& s, size_t step)
{
  return step < s.Refused.size() ? s.Refused[step] : std::string();
}

std::string FileName(const Scenario& s)
{
  std::string name = "test-write-step-rules-" + std::to_string(Size) + "-" + s.Label + ".bp";
  std::replace(name.begin(), name.end(), ' ', '-');
  return name;
}

/// Write the scenario's steps. A refused step must throw on every rank with
/// its message, and end the step; the writer then goes on with the next
/// step (without calling EndStep, like vtkFidesWriter), and the refused
/// step must leave nothing in the file.
bool WriteScenario(const Scenario& s)
{
  const std::string filename = FileName(s);
  if (Rank == 0)
  {
    cgtest::RemoveBP(filename);
  }
  Barrier();

  std::unique_ptr<fides::io::FidesDataSetWriter> writer;
#if FIDES_USE_MPI
  if (Size > 1)
  {
    writer.reset(new fides::io::FidesDataSetWriter(filename, MPI_COMM_WORLD, s.Engine));
  }
#endif
  if (!writer)
  {
    writer.reset(new fides::io::FidesDataSetWriter(filename, s.Engine));
  }
  writer->SetStaticCellAttributes(s.StaticAttributes);

  bool ok = true;
  for (size_t step = 0; step < s.Steps; ++step)
  {
    const std::string where = s.Label + ": step " + std::to_string(step);
    const std::string refused = RefusedAt(s, step);
    std::string error;
    try
    {
      writer->BeginStep();
      if (s.WithTime)
      {
        writer->SetCurrentTime(static_cast<double>(step));
      }
      if (s.Collection)
      {
        auto coll = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
        const auto order = ItemOrder(s, step);
        for (unsigned int i = 0; i < order.size(); ++i)
        {
          const Target& t = s.Targets[order[i]];
          coll->SetPartitionedDataSet(i, Build(s, t, step));
          coll->GetMetaData(i)->Set(vtkCompositeDataSet::NAME(), t.Name.c_str());
        }
        writer->WriteCollection(fides::VTKPDC(coll));
      }
      else
      {
        writer->Write(fides::VTKCollection(Build(s, s.Targets[0], step)));
      }
      writer->EndStep();
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    if (refused.empty())
    {
      ok = Check(error.empty(), where + ": write threw: " + error) && ok;
    }
    else
    {
      ok = Check(!error.empty(), where + ": expected the write to be refused") && ok;
      ok = Check(error.empty() || error.find(refused) != std::string::npos,
                 where + ": error does not mention '" + refused + "': " + error) &&
        ok;
      ok = Check(!writer->IsStepOpen(), where + ": the refused step is still open") && ok;
    }
  }
  try
  {
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, s.Label + ": Close threw: " + e.what()) && ok;
  }
  writer.reset();
  Barrier();
  return ok;
}

/// Compare what \c container holds with what the targets must read back
/// with in the scenario's step \c step.
bool CheckStep(const Scenario& s,
               size_t step,
               fides::DataContainer& container,
               const std::string& where)
{
  bool ok = true;
  for (const auto& t : s.Targets)
  {
    vtkPartitionedDataSet* pds = nullptr;
    bool inSchema = true;
    if (s.Collection)
    {
      auto coll = fides::GetAsVTKPDC(container);
      inSchema = false;
      for (unsigned int i = 0; coll && i < coll->GetNumberOfPartitionedDataSets(); ++i)
      {
        const char* n = coll->GetMetaData(i)->Get(vtkCompositeDataSet::NAME());
        if (n && t.Name == n)
        {
          pds = coll->GetPartitionedDataSet(i);
          inSchema = true;
        }
      }
    }
    else
    {
      pds = fides::GetAsVTKPDS(container);
    }
    const std::string label = where + (t.Name.empty() ? "" : " item '" + t.Name + "'");
    const std::string expected = Expected(s, t, step);
    if (!inSchema)
    {
      // An item without data in the first step is left out of the schema
      // (rule 2), and must stay empty.
      ok = Check(expected == "[]", label + ": item missing, expected " + expected) && ok;
      continue;
    }
    const std::string got = Describe(pds);
    ok = Check(got == expected, label + ": expected " + expected + ", got " + got) && ok;
  }
  return ok;
}

/// Read the file back on rank 0: it must have exactly the steps written,
/// by streaming and by random access.
bool ReadScenario(const Scenario& s)
{
  bool ok = true;
  if (Rank == 0)
  {
    const std::string filename = FileName(s);
    std::vector<size_t> written;
    for (size_t step = 0; step < s.Steps; ++step)
    {
      if (RefusedAt(s, step).empty())
      {
        written.push_back(step);
      }
    }
    bool good = true;
    try
    {
      fides::io::DataSetReader reader(
        filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
      fides::metadata::MetaData selections;
      for (size_t i = 0; i <= written.size(); ++i)
      {
        const auto status = reader.PrepareNextStep(cgtest::Paths(filename));
        if (i == written.size())
        {
          good = Check(status == fides::StepStatus::EndOfStream,
                       s.Label + ": stream: more steps than the " + std::to_string(written.size()) +
                         " written") &&
            good;
          break;
        }
        if (!Check(status == fides::StepStatus::OK,
                   s.Label + ": stream: step " + std::to_string(i) + " missing"))
        {
          good = false;
          break;
        }
        auto c = reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
        good = CheckStep(s, written[i], *c, s.Label + ": stream step " + std::to_string(i)) && good;
      }
    }
    catch (const std::exception& e)
    {
      good = Check(false, s.Label + ": stream: threw " + e.what());
    }
    try
    {
      fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
      auto md = reader.ReadMetaData(cgtest::Paths(filename));
      const size_t n = md.Has(fides::keys::NUMBER_OF_STEPS())
        ? md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems
        : 0;
      good = Check(n == written.size(),
                   s.Label + ": random: " + std::to_string(n) + " steps, expected " +
                     std::to_string(written.size())) &&
        good;
      for (size_t i = 0; i < written.size() && i < n; ++i)
      {
        fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
        auto m = r.ReadMetaData(cgtest::Paths(filename));
        m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(i));
        auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
        good = CheckStep(s, written[i], *c, s.Label + ": random step " + std::to_string(i)) && good;
      }
    }
    catch (const std::exception& e)
    {
      good = Check(false, s.Label + ": random: threw " + e.what());
    }
    ok = good;
  }
  return FromRank0(ok);
}

bool Run(const Scenario& s)
{
  if (s.MPIOnly && Size == 1)
  {
    return true;
  }
  bool ok = AllRanks(WriteScenario(s));
  ok = ReadScenario(s) && ok;
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << s.Label << std::endl;
  }
  return ok;
}

Scenario Single(const std::string& label,
                const std::string& kind,
                const std::vector<std::string>& patterns,
                const std::vector<std::string>& refused = {})
{
  Scenario s;
  s.Label = label;
  s.Targets = { { "", kind, patterns } };
  s.Steps = patterns[0].size();
  s.Refused = refused;
  s.MPIOnly = patterns.size() > 1;
  return s;
}

Scenario Collection(const std::string& label,
                    const std::vector<Target>& items,
                    const std::vector<std::string>& refused = {})
{
  Scenario s;
  s.Label = label;
  s.Collection = true;
  s.Targets = items;
  s.Steps = items[0].Patterns[0].size();
  s.Refused = refused;
  for (const auto& t : items)
  {
    s.MPIOnly = s.MPIOnly || t.Patterns.size() > 1;
  }
  return s;
}

const std::string FirstStepEmpty = "in the first step written";
const std::string NoVariable = "engine cannot read such a step back";

bool TestSingle()
{
  bool ok = true;
  for (const std::string kind : { "img", "ug", "cg" })
  {
    // Rule 1: a target may be empty in any step after the first.
    ok = Run(Single(kind + " empty middle step", kind, { "SES" })) && ok;
    ok = Run(Single(kind + " empty last step", kind, { "SSE" })) && ok;
    // Rule 4: the first step must have data. The refused step leaves
    // nothing, and the next step becomes the file's first.
    ok = Run(Single(kind + " empty first step", kind, { "ESS" }, { FirstStepEmpty })) && ok;
    // Individual ranks may always be empty, rank 0 included.
    ok = Run(Single(kind + " one rank always empty", kind, { "SSS", "EEE", "SSS" })) && ok;
    ok = Run(Single(kind + " rank 0 always empty", kind, { "EEE", "SSS" })) && ok;
    ok = Run(Single(kind + " all ranks empty in a step", kind, { "SES", "SES", "SES" })) && ok;
    // Rule 3: a partition without data (no points, or no cells) is
    // dropped, so a step with only such partitions has no data.
    ok = Run(Single(kind + " partitions without data", kind, { "SZS" })) && ok;
    ok = Run(Single(kind + " first step without data", kind, { "ZSS" }, { FirstStepEmpty })) && ok;
  }
  // Rule 7: the coordinate and cell types are fixed by the first step.
  ok =
    Run(Single("data set type change", "ug", { "SIS" }, { "", "cannot change between steps" })) &&
    ok;
  // Rule 5: the file's kind is fixed by the first step; an all-empty step
  // of a cell-grid file still takes the cell-grid path.
  ok = Run(Single("cell grid then data set", "cg", { "SIS" }, { "", "cannot mix" })) && ok;
  return ok;
}

bool TestCellGridStatic()
{
  bool ok = true;
  const std::string staticRefused = "partitions cannot change or disappear between steps";
  // Rule 8: a cell grid with static attributes keeps its partition count,
  // so it cannot be empty in a later step, whether all its attributes are
  // static or only some.
  {
    auto s = Single("cg all static empty step", "cg", { "SES" }, { "", staticRefused });
    s.StaticAttributes = { "shape", "scalar0" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  {
    auto s = Single("cg static shape empty step", "cg", { "SES" }, { "", staticRefused });
    s.StaticAttributes = { "shape" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  // Nor can a rank's partitions disappear.
  {
    auto s =
      Single("cg static shape rank empty", "cg", { "SSS", "SES", "SSS" }, { "", staticRefused });
    s.StaticAttributes = { "shape" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  // Partitions that stay put are fine.
  {
    auto s = Single("cg static shape", "cg", { "SSS" });
    s.StaticAttributes = { "shape" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  return ok;
}

bool TestCollections()
{
  bool ok = true;
  for (const std::string kind : { "img", "ug" })
  {
    ok = Run(Collection(kind + " item empty middle step",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "SES" } } })) &&
      ok;
    ok = Run(Collection(kind + " item empty last step",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "SSE" } } })) &&
      ok;
    // Rule 2: an item without data in the first step is left out of the
    // schema, and refused when it gets data later.
    ok = Run(Collection(kind + " item appearing after the first step",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "EES" } } },
                        { "", "", "had none in the first step written" })) &&
      ok;
    ok = Run(Collection(kind + " item one rank always empty",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "SSS", "EEE", "SSS" } } })) &&
      ok;
    ok = Run(Collection(kind + " item rank 0 always empty",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "EEE", "SSS" } } })) &&
      ok;
    ok = Run(Collection(kind + " item all ranks empty in a step",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "SES", "SES", "SES" } } })) &&
      ok;
    ok = Run(Collection(kind + " item partitions without data",
                        { { "a", "img", { "SSS" } }, { "b", kind, { "SZS" } } })) &&
      ok;
  }
  // Items with different fields keep them in every step.
  ok = Run(Collection(
         "items with different fields",
         { { "a", "img", { "SSS" } }, { "b", "ugt", { "SSS" } }, { "c", "img", { "SSS" } } })) &&
    ok;
  // Every item empty in a later step.
  ok = Run(Collection("all items empty in a step",
                      { { "a", "img", { "SES" } }, { "b", "ug", { "SES" } } })) &&
    ok;
  // Rule 4: some item must have data in the first step.
  ok = Run(Collection("no item with data in the first step",
                      { { "a", "img", { "ESS" } }, { "b", "ug", { "ESS" } } },
                      { "The collection (no item) has no data" })) &&
    ok;
  // Rule 6: item names and order are fixed by the first step.
  {
    auto s = Collection("item order change",
                        { { "a", "img", { "SSS" } }, { "b", "ug", { "SSS" } } },
                        { "", "cannot change between steps" });
    s.ItemOrder = { {}, { 1, 0 } };
    ok = Run(s) && ok;
  }
  {
    auto s = Collection("item missing",
                        { { "a", "img", { "SSS" } }, { "b", "ug", { "SSS" } } },
                        { "", "cannot change between steps" });
    s.ItemOrder = { {}, { 0 } };
    ok = Run(s) && ok;
  }
  // Rule 7, per item.
  ok = Run(Collection("item type change",
                      { { "a", "img", { "SSS" } }, { "b", "ug", { "SIS" } } },
                      { "", "Collection item 'b' has 'uniform' partitions" })) &&
    ok;
  return ok;
}

/// A cell grid whose scalar array is the variable "time" (an array "time"
/// without a group), written through FidesWriter: the variable "time" holds
/// the step's time, so a step with a time is refused before anything is
/// written (rule 9), in the first step and after a first step without a
/// time; the steps without a time read back. Written again with the array
/// in a group (the variable "g/time"), the refused first step is written
/// with a time, and so are the later steps; the values and the times read
/// back.
bool TestCellGridArrayNamedTime(const std::string& engine)
{
  const std::string label = engine + " cell-grid array named time";
  const std::string refused = "has an array named 'time'";
  auto filename = [&](const std::string& which) {
    return "test-write-step-rules-" + std::to_string(Size) + "-cg-time-" + which + "-" + engine +
      ".bp";
  };
  auto options = [](size_t step, int rank) {
    cgtest::CellGridOptions o;
    o.Offset = 10.0 * static_cast<double>(step) + 1000.0 * rank;
    return o;
  };
  // The grids own the arrays the partitions point to.
  std::vector<vtkSmartPointer<vtkPartitionedDataSet>> grids;
  auto partitions = [&](size_t step, const std::string& group) {
    grids.push_back(cgtest::MakePDS({ cgtest::BuildCellGrid(options(step, Rank)) }));
    auto cellGrids = fides::ExtractVTKPartitions(grids.back(), {}).CellGrids;
    for (auto& p : cellGrids)
    {
      for (auto& attr : p.Attributes)
      {
        if (attr.Name != "scalar0")
        {
          continue;
        }
        for (auto& perType : attr.PerCellType)
        {
          perType.Roles["values"].Group = group;
          perType.Roles["values"].ArrayName = "time";
        }
      }
    }
    return cellGrids;
  };
  // Per step: the array's group, whether the step sets a time, and
  // whether the write must be refused.
  struct Case
  {
    std::string Which;
    std::vector<std::string> Groups;
    std::vector<bool> WithTime;
    std::vector<bool> Refused;
  };
  const std::vector<Case> cases{
    { "later", { "", "", "" }, { false, true, false }, { false, true, false } },
    { "first", { "", "g", "g", "g" }, { true, true, true, true }, { true, false, false, false } },
  };
  bool ok = true;
  for (const auto& c : cases)
  {
    const std::string where = label + " (" + c.Which + ")";
    const std::string name = filename(c.Which);
    if (Rank == 0)
    {
      cgtest::RemoveBP(name);
    }
    Barrier();
    std::vector<size_t> written;
    try
    {
      auto writer = MakeFidesWriter(name, engine);
      for (size_t step = 0; step < c.WithTime.size(); ++step)
      {
        writer->BeginStep();
        if (c.WithTime[step])
        {
          writer->SetCurrentTime(0.5 * static_cast<double>(step));
        }
        std::string error;
        try
        {
          writer->Write(partitions(step, c.Groups[step]));
          writer->EndStep();
        }
        catch (const std::exception& e)
        {
          error = e.what();
        }
        const std::string at = where + ": step " + std::to_string(step);
        if (c.Refused[step])
        {
          ok = Check(error.find(refused) != std::string::npos,
                     at + ": not refused as expected: " + error) &&
            ok;
          ok = Check(!writer->IsStepOpen(), at + ": the refused step is still open") && ok;
        }
        else
        {
          ok = Check(error.empty(), at + ": write threw: " + error) && ok;
          written.push_back(step);
        }
      }
      writer->Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, where + ": write threw: " + e.what());
    }
    Barrier();
    if (Rank == 0 && ok)
    {
      try
      {
        fides::io::DataSetReader reader(
          name, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
        fides::metadata::MetaData selections;
        for (size_t i = 0; i <= written.size(); ++i)
        {
          const auto status = reader.PrepareNextStep(cgtest::Paths(name));
          if (i == written.size())
          {
            ok = Check(status == fides::StepStatus::EndOfStream, where + ": more steps") && ok;
            break;
          }
          const size_t step = written[i];
          const std::string at = where + ": step " + std::to_string(step);
          if (!Check(status == fides::StepStatus::OK, at + ": missing"))
          {
            ok = false;
            break;
          }
          if (c.WithTime[step])
          {
            auto md = reader.ReadMetaData(cgtest::Paths(name));
            ok = Check(md.Has(fides::keys::TIME_VALUE()) &&
                         md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data ==
                           0.5 * static_cast<double>(step),
                       at + ": wrong or no time") &&
              ok;
          }
          auto container =
            reader.ReadDataSet(cgtest::Paths(name), selections, fides::DataSetType::VTK);
          auto pds = fides::GetAsVTKPDS(*container);
          if (!Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                     at + ": expected one partition per rank"))
          {
            ok = false;
            continue;
          }
          for (int r = 0; r < Size; ++r)
          {
            ok = cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(static_cast<unsigned int>(r)),
                                       options(step, r),
                                       at + " partition " + std::to_string(r)) &&
              ok;
          }
        }
      }
      catch (const std::exception& e)
      {
        ok = Check(false, where + ": read threw: " + e.what());
      }
    }
    ok = AllRanks(FromRank0(ok) && ok);
  }
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << label << std::endl;
  }
  return ok;
}

/// Through FidesWriter, which takes any list of fields: two point fields
/// with one name in a partition (in parallel on the last rank only) would be
/// written to one variable, so they are refused before anything is written
/// (rule 9), on every rank; the step written afterwards reads back alone.
bool TestFieldNameClash()
{
  const std::string label = "field name clash across partitions";
  const std::string filename = "test-write-step-rules-" + std::to_string(Size) + "-clash.bp";
  if (Rank == 0)
  {
    cgtest::RemoveBP(filename);
  }
  Barrier();
  auto image = [](fides::FieldAssociation association, double value) {
    fides::PartitionInfo p;
    p.Dims[0] = p.Dims[1] = p.Dims[2] = 2;
    fides::FieldInfo f;
    f.Name = "f";
    f.Association = association;
    const size_t n = association == fides::FieldAssociation::Points ? 8 : 1;
    f.Data = fides::AllocateRawArray<double>(n);
    std::fill_n(f.Data.GetWritePointer<double>(), n, value);
    p.Fields.push_back(f);
    return p;
  };
  const bool odd = Rank == Size - 1;
  const auto points = fides::FieldAssociation::Points;
  std::vector<std::pair<std::vector<fides::PartitionInfo>, std::string>> refused;
  {
    // Two point fields "f" in one partition.
    auto twice = image(points, 1.0);
    if (odd)
    {
      twice.Fields.push_back(twice.Fields.front());
    }
    refused.emplace_back(std::vector<fides::PartitionInfo>{ twice },
                         "has two point fields named 'f'");
  }
  bool ok = true;
  try
  {
    auto writer = MakeFidesWriter(filename);
    for (const auto& r : refused)
    {
      writer->BeginStep();
      try
      {
        writer->Write(r.first);
        ok = Check(false, label + ": not refused: " + r.second) && ok;
      }
      catch (const std::exception& e)
      {
        ok = Check(std::string(e.what()).find(r.second) != std::string::npos,
                   label + ": unexpected error: " + e.what()) &&
          ok;
      }
      ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
    }
    writer->BeginStep();
    writer->Write(std::vector<fides::PartitionInfo>{ image(points, 3.0) });
    writer->EndStep();
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what());
  }
  Barrier();
  if (Rank == 0 && ok)
  {
    try
    {
      fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
      auto md = reader.ReadMetaData(cgtest::Paths(filename));
      ok = Check(md.Has(fides::keys::NUMBER_OF_STEPS()) &&
                   md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems == 1,
                 label + ": expected one step") &&
        ok;
      auto c = cgtest::ReadVTK(filename);
      auto pds = fides::GetAsVTKPDS(*c);
      ok = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                 label + ": expected one partition per rank") &&
        ok;
      for (unsigned int i = 0; ok && i < pds->GetNumberOfPartitions(); ++i)
      {
        auto* ds = vtkDataSet::SafeDownCast(pds->GetPartition(i));
        auto* f = ds ? ds->GetPointData()->GetArray("f") : nullptr;
        ok = Check(f && f->GetNumberOfTuples() == 8 && f->GetComponent(7, 0) == 3.0,
                   label + ": partition " + std::to_string(i) + " has no point field 'f' of 3") &&
          ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  ok = AllRanks(FromRank0(ok) && ok);
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << label << std::endl;
  }
  return ok;
}

/// A collection item name must not be empty: it is refused before anything
/// is written (rule 9), so the same step can be written again with a fixed
/// input.
bool TestReservedNames()
{
  bool ok = true;
  const std::string itemName = "an item has an empty name";
  {
    auto s = Collection(
      "item name empty", { { "", "img", { "SE" } }, { "a", "img", { "ES" } } }, { itemName });
    s.ItemOrder = { { 0 }, { 1 } };
    ok = Run(s) && ok;
  }
  return ok;
}

/// Rule 1, engines: BP4 cannot read a step without any variable (ADIOS2
/// 2.13 crashes opening the file), so such a step is refused. A step in
/// which another variable is written (another item, or the time) reads
/// back fine.
bool TestBP4()
{
  bool ok = true;
  for (const std::string kind : { "img", "cg" })
  {
    auto s = Single("BP4 " + kind + " empty step", kind, { "SES" }, { "", NoVariable });
    s.Engine = "BP4";
    ok = Run(s) && ok;
    s = Single("BP4 " + kind + " empty step with time", kind, { "SES" });
    s.Engine = "BP4";
    s.WithTime = true;
    ok = Run(s) && ok;
  }
  {
    auto s =
      Collection("BP4 item empty step", { { "a", "img", { "SSS" } }, { "b", "ug", { "SES" } } });
    s.Engine = "BP4";
    ok = Run(s) && ok;
  }
  {
    auto s = Collection("BP4 all items empty step",
                        { { "a", "img", { "SES" } }, { "b", "ug", { "SES" } } },
                        { "", NoVariable });
    s.Engine = "BP4";
    ok = Run(s) && ok;
  }
  return ok;
}

/// Rule 3 at the FidesWriter level: partitions without points are dropped
/// before they are checked, so a partition with zero dimensions (which
/// would fail validation) is not an error.
bool TestDropPartitionsWithoutData()
{
  const std::string filename = "test-write-step-rules-" + std::to_string(Size) + "-drop.bp";
  if (Rank == 0)
  {
    cgtest::RemoveBP(filename);
  }
  Barrier();
  bool ok = true;
  try
  {
    std::unique_ptr<fides::FidesWriter> writer = MakeFidesWriter(filename);
    fides::PartitionInfo data;
    data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
    fides::PartitionInfo empty;
    writer->BeginStep();
    writer->Write(std::vector<fides::PartitionInfo>{ empty, data, empty });
    writer->EndStep();
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("drop partitions without data: write threw: ") + e.what());
  }
  Barrier();
  if (Rank == 0 && ok)
  {
    auto c = cgtest::ReadVTK(filename);
    auto pds = fides::GetAsVTKPDS(*c);
    ok = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
               "drop partitions without data: expected one partition per rank");
  }
  ok = AllRanks(ok);
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << "drop partitions without data" << std::endl;
  }
  return ok;
}

/// Rule 2 and the assembly: an assembly that references an item left out
/// of the schema loses that reference (the reader would refuse it), and
/// keeps its nodes, so the file reads back with the rest of the assembly.
bool TestAssemblyWithItemLeftOut()
{
  const std::string label = "assembly with an item left out";
  const std::string filename = "test-write-step-rules-" + std::to_string(Size) + "-assembly.bp";
  if (Rank == 0)
  {
    cgtest::RemoveBP(filename);
  }
  Barrier();
  bool ok = true;
  try
  {
    auto writer = MakeFidesWriter(filename);
    fides::PartitionInfo data;
    data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
    fides::AssemblyNode assembly;
    assembly.Name = "top";
    assembly.Children.resize(2);
    assembly.Children[0].Name = "both";
    assembly.Children[0].Datasets = { "a", "b" };
    assembly.Children[1].Name = "onlyB";
    assembly.Children[1].Datasets = { "b" };
    for (int step = 0; step < 2; ++step)
    {
      writer->BeginStep();
      writer->WriteCollection({ { "a", { data } }, { "b", {} } }, &assembly);
      writer->EndStep();
    }
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what());
  }
  Barrier();
  if (Rank == 0 && ok)
  {
    try
    {
      auto c = cgtest::ReadVTK(filename);
      auto coll = fides::GetAsVTKPDC(*c);
      auto* a = coll ? coll->GetDataAssembly() : nullptr;
      ok = Check(coll && coll->GetNumberOfPartitionedDataSets() == 1,
                 label + ": expected item 'a' alone") &&
        ok;
      ok = Check(a != nullptr, label + ": no assembly") && ok;
      if (a)
      {
        const int both = a->FindFirstNodeWithName("both");
        const int onlyB = a->FindFirstNodeWithName("onlyB");
        ok = Check(both >= 0 && onlyB >= 0, label + ": assembly nodes missing") && ok;
        if (both >= 0 && onlyB >= 0)
        {
          ok = Check(a->GetDataSetIndices(both, false) == std::vector<unsigned int>{ 0 },
                     label + ": node 'both' must hold item 'a' alone") &&
            ok;
          ok = Check(a->GetDataSetIndices(onlyB, false).empty(),
                     label + ": node 'onlyB' must be empty") &&
            ok;
        }
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  ok = AllRanks(FromRank0(ok) && ok);
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << label << std::endl;
  }
  return ok;
}

/// The assembly of WriteCollection must pass the reader's checks, made in
/// the first step on the assembly written (after the references to items
/// left out by rule 2 are dropped): node names valid and not the reader's
/// own subtree, datasets that are items, each once per node. A refused
/// write leaves nothing (rule 9), on one rank too, and the step is written
/// again with an assembly that passes, here with a node listing the item
/// left out twice and a node without a name, which the reader accepts.
bool TestAssemblyChecks()
{
  const std::string label = "assembly checks";
  const std::string filename =
    "test-write-step-rules-" + std::to_string(Size) + "-assembly-checks.bp";
  if (Rank == 0)
  {
    cgtest::RemoveBP(filename);
  }
  Barrier();
  fides::PartitionInfo data;
  data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
  const std::vector<fides::CollectionItem> items{ { "a", { data } }, { "b", {} } };
  auto tree = [](const std::string& name, const std::vector<std::string>& datasets) {
    fides::AssemblyNode top;
    top.Name = "top";
    top.Children.resize(1);
    top.Children[0].Name = name;
    top.Children[0].Datasets = datasets;
    return top;
  };
  std::vector<std::pair<fides::AssemblyNode, std::string>> refused{
    { tree("1node", { "a" }), "is not a valid vtkDataAssembly node name" },
    { tree("dataset", { "a" }), "is not a valid vtkDataAssembly node name" },
    { tree(fides::kAutoNamesAssemblySubtree, { "a" }), "is reserved by Fides" },
    { tree("node", { "a", "c" }), "references 'c', which is not an item" },
    { tree("node", { "a", "a" }), "lists item 'a' twice" },
  };
  if (Size > 1)
  {
    refused.emplace_back(tree("node", { Rank == Size - 1 ? "c" : "a" }),
                         "references 'c', which is not an item");
  }
  bool ok = true;
  try
  {
    auto writer = MakeFidesWriter(filename);
    for (const auto& r : refused)
    {
      writer->BeginStep();
      try
      {
        writer->WriteCollection(items, &r.first);
        ok = Check(false, label + ": not refused: " + r.second) && ok;
      }
      catch (const std::exception& e)
      {
        ok = Check(std::string(e.what()).find(r.second) != std::string::npos,
                   label + ": unexpected error: " + e.what()) &&
          ok;
      }
      ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
    }
    // "data" is a legal node name: VTK reserves only "dataset".
    auto good = tree("data", { "a", "b", "b" });
    good.Children.emplace_back();
    good.Children.back().Datasets = { "a" };
    writer->BeginStep();
    writer->WriteCollection(items, &good);
    writer->EndStep();
    writer->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what());
  }
  Barrier();
  if (Rank == 0 && ok)
  {
    try
    {
      fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
      auto md = reader.ReadMetaData(cgtest::Paths(filename));
      ok = Check(md.Has(fides::keys::NUMBER_OF_STEPS()) &&
                   md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems == 1,
                 label + ": expected one step") &&
        ok;
      auto c = cgtest::ReadVTK(filename);
      auto coll = fides::GetAsVTKPDC(*c);
      auto* a = coll ? coll->GetDataAssembly() : nullptr;
      const int node = a ? a->FindFirstNodeWithName("data") : -1;
      ok = Check(coll && coll->GetNumberOfPartitionedDataSets() == 1 && node >= 0 &&
                   a->GetDataSetIndices(node, false) == std::vector<unsigned int>{ 0 },
                 label + ": expected item 'a' alone, under node 'data'") &&
        ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  ok = AllRanks(FromRank0(ok) && ok);
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << label << std::endl;
  }
  return ok;
}

/// The error messages VTK logs while a test runs.
int VTKErrors = 0;

void CountVTKError(void*, const vtkLogger::Message&)
{
  ++VTKErrors;
}

/// Item \c name, with index \c index, read back from \c coll: its NAME
/// metadata is exact, and a node of the auto-names subtree points at it
/// alone. Returns an error message, or an empty string.
std::string CheckItemName(vtkPartitionedDataSetCollection* coll,
                          unsigned int index,
                          const std::string& name)
{
  if (!coll || index >= coll->GetNumberOfPartitionedDataSets())
  {
    return "item " + std::to_string(index) + " missing";
  }
  const char* got = coll->GetMetaData(index)->Get(vtkCompositeDataSet::NAME());
  if (!got || name != got)
  {
    return "item " + std::to_string(index) + " is named '" + (got ? got : "") + "', expected '" +
      name + "'";
  }
  auto* a = coll->GetDataAssembly();
  const int names = a ? a->FindFirstNodeWithName(fides::kAutoNamesAssemblySubtree) : -1;
  if (names < 0)
  {
    return "no auto-names subtree";
  }
  for (int node : a->GetChildNodes(names, /*traverse_subtree=*/false))
  {
    if (a->GetDataSetIndices(node, false) == std::vector<unsigned int>{ index })
    {
      return {};
    }
  }
  return "no auto-names node points at item '" + name + "' alone";
}

/// Collection item names are plain labels: any non-empty string is written
/// and read back exactly, the names VTK's assembly node names cannot have
/// included (VTK reserves "dataset", and "dataset_<i>"
/// is the name FidesDataSetWriter gives an unnamed item). The VTK builder makes a
/// node name for each in the auto-names subtree, without logging a VTK
/// error, and an assembly references the items by their names.
bool TestItemNames()
{
  const std::string label = "item names";
  const std::string unnamedFile =
    "test-write-step-rules-" + std::to_string(Size) + "-unnamed-items.bp";
  const std::string namedFile = "test-write-step-rules-" + std::to_string(Size) + "-item-names.bp";
  if (Rank == 0)
  {
    cgtest::RemoveBP(unnamedFile);
    cgtest::RemoveBP(namedFile);
  }
  Barrier();
  const std::vector<std::string> names{ "dataset_0", "damage", "a b", "1a", "dataset", "#dataset" };
  bool ok = true;
  try
  {
    // Unnamed items, through FidesDataSetWriter.
    std::unique_ptr<fides::io::FidesDataSetWriter> writer;
#if FIDES_USE_MPI
    if (Size > 1)
    {
      writer.reset(new fides::io::FidesDataSetWriter(unnamedFile, MPI_COMM_WORLD));
    }
#endif
    if (!writer)
    {
      writer.reset(new fides::io::FidesDataSetWriter(unnamedFile));
    }
    Scenario s;
    Target t{ "", "img", { "S" } };
    auto coll = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
    coll->SetPartitionedDataSet(0, Build(s, t, 0));
    coll->SetPartitionedDataSet(1, Build(s, t, 0));
    writer->BeginStep();
    writer->WriteCollection(fides::VTKPDC(coll));
    writer->EndStep();
    writer->Close();

    // Named items, with an assembly, through FidesWriter.
    auto fw = MakeFidesWriter(namedFile);
    fides::PartitionInfo data;
    data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
    std::vector<fides::CollectionItem> items;
    items.reserve(names.size());
    for (const auto& n : names)
    {
      items.push_back({ n, { data } });
    }
    fides::AssemblyNode assembly;
    assembly.Name = "top";
    assembly.Children.resize(1);
    assembly.Children[0].Name = "odd";
    assembly.Children[0].Datasets = { "damage", "1a" };
    fw->BeginStep();
    fw->WriteCollection(items, &assembly);
    fw->EndStep();
    fw->Close();
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": write threw: " + e.what());
  }
  Barrier();
  if (Rank == 0 && ok)
  {
    VTKErrors = 0;
    vtkLogger::AddCallback("count-errors", CountVTKError, nullptr, vtkLogger::VERBOSITY_ERROR);
    try
    {
      auto c = cgtest::ReadVTK(unnamedFile);
      auto coll = fides::GetAsVTKPDC(*c);
      for (unsigned int i = 0; i < 2; ++i)
      {
        const std::string error = CheckItemName(coll, i, "dataset_" + std::to_string(i));
        ok = Check(error.empty(), label + ": unnamed items: " + error) && ok;
      }

      c = cgtest::ReadVTK(namedFile);
      coll = fides::GetAsVTKPDC(*c);
      for (unsigned int i = 0; i < names.size(); ++i)
      {
        const std::string error = CheckItemName(coll, i, names[i]);
        ok = Check(error.empty(), label + ": " + error) && ok;
      }
      auto* a = coll ? coll->GetDataAssembly() : nullptr;
      const int odd = a ? a->FindFirstNodeWithName("odd") : -1;
      ok = Check(odd >= 0 && a->GetDataSetIndices(odd, false) == std::vector<unsigned int>{ 1, 3 },
                 label + ": node 'odd' must hold items 'damage' and '1a'") &&
        ok;

      // Selecting items by their names.
      c = cgtest::ReadVTK(namedFile, { "a b", "damage" });
      coll = fides::GetAsVTKPDC(*c);
      ok = Check(coll && coll->GetNumberOfPartitionedDataSets() == 2,
                 label + ": expected the 2 items selected") &&
        ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
    vtkLogger::RemoveCallback("count-errors");
    ok =
      Check(VTKErrors == 0, label + ": VTK logged " + std::to_string(VTKErrors) + " errors") && ok;
  }
  ok = AllRanks(FromRank0(ok) && ok);
  if (Rank == 0)
  {
    std::cout << (ok ? "passed: " : "FAILED: ") << label << std::endl;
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
  cgtest::EnsureCellGridRegistration();

  bool ok = TestSingle();
  ok = TestCellGridStatic() && ok;
  ok = TestCollections() && ok;
  ok = TestBP4() && ok;
  ok = TestReservedNames() && ok;
  ok = TestCellGridArrayNamedTime("BP4") && ok;
  ok = TestCellGridArrayNamedTime("BP5") && ok;
  ok = TestFieldNameClash() && ok;
  ok = TestDropPartitionsWithoutData() && ok;
  ok = TestAssemblyWithItemLeftOut() && ok;
  ok = TestAssemblyChecks() && ok;
  ok = TestItemNames() && ok;

  ok = AllRanks(ok);
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
