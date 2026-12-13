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

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellGrid.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataAssembly.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkLogger.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkRectilinearGrid.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#if FIDES_USE_VISKORES
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>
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
/// \c Kind is "img" (vtkImageData), "rg" (vtkRectilinearGrid), "ug"
/// (vtkUnstructuredGrid), "pd" (vtkPolyData) or "cg" (vtkCellGrid), or "ugt"
/// (a vtkUnstructuredGrid whose field is named "temp" instead of
/// "density"), or "cgx" (a vtkCellGrid whose scalar is named "other" instead
/// of "scalar0"). \c Patterns has one
/// string per rank (the last one is reused for higher ranks) and one
/// character per step: 'S' data, 'E' no partitions, 'Z' a partition without
/// data (a zero-cell cell grid, or a data set without points), 'I' an image
/// where the kind says otherwise, 'T' data whose field is named "time", 'P'
/// data with a cell field of the same name as its point field, 'N' data
/// with point and cell fields named like the variables the writer defines
/// (see WriterNames), 'D' data
/// with a point field named like the coordinate variable, 'C' with a cell
/// field named so, 'Q' with both, 'G' a cell grid whatever the kind, 'O' a
/// cell grid whose shape is of order 2 (another structure).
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
  /// Also read the steps back as Viskores data sets (data sets only, when
  /// Fides is built with Viskores).
  bool Viskores = false;
  /// Float coordinates instead of double ones (except for images).
  bool FloatPoints = false;
};

double Marker(size_t step, int rank)
{
  return 100.0 * static_cast<double>(step) + 10.0 * rank + 1.0;
}

int Cells(const Scenario& s, size_t step, int rank)
{
  return s.ConstantCells ? 2 + rank : 1 + static_cast<int>(step) + 3 * rank;
}

/// A point field (or a cell field) of value \c v. A cell field gets
/// v + 0.5, so that it cannot be taken for the point field.
void AddDensity(vtkDataSet* ds, double v, const char* name = "density", bool cells = false)
{
  vtkNew<vtkDoubleArray> a;
  a->SetName(name);
  a->SetNumberOfTuples(cells ? ds->GetNumberOfCells() : ds->GetNumberOfPoints());
  a->FillValue(cells ? v + 0.5 : v);
  if (cells)
  {
    ds->GetCellData()->AddArray(a);
  }
  else
  {
    ds->GetPointData()->AddArray(a);
  }
}

/// Names of variables the writer defines itself for some data set (and of
/// the step's time), which fields may have too: their variables are
/// "points/<name>" and "cells/<name>".
const std::vector<std::string>& WriterNames()
{
  static const std::vector<std::string> names{ "dims", "coordinates", "connectivity", "time" };
  return names;
}

/// The coordinate variable the reader looks for in groups of a data set of
/// this kind.
std::string Probe(const std::string& kind)
{
  if (kind == "img")
  {
    return "dims";
  }
  return kind == "rg" ? "x_array" : "coordinates";
}

/// Whether \c t has a cell grid where its pattern has \c c.
bool IsCellGrid(const Target& t, char c)
{
  return ((t.Kind == "cg" || t.Kind == "cgx") && c != 'I') || c == 'G' || c == 'O';
}

vtkSmartPointer<vtkPartitionedDataSet> Build(const Scenario& s, const Target& t, size_t step)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  const char c = t.At(Rank, step);
  if (c == 'E')
  {
    return pds;
  }
  if (IsCellGrid(t, c))
  {
    cgtest::CellGridOptions o;
    o.CellsPerType = c == 'Z' ? 0 : Cells(s, step, Rank);
    o.ShapeOrder = c == 'O' ? 2 : 1;
    if (t.Kind == "cgx")
    {
      o.Scalars = { "other" };
    }
    pds->SetPartition(0, cgtest::BuildCellGrid(o));
    return pds;
  }
  if (c == 'Z')
  {
    pds->SetPartition(0, vtkSmartPointer<vtkUnstructuredGrid>::New());
    return pds;
  }
  const char* field = t.Kind == "ugt" ? "temp" : "density";
  if (c == 'T')
  {
    field = "time";
  }
  // The points span x = m .. m + 1, where m is the value of the fields
  // (see Describe).
  const double m = Marker(step, Rank);
  vtkSmartPointer<vtkDataSet> ds;
  if (t.Kind == "img" || c == 'I')
  {
    auto img = vtkSmartPointer<vtkImageData>::New();
    img->SetDimensions(2, 2, 2);
    img->SetOrigin(m, 0.0, 0.0);
    ds = img;
  }
  else if (t.Kind == "rg")
  {
    auto rg = vtkSmartPointer<vtkRectilinearGrid>::New();
    rg->SetDimensions(2, 2, 2);
    vtkSmartPointer<vtkDataArray> x;
    vtkSmartPointer<vtkDataArray> axis;
    if (s.FloatPoints)
    {
      x = vtkSmartPointer<vtkFloatArray>::New();
      axis = vtkSmartPointer<vtkFloatArray>::New();
    }
    else
    {
      x = vtkSmartPointer<vtkDoubleArray>::New();
      axis = vtkSmartPointer<vtkDoubleArray>::New();
    }
    x->InsertNextTuple1(m);
    x->InsertNextTuple1(m + 1.0);
    axis->InsertNextTuple1(0.0);
    axis->InsertNextTuple1(1.5);
    rg->SetXCoordinates(x);
    rg->SetYCoordinates(axis);
    rg->SetZCoordinates(axis);
    ds = rg;
  }
  else
  {
    vtkNew<vtkPoints> pts;
    if (s.FloatPoints)
    {
      pts->SetDataTypeToFloat();
    }
    else
    {
      pts->SetDataTypeToDouble();
    }
    pts->InsertNextPoint(m, 0, 0);
    pts->InsertNextPoint(m + 1, 0, 0);
    pts->InsertNextPoint(m, 1, 0);
    pts->InsertNextPoint(m, 0, 1);
    vtkIdType ids[4] = { 0, 1, 2, 3 };
    if (t.Kind == "pd")
    {
      auto pd = vtkSmartPointer<vtkPolyData>::New();
      pd->SetPoints(pts);
      vtkNew<vtkCellArray> polys;
      polys->InsertNextCell(3, ids);
      pd->SetPolys(polys);
      ds = pd;
    }
    else
    {
      auto ug = vtkSmartPointer<vtkUnstructuredGrid>::New();
      ug->SetPoints(pts);
      ug->InsertNextCell(VTK_TETRA, 4, ids);
      ds = ug;
    }
  }
  AddDensity(ds, Marker(step, Rank), field);
  if (c == 'P')
  {
    AddDensity(ds, Marker(step, Rank), field, /*cells=*/true);
  }
  const std::string probe = Probe(c == 'I' ? "img" : t.Kind);
  if (c == 'N')
  {
    for (const auto& name : WriterNames())
    {
      AddDensity(ds, Marker(step, Rank), name.c_str());
      AddDensity(ds, Marker(step, Rank), name.c_str(), /*cells=*/true);
    }
  }
  if (c == 'D' || c == 'Q')
  {
    AddDensity(ds, Marker(step, Rank), probe.c_str());
  }
  if (c == 'C' || c == 'Q')
  {
    AddDensity(ds, Marker(step, Rank), probe.c_str(), /*cells=*/true);
  }
  pds->SetPartition(0, ds);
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
    if (IsCellGrid(t, c) && c != 'Z' && c != 'E')
    {
      m.push_back("c" + std::to_string(Cells(s, step, r)));
    }
    else if (std::string("SITPNDCQ").find(c) != std::string::npos)
    {
      std::ostringstream os;
      os << "d" << Marker(step, r);
      if (c == 'P' || c == 'C')
      {
        os << "/p1c1";
      }
      else if (c == 'N')
      {
        os << "/p" << 1 + WriterNames().size() << "c" << WriterNames().size();
      }
      else if (c == 'D')
      {
        os << "/p2c0";
      }
      else if (c == 'Q')
      {
        os << "/p2c1";
      }
      m.push_back(os.str());
    }
  }
  return Join(m);
}

/// Whether every array of \c fd has \c n tuples, all of value \c v.
bool AllValues(vtkFieldData* fd, vtkIdType n, double v)
{
  for (int i = 0; i < fd->GetNumberOfArrays(); ++i)
  {
    auto* a = fd->GetArray(i);
    if (!a || a->GetNumberOfTuples() != n)
    {
      return false;
    }
    for (vtkIdType t = 0; t < n; ++t)
    {
      for (int c = 0; c < a->GetNumberOfComponents(); ++c)
      {
        if (a->GetComponent(t, c) != v)
        {
          return false;
        }
      }
    }
  }
  return true;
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
      vtkDataArray* a = nullptr;
      for (const char* name : { "density", "temp", "time" })
      {
        a = a ? a : ds->GetPointData()->GetArray(name);
      }
      if (a && a->GetNumberOfTuples() > 0)
      {
        // Every point field holds the value v of the first, every cell
        // field v + 0.5 (see AddDensity); the counts are given when they
        // are not one point field and no cell field.
        const double v = a->GetComponent(0, 0);
        os << "d" << v;
        const int np = ds->GetPointData()->GetNumberOfArrays();
        const int nc = ds->GetCellData()->GetNumberOfArrays();
        if (np != 1 || nc != 0)
        {
          os << "/p" << np << "c" << nc;
        }
        if (!AllValues(ds->GetPointData(), ds->GetNumberOfPoints(), v) ||
            !AllValues(ds->GetCellData(), ds->GetNumberOfCells(), v + 0.5))
        {
          os << "!";
        }
        // The points span x = v .. v + 1 (see Build).
        double bounds[6];
        ds->GetBounds(bounds);
        if (bounds[0] != v || bounds[1] != v + 1.0)
        {
          os << "@x" << bounds[0] << ".." << bounds[1];
        }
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

#if FIDES_USE_VISKORES
/// Describe() for a Viskores partitioned data set; the coordinate system
/// is not counted as a point field.
std::string DescribeViskores(const viskores::cont::PartitionedDataSet& pds)
{
  using Doubles = viskores::cont::ArrayHandle<viskores::Float64>;
  auto values = [](const viskores::cont::Field& f, viskores::Id n, double v) {
    if (!f.GetData().CanConvert<Doubles>())
    {
      return false;
    }
    const auto a = f.GetData().AsArrayHandle<Doubles>();
    if (a.GetNumberOfValues() != n)
    {
      return false;
    }
    auto portal = a.ReadPortal();
    for (viskores::Id i = 0; i < n; ++i)
    {
      if (portal.Get(i) != v)
      {
        return false;
      }
    }
    return true;
  };
  std::vector<std::string> m;
  for (viskores::Id i = 0; i < pds.GetNumberOfPartitions(); ++i)
  {
    const auto& ds = pds.GetPartition(i);
    std::ostringstream os;
    const char* first = nullptr;
    for (const char* name : { "density", "temp", "time" })
    {
      if (!first && ds.HasPointField(name))
      {
        first = name;
      }
    }
    if (!first || !ds.GetPointField(first).GetData().CanConvert<Doubles>() ||
        ds.GetNumberOfPoints() == 0)
    {
      m.push_back("d?");
      continue;
    }
    const double v = ds.GetPointField(first).GetData().AsArrayHandle<Doubles>().ReadPortal().Get(0);
    os << "d" << v;
    int np = 0;
    int nc = 0;
    bool same = true;
    for (viskores::IdComponent f = 0; f < ds.GetNumberOfFields(); ++f)
    {
      const auto& field = ds.GetField(f);
      if (field.IsPointField() && ds.HasCoordinateSystem(field.GetName()))
      {
        continue;
      }
      if (field.IsPointField())
      {
        ++np;
        same = same && values(field, ds.GetNumberOfPoints(), v);
      }
      else if (field.IsCellField())
      {
        ++nc;
        same = same && values(field, ds.GetNumberOfCells(), v + 0.5);
      }
    }
    if (np != 1 || nc != 0)
    {
      os << "/p" << np << "c" << nc;
    }
    if (!same)
    {
      os << "!";
    }
    m.push_back(os.str());
  }
  return Join(m);
}
#endif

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

#if FIDES_USE_VISKORES
/// CheckStep for the \c index-th step of the file (the scenario's step
/// \c step), read as Viskores data sets. Every target must be in the
/// schema.
bool CheckViskoresStep(const Scenario& s, const std::string& filename, size_t index, size_t step)
{
  const std::string where = s.Label + ": Viskores step " + std::to_string(index);
  fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  auto m = r.ReadMetaData(cgtest::Paths(filename));
  m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(index));
  auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::Viskores);
  std::vector<viskores::cont::PartitionedDataSet> items;
  if (s.Collection)
  {
    items = fides::GetAsViskoresCollection(*c);
  }
  else
  {
    items.push_back(fides::GetAsViskoresPDS(*c));
  }
  if (!Check(items.size() == s.Targets.size(), where + ": wrong number of items"))
  {
    return false;
  }
  bool ok = true;
  for (size_t i = 0; i < items.size(); ++i)
  {
    const auto& t = s.Targets[i];
    const std::string expected = Expected(s, t, step);
    const std::string got = DescribeViskores(items[i]);
    ok = Check(got == expected,
               where + (t.Name.empty() ? "" : " item '" + t.Name + "'") + ": expected " + expected +
                 ", got " + got) &&
      ok;
  }
  return ok;
}
#endif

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
        if (s.WithTime)
        {
          auto md = reader.ReadMetaData(cgtest::Paths(filename));
          good = Check(md.Has(fides::keys::TIME_VALUE()) &&
                         md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data ==
                           static_cast<double>(written[i]),
                       s.Label + ": stream step " + std::to_string(i) + ": wrong or no time") &&
            good;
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
      if (s.WithTime)
      {
        // The time of each step written is its index in the scenario.
        const std::vector<double> times(written.begin(), written.end());
        good =
          Check(md.Has(fides::keys::TIME_ARRAY()) &&
                  md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data == times,
                s.Label + ": random: wrong or no time array") &&
          good;
      }
      for (size_t i = 0; i < written.size() && i < n; ++i)
      {
        fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
        auto m = r.ReadMetaData(cgtest::Paths(filename));
        m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(i));
        auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
        good = CheckStep(s, written[i], *c, s.Label + ": random step " + std::to_string(i)) && good;
#if FIDES_USE_VISKORES
        if (s.Viskores)
        {
          good = CheckViskoresStep(s, filename, i, written[i]) && good;
        }
#endif
      }
    }
    catch (const std::exception& e)
    {
      good = Check(false, s.Label + ": random: threw " + e.what());
    }
    // vtkFidesReader reads a file by group as soon as the reader finds one,
    // so a single data set must read back without groups, whatever its
    // fields are named.
    if (!s.Collection && s.Targets[0].Kind != "cg" && !written.empty())
    {
      try
      {
        fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
        const auto groups = reader.GetGroupNames(cgtest::Paths(filename));
        good = Check(groups.empty(),
                     s.Label + ": the reader finds " + std::to_string(groups.size()) +
                       " group(s) in a file of one data set" +
                       (groups.empty() ? "" : ", such as '" + *groups.begin() + "'")) &&
          good;
      }
      catch (const std::exception& e)
      {
        good = Check(false, s.Label + ": groups: threw " + e.what());
      }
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
  for (const std::string kind : { "img", "ug", "cg" })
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

/// The rules for cell-grid collection items (TestCollections runs its
/// data-set item cases on a cell-grid item too).
bool TestCellGridItems()
{
  bool ok = true;
  // Rule 1: cell-grid items empty in a later step, with the step times;
  // a step where no item has data.
  {
    auto s = Collection("cg items empty steps with time",
                        { { "a", "cg", { "SSE" } }, { "b", "cgx", { "SES" } } });
    s.WithTime = true;
    ok = Run(s) && ok;
  }
  ok = Run(Collection("cg items all empty in a step",
                      { { "a", "cg", { "SES" } }, { "b", "cgx", { "SES" } } })) &&
    ok;
  // Rule 2: an item without data in the first step is left out; it may
  // stay empty, and the other items still read back.
  ok = Run(Collection("cg item never with data",
                      { { "a", "cg", { "SSS" } }, { "b", "cgx", { "EEE" } } })) &&
    ok;
  ok =
    Run(Collection("cg item appearing after the first step among cg items",
                   { { "a", "cg", { "SSS" } }, { "b", "cgx", { "EES" } } },
                   { "", "", "Collection item 'b' has data, but had none in the first step" })) &&
    ok;

  // Rule 5: an item keeps its kind, in both directions, also after a step
  // without data.
  const std::string toDataSets =
    "Collection item 'b' holds data sets in this step but held cell grids in the first step";
  const std::string toCellGrids =
    "Collection item 'b' holds cell grids in this step but held data sets in the first step";
  ok = Run(Collection("cg item becomes a data set",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "SIS" } } },
                      { "", toDataSets })) &&
    ok;
  ok = Run(Collection("data-set item becomes a cell grid",
                      { { "a", "img", { "SSS" } }, { "b", "img", { "SGS" } } },
                      { "", toCellGrids })) &&
    ok;
  ok = Run(Collection("data-set item becomes a cell grid after an empty step",
                      { { "a", "img", { "SSSS" } }, { "b", "img", { "SEGS" } } },
                      { "", "", toCellGrids })) &&
    ok;

  // Rule 7: the structure of a cell-grid item is fixed by its first step.
  ok = Run(Collection("cg item structure change",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "SOS" } } },
                      { "", "Collection item 'b' differs from the first step written" })) &&
    ok;
  // Cell-grid items share their file-scope attributes: two items with the
  // same cell attribute on the same cell type defined differently cannot
  // share a file. Refused before anything is written, the step is written
  // again with matching items.
  ok = Run(Collection("cg items with conflicting shared attributes",
                      { { "a", "cg", { "SSS" } }, { "b", "cgx", { "OSS" } } },
                      { "cell-grid items 'a' and 'b' cannot share a file: "
                        "'shape/vtkDGHex/order' is 1 in 'a' but 2 in 'b'" })) &&
    ok;

  // Rule 8, per item: an item with a static attribute keeps its partitions,
  // and may not be empty in a later step, while an item without one may.
  const std::string staticRefused =
    "Collection item 'a' has static cell attributes, so its partitions cannot change or "
    "disappear between steps";
  {
    auto s = Collection("cg static item with an item going empty",
                        { { "a", "cg", { "SSS" } }, { "b", "cgx", { "SES" } } });
    s.StaticAttributes = { "scalar0" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  {
    auto s = Collection("cg static item going empty",
                        { { "a", "cg", { "SES" } }, { "b", "cgx", { "SSS" } } },
                        { "", staticRefused });
    s.StaticAttributes = { "scalar0" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  // Rule 8 is per rank (MPI only): a rank may neither lose its partitions,
  // nor get partitions it did not have in the first step, even when the
  // number of partitions over all ranks stays the same.
  {
    auto s = Collection("cg static item losing a rank",
                        { { "a", "cg", { "SSS", "SES" } }, { "b", "cgx", { "SSS" } } },
                        { "", staticRefused });
    s.StaticAttributes = { "scalar0" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }
  {
    auto s = Collection("cg static item partition moving between ranks",
                        { { "a", "cg", { "SES", "ESE", "EEE" } }, { "b", "cgx", { "SSS" } } },
                        { "", staticRefused });
    s.StaticAttributes = { "scalar0" };
    s.ConstantCells = true;
    ok = Run(s) && ok;
  }

  // Across ranks (MPI only).
  // Rule 5: the ranks with data for an item must agree on its kind.
  ok = Run(Collection("cg item kinds differ across ranks in the first step",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "SSS", "ISS" } } },
                      { "Collection item 'b' holds data-set partitions on MPI rank 1 and "
                        "cell-grid partitions on rank 0" })) &&
    ok;
  ok = Run(Collection("cg item kinds differ across ranks in a later step",
                      { { "a", "img", { "SSS" } }, { "b", "img", { "SSS", "SGS" } } },
                      { "",
                        "Collection item 'b' holds data-set partitions on MPI rank 0 and "
                        "cell-grid partitions on rank 1" })) &&
    ok;
  // Rule 7: the ranks with data for an item must agree on its structure;
  // every rank names the two ranks.
  ok = Run(Collection("cg item structure differs across ranks",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "SSS", "OSS" } } },
                      { "Collection item 'b' differs between MPI rank 0 and rank 1: "
                        "'shape/vtkDGHex/order' is 1 vs 2" })) &&
    ok;
  ok = Run(Collection("cg item structure differs across ranks, rank 0 empty",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "ESS", "SSS", "OSS" } } },
                      { "Collection item 'b' differs between MPI rank 1 and rank 2" })) &&
    ok;
  ok = Run(Collection("cg item structure changes on one rank",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "SSS", "SOS" } } },
                      { "", "Collection item 'b' differs from the first step written" })) &&
    ok;
  // An item that had no data in the first step, or held data sets in it, is
  // refused as such (rules 2 and 5) when it gets cell grids of different
  // structures on different ranks later, not as a structure difference.
  ok = Run(Collection("cg item appearing with structures differing across ranks",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "ESE", "EOE" } } },
                      { "", "Collection item 'b' has data, but had none in the first step" })) &&
    ok;
  ok = Run(Collection("data-set item becoming cell grids differing across ranks",
                      { { "a", "img", { "SSS" } }, { "b", "img", { "SGS", "SOS" } } },
                      { "", toCellGrids })) &&
    ok;
  // A rank without data for an item in the first step writes it later.
  ok = Run(Collection("cg item rank 0 empty in the first step",
                      { { "a", "img", { "SSS" } }, { "b", "cg", { "ESS", "SSS" } } })) &&
    ok;
  ok =
    Run(Collection("cg item ranks gaining and losing data",
                   { { "a", "cg", { "SES", "ESS", "SSE" } }, { "b", "cgx", { "ESE", "SES" } } })) &&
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

/// Through FidesWriter, which takes any list of fields: two point fields, or
/// two cell fields, with one name in a partition (in parallel on the last
/// rank only) would be written to one variable, so they are refused before
/// anything is written (rule 9), on every rank; the step written
/// afterwards, with a point field and a cell field of that name, reads back
/// alone.
bool TestFieldNameClash()
{
  const std::string label = "two fields of one association with one name";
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
  const auto cells = fides::FieldAssociation::Cells;
  std::vector<std::pair<std::vector<fides::PartitionInfo>, std::string>> refused;
  for (const auto association : { points, cells })
  {
    // Two point (or cell) fields "f" in one partition.
    auto twice = image(association, 1.0);
    if (odd)
    {
      twice.Fields.push_back(twice.Fields.front());
    }
    refused.emplace_back(std::vector<fides::PartitionInfo>{ twice },
                         std::string("has two ") + (association == points ? "point" : "cell") +
                           " fields named 'f'");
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
    auto both = image(points, 3.0);
    both.Fields.push_back(image(cells, 4.0).Fields.front());
    writer->BeginStep();
    writer->Write(std::vector<fides::PartitionInfo>{ both });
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
        auto* g = ds ? ds->GetCellData()->GetArray("f") : nullptr;
        ok = Check(g && g->GetNumberOfTuples() == 1 && g->GetComponent(0, 0) == 4.0,
                   label + ": partition " + std::to_string(i) + " has no cell field 'f' of 4") &&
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

/// A collection item name must not be empty, nor have a '/': it is refused
/// before anything is written (rule 9), so the same step can be written
/// again with a fixed input. Other names are fine, "fides" included (its
/// variables are next to the attribute "fides/schema").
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
  // An item "a" with a point field "dims" and an item "a/points" with
  // uniform coordinates would both write "a/points/dims".
  const std::vector<std::string> slashes{ "a/points", "/a", "a/" };
  for (size_t i = 0; i < slashes.size(); ++i)
  {
    const std::string& name = slashes[i];
    auto s =
      Collection("item name with a slash " + std::to_string(i),
                 { { "a", "img", { "DS" } }, { name, "img", { "SE" } }, { "b", "img", { "ES" } } },
                 { "item name '" + name + "' has a '/'" });
    s.ItemOrder = { { 0, 1 }, { 0, 2 } };
    s.WithTime = true;
    ok = Run(s) && ok;
  }
  for (const std::string engine : { "BP4", "BP5" })
  {
    auto s = Collection(engine + " item named fides",
                        { { "fides", "img", { "TTT" } }, { "b", "ug", { "NEN" } } });
    s.Engine = engine;
    s.WithTime = true;
    s.Viskores = true;
    ok = Run(s) && ok;
  }
  return ok;
}

/// A field is written to "points/<name>" or "cells/<name>", so a point
/// field and a cell field may share a name, and a field may have the name
/// of a variable the writer defines itself, or of the step's time: with a
/// time in every step, the fields and the times read back (ReadScenario
/// checks both), as VTK data sets, and as Viskores data sets but for
/// polydata, which the Viskores backend does not read.
bool TestFieldNames()
{
  bool ok = true;
  for (const std::string engine : { "BP4", "BP5" })
  {
    std::vector<Scenario> scenarios;
    for (const std::string kind : { "img", "ug", "pd" })
    {
      const std::string label = engine + " " + kind;
      scenarios.push_back(Single(label + " point and cell field share a name", kind, { "PPP" }));
      scenarios.push_back(Single(label + " fields named like writer variables", kind, { "NNN" }));
      scenarios.push_back(Single(label + " field named time", kind, { "TTT" }));
      scenarios.push_back(Single(
        label + " fields named like writer variables on some ranks", kind, { "NNN", "NEN" }));
    }
    scenarios.push_back(Collection(
      engine + " items point and cell field share a name",
      { { "a", "img", { "PPP" } }, { "b", "ug", { "PEP" } }, { "c", "pd", { "PPP" } } }));
    // In a collection, the reader finds the variables of each item by its
    // name, so any of its fields may be named like the coordinate
    // variable.
    scenarios.push_back(Collection(engine + " items point and cell field named like coordinates",
                                   { { "a", "img", { "QQQ" } }, { "b", "ug", { "QEQ" } } }));
    scenarios.push_back(Collection(
      engine + " items fields named like writer variables",
      { { "a", "img", { "NNN" } }, { "b", "ug", { "NEN" } }, { "c", "ug", { "TTT" } } }));
    for (auto& s : scenarios)
    {
      s.Engine = engine;
      s.WithTime = true;
      // The Viskores backend does not read polydata.
      s.Viskores = std::none_of(
        s.Targets.begin(), s.Targets.end(), [](const Target& t) { return t.Kind == "pd"; });
      ok = Run(s) && ok;
    }
  }
  return ok;
}

/// The reader finds the groups of a file by the coordinate variable of
/// its data set ("dims" for an image, "x_array" for a rectilinear grid,
/// "coordinates" for an unstructured grid) under a prefix. A field named
/// like that variable is written to "points/dims" or "cells/dims", which the reader does not take for the
/// data set of a group "points", since the file has "dims" too: the file
/// reads back as one data set, without groups (see ReadScenario), on which
/// vtkFidesReader depends.
bool TestFieldGroups()
{
  bool ok = true;
  for (const std::string kind : { "img", "rg", "ug", "pd" })
  {
    ok = Run(Single(kind + " point field named like coordinates", kind, { "DDD" })) && ok;
    ok = Run(Single(kind + " cell field named like coordinates", kind, { "CCC" })) && ok;
    ok = Run(Single(kind + " point and cell field named like coordinates", kind, { "QQQ" })) && ok;
    ok = Run(Single(kind + " point and cell field named like coordinates, step without data",
                    kind,
                    { "QEQ" })) &&
      ok;
  }
  return ok;
}

/// Every rank defines the variables of a data set target in the target's
/// first step, with the element types and fields agreed among the ranks, so
/// a rank without data then writes data for it later, and its partitions
/// read back with their fields and points (see Describe), float ones too.
bool TestRankWithoutDataInFirstStep()
{
  bool ok = true;
  for (const std::string kind : { "img", "rg", "ug", "pd" })
  {
    for (bool floatPoints : { false, true })
    {
      if (floatPoints && kind == "img")
      {
        continue;
      }
      const std::string label =
        kind + (floatPoints ? " float" : "") + " rank without data in the first step";
      auto s = Single(label, kind, { "SSSS", "ESES" });
      s.FloatPoints = floatPoints;
      ok = Run(s) && ok;
      // The lowest rank with data in the first step is not rank 0.
      s = Single(label + ", rank 0", kind, { "ESSE", "SSSS" });
      s.FloatPoints = floatPoints;
      ok = Run(s) && ok;
    }
  }
  for (bool floatPoints : { false, true })
  {
    auto s = Collection(std::string("item rank without data in the first step") +
                          (floatPoints ? " float" : ""),
                        { { "a", "img", { "SSS", "ESE" } },
                          { "b", "ug", { "SSS", "ESS" } },
                          { "c", "pd", { "ESS", "SSE" } } });
    s.FloatPoints = floatPoints;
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
  // Cell-grid items: an empty item in a step where another item (of either
  // kind) has data, and a step where no cell-grid item has data.
  for (const std::string other : { "img", "cgx" })
  {
    auto s = Collection("BP4 cg item empty step next to " + other,
                        { { "a", other, { "SSS" } }, { "b", "cg", { "SES" } } });
    s.Engine = "BP4";
    ok = Run(s) && ok;
  }
  {
    auto s = Collection("BP4 all cg items empty step",
                        { { "a", "cg", { "SES" } }, { "b", "cgx", { "SES" } } },
                        { "", NoVariable });
    s.Engine = "BP4";
    ok = Run(s) && ok;
    s = Collection("BP4 all cg items empty step with time",
                   { { "a", "cg", { "SES" } }, { "b", "cgx", { "SES" } } });
    s.Engine = "BP4";
    s.WithTime = true;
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
    // Every rank passes the same assembly, or none: the schema is one
    // attribute that all ranks define, and which rank's the file keeps
    // depends on the engine.
    if (Size > 1)
    {
      const auto mine = tree("node" + std::to_string(Rank == Size - 1 ? 1 : 0), { "a" });
      for (const fides::AssemblyNode* given :
           { &mine, Rank == 0 ? &mine : nullptr, Rank == Size - 1 ? &mine : nullptr })
      {
        writer->BeginStep();
        try
        {
          writer->WriteCollection(items, given);
          ok = Check(false, label + ": assemblies that differ between ranks not refused") && ok;
        }
        catch (const std::exception& e)
        {
          ok = Check(std::string(e.what()).find("the assembly differs between MPI rank 0") !=
                       std::string::npos,
                     label + ": unexpected error: " + e.what()) &&
            ok;
        }
        ok = Check(!writer->IsStepOpen(), label + ": the refused step is still open") && ok;
      }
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
  ok = TestCellGridItems() && ok;
  ok = TestBP4() && ok;
  ok = TestReservedNames() && ok;
  ok = TestCellGridArrayNamedTime("BP4") && ok;
  ok = TestCellGridArrayNamedTime("BP5") && ok;
  ok = TestFieldNameClash() && ok;
  ok = TestFieldNames() && ok;
  ok = TestFieldGroups() && ok;
  ok = TestRankWithoutDataInFirstStep() && ok;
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
