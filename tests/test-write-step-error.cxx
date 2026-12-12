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
// items checked before the refused one), and refusals that only one MPI
// rank sees. The step rules themselves are covered by
// test-write-step-rules. Like vtkFidesWriter, the writes here do not call
// EndStep after a refused write. Runs serially and on 3 MPI ranks.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesWriter.h>

#include <vtkCellArray.h>
#include <vtkCellType.h>
#include <vtkCompositeDataSet.h>
#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkUnstructuredGrid.h>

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

using cgtest::Check;

int Rank = 0;
int Size = 1;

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
    cgtest::RemoveBP(filename);
  }
  Barrier();
}

std::unique_ptr<fides::io::FidesDataSetWriter> MakeWriter(const std::string& filename,
                                                          const std::string& engine)
{
#if FIDES_USE_MPI
  return std::make_unique<fides::io::FidesDataSetWriter>(filename, MPI_COMM_WORLD, engine);
#else
  return std::make_unique<fides::io::FidesDataSetWriter>(filename, engine);
#endif
}

/// The last rank, or the second partition when serial, is the odd one out
/// in a refused step: in parallel only that rank sees the problem.
bool OddOneOut()
{
  return Rank == Size - 1;
}

/// A tetrahedron whose points have \c floatPoints or double coordinates,
/// with point field "temp" = base + 10 * rank + point index.
vtkSmartPointer<vtkUnstructuredGrid> Tet(double base, bool floatPoints)
{
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  if (floatPoints)
  {
    points->SetDataTypeToFloat();
  }
  points->InsertNextPoint(0.0, 0.0, 0.0);
  points->InsertNextPoint(1.0, 0.0, 0.0);
  points->InsertNextPoint(0.0, 1.0, 0.0);
  points->InsertNextPoint(0.0, 0.0, 1.0);
  auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
  grid->SetPoints(points);
  vtkIdType ids[4] = { 0, 1, 2, 3 };
  grid->InsertNextCell(VTK_TETRA, 4, ids);
  vtkNew<vtkDoubleArray> temp;
  temp->SetName("temp");
  temp->SetNumberOfTuples(4);
  for (vtkIdType i = 0; i < 4; ++i)
  {
    temp->SetValue(i, base + 10.0 * Rank + static_cast<double>(i));
  }
  grid->GetPointData()->AddArray(temp);
  return grid;
}

/// A 3x3x3 image with point field "density" = base + 10 * rank + index,
/// stored as float when \c floatField.
vtkSmartPointer<vtkImageData> Image(double base, bool floatField = false)
{
  auto image = vtkSmartPointer<vtkImageData>::New();
  image->SetDimensions(3, 3, 3);
  vtkSmartPointer<vtkDataArray> density;
  if (floatField)
  {
    density = vtkSmartPointer<vtkFloatArray>::New();
  }
  else
  {
    density = vtkSmartPointer<vtkDoubleArray>::New();
  }
  density->SetName("density");
  density->SetNumberOfTuples(27);
  for (vtkIdType i = 0; i < 27; ++i)
  {
    density->SetComponent(i, 0, base + 10.0 * Rank + static_cast<double>(i));
  }
  image->GetPointData()->AddArray(density);
  return image;
}

vtkSmartPointer<vtkPartitionedDataSet> PDS(const std::vector<vtkSmartPointer<vtkDataObject>>& parts)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetNumberOfPartitions(static_cast<unsigned int>(parts.size()));
  for (unsigned int i = 0; i < parts.size(); ++i)
  {
    pds->SetPartition(i, parts[i]);
  }
  return pds;
}

/// \c good on this rank, and serially \c good plus \c bad; in parallel,
/// \c bad replaces \c good on the last rank.
vtkSmartPointer<vtkPartitionedDataSet> WithOddOneOut(vtkSmartPointer<vtkDataObject> good,
                                                     vtkSmartPointer<vtkDataObject> bad)
{
  if (Size == 1)
  {
    return PDS({ good, bad });
  }
  return PDS({ OddOneOut() ? bad : good });
}

vtkSmartPointer<vtkPartitionedDataSetCollection> PDC(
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

/// A step of a test: what to write, and whether the writer must refuse it
/// with an error mentioning \c refusal (on every rank).
struct Step
{
  std::function<void(fides::io::FidesDataSetWriter&)> Write;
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
    ok = cgtest::Throws([&]() { steps[s].Write(*writer); }, steps[s].Refusal, where) && ok;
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

/// On rank 0, check that \c filename has \c expected.size() steps and data
/// model \c model, and pass each step's data to \c expected[step].
bool CheckFile(const std::string& filename,
               const std::string& model,
               const std::vector<std::function<bool(fides::DataContainer&)>>& expected,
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
        if (!Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
                   where + ": PrepareNextStep failed"))
        {
          ok = false;
          break;
        }
        auto container =
          reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
        ok = Check(expected[s](*container), where + ": data mismatch") && ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw: " + e.what());
    }
  }
  return AllRanks(ok);
}

/// Partition \c p of \c pds is a vtkUnstructuredGrid with "temp" written by
/// rank \c p with \c base.
bool CheckTets(vtkPartitionedDataSet* pds, double base, const std::string& label)
{
  if (!Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
             label + ": expected " + std::to_string(Size) + " partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int p = 0; p < pds->GetNumberOfPartitions(); ++p)
  {
    auto* grid = vtkUnstructuredGrid::SafeDownCast(pds->GetPartition(p));
    auto* temp = grid ? grid->GetPointData()->GetArray("temp") : nullptr;
    ok = Check(temp && grid->GetNumberOfCells() == 1 && temp->GetNumberOfTuples() == 4 &&
                 std::abs(temp->GetComponent(3, 0) - (base + 10.0 * p + 3.0)) < 1e-12,
               label + ": partition " + std::to_string(p) + " mismatch" +
                 (grid ? " (" + std::to_string(grid->GetNumberOfCells()) + " cells, " +
                      std::to_string(grid->GetNumberOfPoints()) + " points, temp " +
                      (temp ? std::to_string(temp->GetComponent(3, 0)) : "missing") + ")"
                       : " (not an unstructured grid)")) &&
      ok;
  }
  return ok;
}

bool CheckImages(vtkPartitionedDataSet* pds, double base, const std::string& label)
{
  if (!Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
             label + ": expected " + std::to_string(Size) + " partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int p = 0; p < pds->GetNumberOfPartitions(); ++p)
  {
    auto* image = vtkImageData::SafeDownCast(pds->GetPartition(p));
    auto* density = image ? image->GetPointData()->GetArray("density") : nullptr;
    ok = Check(density && std::abs(density->GetComponent(26, 0) - (base + 10.0 * p + 26.0)) < 1e-12,
               label + ": partition " + std::to_string(p) + " mismatch") &&
      ok;
  }
  return ok;
}

bool CheckGrids(vtkPartitionedDataSet* pds,
                const cgtest::CellGridOptions& o,
                const std::string& label)
{
  if (!Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
             label + ": expected " + std::to_string(Size) + " partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int p = 0; p < pds->GetNumberOfPartitions(); ++p)
  {
    ok = cgtest::CheckCellGrid(
           pds->GetPartitionAsDataObject(p), o, label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
}

cgtest::CellGridOptions GridOptions(double offset)
{
  cgtest::CellGridOptions o;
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
    return [=](fides::io::FidesDataSetWriter& w) {
      w.Write(fides::VTKCollection(PDS({ Tet(base, false) })));
    };
  };
  const std::vector<Step> steps = {
    // Refused in the first step, on one rank: the next step must be free to
    // choose another layout.
    { [](fides::io::FidesDataSetWriter& w) {
       w.Write(fides::VTKCollection(WithOddOneOut(Image(0.0), Tet(0.0, false))));
     },
      "CoordType and CellType" },
    { tets(100.0), "" },
    // Refused in a later step: the types are fixed by the first step.
    { [](fides::io::FidesDataSetWriter& w) {
       w.Write(fides::VTKCollection(PDS({ Image(200.0) })));
     },
      "cannot change between steps" },
    // A cell grid on one rank: refused by the extraction serially (one
    // partitioned dataset mixing both), by the agreement on what the step
    // writes in parallel.
    { [](fides::io::FidesDataSetWriter& w) {
       w.Write(fides::VTKCollection(
         WithOddOneOut(Tet(250.0, false), cgtest::BuildCellGrid(GridOptions(250.0)))));
     },
      Size == 1 ? "mixes vtkDataSet and vtkCellGrid" : "disagree on what this step writes" },
    { tets(300.0), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double base) {
    return [=](fides::DataContainer& c) {
      return CheckTets(fides::GetAsVTKPDS(c).Get(), base, label + " tets");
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
  auto grids = [](const cgtest::CellGridOptions& good, const cgtest::CellGridOptions& bad) {
    return [=](fides::io::FidesDataSetWriter& w) {
      w.Write(fides::VTKCollection(
        WithOddOneOut(cgtest::BuildCellGrid(good), cgtest::BuildCellGrid(bad))));
    };
  };
  auto valid = [](const cgtest::CellGridOptions& o) {
    return [=](fides::io::FidesDataSetWriter& w) {
      w.Write(fides::VTKCollection(PDS({ cgtest::BuildCellGrid(o) })));
    };
  };
  cgtest::CellGridOptions order2 = GridOptions(0.0);
  order2.ShapeOrder = 2;
  cgtest::CellGridOptions extraScalar = GridOptions(200.0);
  extraScalar.Scalars = { "scalar0", "scalar1" };
  const std::vector<Step> steps = {
    { grids(GridOptions(0.0), order2), "'shape/vtkDGHex/order' is 1 vs 2" },
    { valid(GridOptions(100.0)), "" },
    { grids(GridOptions(200.0), extraScalar), "scalar1" },
    { valid(GridOptions(300.0)), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double offset) {
    return [=](fides::DataContainer& c) {
      return CheckGrids(fides::GetAsVTKPDS(c).Get(), GridOptions(offset), label);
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
  auto write = [](double base, vtkSmartPointer<vtkPartitionedDataSet> tets) {
    return [=](fides::io::FidesDataSetWriter& w) {
      w.WriteCollection(fides::VTKPDC(PDC({ { "image", PDS({ Image(base) }) },
                                            { "tets", tets },
                                            { "image2", PDS({ Image(base + 1.0) }) } })));
    };
  };
  auto good = [](double base) { return PDS({ Tet(base, false) }); };
  auto bad = [](double base) { return WithOddOneOut(Tet(base, false), Image(base)); };
  const std::vector<Step> steps = {
    { write(0.0, bad(0.0)), "CoordType and CellType" },
    { write(100.0, good(100.0)), "" },
    { write(200.0, bad(200.0)), "CoordType and CellType" },
    { write(300.0, good(300.0)), "" },
  };
  bool ok = WriteSteps(filename, engine, steps, label);
  auto expect = [&](double base) {
    return [=](fides::DataContainer& c) {
      auto pdc = fides::GetAsVTKPDC(c);
      if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == 3, label + ": expected 3 items"))
      {
        return false;
      }
      bool result = CheckImages(pdc->GetPartitionedDataSet(0), base, label + " 'image'");
      result = CheckTets(pdc->GetPartitionedDataSet(1), base, label + " 'tets'") && result;
      result =
        CheckImages(pdc->GetPartitionedDataSet(2), base + 1.0, label + " 'image2'") && result;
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
  auto refuse = [](fides::io::FidesDataSetWriter& w) {
    w.Write(fides::VTKCollection(WithOddOneOut(Tet(0.0, false), Image(0.0))));
  };

  // Close without EndStep, as vtkFidesWriter does after a failed write.
  RemoveBP(filename);
  {
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = cgtest::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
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
    ok = cgtest::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
    try
    {
      writer->EndStep();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, std::string("only refused: EndStep threw: ") + e.what()) && ok;
    }
    ok = cgtest::Throws([&]() { writer->EndStep(); },
                        "BeginStep() must be called before EndStep()",
                        "only refused: second EndStep") &&
      ok;
  }
  // Neither Close nor EndStep: the destructor alone.
  RemoveBP(filename);
  {
    auto writer = MakeWriter(filename, engine);
    writer->BeginStep();
    ok = cgtest::Throws([&]() { refuse(*writer); }, "CoordType", "only refused") && ok;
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
/// Through FidesWriter, since VTK data always has a buffer. (This used to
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
        cgtest::Throws([&]() { writer->BeginStep(); }, cannotContinue, label + ": BeginStep") && ok;
      ok = Check(!writer->IsStepOpen(), label + ": BeginStep opened a step") && ok;
      ok = cgtest::Throws(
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
  const Step none{ [](fides::io::FidesDataSetWriter&) {}, "" };
  auto tets = [](double base) {
    return Step{ [=](fides::io::FidesDataSetWriter& w) {
                  w.Write(fides::VTKCollection(PDS({ Tet(base, false) })));
                },
                 "" };
  };
  bool ok = WriteSteps(filename, engine, { none, tets(100.0), none, tets(300.0), none }, label);
  auto expect = [&](double base) {
    return [=](fides::DataContainer& c) {
      return CheckTets(fides::GetAsVTKPDS(c).Get(), base, label + " tets");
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
  auto tets = [](fides::io::FidesDataSetWriter& w, double base) {
    w.Write(fides::VTKCollection(PDS({ Tet(base, false) })));
  };
  try
  {
    auto writer = MakeWriter(filename, engine);
    // Refused first step, with a time.
    writer->BeginStep();
    writer->SetCurrentTime(1.0);
    ok =
      cgtest::Throws(
        [&]() { writer->Write(fides::VTKCollection(WithOddOneOut(Image(0.0), Tet(0.0, false)))); },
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
    return [=](fides::DataContainer& c) {
      return CheckTets(fides::GetAsVTKPDS(c).Get(), base, label + " tets");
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
    ok = cgtest::Throws(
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
  auto expect = [&](fides::DataContainer& c) {
    auto pdc = fides::GetAsVTKPDC(c);
    if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == 1, label + ": expected 1 item"))
    {
      return false;
    }
    auto* pds = pdc->GetPartitionedDataSet(0);
    bool result = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                        label + ": expected one partition per rank");
    for (unsigned int p = 0; result && p < pds->GetNumberOfPartitions(); ++p)
    {
      auto* grid = vtkDataSet::SafeDownCast(pds->GetPartition(p));
      double x[3] = { 0, 0, 0 };
      if (grid && grid->GetNumberOfPoints() == 3)
      {
        grid->GetPoint(0, x);
      }
      result = Check(grid && grid->GetNumberOfCells() == 1 && x[0] == 100.0 + p,
                     label + ": partition " + std::to_string(p) + " mismatch") &&
        result;
    }
    return result;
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
    ok = cgtest::Throws(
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
    ok = cgtest::Throws([&]() { writer.Write({ Triangle(0.0, OddOneOut() ? bad : triangle) }); },
                        "unknown SingleCellShape",
                        label + ": unknown shape") &&
      ok;
    ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
    // Two ranks.
    if (Size > 1)
    {
      writer.BeginStep();
      ok =
        cgtest::Throws([&]() { writer.Write({ Triangle(0.0, OddOneOut() ? other : triangle) }); },
                       "all ranks must have cells of the same shape",
                       label + ": two ranks") &&
        ok;
      writer.BeginStep();
      ok =
        cgtest::Throws(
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
    ok = cgtest::Throws([&]() { writer.Write({ Triangle(200.0, other) }); },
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
    return [=](fides::DataContainer& c) {
      auto pds = fides::GetAsVTKPDS(c);
      bool result = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                          label + ": expected one partition per rank");
      for (unsigned int p = 0; result && p < pds->GetNumberOfPartitions(); ++p)
      {
        auto* grid = vtkDataSet::SafeDownCast(pds->GetPartition(p));
        double x[3] = { 0, 0, 0 };
        if (grid && grid->GetNumberOfPoints() == 3)
        {
          grid->GetPoint(0, x);
        }
        result = Check(grid && grid->GetNumberOfCells() == 1 && x[0] == base + p,
                       label + ": partition " + std::to_string(p) + " mismatch") &&
          result;
      }
      return result;
    };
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
    ok = cgtest::Throws(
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
    ok = cgtest::Throws(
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
    return [=](fides::DataContainer& c) {
      auto pds = fides::GetAsVTKPDS(c);
      bool result = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                          label + ": expected one partition per rank");
      for (unsigned int p = 0; result && p < pds->GetNumberOfPartitions(); ++p)
      {
        auto* grid = vtkDataSet::SafeDownCast(pds->GetPartition(p));
        double x[3] = { 0, 0, 0 };
        if (grid && grid->GetNumberOfPoints() == 3)
        {
          grid->GetPoint(0, x);
        }
        result = Check(grid && grid->GetNumberOfCells() == 1 && x[0] == base + p,
                       label + ": partition " + std::to_string(p) + " mismatch") &&
          result;
      }
      return result;
    };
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
        ok = cgtest::Throws([&]() { writer.Write({ p }); },
                            refused[i].second,
                            label + ": case " + std::to_string(i)) &&
          ok;
        ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
      }
      writer.BeginStep();
      ok = cgtest::Throws(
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
    return [=](fides::DataContainer& c) {
      auto pds = fides::GetAsVTKPDS(c);
      bool result = Check(pds && pds->GetNumberOfPartitions() == static_cast<unsigned int>(Size),
                          label + ": expected one partition per rank");
      for (unsigned int p = 0; result && p < pds->GetNumberOfPartitions(); ++p)
      {
        auto* grid = vtkDataSet::SafeDownCast(pds->GetPartition(p));
        auto* density = grid ? grid->GetPointData()->GetArray("density") : nullptr;
        double x[3] = { 0, 0, 0 };
        if (grid && grid->GetNumberOfPoints() == 3)
        {
          grid->GetPoint(0, x);
        }
        result = Check(grid && grid->GetNumberOfCells() == 1 && x[0] == base + p && density &&
                         density->GetNumberOfTuples() == 3 && density->GetComponent(2, 0) == 2.0,
                       label + ": partition " + std::to_string(p) + " mismatch") &&
          result;
      }
      return result;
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
    ok = cgtest::Throws([&]() { writer.Write({ OddOneOut() ? Polys(0) : Polys(2) }); },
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
    return [=](fides::DataContainer& c) {
      auto pds = fides::GetAsVTKPDS(c);
      if (!Check(pds && pds->GetNumberOfPartitions() == 2, label + ": expected 2 partitions"))
      {
        return false;
      }
      // The triangle is in the last partition, and in the first once
      // swapped. (The reader gives a kind without connectivity no cells, so
      // the polys without vertices do not come back.)
      bool result = true;
      for (unsigned int p = 0; p < 2; ++p)
      {
        const bool triangle = (p == 1) != swap;
        auto* poly = vtkPolyData::SafeDownCast(pds->GetPartition(p));
        result = Check(poly && poly->GetNumberOfPoints() == 3 &&
                         (!triangle ||
                          (poly->GetNumberOfPolys() == 1 &&
                           poly->GetPolys()->GetNumberOfConnectivityIds() == 3)),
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
    ok = cgtest::Throws(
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
    ok = cgtest::Throws([&]() { writer.Write(std::vector<fides::PartitionInfo>{}); },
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
    ok = cgtest::Throws(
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
  }
  ok = TestPolyDataConnectivityType() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
