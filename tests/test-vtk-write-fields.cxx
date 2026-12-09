//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Fields that differ between the partitions, MPI ranks and steps of a
// data-set write. The reader pairs the blocks of a field with the
// partitions by position, so the writer agrees on the fields in the first
// step, refuses fields that are added or changed later, and puts an empty
// block of a field for each partition without it (BP5; other engines refuse
// such a step). Runs serially
// and under MPI (partition i of a step goes to rank i % size), for each
// data-set type, as a partitioned dataset and as a collection item.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesTypes.h>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkDataSet.h>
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
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <filesystem>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{

int Rank = 0;
int Size = 1;

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL [rank " << Rank << "]: " << msg << std::endl;
  }
  return condition;
}

/// True only when \c ok holds on every rank.
bool AllRanks(bool ok)
{
  int mine = ok ? 1 : 0;
  int all = mine;
#if FIDES_USE_MPI
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
#endif
  return all == 1;
}

void Barrier()
{
#if FIDES_USE_MPI
  MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/// The fields of one partition. "pf" is a point field and "cf" a cell
/// field, doubles with one component unless changed.
struct PartSpec
{
  bool Exists = true; // false: no partition at this index
  bool PointField = true;
  bool CellField = true;
  bool PointFieldAsFloat = false;
  bool PointFieldAsVector = false;
  bool PointFieldOnCells = false; // write "pf" as a cell field instead (a
                                  // different field: its variable is cells/pf)
  bool NoCells = false;           // points only (unstructured and poly data)
  bool FloatPoints = false;       // float coordinates instead of double
};

PartSpec Part(bool pf = true, bool cf = true)
{
  PartSpec s;
  s.PointField = pf;
  s.CellField = cf;
  return s;
}

PartSpec NoPart()
{
  PartSpec s;
  s.Exists = false;
  return s;
}

/// Per step, the partitions of one item (or of the partitioned dataset).
using ItemSteps = std::vector<std::vector<PartSpec>>;

vtkSmartPointer<vtkDataSet> BuildGeometry(const std::string& kind,
                                          double offset,
                                          bool noCells,
                                          bool floatPoints)
{
  if (kind == "image")
  {
    auto image = vtkSmartPointer<vtkImageData>::New();
    image->SetDimensions(3, 3, 2);
    image->SetOrigin(offset, 0.0, 0.0);
    return image;
  }
  vtkNew<vtkPoints> points;
  if (floatPoints)
  {
    points->SetDataTypeToFloat();
  }
  else
  {
    points->SetDataTypeToDouble();
  }
  if (kind == "structured")
  {
    auto grid = vtkSmartPointer<vtkStructuredGrid>::New();
    grid->SetDimensions(3, 2, 2);
    for (int k = 0; k < 2; ++k)
    {
      for (int j = 0; j < 2; ++j)
      {
        for (int i = 0; i < 3; ++i)
        {
          points->InsertNextPoint(offset + i, j, k + 0.1 * i);
        }
      }
    }
    grid->SetPoints(points);
    return grid;
  }
  for (int i = 0; i < 5; ++i)
  {
    points->InsertNextPoint(offset + i, 0.5 * i, 0.0);
    points->InsertNextPoint(offset + i, 0.5 * i + 1.0, 1.0);
  }
  if (kind == "unstructured")
  {
    auto grid = vtkSmartPointer<vtkUnstructuredGrid>::New();
    grid->SetPoints(points);
    grid->AllocateExact(3, 12);
    for (vtkIdType c = 0; c < (noCells ? 0 : 3); ++c)
    {
      vtkIdType ids[4] = { 2 * c, 2 * c + 1, 2 * c + 2, 2 * c + 3 };
      grid->InsertNextCell(VTK_TETRA, 4, ids);
    }
    return grid;
  }
  auto poly = vtkSmartPointer<vtkPolyData>::New();
  poly->SetPoints(points);
  vtkNew<vtkCellArray> polys;
  for (vtkIdType c = 0; c < (noCells ? 0 : 3); ++c)
  {
    vtkIdType ids[3] = { 2 * c, 2 * c + 1, 2 * c + 2 };
    polys->InsertNextCell(3, ids);
  }
  poly->SetPolys(polys);
  return poly;
}

vtkSmartPointer<vtkDataSet> Build(const std::string& kind, const PartSpec& spec, double offset)
{
  auto ds = BuildGeometry(kind, offset, spec.NoCells, spec.FloatPoints);
  if (spec.PointField)
  {
    const vtkIdType n = spec.PointFieldOnCells ? ds->GetNumberOfCells() : ds->GetNumberOfPoints();
    vtkSmartPointer<vtkDataArray> a;
    if (spec.PointFieldAsFloat)
    {
      a = vtkSmartPointer<vtkFloatArray>::New();
    }
    else
    {
      a = vtkSmartPointer<vtkDoubleArray>::New();
    }
    a->SetName("pf");
    a->SetNumberOfComponents(spec.PointFieldAsVector ? 3 : 1);
    a->SetNumberOfTuples(n);
    for (vtkIdType i = 0; i < n; ++i)
    {
      for (int c = 0; c < a->GetNumberOfComponents(); ++c)
      {
        a->SetComponent(i, c, 10.0 * offset + i + 0.25 * c);
      }
    }
    if (spec.PointFieldOnCells)
    {
      ds->GetCellData()->AddArray(a);
    }
    else
    {
      ds->GetPointData()->AddArray(a);
    }
  }
  if (spec.CellField)
  {
    vtkNew<vtkDoubleArray> a;
    a->SetName("cf");
    a->SetNumberOfTuples(ds->GetNumberOfCells());
    for (vtkIdType i = 0; i < ds->GetNumberOfCells(); ++i)
    {
      a->SetValue(i, 100.0 + 7.0 * offset + i);
    }
    ds->GetCellData()->AddArray(a);
  }
  return ds;
}

/// What identifies a partition after a round trip: size, position, and
/// every field with its values.
std::string Signature(vtkDataObject* obj)
{
  auto* ds = vtkDataSet::SafeDownCast(obj);
  if (!ds)
  {
    return "<not a data set>";
  }
  std::ostringstream os;
  double bounds[6];
  ds->GetBounds(bounds);
  os << ds->GetClassName() << " npts=" << ds->GetNumberOfPoints()
     << " ncells=" << ds->GetNumberOfCells() << " xmin=" << bounds[0];
  auto fields = [&](vtkFieldData* fd, const char* tag) {
    // In name order: the order of the arrays is that of the fields in the
    // schema, which need not be that of a partition.
    std::vector<std::string> entries;
    for (int i = 0; i < fd->GetNumberOfArrays(); ++i)
    {
      auto* a = fd->GetArray(i);
      // An empty array is not written: a partition without cells reads
      // back without its cell fields.
      if (!a || !a->GetName() || std::string(a->GetName()).rfind("vtk", 0) == 0 ||
          a->GetNumberOfTuples() == 0)
      {
        continue;
      }
      double sum = 0.0;
      for (vtkIdType t = 0; t < a->GetNumberOfTuples(); ++t)
      {
        for (int c = 0; c < a->GetNumberOfComponents(); ++c)
        {
          sum += a->GetComponent(t, c) * (t + 1) * (c + 1);
        }
      }
      std::ostringstream entry;
      entry << a->GetName() << ":" << a->GetNumberOfTuples() << "x" << a->GetNumberOfComponents()
            << ":" << sum << ";";
      entries.push_back(entry.str());
    }
    std::sort(entries.begin(), entries.end());
    os << " " << tag << "{";
    for (const auto& entry : entries)
    {
      os << entry;
    }
    os << "}";
  };
  fields(ds->GetPointData(), "pd");
  fields(ds->GetCellData(), "cd");
  return os.str();
}

struct Case
{
  std::string Name;
  std::vector<ItemSteps> Items; // a partitioned dataset uses only the first
  std::string Error;            // expected error, empty when the write succeeds
  std::string Engine = "BP5";
  bool NeedsExplicitPoints = false; // not for vtkImageData
};

/// This rank's partitions of one step of an item, and the signatures of
/// all partitions in the order the reader returns them (rank order).
vtkSmartPointer<vtkPartitionedDataSet> RankPartitions(const std::string& kind,
                                                      const std::vector<PartSpec>& specs,
                                                      std::vector<std::string>& expected)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  std::vector<vtkSmartPointer<vtkDataSet>> all(specs.size());
  for (size_t i = 0; i < specs.size(); ++i)
  {
    if (specs[i].Exists)
    {
      all[i] = Build(kind, specs[i], 10.0 * static_cast<double>(i));
    }
    if (all[i] && static_cast<int>(i % static_cast<size_t>(Size)) == Rank)
    {
      pds->SetPartition(pds->GetNumberOfPartitions(), all[i]);
    }
  }
  for (int r = 0; r < Size; ++r)
  {
    for (size_t i = 0; i < all.size(); ++i)
    {
      if (all[i] && static_cast<int>(i % static_cast<size_t>(Size)) == r)
      {
        expected.push_back(Signature(all[i]));
      }
    }
  }
  return pds;
}

std::string ItemName(size_t i)
{
  return std::string("item") + static_cast<char>('a' + i);
}

/// Write \c c for data-set \c kind; \c expected gets, per step and item,
/// the signatures the reader should return.
void Write(const std::string& filename,
           const std::string& kind,
           const Case& c,
           bool collection,
           std::vector<std::vector<std::vector<std::string>>>& expected)
{
#if FIDES_USE_MPI
  fides::io::FidesDataSetWriter writer(filename, MPI_COMM_WORLD, c.Engine);
#else
  fides::io::FidesDataSetWriter writer(filename, c.Engine);
#endif
  const size_t numItems = collection ? c.Items.size() : 1;
  const size_t numSteps = c.Items[0].size();
  expected.assign(numSteps, std::vector<std::vector<std::string>>(numItems));
  for (size_t s = 0; s < numSteps; ++s)
  {
    writer.BeginStep();
    if (collection)
    {
      vtkNew<vtkPartitionedDataSetCollection> pdc;
      for (size_t i = 0; i < numItems; ++i)
      {
        auto pds = RankPartitions(kind, c.Items[i][s], expected[s][i]);
        pdc->SetPartitionedDataSet(static_cast<unsigned int>(i), pds);
        pdc->GetMetaData(static_cast<unsigned int>(i))
          ->Set(vtkCompositeDataSet::NAME(), ItemName(i).c_str());
      }
      writer.WriteCollection(pdc);
    }
    else
    {
      writer.Write(RankPartitions(kind, c.Items[0][s], expected[s][0]));
    }
    writer.EndStep();
  }
  writer.Close();
}

bool ReadBack(const std::string& filename,
              bool collection,
              const std::vector<std::vector<std::vector<std::string>>>& expected,
              const std::string& label)
{
#if FIDES_USE_MPI
  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, true, MPI_COMM_SELF);
#else
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile, true);
#endif
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  fides::metadata::MetaData selections;
  bool ok = true;
  for (size_t s = 0; s < expected.size(); ++s)
  {
    if (!Check(reader.PrepareNextStep(paths) == fides::StepStatus::OK,
               label + ": step " + std::to_string(s) + " not ready"))
    {
      return false;
    }
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    for (size_t i = 0; i < expected[s].size(); ++i)
    {
      vtkPartitionedDataSet* pds = nullptr;
      vtkSmartPointer<vtkPartitionedDataSet> single;
      vtkSmartPointer<vtkPartitionedDataSetCollection> pdc;
      if (collection)
      {
        pdc = fides::GetAsVTKPDC(*container);
        pds = pdc->GetPartitionedDataSet(static_cast<unsigned int>(i));
      }
      else
      {
        single = fides::GetAsVTKPDS(*container);
        pds = single;
      }
      const std::string where = label + ": step " + std::to_string(s) + ", item " + ItemName(i);
      const auto& want = expected[s][i];
      const size_t n = pds ? pds->GetNumberOfPartitions() : 0;
      if (!Check(n == want.size(),
                 where + ": " + std::to_string(n) + " partitions, expected " +
                   std::to_string(want.size())))
      {
        ok = false;
        continue;
      }
      for (size_t p = 0; p < n; ++p)
      {
        const std::string got = Signature(pds->GetPartitionAsDataObject(static_cast<unsigned>(p)));
        ok = Check(got == want[p],
                   where + ", partition " + std::to_string(p) + ":\n  got  " + got + "\n  want " +
                     want[p]) &&
          ok;
      }
    }
  }
  return ok;
}

bool RunCase(const Case& c, const std::string& kind, bool collection)
{
  const std::string label = c.Name + " (" + kind + (collection ? ", collection" : "") + ", " +
    c.Engine + ", np " + std::to_string(Size) + ")";
  const std::string filename = "test-vtk-write-fields-" + c.Name + "-" + kind +
    (collection ? "-pdc" : "") + "-" + c.Engine + "-np" + std::to_string(Size) + ".bp";
  if (Rank == 0)
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
  }
  Barrier();

  std::vector<std::vector<std::vector<std::string>>> expected;
  std::string error;
  try
  {
    Write(filename, kind, c, collection, expected);
  }
  catch (const std::exception& e)
  {
    error = e.what();
  }
  Barrier();

  bool ok = true;
  if (c.Error.empty())
  {
    ok = Check(error.empty(), label + ": unexpected error: " + error);
    if (ok && Rank == 0)
    {
      try
      {
        ok = ReadBack(filename, collection, expected, label);
      }
      catch (const std::exception& e)
      {
        ok = Check(false, label + ": read failed: " + e.what());
      }
    }
  }
  else
  {
    // Every rank must throw, or the others would wait in a collective call.
    ok = Check(error.find(c.Error) != std::string::npos,
               label + ": expected an error mentioning '" + c.Error + "', got '" + error + "'");
  }
  return AllRanks(ok);
}

std::vector<Case> Cases()
{
  const std::string notOnAll = "Use BP5, or put the field on every partition";
  const std::string conflict = "must have the same element type and number of components";
  PartSpec floatPF = Part();
  floatPF.PointFieldAsFloat = true;
  PartSpec vectorPF = Part();
  vectorPF.PointFieldAsVector = true;
  PartSpec cellPF = Part();
  cellPF.PointFieldOnCells = true;

  std::vector<Case> cases;
  // Same fields everywhere, over two steps.
  cases.push_back({ "same", { { { Part(), Part(), Part() }, { Part(), Part(), Part() } } }, "" });
  // A vector field, the same everywhere.
  cases.push_back({ "vector", { { { vectorPF, vectorPF }, { vectorPF, vectorPF } } }, "" });
  // A field dropped from every partition reads back as absent.
  cases.push_back(
    { "dropped-everywhere", { { { Part(), Part() }, { Part(false), Part(false) } } }, "" });
  // Fields dropped from every partition with "cf" kept and the other way round.
  cases.push_back({ "dropped-both-ways",
                    { { { Part(), Part() },
                        { Part(false), Part(false) },
                        { Part(true, false), Part(true, false) } } },
                    "" });
  // The first partition has no data in the first step: the fields come
  // from the others, and its rank writes them later. With 3 ranks or more,
  // rank 0 then has no data at all; it defines the variables as the other
  // ranks do, and its partition reads back with its points and fields.
  cases.push_back({ "first-partition-empty",
                    { { { NoPart(), Part(), Part() }, { Part(), Part(), Part() } } },
                    "" });
  // As above with float coordinates, which a rank without partitions in the
  // first step must define as the others do (it used to define double ones,
  // and its later coordinates were dropped).
  PartSpec floatPart = Part();
  floatPart.FloatPoints = true;
  cases.push_back({ "first-partition-empty-float",
                    { { { NoPart(), floatPart, floatPart },
                        { floatPart, floatPart, floatPart },
                        { floatPart, floatPart, floatPart } } },
                    "",
                    "BP5",
                    true });
  // Coordinates of different element types cannot share one variable: in
  // one step on one rank (between its partitions), or on two ranks, and,
  // with three steps, against the first step on every number of ranks.
  PartSpec floatPoints = Part();
  floatPoints.FloatPoints = true;
  cases.push_back({ "mixed-point-types",
                    { { { Part(), Part() }, { Part(), floatPoints } } },
                    "must use the same element type",
                    "BP5",
                    true });
  cases.push_back({ "point-type-changed-later",
                    { { { Part(), Part() }, { floatPoints, floatPoints } } },
                    "in the first step written",
                    "BP5",
                    true });
  // A field missing from some partitions, in the first step or a later
  // one: those partitions read back without it on BP5, and the write is
  // refused on BP4, which cannot read back the empty blocks this needs. A
  // point field and a cell field with one name are two fields, so "pf" on
  // the cells of one partition and on the points of the others is both.
  const std::vector<Case> partial{
    { "missing-first-step-last", { { { Part(), Part(), Part(false) } } }, "" },
    { "missing-first-step-first", { { { Part(false), Part(), Part() } } }, "" },
    { "missing-later-step", { { { Part(), Part() }, { Part(false), Part() } } }, "" },
    { "cell-field-missing", { { { Part(), Part() }, { Part(), Part(true, false) } } }, "" },
    { "missing-alternating",
      { { { Part(true, false), Part(false, true) }, { Part(false, true), Part(true, false) } } },
      "" },
    { "association-differs", { { { Part(), Part(), cellPF } } }, "" },
  };
  for (Case c : partial)
  {
    cases.push_back(c);
    c.Engine = "BP4";
    c.Error = notOnAll;
    cases.push_back(c);
  }
  // A field that was not in the first step.
  cases.push_back({ "added-later",
                    { { { Part(false), Part(false) }, { Part(), Part() } } },
                    "was not in the first step written" });
  // A field defined differently by two partitions.
  cases.push_back({ "conflicting-type", { { { Part(), Part(), floatPF } } }, conflict });
  cases.push_back({ "conflicting-components", { { { Part(), vectorPF } } }, conflict });
  // A field that changes between steps.
  cases.push_back({ "changed-later",
                    { { { Part(), Part() }, { Part(), floatPF } } },
                    "in the first step written. A field cannot change between steps" });
  return cases;
}

/// Collection items agree on their fields independently.
std::vector<Case> CollectionCases()
{
  std::vector<Case> cases;
  // Each item has its own fields; they stay with their item in later steps.
  cases.push_back(
    { "items-own-fields",
      { { { Part(true, false), Part(true, false) }, { Part(true, false), Part(true, false) } },
        { { Part(false, true), Part(false, true) }, { Part(false, true), Part(false, true) } } },
      "" });
  // A field missing from a partition of the second item only.
  Case missing{ "item-missing-field",
                { { { Part(), Part() }, { Part(), Part() } },
                  { { Part(), Part() }, { Part(), Part(false) } } },
                "" };
  cases.push_back(missing);
  missing.Engine = "BP4";
  missing.Error = "Collection item 'itemb': the point field 'pf'";
  cases.push_back(missing);
  // A field may have different definitions in different items.
  PartSpec floatPF = Part();
  floatPF.PointFieldAsFloat = true;
  cases.push_back({ "items-differ",
                    { { { Part(), Part() }, { Part(), Part() } },
                      { { floatPF, floatPF }, { floatPF, floatPF } } },
                    "" });
  return cases;
}

/// Partitions with points but no cells (unstructured grids and poly data)
/// put empty blocks of the cell variables and cell fields; partial fields
/// put empty blocks too.
std::vector<Case> NoCellsCases(const std::string& kind)
{
  PartSpec noCells = Part();
  noCells.NoCells = true;
  PartSpec noCellsNoPF = noCells;
  noCellsNoPF.PointField = false;
  std::vector<Case> cases;
  cases.push_back({ "no-cells", { { { noCells, Part() }, { Part(), noCells } } }, "" });
  cases.push_back(
    { "no-cells-partial", { { { noCellsNoPF, Part(true, false) }, { Part(), noCells } } }, "" });
  if (kind == "unstructured")
  {
    // The first step has no cells anywhere, but its empty cell field
    // defines the field for later steps. (Poly data cannot gain a cell kind
    // after the first step.)
    cases.push_back(
      { "no-cells-first-step", { { { noCells, noCells }, { Part(), Part() } } }, "" });
  }
  return cases;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &Rank);
  MPI_Comm_size(MPI_COMM_WORLD, &Size);
#endif
  (void)argc;
  (void)argv;

  bool ok = true;
  for (const std::string kind : { "image", "structured", "unstructured", "polydata" })
  {
    for (const auto& c : Cases())
    {
      if (c.NeedsExplicitPoints && kind == "image")
      {
        continue;
      }
      ok = RunCase(c, kind, false) && ok;
      ok = RunCase(c, kind, true) && ok;
    }
  }
  for (const std::string kind : { "unstructured", "polydata" })
  {
    for (const auto& c : NoCellsCases(kind))
    {
      ok = RunCase(c, kind, false) && ok;
      ok = RunCase(c, kind, true) && ok;
    }
  }
  for (const auto& c : CollectionCases())
  {
    ok = RunCase(c, "unstructured", true) && ok;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  if (Rank == 0)
  {
    std::cout << (ok ? "All field write tests passed." : "Field write tests FAILED.") << std::endl;
  }
  return ok ? 0 : 1;
}
