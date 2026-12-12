// Fields that differ between the partitions, MPI ranks and steps of a
// data-set write. The reader pairs the blocks of a field with the
// partitions by position, so the writer agrees on the fields in the first
// step, refuses fields that are added or changed later, and puts an empty
// block of a field for each partition without it (BP5; other engines refuse
// such a step). Runs serially
// and under MPI (partition i of a step goes to rank i % size), for each
// data-set type, as a partitioned dataset and as a collection item. The
// partitions are built in the IR (docs/dev/ir.md) and written with
// fides::io::DataSetWriter; what is read back is compared, partition by
// partition, with the signature (irtest::Signature) of what was written.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#include <conduit.hpp>

#include <algorithm>
#include <functional>
#include <iostream>
#include <memory>
#include <string>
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

using irtest::AllRanks;
using irtest::Barrier;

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

template <typename T>
std::vector<T> Converted(const std::vector<double>& values)
{
  return std::vector<T>(values.begin(), values.end());
}

/// Add the points and cells of a partition of data-set \c kind, as the IR
/// of the VTK data set it stands for: "image" a uniform grid of 3x3x2
/// points, "structured" a curvilinear grid of 3x2x2 points, "unstructured"
/// ten points with three tetrahedra as explicit cells, "polydata" the same
/// points with three triangles as polydata polys. Returns the number of
/// points and cells.
std::pair<size_t, size_t> BuildGeometry(fides::OutputBuilder& b,
                                        conduit::Node& part,
                                        const std::string& kind,
                                        double offset,
                                        bool noCells,
                                        bool floatPoints)
{
  if (kind == "image")
  {
    irtest::SetUniform(b, part, { 3, 3, 2 }, { offset, 0.0, 0.0 }, { 1.0, 1.0, 1.0 });
    return { 18, 4 };
  }
  std::vector<double> points;
  auto setPoints = [&]() {
    if (floatPoints)
    {
      irtest::SetExplicitPoints(b, part, Converted<float>(points));
    }
    else
    {
      irtest::SetExplicitPoints(b, part, points);
    }
  };
  if (kind == "structured")
  {
    for (int k = 0; k < 2; ++k)
    {
      for (int j = 0; j < 2; ++j)
      {
        for (int i = 0; i < 3; ++i)
        {
          points.insert(points.end(), { offset + i, static_cast<double>(j), k + 0.1 * i });
        }
      }
    }
    setPoints();
    part["cell_set/type"] = "structured";
    const int64_t dims[3] = { 3, 2, 2 };
    const int64_t start[3] = { 0, 0, 0 };
    part["cell_set/dims"].set(dims, 3);
    part["cell_set/start"].set(start, 3);
    return { 12, 2 };
  }
  for (int i = 0; i < 5; ++i)
  {
    points.insert(points.end(), { offset + i, 0.5 * i, 0.0 });
    points.insert(points.end(), { offset + i, 0.5 * i + 1.0, 1.0 });
  }
  setPoints();
  std::vector<irtest::Cell> cells;
  for (int64_t c = 0; c < (noCells ? 0 : 3); ++c)
  {
    if (kind == "unstructured")
    {
      cells.push_back(
        { static_cast<int>(fides::CellShape::Tetra), { 2 * c, 2 * c + 1, 2 * c + 2, 2 * c + 3 } });
    }
    else
    {
      cells.push_back(
        { static_cast<int>(fides::CellShape::Triangle), { 2 * c, 2 * c + 1, 2 * c + 2 } });
    }
  }
  if (kind == "unstructured")
  {
    irtest::SetExplicitCells(b, part, cells);
  }
  else
  {
    irtest::SetPolyDataCells(b, part, cells);
  }
  return { 10, cells.size() };
}

void Build(fides::OutputBuilder& b,
           conduit::Node& item,
           const std::string& kind,
           const PartSpec& spec,
           double offset)
{
  conduit::Node& part = b.AddPartition(item);
  const auto [numPoints, numCells] =
    BuildGeometry(b, part, kind, offset, spec.NoCells, spec.FloatPoints);
  if (spec.PointField)
  {
    const size_t n = spec.PointFieldOnCells ? numCells : numPoints;
    const int components = spec.PointFieldAsVector ? 3 : 1;
    std::vector<double> values;
    for (size_t i = 0; i < n; ++i)
    {
      for (int c = 0; c < components; ++c)
      {
        values.push_back(10.0 * offset + static_cast<double>(i) + 0.25 * c);
      }
    }
    const auto association =
      spec.PointFieldOnCells ? fides::FieldAssociation::Cells : fides::FieldAssociation::Points;
    if (spec.PointFieldAsFloat)
    {
      irtest::AddField(b, part, "pf", association, Converted<float>(values), components);
    }
    else
    {
      irtest::AddField(b, part, "pf", association, values, components);
    }
  }
  if (spec.CellField)
  {
    std::vector<double> values;
    for (size_t i = 0; i < numCells; ++i)
    {
      values.push_back(100.0 + 7.0 * offset + static_cast<double>(i));
    }
    // Without cells, a typed empty array (the cell field of a partition
    // without cells).
    irtest::AddField(b, part, "cf", fides::FieldAssociation::Cells, values);
  }
}

struct Case
{
  std::string Name;
  std::vector<ItemSteps> Items; // a partitioned dataset uses only the first
  std::string Error;            // expected error, empty when the write succeeds
  std::string Engine = "BP5";
  bool NeedsExplicitPoints = false; // not for vtkImageData
};

/// Add this rank's partitions of one step of an item to \c item, and the
/// signatures of all partitions in the order the reader returns them (rank
/// order) to \c expected.
void RankPartitions(fides::OutputBuilder& b,
                    conduit::Node& item,
                    const std::string& kind,
                    const std::vector<PartSpec>& specs,
                    std::vector<std::string>& expected)
{
  // Every partition, to take the signatures from.
  fides::OutputBuilder all;
  conduit::Node& allItem = all.AddItem();
  std::vector<conduit::index_t> index(specs.size(), -1);
  for (size_t i = 0; i < specs.size(); ++i)
  {
    if (specs[i].Exists)
    {
      index[i] = irtest::Partitions(allItem).number_of_children();
      Build(all, allItem, kind, specs[i], 10.0 * static_cast<double>(i));
      if (static_cast<int>(i % static_cast<size_t>(Size)) == Rank)
      {
        Build(b, item, kind, specs[i], 10.0 * static_cast<double>(i));
      }
    }
  }
  for (int r = 0; r < Size; ++r)
  {
    for (size_t i = 0; i < specs.size(); ++i)
    {
      if (index[i] >= 0 && static_cast<int>(i % static_cast<size_t>(Size)) == r)
      {
        expected.push_back(irtest::Signature(all, allItem["partitions"][index[i]]));
      }
    }
  }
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
  auto writer = irtest::MakeWriter(filename, c.Engine);
  const size_t numItems = collection ? c.Items.size() : 1;
  const size_t numSteps = c.Items[0].size();
  expected.assign(numSteps, std::vector<std::vector<std::string>>(numItems));
  for (size_t s = 0; s < numSteps; ++s)
  {
    writer->BeginStep();
    fides::OutputBuilder b;
    for (size_t i = 0; i < numItems; ++i)
    {
      conduit::Node& item = irtest::AddItem(b, collection ? ItemName(i) : "");
      RankPartitions(b, item, kind, c.Items[i][s], expected[s][i]);
    }
    writer->Write(b);
    writer->EndStep();
  }
  writer->Close();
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
    auto ir = reader.ReadDataSet(paths, selections);
    const conduit::Node& items = irtest::Items(*ir);
    if (!Check(static_cast<size_t>(items.number_of_children()) == expected[s].size(),
               label + ": step " + std::to_string(s) + ": " +
                 std::to_string(items.number_of_children()) + " items, expected " +
                 std::to_string(expected[s].size())))
    {
      ok = false;
      continue;
    }
    for (size_t i = 0; i < expected[s].size(); ++i)
    {
      const conduit::Node& item = items[static_cast<conduit::index_t>(i)];
      const std::string where = label + ": step " + std::to_string(s) + ", item " + ItemName(i);
      if (collection)
      {
        ok = Check(irtest::ItemName(item) == ItemName(i),
                   where + ": read back as '" + irtest::ItemName(item) + "'") &&
          ok;
      }
      const auto& want = expected[s][i];
      const conduit::Node& parts = irtest::Partitions(item);
      const auto n = static_cast<size_t>(parts.number_of_children());
      if (!Check(n == want.size(),
                 where + ": " + std::to_string(n) + " partitions, expected " +
                   std::to_string(want.size())))
      {
        ok = false;
        continue;
      }
      for (size_t p = 0; p < n; ++p)
      {
        const std::string got = irtest::Signature(*ir, parts[static_cast<conduit::index_t>(p)]);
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
  const std::string filename = "test-write-fields-" + c.Name + "-" + kind +
    (collection ? "-pdc" : "") + "-" + c.Engine + "-np" + std::to_string(Size) + ".bp";
  irtest::RemoveBPOnRank0(filename);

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
#endif
  Rank = irtest::Rank();
  Size = irtest::Size();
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
