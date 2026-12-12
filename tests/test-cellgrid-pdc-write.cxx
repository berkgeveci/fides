//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round trips of cell_grid items inside a collection, written from IRs
// built by hand with fides::io::DataSetWriter and read back with
// DataSetReader, by streaming and by random access. Cell-grid items share
// the file-scope (unprefixed) ADIOS2 attributes describing their structure
// and keep their variables under the item name; each item's schema entry
// lists its own cell types. Covers items with the same and with different
// cell types and attributes, a collection mixing a data-set item with
// cell-grid items and an assembly, several steps, item kinds, static
// attributes, field selection, the partitions VTK gives for grids made by
// vtkUnstructuredGridToCellGrid (an item of one cell type next to an item
// with two, whose arrays the cell types share and which are named after
// each cell type using them), block selections on items with different
// partition counts (shared and per item, with DATASET_BLOCK_SELECTION), and
// the collections the writer refuses (see the write rules in
// fides/internal/FidesWriter.h). Runs serially, also in a build without MPI;
// test-write-step-rules and test-cellgrid-write-mpi cover the same rules on
// several ranks.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/FidesWriter.h>
#include <fides/internal/PartitionInfo.h>
#include <fides/internal/WriterPartition.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <adios2.h>
#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace
{

using cgir::Check;
using cgir::RemoveBP;
using cgir::WrapVec;

/// One item of a collection: cell-grid partitions (one option set each),
/// or uniform-grid partitions (one density base each), or none.
struct ItemSpec
{
  std::string Name;
  std::vector<cgir::CellGridOptions> Grids{};
  std::vector<double> Images{};
};

using Collection = std::vector<ItemSpec>;

/// One 3x3x3 uniform partition with the point field "density" = base + i.
void AddImage(fides::OutputBuilder& b, conduit::Node& item, double base)
{
  conduit::Node& part = b.AddPartition(item);
  const int64_t dims[3] = { 3, 3, 3 };
  const double origin[3] = { 0.0, 0.0, 0.0 };
  const double spacing[3] = { 0.1, 0.1, 0.1 };
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set(dims, 3);
  part["coordinate_system/origin"].set(origin, 3);
  part["coordinate_system/spacing"].set(spacing, 3);
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims, 3);
  std::vector<double> density(27);
  for (int i = 0; i < 27; ++i)
  {
    density[static_cast<size_t>(i)] = base + i;
  }
  conduit::Node& field = part["fields"].append();
  field["name"] = "density";
  field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
  b.BindBuffer(field, "values", WrapVec(std::move(density)));
}

void AddItems(fides::OutputBuilder& b, const Collection& items)
{
  for (const auto& spec : items)
  {
    conduit::Node& item = cgir::AddItem(b, spec.Name);
    item["partitions"].set(conduit::DataType::list());
    for (const auto& o : spec.Grids)
    {
      cgir::AddCellGridPartition(b, item, o);
    }
    for (const double base : spec.Images)
    {
      AddImage(b, item, base);
    }
  }
}

cgir::CellGridOptions Grid(double offset,
                           const std::vector<std::string>& cellTypes = { "vtkDGHex" },
                           const std::vector<std::string>& scalars = { "scalar0" })
{
  cgir::CellGridOptions o;
  o.Offset = offset;
  o.CellTypes = cellTypes;
  o.Scalars = scalars;
  return o;
}

/// How a test writes its steps.
struct WriteOptions
{
  std::string Engine = "BP5";
  /// Step i gets the time 0.5 * i.
  bool WithTime = true;
  std::set<std::string> StaticAttributes;
  /// SetWriteFields, when not empty.
  std::set<std::string> Fields;
};

using StepBuilder = std::function<void(fides::OutputBuilder&)>;

StepBuilder Items(const Collection& items)
{
  return [items](fides::OutputBuilder& b) { AddItems(b, items); };
}

/// Write one collection per step. Returns the error of each step, empty
/// for a step written; a refused step must leave no step open, and is not
/// followed by EndStep.
std::vector<std::string> WriteSteps(const std::string& filename,
                                    const std::vector<StepBuilder>& steps,
                                    const WriteOptions& options = WriteOptions())
{
  RemoveBP(filename);
  std::vector<std::string> errors;
  fides::io::DataSetWriter writer(filename, options.Engine);
  writer.SetStaticCellAttributes(options.StaticAttributes);
  if (!options.Fields.empty())
  {
    writer.SetWriteFields(options.Fields);
  }
  for (size_t step = 0; step < steps.size(); ++step)
  {
    std::string error;
    try
    {
      fides::OutputBuilder b;
      steps[step](b);
      writer.BeginStep();
      if (options.WithTime)
      {
        writer.SetCurrentTime(0.5 * static_cast<double>(step));
      }
      writer.Write(b);
      writer.EndStep();
    }
    catch (const std::exception& e)
    {
      error = e.what();
      if (error.empty())
      {
        error = "(empty error message)";
      }
      if (writer.IsStepOpen())
      {
        error += " [and the refused step is still open]";
      }
    }
    errors.push_back(error);
  }
  writer.Close();
  return errors;
}

std::vector<std::string> WriteSteps(const std::string& filename,
                                    const std::vector<Collection>& steps,
                                    const WriteOptions& options = WriteOptions())
{
  std::vector<StepBuilder> builders;
  builders.reserve(steps.size());
  for (const auto& step : steps)
  {
    builders.push_back(Items(step));
  }
  return WriteSteps(filename, builders, options);
}

/// Check the errors WriteSteps returned against \c refused: per step, the
/// text the error must contain, or empty for a step that must be written.
bool CheckErrors(const std::vector<std::string>& errors,
                 const std::vector<std::string>& refused,
                 const std::string& label)
{
  bool ok = true;
  for (size_t step = 0; step < errors.size(); ++step)
  {
    const std::string expected = step < refused.size() ? refused[step] : std::string();
    const std::string where = label + ": step " + std::to_string(step);
    if (expected.empty())
    {
      ok = Check(errors[step].empty(), where + ": write threw: " + errors[step]) && ok;
    }
    else
    {
      ok = Check(errors[step].find(expected) != std::string::npos &&
                   errors[step].find("still open") == std::string::npos,
                 where + ": expected a refusal mentioning '" + expected + "', got '" +
                   errors[step] + "'") &&
        ok;
    }
  }
  return ok;
}

/// What an item must read back with in a step: cell grids (one option set
/// per partition) or images (one density base per partition).
struct Expected
{
  std::string Name;
  std::vector<cgir::CellGridOptions> Grids{};
  std::vector<double> Images{};
  /// The x offset of the points of every cell grid, when it is not the
  /// option's Offset (a static shape, or static scalars).
  std::optional<double> PointOffset{};
};

using ExpectedStep = std::vector<Expected>;

bool CheckImage(const fides::OutputBuilder& ir, const conduit::Node& part, double base)
{
  if (!part.has_path("coordinate_system/type") ||
      part["coordinate_system/type"].as_string() != "uniform" || !part.has_child("fields"))
  {
    return false;
  }
  const conduit::Node* d = cgir::FindNamed(part["fields"], "name", "density");
  const auto values = d ? cgir::Values(ir, *d, "values") : std::vector<double>{};
  return values.size() == 27 && std::abs(values[26] - (base + 26.0)) < 1e-12;
}

bool CheckItems(const fides::OutputBuilder& ir,
                const ExpectedStep& expected,
                const std::string& label)
{
  const conduit::Node& items = cgir::Items(ir);
  if (!Check(items.number_of_children() == static_cast<conduit::index_t>(expected.size()),
             label + ": expected " + std::to_string(expected.size()) + " items, got " +
               std::to_string(items.number_of_children())))
  {
    return false;
  }
  bool ok = true;
  for (size_t i = 0; i < expected.size(); ++i)
  {
    const Expected& e = expected[i];
    const conduit::Node& item = items[static_cast<conduit::index_t>(i)];
    const std::string where = label + " item '" + e.Name + "'";
    const std::string name = item.has_child("name") ? item["name"].as_string() : "";
    ok = Check(e.Name == name, where + ": read back as '" + name + "'") && ok;
    const size_t count = e.Grids.size() + e.Images.size();
    const auto got = static_cast<size_t>(cgir::NumberOfPartitions(item));
    if (!Check(got == count,
               where + ": expected " + std::to_string(count) + " partitions, got " +
                 std::to_string(got)))
    {
      ok = false;
      continue;
    }
    for (size_t p = 0; p < e.Grids.size(); ++p)
    {
      ok = cgir::CheckCellGrid(ir,
                               item["partitions"][static_cast<conduit::index_t>(p)],
                               e.Grids[p],
                               where + " partition " + std::to_string(p),
                               e.PointOffset) &&
        ok;
    }
    for (size_t p = 0; p < e.Images.size(); ++p)
    {
      ok = Check(CheckImage(ir, item["partitions"][static_cast<conduit::index_t>(p)], e.Images[p]),
                 where + " partition " + std::to_string(p) + ": not the image written") &&
        ok;
    }
  }
  return ok;
}

/// Read \c filename back, by streaming and by random access: it must hold
/// exactly the steps of \c expected, with the times \c times (none when
/// empty). For a file of one step, also check the block count ReadMetaData
/// reports for each item.
bool ReadBack(const std::string& filename,
              const std::vector<ExpectedStep>& expected,
              const std::vector<double>& times,
              const std::string& label)
{
  bool ok = true;
  try
  {
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
    fides::metadata::MetaData selections;
    for (size_t i = 0; i <= expected.size(); ++i)
    {
      const auto status = reader.PrepareNextStep(cgir::Paths(filename));
      if (i == expected.size())
      {
        ok = Check(status == fides::StepStatus::EndOfStream,
                   label + ": stream: more steps than the " + std::to_string(expected.size()) +
                     " expected") &&
          ok;
        break;
      }
      const std::string where = label + ": stream step " + std::to_string(i);
      if (!Check(status == fides::StepStatus::OK, where + ": missing"))
      {
        return false;
      }
      if (!times.empty())
      {
        auto md = reader.ReadMetaData(cgir::Paths(filename));
        ok = Check(md.Has(fides::keys::TIME_VALUE()) &&
                     md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data == times[i],
                   where + ": wrong or no time") &&
          ok;
      }
      auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
      ok = CheckItems(*ir, expected[i], where) && ok;
    }
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": stream: threw " + e.what());
  }
  try
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    auto md = reader.ReadMetaData(cgir::Paths(filename));
    const size_t n = md.Has(fides::keys::NUMBER_OF_STEPS())
      ? md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems
      : 0;
    ok = Check(n == expected.size(),
               label + ": random: " + std::to_string(n) + " steps, expected " +
                 std::to_string(expected.size())) &&
      ok;
    if (!times.empty())
    {
      ok = Check(md.Has(fides::keys::TIME_ARRAY()) &&
                   md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data == times,
                 label + ": random: wrong or no time array") &&
        ok;
    }
    for (size_t i = 0; i < expected.size() && i < n; ++i)
    {
      fides::io::DataSetReader r(filename, fides::io::DataSetReader::DataModelInput::BPFile);
      auto m = r.ReadMetaData(cgir::Paths(filename));
      m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(i));
      auto ir = r.ReadDataSet(cgir::Paths(filename), m);
      ok = CheckItems(*ir, expected[i], label + ": random step " + std::to_string(i)) && ok;
    }
    if (expected.size() == 1)
    {
      for (const auto& e : expected[0])
      {
        const size_t blocks = cgir::NumberOfBlocks(filename, e.Name);
        const size_t count = e.Grids.size() + e.Images.size();
        ok = Check(blocks == count,
                   label + ": item '" + e.Name + "': ReadMetaData reports " +
                     std::to_string(blocks) + " blocks, expected " + std::to_string(count)) &&
          ok;
      }
    }
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": random: threw " + e.what());
  }
  return ok;
}

/// The times WriteSteps gives the steps that were written.
std::vector<double> WrittenTimes(const std::vector<std::string>& errors)
{
  std::vector<double> times;
  for (size_t step = 0; step < errors.size(); ++step)
  {
    if (errors[step].empty())
    {
      times.push_back(0.5 * static_cast<double>(step));
    }
  }
  return times;
}

/// Names of the ADIOS2 variables in \c filename.
std::vector<std::string> VariableNames(const std::string& filename)
{
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("inspect");
  auto engine = io.Open(filename, adios2::Mode::ReadRandomAccess);
  std::vector<std::string> names;
  for (const auto& v : io.AvailableVariables())
  {
    names.push_back(v.first);
  }
  engine.Close();
  return names;
}

/// The values of the string attribute \c name in \c filename.
std::vector<std::string> StringAttribute(const std::string& filename, const std::string& name)
{
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("inspect");
  auto engine = io.Open(filename, adios2::Mode::ReadRandomAccess);
  std::vector<std::string> values;
  auto attr = io.InquireAttribute<std::string>(name);
  if (attr)
  {
    values = attr.Data();
  }
  engine.Close();
  return values;
}

bool HasVariable(const std::vector<std::string>& names, const std::string& name)
{
  return std::find(names.begin(), names.end(), name) != names.end();
}

bool Report(bool ok, const std::string& name)
{
  std::cout << (ok ? "passed: " : "FAILED: ") << name << std::endl;
  return ok;
}

/// Read a whole file, or only some of its items.
std::shared_ptr<fides::OutputBuilder> Read(const std::string& filename,
                                           const std::vector<std::string>& items = {})
{
  return cgir::ReadIR(filename, items);
}

/// Two items with the same cell type and attributes but different data and
/// partition counts: they share every attribute, and each keeps its
/// variables under its own name. Each item can be read alone.
bool TestSameStructure()
{
  const std::string filename = "test-cellgrid-pdc-same.bp";
  cgir::CellGridOptions a0 = Grid(0.0);
  cgir::CellGridOptions a1 = Grid(10.0);
  cgir::CellGridOptions b0 = Grid(100.0);
  b0.CellsPerType = 3;
  auto errors = WriteSteps(
    filename, std::vector<Collection>{ { { "left", { a0, a1 }, {} }, { "right", { b0 }, {} } } });
  bool ok = CheckErrors(errors, {}, "same structure");
  ok = ReadBack(filename,
                { { { "left", { a0, a1 } }, { "right", { b0 } } } },
                WrittenTimes(errors),
                "same structure") &&
    ok;

  const auto vars = VariableNames(filename);
  ok =
    Check(HasVariable(vars, "left/coordinates/dg points") &&
            HasVariable(vars, "right/coordinates/dg points") &&
            HasVariable(vars, "right/scalar0/vtkDGHex") && HasVariable(vars, "left/vtkDGHex/conn"),
          "same structure: item variables are not prefixed by the item name") &&
    ok;
  ok = Check(!HasVariable(vars, "coordinates/dg points"),
             "same structure: found an unprefixed variable") &&
    ok;
  ok = Check(StringAttribute(filename, "cell_types") == std::vector<std::string>{ "vtkDGHex" },
             "same structure: cell_types must list vtkDGHex once") &&
    ok;

  // Each item can also be read on its own (DATASET_SELECTION).
  for (const auto& [name, opts] :
       std::vector<std::pair<std::string, std::vector<cgir::CellGridOptions>>>{
         { "right", { b0 } }, { "left", { a0, a1 } } })
  {
    try
    {
      auto ir = Read(filename, { name });
      ok = CheckItems(*ir, { { name, opts } }, "same structure: selecting '" + name + "'") && ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, "same structure: selecting '" + name + "' threw " + e.what());
    }
  }
  RemoveBP(filename);
  return Report(ok, "TestSameStructure");
}

/// Items with different cell types and different attributes: the file's
/// cell_types is the union, and each item's cell_types filter keeps the
/// other items' cell types out of it.
bool TestDifferentStructures()
{
  const std::string filename = "test-cellgrid-pdc-different.bp";
  const auto hexes = Grid(0.0, { "vtkDGHex" }, { "scalar0" });
  const auto tets = Grid(50.0, { "vtkDGTet" }, { "temperature" });
  const auto both = Grid(200.0, { "vtkDGHex", "vtkDGTet" }, { "scalar0" });
  auto errors = WriteSteps(
    filename,
    std::vector<Collection>{
      { { "hexes", { hexes }, {} }, { "tets", { tets, tets }, {} }, { "both", { both }, {} } } });
  bool ok = CheckErrors(errors, {}, "different structures");
  ok = ReadBack(filename,
                { { { "hexes", { hexes } }, { "tets", { tets, tets } }, { "both", { both } } } },
                WrittenTimes(errors),
                "different structures") &&
    ok;
  auto cellTypes = StringAttribute(filename, "cell_types");
  std::sort(cellTypes.begin(), cellTypes.end());
  ok = Check(cellTypes == std::vector<std::string>{ "vtkDGHex", "vtkDGTet" },
             "different structures: cell_types must be the union of the items' cell types") &&
    ok;
  // An item read alone still sees only its own cell types.
  try
  {
    auto ir = Read(filename, { "tets" });
    ok = CheckItems(*ir, { { "tets", { tets, tets } } }, "different structures: 'tets'") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("different structures: selecting 'tets' threw ") + e.what());
  }
  RemoveBP(filename);
  return Report(ok, "TestDifferentStructures");
}

/// A uniform data-set item next to cell-grid items, with an assembly. A
/// cell-grid item without data in the first step is left out of the schema
/// (rule 2), and the assembly loses its references to it but keeps its
/// nodes; in a later step it must stay empty.
bool TestMixedCollection()
{
  const std::string filename = "test-cellgrid-pdc-mixed.bp";
  const auto dg = Grid(0.0, { "vtkDGTet" });
  auto make = [&](bool lateData) -> StepBuilder {
    return [&, lateData](fides::OutputBuilder& b) {
      AddItems(b,
               { { "grid", {}, { 7.0 } },
                 { "dg", { dg }, {} },
                 { "late",
                   lateData ? std::vector<cgir::CellGridOptions>{ Grid(5.0) }
                            : std::vector<cgir::CellGridOptions>{},
                   {} } });
      conduit::Node tree;
      tree["name"] = "root";
      conduit::Node& discretization = tree["children"].append();
      discretization["name"] = "discretization";
      conduit::Node& fv = discretization["children"].append();
      fv["name"] = "finite_volume";
      fv["datasets"].append() = "grid";
      conduit::Node& galerkin = discretization["children"].append();
      galerkin["name"] = "galerkin";
      galerkin["datasets"].append() = "dg";
      galerkin["datasets"].append() = "late";
      conduit::Node& later = discretization["children"].append();
      later["name"] = "later";
      later["datasets"].append() = "late";
      b.SetAssembly(tree);
    };
  };
  auto errors =
    WriteSteps(filename, std::vector<StepBuilder>{ make(false), make(true), make(false) });
  bool ok =
    CheckErrors(errors,
                { "", "Collection item 'late' has data, but had none in the first step written" },
                "mixed");
  const ExpectedStep step{ { "grid", {}, { 7.0 } }, { "dg", { dg } } };
  ok = ReadBack(filename, { step, step }, WrittenTimes(errors), "mixed") && ok;

  try
  {
    auto ir = Read(filename);
    const conduit::Node& root = ir->GetOutputNode();
    if (Check(root.has_path("assembly/children"), "mixed: missing assembly"))
    {
      const conduit::Node* disc =
        cgir::FindNamed(root["assembly/children"], "name", "discretization");
      auto datasets = [&](const std::string& node) {
        std::vector<std::string> out{ "(missing node)" };
        const conduit::Node* n = disc && disc->has_child("children")
          ? cgir::FindNamed((*disc)["children"], "name", node)
          : nullptr;
        if (n)
        {
          out.clear();
          if (n->has_child("datasets"))
          {
            for (conduit::index_t i = 0; i < (*n)["datasets"].number_of_children(); ++i)
            {
              out.push_back((*n)["datasets"][i].as_string());
            }
          }
        }
        return out;
      };
      ok = Check(datasets("finite_volume") == std::vector<std::string>{ "grid" },
                 "mixed: 'finite_volume' does not hold item 'grid' alone") &&
        ok;
      ok = Check(datasets("galerkin") == std::vector<std::string>{ "dg" },
                 "mixed: 'galerkin' does not hold item 'dg' alone") &&
        ok;
      ok = Check(datasets("later").empty(), "mixed: node 'later' is missing or not empty") && ok;
    }
    else
    {
      ok = false;
    }
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("mixed: read threw ") + e.what());
  }
  RemoveBP(filename);
  return Report(ok, "TestMixedCollection");
}

/// Several steps, with time values; the partition counts of the items
/// change between steps (rule 8 allows it without static attributes), and
/// an item is empty in one step (rule 1).
bool TestSteps()
{
  const std::string filename = "test-cellgrid-pdc-steps.bp";
  std::vector<Collection> steps;
  std::vector<ExpectedStep> expected;
  for (int step = 0; step < 3; ++step)
  {
    const auto hex = Grid(10.0 * step);
    const auto tet = Grid(10.0 * step + 1000.0, { "vtkDGTet" });
    std::vector<cgir::CellGridOptions> hexes(static_cast<size_t>(step + 1), hex);
    std::vector<cgir::CellGridOptions> tetsOpts;
    if (step != 1)
    {
      tetsOpts.push_back(tet);
    }
    steps.push_back({ { "hex", hexes, {} }, { "tet", tetsOpts, {} } });
    expected.push_back({ { "hex", hexes }, { "tet", tetsOpts } });
  }
  bool ok = true;
  for (const std::string engine : { "BP4", "BP5" })
  {
    WriteOptions options;
    options.Engine = engine;
    auto errors = WriteSteps(filename, steps, options);
    ok = CheckErrors(errors, {}, "steps " + engine) && ok;
    ok = ReadBack(filename, expected, WrittenTimes(errors), "steps " + engine) && ok;
  }
  RemoveBP(filename);
  return Report(ok, "TestSteps");
}

/// Collections the writer refuses (rule 9: each refusal leaves nothing,
/// and the next step is written; the file holds exactly the steps
/// written).
bool TestErrors()
{
  const std::string filename = "test-cellgrid-pdc-errors.bp";
  bool ok = true;

  // Rule 7: two items with the same attribute on the same cell type,
  // defined differently, cannot share a file. Refused in the first step;
  // the next step, with matching items, becomes the file's first.
  {
    auto order2 = Grid(0.0);
    order2.ShapeOrder = 2;
    const auto a = Grid(0.0);
    const auto b = Grid(20.0);
    auto errors =
      WriteSteps(filename,
                 std::vector<Collection>{ { { "a", { a }, {} }, { "b", { order2 }, {} } },
                                          { { "a", { a }, {} }, { "b", { b }, {} } } });
    ok = CheckErrors(errors,
                     { "WriteCollection: cell-grid items 'a' and 'b' cannot share a file: "
                       "'shape/vtkDGHex/order' is 1 in 'a' but 2 in 'b'" },
                     "errors: conflicting shared attribute") &&
      ok;
    ok = ReadBack(filename,
                  { { { "a", { a } }, { "b", { b } } } },
                  WrittenTimes(errors),
                  "errors: conflicting shared attribute") &&
      ok;
  }

  // Rule 7: 'b' has scalar0 and tets, but scalar0 only on its hexes, so it
  // would read 'a''s description of scalar0 on tets as its own; in both
  // item orders.
  for (const bool aFirst : { true, false })
  {
    const std::string label = std::string("errors: attribute read as part of another item, ") +
      (aFirst ? "a" : "b") + " first";
    const auto tetsOnly = Grid(0.0, { "vtkDGTet" });
    auto both = Grid(100.0, { "vtkDGHex", "vtkDGTet" });
    both.Omit = { { "scalar0", "vtkDGTet" } };
    Collection refused{ { "a", { tetsOnly }, {} }, { "b", { both }, {} } };
    Collection written{ { "a", { tetsOnly }, {} }, { "b", { Grid(100.0) }, {} } };
    ExpectedStep step{ { "a", { tetsOnly } }, { "b", { Grid(100.0) } } };
    if (!aFirst)
    {
      std::swap(refused[0], refused[1]);
      std::swap(written[0], written[1]);
      std::swap(step[0], step[1]);
    }
    auto errors = WriteSteps(filename, std::vector<Collection>{ refused, written });
    ok = CheckErrors(errors,
                     { "cell-grid items 'a' and 'b' cannot share a file: "
                       "'scalar0/vtkDGTet/basis' (from 'a') would be read as part of 'b', "
                       "which does not define it" },
                     label) &&
      ok;
    ok = ReadBack(filename, { step }, WrittenTimes(errors), label) && ok;
  }

  // Rule 7: the partitions of an item must share one structure.
  {
    auto order2 = Grid(10.0);
    order2.ShapeOrder = 2;
    const auto a = Grid(0.0);
    auto errors = WriteSteps(
      filename,
      std::vector<Collection>{ { { "a", { a, order2 }, {} } }, { { "a", { a, a }, {} } } });
    ok = CheckErrors(errors,
                     { "Collection item 'a': partitions 0 and 1 differ: "
                       "'shape/vtkDGHex/order' is 1 vs 2" },
                     "errors: partitions of an item differ") &&
      ok;
    ok = ReadBack(filename,
                  { { { "a", { a, a } } } },
                  WrittenTimes(errors),
                  "errors: partitions of an item differ") &&
      ok;
  }

  // Rule 4: no item has data in the first step (a data-set item without
  // partitions and a cell-grid item without cells both have none). The
  // next step becomes the file's first, and 'a', still without data, is
  // left out of the schema (rule 2).
  {
    auto none = Grid(0.0);
    none.CellsPerType = 0;
    const auto g = Grid(3.0);
    auto errors = WriteSteps(filename,
                             std::vector<Collection>{ { { "a", {}, {} }, { "g", { none }, {} } },
                                                      { { "a", {}, {} }, { "g", { g }, {} } } });
    ok = CheckErrors(errors,
                     { "The collection (no item) has no data on any MPI rank in the first step "
                       "written" },
                     "errors: no item with data in the first step") &&
      ok;
    ok = ReadBack(filename,
                  { { { "g", { g } } } },
                  WrittenTimes(errors),
                  "errors: no item with data in the first step") &&
      ok;
  }

  // Rule 5: an item holds one kind, through DataSetWriter and through the
  // writer engine.
  {
    const auto g = Grid(1.0);
    auto errors = WriteSteps(filename,
                             std::vector<Collection>{ { { "mixed", { Grid(0.0) }, { 0.0 } } },
                                                      { { "mixed", { g }, {} } } });
    ok = CheckErrors(errors,
                     { "DataSetWriter: item 'mixed' mixes data set and cell grid partitions" },
                     "errors: IR item mixing kinds") &&
      ok;
    ok = ReadBack(filename,
                  { { { "mixed", { g } } } },
                  WrittenTimes(errors),
                  "errors: IR item mixing kinds") &&
      ok;

    RemoveBP(filename);
    fides::OutputBuilder cells;
    cgir::AddCellGridItem(cells, "mixed", { Grid(0.0) });
    fides::PartitionInfo data;
    data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
    ok = cgir::Throws(
           [&]() {
             fides::FidesWriter writer(filename);
             fides::CollectionItem item{ "mixed",
                                         { data },
                                         fides::internal::ItemsFromIR(cells).front().CellGrids };
             writer.BeginStep();
             writer.WriteCollection({ item });
             writer.EndStep();
           },
           "Collection item 'mixed' holds both data-set partitions and cell-grid partitions",
           "errors: engine item mixing kinds") &&
      ok;
  }
  RemoveBP(filename);
  return Report(ok, "TestErrors");
}

/// Rule 5: the collection schema names each item a data set or a cell
/// grid, so an item cannot change kind in a later step, in either
/// direction, also after a step without data. Rule 1: an item without
/// partitions, or with only partitions without cells, in a later step
/// keeps its kind and reads back with no partitions.
bool TestItemKindChange()
{
  const std::string filename = "test-cellgrid-pdc-kind-change.bp";
  bool ok = true;
  const auto dg = Grid(0.0);
  auto noCells = Grid(0.0);
  noCells.CellsPerType = 0;

  auto errors = WriteSteps(filename,
                           std::vector<Collection>{ { { "item", { dg }, {} } },
                                                    { { "item", {}, { 0.0 } } },
                                                    { { "item", {}, {} } },
                                                    { { "item", {}, { 0.0 } } },
                                                    { { "item", { noCells }, {} } },
                                                    { { "item", { dg }, {} } } });
  const std::string toDataSets = "Collection item 'item' holds data sets in this step but held "
                                 "cell grids in the first step written";
  ok = CheckErrors(errors, { "", toDataSets, "", toDataSets }, "kind change: cell grid") && ok;
  ok = ReadBack(
         filename,
         { { { "item", { dg } } }, { { "item", {} } }, { { "item", {} } }, { { "item", { dg } } } },
         WrittenTimes(errors),
         "kind change: cell grid") &&
    ok;

  errors = WriteSteps(filename,
                      std::vector<Collection>{ { { "item", {}, { 0.0 } } },
                                               { { "item", { dg }, {} } },
                                               { { "item", {}, {} } },
                                               { { "item", { dg }, {} } },
                                               { { "item", {}, { 1.0 } } } });
  const std::string toCellGrids = "Collection item 'item' holds cell grids in this step but held "
                                  "data sets in the first step written";
  ok = CheckErrors(errors, { "", toCellGrids, "", toCellGrids }, "kind change: data set") && ok;
  ok = ReadBack(filename,
                { { { "item", {}, { 0.0 } } }, { { "item", {} } }, { { "item", {}, { 1.0 } } } },
                WrittenTimes(errors),
                "kind change: data set") &&
    ok;
  RemoveBP(filename);
  return Report(ok, "TestItemKindChange");
}

/// Rule 8, per item: an item with a static attribute keeps the partition
/// count of each rank and cannot be empty in a later step, while an item
/// without one may; the static attributes read back from the first step in
/// later steps, by streaming and by random access.
bool TestStatic()
{
  const std::string filename = "test-cellgrid-pdc-static.bp";
  bool ok = true;
  // "s" has scalar0, which is static; "d" has only "other", so nothing of
  // it is static. Step k has offset 10 * k.
  auto s = [](int step) { return Grid(10.0 * step); };
  auto d = [](int step) { return Grid(10.0 * step + 500.0, { "vtkDGHex" }, { "other" }); };
  WriteOptions options;
  options.StaticAttributes = { "scalar0" };
  for (const std::string engine : { "BP4", "BP5" })
  {
    options.Engine = engine;
    const std::string label = "static " + engine;
    auto errors = WriteSteps(
      filename,
      std::vector<Collection>{ { { "s", { s(0), s(0) }, {} }, { "d", { d(0) }, {} } },
                               // "d" may go empty, "s" may not, nor change its count.
                               { { "s", { s(1), s(1) }, {} }, { "d", {}, {} } },
                               { { "s", {}, {} }, { "d", { d(2) }, {} } },
                               { { "s", { s(3) }, {} }, { "d", { d(3) }, {} } },
                               { { "s", { s(4), s(4) }, {} }, { "d", { d(4), d(4) }, {} } } },
      options);
    const std::string refused =
      "Collection item 's' has static cell attributes, so its partitions cannot change or "
      "disappear between steps, but this MPI rank has ";
    ok = CheckErrors(errors, { "", "", refused + "0", refused + "1" }, label) && ok;
    // The static scalar0 of "s" holds the values of step 0, its points
    // those of the step.
    auto staticS = [&](int step) {
      Expected e{ "s", { s(0), s(0) }, {}, 10.0 * step };
      return e;
    };
    ok = ReadBack(filename,
                  { { staticS(0), { "d", { d(0) } } },
                    { staticS(1), { "d", {} } },
                    { staticS(4), { "d", { d(4), d(4) } } } },
                  WrittenTimes(errors),
                  label) &&
      ok;
  }
  RemoveBP(filename);
  return Report(ok, "TestStatic");
}

/// Field selection (SetWriteFields) applies to the cell attributes of every
/// cell-grid item, and to the fields of data-set items; the shape is always
/// written.
bool TestFieldSelection()
{
  const std::string filename = "test-cellgrid-pdc-fields.bp";
  const auto a = Grid(0.0, { "vtkDGHex" }, { "scalar0", "scalar1" });
  const auto b = Grid(30.0, { "vtkDGHex" }, { "scalar1" });
  WriteOptions options;
  options.Fields = { "scalar0", "density" };
  auto errors = WriteSteps(
    filename,
    std::vector<Collection>{ { { "a", { a }, {} }, { "b", { b }, {} }, { "img", {}, { 2.0 } } } },
    options);
  bool ok = CheckErrors(errors, {}, "field selection");
  auto aRead = a;
  aRead.Scalars = { "scalar0" };
  auto bRead = b;
  bRead.Scalars = {};
  ok = ReadBack(filename,
                { { { "a", { aRead } }, { "b", { bRead } }, { "img", {}, { 2.0 } } } },
                WrittenTimes(errors),
                "field selection") &&
    ok;
  const auto vars = VariableNames(filename);
  ok = Check(HasVariable(vars, "a/scalar0/vtkDGHex") && !HasVariable(vars, "a/scalar1/vtkDGHex") &&
               !HasVariable(vars, "b/scalar1/vtkDGHex"),
             "field selection: the variables of unselected attributes were written") &&
    ok;
  RemoveBP(filename);
  return Report(ok, "TestFieldSelection");
}

/// The cell types of a partition made by cgir::AddConvertedPartition.
std::vector<std::string> ConvertedTypes(const std::string& kinds)
{
  std::vector<std::string> types;
  if (kinds.find('h') != std::string::npos)
  {
    types.emplace_back("vtkDGHex");
  }
  if (kinds.find('t') != std::string::npos)
  {
    types.emplace_back("vtkDGTet");
  }
  return types;
}

/// The partitions VTK gives for grids made by vtkUnstructuredGridToCellGrid,
/// as ParaView passes them (cgir::AddConvertedPartition). A grid with both
/// cell types shares one array of each field between them, which the IR
/// names after each cell type using it, as a grid of one cell type names its
/// own, so the items of every pair below define the attributes they share
/// alike (rule 7) and are written together: items of one cell type each, two
/// items with both cell types, and an item of one cell type next to an item
/// with both. Each pair is read back and compared with the partitions
/// written. The variable names are checked too: in an item with both cell
/// types each field is written once per cell type, and the points, which
/// are not in a cell type's group, once.
bool TestConvertedGrids()
{
  const std::string filename = "test-cellgrid-pdc-converted.bp";
  bool ok = true;
  struct Converted
  {
    std::string Kinds;
    double X0;
  };
  struct Named
  {
    std::string Name;
    std::vector<Converted> Grids;
  };
  const Converted hexes{ "hhh", 0.0 };
  const Converted tets{ "tt", 10.0 };
  const Converted mix{ "hthh", 20.0 };
  const Converted mix2{ "tht", 40.0 };

  auto run = [&](const std::string& label, const std::vector<Named>& items) {
    fides::OutputBuilder written;
    for (const auto& item : items)
    {
      conduit::Node& node = cgir::AddItem(written, item.Name);
      for (const auto& grid : item.Grids)
      {
        cgir::AddConvertedPartition(written, node, grid.Kinds, grid.X0);
      }
    }
    std::string error;
    RemoveBP(filename);
    try
    {
      fides::io::DataSetWriter writer(filename);
      writer.BeginStep();
      writer.Write(written);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    if (!Check(error.empty(), label + ": write threw: " + error))
    {
      return false;
    }
    bool good = true;

    // Each field is named after the cell type using it, in every item; the
    // points once per item.
    const auto vars = VariableNames(filename);
    for (const auto& item : items)
    {
      for (const auto& type : ConvertedTypes(item.Grids.front().Kinds))
      {
        for (const std::string field : { "cellvalue", "pointwave" })
        {
          const std::string name = item.Name + "/" + type + "/" + field;
          good =
            Check(HasVariable(vars, name), label + ": variable '" + name + "' is missing") && good;
          const auto value = StringAttribute(filename, field + "/" + type + "/values");
          good = Check(value == std::vector<std::string>{ type + "/" + field },
                       label + ": attribute '" + field + "/" + type + "/values' does not name '" +
                         type + "/" + field + "'") &&
            good;
        }
      }
      size_t points = 0;
      for (const auto& name : vars)
      {
        const std::string suffix = "/Points";
        points += name.rfind(item.Name + "/", 0) == 0 && name.size() >= suffix.size() &&
          name.compare(name.size() - suffix.size(), suffix.size(), suffix) == 0;
      }
      good = Check(HasVariable(vars, item.Name + "/coordinates/Points") && points == 1,
                   label + ": item '" + item.Name + "' must have its points in one variable, " +
                     item.Name + "/coordinates/Points; it has " + std::to_string(points)) &&
        good;
    }

    try
    {
      auto ir = Read(filename);
      const conduit::Node& readItems = cgir::Items(*ir);
      if (!Check(readItems.number_of_children() == static_cast<conduit::index_t>(items.size()),
                 label + ": expected " + std::to_string(items.size()) + " items"))
      {
        return false;
      }
      for (size_t i = 0; i < items.size(); ++i)
      {
        const auto index = static_cast<conduit::index_t>(i);
        const conduit::Node& item = readItems[index];
        const std::string where = label + " item '" + items[i].Name + "'";
        if (!Check(cgir::NumberOfPartitions(item) ==
                     static_cast<conduit::index_t>(items[i].Grids.size()),
                   where + ": wrong number of partitions"))
        {
          good = false;
          continue;
        }
        for (size_t p = 0; p < items[i].Grids.size(); ++p)
        {
          const auto pi = static_cast<conduit::index_t>(p);
          good = cgir::SameCellGrid(written,
                                    cgir::Items(written)[index]["partitions"][pi],
                                    *ir,
                                    item["partitions"][pi],
                                    where + " partition " + std::to_string(p)) &&
            good;
        }
      }
    }
    catch (const std::exception& e)
    {
      good = Check(false, label + ": read threw " + e.what());
    }
    return good;
  };

  ok =
    run("converted grids: hexes and tets", { { "hexes", { hexes } }, { "tets", { tets } } }) && ok;
  ok = run("converted grids: two items with both cell types",
           { { "mix", { mix } }, { "mix2", { mix2 } } }) &&
    ok;
  ok = run("converted grids: hexes next to both cell types",
           { { "hexes", { hexes } }, { "mix", { mix } } }) &&
    ok;
  ok = run("converted grids: tets next to both cell types",
           { { "tets", { tets } }, { "mix", { mix } } }) &&
    ok;
  RemoveBP(filename);
  return Report(ok, "TestConvertedGrids");
}

/// Block selections on a collection whose items have different numbers of
/// partitions. The blocks of an item are its own partitions, so a reader
/// that splits the partitions of each item (among MPI ranks, say) selects
/// the item and its blocks together; ReadMetaData gives each item's count.
/// A block selection without an item selection applies to every item, and
/// is refused, not read short, when an item has no such block.
/// DATASET_BLOCK_SELECTION selects the blocks of each item in one read: an
/// item reads the blocks of its entry (none for an empty entry), and an item
/// without an entry falls back to BLOCK_SELECTION, or to all of its blocks
/// when that is not set. A block an item does not have is refused there too.
bool TestBlockSelection()
{
  const std::string filename = "test-cellgrid-pdc-blocks.bp";
  const std::vector<cgir::CellGridOptions> three{ Grid(0.0), Grid(10.0), Grid(20.0) };
  const std::vector<cgir::CellGridOptions> two{ Grid(100.0, { "vtkDGTet" }),
                                                Grid(110.0, { "vtkDGTet" }) };
  auto errors =
    WriteSteps(filename,
               std::vector<Collection>{
                 { { "three", three, {} }, { "two", two, {} }, { "img", {}, { 4.0 } } } });
  bool ok = CheckErrors(errors, {}, "block selection");
  ok = Check(cgir::NumberOfBlocks(filename, "three") == 3 &&
               cgir::NumberOfBlocks(filename, "two") == 2 &&
               cgir::NumberOfBlocks(filename, "img") == 1,
             "block selection: ReadMetaData must report 3, 2 and 1 blocks") &&
    ok;

  auto read = [&](const std::vector<std::string>& items, const std::vector<size_t>& blocks) {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    fides::metadata::MetaData selections;
    if (!items.empty())
    {
      std::vector<fides::metadata::String> names(items.begin(), items.end());
      selections.Set(fides::keys::DATASET_SELECTION(),
                     fides::metadata::Vector<fides::metadata::String>(names));
    }
    selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>(blocks));
    return reader.ReadDataSet(cgir::Paths(filename), selections);
  };
  auto pick = [](const std::vector<cgir::CellGridOptions>& all, const std::vector<size_t>& blocks) {
    std::vector<cgir::CellGridOptions> out;
    out.reserve(blocks.size());
    for (const size_t b : blocks)
    {
      out.push_back(all[b]);
    }
    return out;
  };

  // Every way to give one or two readers the blocks of one item.
  const std::vector<std::pair<std::string, std::vector<size_t>>> cases{
    { "three", { 0 } },       { "three", { 2 } }, { "three", { 1, 2 } },
    { "three", { 0, 1, 2 } }, { "two", { 1 } },   { "two", { 0, 1 } }
  };
  for (const auto& [item, blocks] : cases)
  {
    std::string label = "block selection: '" + item + "' blocks";
    for (const size_t b : blocks)
    {
      label += " " + std::to_string(b);
    }
    try
    {
      auto ir = read({ item }, blocks);
      ok = CheckItems(*ir, { { item, pick(item == "three" ? three : two, blocks) } }, label) && ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw " + e.what()) && ok;
    }
  }

  // Without an item selection, a block every item has is read from each.
  try
  {
    auto ir = read({}, { 0 });
    ok = CheckItems(*ir,
                    { { "three", { three[0] } }, { "two", { two[0] } }, { "img", {}, { 4.0 } } },
                    "block selection: block 0 of every item") &&
      ok;
  }
  catch (const std::exception& e)
  {
    ok =
      Check(false, std::string("block selection: block 0 of every item: read threw ") + e.what());
  }
  // A block only some items have is refused: the selection applies to every
  // item, and reading the others short would lose partitions silently.
  ok = cgir::Throws([&]() { read({}, { 2 }); },
                    "block",
                    "block selection: block 2 without an item selection") &&
    ok;
  ok = cgir::Throws([&]() { read({ "two" }, { 2 }); },
                    "block",
                    "block selection: block 2 of an item with 2 blocks") &&
    ok;

  // Per-item block selections (DATASET_BLOCK_SELECTION), without an item
  // selection: each item reads the blocks of its entry, an item without an
  // entry those of BLOCK_SELECTION when it is set, all of its blocks
  // otherwise.
  using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;
  auto readPerItem = [&](const BlockMap& perItem,
                         const std::optional<std::vector<size_t>>& shared) {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::DATASET_BLOCK_SELECTION(), perItem);
    if (shared)
    {
      selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>(*shared));
    }
    return reader.ReadDataSet(cgir::Paths(filename), selections);
  };
  struct PerItemCase
  {
    std::string Label;
    BlockMap PerItem;
    std::optional<std::vector<size_t>> Shared;
    ExpectedStep Expected;
  };
  const std::vector<PerItemCase> perItemCases{
    { "per item: 'three' 0 2, 'two' 1, 'img' all",
      BlockMap({ { "three", { 0, 2 } }, { "two", { 1 } } }),
      std::nullopt,
      { { "three", pick(three, { 0, 2 }) }, { "two", pick(two, { 1 }) }, { "img", {}, { 4.0 } } } },
    { "per item: no blocks of 'three'",
      BlockMap({ { "three", {} }, { "two", { 0, 1 } } }),
      std::nullopt,
      { { "three", {} }, { "two", two }, { "img", {}, { 4.0 } } } },
    { "per item: no blocks of 'two' or 'img'",
      BlockMap({ { "three", { 1 } }, { "two", {} }, { "img", {} } }),
      std::nullopt,
      { { "three", pick(three, { 1 }) }, { "two", {} }, { "img", {} } } },
    { "per item: 'three' 1 2, the others block 0 of BLOCK_SELECTION",
      BlockMap({ { "three", { 1, 2 } } }),
      std::vector<size_t>{ 0 },
      { { "three", pick(three, { 1, 2 }) }, { "two", pick(two, { 0 }) }, { "img", {}, { 4.0 } } } },
    // An entry overrides BLOCK_SELECTION, which no item could read whole.
    { "per item: entries for items without block 2 of BLOCK_SELECTION",
      BlockMap({ { "two", { 0 } }, { "img", { 0 } } }),
      std::vector<size_t>{ 2 },
      { { "three", pick(three, { 2 }) }, { "two", pick(two, { 0 }) }, { "img", {}, { 4.0 } } } },
  };
  for (const auto& c : perItemCases)
  {
    const std::string label = "block selection: " + c.Label;
    try
    {
      auto ir = readPerItem(c.PerItem, c.Shared);
      ok = CheckItems(*ir, c.Expected, label) && ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw " + e.what()) && ok;
    }
  }
  // With an item selection, the entries of the items not selected are
  // ignored, even one with a block its item does not have.
  try
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::DATASET_SELECTION(),
                   fides::metadata::Vector<fides::metadata::String>(
                     std::vector<fides::metadata::String>{ fides::metadata::String("two") }));
    selections.Set(fides::keys::DATASET_BLOCK_SELECTION(),
                   BlockMap({ { "two", { 1 } }, { "img", { 5 } } }));
    auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
    ok = CheckItems(*ir,
                    { { "two", pick(two, { 1 }) } },
                    "block selection: per item with an item selection") &&
      ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false,
               std::string("block selection: per item with an item selection: read threw ") +
                 e.what()) &&
      ok;
  }
  // A block an item does not have is refused in an entry as well.
  ok = cgir::Throws(
         [&]() {
           readPerItem(BlockMap({ { "two", { 2 } } }), std::nullopt);
         },
         "block",
         "block selection: per item: block 2 of 'two'") &&
    ok;
  ok = cgir::Throws(
         [&]() {
           readPerItem(BlockMap({ { "img", { 1 } } }), std::nullopt);
         },
         "block",
         "block selection: per item: block 1 of 'img'") &&
    ok;
  RemoveBP(filename);
  return Report(ok, "TestBlockSelection");
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  bool ok = TestSameStructure();
  ok = TestDifferentStructures() && ok;
  ok = TestMixedCollection() && ok;
  ok = TestSteps() && ok;
  ok = TestErrors() && ok;
  ok = TestItemKindChange() && ok;
  ok = TestStatic() && ok;
  ok = TestFieldSelection() && ok;
  ok = TestConvertedGrids() && ok;
  ok = TestBlockSelection() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
