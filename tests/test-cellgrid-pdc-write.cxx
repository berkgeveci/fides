//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round-trip tests for cell_grid items inside a collection written with
// fides::io::DataSetWriter. Cell-grid items share the file-scope (unprefixed)
// ADIOS2 attributes describing their structure and keep their variables
// under the item name; each item's schema entry lists its own cell types.
// Covers items with the same and with different cell types and attributes,
// a collection mixing a data set item with a cell-grid item plus an assembly,
// several steps, and the layouts the writer must reject.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <adios2.h>
#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace
{

using cgir::Check;
using cgir::RemoveBP;
using cgir::WrapVec;

using Items = std::vector<std::pair<std::string, std::vector<cgir::CellGridOptions>>>;

void AddItems(fides::OutputBuilder& b, const Items& items)
{
  for (const auto& [name, opts] : items)
  {
    cgir::AddCellGridItem(b, name, opts);
  }
}

/// Write one collection per step, with time values 0, 0.5, ...
void WriteSteps(const std::string& filename, const std::vector<Items>& steps)
{
  fides::io::DataSetWriter writer(filename);
  for (size_t step = 0; step < steps.size(); ++step)
  {
    fides::OutputBuilder b;
    AddItems(b, steps[step]);
    writer.BeginStep();
    writer.SetCurrentTime(0.5 * static_cast<double>(step));
    writer.Write(b);
    writer.EndStep();
  }
  writer.Close();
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

bool HasVariable(const std::vector<std::string>& names, const std::string& name)
{
  return std::find(names.begin(), names.end(), name) != names.end();
}

/// Check that the collection read from \c filename has the items
/// \c expected (name + per-partition options), in order.
bool CheckCollection(const std::string& filename, const Items& expected, const std::string& label)
{
  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == static_cast<conduit::index_t>(expected.size()),
             label + ": expected " + std::to_string(expected.size()) + " items, got " +
               std::to_string(items.number_of_children())))
  {
    return false;
  }
  bool ok = true;
  for (size_t i = 0; i < expected.size(); ++i)
  {
    const auto& [name, opts] = expected[i];
    const conduit::Node& item = items[static_cast<conduit::index_t>(i)];
    const std::string where = label + " item '" + name + "'";
    ok = Check(item.has_child("name") && item["name"].as_string() == name,
               where + ": read back under another name") &&
      ok;
    ok = Check(cgir::NumberOfBlocks(filename, name) == opts.size(),
               where + ": expected " + std::to_string(opts.size()) + " blocks, got " +
                 std::to_string(cgir::NumberOfBlocks(filename, name))) &&
      ok;
    if (!Check(cgir::NumberOfPartitions(item) == static_cast<conduit::index_t>(opts.size()),
               where + ": wrong partition count"))
    {
      ok = false;
      continue;
    }
    for (size_t p = 0; p < opts.size(); ++p)
    {
      ok = cgir::CheckCellGrid(*ir,
                               item["partitions"][static_cast<conduit::index_t>(p)],
                               opts[p],
                               where + " partition " + std::to_string(p)) &&
        ok;
    }
  }
  return ok;
}

/// Two items with the same structure and different values: they share the
/// attributes, and each keeps its variables under its own name.
bool TestSameStructure()
{
  const std::string filename = "test-cellgrid-pdc-same.bp";
  RemoveBP(filename);

  cgir::CellGridOptions a0, a1, b0;
  a1.Offset = 10.0;
  b0.Offset = 100.0;
  b0.CellsPerType = 3;
  const Items items{ { "left", { a0, a1 } }, { "right", { b0 } } };
  WriteSteps(filename, { items });

  bool ok = CheckCollection(filename, items, "same structure");

  const auto vars = VariableNames(filename);
  ok = Check(HasVariable(vars, "left/coordinates/dg points") &&
               HasVariable(vars, "right/coordinates/dg points") &&
               HasVariable(vars, "right/scalar0/vtkDGHex"),
             "same structure: item variables are not prefixed by the item name") &&
    ok;
  ok = Check(!HasVariable(vars, "coordinates/dg points"),
             "same structure: found an unprefixed variable") &&
    ok;

  // Each item can also be read on its own.
  auto ir = cgir::ReadIR(filename, { "right" });
  const conduit::Node& readItems = cgir::Items(*ir);
  ok = Check(readItems.number_of_children() == 1 && cgir::NumberOfPartitions(readItems[0]) == 1 &&
               cgir::CheckCellGrid(*ir, readItems[0]["partitions"][0], b0, "selected right"),
             "same structure: reading only 'right' failed") &&
    ok;
  if (ok)
  {
    std::cout << "TestSameStructure passed" << std::endl;
  }
  return ok;
}

/// Items with different cell types and different attributes: each item's
/// cell_types filter keeps the other items' cell types out of it.
bool TestDifferentStructures()
{
  const std::string filename = "test-cellgrid-pdc-different.bp";
  RemoveBP(filename);

  cgir::CellGridOptions hexes;
  cgir::CellGridOptions tets;
  tets.CellTypes = { "vtkDGTet" };
  tets.Scalars = { "temperature" };
  tets.Offset = 50.0;
  cgir::CellGridOptions both;
  both.CellTypes = { "vtkDGHex", "vtkDGTet" };
  both.Offset = 200.0;
  const Items items{ { "hexes", { hexes } }, { "tets", { tets, tets } }, { "both", { both } } };
  WriteSteps(filename, { items });

  bool ok = CheckCollection(filename, items, "different structures");
  if (ok)
  {
    std::cout << "TestDifferentStructures passed" << std::endl;
  }
  return ok;
}

/// A uniform data set item next to a cell-grid item, with an assembly.
bool TestMixedCollection()
{
  const std::string filename = "test-cellgrid-pdc-mixed.bp";
  RemoveBP(filename);

  cgir::CellGridOptions dg;
  dg.CellTypes = { "vtkDGTet" };
  {
    fides::OutputBuilder b;
    conduit::Node& grid = cgir::AddItem(b, "grid");
    conduit::Node& part = b.AddPartition(grid);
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
      density[i] = 7.0 + i;
    }
    conduit::Node& field = part["fields"].append();
    field["name"] = "density";
    field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
    b.BindBuffer(field, "values", WrapVec(std::move(density)));

    cgir::AddCellGridItem(b, "dg", { dg });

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
    b.SetAssembly(tree);

    fides::io::DataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }

  auto ir = cgir::ReadIR(filename);
  const conduit::Node& items = cgir::Items(*ir);
  if (!Check(items.number_of_children() == 2, "mixed: expected 2 items"))
  {
    return false;
  }
  const conduit::Node& gridPart = items[0]["partitions"][0];
  bool ok = Check(gridPart["coordinate_system/type"].as_string() == "uniform",
                  "mixed: item 'grid' is not a uniform grid");
  const conduit::Node* density = cgir::FindNamed(gridPart["fields"], "name", "density");
  ok = Check(density != nullptr && cgir::Values(*ir, *density, "values").size() == 27 &&
               std::abs(cgir::Values(*ir, *density, "values")[26] - 33.0) < 1e-12,
             "mixed: density mismatch") &&
    ok;
  ok = cgir::CheckCellGrid(*ir, items[1]["partitions"][0], dg, "mixed item 'dg'") && ok;

  const conduit::Node& root = ir->GetOutputNode();
  ok = Check(root.has_path("assembly/children"), "mixed: missing assembly") && ok;
  if (root.has_path("assembly/children"))
  {
    const conduit::Node* disc =
      cgir::FindNamed(root["assembly/children"], "name", "discretization");
    const conduit::Node* galerkin =
      disc ? cgir::FindNamed((*disc)["children"], "name", "galerkin") : nullptr;
    ok = Check(galerkin && galerkin->has_child("datasets") &&
                 (*galerkin)["datasets"].number_of_children() == 1 &&
                 (*galerkin)["datasets"][0].as_string() == "dg",
               "mixed: assembly node 'galerkin' does not point at item 'dg'") &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestMixedCollection passed" << std::endl;
  }
  return ok;
}

/// Three steps with time values, read back by streaming.
bool TestSteps()
{
  const std::string filename = "test-cellgrid-pdc-steps.bp";
  RemoveBP(filename);

  std::vector<Items> steps;
  for (int step = 0; step < 3; ++step)
  {
    cgir::CellGridOptions hex;
    hex.Offset = 10.0 * step;
    cgir::CellGridOptions tet;
    tet.CellTypes = { "vtkDGTet" };
    tet.Offset = 10.0 * step + 1000.0;
    steps.push_back({ { "hex", { hex, hex } }, { "tet", { tet } } });
  }
  WriteSteps(filename, steps);

  bool ok = true;
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    auto md = reader.ReadMetaData(cgir::Paths(filename));
    ok = Check(md.Has(fides::keys::TIME_ARRAY()) &&
                 md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data ==
                   std::vector<double>{ 0.0, 0.5, 1.0 },
               "steps: missing or wrong time values") &&
      ok;
  }

  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
  fides::metadata::MetaData selections;
  for (size_t step = 0; step < steps.size(); ++step)
  {
    if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
               "steps: PrepareNextStep failed at step " + std::to_string(step)))
    {
      return false;
    }
    auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
    const conduit::Node& items = cgir::Items(*ir);
    if (!Check(items.number_of_children() == 2,
               "steps: expected 2 items at step " + std::to_string(step)))
    {
      ok = false;
      continue;
    }
    for (size_t i = 0; i < 2; ++i)
    {
      const auto& [name, opts] = steps[step][i];
      const conduit::Node& item = items[static_cast<conduit::index_t>(i)];
      const std::string where = "steps: step " + std::to_string(step) + " " + name;
      ok = Check(cgir::NumberOfPartitions(item) == static_cast<conduit::index_t>(opts.size()),
                 where + ": partitions") &&
        ok;
      for (conduit::index_t p = 0; p < cgir::NumberOfPartitions(item); ++p)
      {
        ok = cgir::CheckCellGrid(*ir, item["partitions"][p], opts[static_cast<size_t>(p)], where) &&
          ok;
      }
    }
  }
  if (ok)
  {
    std::cout << "TestSteps passed" << std::endl;
  }
  return ok;
}

/// Layouts the writer rejects.
bool TestErrors()
{
  const std::string filename = "test-cellgrid-pdc-errors.bp";
  bool ok = true;
  auto expectThrow = [&](const std::function<void(fides::OutputBuilder&)>& build,
                         const std::string& expected,
                         const std::string& label) {
    RemoveBP(filename);
    ok = cgir::Throws(
           [&]() {
             fides::OutputBuilder b;
             build(b);
             fides::io::DataSetWriter writer(filename);
             writer.BeginStep();
             writer.Write(b);
             writer.EndStep();
           },
           expected,
           label) &&
      ok;
  };

  // Same attribute on the same cell type, defined differently.
  cgir::CellGridOptions order1;
  cgir::CellGridOptions order2;
  order2.ShapeOrder = 2;
  expectThrow(
    [&](fides::OutputBuilder& b) {
      AddItems(b, { { "a", { order1 } }, { "b", { order2 } } });
    },
    "'shape/vtkDGHex/order' is 1 in 'a' but 2 in 'b'",
    "errors: conflicting shared attribute");

  // 'b' has scalar0 and tets, but scalar0 only on its hexes: it would pick
  // up 'a''s description of scalar0 on tets.
  expectThrow(
    [&](fides::OutputBuilder& b) {
      cgir::CellGridOptions tetsOnly;
      tetsOnly.CellTypes = { "vtkDGTet" };
      cgir::AddCellGridItem(b, "a", { tetsOnly });
      cgir::CellGridOptions both;
      both.CellTypes = { "vtkDGHex", "vtkDGTet" };
      both.Omit = { { "scalar0", "vtkDGTet" } };
      cgir::AddCellGridItem(b, "b", { both });
    },
    "would be read as part of 'b'",
    "errors: attribute leaking into another item");

  // An item mixing kinds.
  expectThrow(
    [&](fides::OutputBuilder& b) {
      conduit::Node& item = cgir::AddItem(b, "mixed");
      cgir::AddCellGridPartition(b, item, cgir::CellGridOptions{});
      conduit::Node& part = b.AddPartition(item);
      const int64_t dims[3] = { 2, 2, 2 };
      const double origin[3] = { 0.0, 0.0, 0.0 };
      part["coordinate_system/type"] = "uniform";
      part["coordinate_system/dims"].set(dims, 3);
      part["coordinate_system/origin"].set(origin, 3);
      part["coordinate_system/spacing"].set(origin, 3);
      part["cell_set/type"] = "structured";
      part["cell_set/dims"].set(dims, 3);
    },
    "mixed",
    "errors: item mixing data set and cell_grid partitions");

  // An item without data in the first step.
  {
    RemoveBP(filename);
    cgir::CellGridOptions some;
    cgir::CellGridOptions none;
    none.CellsPerType = 0;
    ok = cgir::Throws(
           [&]() {
             WriteSteps(filename,
                        { { { "a", { some } }, { "late", { none } } },
                          { { "a", { some } }, { "late", { some } } } });
           },
           "had none in the first step",
           "errors: item appearing after the first step") &&
      ok;
  }

  if (ok)
  {
    std::cout << "TestErrors passed" << std::endl;
  }
  return ok;
}

} // namespace

int main(int /*argc*/, char** /*argv*/)
{
#if FIDES_USE_MPI
  MPI_Init(nullptr, nullptr);
#endif

  bool ok = TestSameStructure();
  ok = TestDifferentStructures() && ok;
  ok = TestMixedCollection() && ok;
  ok = TestSteps() && ok;
  ok = TestErrors() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
