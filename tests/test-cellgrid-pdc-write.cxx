//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round trips of vtkCellGrid items inside a vtkPartitionedDataSetCollection,
// written through FidesDataSetWriter::WriteCollection and read back with
// DataSetReader, by streaming and by random access. Cell-grid items share
// the file-scope (unprefixed) ADIOS2 attributes describing their structure
// and keep their variables under the item name; each item's schema entry
// lists its own cell types. Covers items with the same and with different
// cell types and attributes, a collection mixing a data-set item with
// cell-grid items and an assembly, several steps, item kinds, static
// attributes, field selection, grids made by vtkUnstructuredGridToCellGrid,
// block selections on items with different partition counts (shared and per
// item, with DATASET_BLOCK_SELECTION), and the collections the writer
// refuses (see the write rules in FidesWriter.h). Runs serially, also in a
// build without MPI; test-write-step-rules and test-cellgrid-write-mpi cover
// the same rules on several ranks.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/FidesWriter.h>
#include <fides/vtk/FidesDataSetWriterVTK.h>

#include <adios2.h>

#include <vtkCellAttribute.h>
#include <vtkCellData.h>
#include <vtkCellGrid.h>
#include <vtkCellMetadata.h>
#include <vtkCellType.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataAssembly.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnstructuredGridToCellGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

namespace
{

using cgtest::Check;

/// One item of a collection to write: a name and its partitions.
struct Item
{
  std::string Name;
  vtkSmartPointer<vtkPartitionedDataSet> Partitions;
};

vtkSmartPointer<vtkPartitionedDataSetCollection> MakePDC(const std::vector<Item>& items)
{
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  for (unsigned int i = 0; i < items.size(); ++i)
  {
    pdc->SetPartitionedDataSet(i, items[i].Partitions);
    pdc->GetMetaData(i)->Set(vtkCompositeDataSet::NAME(), items[i].Name.c_str());
  }
  return pdc;
}

vtkSmartPointer<vtkPartitionedDataSet> GridPDS(const std::vector<cgtest::CellGridOptions>& opts)
{
  std::vector<vtkSmartPointer<vtkCellGrid>> grids;
  for (const auto& o : opts)
  {
    grids.push_back(cgtest::BuildCellGrid(o));
  }
  return cgtest::MakePDS(grids);
}

/// One 3x3x3 vtkImageData partition with point field "density" = base + i.
vtkSmartPointer<vtkPartitionedDataSet> ImagePDS(double base)
{
  vtkNew<vtkImageData> image;
  image->SetDimensions(3, 3, 3);
  vtkNew<vtkDoubleArray> density;
  density->SetName("density");
  density->SetNumberOfTuples(27);
  for (vtkIdType i = 0; i < 27; ++i)
  {
    density->SetValue(i, base + i);
  }
  image->GetPointData()->AddArray(density);
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetPartition(0, image);
  return pds;
}

vtkSmartPointer<vtkPartitionedDataSet> Empty()
{
  return vtkSmartPointer<vtkPartitionedDataSet>::New();
}

cgtest::CellGridOptions Grid(double offset,
                             const std::vector<std::string>& cellTypes = { "vtkDGHex" },
                             const std::vector<std::string>& scalars = { "scalar0" })
{
  cgtest::CellGridOptions o;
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
  std::vector<std::string> StaticAttributes;
  /// SetWriteFields, when not empty.
  std::vector<std::string> Fields;
};

/// Write one collection per step. Returns the error of each step, empty
/// for a step written; a refused step must leave no step open, and is not
/// followed by EndStep.
std::vector<std::string> WriteSteps(
  const std::string& filename,
  const std::vector<vtkSmartPointer<vtkPartitionedDataSetCollection>>& steps,
  const WriteOptions& options = WriteOptions())
{
  cgtest::RemoveBP(filename);
  std::vector<std::string> errors;
  fides::io::FidesDataSetWriter writer(filename, options.Engine);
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
      writer.BeginStep();
      if (options.WithTime)
      {
        writer.SetCurrentTime(0.5 * static_cast<double>(step));
      }
      writer.WriteCollection(steps[step]);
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
  std::vector<cgtest::CellGridOptions> Grids;
  std::vector<double> Images;
  /// The x offset of the points of every cell grid, when it is not the
  /// option's Offset (a static shape, or static scalars).
  std::optional<double> PointOffset;
};

using ExpectedStep = std::vector<Expected>;

bool CheckItems(fides::DataContainer& container,
                const ExpectedStep& expected,
                const std::string& label)
{
  auto pdc = fides::GetAsVTKPDC(container);
  if (!Check(pdc != nullptr, label + ": expected a vtkPartitionedDataSetCollection") ||
      !Check(pdc->GetNumberOfPartitionedDataSets() == expected.size(),
             label + ": expected " + std::to_string(expected.size()) + " items, got " +
               std::to_string(pdc->GetNumberOfPartitionedDataSets())))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int i = 0; i < expected.size(); ++i)
  {
    const Expected& e = expected[i];
    const std::string where = label + " item '" + e.Name + "'";
    const char* name = pdc->HasMetaData(i) && pdc->GetMetaData(i)->Has(vtkCompositeDataSet::NAME())
      ? pdc->GetMetaData(i)->Get(vtkCompositeDataSet::NAME())
      : "";
    ok = Check(e.Name == name, where + ": read back as '" + name + "'") && ok;
    auto* pds = pdc->GetPartitionedDataSet(i);
    const size_t count = e.Grids.size() + e.Images.size();
    const size_t got = pds ? pds->GetNumberOfPartitions() : 0;
    if (!Check(got == count,
               where + ": expected " + std::to_string(count) + " partitions, got " +
                 std::to_string(got)))
    {
      ok = false;
      continue;
    }
    for (unsigned int p = 0; p < e.Grids.size(); ++p)
    {
      ok = cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(p),
                                 e.Grids[p],
                                 where + " partition " + std::to_string(p),
                                 e.PointOffset) &&
        ok;
    }
    for (unsigned int p = 0; p < e.Images.size(); ++p)
    {
      auto* image = vtkImageData::SafeDownCast(pds->GetPartitionAsDataObject(p));
      auto* d = image ? image->GetPointData()->GetArray("density") : nullptr;
      ok = Check(d && d->GetNumberOfTuples() == 27 &&
                   std::abs(d->GetComponent(26, 0) - (e.Images[p] + 26.0)) < 1e-12,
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
      const auto status = reader.PrepareNextStep(cgtest::Paths(filename));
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
        auto md = reader.ReadMetaData(cgtest::Paths(filename));
        ok = Check(md.Has(fides::keys::TIME_VALUE()) &&
                     md.Get<fides::metadata::Time>(fides::keys::TIME_VALUE()).Data == times[i],
                   where + ": wrong or no time") &&
          ok;
      }
      auto c = reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
      ok = CheckItems(*c, expected[i], where) && ok;
    }
  }
  catch (const std::exception& e)
  {
    ok = Check(false, label + ": stream: threw " + e.what());
  }
  try
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    auto md = reader.ReadMetaData(cgtest::Paths(filename));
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
      auto m = r.ReadMetaData(cgtest::Paths(filename));
      m.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(i));
      auto c = r.ReadDataSet(cgtest::Paths(filename), m, fides::DataSetType::VTK);
      ok = CheckItems(*c, expected[i], label + ": random step " + std::to_string(i)) && ok;
    }
    if (expected.size() == 1)
    {
      for (const auto& e : expected[0])
      {
        const size_t blocks = cgtest::NumberOfBlocks(filename, e.Name);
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

/// Two items with the same cell type and attributes but different data and
/// partition counts: they share every attribute, and each keeps its
/// variables under its own name. Each item can be read alone.
bool TestSameStructure()
{
  const std::string filename = "test-cellgrid-pdc-same.bp";
  cgtest::CellGridOptions a0 = Grid(0.0);
  cgtest::CellGridOptions a1 = Grid(10.0);
  cgtest::CellGridOptions b0 = Grid(100.0);
  b0.CellsPerType = 3;
  auto errors = WriteSteps(
    filename, { MakePDC({ { "left", GridPDS({ a0, a1 }) }, { "right", GridPDS({ b0 }) } }) });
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
       std::vector<std::pair<std::string, std::vector<cgtest::CellGridOptions>>>{
         { "right", { b0 } }, { "left", { a0, a1 } } })
  {
    try
    {
      auto container = cgtest::ReadVTK(filename, { name });
      ok = CheckItems(*container, { { name, opts } }, "same structure: selecting '" + name + "'") &&
        ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, "same structure: selecting '" + name + "' threw " + e.what());
    }
  }
  cgtest::RemoveBP(filename);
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
  auto errors = WriteSteps(filename,
                           { MakePDC({ { "hexes", GridPDS({ hexes }) },
                                       { "tets", GridPDS({ tets, tets }) },
                                       { "both", GridPDS({ both }) } }) });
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
    auto container = cgtest::ReadVTK(filename, { "tets" });
    ok =
      CheckItems(*container, { { "tets", { tets, tets } } }, "different structures: 'tets'") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("different structures: selecting 'tets' threw ") + e.what());
  }
  cgtest::RemoveBP(filename);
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
  auto make = [&](bool lateData) {
    auto pdc = MakePDC({ { "grid", ImagePDS(7.0) },
                         { "dg", GridPDS({ dg }) },
                         { "late", lateData ? GridPDS({ Grid(5.0) }) : Empty() } });
    auto assembly = vtkSmartPointer<vtkDataAssembly>::New();
    assembly->Initialize();
    assembly->SetRootNodeName("root");
    const int discretization = assembly->AddNode("discretization");
    assembly->AddDataSetIndex(assembly->AddNode("finite_volume", discretization), 0);
    const int galerkin = assembly->AddNode("galerkin", discretization);
    assembly->AddDataSetIndex(galerkin, 1);
    assembly->AddDataSetIndex(galerkin, 2);
    assembly->AddDataSetIndex(assembly->AddNode("later", discretization), 2);
    pdc->SetDataAssembly(assembly);
    return pdc;
  };
  auto errors = WriteSteps(filename, { make(false), make(true), make(false) });
  bool ok =
    CheckErrors(errors,
                { "", "Collection item 'late' has data, but had none in the first step written" },
                "mixed");
  const ExpectedStep step{ { "grid", {}, { 7.0 } }, { "dg", { dg } } };
  ok = ReadBack(filename, { step, step }, WrittenTimes(errors), "mixed") && ok;

  try
  {
    auto container = cgtest::ReadVTK(filename);
    auto out = fides::GetAsVTKPDC(*container);
    auto* a = out ? out->GetDataAssembly() : nullptr;
    if (Check(a != nullptr, "mixed: missing assembly"))
    {
      auto indices = [&](const std::string& path) {
        const auto nodes = a->SelectNodes({ path });
        return nodes.size() == 1 ? a->GetDataSetIndices(nodes[0], false)
                                 : std::vector<unsigned int>{ 99 };
      };
      ok = Check(indices("//finite_volume") == std::vector<unsigned int>{ 0 },
                 "mixed: 'finite_volume' does not hold item 'grid' alone") &&
        ok;
      ok = Check(indices("//galerkin") == std::vector<unsigned int>{ 1 },
                 "mixed: 'galerkin' does not hold item 'dg' alone") &&
        ok;
      ok = Check(indices("//later").empty(), "mixed: node 'later' is missing or not empty") && ok;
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
  cgtest::RemoveBP(filename);
  return Report(ok, "TestMixedCollection");
}

/// Several steps, with time values; the partition counts of the items
/// change between steps (rule 8 allows it without static attributes), and
/// an item is empty in one step (rule 1).
bool TestSteps()
{
  const std::string filename = "test-cellgrid-pdc-steps.bp";
  std::vector<vtkSmartPointer<vtkPartitionedDataSetCollection>> steps;
  std::vector<ExpectedStep> expected;
  for (int step = 0; step < 3; ++step)
  {
    const auto hex = Grid(10.0 * step);
    const auto tet = Grid(10.0 * step + 1000.0, { "vtkDGTet" });
    std::vector<cgtest::CellGridOptions> hexes(static_cast<size_t>(step + 1), hex);
    std::vector<cgtest::CellGridOptions> tetsOpts;
    if (step != 1)
    {
      tetsOpts.push_back(tet);
    }
    steps.push_back(MakePDC({ { "hex", GridPDS(hexes) }, { "tet", GridPDS(tetsOpts) } }));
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
  cgtest::RemoveBP(filename);
  return Report(ok, "TestSteps");
}

/// Partitions of \c pds as the writer gets them, with the arrays kept
/// alive by \c keep.
std::vector<fides::CellGridPartitionInfo> Extract(
  const std::vector<cgtest::CellGridOptions>& opts,
  std::vector<vtkSmartPointer<vtkPartitionedDataSet>>& keep)
{
  keep.push_back(GridPDS(opts));
  return fides::ExtractVTKPartitions(keep.back(), {}).CellGrids;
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
    auto errors = WriteSteps(filename,
                             { MakePDC({ { "a", GridPDS({ a }) }, { "b", GridPDS({ order2 }) } }),
                               MakePDC({ { "a", GridPDS({ a }) }, { "b", GridPDS({ b }) } }) });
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
  // would read 'a''s description of scalar0 on tets as its own. VTK cannot
  // hold such a grid, so the partitions are built for FidesWriter directly;
  // in both item orders.
  for (const bool aFirst : { true, false })
  {
    const std::string label = std::string("errors: attribute read as part of another item, ") +
      (aFirst ? "a" : "b") + " first";
    std::vector<vtkSmartPointer<vtkPartitionedDataSet>> keep;
    const auto tetsOnly = Grid(0.0, { "vtkDGTet" });
    const auto both = Grid(100.0, { "vtkDGHex", "vtkDGTet" });
    auto bGrids = Extract({ both }, keep);
    for (auto& attr : bGrids[0].Attributes)
    {
      if (attr.Name == "scalar0")
      {
        attr.PerCellType.erase(
          std::remove_if(attr.PerCellType.begin(),
                         attr.PerCellType.end(),
                         [](const auto& p) { return p.CellTypeName == "vtkDGTet"; }),
          attr.PerCellType.end());
      }
    }
    fides::CollectionItem a{ "a", {}, Extract({ tetsOnly }, keep) };
    fides::CollectionItem b{ "b", {}, bGrids };
    fides::CollectionItem good{ "b", {}, Extract({ Grid(100.0) }, keep) };
    std::vector<fides::CollectionItem> refused{ a, b };
    std::vector<fides::CollectionItem> written{ a, good };
    if (!aFirst)
    {
      std::swap(refused[0], refused[1]);
      std::swap(written[0], written[1]);
    }
    cgtest::RemoveBP(filename);
    try
    {
      fides::FidesWriter writer(filename);
      writer.BeginStep();
      std::string error;
      try
      {
        writer.WriteCollection(refused);
      }
      catch (const std::exception& e)
      {
        error = e.what();
      }
      ok = Check(error.find("cell-grid items 'a' and 'b' cannot share a file: "
                            "'scalar0/vtkDGTet/basis' (from 'a') would be read as part of 'b', "
                            "which does not define it") != std::string::npos,
                 label + ": not refused as expected: " + error) &&
        ok;
      ok = Check(!writer.IsStepOpen(), label + ": the refused step is still open") && ok;
      writer.BeginStep();
      writer.WriteCollection(written);
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": write threw " + e.what());
    }
    ExpectedStep step{ { "a", { tetsOnly } }, { "b", { Grid(100.0) } } };
    if (!aFirst)
    {
      std::swap(step[0], step[1]);
    }
    ok = ReadBack(filename, { step }, {}, label) && ok;
  }

  // Rule 7: the partitions of an item must share one structure.
  {
    auto order2 = Grid(10.0);
    order2.ShapeOrder = 2;
    const auto a = Grid(0.0);
    auto errors = WriteSteps(
      filename,
      { MakePDC({ { "a", GridPDS({ a, order2 }) } }), MakePDC({ { "a", GridPDS({ a, a }) } }) });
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
                             { MakePDC({ { "a", Empty() }, { "g", GridPDS({ none }) } }),
                               MakePDC({ { "a", Empty() }, { "g", GridPDS({ g }) } }) });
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

  // Rule 5: an item holds one kind, through the VTK and the core API.
  {
    vtkNew<vtkImageData> image;
    image->SetDimensions(2, 2, 2);
    auto mixed = GridPDS({ Grid(0.0) });
    mixed->SetPartition(1, image);
    const auto g = Grid(1.0);
    auto errors = WriteSteps(
      filename, { MakePDC({ { "mixed", mixed } }), MakePDC({ { "mixed", GridPDS({ g }) } }) });
    ok = CheckErrors(errors,
                     { "input vtkPartitionedDataSet mixes vtkDataSet and vtkCellGrid" },
                     "errors: VTK item mixing kinds") &&
      ok;
    ok = ReadBack(filename,
                  { { { "mixed", { g } } } },
                  WrittenTimes(errors),
                  "errors: VTK item mixing kinds") &&
      ok;

    cgtest::RemoveBP(filename);
    std::vector<vtkSmartPointer<vtkPartitionedDataSet>> keep;
    fides::PartitionInfo data;
    data.Dims[0] = data.Dims[1] = data.Dims[2] = 2;
    ok = cgtest::Throws(
           [&]() {
             fides::FidesWriter writer(filename);
             fides::CollectionItem item{ "mixed", { data }, Extract({ Grid(0.0) }, keep) };
             writer.BeginStep();
             writer.WriteCollection({ item });
             writer.EndStep();
           },
           "Collection item 'mixed' holds both data-set partitions and cell-grid partitions",
           "errors: core item mixing kinds") &&
      ok;
  }
  cgtest::RemoveBP(filename);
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
                           { MakePDC({ { "item", GridPDS({ dg }) } }),
                             MakePDC({ { "item", ImagePDS(0.0) } }),
                             MakePDC({ { "item", Empty() } }),
                             MakePDC({ { "item", ImagePDS(0.0) } }),
                             MakePDC({ { "item", GridPDS({ noCells }) } }),
                             MakePDC({ { "item", GridPDS({ dg }) } }) });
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
                      { MakePDC({ { "item", ImagePDS(0.0) } }),
                        MakePDC({ { "item", GridPDS({ dg }) } }),
                        MakePDC({ { "item", Empty() } }),
                        MakePDC({ { "item", GridPDS({ dg }) } }),
                        MakePDC({ { "item", ImagePDS(1.0) } }) });
  const std::string toCellGrids = "Collection item 'item' holds cell grids in this step but held "
                                  "data sets in the first step written";
  ok = CheckErrors(errors, { "", toCellGrids, "", toCellGrids }, "kind change: data set") && ok;
  ok = ReadBack(filename,
                { { { "item", {}, { 0.0 } } }, { { "item", {} } }, { { "item", {}, { 1.0 } } } },
                WrittenTimes(errors),
                "kind change: data set") &&
    ok;
  cgtest::RemoveBP(filename);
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
      { MakePDC({ { "s", GridPDS({ s(0), s(0) }) }, { "d", GridPDS({ d(0) }) } }),
        // "d" may go empty, "s" may not, nor change its count.
        MakePDC({ { "s", GridPDS({ s(1), s(1) }) }, { "d", Empty() } }),
        MakePDC({ { "s", Empty() }, { "d", GridPDS({ d(2) }) } }),
        MakePDC({ { "s", GridPDS({ s(3) }) }, { "d", GridPDS({ d(3) }) } }),
        MakePDC({ { "s", GridPDS({ s(4), s(4) }) }, { "d", GridPDS({ d(4), d(4) }) } }) },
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
  cgtest::RemoveBP(filename);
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
    { MakePDC({ { "a", GridPDS({ a }) }, { "b", GridPDS({ b }) }, { "img", ImagePDS(2.0) } }) },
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
  cgtest::RemoveBP(filename);
  return Report(ok, "TestFieldSelection");
}

/// A vtkCellGrid as vtkUnstructuredGridToCellGrid makes one, which is what
/// ParaView's "Convert To Cell Grid" gives the writer: one cube per
/// character of \c kinds, along x from \c x0, as a hexahedron ('h') or as
/// six tetrahedra ('t'), with a point array "pointwave" and a cell array
/// "cellvalue". Unlike the grids of BuildCellGrid, a grid with both cell
/// types keeps one array of each field for all its cells, in the array
/// group of one of its cell types.
vtkSmartPointer<vtkCellGrid> ConvertedGrid(const std::string& kinds, double x0)
{
  static const double corners[8][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 },
                                        { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
  static const vtkIdType tets[6][4] = { { 0, 1, 2, 6 }, { 0, 2, 3, 6 }, { 0, 3, 7, 6 },
                                        { 0, 7, 4, 6 }, { 0, 4, 5, 6 }, { 0, 5, 1, 6 } };
  vtkNew<vtkPoints> points;
  vtkNew<vtkUnstructuredGrid> grid;
  vtkNew<vtkDoubleArray> pointwave;
  pointwave->SetName("pointwave");
  vtkNew<vtkDoubleArray> cellvalue;
  cellvalue->SetName("cellvalue");
  for (size_t c = 0; c < kinds.size(); ++c)
  {
    vtkIdType ids[8];
    for (int k = 0; k < 8; ++k)
    {
      const double x = x0 + 2.0 * static_cast<double>(c) + corners[k][0];
      ids[k] = points->InsertNextPoint(x, corners[k][1], corners[k][2]);
      pointwave->InsertNextValue(x + 0.1 * corners[k][1] + 0.01 * corners[k][2]);
    }
    if (kinds[c] == 'h')
    {
      grid->InsertNextCell(VTK_HEXAHEDRON, 8, ids);
      cellvalue->InsertNextValue(x0 + static_cast<double>(cellvalue->GetNumberOfTuples()));
      continue;
    }
    for (const auto& tet : tets)
    {
      const vtkIdType tetIds[4] = { ids[tet[0]], ids[tet[1]], ids[tet[2]], ids[tet[3]] };
      grid->InsertNextCell(VTK_TETRA, 4, tetIds);
      cellvalue->InsertNextValue(x0 + static_cast<double>(cellvalue->GetNumberOfTuples()));
    }
  }
  grid->SetPoints(points);
  grid->GetPointData()->AddArray(pointwave);
  grid->GetCellData()->AddArray(cellvalue);

  vtkNew<vtkUnstructuredGridToCellGrid> convert;
  convert->SetInputDataObject(0, grid);
  convert->Update();
  auto* pdc = vtkPartitionedDataSetCollection::SafeDownCast(convert->GetOutputDataObject(0));
  auto* pds =
    pdc && pdc->GetNumberOfPartitionedDataSets() > 0 ? pdc->GetPartitionedDataSet(0) : nullptr;
  return vtkCellGrid::SafeDownCast(pds ? pds->GetPartitionAsDataObject(0) : nullptr);
}

/// Check that \c readObject is the cell grid \c written: the same cell types
/// and cell counts, the same cell attributes with the same ranges, and
/// arrays with the values of the written arrays of the same group and name.
bool SameCellGrid(vtkCellGrid* written, vtkDataObject* readObject, const std::string& where)
{
  auto* read = vtkCellGrid::SafeDownCast(readObject);
  if (!Check(read != nullptr, where + ": not a vtkCellGrid"))
  {
    return false;
  }
  bool ok = true;
  auto types = written->GetCellTypes();
  auto readTypes = read->GetCellTypes();
  std::sort(types.begin(), types.end());
  std::sort(readTypes.begin(), readTypes.end());
  if (!Check(types == readTypes, where + ": cell types differ from those written"))
  {
    return false;
  }
  for (const auto& type : types)
  {
    const auto cells = written->GetCellType(vtkStringToken(type))->GetNumberOfCells();
    const auto readCells = read->GetCellType(vtkStringToken(type))->GetNumberOfCells();
    ok = Check(cells == readCells,
               where + ": wrote " + std::to_string(cells) + " cells of " + type + ", read " +
                 std::to_string(readCells)) &&
      ok;
  }
  const auto attributes = written->GetCellAttributeList();
  ok = Check(attributes.size() == read->GetCellAttributeList().size(),
             where + ": wrote " + std::to_string(attributes.size()) + " cell attributes, read " +
               std::to_string(read->GetCellAttributeList().size())) &&
    ok;
  for (const auto& attribute : attributes)
  {
    const std::string name = attribute->GetName().Data();
    auto* readAttribute = read->GetCellAttributeByName(name);
    if (!Check(readAttribute != nullptr, where + ": cell attribute '" + name + "' was not read"))
    {
      ok = false;
      continue;
    }
    double range[2] = { 0.0, 0.0 };
    double readRange[2] = { 1.0, -1.0 };
    written->GetCellAttributeRange(attribute, 0, range, true);
    read->GetCellAttributeRange(readAttribute, 0, readRange, true);
    ok =
      Check(std::abs(range[0] - readRange[0]) < 1e-12 && std::abs(range[1] - readRange[1]) < 1e-12,
            where + ": cell attribute '" + name + "' has range [" + std::to_string(readRange[0]) +
              ", " + std::to_string(readRange[1]) + "], wrote [" + std::to_string(range[0]) + ", " +
              std::to_string(range[1]) + "]") &&
      ok;
  }
  size_t compared = 0;
  for (const auto& [group, arrays] : read->GetArrayGroups())
  {
    auto* writtenArrays = written->FindAttributes(group);
    for (int i = 0; i < arrays->GetNumberOfArrays(); ++i)
    {
      auto* array = arrays->GetArray(i);
      if (!array || !array->GetName())
      {
        continue;
      }
      const std::string name = array->GetName();
      auto* writtenArray = writtenArrays ? writtenArrays->GetArray(name.c_str()) : nullptr;
      if (!Check(writtenArray && writtenArray->GetNumberOfTuples() == array->GetNumberOfTuples() &&
                   writtenArray->GetNumberOfComponents() == array->GetNumberOfComponents(),
                 where + ": array '" + name + "' was not written with this group and size"))
      {
        ok = false;
        continue;
      }
      bool same = true;
      for (vtkIdType t = 0; t < array->GetNumberOfTuples(); ++t)
      {
        for (int c = 0; c < array->GetNumberOfComponents(); ++c)
        {
          same = same && array->GetComponent(t, c) == writtenArray->GetComponent(t, c);
        }
      }
      ok = Check(same, where + ": array '" + name + "' does not have the values written") && ok;
      ++compared;
    }
  }
  // At least the points, a connectivity and the two fields.
  ok =
    Check(compared >= 4, where + ": only " + std::to_string(compared) + " arrays were read") && ok;
  return ok;
}

/// Whether the cell attributes two cell-grid partitions have in common name
/// the same arrays for the cell types they have in common. Two items of a
/// collection must (rule 7): the ADIOS2 attributes that name the arrays are
/// not prefixed by the item name.
bool SameArrayNames(const fides::CellGridPartitionInfo& a, const fides::CellGridPartitionInfo& b)
{
  for (const auto& attribute : a.Attributes)
  {
    for (const auto& other : b.Attributes)
    {
      if (other.Name != attribute.Name)
      {
        continue;
      }
      for (const auto& perType : attribute.PerCellType)
      {
        for (const auto& otherPerType : other.PerCellType)
        {
          if (otherPerType.CellTypeName != perType.CellTypeName)
          {
            continue;
          }
          for (const auto& [role, array] : perType.Roles)
          {
            auto it = otherPerType.Roles.find(role);
            if (it != otherPerType.Roles.end() &&
                (it->second.Group != array.Group || it->second.ArrayName != array.ArrayName))
            {
              return false;
            }
          }
        }
      }
    }
  }
  return true;
}

/// Grids made by vtkUnstructuredGridToCellGrid, as ParaView passes them.
/// Items of one cell type each, and items with both cell types, are written
/// and read back. An item of one cell type next to an item with both is
/// written only when the two name their arrays alike: the grid with both
/// cell types keeps each field in one array, in the group of one of its cell
/// types, so it names the arrays of the other cell type differently than a
/// grid of that cell type alone does, and the writer refuses the pair
/// (rule 7). Which cell type that is depends on VTK, so the test reads it
/// off the partitions the writer gets, and checks that the writer refuses
/// exactly the pairs that differ and stays usable.
bool TestConvertedGrids()
{
  const std::string filename = "test-cellgrid-pdc-converted.bp";
  bool ok = true;
  auto hexes = ConvertedGrid("hhh", 0.0);
  auto tets = ConvertedGrid("tt", 10.0);
  auto mix = ConvertedGrid("hthh", 20.0);
  auto mix2 = ConvertedGrid("tht", 40.0);
  if (!Check(hexes && tets && mix && mix2, "converted grids: the conversion gave no cell grid"))
  {
    return Report(false, "TestConvertedGrids");
  }

  struct Named
  {
    std::string Name;
    std::vector<vtkSmartPointer<vtkCellGrid>> Grids;
  };
  auto run = [&](const std::string& label, const std::vector<Named>& items) {
    // The first partition of each item, as the writer gets it.
    std::vector<fides::CellGridPartitionInfo> infos;
    std::vector<Item> pdcItems;
    for (const auto& item : items)
    {
      pdcItems.push_back({ item.Name, cgtest::MakePDS(item.Grids) });
      infos.push_back(fides::ExtractVTKPartitions(pdcItems.back().Partitions, {}).CellGrids.at(0));
    }
    bool compatible = true;
    for (size_t i = 0; i < infos.size(); ++i)
    {
      for (size_t j = i + 1; j < infos.size(); ++j)
      {
        compatible = compatible && SameArrayNames(infos[i], infos[j]);
      }
    }
    // A refused first step leaves nothing: the second, with the first item
    // alone, becomes the file's first.
    auto errors = WriteSteps(filename, { MakePDC(pdcItems), MakePDC({ pdcItems.front() }) });
    std::cout << "  " << label << ": " << (compatible ? "written" : "refused") << std::endl;
    bool good = true;
    if (compatible)
    {
      good = Check(errors[0].empty(), label + ": write threw: " + errors[0]);
      good = Check(!errors[1].empty(), label + ": a step with fewer items was written") && good;
    }
    else
    {
      good = CheckErrors(errors, { "cannot share a file" }, label);
      good = Check(errors[0].find("/values' is ") != std::string::npos,
                   label + ": the refusal does not name the arrays that differ: " + errors[0]) &&
        good;
    }
    try
    {
      auto container = cgtest::ReadVTK(filename);
      auto pdc = fides::GetAsVTKPDC(*container);
      const size_t count = compatible ? items.size() : 1;
      if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == count,
                 label + ": expected " + std::to_string(count) + " items"))
      {
        return false;
      }
      for (unsigned int i = 0; i < count; ++i)
      {
        auto* pds = pdc->GetPartitionedDataSet(i);
        const std::string where = label + " item '" + items[i].Name + "'";
        if (!Check(pds && pds->GetNumberOfPartitions() == items[i].Grids.size(),
                   where + ": wrong number of partitions"))
        {
          good = false;
          continue;
        }
        for (unsigned int p = 0; p < items[i].Grids.size(); ++p)
        {
          good = SameCellGrid(items[i].Grids[p],
                              pds->GetPartitionAsDataObject(p),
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
  cgtest::RemoveBP(filename);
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
  const std::vector<cgtest::CellGridOptions> three{ Grid(0.0), Grid(10.0), Grid(20.0) };
  const std::vector<cgtest::CellGridOptions> two{ Grid(100.0, { "vtkDGTet" }),
                                                  Grid(110.0, { "vtkDGTet" }) };
  auto errors = WriteSteps(
    filename,
    { MakePDC(
      { { "three", GridPDS(three) }, { "two", GridPDS(two) }, { "img", ImagePDS(4.0) } }) });
  bool ok = CheckErrors(errors, {}, "block selection");
  ok = Check(cgtest::NumberOfBlocks(filename, "three") == 3 &&
               cgtest::NumberOfBlocks(filename, "two") == 2 &&
               cgtest::NumberOfBlocks(filename, "img") == 1,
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
    return reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
  };
  auto pick = [](const std::vector<cgtest::CellGridOptions>& all,
                 const std::vector<size_t>& blocks) {
    std::vector<cgtest::CellGridOptions> out;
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
      auto container = read({ item }, blocks);
      ok =
        CheckItems(*container, { { item, pick(item == "three" ? three : two, blocks) } }, label) &&
        ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": read threw " + e.what()) && ok;
    }
  }

  // Without an item selection, a block every item has is read from each.
  try
  {
    auto container = read({}, { 0 });
    ok = CheckItems(*container,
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
  ok = cgtest::Throws([&]() { read({}, { 2 }); },
                      "block",
                      "block selection: block 2 without an item selection") &&
    ok;
  ok = cgtest::Throws([&]() { read({ "two" }, { 2 }); },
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
    return reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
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
      auto container = readPerItem(c.PerItem, c.Shared);
      ok = CheckItems(*container, c.Expected, label) && ok;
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
    auto container =
      reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
    ok = CheckItems(*container,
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
  ok = cgtest::Throws(
         [&]() {
           readPerItem(BlockMap({ { "two", { 2 } } }), std::nullopt);
         },
         "block",
         "block selection: per item: block 2 of 'two'") &&
    ok;
  ok = cgtest::Throws(
         [&]() {
           readPerItem(BlockMap({ { "img", { 1 } } }), std::nullopt);
         },
         "block",
         "block selection: per item: block 1 of 'img'") &&
    ok;
  cgtest::RemoveBP(filename);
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
  cgtest::EnsureCellGridRegistration();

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
