//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Cell-grid writes (fides::io::DataSetWriter, IRs built by hand) whose
// partitions do not all have cells of every cell type: a cell type a
// partition does not register, and one it registers with zero cells. Both
// are written as empty blocks, which only BP5 and SST can read back, and
// both read back as a partition without that cell type. Covers single cell
// grids and collection items over several steps, the partitions VTK gives
// for grids converted from unstructured grids (ParaView's "Convert To Cell
// Grid"), whose cell types share arrays, partitions that disagree on a cell
// type they both have, the refusal on other engines, judged from the engine
// actually opened, and streaming over SST.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "CellGridIRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace
{

using cgir::Check;
using Options = cgir::CellGridOptions;

Options Both(double offset)
{
  Options o;
  o.CellTypes = { "vtkDGHex", "vtkDGTet" };
  o.Scalars = { "scalar0", "scalar1" };
  o.Offset = offset;
  return o;
}

/// Only hexes: the partition does not register vtkDGTet.
Options HexOnly(double offset)
{
  Options o = Both(offset);
  o.CellTypes = { "vtkDGHex" };
  return o;
}

/// Only tets: the partition does not register vtkDGHex.
Options TetOnly(double offset)
{
  Options o = Both(offset);
  o.CellTypes = { "vtkDGTet" };
  return o;
}

/// vtkDGTet registered, with its attributes, but without cells.
Options ZeroTets(double offset)
{
  Options o = Both(offset);
  o.CellCounts = { 2, 0 };
  return o;
}

/// One collection item per entry: its name and its partitions.
using Items = std::vector<std::pair<std::string, std::vector<Options>>>;

/// Write one cell grid per step. With \c config, the engine comes from that
/// ADIOS2 XML file and \c engine is only the output mode.
void WritePDS(const std::string& filename,
              const std::string& engine,
              const std::vector<std::vector<Options>>& steps,
              const std::string& config = "",
              const std::set<std::string>& staticAttributes = {})
{
  cgir::RemoveBP(filename);
  fides::io::DataSetWriter writer(filename, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  if (!config.empty())
  {
    writer.SetAdiosConfigFile(config);
  }
  for (const auto& step : steps)
  {
    fides::OutputBuilder b;
    cgir::AddCellGridItem(b, "", step);
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
  }
  writer.Close();
}

void WritePDC(const std::string& filename,
              const std::string& engine,
              const std::vector<Items>& steps,
              const std::set<std::string>& staticAttributes = {})
{
  cgir::RemoveBP(filename);
  fides::io::DataSetWriter writer(filename, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  for (const auto& step : steps)
  {
    fides::OutputBuilder b;
    for (const auto& [name, opts] : step)
    {
      cgir::AddCellGridItem(b, name, opts);
    }
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
  }
  writer.Close();
}

bool CheckPartitions(const fides::OutputBuilder& ir,
                     const conduit::Node* item,
                     const std::vector<Options>& expected,
                     const std::string& label)
{
  const auto count = item ? cgir::NumberOfPartitions(*item) : 0;
  if (!Check(count == static_cast<conduit::index_t>(expected.size()),
             label + ": expected " + std::to_string(expected.size()) + " partitions, got " +
               std::to_string(count)))
  {
    return false;
  }
  bool ok = true;
  for (size_t p = 0; p < expected.size(); ++p)
  {
    ok = cgir::CheckCellGrid(ir,
                             (*item)["partitions"][static_cast<conduit::index_t>(p)],
                             expected[p],
                             label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
}

/// The single item of a cell grid read back (nullptr when there is none).
const conduit::Node* OnlyItem(const fides::OutputBuilder& ir)
{
  const conduit::Node& items = cgir::Items(ir);
  return items.number_of_children() == 1 ? &items[0] : nullptr;
}

/// Read \c filename step by step and check each step's partitions.
bool CheckPDSSteps(const std::string& filename,
                   const std::vector<std::vector<Options>>& steps,
                   const std::string& label)
{
  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
  fides::metadata::MetaData selections;
  bool ok = true;
  for (size_t step = 0; step < steps.size(); ++step)
  {
    const std::string where = label + " step " + std::to_string(step);
    if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
               where + ": PrepareNextStep failed"))
    {
      return false;
    }
    auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
    ok = CheckPartitions(*ir, OnlyItem(*ir), steps[step], where) && ok;
  }
  return ok;
}

bool CheckPDCSteps(const std::string& filename,
                   const std::vector<Items>& steps,
                   const std::string& label)
{
  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
  fides::metadata::MetaData selections;
  bool ok = true;
  for (size_t step = 0; step < steps.size(); ++step)
  {
    const std::string where = label + " step " + std::to_string(step);
    if (!Check(reader.PrepareNextStep(cgir::Paths(filename)) == fides::StepStatus::OK,
               where + ": PrepareNextStep failed"))
    {
      return false;
    }
    auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
    const conduit::Node& items = cgir::Items(*ir);
    if (!Check(items.number_of_children() == static_cast<conduit::index_t>(steps[step].size()),
               where + ": wrong number of items"))
    {
      ok = false;
      continue;
    }
    for (size_t i = 0; i < steps[step].size(); ++i)
    {
      const conduit::Node& item = items[static_cast<conduit::index_t>(i)];
      const std::string name = steps[step][i].first;
      ok = Check(item.has_child("name") && item["name"].as_string() == name,
                 where + ": item " + std::to_string(i) + " is not '" + name + "'") &&
        ok;
      ok = CheckPartitions(*ir, &item, steps[step][i].second, where + " item '" + name + "'") && ok;
    }
  }
  return ok;
}

/// Partitions that lack a cell type, in either way, next to ones that have
/// both, over several steps. The cell types differ from step to step, but
/// every step only uses cell types of the first.
bool TestPDS()
{
  const std::string filename = "test-cellgrid-missing-types-pds.bp";
  const std::vector<std::vector<Options>> steps{
    { Both(0.0), HexOnly(10.0), ZeroTets(20.0), TetOnly(30.0) },
    { HexOnly(40.0), TetOnly(50.0) },
    { HexOnly(60.0), ZeroTets(70.0) },
  };
  WritePDS(filename, "BP5", steps);
  bool ok = Check(cgir::NumberOfBlocks(filename) == 4,
                  "pds: expected 4 blocks, got " + std::to_string(cgir::NumberOfBlocks(filename)));
  ok = CheckPDSSteps(filename, steps, "pds") && ok;
  if (ok)
  {
    std::cout << "TestPDS passed" << std::endl;
  }
  return ok;
}

/// Collection items whose partitions lack cell types, over two steps,
/// next to an item without missing cell types.
bool TestCollection()
{
  const std::string filename = "test-cellgrid-missing-types-pdc.bp";
  const std::vector<Items> steps{
    { { "mixed", { HexOnly(0.0), TetOnly(10.0), ZeroTets(20.0) } }, { "full", { Both(30.0) } } },
    { { "mixed", { Both(40.0), HexOnly(50.0) } }, { "full", { Both(60.0), Both(70.0) } } },
  };
  WritePDC(filename, "BP5", steps);
  const bool ok = CheckPDCSteps(filename, steps, "pdc");
  if (ok)
  {
    std::cout << "TestCollection passed" << std::endl;
  }
  return ok;
}

/// The partitions VTK gives for grids made by vtkUnstructuredGridToCellGrid
/// (cgir::AddConvertedPartition), one per rank of a parallel "Convert To
/// Cell Grid": a partition with tetrahedra only next to ones with
/// hexahedra and tetrahedra, and with hexahedra only, as the partitions of
/// one cell grid and of one collection item.
bool TestConverted()
{
  const std::vector<std::pair<std::string, double>> grids{ { "tt", 0.0 },
                                                           { "hth", 10.0 },
                                                           { "h", 20.0 } };
  // The partitions written, as one item "mixed" of all three and one item
  // "hexes" of the last.
  auto build = [&](fides::OutputBuilder& b, bool collection) {
    conduit::Node& mixed = cgir::AddItem(b, collection ? "mixed" : "");
    for (const auto& [kinds, x0] : grids)
    {
      cgir::AddConvertedPartition(b, mixed, kinds, x0);
    }
    if (collection)
    {
      conduit::Node& hexes = cgir::AddItem(b, "hexes");
      cgir::AddConvertedPartition(b, hexes, grids[2].first, grids[2].second);
    }
  };
  auto same = [&](const fides::OutputBuilder& written,
                  const conduit::Node& writtenItem,
                  const fides::OutputBuilder& read,
                  const conduit::Node& readItem,
                  const std::string& label) {
    const auto count = cgir::NumberOfPartitions(writtenItem);
    if (!Check(cgir::NumberOfPartitions(readItem) == count,
               label + ": expected " + std::to_string(count) + " partitions"))
    {
      return false;
    }
    bool ok = true;
    for (conduit::index_t p = 0; p < count; ++p)
    {
      ok = cgir::SameCellGrid(written,
                              writtenItem["partitions"][p],
                              read,
                              readItem["partitions"][p],
                              label + " partition " + std::to_string(p)) &&
        ok;
    }
    return ok;
  };

  bool ok = true;
  for (const bool collection : { false, true })
  {
    const std::string label = collection ? "converted pdc" : "converted pds";
    const std::string filename =
      std::string("test-cellgrid-missing-types-converted-") + (collection ? "pdc" : "pds") + ".bp";
    try
    {
      cgir::RemoveBP(filename);
      fides::OutputBuilder written;
      build(written, collection);
      {
        fides::io::DataSetWriter writer(filename, "BP5");
        writer.BeginStep();
        writer.Write(written);
        writer.EndStep();
        writer.Close();
      }
      auto ir = cgir::ReadIR(filename);
      const conduit::Node& items = cgir::Items(*ir);
      const conduit::Node& writtenItems = cgir::Items(written);
      if (!Check(items.number_of_children() == writtenItems.number_of_children(),
                 label + ": expected " + std::to_string(writtenItems.number_of_children()) +
                   " items"))
      {
        ok = false;
        continue;
      }
      for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
      {
        const std::string name = collection ? cgir::Items(written)[i]["name"].as_string() : "";
        ok = same(written, writtenItems[i], *ir, items[i], label + " item '" + name + "'") && ok;
      }
    }
    catch (const std::exception& e)
    {
      ok = Check(false, label + ": " + e.what());
    }
  }
  if (ok)
  {
    std::cout << "TestConverted passed" << std::endl;
  }
  return ok;
}

void WriteConfig(const std::string& path, const std::string& engine)
{
  std::ofstream out(path);
  out << "<?xml version=\"1.0\"?>\n<adios-config>\n  <io name=\"fides-write-io\">\n"
         "    <engine type=\""
      << engine << "\"/>\n  </io>\n</adios-config>\n";
}

bool TestErrors()
{
  const std::string filename = "test-cellgrid-missing-types-errors.bp";
  bool ok = true;
  auto expectThrow =
    [&](const std::function<void()>& write, const std::string& expected, const std::string& label) {
      ok = cgir::Throws(write, expected, label) && ok;
    };

  // Partitions that both have a cell type must still agree on it.
  Options tetsOrder2 = TetOnly(0.0);
  tetsOrder2.ShapeOrder = 2;
  expectThrow(
    [&]() {
      WritePDS(filename, "BP5", { { HexOnly(0.0), Both(0.0), tetsOrder2 } });
    },
    "Cell grid: partitions 1 and 2 differ: 'shape/vtkDGTet/order' is 1 vs 2",
    "errors: partitions disagree on a cell type both have");

  // Only a cell type without cells may have roles without data.
  {
    auto write = [&]() {
      fides::OutputBuilder b;
      conduit::Node& item = cgir::AddItem(b);
      cgir::AddCellGridPartition(b, item, Both(0.0));
      conduit::Node& attributes = item["partitions"][0]["cell_grid/attributes"];
      for (conduit::index_t a = 0; a < attributes.number_of_children(); ++a)
      {
        if (attributes[a]["name"].as_string() != "scalar0")
        {
          continue;
        }
        conduit::Node& perType = attributes[a]["per_cell_type"];
        for (conduit::index_t t = 0; t < perType.number_of_children(); ++t)
        {
          if (perType[t]["cell_type_name"].as_string() == "vtkDGHex")
          {
            // The values of scalar0 on the hexes: an array of no tuples.
            b.BindBuffer(
              perType[t]["roles/values"],
              "data",
              fides::Buffer(nullptr, 0, 8, fides::DataType::Float64, fides::MemorySpace::Host));
          }
        }
      }
      cgir::RemoveBP(filename);
      fides::io::DataSetWriter writer(filename, "BP5");
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    };
    expectThrow(write,
                "role 'values' of cell attribute 'scalar0' on cell type 'vtkDGHex' (variable "
                "'scalar0/vtkDGHex') has no data, but the partition has cells of that cell type",
                "errors: empty role on a cell type with cells");
  }

  // A cell type registered without cells must still be defined as in the
  // partitions with cells of it; the message says which partition has none.
  {
    // scalar0 is not defined on the tets that partition 1 registers.
    Options undefinedOnTets = ZeroTets(0.0);
    undefinedOnTets.Omit = { { "scalar0", "vtkDGTet" } };
    expectThrow(
      [&]() {
        WritePDS(filename, "BP5", { { Both(0.0), undefinedOnTets } });
      },
      "vs not set. Partition 1 registers cell type 'vtkDGTet' without cells.",
      "errors: cell type without cells that lacks an attribute");
  }

  // A later step may leave out cell types of the first, but not add any.
  expectThrow(
    [&]() {
      WritePDS(filename, "BP5", { { HexOnly(0.0) }, { Both(0.0) } });
    },
    "Cell grid differs from the first step written: cell type 'vtkDGTet' is new "
    "(partition 0)",
    "errors: cell type added in a later step");

  // Other engines than BP5 cannot write empty blocks.
  const std::string bp5Hint = "Only the BP5 and SST engines read empty blocks back, and this "
                              "file is written with the BP4Writer engine";
  expectThrow(
    [&]() {
      WritePDS(filename, "BP4", { { Both(0.0), HexOnly(0.0) } });
    },
    "Cell grid, partition 1: has no cells of cell type 'vtkDGTet', so it needs an "
    "empty block of variable",
    "errors: BP4, cell type not registered");
  expectThrow(
    [&]() {
      WritePDS(filename, "BP4", { { Both(0.0), HexOnly(0.0) } });
    },
    bp5Hint,
    "errors: BP4 refusal mentions BP5");
  expectThrow(
    [&]() {
      WritePDS(filename, "BP4", { { Both(0.0) }, { ZeroTets(0.0) } });
    },
    bp5Hint,
    "errors: BP4, cell type registered without cells in a later step");
  expectThrow(
    [&]() {
      WritePDC(filename, "BP4", { { { "x", { TetOnly(0.0), Both(0.0) } } } });
    },
    "Collection item 'x', partition 0: has no cells of cell type 'vtkDGHex'",
    "errors: BP4, collection item");

  // The engine opened decides, not the output mode: an XML file may pick
  // another engine.
  WriteConfig("bp4.xml", "BP4");
  WriteConfig("bp5.xml", "BP5");
  expectThrow(
    [&]() {
      WritePDS(filename, "BP5", { { Both(0.0), HexOnly(0.0) } }, "bp4.xml");
    },
    bp5Hint,
    "errors: XML picks BP4 under a BP5 output mode");
  try
  {
    const std::vector<std::vector<Options>> steps{ { Both(0.0), HexOnly(10.0) } };
    WritePDS(filename, "BP4", steps, "bp5.xml");
    ok = CheckPDSSteps(filename, steps, "XML picks BP5 under a BP4 output mode") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("errors: XML picks BP5 under a BP4 output mode: ") + e.what());
  }

  if (ok)
  {
    std::cout << "TestErrors passed" << std::endl;
  }
  return ok;
}

/// Rule 8 with partitions that lack cell types: the reader reuses the static
/// arrays of the first step for each partition and cell type, so with a
/// static attribute a partition keeps the cell types it had cells of then.
bool TestStatic()
{
  const std::string filename = "test-cellgrid-missing-types-static.bp";
  bool ok = true;
  auto expectThrow =
    [&](const std::function<void()>& write, const std::string& expected, const std::string& label) {
      ok = cgir::Throws(write, expected, label) && ok;
    };
  const std::string keep = "has static cell attributes, so each of its partitions must keep the "
                           "cell types it had cells of in the first step, but partition ";

  // A partition that gains a cell type would read back without its cells.
  expectThrow(
    [&]() {
      WritePDS(filename,
               "BP5",
               { { HexOnly(0.0), Both(10.0) }, { Both(0.0), Both(10.0) } },
               "",
               { "shape" });
    },
    "Cell grid " + keep +
      "0 has cells of [vtkDGHex, vtkDGTet] in this step and had cells of [vtkDGHex] in the first",
    "static: partition gains a cell type");
  // One that loses a cell type, by not registering it or by registering it
  // without cells, would keep static arrays for cells it no longer has.
  expectThrow(
    [&]() {
      WritePDS(filename,
               "BP5",
               { { Both(0.0), Both(10.0) }, { Both(0.0), HexOnly(10.0) } },
               "",
               { "shape" });
    },
    "Cell grid " + keep +
      "1 has cells of [vtkDGHex] in this step and had cells of [vtkDGHex, vtkDGTet] in the first",
    "static: partition loses a cell type");
  expectThrow(
    [&]() {
      WritePDS(filename,
               "BP5",
               { { Both(0.0), Both(10.0) }, { ZeroTets(0.0), Both(10.0) } },
               "",
               { "scalar0" });
    },
    "Cell grid " + keep + "0 has cells of [vtkDGHex] in this step",
    "static: partition loses the cells of a cell type, non-shape attribute static");
  // The cell types moving between partitions is a change too.
  expectThrow(
    [&]() {
      WritePDS(filename,
               "BP5",
               { { HexOnly(0.0), TetOnly(10.0) }, { TetOnly(0.0), HexOnly(10.0) } },
               "",
               { "shape" });
    },
    "Cell grid " + keep + "0 has cells of [vtkDGTet] in this step",
    "static: cell types swap partitions");
  expectThrow(
    [&]() {
      WritePDC(filename,
               "BP5",
               { { { "a", { HexOnly(0.0), Both(10.0) } }, { "b", { Both(20.0) } } },
                 { { "a", { Both(0.0), Both(10.0) } }, { "b", { Both(20.0) } } } },
               { "shape" });
    },
    "Collection item 'a' " + keep + "0 has cells of [vtkDGHex, vtkDGTet] in this step",
    "static: collection item partition gains a cell type");

  // Partitions that keep their cell types are written and read back, a cell
  // type left out in one step and registered without cells in another
  // included.
  try
  {
    const std::vector<std::vector<Options>> steps{
      { HexOnly(0.0), Both(10.0), TetOnly(20.0) },
      { ZeroTets(0.0), Both(10.0), TetOnly(20.0) },
      { HexOnly(0.0), Both(10.0), TetOnly(20.0) },
    };
    WritePDS(filename, "BP5", steps, "", { "shape" });
    ok = CheckPDSSteps(filename, steps, "static: cell types kept") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("static: cell types kept: ") + e.what());
  }

  if (ok)
  {
    std::cout << "TestStatic passed" << std::endl;
  }
  return ok;
}

/// Stream the steps of TestPDS over SST, writer and reader in one process.
/// SST keeps empty blocks like BP5. \c marshal is the writer's
/// MarshalMethod (BP5, the default, or the older BP).
bool TestSST(const std::string& marshal)
{
  const std::string filename = "test-cellgrid-missing-types-sst-" + marshal;
  const std::vector<std::vector<Options>> steps{
    { Both(0.0), HexOnly(10.0), ZeroTets(20.0), TetOnly(30.0) },
    { HexOnly(40.0), TetOnly(50.0) },
    { HexOnly(60.0), ZeroTets(70.0) },
  };
  // A contact file left by a killed run would make the reader wait for a dead writer.
  std::error_code ec;
  std::filesystem::remove(filename + ".sst", ec);
  // The writer's Open waits for the reader to connect, so it runs on its
  // own thread.
  std::string writeError;
  std::thread writer([&]() {
    try
    {
      fides::io::DataSetWriter w(filename, "SST");
      w.SetEngineParameters({ { "MarshalMethod", marshal } });
      for (const auto& step : steps)
      {
        fides::OutputBuilder b;
        cgir::AddCellGridItem(b, "", step);
        w.BeginStep();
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

  bool ok = true;
  try
  {
    fides::DataSourceParams sourceParams{ { "engine_type", "SST" } };
    fides::Params params{ { "source", sourceParams } };
    fides::io::DataSetReader reader(
      filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true, params);
    fides::metadata::MetaData selections;
    size_t step = 0;
    while (true)
    {
      const auto status = reader.PrepareNextStep(cgir::Paths(filename));
      if (status == fides::StepStatus::NotReady)
      {
        continue;
      }
      if (status == fides::StepStatus::EndOfStream)
      {
        break;
      }
      const std::string where = "sst (" + marshal + ") step " + std::to_string(step);
      if (!Check(step < steps.size(), where + ": more steps than written"))
      {
        ok = false;
        break;
      }
      auto ir = reader.ReadDataSet(cgir::Paths(filename), selections);
      ok = CheckPartitions(*ir, OnlyItem(*ir), steps[step], where) && ok;
      ++step;
    }
    ok = Check(step == steps.size(),
               "sst (" + marshal + "): read " + std::to_string(step) + " steps") &&
      ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, "sst (" + marshal + "): read failed: " + e.what());
  }
  writer.join();
  ok = Check(writeError.empty(), "sst (" + marshal + "): write failed: " + writeError) && ok;
  if (ok)
  {
    std::cout << "TestSST(" << marshal << ") passed" << std::endl;
  }
  return ok;
}

} // namespace

/// Without arguments, runs the file-based tests; with "sst", the SST test
/// (registered separately, since it needs ADIOS2 with SST).
int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized)
  {
    MPI_Init(nullptr, nullptr);
  }
#endif

  bool ok = true;
  if (argc > 1 && std::string(argv[1]) == "sst")
  {
    ok = TestSST("BP5");
    ok = TestSST("BP") && ok;
  }
  else
  {
    ok = TestPDS();
    ok = TestCollection() && ok;
    ok = TestConverted() && ok;
    ok = TestErrors() && ok;
    ok = TestStatic() && ok;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
