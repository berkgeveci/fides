//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// vtkCellGrid writes whose partitions do not all have cells of every cell
// type: a cell type a partition does not register, and one it registers
// with zero cells. Both are written as empty blocks, which only BP5 and SST
// can read back, and both read back as a partition without that cell type.
// Covers partitioned datasets and collection items over several steps,
// grids converted from unstructured grids (ParaView's "Convert To Cell
// Grid"), whose cell types share arrays,
// partitions that disagree on a cell type they both have, the refusal on
// other engines, judged from the engine actually opened, and streaming over
// SST.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>

#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkDataSetAttributes.h>
#include <vtkInformation.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace
{

using cgtest::Check;
using Options = cgtest::CellGridOptions;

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

vtkSmartPointer<vtkPartitionedDataSet> GridPDS(const std::vector<Options>& opts)
{
  std::vector<vtkSmartPointer<vtkCellGrid>> grids;
  grids.reserve(opts.size());
  for (const auto& o : opts)
  {
    grids.push_back(cgtest::BuildCellGrid(o));
  }
  return cgtest::MakePDS(grids);
}

/// One collection item per entry: its name and its partitions.
using Items = std::vector<std::pair<std::string, std::vector<Options>>>;

vtkSmartPointer<vtkPartitionedDataSetCollection> MakePDC(const Items& items)
{
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  for (unsigned int i = 0; i < items.size(); ++i)
  {
    pdc->SetPartitionedDataSet(i, GridPDS(items[i].second));
    pdc->GetMetaData(i)->Set(vtkCompositeDataSet::NAME(), items[i].first.c_str());
  }
  return pdc;
}

/// Write one partitioned dataset per step. With \c config, the engine
/// comes from that ADIOS2 XML file and \c engine is only the output mode.
void WritePDS(const std::string& filename,
              const std::string& engine,
              const std::vector<std::vector<Options>>& steps,
              const std::string& config = "",
              const std::vector<std::string>& staticAttributes = {})
{
  cgtest::RemoveBP(filename);
  fides::io::FidesDataSetWriter writer(filename, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  if (!config.empty())
  {
    writer.SetAdiosConfigFile(config);
  }
  for (const auto& step : steps)
  {
    writer.BeginStep();
    writer.Write(GridPDS(step));
    writer.EndStep();
  }
  writer.Close();
}

void WritePDC(const std::string& filename,
              const std::string& engine,
              const std::vector<Items>& steps,
              const std::vector<std::string>& staticAttributes = {})
{
  cgtest::RemoveBP(filename);
  fides::io::FidesDataSetWriter writer(filename, engine);
  writer.SetStaticCellAttributes(staticAttributes);
  for (const auto& step : steps)
  {
    writer.BeginStep();
    writer.WriteCollection(MakePDC(step));
    writer.EndStep();
  }
  writer.Close();
}

bool CheckPartitions(vtkPartitionedDataSet* pds,
                     const std::vector<Options>& expected,
                     const std::string& label)
{
  if (!Check(pds && pds->GetNumberOfPartitions() == expected.size(),
             label + ": expected " + std::to_string(expected.size()) + " partitions, got " +
               std::to_string(pds ? pds->GetNumberOfPartitions() : 0)))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int p = 0; p < expected.size(); ++p)
  {
    ok = cgtest::CheckCellGrid(pds->GetPartitionAsDataObject(p),
                               expected[p],
                               label + " partition " + std::to_string(p)) &&
      ok;
  }
  return ok;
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
    if (!Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
               where + ": PrepareNextStep failed"))
    {
      return false;
    }
    auto container =
      reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
    ok = CheckPartitions(fides::GetAsVTKPDS(*container), steps[step], where) && ok;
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
    if (!Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
               where + ": PrepareNextStep failed"))
    {
      return false;
    }
    auto container =
      reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
    auto pdc = fides::GetAsVTKPDC(*container);
    if (!Check(pdc && pdc->GetNumberOfPartitionedDataSets() == steps[step].size(),
               where + ": wrong number of items"))
    {
      ok = false;
      continue;
    }
    for (unsigned int i = 0; i < steps[step].size(); ++i)
    {
      ok = CheckPartitions(pdc->GetPartitionedDataSet(i),
                           steps[step][i].second,
                           where + " item '" + steps[step][i].first + "'") &&
        ok;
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
  bool ok =
    Check(cgtest::NumberOfBlocks(filename) == 4,
          "pds: expected 4 blocks, got " + std::to_string(cgtest::NumberOfBlocks(filename)));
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

/// Grids as vtkUnstructuredGridToCellGrid makes them, one per rank of a
/// parallel "Convert To Cell Grid": a partition with tetrahedra only next
/// to ones with hexahedra and tetrahedra, and with hexahedra only, as the
/// partitions of one data set and of one collection item.
bool TestConverted()
{
  const std::vector<vtkSmartPointer<vtkCellGrid>> grids{ cgtest::ConvertedGrid("tt", 0.0),
                                                         cgtest::ConvertedGrid("hth", 10.0),
                                                         cgtest::ConvertedGrid("h", 20.0) };
  for (const auto& grid : grids)
  {
    if (!Check(grid != nullptr, "converted: the conversion gave no cell grid"))
    {
      return false;
    }
  }
  auto check = [&](vtkPartitionedDataSet* pds, const std::string& label) {
    if (!Check(pds && pds->GetNumberOfPartitions() == grids.size(),
               label + ": expected " + std::to_string(grids.size()) + " partitions"))
    {
      return false;
    }
    bool same = true;
    for (unsigned int p = 0; p < grids.size(); ++p)
    {
      same = cgtest::SameCellGrid(grids[p],
                                  pds->GetPartitionAsDataObject(p),
                                  label + " partition " + std::to_string(p)) &&
        same;
    }
    return same;
  };

  bool ok = true;
  try
  {
    const std::string filename = "test-cellgrid-missing-types-converted-pds.bp";
    cgtest::RemoveBP(filename);
    fides::io::FidesDataSetWriter writer(filename, "BP5");
    writer.BeginStep();
    writer.Write(cgtest::MakePDS(grids));
    writer.EndStep();
    writer.Close();
    auto container = cgtest::ReadVTK(filename);
    ok = check(fides::GetAsVTKPDS(*container), "converted pds") && ok;
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("converted pds: ") + e.what());
  }
  try
  {
    const std::string filename = "test-cellgrid-missing-types-converted-pdc.bp";
    cgtest::RemoveBP(filename);
    auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
    pdc->SetPartitionedDataSet(0, cgtest::MakePDS(grids));
    pdc->GetMetaData(0u)->Set(vtkCompositeDataSet::NAME(), "mixed");
    pdc->SetPartitionedDataSet(1, cgtest::MakePDS({ grids[2] }));
    pdc->GetMetaData(1u)->Set(vtkCompositeDataSet::NAME(), "hexes");
    fides::io::FidesDataSetWriter writer(filename, "BP5");
    writer.BeginStep();
    writer.WriteCollection(pdc);
    writer.EndStep();
    writer.Close();
    auto container = cgtest::ReadVTK(filename);
    auto read = fides::GetAsVTKPDC(*container);
    if (Check(read && read->GetNumberOfPartitionedDataSets() == 2,
              "converted pdc: expected 2 items"))
    {
      ok = check(read->GetPartitionedDataSet(0), "converted pdc item 'mixed'") && ok;
      auto* hexes = read->GetPartitionedDataSet(1);
      ok = Check(hexes->GetNumberOfPartitions() == 1, "converted pdc item 'hexes': 1 partition") &&
        cgtest::SameCellGrid(
             grids[2], hexes->GetPartitionAsDataObject(0), "converted pdc item 'hexes'") &&
        ok;
    }
    else
    {
      ok = false;
    }
  }
  catch (const std::exception& e)
  {
    ok = Check(false, std::string("converted pdc: ") + e.what());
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
      ok = cgtest::Throws(write, expected, label) && ok;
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
      auto grid = cgtest::BuildCellGrid(Both(0.0));
      grid->GetAttributes(vtkStringToken("scalar0"))->GetArray("vtkDGHex")->SetNumberOfTuples(0);
      cgtest::RemoveBP(filename);
      fides::io::FidesDataSetWriter writer(filename, "BP5");
      writer.BeginStep();
      writer.Write(cgtest::MakePDS({ grid }));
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
    auto write = [&]() {
      auto grid = cgtest::BuildCellGrid(ZeroTets(0.0));
      grid->GetCellAttributeByName("scalar0")->SetCellTypeInfo(vtkStringToken("vtkDGTet"),
                                                               vtkCellAttribute::CellTypeInfo{});
      cgtest::RemoveBP(filename);
      fides::io::FidesDataSetWriter writer(filename, "BP5");
      writer.BeginStep();
      writer.Write(cgtest::MakePDS({ cgtest::BuildCellGrid(Both(0.0)), grid }));
      writer.EndStep();
    };
    expectThrow(write,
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
      ok = cgtest::Throws(write, expected, label) && ok;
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
  // The writer's Open waits for the reader to connect, so it runs on its
  // own thread.
  std::string writeError;
  std::thread writer([&]() {
    try
    {
      fides::io::FidesDataSetWriter w(filename, "SST");
      w.SetEngineParameters({ { "MarshalMethod", marshal } });
      for (const auto& step : steps)
      {
        w.BeginStep();
        w.Write(GridPDS(step));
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
      const auto status = reader.PrepareNextStep(cgtest::Paths(filename));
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
      auto container =
        reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
      ok = CheckPartitions(fides::GetAsVTKPDS(*container), steps[step], where) && ok;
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
