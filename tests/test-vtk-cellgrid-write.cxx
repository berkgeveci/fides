//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round-trip tests for the vtkCellGrid write path (partitioned datasets of
// cell grids): a minimal one-cell vtkDGHex grid with source-spec extras,
// several partitions with mixed cell types, empty partitions, several steps,
// field selection, grids made by vtkUnstructuredGridToCellGrid (whose cell
// types share their arrays), and the structure checks that reject partitions which
// cannot be written as one block per partition.

#include "CellGridTestUtils.h"

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkCellMetadata.h>
#include <vtkDGCell.h>
#include <vtkDGHex.h>
#include <vtkDataArray.h>
#include <vtkDataSetAttributes.h>
#include <vtkDoubleArray.h>
#include <vtkFiltersCellGrid.h>
#include <vtkIOCellGrid.h>
#include <vtkImageData.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkTypeInt32Array.h>
#include <vtkUnsignedCharArray.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <filesystem>
#include <iostream>
#include <mutex>
#include <string>
#include <system_error>
#include <unordered_map>

namespace
{

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

/// BP5 outputs are directories — std::filesystem::remove_all clears
/// them between runs.
void RemoveBP(const std::string& filename)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
}

/// vtkCellMetadata::NewInstance returns nullptr unless the cellgrid
/// cell-type / responder registries have been populated; both Filters
/// and IO modules contribute. call_once so the test stays drop-in.
void EnsureCellGridRegistration()
{
  static std::once_flag once;
  std::call_once(once, []() {
    vtkFiltersCellGrid::RegisterCellsAndResponders();
    vtkIOCellGrid::RegisterCellsAndResponders();
  });
}

/// Build a one-cell vtkDGHex cellgrid on the unit cube with:
///  * a shape attribute backed by 8 corner points (HGRAD/C/order-1,
///    DOF-sharing on "coordinates")
///  * a discontinuous scalar0 attribute, 8 values per cell (one per
///    corner, no DOF-sharing)
/// The shape and scalar0 attributes share the connectivity array.
vtkSmartPointer<vtkCellGrid> BuildMinimalCellGrid()
{
  EnsureCellGridRegistration();

  auto cg = vtkSmartPointer<vtkCellGrid>::New();
  cg->Initialize();

  // Register the cell type. Discard the returned pointer — registering
  // attaches the metadata to the grid.
  vtkCellMetadata::NewInstance(vtkStringToken("vtkDGHex"), cg);

  // 8 corner points of the unit cube (shared coords). Group name
  // "coordinates" matches the DOFSharing token used on the shape
  // attribute below, which is how the reader hooks up shared DOFs.
  auto points = vtkSmartPointer<vtkDoubleArray>::New();
  points->SetName("dg points");
  points->SetNumberOfComponents(3);
  points->SetNumberOfTuples(8);
  for (int i = 0; i < 8; i++)
  {
    double x = (i & 1) ? 1.0 : 0.0;
    double y = (i & 2) ? 1.0 : 0.0;
    double z = (i & 4) ? 1.0 : 0.0;
    points->SetTuple3(i, x, y, z);
  }
  cg->GetAttributes(vtkStringToken("coordinates"))->AddArray(points);

  // One cell of 8 corners, connectivity stored as one tuple of 8
  // components (vtkDGHex convention).
  auto conn = vtkSmartPointer<vtkTypeInt32Array>::New();
  conn->SetName("conn");
  conn->SetNumberOfComponents(8);
  conn->SetNumberOfTuples(1);
  for (int i = 0; i < 8; i++)
  {
    conn->SetTypedComponent(0, i, i);
  }
  cg->GetAttributes(vtkStringToken("vtkDGHex"))->AddArray(conn);

  // Shape attribute (ℝ³, 3 components, DOF sharing on "coordinates").
  auto shapeAttr = vtkSmartPointer<vtkCellAttribute>::New();
  shapeAttr->Initialize(vtkStringToken("shape"), vtkStringToken("ℝ³"), 3);
  cg->AddCellAttribute(shapeAttr);
  cg->SetShapeAttribute(shapeAttr);

  vtkCellAttribute::CellTypeInfo shapeInfo;
  shapeInfo.FunctionSpace = vtkStringToken("HGRAD");
  shapeInfo.Basis = vtkStringToken("C");
  shapeInfo.Order = 1;
  shapeInfo.DOFSharing = vtkStringToken("coordinates");
  shapeInfo.ArraysByRole[vtkStringToken("values")] = points;
  shapeInfo.ArraysByRole[vtkStringToken("connectivity")] = conn;
  shapeAttr->SetCellTypeInfo(vtkStringToken("vtkDGHex"), shapeInfo);

  // vtkDGCell source-spec extras owned by the shape attribute: a nodal
  // ghost-marks array (four real corners, four ghost) plus a non-zero
  // pick offset and the blanked flag. These live on the CellSpec, not in
  // ArraysByRole, and exercise the source-spec write/read paths.
  auto ghost = vtkSmartPointer<vtkUnsignedCharArray>::New();
  ghost->SetName("ghostnodes");
  ghost->SetNumberOfComponents(1);
  ghost->SetNumberOfTuples(8);
  for (int i = 0; i < 8; i++)
  {
    ghost->SetValue(i, (i >= 4) ? 1 : 0);
  }
  cg->GetAttributes(vtkStringToken("vtkDGHex"))->AddArray(ghost);

  if (auto* dgCell = vtkDGCell::SafeDownCast(cg->GetCellType(vtkStringToken("vtkDGHex"))))
  {
    auto& spec = dgCell->GetCellSpec();
    spec.NodalGhostMarks = ghost;
    spec.Offset = 7;
    spec.Blanked = true;
  }

  // scalar0 attribute: discontinuous, 8 DOFs per cell.
  auto scalar0Data = vtkSmartPointer<vtkDoubleArray>::New();
  scalar0Data->SetName("dg scalar0");
  scalar0Data->SetNumberOfComponents(1);
  scalar0Data->SetNumberOfTuples(8);
  for (int i = 0; i < 8; i++)
  {
    scalar0Data->SetValue(i, 42.0 + i);
  }
  cg->GetAttributes(vtkStringToken("scalar0"))->AddArray(scalar0Data);

  auto scalar0Attr = vtkSmartPointer<vtkCellAttribute>::New();
  scalar0Attr->Initialize(vtkStringToken("scalar0"), vtkStringToken("ℝ¹"), 1);
  cg->AddCellAttribute(scalar0Attr);

  vtkCellAttribute::CellTypeInfo scalar0Info;
  scalar0Info.FunctionSpace = vtkStringToken("HGRAD");
  scalar0Info.Basis = vtkStringToken("C");
  scalar0Info.Order = 1;
  scalar0Info.ArraysByRole[vtkStringToken("values")] = scalar0Data;
  scalar0Info.ArraysByRole[vtkStringToken("connectivity")] = conn;
  scalar0Attr->SetCellTypeInfo(vtkStringToken("vtkDGHex"), scalar0Info);

  return cg;
}

bool TestCellGridRoundTrip()
{
  EnsureCellGridRegistration();
  const std::string filename = "test-vtk-cellgrid-write.bp";
  RemoveBP(filename);

  auto cg = BuildMinimalCellGrid();

  // Write
  {
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(1);
    pds->SetPartition(0, cg);

    fides::io::FidesDataSetWriter writer(filename);
    writer.BeginStep();
    writer.Write(pds);
    writer.EndStep();
    writer.Close();
  }

  // Read back — the schema was embedded in the BP file, so the reader
  // can use the BPFile mode without an external JSON.
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = filename;

  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool ok = Check(output->GetNumberOfPartitions() == 1,
                  "round-trip: expected 1 partition, got " +
                    std::to_string(output->GetNumberOfPartitions()));

  auto* readCg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
  ok = ok && Check(readCg != nullptr, "round-trip: expected vtkCellGrid partition");
  if (!readCg)
  {
    return ok;
  }

  // Two attributes: shape + scalar0.
  ok = ok &&
    Check(readCg->GetCellAttributeIds().size() == 2,
          "round-trip: expected 2 cell attributes, got " +
            std::to_string(readCg->GetCellAttributeIds().size()));

  auto* shapeRead = readCg->GetShapeAttribute();
  ok = ok && Check(shapeRead != nullptr, "round-trip: missing shape attribute");
  if (shapeRead)
  {
    ok = ok &&
      Check(shapeRead->GetName().Data() == std::string("shape"),
            "round-trip: shape attribute name mismatch (" + shapeRead->GetName().Data() + ")");
    ok = ok && Check(shapeRead->GetNumberOfComponents() == 3, "round-trip: shape components != 3");
    auto info = shapeRead->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    ok = ok &&
      Check(info.FunctionSpace.Data() == std::string("HGRAD"),
            "round-trip: shape function_space mismatch (" + info.FunctionSpace.Data() + ")");
    ok = ok && Check(info.Order == 1, "round-trip: shape order mismatch");
  }

  auto* scalar0Read = readCg->GetCellAttributeByName("scalar0");
  ok = ok && Check(scalar0Read != nullptr, "round-trip: missing scalar0 attribute");
  if (scalar0Read)
  {
    ok =
      ok && Check(scalar0Read->GetNumberOfComponents() == 1, "round-trip: scalar0 components != 1");
    auto info = scalar0Read->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    // The reader's zero-copy materialization returns a
    // vtkAOSDataArrayTemplate<double>, not a vtkDoubleArray, so look it
    // up as vtkDataArray and use the type-erased accessor.
    auto* valuesArr = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    ok = ok && Check(valuesArr != nullptr, "round-trip: scalar0 values array missing");
    if (valuesArr)
    {
      ok = ok &&
        Check(valuesArr->GetNumberOfTuples() == 8,
              "round-trip: scalar0 wrong tuple count " +
                std::to_string(valuesArr->GetNumberOfTuples()));
      bool valuesMatch = true;
      for (vtkIdType i = 0; i < 8 && i < valuesArr->GetNumberOfTuples(); i++)
      {
        if (std::abs(valuesArr->GetComponent(i, 0) - (42.0 + i)) > 1e-12)
        {
          valuesMatch = false;
          break;
        }
      }
      ok = ok && Check(valuesMatch, "round-trip: scalar0 values mismatch");
    }
  }

  // vtkDGCell source spec: NodalGhostMarks, Offset, and Blanked must
  // round-trip, and the ghost-node array must NOT have leaked into the
  // shape attribute's ArraysByRole (it is a source field, not a role).
  auto* dgRead = vtkDGCell::SafeDownCast(readCg->GetCellType(vtkStringToken("vtkDGHex")));
  ok = ok && Check(dgRead != nullptr, "round-trip: vtkDGHex metadata missing on read");
  if (dgRead)
  {
    const auto& spec = dgRead->GetCellSpec();
    ok = ok &&
      Check(spec.Offset == 7,
            "round-trip: source Offset mismatch (" + std::to_string(spec.Offset) + ")");
    ok = ok && Check(spec.Blanked, "round-trip: source Blanked expected true");
    auto* ghostRead = spec.NodalGhostMarks;
    ok = ok && Check(ghostRead != nullptr, "round-trip: NodalGhostMarks missing");
    if (ghostRead)
    {
      ok = ok &&
        Check(ghostRead->GetNumberOfTuples() == 8, "round-trip: ghost marks wrong tuple count");
      bool ghostMatch = true;
      for (vtkIdType i = 0; i < 8 && i < ghostRead->GetNumberOfTuples(); i++)
      {
        if (std::abs(ghostRead->GetComponent(i, 0) - ((i >= 4) ? 1.0 : 0.0)) > 1e-12)
        {
          ghostMatch = false;
          break;
        }
      }
      ok = ok && Check(ghostMatch, "round-trip: ghost marks mismatch");
    }
  }
  if (shapeRead)
  {
    auto info = shapeRead->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    ok = ok &&
      Check(info.ArraysByRole.find(vtkStringToken("ghost-node")) == info.ArraysByRole.end(),
            "round-trip: ghost-node leaked into shape ArraysByRole");
  }

  if (ok)
  {
    std::cout << "TestCellGridRoundTrip passed" << std::endl;
  }
  return ok;
}

/// Write \c grids as one partitioned dataset per step.
void WritePDS(const std::string& filename,
              const std::vector<std::vector<vtkSmartPointer<vtkCellGrid>>>& steps,
              const std::vector<std::string>* fields = nullptr,
              bool withTime = false,
              const std::vector<std::string>& staticAttributes = {})
{
  fides::io::FidesDataSetWriter writer(filename);
  if (fields)
  {
    writer.SetWriteFields(*fields);
  }
  writer.SetStaticCellAttributes(staticAttributes);
  for (size_t step = 0; step < steps.size(); ++step)
  {
    writer.BeginStep();
    if (withTime)
    {
      writer.SetCurrentTime(0.5 * static_cast<double>(step));
    }
    writer.Write(cgtest::MakePDS(steps[step]));
    writer.EndStep();
  }
  writer.Close();
}

/// Three partitions with two cell types each, distinct values per
/// partition, and an empty (zero-cell) partition in the middle that the
/// writer skips.
bool TestMultiPartition()
{
  const std::string filename = "test-vtk-cellgrid-write-multi.bp";
  cgtest::RemoveBP(filename);

  std::vector<cgtest::CellGridOptions> opts(3);
  for (size_t i = 0; i < opts.size(); ++i)
  {
    opts[i].CellTypes = { "vtkDGHex", "vtkDGTet" };
    opts[i].CellsPerType = static_cast<int>(i) + 1;
    opts[i].Offset = 10.0 * static_cast<double>(i);
    opts[i].Scalars = { "scalar0", "scalar1" };
  }
  cgtest::CellGridOptions empty = opts[0];
  empty.CellsPerType = 0;

  WritePDS(filename,
           { { cgtest::BuildCellGrid(opts[0]),
               cgtest::BuildCellGrid(empty),
               cgtest::BuildCellGrid(opts[1]),
               cgtest::BuildCellGrid(opts[2]) } });

  bool ok = cgtest::Check(cgtest::NumberOfBlocks(filename) == 3,
                          "multi-partition: expected 3 blocks, got " +
                            std::to_string(cgtest::NumberOfBlocks(filename)));
  auto container = cgtest::ReadVTK(filename);
  auto output = fides::GetAsVTKPDS(*container);
  if (!cgtest::Check(output->GetNumberOfPartitions() == 3,
                     "multi-partition: expected 3 partitions, got " +
                       std::to_string(output->GetNumberOfPartitions())))
  {
    return false;
  }
  for (unsigned int i = 0; i < 3; ++i)
  {
    ok = cgtest::CheckCellGrid(
           output->GetPartitionAsDataObject(i), opts[i], "multi-partition " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestMultiPartition passed" << std::endl;
  }
  return ok;
}

/// A grid written next to its own ShallowCopy and DeepCopy. vtkCellGrid
/// keeps its cell types in an unordered map, and a copy adds them to the
/// new grid in the order it iterates the source, which can leave the copy
/// reporting a different GetCellTypes() order than the original. VTK
/// filters copy their inputs routinely, so partitions with the same
/// content but different copy histories must not be treated as having
/// different structures.
bool TestPartitionOrder()
{
  const std::string filename = "test-vtk-cellgrid-write-order.bp";
  cgtest::RemoveBP(filename);

  cgtest::CellGridOptions opts;
  opts.CellTypes = { "vtkDGHex", "vtkDGTet" };
  opts.Scalars = { "scalar0", "scalar1" };

  auto original = cgtest::BuildCellGrid(opts);
  auto shallow = vtkSmartPointer<vtkCellGrid>::New();
  shallow->ShallowCopy(original);
  auto deep = vtkSmartPointer<vtkCellGrid>::New();
  deep->DeepCopy(original);
  const std::vector<vtkSmartPointer<vtkCellGrid>> grids{ original, shallow, deep };

  if (original->GetCellTypes() == shallow->GetCellTypes() &&
      original->GetCellTypes() == deep->GetCellTypes())
  {
    // Not a failure: the writer is fine either way, but this case is then
    // not exercised by this VTK and standard library.
    std::cout << "TestPartitionOrder: note: the copies report the same cell type order as "
                 "the original"
              << std::endl;
  }

  bool ok = true;
  try
  {
    WritePDS(filename, { grids });
  }
  catch (const std::exception& e)
  {
    return Check(false, std::string("partition order: write failed: ") + e.what());
  }

  auto container = cgtest::ReadVTK(filename);
  auto output = fides::GetAsVTKPDS(*container);
  if (!cgtest::Check(output && output->GetNumberOfPartitions() == grids.size(),
                     "partition order: expected " + std::to_string(grids.size()) + " partitions"))
  {
    return false;
  }
  for (unsigned int i = 0; i < grids.size(); ++i)
  {
    ok = cgtest::CheckCellGrid(
           output->GetPartitionAsDataObject(i), opts, "partition order " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestPartitionOrder passed" << std::endl;
  }
  return ok;
}

/// Three steps with time values, read back by streaming. By default every
/// attribute is dynamic; with the shape marked static the reader keeps the
/// first step's points while the scalars change every step.
bool TestSteps(bool staticShape)
{
  const std::string filename =
    std::string("test-vtk-cellgrid-write-steps") + (staticShape ? "-static" : "") + ".bp";
  const std::string label = staticShape ? "static steps" : "steps";
  cgtest::RemoveBP(filename);

  std::vector<cgtest::CellGridOptions> opts(3);
  std::vector<std::vector<vtkSmartPointer<vtkCellGrid>>> steps;
  for (size_t step = 0; step < opts.size(); ++step)
  {
    opts[step].Offset = 10.0 * static_cast<double>(step);
    steps.push_back({ cgtest::BuildCellGrid(opts[step]), cgtest::BuildCellGrid(opts[step]) });
  }
  WritePDS(filename,
           steps,
           nullptr,
           /*withTime=*/true,
           staticShape ? std::vector<std::string>{ "shape" } : std::vector<std::string>{});

  bool ok = true;
  {
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    auto md = reader.ReadMetaData(cgtest::Paths(filename));
    ok = cgtest::Check(md.Has(fides::keys::TIME_ARRAY()), "steps: missing time array") && ok;
    if (md.Has(fides::keys::TIME_ARRAY()))
    {
      const auto& times = md.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY()).Data;
      ok = cgtest::Check(times == std::vector<double>{ 0.0, 0.5, 1.0 },
                         "steps: unexpected time values") &&
        ok;
    }
  }

  fides::io::DataSetReader reader(
    filename, fides::io::DataSetReader::DataModelInput::BPFile, /*streamSteps=*/true);
  fides::metadata::MetaData selections;
  for (size_t step = 0; step < opts.size(); ++step)
  {
    if (!cgtest::Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::OK,
                       "steps: PrepareNextStep failed at step " + std::to_string(step)))
    {
      return false;
    }
    auto container =
      reader.ReadDataSet(cgtest::Paths(filename), selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    ok = cgtest::Check(output->GetNumberOfPartitions() == 2,
                       "steps: expected 2 partitions at step " + std::to_string(step)) &&
      ok;
    for (unsigned int i = 0; i < output->GetNumberOfPartitions(); ++i)
    {
      ok = cgtest::CheckCellGrid(output->GetPartitionAsDataObject(i),
                                 opts[step],
                                 label + ": step " + std::to_string(step) + " partition " +
                                   std::to_string(i),
                                 staticShape ? std::optional<double>(0.0) : std::nullopt) &&
        ok;
    }
  }
  ok =
    cgtest::Check(reader.PrepareNextStep(cgtest::Paths(filename)) == fides::StepStatus::EndOfStream,
                  "steps: expected end of stream after 3 steps") &&
    ok;
  if (ok)
  {
    std::cout << "TestSteps(" << label << ") passed" << std::endl;
  }
  return ok;
}

/// SetWriteFields applies to cell attributes; the shape is always kept.
bool TestFieldSelection()
{
  const std::string filename = "test-vtk-cellgrid-write-fields.bp";
  cgtest::RemoveBP(filename);

  cgtest::CellGridOptions o;
  o.Scalars = { "scalar0", "scalar1" };
  const std::vector<std::string> fields{ "scalar1" };
  WritePDS(filename, { { cgtest::BuildCellGrid(o) } }, &fields);

  auto container = cgtest::ReadVTK(filename);
  auto output = fides::GetAsVTKPDS(*container);
  auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
  if (!cgtest::Check(cg != nullptr, "fields: expected a vtkCellGrid partition"))
  {
    return false;
  }
  bool ok = cgtest::Check(cg->GetCellAttributeIds().size() == 2,
                          "fields: expected shape + scalar1, got " +
                            std::to_string(cg->GetCellAttributeIds().size()) + " attributes");
  ok = cgtest::Check(cg->GetShapeAttribute() != nullptr, "fields: shape dropped") && ok;
  ok = cgtest::Check(cg->GetCellAttributeByName("scalar1") != nullptr, "fields: scalar1 missing") &&
    ok;
  ok = cgtest::Check(cg->GetCellAttributeByName("scalar0") == nullptr,
                     "fields: scalar0 written although not selected") &&
    ok;
  if (ok)
  {
    std::cout << "TestFieldSelection passed" << std::endl;
  }
  return ok;
}

/// Two partitions made by vtkUnstructuredGridToCellGrid, each with hexes
/// and tets, written with Write and read back. Each field is one array
/// shared by both cell types; the writer names it after each cell type, so
/// it is written and read back once per cell type, and every attribute must
/// still read back with the cell counts, ranges and values written.
bool TestConvertedGrid()
{
  const std::string filename = "test-vtk-cellgrid-write-converted.bp";
  cgtest::RemoveBP(filename);

  const std::vector<vtkSmartPointer<vtkCellGrid>> grids{ cgtest::ConvertedGrid("hthh", 0.0),
                                                         cgtest::ConvertedGrid("tht", 20.0) };
  if (!cgtest::Check(grids[0] && grids[1], "converted: the conversion gave no cell grid"))
  {
    return false;
  }
  try
  {
    WritePDS(filename, { grids });
  }
  catch (const std::exception& e)
  {
    return cgtest::Check(false, std::string("converted: write failed: ") + e.what());
  }

  auto container = cgtest::ReadVTK(filename);
  auto output = fides::GetAsVTKPDS(*container);
  if (!cgtest::Check(output && output->GetNumberOfPartitions() == grids.size(),
                     "converted: expected " + std::to_string(grids.size()) + " partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int i = 0; i < grids.size(); ++i)
  {
    ok = cgtest::SameCellGrid(
           grids[i], output->GetPartitionAsDataObject(i), "converted " + std::to_string(i)) &&
      ok;
  }
  if (ok)
  {
    std::cout << "TestConvertedGrid passed" << std::endl;
  }
  return ok;
}

/// Partitions that cannot be written as one block per partition are
/// rejected with a message naming the problem.
bool TestStructureErrors()
{
  const std::string filename = "test-vtk-cellgrid-write-errors.bp";
  bool ok = true;

  auto expectThrow = [&](const std::vector<std::vector<vtkSmartPointer<vtkCellGrid>>>& steps,
                         const std::string& expected,
                         const std::string& label) {
    cgtest::RemoveBP(filename);
    ok = cgtest::Throws([&]() { WritePDS(filename, steps); }, expected, label) && ok;
  };

  cgtest::CellGridOptions base;
  cgtest::CellGridOptions order2 = base;
  order2.ShapeOrder = 2;
  expectThrow({ { cgtest::BuildCellGrid(base), cgtest::BuildCellGrid(order2) } },
              "shape/vtkDGHex/order",
              "errors: partitions with different shape order");

  cgtest::CellGridOptions floats = base;
  floats.FloatScalars = true;
  expectThrow({ { cgtest::BuildCellGrid(base), cgtest::BuildCellGrid(floats) } },
              "variable 'scalar0/vtkDGHex'",
              "errors: partitions with different element types");

  cgtest::CellGridOptions twoTypes;
  twoTypes.CellTypes = { "vtkDGHex", "vtkDGTet" };
  cgtest::CellGridOptions noTets = twoTypes;
  noTets.CellCounts = { 2, 0 };
  expectThrow({ { cgtest::BuildCellGrid(twoTypes), cgtest::BuildCellGrid(noTets) } },
              "must have cells of every cell type",
              "errors: partition without cells of a registered cell type");

  cgtest::CellGridOptions more = base;
  more.Scalars = { "scalar0", "scalar1" };
  expectThrow({ { cgtest::BuildCellGrid(base) }, { cgtest::BuildCellGrid(more) } },
              "cannot change between steps",
              "errors: structure changed between steps");

  cgtest::RemoveBP(filename);
  ok = cgtest::Throws(
         [&]() {
           WritePDS(filename,
                    { { cgtest::BuildCellGrid(base) },
                      { cgtest::BuildCellGrid(base), cgtest::BuildCellGrid(base) } },
                    nullptr,
                    false,
                    { "shape" });
         },
         "cannot change or disappear between steps, but this MPI rank has 2 partitions in this "
         "step and had 1 in the first",
         "errors: partition count changed with a static shape") &&
    ok;

  {
    cgtest::RemoveBP(filename);
    vtkNew<vtkImageData> image;
    image->SetDimensions(2, 2, 2);
    vtkNew<vtkPartitionedDataSet> pds;
    pds->SetNumberOfPartitions(2);
    pds->SetPartition(0, cgtest::BuildCellGrid(base));
    pds->SetPartition(1, image);
    ok = cgtest::Throws(
           [&]() {
             fides::io::FidesDataSetWriter writer(filename);
             writer.BeginStep();
             writer.Write(pds);
             writer.EndStep();
           },
           "vtkCellGrid",
           "errors: partitioned dataset mixing vtkCellGrid and vtkDataSet") &&
      ok;
  }

  if (ok)
  {
    std::cout << "TestStructureErrors passed" << std::endl;
  }
  return ok;
}

} // namespace

int main(int /*argc*/, char** /*argv*/)
{
#if FIDES_USE_MPI
  // Many of fides' MPI-aware paths assume MPI is initialized.
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized)
  {
    MPI_Init(nullptr, nullptr);
  }
#endif

  bool ok = TestCellGridRoundTrip();
  ok = TestMultiPartition() && ok;
  ok = TestPartitionOrder() && ok;
  ok = TestSteps(/*staticShape=*/false) && ok;
  ok = TestSteps(/*staticShape=*/true) && ok;
  ok = TestFieldSelection() && ok;
  ok = TestConvertedGrid() && ok;
  ok = TestStructureErrors() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
