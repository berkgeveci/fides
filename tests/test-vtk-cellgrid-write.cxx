//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Round-trip smoke test for the vtkCellGrid write path: build a minimal
// one-cell vtkDGHex vtkCellGrid in memory, write it via the new
// FidesDataSetWriter cellgrid path, read it back through DataSetReader,
// and verify the structural metadata and array data survive.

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

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
