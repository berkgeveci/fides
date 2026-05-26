//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDGCell.h>
#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>

// FAIL accepts a streaming-insertion expression (e.g. `FAIL("got " << x)`),
// so wrapping the argument in parentheses would break the chain — the
// inner expression has a string literal as its leftmost operand and no
// matching operator<< for `const char*`. The suppression below has to
// wrap the whole macro definition (not just precede it) because
// clang-tidy 18 reports the warning at the body line of the
// multi-line macro, not the #define line.
// NOLINTBEGIN(bugprone-macro-parentheses)
#define FAIL(msg)                                                 \
  do                                                              \
  {                                                               \
    std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
    retVal = 1;                                                   \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

// Reads the 2-step permuted-connectivity fixture (dgHexahedra-permconn.bp)
// through the given schema and asserts that scalar0's connectivity is
// frozen at its step-0 bytes (the cache engaged) while scalar0's values
// still change between steps. The fixture permutes vtkDGHex/conn at step 1
// and scales every float by 1.1 per step, so a reader that caches
// connectivity sees the step-0 layout while values keep moving. Used to
// prove that the two equivalent schema spellings of "freeze connectivity"
// — "static_connectivity": true and "static_roles": ["connectivity"] —
// behave identically.
void CheckConnectivityCaching(const std::string& schemaPath,
                              const std::string& bpPath,
                              const std::string& label,
                              int& retVal)
{
  fides::io::DataSetReader reader(schemaPath);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = bpPath;
  fides::metadata::MetaData selections;

  std::vector<int64_t> step0Conn;
  std::vector<double> step0Vals;
  const int expectedSteps = 2;
  for (int step = 0; step < expectedSteps; ++step)
  {
    auto status = reader.PrepareNextStep(paths);
    if (status != fides::StepStatus::OK)
    {
      FAIL(label << " step " << step << ": expected OK from PrepareNextStep, got "
                 << static_cast<int>(status));
      break;
    }
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    if (!output || output->GetNumberOfPartitions() != 1)
    {
      FAIL(label << " step " << step << ": expected 1 partition");
      continue;
    }
    auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
    if (!cg)
    {
      FAIL(label << " step " << step << ": partition is not a vtkCellGrid");
      continue;
    }
    auto* scalar0 = cg->GetCellAttributeByName("scalar0");
    if (!scalar0)
    {
      FAIL(label << " step " << step << ": scalar0 missing");
      continue;
    }
    auto info = scalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* connArr = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("connectivity"));
    auto* valsArr = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!connArr || !valsArr)
    {
      FAIL(label << " step " << step << ": missing connectivity or values array");
      continue;
    }
    std::vector<int64_t> conn;
    conn.reserve(connArr->GetNumberOfTuples() * connArr->GetNumberOfComponents());
    for (vtkIdType t = 0; t < connArr->GetNumberOfTuples(); ++t)
    {
      for (int c = 0; c < connArr->GetNumberOfComponents(); ++c)
      {
        conn.push_back(static_cast<int64_t>(connArr->GetComponent(t, c)));
      }
    }
    std::vector<double> vals;
    vals.reserve(valsArr->GetNumberOfTuples() * valsArr->GetNumberOfComponents());
    for (vtkIdType t = 0; t < valsArr->GetNumberOfTuples(); ++t)
    {
      for (int c = 0; c < valsArr->GetNumberOfComponents(); ++c)
      {
        vals.push_back(valsArr->GetComponent(t, c));
      }
    }

    if (step == 0)
    {
      step0Conn = std::move(conn);
      step0Vals = std::move(vals);
    }
    else
    {
      if (conn != step0Conn)
      {
        FAIL(label << " step " << step
                   << ": expected connectivity to match step 0 "
                      "(cache should have engaged), but got different bytes");
      }
      // Values are scaled by 1.1 each step in the fixture, so they must
      // NOT match step 0 — that proves only connectivity is frozen.
      bool anyValueChanged = false;
      for (size_t i = 0; i < vals.size() && i < step0Vals.size(); ++i)
      {
        if (std::abs(vals[i] - step0Vals[i]) > 1e-12)
        {
          anyValueChanged = true;
          break;
        }
      }
      if (!anyValueChanged)
      {
        FAIL(label << " step " << step
                   << ": expected values to differ from step 0 "
                      "(freezing connectivity must NOT freeze values), but they were identical");
      }
    }
  }
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 5)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-vtk-cellgrid.json"
              << " /path/to/dataroot"
              << " /path/to/test-vtk-cellgrid-static-conn.json"
              << " /path/to/test-vtk-cellgrid-static-roles.json\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/dgHexahedra.bp";

  fides::metadata::MetaData selections;
  std::unique_ptr<fides::DataContainer> container =
    reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  if (output->GetNumberOfPartitions() != 1)
  {
    FAIL("expected 1 partition, got " << output->GetNumberOfPartitions());
  }

  auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
  if (!cg)
  {
    FAIL("expected vtkCellGrid partition; got "
         << (output->GetPartitionAsDataObject(0)
               ? output->GetPartitionAsDataObject(0)->GetClassName()
               : "null"));
    return retVal;
  }

  // Eight cell attributes were declared in the schema (shape + 7 fields).
  if (cg->GetCellAttributeIds().size() != 8)
  {
    FAIL("expected 8 cell attributes, got " << cg->GetCellAttributeIds().size());
  }

  auto* shapeAttr = cg->GetShapeAttribute();
  if (!shapeAttr)
  {
    FAIL("shape attribute is not set");
  }
  else if (shapeAttr->GetName() != vtkStringToken("shape"))
  {
    FAIL("shape attribute has unexpected name: " << shapeAttr->GetName().Data());
  }

  // dgHexahedra has a single cell type, vtkDGHex, with two hex cells.
  auto* meta = cg->GetCellType(vtkStringToken("vtkDGHex"));
  if (!meta)
  {
    FAIL("vtkDGHex cell metadata not registered on grid");
  }
  else
  {
    auto* dgCell = vtkDGCell::SafeDownCast(meta);
    if (!dgCell)
    {
      FAIL("vtkDGHex cell metadata is not a vtkDGCell");
    }
    else if (dgCell->GetCellSpec().SourceShape != vtkDGCell::Hexahedron)
    {
      FAIL("vtkDGHex CellSpec.SourceShape is not Hexahedron");
    }
  }

  // The discontinuous scalar0 field has 8 DOFs per cell × 2 cells = 16 values
  // with the first 8 == 0 and the next 8 == 1 (per dgHexahedra_conduit.yaml).
  auto* scalar0 = cg->GetCellAttributeByName("scalar0");
  if (!scalar0)
  {
    FAIL("scalar0 cell attribute missing");
  }
  else
  {
    auto info = scalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!values)
    {
      FAIL("scalar0/vtkDGHex values array missing");
    }
    else if (values->GetNumberOfTuples() != 2 || values->GetNumberOfComponents() != 8)
    {
      FAIL("scalar0 expected 2 tuples x 8 components, got " << values->GetNumberOfTuples() << " x "
                                                            << values->GetNumberOfComponents());
    }
    else
    {
      // First cell: all eight DOFs == 0; second cell: all eight DOFs == 1
      // (per dgHexahedra_conduit.yaml).
      double tuple0[8];
      double tuple1[8];
      values->GetTuple(0, tuple0);
      values->GetTuple(1, tuple1);
      for (int c = 0; c < 8; ++c)
      {
        if (tuple0[c] != 0.0)
        {
          FAIL("scalar0 cell0 component " << c << " expected 0, got " << tuple0[c]);
        }
        if (tuple1[c] != 1.0)
        {
          FAIL("scalar0 cell1 component " << c << " expected 1, got " << tuple1[c]);
        }
      }
    }
  }

  // Continuous scalar3 shares its DOFs with the "point-data" group.
  auto* scalar3 = cg->GetCellAttributeByName("scalar3");
  if (!scalar3)
  {
    FAIL("scalar3 cell attribute missing");
  }
  else
  {
    auto info = scalar3->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    if (info.DOFSharing != vtkStringToken("point-data"))
    {
      FAIL("scalar3 DOFSharing not set to 'point-data'");
    }
  }

  // Asking for a Viskores dataset against a cell_grid model must fail with a
  // clear error rather than silently producing an empty output.
  bool threw = false;
  try
  {
    fides::io::DataSetReader reader2(argv[1]);
    auto bad = reader2.ReadDataSet(paths, selections, fides::DataSetType::Viskores);
    (void)bad;
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  if (!threw)
  {
    FAIL("reading a cell_grid into Viskores should have thrown");
  }

  // Multi-block fixture: same schema, BP file with two ADIOS2 blocks per
  // variable. Should produce two cellgrid partitions with identical content.
  fides::io::DataSetReader mbReader(argv[1]);
  std::unordered_map<std::string, std::string> mbPaths;
  mbPaths["source"] = std::string(argv[2]) + "/dgHexahedra-2blocks.bp";

  auto mbMeta = mbReader.ReadMetaData(mbPaths);
  const auto& mbBlocks = mbMeta.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (mbBlocks.NumberOfItems != 2)
  {
    FAIL("multi-block fixture: expected 2 blocks from ReadMetaData, got "
         << mbBlocks.NumberOfItems);
  }

  auto mbContainer = mbReader.ReadDataSet(mbPaths, selections, fides::DataSetType::VTK);
  auto mbOutput = fides::GetAsVTKPDS(*mbContainer);

  if (mbOutput->GetNumberOfPartitions() != 2)
  {
    FAIL("multi-block fixture: expected 2 partitions, got " << mbOutput->GetNumberOfPartitions());
  }
  for (unsigned int p = 0; p < mbOutput->GetNumberOfPartitions(); ++p)
  {
    auto* mbCg = vtkCellGrid::SafeDownCast(mbOutput->GetPartitionAsDataObject(p));
    if (!mbCg)
    {
      FAIL("multi-block partition " << p << " is not a vtkCellGrid");
      continue;
    }
    if (mbCg->GetCellAttributeIds().size() != 8)
    {
      FAIL("multi-block partition " << p << " expected 8 cell attributes, got "
                                    << mbCg->GetCellAttributeIds().size());
    }
    if (!mbCg->GetShapeAttribute())
    {
      FAIL("multi-block partition " << p << " has no shape attribute");
    }
    auto* mbScalar0 = mbCg->GetCellAttributeByName("scalar0");
    if (mbScalar0)
    {
      auto info = mbScalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
      auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
      if (!values || values->GetNumberOfTuples() != 2 || values->GetNumberOfComponents() != 8)
      {
        FAIL("multi-block partition " << p << " scalar0 values has unexpected shape");
      }
    }
  }

  // Streaming fixture: same schema, BP5 file with three steps where every
  // floating-point variable is multiplied by 1.1 each step. The reader
  // iterates via PrepareNextStep / ReadDataSet and the test asserts that
  // (a) each step yields one cellgrid partition, (b) values change between
  // steps by the expected factor, and (c) PrepareNextStep returns
  // EndOfStream past the last step.
  fides::io::DataSetReader streamReader(argv[1]);
  std::unordered_map<std::string, std::string> streamPaths;
  streamPaths["source"] = std::string(argv[2]) + "/dgHexahedra-3steps.bp";

  const int expectedSteps = 3;
  const double scalePerStep = 1.1;
  for (int step = 0; step < expectedSteps; ++step)
  {
    auto status = streamReader.PrepareNextStep(streamPaths);
    if (status != fides::StepStatus::OK)
    {
      FAIL("streaming step " << step << ": expected OK from PrepareNextStep, got "
                             << static_cast<int>(status));
      break;
    }

    auto streamContainer =
      streamReader.ReadDataSet(streamPaths, selections, fides::DataSetType::VTK);
    auto streamOutput = fides::GetAsVTKPDS(*streamContainer);
    if (streamOutput->GetNumberOfPartitions() != 1)
    {
      FAIL("streaming step " << step << ": expected 1 partition, got "
                             << streamOutput->GetNumberOfPartitions());
      continue;
    }
    auto* streamCg = vtkCellGrid::SafeDownCast(streamOutput->GetPartitionAsDataObject(0));
    if (!streamCg)
    {
      FAIL("streaming step " << step << ": partition is not a vtkCellGrid");
      continue;
    }

    // scalar0 cell 0 is all zeros at step 0 and stays zero at every step;
    // cell 1 is all ones at step 0, so at step k it should be 1.1^k.
    auto* streamScalar0 = streamCg->GetCellAttributeByName("scalar0");
    if (!streamScalar0)
    {
      FAIL("streaming step " << step << ": scalar0 missing");
      continue;
    }
    auto info = streamScalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!values || values->GetNumberOfTuples() != 2 || values->GetNumberOfComponents() != 8)
    {
      FAIL("streaming step " << step << ": scalar0 has unexpected shape");
      continue;
    }
    double cell1[8];
    values->GetTuple(1, cell1);
    double expected = std::pow(scalePerStep, step);
    for (int c = 0; c < 8; ++c)
    {
      if (std::abs(cell1[c] - expected) > 1e-9)
      {
        FAIL("streaming step " << step << " cell1 component " << c << ": expected " << expected
                               << ", got " << cell1[c]);
      }
    }

    // shape is marked "static": true in the schema so its coordinates must
    // stay at step-0 values on every subsequent step, even though the
    // streaming fixture scales every floating-point variable by 1.1^k.
    // Without caching, point 0 at step k would be (0.25 * 1.1^k, ...).
    auto* streamShape = streamCg->GetShapeAttribute();
    if (!streamShape)
    {
      FAIL("streaming step " << step << ": shape attribute missing");
      continue;
    }
    auto shapeInfo = streamShape->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* shapeValues = shapeInfo.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!shapeValues)
    {
      FAIL("streaming step " << step << ": shape values missing");
      continue;
    }
    double point0[3];
    shapeValues->GetTuple(0, point0);
    if (std::abs(point0[0] - 0.25) > 1e-9 || std::abs(point0[1] - 0.25) > 1e-9 ||
        std::abs(point0[2] - 0.0) > 1e-9)
    {
      FAIL("streaming step " << step << " shape point0: expected (0.25, 0.25, 0.0), got ("
                             << point0[0] << ", " << point0[1] << ", " << point0[2]
                             << ") — caching of static shape did not engage");
    }
  }
  // Past the last step, PrepareNextStep must report EndOfStream so a caller
  // can terminate the loop cleanly.
  auto endStatus = streamReader.PrepareNextStep(streamPaths);
  if (endStatus != fides::StepStatus::EndOfStream)
  {
    FAIL("streaming: expected EndOfStream after last step, got " << static_cast<int>(endStatus));
  }

  // Per-role connectivity-caching sub-cases. Both freeze scalar0's
  // connectivity while leaving its values dynamic; they must behave
  // identically. argv[3] spells it "static_connectivity": true; argv[4]
  // spells it with the general "static_roles": ["connectivity"]. See
  // CheckConnectivityCaching for the fixture and assertions.
  const std::string permConnBp = std::string(argv[2]) + "/dgHexahedra-permconn.bp";
  CheckConnectivityCaching(argv[3], permConnBp, "static-conn", retVal);
  CheckConnectivityCaching(argv[4], permConnBp, "static-roles", retVal);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
