//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads the dgHexahedra cell_grid fixtures through DataSetReader and checks
// the cell_grid IR (docs/dev/ir.md): cell types, attribute metadata, role
// buffers, multi-block partitions, streaming steps, the "static" shape
// cache and the per-role connectivity cache (static_connectivity /
// static_roles schema spellings).

#include <fides/DataSetReader.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

int retVal = 0;

// msg is a chain of << operands, so it cannot be parenthesized.
// NOLINTBEGIN(bugprone-macro-parentheses)
#define FAIL(msg)                                                 \
  do                                                              \
  {                                                               \
    std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
    retVal = 1;                                                   \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

const conduit::Node* Partition(const fides::OutputBuilder& ir, int part)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items") || root["items"].number_of_children() < 1)
  {
    return nullptr;
  }
  const conduit::Node& item = root["items"][0];
  if (!item.has_child("partitions") || item["partitions"].number_of_children() <= part)
  {
    return nullptr;
  }
  return &item["partitions"][part];
}

int NumPartitions(const fides::OutputBuilder& ir)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items") || root["items"].number_of_children() < 1)
  {
    return 0;
  }
  const conduit::Node& item = root["items"][0];
  return item.has_child("partitions") ? static_cast<int>(item["partitions"].number_of_children())
                                      : 0;
}

const conduit::Node* CellGrid(const fides::OutputBuilder& ir, int part)
{
  const conduit::Node* p = Partition(ir, part);
  if (!p || !p->has_child("cell_grid"))
  {
    return nullptr;
  }
  return &(*p)["cell_grid"];
}

const conduit::Node* FindAttribute(const conduit::Node& cg, const std::string& name)
{
  if (!cg.has_child("attributes"))
  {
    return nullptr;
  }
  const conduit::Node& attrs = cg["attributes"];
  for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
  {
    if (attrs[j].has_child("name") && attrs[j]["name"].as_string() == name)
    {
      return &attrs[j];
    }
  }
  return nullptr;
}

const conduit::Node* FindPerCellType(const conduit::Node& attr, const std::string& cellType)
{
  if (!attr.has_child("per_cell_type"))
  {
    return nullptr;
  }
  const conduit::Node& pct = attr["per_cell_type"];
  for (conduit::index_t k = 0; k < pct.number_of_children(); ++k)
  {
    if (pct[k]["cell_type_name"].as_string() == cellType)
    {
      return &pct[k];
    }
  }
  return nullptr;
}

/// Role buffer of (attribute, cell type), flattened to double.
std::vector<double> RoleValues(const fides::OutputBuilder& ir,
                               const conduit::Node& attr,
                               const std::string& cellType,
                               const std::string& role)
{
  std::vector<double> out;
  const conduit::Node* pct = FindPerCellType(attr, cellType);
  if (!pct || !pct->has_child("roles") || !(*pct)["roles"].has_child(role))
  {
    return out;
  }
  fides::Buffer b = fides::BufferFromNode(ir, (*pct)["roles"][role], "data");
  if (!b.IsValid())
  {
    return out;
  }
  const size_t n = b.NumValues * static_cast<size_t>(b.NumComponents);
  out.reserve(n);
  for (size_t i = 0; i < n; ++i)
  {
    switch (b.Type)
    {
      case fides::DataType::Float32:
        out.push_back(b.GetPointer<float>()[i]);
        break;
      case fides::DataType::Float64:
        out.push_back(b.GetPointer<double>()[i]);
        break;
      case fides::DataType::Int32:
        out.push_back(static_cast<double>(b.GetPointer<int32_t>()[i]));
        break;
      case fides::DataType::Int64:
        out.push_back(static_cast<double>(b.GetPointer<int64_t>()[i]));
        break;
      case fides::DataType::UInt8:
        out.push_back(static_cast<double>(b.GetPointer<uint8_t>()[i]));
        break;
      default:
        out.push_back(0.0);
        break;
    }
  }
  return out;
}

/// The shape attribute of a cell grid (is_shape == 1).
const conduit::Node* ShapeAttribute(const conduit::Node& cg)
{
  if (!cg.has_child("attributes"))
  {
    return nullptr;
  }
  const conduit::Node& attrs = cg["attributes"];
  for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
  {
    if (attrs[j].has_child("is_shape") && attrs[j]["is_shape"].to_uint8() == 1)
    {
      return &attrs[j];
    }
  }
  return nullptr;
}

/// A grid holds the 8 attributes the schema declares plus a shape attribute
/// and scalar0 values of 2 cells x 8 DOFs.
void CheckStandardGrid(const fides::OutputBuilder& ir,
                       const conduit::Node& cg,
                       const std::string& label)
{
  if (!cg.has_child("attributes") || cg["attributes"].number_of_children() != 8)
  {
    FAIL(label << ": expected 8 cell attributes, got "
               << (cg.has_child("attributes") ? cg["attributes"].number_of_children() : 0));
  }
  const conduit::Node* shape = ShapeAttribute(cg);
  if (!shape)
  {
    FAIL(label << ": no shape attribute");
  }
  else if ((*shape)["name"].as_string() != "shape")
  {
    FAIL(label << ": shape attribute has unexpected name " << (*shape)["name"].as_string());
  }
  const conduit::Node* scalar0 = FindAttribute(cg, "scalar0");
  if (!scalar0)
  {
    FAIL(label << ": scalar0 missing");
    return;
  }
  auto vals = RoleValues(ir, *scalar0, "vtkDGHex", "values");
  if (vals.size() != 16)
  {
    FAIL(label << ": scalar0 expected 2 cells x 8 DOFs = 16 values, got " << vals.size());
  }
}

void CheckConnectivityCaching(const std::string& schemaPath,
                              const std::string& bpPath,
                              const std::string& label)
{
  fides::io::DataSetReader reader(schemaPath);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = bpPath;
  fides::metadata::MetaData selections;

  std::vector<double> step0Conn;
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
    auto ir = reader.ReadDataSet(paths, selections);
    if (NumPartitions(*ir) != 1)
    {
      FAIL(label << " step " << step << ": expected 1 partition");
      continue;
    }
    const conduit::Node* cg = CellGrid(*ir, 0);
    if (!cg)
    {
      FAIL(label << " step " << step << ": partition carries no cell_grid");
      continue;
    }
    const conduit::Node* scalar0 = FindAttribute(*cg, "scalar0");
    if (!scalar0)
    {
      FAIL(label << " step " << step << ": scalar0 missing");
      continue;
    }
    auto conn = RoleValues(*ir, *scalar0, "vtkDGHex", "connectivity");
    auto vals = RoleValues(*ir, *scalar0, "vtkDGHex", "values");
    if (conn.empty() || vals.empty())
    {
      FAIL(label << " step " << step << ": missing connectivity or values role");
      continue;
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
                      "(cache should have engaged), but got different values");
      }
      // Values are scaled by 1.1 each step in the fixture, so they must
      // NOT match step 0: only the connectivity role is frozen.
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

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 5)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-cellgrid.json"
              << " /path/to/dataroot"
              << " /path/to/test-cellgrid-static-conn.json"
              << " /path/to/test-cellgrid-static-roles.json\n";
    return 1;
  }

  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/dgHexahedra.bp";

  fides::metadata::MetaData selections;
  auto ir = reader.ReadDataSet(paths, selections);

  if (NumPartitions(*ir) != 1)
  {
    FAIL("expected 1 partition, got " << NumPartitions(*ir));
  }

  const conduit::Node* part = Partition(*ir, 0);
  const conduit::Node* cg = CellGrid(*ir, 0);
  if (!part || !cg)
  {
    FAIL("expected a cell_grid partition");
    return retVal;
  }
  if (part->has_child("coordinate_system") || part->has_child("cell_set"))
  {
    FAIL("a cell_grid partition must not also carry coordinate_system / cell_set");
  }

  CheckStandardGrid(*ir, *cg, "single-block");

  // dgHexahedra has a single cell type, vtkDGHex, with hexahedron shape.
  if (!cg->has_child("cell_types") || (*cg)["cell_types"].number_of_children() != 1)
  {
    FAIL("expected exactly one cell type");
  }
  else
  {
    const conduit::Node& ct = (*cg)["cell_types"][0];
    if (ct["cell_type_name"].as_string() != "vtkDGHex")
    {
      FAIL("cell type name expected vtkDGHex, got " << ct["cell_type_name"].as_string());
    }
    if (ct["shape_name"].as_string() != "hexahedron")
    {
      FAIL("shape name expected hexahedron, got " << ct["shape_name"].as_string());
    }
  }

  // The discontinuous scalar0 field has 8 DOFs per cell x 2 cells = 16 values
  // with the first 8 == 0 and the next 8 == 1 (per dgHexahedra_conduit.yaml).
  if (const conduit::Node* scalar0 = FindAttribute(*cg, "scalar0"))
  {
    if ((*scalar0)["is_shape"].to_uint8() != 0)
    {
      FAIL("scalar0 must not be the shape attribute");
    }
    auto vals = RoleValues(*ir, *scalar0, "vtkDGHex", "values");
    if (vals.size() != 16)
    {
      FAIL("scalar0 expected 16 values, got " << vals.size());
    }
    else
    {
      for (int c = 0; c < 8; ++c)
      {
        if (vals[c] != 0.0)
        {
          FAIL("scalar0 cell0 component " << c << " expected 0, got " << vals[c]);
        }
        if (vals[8 + c] != 1.0)
        {
          FAIL("scalar0 cell1 component " << c << " expected 1, got " << vals[8 + c]);
        }
      }
    }
    const conduit::Node* pct = FindPerCellType(*scalar0, "vtkDGHex");
    if (!pct || !pct->has_child("roles") || !(*pct)["roles"].has_child("connectivity"))
    {
      FAIL("scalar0/vtkDGHex is missing its connectivity role");
    }
    else
    {
      const conduit::Node& conn = (*pct)["roles/connectivity"];
      if (!conn.has_child("group") || !conn.has_child("array_name"))
      {
        FAIL("scalar0 connectivity role must carry group + array_name");
      }
    }
  }
  else
  {
    FAIL("scalar0 cell attribute missing");
  }

  // Continuous scalar3 shares its DOFs with the "point-data" group.
  if (const conduit::Node* scalar3 = FindAttribute(*cg, "scalar3"))
  {
    const conduit::Node* pct = FindPerCellType(*scalar3, "vtkDGHex");
    if (!pct || !pct->has_child("dof_sharing") || (*pct)["dof_sharing"].as_string() != "point-data")
    {
      FAIL("scalar3 dof_sharing not set to 'point-data'");
    }
  }
  else
  {
    FAIL("scalar3 cell attribute missing");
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

  auto mbIR = mbReader.ReadDataSet(mbPaths, selections);
  if (NumPartitions(*mbIR) != 2)
  {
    FAIL("multi-block fixture: expected 2 partitions, got " << NumPartitions(*mbIR));
  }
  for (int p = 0; p < NumPartitions(*mbIR); ++p)
  {
    const conduit::Node* mbCg = CellGrid(*mbIR, p);
    if (!mbCg)
    {
      FAIL("multi-block partition " << p << " carries no cell_grid");
      continue;
    }
    CheckStandardGrid(*mbIR, *mbCg, "multi-block partition " + std::to_string(p));
  }

  // Streaming fixture: same schema, BP5 file with three steps where every
  // floating-point variable is multiplied by 1.1 each step. The reader
  // iterates via PrepareNextStep / ReadDataSet and the test asserts that
  // (a) each step yields one cellgrid partition, (b) values change between
  // steps by the expected factor, (c) the "static" shape keeps its step-0
  // coordinates and (d) PrepareNextStep returns EndOfStream past the last
  // step.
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

    auto streamIR = streamReader.ReadDataSet(streamPaths, selections);
    if (NumPartitions(*streamIR) != 1)
    {
      FAIL("streaming step " << step << ": expected 1 partition, got " << NumPartitions(*streamIR));
      continue;
    }
    const conduit::Node* streamCg = CellGrid(*streamIR, 0);
    if (!streamCg)
    {
      FAIL("streaming step " << step << ": partition carries no cell_grid");
      continue;
    }

    // scalar0 cell 0 is all zeros at step 0 and stays zero at every step;
    // cell 1 is all ones at step 0, so at step k it should be 1.1^k.
    const conduit::Node* streamScalar0 = FindAttribute(*streamCg, "scalar0");
    if (!streamScalar0)
    {
      FAIL("streaming step " << step << ": scalar0 missing");
      continue;
    }
    auto vals = RoleValues(*streamIR, *streamScalar0, "vtkDGHex", "values");
    if (vals.size() != 16)
    {
      FAIL("streaming step " << step << ": scalar0 has unexpected size " << vals.size());
      continue;
    }
    const double expected = std::pow(scalePerStep, step);
    for (int c = 0; c < 8; ++c)
    {
      if (std::abs(vals[8 + c] - expected) > 1e-9)
      {
        FAIL("streaming step " << step << " cell1 component " << c << ": expected " << expected
                               << ", got " << vals[8 + c]);
      }
    }

    // shape is marked "static": true in the schema so its coordinates must
    // stay at step-0 values on every subsequent step, even though the
    // streaming fixture scales every floating-point variable by 1.1^k.
    // Without caching, point 0 at step k would be (0.25 * 1.1^k, ...).
    const conduit::Node* streamShape = ShapeAttribute(*streamCg);
    if (!streamShape)
    {
      FAIL("streaming step " << step << ": shape attribute missing");
      continue;
    }
    auto shapeValues = RoleValues(*streamIR, *streamShape, "vtkDGHex", "values");
    if (shapeValues.size() < 3)
    {
      FAIL("streaming step " << step << ": shape values missing");
      continue;
    }
    if (std::abs(shapeValues[0] - 0.25) > 1e-9 || std::abs(shapeValues[1] - 0.25) > 1e-9 ||
        std::abs(shapeValues[2] - 0.0) > 1e-9)
    {
      FAIL("streaming step " << step << " shape point0: expected (0.25, 0.25, 0.0), got ("
                             << shapeValues[0] << ", " << shapeValues[1] << ", " << shapeValues[2]
                             << ") - caching of static shape did not engage");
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
  // spells it with the general "static_roles": ["connectivity"].
  const std::string permConnBp = std::string(argv[2]) + "/dgHexahedra-permconn.bp";
  CheckConnectivityCaching(argv[3], permConnBp, "static-conn");
  CheckConnectivityCaching(argv[4], permConnBp, "static-roles");

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
