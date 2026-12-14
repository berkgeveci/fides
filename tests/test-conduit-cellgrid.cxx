//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// End-to-end smoke test for the cell_grid reader against a Conduit
// data source. Builds a one-cell vtkDGHex Node in memory whose
// metadata layout follows the same key convention used in ADIOS2
// fixtures -- every ADIOS attribute name becomes a Conduit Node path
// verbatim. The cellgrid reader is supposed to discover the same
// structural metadata it would from a BP file and produce an
// equivalent cell_grid IR.

#include <fides/FidesOptions.h>

#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

bool Check(bool ok, const std::string& msg)
{
  if (!ok)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return ok;
}

/// Build the one-cell vtkDGHex fixture. \c connDtype selects the requested
/// connectivity dtype ("" = none, use the buffer's own type); \c lossy
/// plants an index above the int32 range.
void BuildCellGridNode(conduit::Node& node, const std::string& connDtype, bool lossy)
{
  // ---- cellgrid metadata (verbatim ADIOS attribute names) ----

  // cell_types is a list-of-strings; Conduit list semantics via append().
  node["cell_types"].append().set(std::string("vtkDGHex"));

  // Per cell-type shape name.
  node["vtkDGHex/shape"] = std::string("hexahedron");

  // shape attribute structure
  node["shape/space"] = std::string("ℝ³");
  node["shape/components"] = static_cast<std::int32_t>(3);
  node["shape/is_shape"] = static_cast<std::int32_t>(1);
  // Per-(attr, cellType) DOF block for shape
  node["shape/vtkDGHex/function_space"] = std::string("HGRAD");
  node["shape/vtkDGHex/basis"] = std::string("C");
  node["shape/vtkDGHex/order"] = static_cast<std::int32_t>(1);
  node["shape/vtkDGHex/dof_sharing"] = std::string("coordinates");
  node["shape/vtkDGHex/values"] = std::string("coordinates/dg points");
  node["shape/vtkDGHex/connectivity"] = std::string("vtkDGHex/conn");

  // scalar0 attribute structure
  node["scalar0/space"] = std::string("ℝ¹");
  node["scalar0/components"] = static_cast<std::int32_t>(1);
  node["scalar0/is_shape"] = static_cast<std::int32_t>(0);
  node["scalar0/vtkDGHex/function_space"] = std::string("HGRAD");
  node["scalar0/vtkDGHex/basis"] = std::string("C");
  node["scalar0/vtkDGHex/order"] = static_cast<std::int32_t>(1);
  node["scalar0/vtkDGHex/dof_sharing"] = std::string("");
  node["scalar0/vtkDGHex/values"] = std::string("scalar0/dg scalar0");
  node["scalar0/vtkDGHex/connectivity"] = std::string("vtkDGHex/conn");

  // ---- variables (data + shape under the default Conduit layout) ----

  // coordinates/dg points: 8 corner points of the unit cube. Stored
  // as 8 tuples * 3 components; the trailing dim==components convention
  // tells ConduitDataSource it's a vector field.
  std::vector<double> points;
  points.reserve(24);
  for (int i = 0; i < 8; i++)
  {
    points.push_back((i & 1) ? 1.0 : 0.0);
    points.push_back((i & 2) ? 1.0 : 0.0);
    points.push_back((i & 4) ? 1.0 : 0.0);
  }
  node["variables/coordinates/dg points/data"].set(points);
  node["variables/coordinates/dg points/shape"].set(std::vector<std::int64_t>{ 8, 3 });
  node["variables/coordinates/dg points/dtype"] = std::string("double");

  // scalar0/dg scalar0: 8 per-corner DOFs.
  std::vector<double> scalar0(8);
  for (int i = 0; i < 8; i++)
  {
    scalar0[i] = 42.0 + i;
  }
  node["variables/scalar0/dg scalar0/data"].set(scalar0);
  node["variables/scalar0/dg scalar0/shape"].set(std::vector<std::int64_t>{ 8 });
  node["variables/scalar0/dg scalar0/dtype"] = std::string("double");

  // vtkDGHex/conn: 1 cell, 8 corner indices. The in-memory buffer is int64, but
  // the requested output type is specified by connDtype. The caller runs this
  // for both "int32" and "int64", and both must come back as canonical VTK
  // types (verified by the connectivity type check below).
  std::vector<std::int64_t> conn(8);
  for (int i = 0; i < 8; i++)
  {
    conn[i] = i;
  }
  // For the lossy case, force one index above the int32 range so that a
  // narrowing int32 read truncates it. This exercises the truncation warning.
  // The value is intentionally out of range, so the resulting mesh is not
  // otherwise valid, but the point is to ensure Fides produces the expected
  // warning at read-time.
  if (lossy)
  {
    conn[0] = 3000000000LL; // > INT32_MAX
  }
  node["variables/vtkDGHex/conn/data"].set(conn);
  node["variables/vtkDGHex/conn/shape"].set(std::vector<std::int64_t>{ 1, 8 });
  // An empty connDtype means omit the dtype node completely, and should result
  // in the reader using the buffer's inherent type
  if (!connDtype.empty())
  {
    node["variables/vtkDGHex/conn/dtype"] = connDtype;
  }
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
    if (attrs[j]["name"].as_string() == name)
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

bool TestConduitCellGridRoundTrip(const std::string& schemaPath,
                                  const std::string& connDtype,
                                  fides::DataType expectedConnType,
                                  bool lossy)
{
  conduit::Node node;
  BuildCellGridNode(node, connDtype, lossy);

  // Register the in-memory node with the external data registry.
  std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);

  fides::io::DataSetReader reader(schemaPath);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::metadata::MetaData selections;

  // Capture stderr across the read so we can assert that safe/intentional
  // narrowing does NOT emit the integer-truncation warning (no false positives).
  std::stringstream capturedErr;
  std::streambuf* prevErr = std::cerr.rdbuf(capturedErr.rdbuf());
  auto ir = reader.ReadDataSet(paths, selections);
  std::cerr.rdbuf(prevErr);

  const conduit::Node& root = ir->GetOutputNode();
  bool ok = Check(root.has_child("items") && root["items"].number_of_children() == 1 &&
                    root["items"][0].has_child("partitions") &&
                    root["items"][0]["partitions"].number_of_children() == 1,
                  "expected 1 partition");
  if (!ok)
  {
    fides::io::ExternalDataRegistry::Instance().Unregister(token);
    return ok;
  }
  const conduit::Node& part = root["items"][0]["partitions"][0];
  ok = ok && Check(part.has_child("cell_grid"), "expected a cell_grid partition");
  if (!part.has_child("cell_grid"))
  {
    fides::io::ExternalDataRegistry::Instance().Unregister(token);
    return ok;
  }
  const conduit::Node& cg = part["cell_grid"];

  ok = ok &&
    Check(cg.has_child("cell_types") && cg["cell_types"].number_of_children() == 1 &&
            cg["cell_types"][0]["cell_type_name"].as_string() == "vtkDGHex" &&
            cg["cell_types"][0]["shape_name"].as_string() == "hexahedron",
          "expected the single cell type vtkDGHex / hexahedron");

  ok = ok &&
    Check(cg.has_child("attributes") && cg["attributes"].number_of_children() == 2,
          "expected 2 cell attributes, got " +
            std::to_string(cg.has_child("attributes") ? cg["attributes"].number_of_children() : 0));

  const conduit::Node* shapeAttr = FindAttribute(cg, "shape");
  ok = ok && Check(shapeAttr != nullptr, "missing shape attribute");
  const conduit::Node* shapeHex = nullptr;
  if (shapeAttr)
  {
    ok = ok && Check((*shapeAttr)["is_shape"].to_uint8() == 1, "shape attribute is_shape");
    ok = ok && Check((*shapeAttr)["components"].to_int32() == 3, "shape components != 3");
    shapeHex = FindPerCellType(*shapeAttr, "vtkDGHex");
    ok = ok && Check(shapeHex != nullptr, "shape has no vtkDGHex entry");
    if (shapeHex)
    {
      ok = ok &&
        Check((*shapeHex)["function_space"].as_string() == "HGRAD",
              "shape function_space mismatch (" + (*shapeHex)["function_space"].as_string() + ")");
      ok = ok && Check((*shapeHex)["order"].to_int32() == 1, "shape order mismatch");
      ok =
        ok && Check((*shapeHex)["dof_sharing"].as_string() == "coordinates", "shape dof_sharing");
    }
  }

  const conduit::Node* scalar0Attr = FindAttribute(cg, "scalar0");
  ok = ok && Check(scalar0Attr != nullptr, "missing scalar0 attribute");
  if (scalar0Attr)
  {
    ok = ok && Check((*scalar0Attr)["is_shape"].to_uint8() == 0, "scalar0 is not the shape");
    ok = ok && Check((*scalar0Attr)["components"].to_int32() == 1, "scalar0 components != 1");
    const conduit::Node* hex = FindPerCellType(*scalar0Attr, "vtkDGHex");
    ok = ok && Check(hex != nullptr, "scalar0 has no vtkDGHex entry");
    if (hex && hex->has_child("roles") && (*hex)["roles"].has_child("values"))
    {
      const conduit::Node& role = (*hex)["roles/values"];
      ok = ok &&
        Check(role["group"].as_string() == "scalar0" &&
                role["array_name"].as_string() == "dg scalar0",
              "scalar0 values role group / array_name");
      fides::Buffer values = fides::BufferFromNode(*ir, role, "data");
      ok = ok && Check(values.IsValid(), "scalar0 values array missing");
      if (values.IsValid())
      {
        const size_t n = values.NumValues * static_cast<size_t>(values.NumComponents);
        ok = ok && Check(n == 8, "scalar0 wrong value count " + std::to_string(n));
        ok = ok && Check(values.Type == fides::DataType::Float64, "scalar0 values are float64");
        bool match = n == 8 && values.Type == fides::DataType::Float64;
        for (size_t i = 0; match && i < 8; i++)
        {
          match =
            std::abs(values.GetPointer<double>()[i] - (42.0 + static_cast<double>(i))) < 1e-12;
        }
        ok = ok && Check(match, "scalar0 values mismatch");
      }
    }
    else
    {
      ok = ok && Check(false, "scalar0 values role missing");
    }
  }

  // The IR carries the buffers with the dtype the Conduit source produced:
  // the requested integer width for connectivity (or the buffer's own
  // int64 when no dtype was requested) and float64 for the coordinates.
  if (shapeHex && shapeHex->has_child("roles"))
  {
    const conduit::Node& roles = (*shapeHex)["roles"];
    ok = ok && Check(roles.has_child("connectivity"), "shape connectivity role missing");
    if (roles.has_child("connectivity"))
    {
      fides::Buffer conn = fides::BufferFromNode(*ir, roles["connectivity"], "data");
      ok = ok && Check(conn.IsValid(), "shape connectivity array missing");
      if (conn.IsValid())
      {
        ok = ok &&
          Check(conn.Type == expectedConnType,
                "connectivity (dtype=" + connDtype + ") is not the expected type " +
                  fides::ConvertDataTypeToString(expectedConnType) + " (got " +
                  fides::ConvertDataTypeToString(conn.Type) + ")");
        ok = ok &&
          Check(conn.NumValues * static_cast<size_t>(conn.NumComponents) == 8,
                "connectivity has 8 corner ids");
      }
    }
    ok = ok && Check(roles.has_child("values"), "shape values role missing");
    if (roles.has_child("values"))
    {
      fides::Buffer coords = fides::BufferFromNode(*ir, roles["values"], "data");
      ok = ok && Check(coords.IsValid(), "shape coordinate array missing");
      if (coords.IsValid())
      {
        ok = ok &&
          Check(coords.Type == fides::DataType::Float64,
                "coordinates are not float64 (got " + fides::ConvertDataTypeToString(coords.Type) +
                  ")");
        ok = ok &&
          Check(coords.NumValues * static_cast<size_t>(coords.NumComponents) == 24,
                "coordinates have 8 x 3 entries");
      }
    }
  }

  // The truncation warning must fire exactly when a narrowing actually loses
  // data. The lossy case forces an index above int32 range; every other case
  // narrows only values that fit (or does not narrow at all), so it stays quiet.
  const bool warned = capturedErr.str().find("truncat") != std::string::npos;
  if (lossy)
  {
    ok = ok && Check(warned, "expected an integer-truncation warning, but none was emitted");
  }
  else
  {
    ok = ok && Check(!warned, "unexpected integer-truncation warning: " + capturedErr.str());
  }

  fides::io::ExternalDataRegistry::Instance().Unregister(token);

  if (ok)
  {
    std::cout << "TestConduitCellGridRoundTrip passed (connectivity dtype=" << connDtype
              << (lossy ? ", lossy" : "") << ")" << std::endl;
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-conduit-cellgrid.json\n";
    return 1;
  }

  // Run the round-trip for both the common 32-bit connectivity and the 64-bit
  // case, asserting each comes back with the requested width.
  bool ok = TestConduitCellGridRoundTrip(argv[1], "int32", fides::DataType::Int32, false);
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "int64", fides::DataType::Int64, false);
  // No dtype node at all: the reader falls back to the buffer's own type (int64).
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "", fides::DataType::Int64, false);
  // A 64-bit value that exceeds int32 range, read as int32: the buffer type is
  // still int32, but the read must warn that it truncated.
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "int32", fides::DataType::Int32, true);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
