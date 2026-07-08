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
// equivalent vtkCellGrid output.

#include <fides/FidesOptions.h>

#if !FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_USE_CONDUIT=ON
#endif

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDataArray.h>
#include <vtkFiltersCellGrid.h>
#include <vtkIOCellGrid.h>
#include <vtkPartitionedDataSet.h>
#include <vtkStringToken.h>
#include <vtkType.h>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <mutex>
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

/// vtkCellMetadata::NewInstance only returns a usable pointer after
/// the cellgrid responder registries have been populated. fides
/// itself does this lazily inside VTKBuilder, but the read path we're
/// testing exercises the same code, so the call is harmless.
void EnsureCellGridRegistration()
{
  static std::once_flag once;
  std::call_once(once, []() {
    vtkFiltersCellGrid::RegisterCellsAndResponders();
    vtkIOCellGrid::RegisterCellsAndResponders();
  });
}

/// Build a Conduit Node carrying the cellgrid layout fides expects:
/// metadata at top-level paths matching ADIOS attribute names
/// verbatim, plus variables under "variables/<name>/{data,shape}"
/// (the default Conduit-side variable layout).
///
/// Geometry: one vtkDGHex on the unit cube; eight corner DOFs.
/// Attributes: shape (HGRAD/C/order 1, DOF-shared on "coordinates")
/// and a discontinuous scalar0 with eight per-corner values.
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

bool TestConduitCellGridRoundTrip(const std::string& schemaPath,
                                  const std::string& connDtype,
                                  int expectedConnType,
                                  bool lossy)
{
  EnsureCellGridRegistration();

  conduit::Node node;
  BuildCellGridNode(node, connDtype, lossy);

  // Register the in-memory node with the external data registry.
  auto wrapped = fides::WrapExternal(&node);
  std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);

  fides::io::DataSetReader reader(schemaPath);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::metadata::MetaData selections;

  // Capture stderr across the read so we can assert that safe/intentional
  // narrowing does NOT emit the integer-truncation warning (no false positives).
  std::stringstream capturedErr;
  std::streambuf* prevErr = std::cerr.rdbuf(capturedErr.rdbuf());
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  std::cerr.rdbuf(prevErr);

  auto output = fides::GetAsVTKPDS(*container);

  bool ok = Check(output->GetNumberOfPartitions() == 1,
                  "expected 1 partition, got " + std::to_string(output->GetNumberOfPartitions()));

  auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
  ok = ok && Check(cg != nullptr, "expected vtkCellGrid partition");
  if (!cg)
  {
    fides::io::ExternalDataRegistry::Instance().Unregister(token);
    return ok;
  }

  ok = ok &&
    Check(cg->GetCellAttributeIds().size() == 2,
          "expected 2 cell attributes, got " + std::to_string(cg->GetCellAttributeIds().size()));

  auto* shapeAttr = cg->GetShapeAttribute();
  ok = ok && Check(shapeAttr != nullptr, "missing shape attribute");
  if (shapeAttr)
  {
    ok = ok &&
      Check(shapeAttr->GetName().Data() == std::string("shape"), "shape attribute name mismatch");
    ok = ok && Check(shapeAttr->GetNumberOfComponents() == 3, "shape components != 3");
    auto info = shapeAttr->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    ok = ok &&
      Check(info.FunctionSpace.Data() == std::string("HGRAD"),
            "shape function_space mismatch (" + info.FunctionSpace.Data() + ")");
    ok = ok && Check(info.Order == 1, "shape order mismatch");
  }

  auto* scalar0Attr = cg->GetCellAttributeByName("scalar0");
  ok = ok && Check(scalar0Attr != nullptr, "missing scalar0 attribute");
  if (scalar0Attr)
  {
    ok = ok && Check(scalar0Attr->GetNumberOfComponents() == 1, "scalar0 components != 1");
    auto info = scalar0Attr->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    ok = ok && Check(values != nullptr, "scalar0 values array missing");
    if (values)
    {
      ok = ok &&
        Check(values->GetNumberOfTuples() == 8,
              "scalar0 wrong tuple count " + std::to_string(values->GetNumberOfTuples()));
      bool match = true;
      for (vtkIdType i = 0; i < 8 && i < values->GetNumberOfTuples(); i++)
      {
        if (std::abs(values->GetComponent(i, 0) - (42.0 + i)) > 1e-12)
        {
          match = false;
          break;
        }
      }
      ok = ok && Check(match, "scalar0 values mismatch");
    }
  }

  // Here we expecte the VTKBuilder to return VTK-specific fixed-width array types,
  // not the platform C++ types. A 64-bit integer connectivity must be VTK_TYPE_INT64
  // (VTK_LONG_LONG); on LP64 the non-canonical VTK_LONG (plain `long`) has no GL
  // texture format and crashes cell-grid rendering, so it must never appear here.
  if (shapeAttr)
  {
    auto shapeInfo = shapeAttr->GetCellTypeInfo(vtkStringToken("vtkDGHex"));

    auto* conn = shapeInfo.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("connectivity"));
    ok = ok && Check(conn != nullptr, "shape connectivity array missing");
    if (conn)
    {
      ok = ok &&
        Check(conn->GetDataType() == expectedConnType,
              "connectivity (dtype=" + connDtype + ") is not the expected canonical VTK type " +
                std::to_string(expectedConnType) + " (got " +
                std::string(conn->GetDataTypeAsString()) + ")");
    }

    auto* coords = shapeInfo.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    ok = ok && Check(coords != nullptr, "shape coordinate array missing");
    if (coords)
    {
      ok = ok &&
        Check(coords->GetDataType() == VTK_TYPE_FLOAT64,
              "coordinates are not canonical VTK_TYPE_FLOAT64 (got " +
                std::string(coords->GetDataTypeAsString()) + ")");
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
  // case, asserting each comes back as VTK's canonical fixed-width type.
  bool ok = TestConduitCellGridRoundTrip(argv[1], "int32", VTK_TYPE_INT32, false);
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "int64", VTK_TYPE_INT64, false);
  // No dtype node at all: the reader falls back to the buffer's own type (int64).
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "", VTK_TYPE_INT64, false);
  // A 64-bit value that exceeds int32 range, read as int32: the array type is
  // still canonical VTK_TYPE_INT32, but the read must warn that it truncated.
  ok = ok && TestConduitCellGridRoundTrip(argv[1], "int32", VTK_TYPE_INT32, true);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
