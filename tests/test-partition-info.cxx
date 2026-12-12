//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

// Tests for PartitionInfo across all common dataset types.

#include <fides/internal/FidesWriter.h>
#include <fides/internal/PartitionInfo.h>

#include <adios2.h>

#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

namespace
{

// ---------------------------------------------------------------------------
// Partition builders for each dataset type
// ---------------------------------------------------------------------------

// Uniform: 3x2x2 grid with origin (0,0,0) and spacing (1,1,1).
// Points: 3*2*2=12, Cells: 2*1*1=2.
fides::PartitionInfo MakeUniformPartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Uniform;
  p.Cells = fides::PartitionInfo::CellType::Structured;
  p.Dims[0] = 3;
  p.Dims[1] = 2;
  p.Dims[2] = 2;
  p.Origin[0] = 0.0;
  p.Origin[1] = 0.0;
  p.Origin[2] = 0.0;
  p.Spacing[0] = 1.0;
  p.Spacing[1] = 1.0;
  p.Spacing[2] = 1.0;

  const size_t nPts = 3 * 2 * 2;
  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  for (size_t i = 0; i < nPts; i++)
  {
    fd[i] = static_cast<float>(i);
  }
  fides::FieldInfo fi;
  fi.Name = "temperature";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

// Rectilinear: 3 X-coords, 2 Y-coords, 2 Z-coords.
// Points: 3*2*2=12, Cells: 2*1*1=2.
fides::PartitionInfo MakeRectilinearPartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
  p.Cells = fides::PartitionInfo::CellType::Structured;

  auto xc = fides::AllocateRawArray<float>(3);
  float* xp = xc.GetWritePointer<float>();
  xp[0] = 0.f;
  xp[1] = 1.f;
  xp[2] = 3.f;
  p.XCoords = xc;

  auto yc = fides::AllocateRawArray<float>(2);
  float* yp = yc.GetWritePointer<float>();
  yp[0] = 0.f;
  yp[1] = 1.f;
  p.YCoords = yc;

  auto zc = fides::AllocateRawArray<float>(2);
  float* zp = zc.GetWritePointer<float>();
  zp[0] = 0.f;
  zp[1] = 1.f;
  p.ZCoords = zc;

  const size_t nPts = 3 * 2 * 2;
  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  for (size_t i = 0; i < nPts; i++)
  {
    fd[i] = static_cast<float>(i);
  }
  fides::FieldInfo fi;
  fi.Name = "temperature";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

// Explicit coords + Structured cells: 3x1x1 grid.
// 3 points along X → 2 cells.
fides::PartitionInfo MakeExplicitStructuredPartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  p.Cells = fides::PartitionInfo::CellType::Structured;

  const size_t nPts = 3;
  auto coords = fides::AllocateRawArray<float>(nPts, 3);
  float* c = coords.GetWritePointer<float>();
  c[0] = 0.f;
  c[1] = 0.f;
  c[2] = 0.f;
  c[3] = 1.f;
  c[4] = 0.f;
  c[5] = 0.f;
  c[6] = 2.f;
  c[7] = 0.f;
  c[8] = 0.f;
  p.ExplicitCoords = coords;

  p.Dims[0] = 3;
  p.Dims[1] = 1;
  p.Dims[2] = 1;

  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  fd[0] = 1.f;
  fd[1] = 2.f;
  fd[2] = 3.f;
  fides::FieldInfo fi;
  fi.Name = "pressure";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

// Unstructured single-type: 4 points forming 2 triangles.
// Points: 4, Cells: 2 (each triangle has 3 verts).
fides::PartitionInfo MakeUnstructuredSinglePartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  p.Cells = fides::PartitionInfo::CellType::SingleType;

  // 4 points: (0,0,0), (1,0,0), (0,1,0), (1,1,0)
  const size_t nPts = 4;
  auto coords = fides::AllocateRawArray<float>(nPts, 3);
  float* c = coords.GetWritePointer<float>();
  c[0] = 0.f;
  c[1] = 0.f;
  c[2] = 0.f;
  c[3] = 1.f;
  c[4] = 0.f;
  c[5] = 0.f;
  c[6] = 0.f;
  c[7] = 1.f;
  c[8] = 0.f;
  c[9] = 1.f;
  c[10] = 1.f;
  c[11] = 0.f;
  p.ExplicitCoords = coords;

  p.SingleCellShape = fides::CellShape::Triangle;
  p.VertsPerCell = 3;

  // Connectivity: 2 triangles = 6 indices
  auto conn = fides::AllocateRawArray<int64_t>(6);
  int64_t* cp = conn.GetWritePointer<int64_t>();
  cp[0] = 0;
  cp[1] = 1;
  cp[2] = 2; // tri 0
  cp[3] = 1;
  cp[4] = 3;
  cp[5] = 2; // tri 1
  p.SingleTypeConnectivity = conn;

  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  fd[0] = 10.f;
  fd[1] = 20.f;
  fd[2] = 30.f;
  fd[3] = 40.f;
  fides::FieldInfo fi;
  fi.Name = "pressure";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

// Unstructured explicit (mixed cells): 5 points, 1 triangle + 1 quad.
// Points: 5, Cells: 2.
fides::PartitionInfo MakeUnstructuredExplicitPartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  p.Cells = fides::PartitionInfo::CellType::Explicit;

  // 5 points: (0,0,0), (1,0,0), (0.5,1,0), (2,0,0), (2,1,0)
  const size_t nPts = 5;
  auto coords = fides::AllocateRawArray<float>(nPts, 3);
  float* c = coords.GetWritePointer<float>();
  c[0] = 0.f;
  c[1] = 0.f;
  c[2] = 0.f;
  c[3] = 1.f;
  c[4] = 0.f;
  c[5] = 0.f;
  c[6] = 0.5f;
  c[7] = 1.f;
  c[8] = 0.f;
  c[9] = 2.f;
  c[10] = 0.f;
  c[11] = 0.f;
  c[12] = 2.f;
  c[13] = 1.f;
  c[14] = 0.f;
  p.ExplicitCoords = coords;

  // Cell types: triangle (5) and quad (9) using VTK cell type IDs
  auto cellTypes = fides::AllocateRawArray<uint8_t>(2);
  uint8_t* ct = cellTypes.GetWritePointer<uint8_t>();
  ct[0] = 5; // VTK_TRIANGLE
  ct[1] = 9; // VTK_QUAD
  p.ExplicitCellTypes = cellTypes;

  // Number of vertices per cell
  auto numVerts = fides::AllocateRawArray<int32_t>(2);
  int32_t* nv = numVerts.GetWritePointer<int32_t>();
  nv[0] = 3;
  nv[1] = 4;
  p.ExplicitNumVerts = numVerts;

  // Connectivity: tri(0,1,2) + quad(1,3,4,2) = 7 values
  auto conn = fides::AllocateRawArray<int64_t>(7);
  int64_t* cp = conn.GetWritePointer<int64_t>();
  cp[0] = 0;
  cp[1] = 1;
  cp[2] = 2; // triangle
  cp[3] = 1;
  cp[4] = 3;
  cp[5] = 4;
  cp[6] = 2; // quad
  p.ExplicitConnectivity = conn;

  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  fd[0] = 1.f;
  fd[1] = 2.f;
  fd[2] = 3.f;
  fd[3] = 4.f;
  fd[4] = 5.f;
  fides::FieldInfo fi;
  fi.Name = "pressure";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

int TestGetDataModelTypeString()
{
  auto p = MakeExplicitStructuredPartition();
  std::string got = p.GetDataModelTypeString();
  if (got != "structured")
  {
    std::cerr << "FAIL TestGetDataModelTypeString: expected 'structured', got '" << got << "'\n";
    return 1;
  }

  // Also verify other combinations are unaffected
  fides::PartitionInfo u;
  u.Coordinates = fides::PartitionInfo::CoordType::Uniform;
  u.Cells = fides::PartitionInfo::CellType::Structured;
  if (u.GetDataModelTypeString() != "uniform")
  {
    std::cerr << "FAIL: Uniform+Structured should be 'uniform'\n";
    return 1;
  }

  fides::PartitionInfo r;
  r.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
  r.Cells = fides::PartitionInfo::CellType::Structured;
  if (r.GetDataModelTypeString() != "rectilinear")
  {
    std::cerr << "FAIL: Rectilinear+Structured should be 'rectilinear'\n";
    return 1;
  }

  fides::PartitionInfo es;
  es.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  es.Cells = fides::PartitionInfo::CellType::SingleType;
  if (es.GetDataModelTypeString() != "unstructured_single")
  {
    std::cerr << "FAIL: Explicit+SingleType should be 'unstructured_single'\n";
    return 1;
  }

  fides::PartitionInfo ee;
  ee.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  ee.Cells = fides::PartitionInfo::CellType::Explicit;
  if (ee.GetDataModelTypeString() != "unstructured")
  {
    std::cerr << "FAIL: Explicit+Explicit should be 'unstructured'\n";
    return 1;
  }

  std::cout << "PASS TestGetDataModelTypeString\n";
  return 0;
}

int TestNumberOfCells()
{
  // Uniform: 3x2x2 → 12 points, 2*1*1=2 cells
  {
    auto p = MakeUniformPartition();
    if (p.NumberOfPoints() != 12)
    {
      std::cerr << "FAIL TestNumberOfCells(uniform): expected 12 points, got " << p.NumberOfPoints()
                << "\n";
      return 1;
    }
    if (p.NumberOfCells() != 2)
    {
      std::cerr << "FAIL TestNumberOfCells(uniform): expected 2 cells, got " << p.NumberOfCells()
                << "\n";
      return 1;
    }
  }

  // Rectilinear: 3x2x2 → 12 points, 2*1*1=2 cells
  {
    auto p = MakeRectilinearPartition();
    if (p.NumberOfPoints() != 12)
    {
      std::cerr << "FAIL TestNumberOfCells(rectilinear): expected 12 points, got "
                << p.NumberOfPoints() << "\n";
      return 1;
    }
    if (p.NumberOfCells() != 2)
    {
      std::cerr << "FAIL TestNumberOfCells(rectilinear): expected 2 cells, got "
                << p.NumberOfCells() << "\n";
      return 1;
    }
  }

  // Explicit+Structured: 3 points 1D → 2 cells
  {
    auto p = MakeExplicitStructuredPartition();
    if (p.NumberOfPoints() != 3)
    {
      std::cerr << "FAIL TestNumberOfCells(explicit-structured): expected 3 points, got "
                << p.NumberOfPoints() << "\n";
      return 1;
    }
    if (p.NumberOfCells() != 2)
    {
      std::cerr << "FAIL TestNumberOfCells(explicit-structured): expected 2 cells, got "
                << p.NumberOfCells() << "\n";
      return 1;
    }
  }

  // Unstructured single-type: 4 points, 6 conn / 3 verts = 2 triangles
  {
    auto p = MakeUnstructuredSinglePartition();
    if (p.NumberOfPoints() != 4)
    {
      std::cerr << "FAIL TestNumberOfCells(unstructured-single): expected 4 points, got "
                << p.NumberOfPoints() << "\n";
      return 1;
    }
    if (p.NumberOfCells() != 2)
    {
      std::cerr << "FAIL TestNumberOfCells(unstructured-single): expected 2 cells, got "
                << p.NumberOfCells() << "\n";
      return 1;
    }
  }

  // Unstructured explicit: 5 points, 2 cell types
  {
    auto p = MakeUnstructuredExplicitPartition();
    if (p.NumberOfPoints() != 5)
    {
      std::cerr << "FAIL TestNumberOfCells(unstructured-explicit): expected 5 points, got "
                << p.NumberOfPoints() << "\n";
      return 1;
    }
    if (p.NumberOfCells() != 2)
    {
      std::cerr << "FAIL TestNumberOfCells(unstructured-explicit): expected 2 cells, got "
                << p.NumberOfCells() << "\n";
      return 1;
    }
  }

  std::cout << "PASS TestNumberOfCells\n";
  return 0;
}

// Helper: check that a schema string contains all expected substrings.
bool SchemaContains(const std::string& schema,
                    const std::string& label,
                    const std::vector<std::string>& expected)
{
  for (const auto& s : expected)
  {
    if (schema.find(s) == std::string::npos)
    {
      std::cerr << "FAIL TestGenerateSchema(" << label << "): schema missing '" << s << "'\n";
      std::cerr << "Schema:\n" << schema << "\n";
      return false;
    }
  }
  return true;
}

int TestGenerateSchema()
{
  // Uniform: uniform_point_coordinates with dimensions, origin, spacing keys
  {
    auto p = MakeUniformPartition();
    std::string schema = fides::FidesWriter::GenerateSchema({ p });
    if (!SchemaContains(schema,
                        "uniform",
                        { "\"uniform_point_coordinates\"",
                          "\"dimensions\"",
                          "\"origin\"",
                          "\"spacing\"",
                          "\"structured\"" }))
    {
      return 1;
    }
  }

  // Rectilinear: cartesian_product with x_array, y_array, z_array
  {
    auto p = MakeRectilinearPartition();
    std::string schema = fides::FidesWriter::GenerateSchema({ p });
    if (!SchemaContains(schema,
                        "rectilinear",
                        { "\"cartesian_product\"",
                          "\"x_array\"",
                          "\"y_array\"",
                          "\"z_array\"",
                          "\"structured\"" }))
    {
      return 1;
    }
  }

  // Explicit + Structured: basic array coordinates with structured cell_set
  {
    auto p = MakeExplicitStructuredPartition();
    std::string schema = fides::FidesWriter::GenerateSchema({ p });
    if (!SchemaContains(schema,
                        "explicit-structured",
                        { "\"coordinate_system\"", "\"structured\"", "\"dimensions\"" }))
    {
      return 1;
    }
  }

  // Unstructured single-type: single_type cell_set with cell_type and connectivity
  {
    auto p = MakeUnstructuredSinglePartition();
    std::string schema = fides::FidesWriter::GenerateSchema({ p });
    if (!SchemaContains(schema,
                        "unstructured-single",
                        { "\"single_type\"", "\"cell_type\"", "\"coordinate_system\"" }))
    {
      return 1;
    }
  }

  // Unstructured explicit: explicit cell_set with cell_types, connectivity, number_of_vertices
  {
    auto p = MakeUnstructuredExplicitPartition();
    std::string schema = fides::FidesWriter::GenerateSchema({ p });
    if (!SchemaContains(
          schema,
          "unstructured-explicit",
          { "\"explicit\"", "\"cell_types\"", "\"connectivity\"", "\"number_of_vertices\"" }))
    {
      return 1;
    }
  }

  std::cout << "PASS TestGenerateSchema\n";
  return 0;
}

// Helper: write a partition and verify the Fides_Data_Model attribute matches expected.
int RoundTripCheck(const std::string& label,
                   const std::string& fname,
                   fides::PartitionInfo& p,
                   const std::string& expectedModel,
                   adios2::ADIOS& adios)
{
  {
    fides::FidesWriter writer(fname);
    writer.BeginStep();
    writer.Write({ p });
    writer.EndStep();
    writer.Close();
  }

  auto io = adios.DeclareIO("read-" + label);
  auto engine = io.Open(fname, adios2::Mode::Read);
  engine.BeginStep();

  auto modelAttr = io.InquireAttribute<std::string>("Fides_Data_Model");
  if (!modelAttr)
  {
    std::cerr << "FAIL TestWriteReadRoundTrip(" << label
              << "): Fides_Data_Model attribute not found\n";
    engine.EndStep();
    engine.Close();
    return 1;
  }

  std::string modelType = modelAttr.Data()[0];
  if (modelType != expectedModel)
  {
    std::cerr << "FAIL TestWriteReadRoundTrip(" << label << "): Fides_Data_Model is '" << modelType
              << "', expected '" << expectedModel << "'\n";
    engine.EndStep();
    engine.Close();
    return 1;
  }

  engine.EndStep();
  engine.Close();
  return 0;
}

int TestWriteReadRoundTrip()
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif

  auto uniform = MakeUniformPartition();
  if (RoundTripCheck("uniform", "test-pi-uniform.bp", uniform, "uniform", adios))
  {
    return 1;
  }

  auto rectilinear = MakeRectilinearPartition();
  if (RoundTripCheck("rectilinear", "test-pi-rectilinear.bp", rectilinear, "rectilinear", adios))
  {
    return 1;
  }

  auto explStructured = MakeExplicitStructuredPartition();
  if (RoundTripCheck("explicit-structured",
                     "test-pi-explicit-structured.bp",
                     explStructured,
                     "structured",
                     adios))
  {
    return 1;
  }

  auto unsSingle = MakeUnstructuredSinglePartition();
  if (RoundTripCheck("unstructured-single",
                     "test-pi-unstructured-single.bp",
                     unsSingle,
                     "unstructured_single",
                     adios))
  {
    return 1;
  }

  auto unsExplicit = MakeUnstructuredExplicitPartition();
  if (RoundTripCheck("unstructured-explicit",
                     "test-pi-unstructured-explicit.bp",
                     unsExplicit,
                     "unstructured",
                     adios))
  {
    return 1;
  }

  std::cout << "PASS TestWriteReadRoundTrip\n";
  return 0;
}

// A single-type or explicit partition with points but no cells, written
// first, before a partition whose connectivity is int32: the connectivity
// variable takes the element type of the partition with cells, and the
// partition without cells puts an empty block of each cell variable, so that
// blocks pair with partitions.
int CheckPointsWithoutCells(const std::string& label,
                            fides::PartitionInfo withCells,
                            const std::vector<std::string>& cellVariables,
                            adios2::ADIOS& adios)
{
  fides::PartitionInfo pointsOnly;
  pointsOnly.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  pointsOnly.Cells = withCells.Cells;
  pointsOnly.ExplicitCoords = withCells.ExplicitCoords;
  pointsOnly.Fields = withCells.Fields;

  const std::string fname = "test-pi-points-without-cells-" + label + ".bp";
  {
    fides::FidesWriter writer(fname);
    writer.BeginStep();
    writer.Write({ pointsOnly, withCells });
    writer.EndStep();
    writer.Close();
  }

  auto io = adios.DeclareIO("read-points-without-cells-" + label);
  auto engine = io.Open(fname, adios2::Mode::ReadRandomAccess);
  int ret = 0;
  if (io.VariableType("connectivity") != "int32_t")
  {
    std::cerr << "FAIL TestPointsWithoutCells(" << label << "): connectivity is '"
              << io.VariableType("connectivity") << "', expected int32_t\n";
    ret = 1;
  }
  for (const auto& name : cellVariables)
  {
    auto check = [&](auto var) {
      if (!var)
      {
        std::cerr << "FAIL TestPointsWithoutCells(" << label << "): no variable " << name << "\n";
        return 1;
      }
      auto blocks = engine.BlocksInfo(var, 0);
      if (blocks.size() != 2 || blocks[0].Count[0] != 0 || blocks[1].Count[0] == 0)
      {
        std::cerr << "FAIL TestPointsWithoutCells(" << label << "): " << name
                  << " does not have an empty block and then a full one\n";
        return 1;
      }
      return 0;
    };
    const std::string type = io.VariableType(name);
    if (type == "uint8_t")
    {
      ret += check(io.InquireVariable<uint8_t>(name));
    }
    else
    {
      ret += check(io.InquireVariable<int32_t>(name));
    }
  }
  engine.Close();
  return ret;
}

int TestPointsWithoutCells()
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_SELF);
#else
  adios2::ADIOS adios;
#endif
  auto toInt32 = [](const fides::RawArray& in) {
    auto out = fides::AllocateRawArray<int32_t>(in.NumValues);
    for (size_t i = 0; i < in.NumValues; ++i)
    {
      out.GetWritePointer<int32_t>()[i] = static_cast<int32_t>(in.GetPointer<int64_t>()[i]);
    }
    return out;
  };
  int ret = 0;
  {
    auto p = MakeUnstructuredSinglePartition();
    p.SingleTypeConnectivity = toInt32(p.SingleTypeConnectivity);
    ret += CheckPointsWithoutCells("single", p, { "connectivity" }, adios);
  }
  {
    auto p = MakeUnstructuredExplicitPartition();
    p.ExplicitConnectivity = toInt32(p.ExplicitConnectivity);
    ret +=
      CheckPointsWithoutCells("explicit", p, { "connectivity", "cell_types", "num_verts" }, adios);
  }
  if (ret == 0)
  {
    std::cout << "PASS TestPointsWithoutCells\n";
  }
  return ret;
}

// Helper: attempt to write a partition and expect a std::runtime_error.
bool ExpectWriteThrows(const std::string& label, fides::PartitionInfo& p)
{
  const std::string fname = "test-pi-invalid-" + label + ".bp";
  try
  {
    fides::FidesWriter writer(fname);
    writer.BeginStep();
    writer.Write({ p });
    writer.EndStep();
    writer.Close();
    std::cerr << "FAIL TestInvalidPartitions(" << label << "): expected exception, got none\n";
    return false;
  }
  catch (const std::runtime_error&)
  {
    return true;
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAIL TestInvalidPartitions(" << label
              << "): expected runtime_error, got: " << e.what() << "\n";
    return false;
  }
}

int TestInvalidPartitions()
{
  // Uniform with zero Dims
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Uniform;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    // Dims are all 0 by default
    if (!ExpectWriteThrows("uniform-zero-dims", p))
    {
      return 1;
    }
  }

  // Rectilinear with missing coordinate arrays
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    // XCoords, YCoords, ZCoords are all empty by default
    if (!ExpectWriteThrows("rectilinear-empty-coords", p))
    {
      return 1;
    }
  }

  // Explicit+Structured with empty ExplicitCoords
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    // ExplicitCoords is empty, Dims are all 0
    if (!ExpectWriteThrows("explicit-structured-empty-coords", p))
    {
      return 1;
    }
  }

  // Explicit+Structured with coords but zero Dims
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    auto coords = fides::AllocateRawArray<float>(3, 3);
    p.ExplicitCoords = coords;
    // Dims still all 0
    if (!ExpectWriteThrows("explicit-structured-zero-dims", p))
    {
      return 1;
    }
  }

  // Explicit+Structured whose Dims call for more points than it has.
  {
    auto p = MakeExplicitStructuredPartition();
    p.Dims[1] = 2;
    if (!ExpectWriteThrows("explicit-structured-dims-vs-points", p))
    {
      return 1;
    }
  }

  // SingleType whose connectivity is not a whole number of cells.
  {
    auto p = MakeUnstructuredSinglePartition();
    auto conn = fides::AllocateRawArray<int64_t>(p.SingleTypeConnectivity.NumValues - 1);
    for (size_t i = 0; i < conn.NumValues; ++i)
    {
      conn.GetWritePointer<int64_t>()[i] = p.SingleTypeConnectivity.GetPointer<int64_t>()[i];
    }
    p.SingleTypeConnectivity = conn;
    if (!ExpectWriteThrows("single-type-ragged-connectivity", p))
    {
      return 1;
    }
  }

  // SingleType with empty ExplicitCoords
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::SingleType;
    if (!ExpectWriteThrows("single-type-empty-coords", p))
    {
      return 1;
    }
  }

  // SingleType with coords but empty connectivity: a partition with points
  // but no cells, which is refused because no partition has cells in the
  // first step, so the cell shape the schema names is unknown.
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::SingleType;
    auto coords = fides::AllocateRawArray<float>(4, 3);
    p.ExplicitCoords = coords;
    p.SingleCellShape = fides::CellShape::Triangle;
    // SingleTypeConnectivity is empty, VertsPerCell is 0
    if (!ExpectWriteThrows("single-type-empty-connectivity", p))
    {
      return 1;
    }
  }

  // SingleType with coords and connectivity but VertsPerCell == 0
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::SingleType;
    auto coords = fides::AllocateRawArray<float>(4, 3);
    p.ExplicitCoords = coords;
    auto conn = fides::AllocateRawArray<int64_t>(6);
    p.SingleTypeConnectivity = conn;
    p.VertsPerCell = 0;
    if (!ExpectWriteThrows("single-type-zero-verts-per-cell", p))
    {
      return 1;
    }
  }

  // Explicit cells with empty ExplicitCoords
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Explicit;
    if (!ExpectWriteThrows("explicit-cells-empty-coords", p))
    {
      return 1;
    }
  }

  // Explicit cells with coords and num verts but empty cell types. (Coords
  // without any cell arrays are a partition with points but no cells.)
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Explicit;
    auto coords = fides::AllocateRawArray<float>(5, 3);
    p.ExplicitCoords = coords;
    auto numVerts = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitNumVerts = numVerts;
    // ExplicitCellTypes is empty
    if (!ExpectWriteThrows("explicit-cells-empty-cell-types", p))
    {
      return 1;
    }
  }

  // Explicit cells with coords and cell types but empty num verts
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Explicit;
    auto coords = fides::AllocateRawArray<float>(5, 3);
    p.ExplicitCoords = coords;
    auto cellTypes = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitCellTypes = cellTypes;
    // ExplicitNumVerts is empty
    if (!ExpectWriteThrows("explicit-cells-empty-num-verts", p))
    {
      return 1;
    }
  }

  // Explicit cells with coords, cell types, num verts but empty connectivity
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Explicit;
    auto coords = fides::AllocateRawArray<float>(5, 3);
    p.ExplicitCoords = coords;
    auto cellTypes = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitCellTypes = cellTypes;
    auto numVerts = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitNumVerts = numVerts;
    // ExplicitConnectivity is empty
    if (!ExpectWriteThrows("explicit-cells-empty-connectivity", p))
    {
      return 1;
    }
  }

  // Write without calling BeginStep should throw logic_error
  {
    const std::string fname = "test-pi-invalid-no-begin-step.bp";
    auto p = MakeUniformPartition();
    try
    {
      fides::FidesWriter writer(fname);
      writer.Write({ p });
      std::cerr << "FAIL TestInvalidPartitions(no-begin-step): expected exception, got none\n";
      return 1;
    }
    // Empty body is intentional — this is the success path; without this catch,
    // the logic_error would fall through to the std::exception handler below
    // and incorrectly fail the test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::logic_error&)
    {
      // expected
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL TestInvalidPartitions(no-begin-step): expected logic_error, got: "
                << e.what() << "\n";
      return 1;
    }
  }

  std::cout << "PASS TestInvalidPartitions\n";
  return 0;
}

// Write \c steps, one Write per step; the step \c refused (and only it)
// must throw, with a message that mentions \c message.
bool ExpectStepRefused(const std::string& label,
                       const std::vector<std::vector<fides::PartitionInfo>>& steps,
                       size_t refused,
                       const std::string& message)
{
  const std::string fname = "test-pi-array-types-" + label + ".bp";
  fides::FidesWriter writer(fname);
  bool ok = true;
  for (size_t s = 0; s < steps.size(); ++s)
  {
    std::string error;
    try
    {
      writer.BeginStep();
      writer.Write(steps[s]);
      writer.EndStep();
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    if (s == refused && error.find(message) == std::string::npos)
    {
      std::cerr << "FAIL TestArrayTypes(" << label << "): step " << s
                << " expected an error mentioning '" << message << "', got '" << error << "'\n";
      ok = false;
    }
    else if (s != refused && !error.empty())
    {
      std::cerr << "FAIL TestArrayTypes(" << label << "): step " << s << " threw: " << error
                << "\n";
      ok = false;
    }
  }
  writer.Close();
  return ok;
}

// The coordinate and cell arrays of a data set have one element type in
// every partition and step: their variables are defined once, and a put of
// another element type would be dropped by ADIOS2.
int TestArrayTypes()
{
  const std::string same = "must use the same element type";
  auto toInt32 = [](const fides::RawArray& in) {
    auto out = fides::AllocateRawArray<int32_t>(in.NumValues);
    for (size_t i = 0; i < in.NumValues; ++i)
    {
      out.GetWritePointer<int32_t>()[i] = static_cast<int32_t>(in.GetPointer<int64_t>()[i]);
    }
    return out;
  };
  auto toDouble = [](const fides::RawArray& in) {
    auto out = fides::AllocateRawArray<double>(in.NumValues, in.NumComponents);
    const size_t n = in.NumValues * static_cast<size_t>(in.NumComponents);
    for (size_t i = 0; i < n; ++i)
    {
      out.GetWritePointer<double>()[i] = in.GetPointer<float>()[i];
    }
    return out;
  };
  bool ok = true;

  const auto single = MakeUnstructuredSinglePartition();
  auto single32 = single;
  single32.SingleTypeConnectivity = toInt32(single.SingleTypeConnectivity);
  // Between the partitions of a step, and against the first step.
  ok = ExpectStepRefused("connectivity-partitions", { { single, single32 } }, 0, same) && ok;
  ok = ExpectStepRefused("connectivity-later", { { single }, { single32 } }, 1, same) && ok;
  auto singleDouble = single;
  singleDouble.ExplicitCoords = toDouble(single.ExplicitCoords);
  ok = ExpectStepRefused("coordinates-later", { { single }, { singleDouble } }, 1, same) && ok;
  // The same types in every step are written.
  ok = ExpectStepRefused("same-types", { { single32 }, { single32, single32 } }, 99, "") && ok;

  // The x, y and z coordinates of a rectilinear grid share one element
  // type, in the schema.
  auto rect = MakeRectilinearPartition();
  rect.YCoords = toDouble(rect.YCoords);
  ok = ExpectStepRefused("rectilinear-axes", { { rect } }, 0, same) && ok;
  auto rectDouble = MakeRectilinearPartition();
  rectDouble.XCoords = toDouble(rectDouble.XCoords);
  rectDouble.YCoords = toDouble(rectDouble.YCoords);
  rectDouble.ZCoords = toDouble(rectDouble.ZCoords);
  ok = ExpectStepRefused(
         "rectilinear-later", { { MakeRectilinearPartition() }, { rectDouble } }, 1, same) &&
    ok;

  // The cell types of explicit cells are uint8.
  auto explicitCells = MakeUnstructuredExplicitPartition();
  auto cellTypes32 = fides::AllocateRawArray<int32_t>(2);
  cellTypes32.GetWritePointer<int32_t>()[0] = 5;
  cellTypes32.GetWritePointer<int32_t>()[1] = 9;
  explicitCells.ExplicitCellTypes = cellTypes32;
  ok = ExpectStepRefused("explicit-cell-types", { { explicitCells } }, 0, "must be uint8") && ok;

  if (!ok)
  {
    return 1;
  }
  std::cout << "PASS TestArrayTypes\n";
  return 0;
}

} // anonymous namespace

int main(int argc, char** argv)
{
  (void)argc;
  (void)argv;

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int ret = 0;
  ret += TestGetDataModelTypeString();
  ret += TestNumberOfCells();
  ret += TestGenerateSchema();
  ret += TestWriteReadRoundTrip();
  ret += TestInvalidPartitions();
  ret += TestPointsWithoutCells();
  ret += TestArrayTypes();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ret;
}
