//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads of partitions with blocks that have no elements. BP5 stores such a
// block (BP4 does not), and a writer puts one for every variable of a
// partition, so that the blocks of a partition have the same index in every
// variable:
//   - a data-set partition with points but no cells has empty cell blocks;
//   - a data-set partition without points has only empty blocks;
//   - a cell-grid partition without cells of one of the cell types has empty
//     blocks for that type's variables, and is read without that cell type.
// Each is read by random access (STEP_SELECTION) and step by step.
//
// The fixtures are written with the raw ADIOS2 API, so they do not depend on
// what the Fides writers can produce. Each of them has two steps and two
// partitions; partition 0 is complete and partition 1 has the empty blocks.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_VISKORES
#include <viskores/cont/PartitionedDataSet.h>
#endif

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <adios2.h>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{

constexpr size_t NumSteps = 2;

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

/// Value \c i of partition \c part in step \c step.
double Value(size_t step, size_t part, size_t i)
{
  return 100.0 * static_cast<double>(step) + 10.0 * static_cast<double>(part) +
    static_cast<double>(i);
}

std::vector<double> Values(size_t step, size_t part, size_t count)
{
  std::vector<double> values;
  for (size_t i = 0; i < count; ++i)
  {
    values.push_back(Value(step, part, i));
  }
  return values;
}

/// Put a block of \c count elements of local array \c name. \c data may hold
/// more elements than that; an empty block puts none of them.
template <typename T>
void PutBlock(adios2::IO& io,
              adios2::Engine& engine,
              const std::string& name,
              const adios2::Dims& count,
              const std::vector<T>& data)
{
  auto variable = io.InquireVariable<T>(name);
  variable.SetSelection({ {}, count });
  engine.Put(variable, data.data(), adios2::Mode::Sync);
}

void Write(const std::string& filename,
           const std::function<void(adios2::IO&)>& define,
           const std::function<void(adios2::IO&, adios2::Engine&, size_t)>& put)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write");
  // BP4 does not store a block without elements.
  io.SetEngine("BP5");
  define(io);
  auto writer = io.Open(filename, adios2::Mode::Write);
  for (size_t step = 0; step < NumSteps; ++step)
  {
    writer.BeginStep();
    put(io, writer, step);
    writer.EndStep();
  }
  writer.Close();
}

/// Read every step of \c filename by random access (the last step first) and
/// step by step, calling \c check with the container, the step and a label.
bool ReadSteps(const std::string& schema,
               const std::string& filename,
               const std::string& label,
               fides::DataSetType type,
               const std::function<bool(fides::DataContainer&, size_t, const std::string&)>& check)
{
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  bool ok = true;
  {
    fides::io::DataSetReader reader(schema, fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths);
    for (size_t step : { 1, 0 })
    {
      const std::string slabel = label + " random-access step " + std::to_string(step);
      try
      {
        fides::metadata::MetaData selections;
        selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        auto container = reader.ReadDataSet(paths, selections, type);
        ok = check(*container, step, slabel) && ok;
      }
      catch (const std::exception& e)
      {
        ok = Check(false, slabel + ": " + e.what());
      }
    }
  }
  fides::io::DataSetReader reader(schema, fides::io::DataSetReader::DataModelInput::JSONString);
  size_t step = 0;
  for (; step < NumSteps + 1; ++step)
  {
    if (reader.PrepareNextStep(paths) != fides::StepStatus::OK)
    {
      break;
    }
    const std::string slabel = label + " streaming step " + std::to_string(step);
    try
    {
      fides::metadata::MetaData selections;
      auto container = reader.ReadDataSet(paths, selections, type);
      ok = check(*container, step, slabel) && ok;
    }
    catch (const std::exception& e)
    {
      // The step was left open, so no further step can be read.
      return Check(false, slabel + ": " + e.what());
    }
  }
  return Check(step == NumSteps, label + " streaming: read " + std::to_string(step) + " steps") &&
    ok;
}

//----------------------------------------------------------------------------
// Data sets

/// What partition 1 of a data set holds.
enum class Partition1
{
  PointsWithoutCells,
  NoPoints
};

/// The triangle of a partition, as a single-type or an explicit cell set.
struct DataSetCase
{
  std::string Name;
  bool ExplicitCells;
  Partition1 Kind;

  size_t Points(size_t part) const
  {
    return part == 1 && this->Kind == Partition1::NoPoints ? 0 : 3;
  }
  size_t Cells(size_t part) const { return part == 1 ? 0 : 1; }
};

void DefineDataSet(adios2::IO& io, const DataSetCase& testCase)
{
  io.DefineVariable<double>("points", {}, {}, { 3, 3 });
  io.DefineVariable<std::int64_t>("connectivity", {}, {}, { 3 });
  io.DefineVariable<double>("f", {}, {}, { 3 });
  if (testCase.ExplicitCells)
  {
    io.DefineVariable<std::uint8_t>("cell_types", {}, {}, { 1 });
    io.DefineVariable<std::int32_t>("num_verts", {}, {}, { 1 });
  }
}

void PutDataSet(adios2::IO& io, adios2::Engine& engine, const DataSetCase& testCase, size_t step)
{
  for (size_t part = 0; part < 2; ++part)
  {
    const size_t points = testCase.Points(part);
    const size_t cells = testCase.Cells(part);
    const double x = static_cast<double>(part);
    PutBlock<double>(io, engine, "points", { points, 3 }, { x, 0, 0, x + 1, 0, 0, x, 1, 0 });
    PutBlock<double>(io, engine, "f", { points }, Values(step, part, 3));
    PutBlock<std::int64_t>(io, engine, "connectivity", { 3 * cells }, { 0, 1, 2 });
    if (testCase.ExplicitCells)
    {
      PutBlock<std::uint8_t>(io, engine, "cell_types", { cells }, { 5 }); // triangle
      PutBlock<std::int32_t>(io, engine, "num_verts", { cells }, { 3 });
    }
  }
}

std::string DataSetSchema(const DataSetCase& testCase)
{
  const std::string cellSet = testCase.ExplicitCells
    ? R"("cell_set_type": "explicit",
      "connectivity": { "array_type": "basic", "data_source": "source",
                        "variable": "connectivity" },
      "cell_types": { "array_type": "basic", "data_source": "source", "variable": "cell_types" },
      "number_of_vertices": { "array_type": "basic", "data_source": "source",
                              "variable": "num_verts" })"
    : R"("cell_set_type": "single_type", "cell_type": "triangle",
      "data_source": "source", "variable": "connectivity")";
  return R"({ "data_set": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "coordinate_system": {
      "array": { "array_type": "basic", "data_source": "source", "variable": "points",
                 "is_vector": "true" }
    },
    "cell_set": {
      )" +
    cellSet + R"(
    },
    "fields": [
      { "name": "f", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "f" } }
    ]
  }
})";
}

bool CheckVTKDataSet(fides::DataContainer& container,
                     size_t step,
                     const DataSetCase& testCase,
                     const std::string& label)
{
  auto pds = fides::GetAsVTKPDS(container);
  if (!Check(pds && pds->GetNumberOfPartitions() == 2, label + ": expected two partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int part = 0; part < 2; ++part)
  {
    const std::string plabel = label + " partition " + std::to_string(part);
    auto* ug = vtkUnstructuredGrid::SafeDownCast(pds->GetPartition(part));
    if (!Check(ug != nullptr, plabel + ": not a vtkUnstructuredGrid"))
    {
      ok = false;
      continue;
    }
    const auto points = static_cast<vtkIdType>(testCase.Points(part));
    const auto cells = static_cast<vtkIdType>(testCase.Cells(part));
    ok = Check(ug->GetNumberOfPoints() == points,
               plabel + ": " + std::to_string(ug->GetNumberOfPoints()) + " points, expected " +
                 std::to_string(points)) &&
      ok;
    ok = Check(ug->GetNumberOfCells() == cells,
               plabel + ": " + std::to_string(ug->GetNumberOfCells()) + " cells, expected " +
                 std::to_string(cells)) &&
      ok;
    vtkDataArray* f = ug->GetPointData()->GetArray("f");
    if (points == 0)
    {
      ok = Check(f == nullptr || f->GetNumberOfTuples() == 0,
                 plabel + ": field f should have no values") &&
        ok;
      continue;
    }
    if (!Check(f != nullptr && f->GetNumberOfTuples() == points,
               plabel + ": field f is missing or has the wrong size"))
    {
      ok = false;
      continue;
    }
    for (vtkIdType i = 0; i < points; ++i)
    {
      ok =
        Check(std::abs(f->GetComponent(i, 0) - Value(step, part, static_cast<size_t>(i))) < 1e-12,
              plabel + ": wrong value of field f") &&
        ok;
    }
  }
  return ok;
}

#if FIDES_USE_VISKORES
bool CheckViskoresDataSet(fides::DataContainer& container,
                          const DataSetCase& testCase,
                          const std::string& label)
{
  auto pds = fides::GetAsViskoresPDS(container);
  if (!Check(pds.GetNumberOfPartitions() == 2, label + ": expected two partitions"))
  {
    return false;
  }
  bool ok = true;
  for (viskores::Id part = 0; part < 2; ++part)
  {
    const std::string plabel = label + " partition " + std::to_string(part);
    const auto& ds = pds.GetPartition(part);
    const auto points = static_cast<viskores::Id>(testCase.Points(static_cast<size_t>(part)));
    const auto cells = static_cast<viskores::Id>(testCase.Cells(static_cast<size_t>(part)));
    ok = Check(ds.GetNumberOfPoints() == points,
               plabel + ": " + std::to_string(ds.GetNumberOfPoints()) + " points, expected " +
                 std::to_string(points)) &&
      ok;
    ok = Check(ds.GetNumberOfCells() == cells,
               plabel + ": " + std::to_string(ds.GetNumberOfCells()) + " cells, expected " +
                 std::to_string(cells)) &&
      ok;
    if (points > 0)
    {
      ok = Check(ds.HasPointField("f") && ds.GetPointField("f").GetNumberOfValues() == points,
                 plabel + ": field f is missing or has the wrong size") &&
        ok;
    }
  }
  return ok;
}
#endif

bool TestDataSets()
{
  const std::vector<DataSetCase> cases{
    { "single-type-points-without-cells", false, Partition1::PointsWithoutCells },
    { "explicit-points-without-cells", true, Partition1::PointsWithoutCells },
    { "single-type-no-points", false, Partition1::NoPoints },
    { "explicit-no-points", true, Partition1::NoPoints },
  };
  bool ok = true;
  for (const auto& testCase : cases)
  {
    const std::string filename = "test-empty-blocks-" + testCase.Name + ".bp";
    Write(
      filename,
      [&](adios2::IO& io) { DefineDataSet(io, testCase); },
      [&](adios2::IO& io, adios2::Engine& engine, size_t step) {
        PutDataSet(io, engine, testCase, step);
      });
    const std::string schema = DataSetSchema(testCase);
    ok = ReadSteps(schema,
                   filename,
                   testCase.Name + " VTK",
                   fides::DataSetType::VTK,
                   [&](fides::DataContainer& container, size_t step, const std::string& label) {
                     return CheckVTKDataSet(container, step, testCase, label);
                   }) &&
      ok;
#if FIDES_USE_VISKORES
    ok = ReadSteps(schema,
                   filename,
                   testCase.Name + " Viskores",
                   fides::DataSetType::Viskores,
                   [&](fides::DataContainer& container, size_t, const std::string& label) {
                     return CheckViskoresDataSet(container, testCase, label);
                   }) &&
      ok;
#endif
  }
  return ok;
}

//----------------------------------------------------------------------------
// Cell grid

/// A cell grid of vtkDGTri and vtkDGQuad cells that share the points, with a
/// shape attribute and a discontinuous scalar attribute "temp". Partition 0
/// has four points, a triangle and a quadrilateral; partition 1 has three
/// points and a triangle, so its vtkDGQuad blocks are empty.
void DefineCellGrid(adios2::IO& io)
{
  const std::vector<std::string> cellTypes{ "vtkDGTri", "vtkDGQuad" };
  io.DefineAttribute<std::string>("cell_types", cellTypes.data(), cellTypes.size());
  io.DefineAttribute<std::string>("vtkDGTri/shape", "triangle");
  io.DefineAttribute<std::string>("vtkDGQuad/shape", "quadrilateral");

  io.DefineAttribute<std::string>("shape/space", "R3");
  io.DefineAttribute<std::int32_t>("shape/components", 3);
  io.DefineAttribute<std::int32_t>("shape/is_shape", 1);
  io.DefineAttribute<std::string>("temp/space", "R");
  io.DefineAttribute<std::int32_t>("temp/components", 1);
  for (const auto& cellType : cellTypes)
  {
    io.DefineAttribute<std::string>("shape/" + cellType + "/function_space", "HGRAD");
    io.DefineAttribute<std::string>("shape/" + cellType + "/basis", "C");
    io.DefineAttribute<std::int32_t>("shape/" + cellType + "/order", 1);
    io.DefineAttribute<std::string>("shape/" + cellType + "/dof_sharing", "coordinates");
    io.DefineAttribute<std::string>("shape/" + cellType + "/values", "coordinates/points");
    io.DefineAttribute<std::string>("shape/" + cellType + "/connectivity", cellType + "/conn");

    io.DefineAttribute<std::string>("temp/" + cellType + "/function_space", "HGRAD");
    io.DefineAttribute<std::string>("temp/" + cellType + "/basis", "C");
    io.DefineAttribute<std::int32_t>("temp/" + cellType + "/order", 1);
    io.DefineAttribute<std::string>("temp/" + cellType + "/values", cellType + "/temp");
  }

  io.DefineVariable<double>("coordinates/points", {}, {}, { 4, 3 });
  io.DefineVariable<std::int64_t>("vtkDGTri/conn", {}, {}, { 1, 3 });
  io.DefineVariable<double>("vtkDGTri/temp", {}, {}, { 1, 3 });
  io.DefineVariable<std::int64_t>("vtkDGQuad/conn", {}, {}, { 1, 4 });
  io.DefineVariable<double>("vtkDGQuad/temp", {}, {}, { 1, 4 });
}

/// The "temp" values of the quadrilateral follow those of the triangle.
constexpr size_t QuadValueOffset = 3;

void PutCellGrid(adios2::IO& io, adios2::Engine& engine, size_t step)
{
  for (size_t part = 0; part < 2; ++part)
  {
    const size_t quads = part == 0 ? 1 : 0;
    const double x = static_cast<double>(2 * part);
    PutBlock<double>(io,
                     engine,
                     "coordinates/points",
                     { 3 + quads, 3 },
                     { x, 0, 0, x + 1, 0, 0, x, 1, 0, x + 1, 1, 0 });
    const auto values = Values(step, part, 7);
    PutBlock<std::int64_t>(io, engine, "vtkDGTri/conn", { 1, 3 }, { 0, 1, 2 });
    PutBlock<double>(io, engine, "vtkDGTri/temp", { 1, 3 }, values);
    PutBlock<std::int64_t>(io, engine, "vtkDGQuad/conn", { quads, 4 }, { 0, 1, 3, 2 });
    PutBlock<double>(io,
                     engine,
                     "vtkDGQuad/temp",
                     { quads, 4 },
                     std::vector<double>(values.begin() + QuadValueOffset, values.end()));
  }
}

/// The shape attribute is static, as in the Fides writer's cell-grid schema.
const char* CellGridSchema = R"({ "cell_grid": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "cell_attributes": [
      { "name": "shape", "data_source": "source", "static": true },
      { "name": "temp", "data_source": "source" }
    ]
  }
})";

bool CheckCellTypeValues(vtkCellAttribute* temp,
                         const std::string& cellType,
                         size_t step,
                         size_t part,
                         size_t offset,
                         size_t count,
                         const std::string& label)
{
  auto info = temp->GetCellTypeInfo(vtkStringToken(cellType));
  auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
  if (!Check(values != nullptr && values->GetNumberOfValues() == static_cast<vtkIdType>(count),
             label + ": temp of " + cellType + " is missing or has the wrong size"))
  {
    return false;
  }
  for (size_t i = 0; i < count; ++i)
  {
    const auto id = static_cast<vtkIdType>(i);
    const double got = values->GetComponent(id / values->GetNumberOfComponents(),
                                            static_cast<int>(id % values->GetNumberOfComponents()));
    if (!Check(std::abs(got - Value(step, part, offset + i)) < 1e-12,
               label + ": wrong temp value of " + cellType))
    {
      return false;
    }
  }
  return true;
}

bool CheckCellGrid(fides::DataContainer& container, size_t step, const std::string& label)
{
  auto pds = fides::GetAsVTKPDS(container);
  if (!Check(pds && pds->GetNumberOfPartitions() == 2, label + ": expected two partitions"))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int part = 0; part < 2; ++part)
  {
    const std::string plabel = label + " partition " + std::to_string(part);
    auto* cg = vtkCellGrid::SafeDownCast(pds->GetPartitionAsDataObject(part));
    if (!Check(cg != nullptr, plabel + ": not a vtkCellGrid"))
    {
      ok = false;
      continue;
    }
    const bool hasQuad = part == 0;
    ok = Check(cg->GetCellType(vtkStringToken("vtkDGTri")) != nullptr,
               plabel + ": cell type vtkDGTri is missing") &&
      ok;
    ok = Check((cg->GetCellType(vtkStringToken("vtkDGQuad")) != nullptr) == hasQuad,
               plabel +
                 (hasQuad ? ": cell type vtkDGQuad is missing"
                          : ": cell type vtkDGQuad should be left out")) &&
      ok;
    const vtkIdType cells = hasQuad ? 2 : 1;
    ok = Check(cg->GetNumberOfCells() == cells,
               plabel + ": " + std::to_string(cg->GetNumberOfCells()) + " cells, expected " +
                 std::to_string(cells)) &&
      ok;
    auto* temp = cg->GetCellAttributeByName("temp");
    if (!Check(temp != nullptr, plabel + ": attribute temp is missing"))
    {
      ok = false;
      continue;
    }
    ok = CheckCellTypeValues(temp, "vtkDGTri", step, part, 0, 3, plabel) && ok;
    if (hasQuad)
    {
      ok = CheckCellTypeValues(temp, "vtkDGQuad", step, part, QuadValueOffset, 4, plabel) && ok;
    }
  }
  return ok;
}

bool TestCellGrid()
{
  const std::string filename = "test-empty-blocks-cell-grid.bp";
  Write(filename, DefineCellGrid, PutCellGrid);
  return ReadSteps(CellGridSchema, filename, "cell-grid", fides::DataSetType::VTK, CheckCellGrid);
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  (void)argc;
  (void)argv;

  bool ok = TestDataSets();
  ok = TestCellGrid() && ok;

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "Empty-block tests passed." : "Empty-block tests FAILED.") << std::endl;
  return ok ? 0 : 1;
}
