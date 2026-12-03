//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads of steps in which a target (a data set, a cell grid, or an item of a
// collection) has no data, or only some of its variables. A writer leaves out
// every variable of a target that has no data on any rank in a step, and may
// write a field at a different cadence than the mesh. Static arrays do not
// change between steps, so a target with a static mesh is read in every step
// in which its mesh can be read, with its field only in the steps that hold
// the field. A target without static arrays is read with no partitions in a
// step that holds none of its variables. Both are checked step by step and by
// random access (STEP_SELECTION).
//
// The fixtures are written with the raw ADIOS2 API, so they do not depend on
// what the Fides writers can produce. Each of them has four steps; a target
// that has data in a step holds two partitions with one triangle each, whose
// field values encode the step and the partition (see Value()).
//
// A Layout says in which steps a target's mesh (the points and cells, or
// the cell grid's shape attribute) and its field are written, whether the
// data model marks the mesh static, and in which steps the target must be
// read with partitions. The layouts cover:
//   - mesh and field in steps 0 and 2, nothing in step 1 and in the last
//     step 3: with a mesh that is not static, the target is empty in steps 1
//     and 3; with a static mesh (the writer's cell-grid schema marks the
//     shape static), the mesh is read in every step and the field only in
//     steps 0 and 2;
//   - a static mesh written only in step 0 with a field in steps 0 and 2:
//     the mesh is read in every step, without the field in steps 1 and 3;
//   - a static mesh written only in step 0 and no field: the mesh is read
//     in every step;
//   - a static mesh and a field written only in step 2: by random access the
//     mesh is read in every step (from step 2); step by step it cannot be
//     read before step 2, and is read from then on.
//   - a data set whose cell set is static and whose points are not, both
//     written in steps 0 and 2: without points it is empty in steps 1 and 3.
// The collections have a data-set item "mesh" and a cell-grid item "dg"
// whose data is in different steps, with every combination of static and
// non-static meshes, so each item follows its own rule.
//
// A data set and a cell grid whose number of partitions goes down between
// steps (2 then 1, 3 then 1, 3, 2 then 1, and 2, none, then 1) are read with
// BP4 and BP5. Reading such a BP4 file step by step used to abort the process
// in ADIOS2.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkInformation.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkUnstructuredGrid.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <adios2.h>

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <iostream>
#include <set>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{

constexpr size_t NumSteps = 4;
constexpr size_t NumPartitions = 2;
constexpr size_t NumPoints = 3;

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

/// The value of point (or DOF) \c i of partition \c part in step \c step.
double Value(size_t step, size_t part, size_t i)
{
  return 100.0 * static_cast<double>(step) + 10.0 * static_cast<double>(part) +
    static_cast<double>(i);
}

std::vector<double> Values(size_t step, size_t part)
{
  std::vector<double> values;
  for (size_t i = 0; i < NumPoints; ++i)
  {
    values.push_back(Value(step, part, i));
  }
  return values;
}

std::vector<double> Points(size_t part)
{
  const double x = static_cast<double>(part);
  return { x, 0, 0, x + 1, 0, 0, x, 1, 0 };
}

const std::vector<std::int64_t> Connectivity{ 0, 1, 2 };

/// Where a target's variables are written and what the data model says.
struct Layout
{
  /// Whether the data model marks the mesh static.
  bool StaticMesh;
  /// The steps in which the mesh variables are written.
  std::set<size_t> MeshSteps;
  /// The steps in which the field is written; with none, the data model has
  /// no field.
  std::set<size_t> FieldSteps;
  /// The steps in which the target must be read with partitions.
  std::set<size_t> DataSteps;
  /// When reading step by step, the steps in which the target must be read
  /// with partitions, if not \c DataSteps: a static mesh cannot be read
  /// before the first step that holds it.
  std::set<size_t> StreamingDataSteps;

  const std::set<size_t>& GetDataSteps(bool streaming) const
  {
    return streaming && !this->StreamingDataSteps.empty() ? this->StreamingDataSteps
                                                          : this->DataSteps;
  }

  /// Whether the data model marks only the cell set of a data set static,
  /// with points that are not: a mesh with fixed topology and moving points.
  bool StaticCellsOnly = false;

  bool HasField() const { return !this->FieldSteps.empty(); }
};

bool Has(const std::set<size_t>& steps, size_t step)
{
  return steps.count(step) > 0;
}

/// Define the variables of a data set (or data-set item, under \c prefix):
/// a local array per partition for the points, the triangle and a point
/// field.
void DefineDataSet(adios2::IO& io, const std::string& prefix)
{
  io.DefineVariable<double>(prefix + "points", {}, {}, { NumPoints, 3 });
  io.DefineVariable<std::int64_t>(prefix + "connectivity", {}, {}, { 3 });
  io.DefineVariable<double>(prefix + "f", {}, {}, { NumPoints });
}

void PutDataSet(adios2::IO& io,
                adios2::Engine& engine,
                const std::string& prefix,
                const Layout& layout,
                size_t step,
                size_t numPartitions = NumPartitions)
{
  for (size_t part = 0; part < numPartitions; ++part)
  {
    if (Has(layout.MeshSteps, step))
    {
      engine.Put(
        io.InquireVariable<double>(prefix + "points"), Points(part).data(), adios2::Mode::Sync);
      engine.Put(io.InquireVariable<std::int64_t>(prefix + "connectivity"),
                 Connectivity.data(),
                 adios2::Mode::Sync);
    }
    if (Has(layout.FieldSteps, step))
    {
      engine.Put(
        io.InquireVariable<double>(prefix + "f"), Values(step, part).data(), adios2::Mode::Sync);
    }
  }
}

/// Attributes describing a cell grid of vtkDGTri cells with a shape
/// attribute and a discontinuous scalar attribute "temp". In a collection
/// they are shared by the items; the variables are under the item name.
void DefineCellGridAttributes(adios2::IO& io)
{
  const std::vector<std::string> cellTypes{ "vtkDGTri" };
  io.DefineAttribute<std::string>("cell_types", cellTypes.data(), cellTypes.size());
  io.DefineAttribute<std::string>("vtkDGTri/shape", "triangle");

  io.DefineAttribute<std::string>("shape/space", "R3");
  io.DefineAttribute<std::int32_t>("shape/components", 3);
  io.DefineAttribute<std::int32_t>("shape/is_shape", 1);
  io.DefineAttribute<std::string>("shape/vtkDGTri/function_space", "HGRAD");
  io.DefineAttribute<std::string>("shape/vtkDGTri/basis", "C");
  io.DefineAttribute<std::int32_t>("shape/vtkDGTri/order", 1);
  io.DefineAttribute<std::string>("shape/vtkDGTri/dof_sharing", "coordinates");
  io.DefineAttribute<std::string>("shape/vtkDGTri/values", "coordinates/points");
  io.DefineAttribute<std::string>("shape/vtkDGTri/connectivity", "vtkDGTri/conn");

  io.DefineAttribute<std::string>("temp/space", "R");
  io.DefineAttribute<std::int32_t>("temp/components", 1);
  io.DefineAttribute<std::string>("temp/vtkDGTri/function_space", "HGRAD");
  io.DefineAttribute<std::string>("temp/vtkDGTri/basis", "C");
  io.DefineAttribute<std::int32_t>("temp/vtkDGTri/order", 1);
  io.DefineAttribute<std::string>("temp/vtkDGTri/values", "vtkDGTri/temp");
}

/// Define the variables of a cell grid (or cell-grid item, under \c prefix):
/// a local array per partition for the points, the connectivity of its one
/// triangle and the triangle's "temp" values.
void DefineCellGrid(adios2::IO& io, const std::string& prefix)
{
  io.DefineVariable<double>(prefix + "coordinates/points", {}, {}, { NumPoints, 3 });
  io.DefineVariable<std::int64_t>(prefix + "vtkDGTri/conn", {}, {}, { 1, NumPoints });
  io.DefineVariable<double>(prefix + "vtkDGTri/temp", {}, {}, { 1, NumPoints });
}

void PutCellGrid(adios2::IO& io,
                 adios2::Engine& engine,
                 const std::string& prefix,
                 const Layout& layout,
                 size_t step,
                 size_t numPartitions = NumPartitions)
{
  for (size_t part = 0; part < numPartitions; ++part)
  {
    if (Has(layout.MeshSteps, step))
    {
      engine.Put(io.InquireVariable<double>(prefix + "coordinates/points"),
                 Points(part).data(),
                 adios2::Mode::Sync);
      engine.Put(io.InquireVariable<std::int64_t>(prefix + "vtkDGTri/conn"),
                 Connectivity.data(),
                 adios2::Mode::Sync);
    }
    if (Has(layout.FieldSteps, step))
    {
      engine.Put(io.InquireVariable<double>(prefix + "vtkDGTri/temp"),
                 Values(step, part).data(),
                 adios2::Mode::Sync);
    }
  }
}

/// Write \c numSteps steps, calling \c put for each of them (which puts
/// nothing in a step where every target is empty).
void Write(const std::string& filename,
           const std::string& engine,
           const std::function<void(adios2::IO&)>& define,
           const std::function<void(adios2::IO&, adios2::Engine&, size_t)>& put,
           size_t numSteps = NumSteps)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write");
  io.SetEngine(engine);
  define(io);
  auto writer = io.Open(filename, adios2::Mode::Write);
  for (size_t step = 0; step < numSteps; ++step)
  {
    writer.BeginStep();
    put(io, writer, step);
    writer.EndStep();
  }
  writer.Close();
}

std::string StaticMember(bool isStatic)
{
  return isStatic ? R"(, "static": true)" : "";
}

std::string DataSetBody(const Layout& layout)
{
  const std::string isStatic = StaticMember(layout.StaticMesh);
  const std::string cellsStatic = StaticMember(layout.StaticMesh || layout.StaticCellsOnly);
  std::string body = R"(
      "coordinate_system": {
        "array": { "array_type": "basic", "data_source": "source", "variable": "points",
                   "is_vector": "true")" +
    isStatic + R"( }
      },
      "cell_set": {
        "cell_set_type": "single_type", "cell_type": "triangle",
        "data_source": "source", "variable": "connectivity")" +
    cellsStatic + R"(
      })";
  if (layout.HasField())
  {
    body += R"(,
      "fields": [
        { "name": "f", "association": "points",
          "array": { "array_type": "basic", "data_source": "source", "variable": "f" } }
      ])";
  }
  return body;
}

std::string CellGridBody(const Layout& layout)
{
  std::string body = R"(
      "cell_attributes": [
        { "name": "shape", "data_source": "source")" +
    StaticMember(layout.StaticMesh) + " }";
  if (layout.HasField())
  {
    body += R"(,
        { "name": "temp", "data_source": "source" })";
  }
  return body + "\n      ]";
}

std::string DataSetSchema(const Layout& layout)
{
  return std::string(R"({ "data_set": {
      "data_sources": [ { "name": "source", "filename_mode": "input" } ],
      "step_information": { "data_source": "source" },)") +
    DataSetBody(layout) + "\n  }\n}";
}

/// Like the writer's cell-grid schema for a file without time values, this
/// has no step_information: the reader takes the steps of the cell grid's
/// data source.
std::string CellGridSchema(const Layout& layout)
{
  return std::string(R"({ "cell_grid": {
      "data_sources": [ { "name": "source", "filename_mode": "input" } ],)") +
    CellGridBody(layout) + "\n  }\n}";
}

std::string CollectionSchema(const Layout& mesh, const Layout& dg)
{
  return std::string(R"({ "collection": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "datasets": [
      { "name": "mesh", "data_set": {)") +
    DataSetBody(mesh) + R"(
      } },
      { "name": "dg", "cell_grid": {)" +
    CellGridBody(dg) + R"(
      } }
    ]
  }
})";
}

bool CheckValues(vtkDataArray* array, size_t step, size_t part, const std::string& label)
{
  if (!Check(array != nullptr, label + ": values are missing") ||
      !Check(array->GetNumberOfValues() == static_cast<vtkIdType>(NumPoints),
             label + ": wrong number of values"))
  {
    return false;
  }
  for (vtkIdType i = 0; i < array->GetNumberOfValues(); ++i)
  {
    const double want = Value(step, part, static_cast<size_t>(i));
    const double got = array->GetComponent(i / array->GetNumberOfComponents(),
                                           static_cast<int>(i % array->GetNumberOfComponents()));
    if (std::abs(got - want) > 1e-12)
    {
      return Check(false,
                   label + ": holds value " + std::to_string(got) + ", expected " +
                     std::to_string(want) + " (step " + std::to_string(step) + ")");
    }
  }
  return true;
}

/// Check that \c pds holds the data-set partitions of \c step, with the
/// field only when it is in the step, or no partitions when the layout has
/// no data in the step.
bool CheckDataSet(vtkPartitionedDataSet* pds,
                  size_t step,
                  bool streaming,
                  const Layout& layout,
                  const std::string& label,
                  size_t numPartitions = NumPartitions)
{
  const bool hasData = Has(layout.GetDataSteps(streaming), step);
  if (!Check(pds != nullptr, label + ": no partitioned data set"))
  {
    return false;
  }
  const unsigned int want = hasData ? static_cast<unsigned int>(numPartitions) : 0;
  if (!Check(pds->GetNumberOfPartitions() == want,
             label + ": " + std::to_string(pds->GetNumberOfPartitions()) +
               " partitions, expected " + std::to_string(want)))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int part = 0; part < pds->GetNumberOfPartitions(); ++part)
  {
    const std::string plabel = label + " partition " + std::to_string(part);
    auto* ug = vtkUnstructuredGrid::SafeDownCast(pds->GetPartition(part));
    if (!Check(ug != nullptr, plabel + ": not a vtkUnstructuredGrid"))
    {
      ok = false;
      continue;
    }
    ok = Check(ug->GetNumberOfPoints() == static_cast<vtkIdType>(NumPoints) &&
                 ug->GetNumberOfCells() == 1,
               plabel + ": wrong number of points or cells") &&
      ok;
    vtkDataArray* f = ug->GetPointData()->GetArray("f");
    if (Has(layout.FieldSteps, step))
    {
      ok = CheckValues(f, step, part, plabel + " field f") && ok;
    }
    else
    {
      ok = Check(f == nullptr, plabel + ": field f should be absent") && ok;
    }
  }
  return ok;
}

/// Check that \c pds holds the cell-grid partitions of \c step, with the
/// field's values only when it is in the step, or no partitions when the
/// layout has no data in the step.
bool CheckCellGrid(vtkPartitionedDataSet* pds,
                   size_t step,
                   bool streaming,
                   const Layout& layout,
                   const std::string& label,
                   size_t numPartitions = NumPartitions)
{
  const bool hasData = Has(layout.GetDataSteps(streaming), step);
  if (!Check(pds != nullptr, label + ": no partitioned data set"))
  {
    return false;
  }
  const unsigned int want = hasData ? static_cast<unsigned int>(numPartitions) : 0;
  if (!Check(pds->GetNumberOfPartitions() == want,
             label + ": " + std::to_string(pds->GetNumberOfPartitions()) +
               " partitions, expected " + std::to_string(want)))
  {
    return false;
  }
  bool ok = true;
  for (unsigned int part = 0; part < pds->GetNumberOfPartitions(); ++part)
  {
    const std::string plabel = label + " partition " + std::to_string(part);
    auto* cg = vtkCellGrid::SafeDownCast(pds->GetPartitionAsDataObject(part));
    if (!Check(cg != nullptr, plabel + ": not a vtkCellGrid"))
    {
      ok = false;
      continue;
    }
    ok = Check(cg->GetNumberOfCells() == 1, plabel + ": wrong number of cells") && ok;
    auto* temp = cg->GetCellAttributeByName("temp");
    if (!Has(layout.FieldSteps, step))
    {
      // A cell grid has the attributes of the data model in every partition;
      // the field just has no values when it is not in the step.
      if (temp)
      {
        auto info = temp->GetCellTypeInfo(vtkStringToken("vtkDGTri"));
        auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
        ok = Check(values == nullptr || values->GetNumberOfValues() == 0,
                   plabel + ": attribute temp should have no values") &&
          ok;
      }
      continue;
    }
    if (!Check(temp != nullptr, plabel + ": attribute temp is missing"))
    {
      ok = false;
      continue;
    }
    auto info = temp->GetCellTypeInfo(vtkStringToken("vtkDGTri"));
    ok = CheckValues(info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values")),
                     step,
                     part,
                     plabel + " attribute temp") &&
      ok;
  }
  return ok;
}

vtkPartitionedDataSet* GetItem(vtkPartitionedDataSetCollection* pdc, const std::string& name)
{
  for (unsigned int i = 0; pdc && i < pdc->GetNumberOfPartitionedDataSets(); ++i)
  {
    if (pdc->HasMetaData(i) && pdc->GetMetaData(i)->Has(vtkCompositeDataSet::NAME()) &&
        name == pdc->GetMetaData(i)->Get(vtkCompositeDataSet::NAME()))
    {
      return pdc->GetPartitionedDataSet(i);
    }
  }
  return nullptr;
}

/// A target to read: how to write its file, its schema, which steps hold
/// data, and how to check what was read in a step.
struct Target
{
  std::string Name;
  std::function<void(adios2::IO&)> Define;
  std::function<void(adios2::IO&, adios2::Engine&, size_t)> Put;
  std::string Schema;
  /// Called with the container, the step and whether it is read step by step.
  std::function<bool(fides::DataContainer&, size_t, bool, const std::string&)> CheckStep;
};

bool ReadStepByStep(const Target& target,
                    const std::string& filename,
                    const std::string& label,
                    size_t numSteps = NumSteps)
{
  fides::io::DataSetReader reader(target.Schema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  bool ok = true;
  size_t step = 0;
  for (; step < numSteps + 1; ++step)
  {
    auto status = reader.PrepareNextStep(paths);
    if (status == fides::StepStatus::EndOfStream)
    {
      break;
    }
    const std::string slabel = label + " streaming step " + std::to_string(step);
    if (!Check(status == fides::StepStatus::OK, slabel + ": step not ready"))
    {
      return false;
    }
    try
    {
      fides::metadata::MetaData selections;
      auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
      ok = target.CheckStep(*container, step, true, slabel) && ok;
    }
    catch (const std::exception& e)
    {
      // The step was left open, so no further step can be read.
      return Check(false, slabel + ": " + e.what());
    }
  }
  return Check(step == numSteps, label + " streaming: read " + std::to_string(step) + " steps") &&
    ok;
}

/// Read the steps in the order \c steps; by default, starting with the last
/// step, going back and forth between steps with and without data.
bool ReadRandomAccess(const Target& target,
                      const std::string& filename,
                      const std::string& label,
                      size_t numSteps = NumSteps,
                      const std::vector<size_t>& steps = { 3, 1, 2, 0, 3, 2 })
{
  fides::io::DataSetReader reader(target.Schema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  auto metaData = reader.ReadMetaData(paths);
  bool ok = Check(
    metaData.Has(fides::keys::NUMBER_OF_STEPS()) &&
      metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems == numSteps,
    label + " random access: wrong number of steps");
  for (size_t step : steps)
  {
    const std::string slabel = label + " random-access step " + std::to_string(step);
    try
    {
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
      auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
      ok = target.CheckStep(*container, step, false, slabel) && ok;
    }
    catch (const std::exception& e)
    {
      ok = Check(false, slabel + ": " + e.what());
    }
  }
  return ok;
}

std::vector<Target> Targets()
{
  const std::set<size_t> allSteps{ 0, 1, 2, 3 };
  // Mesh and field in steps 0 and 2, nothing in step 1 and in the last step:
  // a target without static arrays is empty there.
  const Layout middleAndLast{ false, { 0, 2 }, { 0, 2 }, { 0, 2 } };
  // The same with a static mesh: the mesh persists in every step.
  const Layout middleAndLastStatic{ true, { 0, 2 }, { 0, 2 }, allSteps };
  // A static mesh written once and a field in steps 0 and 2: the mesh is
  // read in every step, without the field in steps 1 and 3.
  const Layout meshOnce{ true, { 0 }, { 0, 2 }, allSteps };
  // Only a static mesh, written once: it is read in every step.
  const Layout allStaticOnce{ true, { 0 }, {}, allSteps };
  // A static mesh and a field written in step 2 only: by random access the
  // mesh is read from step 2 in every step; step by step, from step 2 on.
  const Layout meshLate{ true, { 2 }, { 2 }, allSteps, { 2, 3 } };

  // A static cell set with points that are not static, both in steps 0 and
  // 2: without points the data set has no data in steps 1 and 3, although its
  // cells are cached.
  const Layout staticCells{ false, { 0, 2 }, { 0, 2 }, { 0, 2 }, {}, true };

  const std::vector<std::pair<std::string, Layout>> layouts{
    { "", middleAndLastStatic }, { "-dynamic-mesh", middleAndLast },
    { "-mesh-once", meshOnce },  { "-all-static-once", allStaticOnce },
    { "-mesh-late", meshLate },
  };

  std::vector<Target> targets;
  for (const auto& [suffix, layout] : layouts)
  {
    targets.push_back(
      { "data-set" + suffix,
        [](adios2::IO& io) { DefineDataSet(io, ""); },
        [layout = layout](adios2::IO& io, adios2::Engine& engine, size_t step) {
          PutDataSet(io, engine, "", layout, step);
        },
        DataSetSchema(layout),
        [layout = layout](
          fides::DataContainer& container, size_t step, bool streaming, const std::string& label) {
          auto pds = fides::GetAsVTKPDS(container);
          return CheckDataSet(pds.GetPointer(), step, streaming, layout, label);
        } });

    targets.push_back(
      { "cell-grid" + suffix,
        [](adios2::IO& io) {
          DefineCellGridAttributes(io);
          DefineCellGrid(io, "");
        },
        [layout = layout](adios2::IO& io, adios2::Engine& engine, size_t step) {
          PutCellGrid(io, engine, "", layout, step);
        },
        CellGridSchema(layout),
        [layout = layout](
          fides::DataContainer& container, size_t step, bool streaming, const std::string& label) {
          auto pds = fides::GetAsVTKPDS(container);
          return CheckCellGrid(pds.GetPointer(), step, streaming, layout, label);
        } });
  }

  targets.push_back(
    { "data-set-static-cells",
      [](adios2::IO& io) { DefineDataSet(io, ""); },
      [staticCells](adios2::IO& io, adios2::Engine& engine, size_t step) {
        PutDataSet(io, engine, "", staticCells, step);
      },
      DataSetSchema(staticCells),
      [staticCells](
        fides::DataContainer& container, size_t step, bool streaming, const std::string& label) {
        auto pds = fides::GetAsVTKPDS(container);
        return CheckDataSet(pds.GetPointer(), step, streaming, staticCells, label);
      } });

  // A collection whose items have data in different middle steps and none in
  // the last step. An item with a static mesh is read in every step; one
  // without is empty where it has no data.
  struct CollectionCase
  {
    std::string Suffix;
    bool StaticMeshItem;
    bool StaticDGItem;
  };
  const std::vector<CollectionCase> collectionCases{ { "", true, true },
                                                     { "-dynamic-mesh", false, false },
                                                     { "-dynamic-dg-item", true, false },
                                                     { "-dynamic-mesh-item", false, true } };
  for (const auto& collectionCase : collectionCases)
  {
    const bool staticMesh = collectionCase.StaticMeshItem;
    const bool staticDG = collectionCase.StaticDGItem;
    const Layout mesh{
      staticMesh, { 0, 2 }, { 0, 2 }, staticMesh ? allSteps : std::set<size_t>{ 0, 2 }
    };
    const Layout dg{ staticDG, { 0, 1 }, { 0, 1 }, staticDG ? allSteps : std::set<size_t>{ 0, 1 } };
    const std::string name = "collection" + collectionCase.Suffix;
    targets.push_back(
      { name,
        [](adios2::IO& io) {
          DefineCellGridAttributes(io);
          DefineDataSet(io, "mesh/");
          DefineCellGrid(io, "dg/");
        },
        [mesh, dg](adios2::IO& io, adios2::Engine& engine, size_t step) {
          PutDataSet(io, engine, "mesh/", mesh, step);
          PutCellGrid(io, engine, "dg/", dg, step);
        },
        CollectionSchema(mesh, dg),
        [mesh, dg](
          fides::DataContainer& container, size_t step, bool streaming, const std::string& label) {
          auto pdc = fides::GetAsVTKPDC(container);
          if (!Check(pdc != nullptr, label + ": not a partitioned data set collection"))
          {
            return false;
          }
          bool ok = CheckDataSet(
            GetItem(pdc.GetPointer(), "mesh"), step, streaming, mesh, label + " item mesh");
          ok = CheckCellGrid(
                 GetItem(pdc.GetPointer(), "dg"), step, streaming, dg, label + " item dg") &&
            ok;
          return ok;
        } });
  }
  return targets;
}


/// Check that \c container holds only partition 1 of the data set or cell
/// grid of \c step, or no partitions when the layout has no data in the step.
bool CheckSelectedBlock(fides::DataContainer& container,
                        bool cellGrid,
                        size_t step,
                        const Layout& layout,
                        const std::string& label)
{
  auto pds = fides::GetAsVTKPDS(container);
  if (!Check(pds != nullptr, label + ": no partitioned data set"))
  {
    return false;
  }
  const unsigned int want = Has(layout.DataSteps, step) ? 1 : 0;
  if (!Check(pds->GetNumberOfPartitions() == want,
             label + ": " + std::to_string(pds->GetNumberOfPartitions()) +
               " partitions, expected " + std::to_string(want)))
  {
    return false;
  }
  if (want == 0)
  {
    return true;
  }
  const bool hasField = Has(layout.FieldSteps, step);
  if (cellGrid)
  {
    auto* cg = vtkCellGrid::SafeDownCast(pds->GetPartitionAsDataObject(0));
    if (!Check(cg != nullptr, label + ": not a vtkCellGrid") ||
        !Check(cg->GetNumberOfCells() == 1, label + ": wrong number of cells"))
    {
      return false;
    }
    auto* temp = cg->GetCellAttributeByName("temp");
    vtkDataArray* values = nullptr;
    if (temp)
    {
      auto info = temp->GetCellTypeInfo(vtkStringToken("vtkDGTri"));
      values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    }
    return hasField ? CheckValues(values, step, 1, label + " attribute temp")
                    : Check(values == nullptr || values->GetNumberOfValues() == 0,
                            label + ": attribute temp should have no values");
  }
  auto* ug = vtkUnstructuredGrid::SafeDownCast(pds->GetPartition(0));
  if (!Check(ug != nullptr, label + ": not a vtkUnstructuredGrid") ||
      !Check(ug->GetNumberOfPoints() == static_cast<vtkIdType>(NumPoints) &&
               ug->GetNumberOfCells() == 1,
             label + ": wrong number of points or cells"))
  {
    return false;
  }
  double point[3];
  ug->GetPoint(0, point);
  bool ok = Check(point[0] == Points(1)[0], label + ": not the points of partition 1");
  vtkDataArray* f = ug->GetPointData()->GetArray("f");
  return (hasField ? CheckValues(f, step, 1, label + " field f")
                   : Check(f == nullptr, label + ": field f should be absent")) &&
    ok;
}

/// Reads with a block selection of steps in which the target has no data:
/// the selected partition is read in the steps that have data, with the
/// rules of the unselected reads for the other steps.
bool TestBlockSelection(const std::string& engine)
{
  const std::set<size_t> allSteps{ 0, 1, 2, 3 };
  const std::vector<std::pair<std::string, Layout>> layouts{
    { "dynamic-mesh", { false, { 0, 2 }, { 0, 2 }, { 0, 2 } } },
    { "static-mesh", { true, { 0, 2 }, { 0, 2 }, allSteps } },
  };
  bool ok = true;
  for (const auto& [name, layout] : layouts)
  {
    for (bool cellGrid : { false, true })
    {
      const std::string label =
        std::string("block-selection ") + (cellGrid ? "cell-grid " : "data-set ") + name;
      const std::string filename = std::string("test-empty-steps-block-selection-") +
        (cellGrid ? "cell-grid-" : "data-set-") + name + "-" + engine + ".bp";
      Write(
        filename,
        engine,
        [cellGrid](adios2::IO& io) {
          if (cellGrid)
          {
            DefineCellGridAttributes(io);
            DefineCellGrid(io, "");
          }
          else
          {
            DefineDataSet(io, "");
          }
        },
        [cellGrid, layout = layout](adios2::IO& io, adios2::Engine& writer, size_t step) {
          if (cellGrid)
          {
            PutCellGrid(io, writer, "", layout, step);
          }
          else
          {
            PutDataSet(io, writer, "", layout, step);
          }
        });
      const std::string schema = cellGrid ? CellGridSchema(layout) : DataSetSchema(layout);
      std::unordered_map<std::string, std::string> paths{ { "source", filename } };
      fides::metadata::Vector<size_t> blocks;
      blocks.Data.push_back(1);

      {
        fides::io::DataSetReader reader(schema,
                                        fides::io::DataSetReader::DataModelInput::JSONString);
        reader.ReadMetaData(paths);
        for (size_t step : { 3, 1, 2, 0, 3, 2 })
        {
          const std::string slabel = label + " random-access step " + std::to_string(step);
          try
          {
            fides::metadata::MetaData selections;
            selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
            selections.Set(fides::keys::BLOCK_SELECTION(), blocks);
            auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
            ok = CheckSelectedBlock(*container, cellGrid, step, layout, slabel) && ok;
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
          selections.Set(fides::keys::BLOCK_SELECTION(), blocks);
          auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
          ok = CheckSelectedBlock(*container, cellGrid, step, layout, slabel) && ok;
        }
        catch (const std::exception& e)
        {
          // The step was left open, so no further step can be read.
          ok = Check(false, slabel + ": " + e.what());
          break;
        }
      }
      ok = Check(step == NumSteps, label + " streaming: read " + std::to_string(step) + " steps") &&
        ok;
    }
  }
  return ok;
}

/// Reads of a target whose number of partitions goes down from one step to
/// the next, also across a step without its data. Each partition is a block
/// of a local array, and ADIOS2 keeps the block Fides selected for a variable
/// in one step until it selects another. The steps also hold a scalar and a
/// string variable, so that no step of a BP4 file is without variables.
bool TestPartitionCounts(const std::string& engine)
{
  const std::vector<std::vector<size_t>> countsList{ { 2, 1 }, { 3, 1 }, { 3, 2, 1 }, { 2, 0, 1 } };
  bool ok = true;
  for (const auto& counts : countsList)
  {
    std::string countsName;
    std::set<size_t> dataSteps;
    std::vector<size_t> randomAccessSteps;
    for (size_t step = 0; step < counts.size(); ++step)
    {
      countsName += (step > 0 ? "-" : "") + std::to_string(counts[step]);
      if (counts[step] > 0)
      {
        dataSteps.insert(step);
      }
      // Each step from the last to the first, and back to the last.
      randomAccessSteps.insert(randomAccessSteps.begin(), step);
      randomAccessSteps.push_back(step);
    }
    const Layout layout{ false, dataSteps, dataSteps, dataSteps };

    for (bool cellGrid : { false, true })
    {
      const std::string name =
        std::string(cellGrid ? "cell-grid" : "data-set") + "-partitions-" + countsName;
      Target target{
        name,
        [cellGrid](adios2::IO& io) {
          io.DefineVariable<std::int32_t>("step");
          io.DefineVariable<std::string>("label");
          if (cellGrid)
          {
            DefineCellGridAttributes(io);
            DefineCellGrid(io, "");
          }
          else
          {
            DefineDataSet(io, "");
          }
        },
        [cellGrid, layout, counts](adios2::IO& io, adios2::Engine& writer, size_t step) {
          writer.Put(io.InquireVariable<std::int32_t>("step"),
                     static_cast<std::int32_t>(step),
                     adios2::Mode::Sync);
          writer.Put(io.InquireVariable<std::string>("label"),
                     "step " + std::to_string(step),
                     adios2::Mode::Sync);
          if (cellGrid)
          {
            PutCellGrid(io, writer, "", layout, step, counts[step]);
          }
          else
          {
            PutDataSet(io, writer, "", layout, step, counts[step]);
          }
        },
        cellGrid ? CellGridSchema(layout) : DataSetSchema(layout),
        [cellGrid, layout, counts](
          fides::DataContainer& container, size_t step, bool streaming, const std::string& label) {
          auto pds = fides::GetAsVTKPDS(container);
          return cellGrid
            ? CheckCellGrid(pds.GetPointer(), step, streaming, layout, label, counts[step])
            : CheckDataSet(pds.GetPointer(), step, streaming, layout, label, counts[step]);
        }
      };
      const std::string label = name + " " + engine;
      const std::string filename = "test-empty-steps-" + name + "-" + engine + ".bp";
      Write(filename, engine, target.Define, target.Put, counts.size());
      ok = ReadStepByStep(target, filename, label, counts.size()) && ok;
      ok = ReadRandomAccess(target, filename, label, counts.size(), randomAccessSteps) && ok;
    }
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  (void)argc;
  (void)argv;

  // BP5 only: opening a BP4 file with a step that holds no variables
  // crashes in ADIOS2 2.13 (BP4Deserializer::ParsePGIndexPerStep).
  const std::string engine = "BP5";
  bool ok = true;
  for (const auto& target : Targets())
  {
    const std::string label = target.Name + " " + engine;
    const std::string filename = "test-empty-steps-" + target.Name + "-" + engine + ".bp";
    Write(filename, engine, target.Define, target.Put);
    ok = ReadStepByStep(target, filename, label) && ok;
    ok = ReadRandomAccess(target, filename, label) && ok;
  }
  ok = TestBlockSelection(engine) && ok;
  for (const std::string partitionsEngine : { "BP4", "BP5" })
  {
    ok = TestPartitionCounts(partitionsEngine) && ok;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "Empty-step tests passed." : "Empty-step tests FAILED.") << std::endl;
  return ok ? 0 : 1;
}
