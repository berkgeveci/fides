//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Random-access reads (STEP_SELECTION) of variables that are not in every
// step. ADIOS2 numbers a variable's steps among the steps that hold it, so
// the reader must map the selected step to the variable's own. A variable
// missing from the selected step is absent then, as when reading step by
// step, except for a static variable, which is read from the first step
// that holds it. What is read is checked in the IR that ReadDataSet returns.

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#include <conduit.hpp>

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

constexpr size_t NumSteps = 4;
constexpr size_t NumPoints = 2 * 2 * 3;

using irtest::Check;

double Value(size_t step, size_t i)
{
  return 100.0 * static_cast<double>(step) + static_cast<double>(i);
}

/// Steps 0..3 of a 2x2x3 structured grid: "points" (static) only in step 0,
/// "always" in every step, "once" only in step 0 and "gappy" only in steps 1
/// and 3. Also the uniform grid values "origin" ({step, 0, 0}, in every step)
/// and "spacing" ({2, 2, 2}, only in step 0).
void Write(const std::string& filename, const std::string& engine)
{
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write");
  io.SetEngine(engine);
  const adios2::Dims shape{ 2, 2, 3 };
  const adios2::Dims start{ 0, 0, 0 };
  auto points = io.DefineVariable<double>("points", { NumPoints, 3 }, { 0, 0 }, { NumPoints, 3 });
  auto always = io.DefineVariable<double>("always", shape, start, shape);
  auto once = io.DefineVariable<double>("once", shape, start, shape);
  auto gappy = io.DefineVariable<double>("gappy", shape, start, shape);
  auto origin = io.DefineVariable<double>("origin", { 3 }, { 0 }, { 3 });
  auto spacing = io.DefineVariable<double>("spacing", { 3 }, { 0 }, { 3 });
  const std::vector<double> spacingValues{ 2.0, 2.0, 2.0 };

  std::vector<double> coords;
  for (size_t k = 0; k < 2; ++k)
  {
    for (size_t j = 0; j < 2; ++j)
    {
      for (size_t i = 0; i < 3; ++i)
      {
        coords.insert(coords.end(),
                      { static_cast<double>(i), static_cast<double>(j), static_cast<double>(k) });
      }
    }
  }

  auto engineHandle = io.Open(filename, adios2::Mode::Write);
  for (size_t s = 0; s < NumSteps; ++s)
  {
    std::vector<double> values(NumPoints);
    for (size_t i = 0; i < NumPoints; ++i)
    {
      values[i] = Value(s, i);
    }
    const std::vector<double> originValues{ static_cast<double>(s), 0.0, 0.0 };
    engineHandle.BeginStep();
    engineHandle.Put(always, values.data(), adios2::Mode::Sync);
    engineHandle.Put(origin, originValues.data(), adios2::Mode::Sync);
    if (s == 0)
    {
      engineHandle.Put(points, coords.data(), adios2::Mode::Sync);
      engineHandle.Put(once, values.data(), adios2::Mode::Sync);
      engineHandle.Put(spacing, spacingValues.data(), adios2::Mode::Sync);
    }
    if (s == 1 || s == 3)
    {
      engineHandle.Put(gappy, values.data(), adios2::Mode::Sync);
    }
    engineHandle.EndStep();
  }
  engineHandle.Close();
}

const char* DataModel = R"({
  "random_access": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "coordinate_system": {
      "array": { "array_type": "basic", "data_source": "source", "variable": "points",
                 "is_vector": "true", "static": true }
    },
    "cell_set": {
      "cell_set_type": "structured",
      "dimensions": { "source": "variable_dimensions", "data_source": "source",
                      "variable": "always" }
    },
    "fields": [
      { "name": "always", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "always" } },
      { "name": "once", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "once" } },
      { "name": "gappy", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "gappy" } }
    ]
  }
})";

/// Check that point field \c name of partition \c part holds step \c step's
/// values, or is absent when \c step is negative.
bool CheckField(const fides::OutputBuilder& ir,
                const conduit::Node& part,
                const std::string& name,
                int step,
                const std::string& label)
{
  const conduit::Node* field = irtest::FindField(part, name, "points");
  if (step < 0)
  {
    return Check(field == nullptr, label + ": '" + name + "' should be absent");
  }
  if (!Check(field != nullptr, label + ": '" + name + "' is missing"))
  {
    return false;
  }
  const fides::Buffer buffer = fides::BufferFromNode(ir, *field, "values");
  if (!Check(buffer.IsValid() && buffer.NumValues == NumPoints,
             label + ": '" + name + "' has the wrong size"))
  {
    return false;
  }
  const auto values = irtest::AsDoubles(buffer);
  for (size_t i = 0; i < buffer.NumValues; ++i)
  {
    const double want = Value(static_cast<size_t>(step), i);
    // The first component of tuple i.
    if (std::abs(values[i * static_cast<size_t>(buffer.NumComponents)] - want) > 1e-12)
    {
      return Check(false,
                   label + ": '" + name + "' holds step " +
                     std::to_string(static_cast<long>(values[0] / 100)) +
                     "'s values, expected step " + std::to_string(step) + "'s");
    }
  }
  return true;
}

/// The single partition of the single item of \c ir, or nullptr.
const conduit::Node* OnlyPartition(const fides::OutputBuilder& ir)
{
  const conduit::Node& items = irtest::Items(ir);
  if (items.number_of_children() != 1 || irtest::NumberOfPartitions(items[0]) != 1)
  {
    return nullptr;
  }
  return &items[0]["partitions"][0];
}

bool TestEngine(const std::string& engine)
{
  const std::string filename = "test-random-access-steps-" + engine + ".bp";
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
  }
  Write(filename, engine);

  fides::io::DataSetReader reader(DataModel, fides::io::DataSetReader::DataModelInput::JSONString);
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  auto metaData = reader.ReadMetaData(paths);
  bool ok = Check(
    metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems == NumSteps,
    engine + ": wrong number of steps");

  // Start with the last step, so the static coordinates are first read in
  // a step that does not hold them.
  for (size_t step : std::vector<size_t>{ 3, 1, 2, 0 })
  {
    const std::string label = engine + " step " + std::to_string(step);
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto ir = reader.ReadDataSet(paths, selections);
    const conduit::Node* ds = OnlyPartition(*ir);
    if (!Check(ds != nullptr, label + ": expected one partition"))
    {
      ok = false;
      continue;
    }
    if (!Check(irtest::NumberOfPoints(*ir, *ds) == NumPoints, label + ": wrong number of points"))
    {
      ok = false;
      continue;
    }
    const auto points = irtest::Points(*ir, *ds);
    const size_t last = 3 * (NumPoints - 1);
    ok = Check(points.size() == 3 * NumPoints && points[last] == 2.0 && points[last + 1] == 1.0 &&
                 points[last + 2] == 1.0,
               label + ": wrong coordinates") &&
      ok;
    const int s = static_cast<int>(step);
    ok = CheckField(*ir, *ds, "always", s, label) && ok;
    ok = CheckField(*ir, *ds, "once", step == 0 ? 0 : -1, label) && ok;
    ok = CheckField(*ir, *ds, "gappy", (step == 1 || step == 3) ? s : -1, label) && ok;
  }
  return ok;
}

/// A uniform grid whose dimensions come from \c dimensionsVariable.
std::string DimensionsDataModel(const std::string& dimensionsVariable, bool isStatic)
{
  const std::string dimensions =
    R"({ "source": "variable_dimensions", "data_source": "source", "variable": ")" +
    dimensionsVariable + "\"" + (isStatic ? R"(, "static": true)" : "") + " }";
  return R"({
  "dimensions": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "coordinate_system": {
      "array": { "array_type": "uniform_point_coordinates",
                 "dimensions": )" +
    dimensions + R"(,
                 "origin": { "source": "array", "values": [0.0, 0.0, 0.0] },
                 "spacing": { "source": "array", "values": [1.0, 1.0, 1.0] } }
    },
    "cell_set": { "cell_set_type": "structured", "dimensions": )" +
    dimensions + R"( },
    "fields": [
      { "name": "always", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "always" } }
    ]
  }
})";
}

/// Check that \c ir holds the grid with step \c step's "always", or no
/// partitions when \c hasGrid is false.
bool CheckGrid(const fides::OutputBuilder& ir, size_t step, bool hasGrid, const std::string& label)
{
  const conduit::Node& items = irtest::Items(ir);
  if (!Check(items.number_of_children() == 1, label + ": no partitioned data set"))
  {
    return false;
  }
  const auto parts = irtest::NumberOfPartitions(items[0]);
  if (!hasGrid)
  {
    return Check(parts == 0, label + ": expected no partitions");
  }
  if (!Check(parts == 1, label + ": expected one partition"))
  {
    return false;
  }
  const conduit::Node& ds = items[0]["partitions"][0];
  return Check(irtest::NumberOfPoints(ir, ds) == NumPoints && irtest::NumberOfCells(ir, ds) == 2,
               label + ": wrong number of points or cells") &&
    CheckField(ir, ds, "always", static_cast<int>(step), label);
}

/// Dimensions taken from a variable that is only in step 0 ("once"). Marked
/// static, they are read in every step, by random access and step by step.
/// Not static, the variable is absent from the other steps, where the grid
/// has no partitions.
bool TestDimensions(const std::string& engine)
{
  // Written by TestEngine.
  const std::string filename = "test-random-access-steps-" + engine + ".bp";
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  bool ok = true;
  for (bool isStatic : { true, false })
  {
    const std::string model = DimensionsDataModel("once", isStatic);
    const std::string name =
      engine + (isStatic ? " static dimensions" : " dimensions that are not static");
    {
      fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
      reader.ReadMetaData(paths);
      for (size_t step : std::vector<size_t>{ 3, 1, 2, 0, 3 })
      {
        const std::string label = name + " random-access step " + std::to_string(step);
        try
        {
          fides::metadata::MetaData selections;
          selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
          auto ir = reader.ReadDataSet(paths, selections);
          ok = CheckGrid(*ir, step, isStatic || step == 0, label) && ok;
        }
        catch (const std::exception& e)
        {
          ok = Check(false, label + ": " + e.what());
        }
      }
    }
    {
      fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
      size_t step = 0;
      for (; step < NumSteps + 1; ++step)
      {
        if (reader.PrepareNextStep(paths) != fides::StepStatus::OK)
        {
          break;
        }
        const std::string label = name + " streaming step " + std::to_string(step);
        try
        {
          fides::metadata::MetaData selections;
          auto ir = reader.ReadDataSet(paths, selections);
          ok = CheckGrid(*ir, step, isStatic || step == 0, label) && ok;
        }
        catch (const std::exception& e)
        {
          // The step was left open, so no further step can be read.
          ok = Check(false, label + ": " + e.what());
          break;
        }
      }
      ok =
        Check(step == NumSteps, name + " streaming: read " + std::to_string(step) + " steps") && ok;
    }
  }
  return ok;
}

/// A uniform grid whose origin and spacing are read from the data with
/// "array_variable" values: the origin changes every step, and the spacing,
/// marked static, is written only in step 0. Each step has its own origin
/// and the spacing of step 0, by random access and step by step.
bool TestUniformValues(const std::string& engine)
{
  // Written by TestEngine.
  const std::string filename = "test-random-access-steps-" + engine + ".bp";
  std::unordered_map<std::string, std::string> paths{ { "source", filename } };
  const std::string model = R"({
  "uniform_values": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "step_information": { "data_source": "source" },
    "coordinate_system": {
      "array": { "array_type": "uniform_point_coordinates",
                 "dimensions": { "source": "variable_dimensions", "data_source": "source",
                                 "variable": "always" },
                 "origin": { "source": "array_variable", "data_source": "source",
                             "variable": "origin" },
                 "spacing": { "source": "array_variable", "data_source": "source",
                              "variable": "spacing", "static": true } }
    },
    "cell_set": { "cell_set_type": "structured",
                  "dimensions": { "source": "variable_dimensions", "data_source": "source",
                                  "variable": "always" } },
    "fields": [
      { "name": "always", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "always" } }
    ]
  }
})";
  auto check = [](const fides::OutputBuilder& ir, size_t step, const std::string& label) {
    const conduit::Node* ds = OnlyPartition(ir);
    if (!Check(ds != nullptr, label + ": expected one partition"))
    {
      return false;
    }
    const conduit::Node& cs = (*ds)["coordinate_system"];
    const double* origin = cs["origin"].as_float64_ptr();
    const double* spacing = cs["spacing"].as_float64_ptr();
    return Check(origin[0] == static_cast<double>(step) && origin[1] == 0.0 && origin[2] == 0.0,
                 label + ": the origin of the step") &&
      Check(spacing[0] == 2.0 && spacing[1] == 2.0 && spacing[2] == 2.0,
            label + ": the static spacing") &&
      CheckField(ir, *ds, "always", static_cast<int>(step), label);
  };

  bool ok = true;
  {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths);
    for (size_t step : std::vector<size_t>{ 3, 1, 2, 0, 3 })
    {
      const std::string label =
        engine + " uniform values random-access step " + std::to_string(step);
      try
      {
        fides::metadata::MetaData selections;
        selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        ok = check(*reader.ReadDataSet(paths, selections), step, label) && ok;
      }
      catch (const std::exception& e)
      {
        ok = Check(false, label + ": " + e.what());
      }
    }
  }
  {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    for (size_t step = 0; step < NumSteps; ++step)
    {
      const std::string label = engine + " uniform values streaming step " + std::to_string(step);
      if (!Check(reader.PrepareNextStep(paths) == fides::StepStatus::OK, label))
      {
        return false;
      }
      try
      {
        ok = check(*reader.ReadDataSet(paths, fides::metadata::MetaData()), step, label) && ok;
      }
      catch (const std::exception& e)
      {
        // The step was left open, so no further step can be read.
        return Check(false, label + ": " + e.what());
      }
    }
  }
  return ok;
}

/// A file read with a predefined data model (chosen from its Fides
/// attributes) whose mesh is written only in step 0, with a point field "f"
/// in every step.
struct PredefinedCase
{
  std::string Name;
  size_t NumberOfPoints;
  size_t NumberOfCells;
  std::function<void(adios2::IO&)> Define;
  /// Puts the mesh variables.
  std::function<void(adios2::IO&, adios2::Engine&)> PutMesh;
  /// The shape of "f".
  adios2::Dims FieldShape;
};

void DefineFieldAttributes(adios2::IO& io)
{
  io.DefineAttribute<std::string>("Fides_Variable_List", "f");
  io.DefineAttribute<std::string>("Fides_Variable_Associations", "points");
}

std::vector<PredefinedCase> PredefinedCases()
{
  std::vector<PredefinedCase> cases;

  // The 2x2x3 grid as a uniform grid whose dimensions come from "once".
  cases.push_back({ "uniform",
                    NumPoints,
                    2,
                    [](adios2::IO& io) {
                      const std::vector<double> origin{ 0, 0, 0 };
                      const std::vector<double> spacing{ 1, 1, 1 };
                      io.DefineAttribute<std::string>("Fides_Data_Model", "uniform");
                      io.DefineAttribute<double>("Fides_Origin", origin.data(), origin.size());
                      io.DefineAttribute<double>("Fides_Spacing", spacing.data(), spacing.size());
                      io.DefineAttribute<std::string>("Fides_Dimension_Variable", "once");
                      io.DefineVariable<double>("once", { 2, 2, 3 }, { 0, 0, 0 }, { 2, 2, 3 });
                    },
                    [](adios2::IO& io, adios2::Engine& engine) {
                      const std::vector<double> values(NumPoints, 0.0);
                      engine.Put(
                        io.InquireVariable<double>("once"), values.data(), adios2::Mode::Sync);
                    },
                    { 2, 2, 3 } });

  // The same grid as a rectilinear grid.
  cases.push_back({ "rectilinear",
                    NumPoints,
                    2,
                    [](adios2::IO& io) {
                      io.DefineAttribute<std::string>("Fides_Data_Model", "rectilinear");
                      io.DefineAttribute<std::string>("Fides_X_Variable", "x");
                      io.DefineAttribute<std::string>("Fides_Y_Variable", "y");
                      io.DefineAttribute<std::string>("Fides_Z_Variable", "z");
                      io.DefineAttribute<std::string>("Fides_Dimension_Variable", "f");
                      io.DefineVariable<double>("x", { 3 }, { 0 }, { 3 });
                      io.DefineVariable<double>("y", { 2 }, { 0 }, { 2 });
                      io.DefineVariable<double>("z", { 2 }, { 0 }, { 2 });
                    },
                    [](adios2::IO& io, adios2::Engine& engine) {
                      const std::vector<double> x{ 0, 1, 2 };
                      const std::vector<double> yz{ 0, 1 };
                      engine.Put(io.InquireVariable<double>("x"), x.data(), adios2::Mode::Sync);
                      engine.Put(io.InquireVariable<double>("y"), yz.data(), adios2::Mode::Sync);
                      engine.Put(io.InquireVariable<double>("z"), yz.data(), adios2::Mode::Sync);
                    },
                    { 2, 2, 3 } });

  // Twelve points and two triangles with an explicit cell set.
  cases.push_back(
    { "unstructured",
      NumPoints,
      2,
      [](adios2::IO& io) {
        io.DefineAttribute<std::string>("Fides_Data_Model", "unstructured");
        io.DefineAttribute<std::string>("Fides_Coordinates_Variable", "points");
        io.DefineAttribute<std::string>("Fides_Connectivity_Variable", "connectivity");
        io.DefineAttribute<std::string>("Fides_Cell_Types_Variable", "cell_types");
        io.DefineAttribute<std::string>("Fides_Num_Vertices_Variable", "num_verts");
        io.DefineVariable<double>("points", { NumPoints, 3 }, { 0, 0 }, { NumPoints, 3 });
        io.DefineVariable<std::int64_t>("connectivity", { 6 }, { 0 }, { 6 });
        io.DefineVariable<std::uint8_t>("cell_types", { 2 }, { 0 }, { 2 });
        io.DefineVariable<std::int32_t>("num_verts", { 2 }, { 0 }, { 2 });
      },
      [](adios2::IO& io, adios2::Engine& engine) {
        std::vector<double> coords;
        for (size_t i = 0; i < NumPoints; ++i)
        {
          coords.insert(coords.end(),
                        { static_cast<double>(i % 3),
                          static_cast<double>((i / 3) % 2),
                          static_cast<double>(i / 6) });
        }
        const std::vector<std::int64_t> connectivity{ 0, 1, 3, 1, 4, 3 };
        const std::vector<std::uint8_t> cellTypes{ 5, 5 }; // triangles
        const std::vector<std::int32_t> numVerts{ 3, 3 };
        engine.Put(io.InquireVariable<double>("points"), coords.data(), adios2::Mode::Sync);
        engine.Put(io.InquireVariable<std::int64_t>("connectivity"),
                   connectivity.data(),
                   adios2::Mode::Sync);
        engine.Put(
          io.InquireVariable<std::uint8_t>("cell_types"), cellTypes.data(), adios2::Mode::Sync);
        engine.Put(
          io.InquireVariable<std::int32_t>("num_verts"), numVerts.data(), adios2::Mode::Sync);
      },
      { NumPoints } });

  return cases;
}

/// A predefined data model marks mesh arrays (and a dimensions variable)
/// that are written in only one step of several static, so the mesh is read
/// in every step.
bool TestPredefined(const std::string& engine)
{
  bool ok = true;
  for (const auto& testCase : PredefinedCases())
  {
    const std::string filename =
      "test-random-access-steps-predefined-" + testCase.Name + "-" + engine + ".bp";
    {
      std::error_code ec;
      std::filesystem::remove_all(filename, ec);
      adios2::ADIOS adios;
      auto io = adios.DeclareIO("write");
      io.SetEngine(engine);
      testCase.Define(io);
      DefineFieldAttributes(io);
      const adios2::Dims start(testCase.FieldShape.size(), 0);
      auto f = io.DefineVariable<double>("f", testCase.FieldShape, start, testCase.FieldShape);
      auto writer = io.Open(filename, adios2::Mode::Write);
      for (size_t s = 0; s < NumSteps; ++s)
      {
        std::vector<double> values(NumPoints);
        for (size_t i = 0; i < NumPoints; ++i)
        {
          values[i] = Value(s, i);
        }
        writer.BeginStep();
        if (s == 0)
        {
          testCase.PutMesh(io, writer);
        }
        writer.Put(f, values.data(), adios2::Mode::Sync);
        writer.EndStep();
      }
      writer.Close();
    }

    std::unordered_map<std::string, std::string> paths{ { "source", filename } };
    fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
    reader.ReadMetaData(paths);
    for (size_t step : std::vector<size_t>{ 3, 1, 0 })
    {
      const std::string label =
        engine + " predefined " + testCase.Name + " step " + std::to_string(step);
      try
      {
        fides::metadata::MetaData selections;
        selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
        auto ir = reader.ReadDataSet(paths, selections);
        const conduit::Node* ds = OnlyPartition(*ir);
        if (!Check(ds != nullptr, label + ": expected one partition"))
        {
          ok = false;
          continue;
        }
        ok = Check(irtest::NumberOfPoints(*ir, *ds) == testCase.NumberOfPoints &&
                     irtest::NumberOfCells(*ir, *ds) == testCase.NumberOfCells,
                   label + ": wrong number of points or cells") &&
          ok;
        ok = CheckField(*ir, *ds, "f", static_cast<int>(step), label) && ok;
      }
      catch (const std::exception& e)
      {
        ok = Check(false, label + ": " + e.what());
      }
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

  bool ok = true;
  for (const std::string engine : { "BP5", "BP4" })
  {
    ok = TestEngine(engine) && ok;
    ok = TestDimensions(engine) && ok;
    ok = TestUniformValues(engine) && ok;
    ok = TestPredefined(engine) && ok;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "Random-access step tests passed." : "Random-access step tests FAILED.")
            << std::endl;
  return ok ? 0 : 1;
}
