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
// that holds it.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>

#include <vtkDataArray.h>
#include <vtkDataSet.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkSmartPointer.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <adios2.h>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{

constexpr size_t NumSteps = 4;
constexpr size_t NumPoints = 2 * 2 * 3;

bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

double Value(size_t step, size_t i)
{
  return 100.0 * static_cast<double>(step) + static_cast<double>(i);
}

/// Steps 0..3 of a 2x2x3 structured grid: "points" (static) only in step 0,
/// "always" in every step, "once" only in step 0 and "gappy" only in steps 1
/// and 3.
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
    engineHandle.BeginStep();
    engineHandle.Put(always, values.data(), adios2::Mode::Sync);
    if (s == 0)
    {
      engineHandle.Put(points, coords.data(), adios2::Mode::Sync);
      engineHandle.Put(once, values.data(), adios2::Mode::Sync);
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

/// Check that field \c name of \c ds holds step \c step's values, or is
/// absent when \c step is negative.
bool CheckField(vtkDataSet* ds, const std::string& name, int step, const std::string& label)
{
  vtkDataArray* array = ds->GetPointData()->GetArray(name.c_str());
  if (step < 0)
  {
    return Check(array == nullptr, label + ": '" + name + "' should be absent");
  }
  if (!Check(array != nullptr, label + ": '" + name + "' is missing") ||
      !Check(array->GetNumberOfTuples() == static_cast<vtkIdType>(NumPoints),
             label + ": '" + name + "' has the wrong size"))
  {
    return false;
  }
  for (vtkIdType i = 0; i < array->GetNumberOfTuples(); ++i)
  {
    const double want = Value(static_cast<size_t>(step), static_cast<size_t>(i));
    if (std::abs(array->GetComponent(i, 0) - want) > 1e-12)
    {
      return Check(false,
                   label + ": '" + name + "' holds step " +
                     std::to_string(static_cast<long>(array->GetComponent(0, 0) / 100)) +
                     "'s values, expected step " + std::to_string(step) + "'s");
    }
  }
  return true;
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
  for (size_t step : { 3, 1, 2, 0 })
  {
    const std::string label = engine + " step " + std::to_string(step);
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
    auto pds = fides::GetAsVTKPDS(*container);
    if (!Check(pds && pds->GetNumberOfPartitions() == 1, label + ": expected one partition"))
    {
      ok = false;
      continue;
    }
    auto* ds = vtkDataSet::SafeDownCast(pds->GetPartitionAsDataObject(0));
    if (!Check(ds && ds->GetNumberOfPoints() == static_cast<vtkIdType>(NumPoints),
               label + ": wrong number of points"))
    {
      ok = false;
      continue;
    }
    double p[3];
    ds->GetPoint(static_cast<vtkIdType>(NumPoints - 1), p);
    ok = Check(p[0] == 2.0 && p[1] == 1.0 && p[2] == 1.0, label + ": wrong coordinates") && ok;
    const int s = static_cast<int>(step);
    ok = CheckField(ds, "always", s, label) && ok;
    ok = CheckField(ds, "once", step == 0 ? 0 : -1, label) && ok;
    ok = CheckField(ds, "gappy", (step == 1 || step == 3) ? s : -1, label) && ok;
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
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "Random-access step tests passed." : "Random-access step tests FAILED.")
            << std::endl;
  return ok ? 0 : 1;
}
