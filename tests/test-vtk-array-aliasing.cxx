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

#include <vtkDataArray.h>
#include <vtkDataSet.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>

#include <adios2.h>

#include <cassert>
#include <cmath>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

namespace
{

struct ScopedFileCleanup
{
  std::string Path;
  ~ScopedFileCleanup() { std::remove(Path.c_str()); }
};

void GenerateTestData(const std::string& filename)
{
  adios2::ADIOS adios;
  adios2::IO io = adios.DeclareIO("WriterIO");

  // Define dimensions (e.g., a 10x10x10 structured grid)
  const size_t nx = 10, ny = 10, nz = 10;
  const size_t numPoints = nx * ny * nz;

  // Set up the dummy data arrays
  std::vector<double> origin = { 0.0, 0.0, 0.0 };
  std::vector<double> spacing = { 1.0, 1.0, 1.0 };
  std::vector<size_t> dims = { nx, ny, nz };
  double time = 0.0;

  // Create heavy data array and populate with known values
  std::vector<double> physical_data(numPoints);
  std::iota(physical_data.begin(), physical_data.end(), 0.0);

  // Define variables
  io.DefineVariable<double>("origin", { 3 }, { 0 }, { 3 });
  io.DefineVariable<double>("spacing", { 3 }, { 0 }, { 3 });
  io.DefineVariable<size_t>("dims", { 3 }, { 0 }, { 3 });
  io.DefineVariable<double>("time");
  io.DefineVariable<double>("physical_data", { numPoints }, { 0 }, { numPoints });

  // Write the file
  adios2::Engine writer = io.Open(filename, adios2::Mode::Write);
  writer.BeginStep();
  writer.Put<double>("origin", origin.data());
  writer.Put<double>("spacing", spacing.data());
  writer.Put<size_t>("dims", dims.data());
  writer.Put<double>("time", &time);
  writer.Put<double>("physical_data", physical_data.data());
  writer.EndStep();
  writer.Close();
}

void GenerateJsonSchema(const std::string& filename)
{
  const char* JSON_MODEL = R"({
    "VTK_Cartesian_grid": {
      "data_sources": [ { "name": "source", "type": "adios", "filename_mode": "input" } ],
      "coordinate_system": {
        "array": {
          "array_type": "uniform_point_coordinates",
          "dimensions": { "source": "array_variable", "data_source": "source", "variable": "dims" },
          "origin": { "source": "array_variable", "data_source": "source", "variable": "origin" },
          "spacing": { "source": "array_variable", "data_source": "source", "variable": "spacing" }
        }
      },
      "cell_set": {
        "cell_set_type": "structured",
        "dimensions": { "source": "array_variable", "data_source": "source", "variable": "dims" }
      },
      "fields": [
        {
          "name": "density",
          "association": "points",
          "array": { "array_type": "basic", "data_source": "source", "variable": "physical_data" }
        },
        {
          "name": "temperature_proxy",
          "association": "points",
          "array": { "array_type": "basic", "data_source": "source", "variable": "physical_data" }
        }
      ]
    }
  })";

  std::ofstream out(filename);
  out << JSON_MODEL;
  out.close();
}

} // end anonymous namespace

int main(int, char*[])
{
  std::string jsonPath("fides_aliasing_test.json");
  ScopedFileCleanup jsonCleanup{ jsonPath };
  GenerateJsonSchema(jsonPath);

  std::string bpPath("generated.bp");
  ScopedFileCleanup bpCleanup{ bpPath }; // comment out to debug bp file
  GenerateTestData(bpPath);

  std::unordered_map<std::string, std::string> paths;
  paths["source"] = bpPath;

  fides::io::DataSetReader reader(jsonPath);
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);

  // Extract the VTK dataset
  auto* vtkPartitions = vtkPartitionedDataSet::SafeDownCast(fides::GetAsVTKPDS(*container));
  auto* vtkDataset = vtkPartitions->GetPartition(0);
  auto* pointData = vtkDataset->GetPointData();

  // arrayA and arrayB are different arrays pointing at the same data buffer
  auto* arrayA = pointData->GetArray("density");
  auto* arrayB = pointData->GetArray("temperature_proxy");
  assert(arrayA != nullptr && arrayB != nullptr);

  // Make sure the arrays really point at the same memory
  assert(arrayA->GetVoidPointer(0) == arrayB->GetVoidPointer(0));

  double* rawPtr = static_cast<double*>(arrayB->GetVoidPointer(0));
  double testReadBefore = rawPtr[0];

  pointData->RemoveArray("density");
  arrayA = nullptr;

  double testReadAfter = rawPtr[0];

  assert(testReadBefore == testReadAfter);

  return EXIT_SUCCESS;
}
