//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Two schema fields mapped to the same ADIOS variable must share one
// buffer in the IR (the read is deduplicated, the bytes are bound
// zero-copy), and a Buffer recovered from the IR must keep that memory
// alive after the OutputBuilder is gone.

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <adios2.h>
#include <conduit.hpp>

#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <string>
#include <unordered_map>
#include <vector>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

using fides_test::Check;
using fides_test::RemoveBP;

namespace
{

const size_t kNumPoints = 10 * 10 * 10;

void GenerateTestData(const std::string& filename)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_SELF);
#else
  adios2::ADIOS adios;
#endif
  adios2::IO io = adios.DeclareIO("WriterIO");

  std::vector<double> origin = { 0.0, 0.0, 0.0 };
  std::vector<double> spacing = { 1.0, 1.0, 1.0 };
  std::vector<size_t> dims = { 10, 10, 10 };
  double time = 0.0;
  std::vector<double> physical(kNumPoints);
  std::iota(physical.begin(), physical.end(), 0.0);

  io.DefineVariable<double>("origin", { 3 }, { 0 }, { 3 });
  io.DefineVariable<double>("spacing", { 3 }, { 0 }, { 3 });
  io.DefineVariable<size_t>("dims", { 3 }, { 0 }, { 3 });
  io.DefineVariable<double>("time");
  io.DefineVariable<double>("physical_data", { kNumPoints }, { 0 }, { kNumPoints });

  adios2::Engine writer = io.Open(filename, adios2::Mode::Write);
  writer.BeginStep();
  writer.Put<double>("origin", origin.data());
  writer.Put<double>("spacing", spacing.data());
  writer.Put<size_t>("dims", dims.data());
  writer.Put<double>("time", &time);
  writer.Put<double>("physical_data", physical.data());
  writer.EndStep();
  writer.Close();
}

void GenerateJsonSchema(const std::string& filename)
{
  const char* model = R"({
    "Cartesian_grid": {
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
  out << model;
}

const conduit::Node* FindField(const conduit::Node& part, const std::string& name)
{
  if (!part.has_child("fields"))
  {
    return nullptr;
  }
  for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
  {
    if (part["fields"][k]["name"].as_string() == name)
    {
      return &part["fields"][k];
    }
  }
  return nullptr;
}

bool Run()
{
  bool ok = true;
  const std::string jsonPath = "ir-aliasing.json";
  const std::string bpPath = "ir-aliasing.bp";
  GenerateJsonSchema(jsonPath);
  RemoveBP(bpPath);
  GenerateTestData(bpPath);

  std::unordered_map<std::string, std::string> paths{ { "source", bpPath } };
  fides::Buffer survivor;
  {
    fides::io::DataSetReader reader(jsonPath);
    reader.ReadMetaData(paths);
    auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());

    const conduit::Node& root = ir->GetOutputNode();
    ok &= Check(root["items"][0]["partitions"].number_of_children() == 1, "one partition");
    const conduit::Node& part = root["items"][0]["partitions"][0];
    const conduit::Node* a = FindField(part, "density");
    const conduit::Node* b = FindField(part, "temperature_proxy");
    ok &= Check(a != nullptr && b != nullptr, "both fields present");
    if (!a || !b)
    {
      return false;
    }

    fides::Buffer bufA = fides::BufferFromNode(*ir, *a, "values");
    fides::Buffer bufB = fides::BufferFromNode(*ir, *b, "values");
    ok &= Check(bufA.IsValid() && bufB.IsValid(), "both buffers valid");
    ok &= Check(bufA.NumValues == kNumPoints && bufB.NumValues == kNumPoints, "buffer sizes");
    ok &= Check(bufA.Type == fides::DataType::Float64, "float64 buffers");

    // The two fields alias one read: same raw pointer, same lifetime handle.
    ok &= Check(bufA.Data.get() == bufB.Data.get(), "fields share one buffer (zero-copy dedup)");
    ok &= Check(bufA.Data == bufB.Data, "fields share one lifetime handle");
    ok &= Check((*a)["values"].data_ptr() == (*b)["values"].data_ptr(),
                "IR nodes point at the same external memory");

    const double* p = bufB.GetPointer<double>();
    bool values = true;
    for (size_t i = 0; i < kNumPoints; ++i)
    {
      values = values && p[i] == static_cast<double>(i);
    }
    ok &= Check(values, "values read back through the shared buffer");

    survivor = bufB;
    // Dropping one alias must not affect the other.
    bufA = fides::Buffer();
    ok &=
      Check(survivor.GetPointer<double>()[kNumPoints - 1] == static_cast<double>(kNumPoints - 1),
            "buffer still readable after dropping the first alias");
  }

  // The reader and the IR are gone; the held Buffer keeps the memory alive.
  ok &= Check(survivor.IsValid(), "buffer valid after the IR is destroyed");
  const double* p = survivor.GetPointer<double>();
  bool values = true;
  for (size_t i = 0; i < kNumPoints; i += 97)
  {
    values = values && p[i] == static_cast<double>(i);
  }
  ok &= Check(values, "values intact after the IR is destroyed");

  RemoveBP(bpPath);
  std::remove(jsonPath.c_str());
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif
  bool ok = true;
  try
  {
    ok = Run();
  }
  catch (const std::exception& e)
  {
    std::cerr << "Unexpected exception: " << e.what() << std::endl;
    ok = false;
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  std::cout << (ok ? "test-ir-aliasing passed" : "test-ir-aliasing FAILED") << std::endl;
  return ok ? 0 : 1;
}
