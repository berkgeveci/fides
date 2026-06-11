//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// End-to-end multi-dataset (PDC) read: write a 2-dataset BP via ADIOS2
// (each dataset's variables under its name as a group prefix), read it
// through a datasets[] schema, and verify the resulting
// vtkPartitionedDataSetCollection + vtkDataAssembly (auto "names" subtree
// and the schema-declared "by_role" subtree).

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>

#include <adios2.h>

#include <vtkDataArray.h>
#include <vtkDataAssembly.h>
#include <vtkDataSet.h>
#include <vtkImageData.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{
int retVal = 0;

// NOLINTBEGIN(bugprone-macro-parentheses)
#define CHECK(cond, msg)                                            \
  do                                                                \
  {                                                                 \
    if (!(cond))                                                    \
    {                                                               \
      std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
      retVal = 1;                                                   \
    }                                                               \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

const char* kSchema = R"({
  "pdc": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "data_set": {
          "coordinate_system": { "array": { "array_type": "uniform_point_coordinates",
            "dimensions": { "source": "variable_dimensions", "data_source": "source", "variable": "density" },
            "origin":  { "source": "array", "values": [0.0, 0.0, 0.0] },
            "spacing": { "source": "array", "values": [0.1, 0.1, 0.1] } } },
          "cell_set": { "cell_set_type": "structured",
            "dimensions": { "source": "variable_dimensions", "data_source": "source", "variable": "density" } },
          "fields": [ { "name": "density", "association": "points",
            "array": { "array_type": "basic", "data_source": "source", "variable": "density" } } ] } },
      { "name": "vapor", "data_set": {
          "coordinate_system": { "array": { "array_type": "uniform_point_coordinates",
            "dimensions": { "source": "variable_dimensions", "data_source": "source", "variable": "density" },
            "origin":  { "source": "array", "values": [0.0, 0.0, 0.0] },
            "spacing": { "source": "array", "values": [0.1, 0.1, 0.1] } } },
          "cell_set": { "cell_set_type": "structured",
            "dimensions": { "source": "variable_dimensions", "data_source": "source", "variable": "density" } },
          "fields": [ { "name": "density", "association": "points",
            "array": { "array_type": "basic", "data_source": "source", "variable": "density" } } ] } }
    ],
    "assembly": { "name": "root", "children": [
      { "name": "by_role", "children": [
        { "name": "carrier", "datasets": ["fluid"] },
        { "name": "tracer",  "datasets": ["vapor"] } ] } ] }
  }
})";

// Write fluid/density and vapor/density as 3x3x3 global arrays. The
// dataset name is the ADIOS variable group prefix; the schema's bare
// "density" reference resolves to "<name>/density" at read time.
void WriteFixture(const std::string& fileName)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif
  auto io = adios.DeclareIO("pdc-write");
  io.SetEngine("BPFile");
  auto fluid = io.DefineVariable<double>("fluid/density", { 3, 3, 3 }, { 0, 0, 0 }, { 3, 3, 3 });
  auto vapor = io.DefineVariable<double>("vapor/density", { 3, 3, 3 }, { 0, 0, 0 }, { 3, 3, 3 });

  std::vector<double> fluidData(27), vaporData(27);
  for (int i = 0; i < 27; ++i)
  {
    fluidData[i] = static_cast<double>(i);
    vaporData[i] = static_cast<double>(i) + 100.0;
  }
  auto writer = io.Open(fileName, adios2::Mode::Write);
  writer.BeginStep();
  writer.Put(fluid, fluidData.data());
  writer.Put(vapor, vaporData.data());
  writer.EndStep();
  writer.Close();
}

// Direct children of a node, by name.
bool HasChildNamed(vtkDataAssembly* a, int parent, const std::string& name, int* outChild = nullptr)
{
  const auto children = a->GetChildNodes(parent, /*traverse_subtree=*/false);
  return std::any_of(children.begin(), children.end(), [&](int c) {
    if (name != a->GetNodeName(c))
    {
      return false;
    }
    if (outChild)
    {
      *outChild = c;
    }
    return true;
  });
}
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  const std::string fileName = "pdc-roundtrip.bp";
  WriteFixture(fileName);

  fides::io::DataSetReader reader(kSchema, fides::io::DataSetReader::DataModelInput::JSONString);

  // The datasets[] schema is multi-dataset, so GetDataSetNames is non-empty.
  auto names = reader.GetDataSetNames();
  CHECK(names.size() == 2, "expected 2 dataset names, got " << names.size());

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto pdc = fides::GetAsVTKPDC(*container);

  CHECK(pdc != nullptr, "expected a vtkPartitionedDataSetCollection");
  if (pdc)
  {
    CHECK(pdc->GetNumberOfPartitionedDataSets() == 2,
          "expected 2 partitioned datasets, got " << pdc->GetNumberOfPartitionedDataSets());

    // Each dataset is a one-partition uniform grid; check the density
    // field's first value distinguishes fluid (0) from vapor (100).
    const double expectedFirst[2] = { 0.0, 100.0 };
    for (unsigned int i = 0; i < pdc->GetNumberOfPartitionedDataSets() && i < 2; ++i)
    {
      auto* pds = pdc->GetPartitionedDataSet(i);
      CHECK(pds && pds->GetNumberOfPartitions() == 1, "dataset " << i << ": expected 1 partition");
      if (pds && pds->GetNumberOfPartitions() == 1)
      {
        auto* img = vtkImageData::SafeDownCast(pds->GetPartition(0));
        CHECK(img != nullptr, "dataset " << i << " partition is not vtkImageData");
        if (img)
        {
          auto* dens = img->GetPointData()->GetArray("density");
          CHECK(dens != nullptr, "dataset " << i << " missing density");
          if (dens)
          {
            CHECK(std::abs(dens->GetComponent(0, 0) - expectedFirst[i]) < 1e-9,
                  "dataset " << i << " density[0] expected " << expectedFirst[i] << ", got "
                             << dens->GetComponent(0, 0));
          }
        }
      }
    }

    // Assembly: root has an auto "names" subtree (2 leaves) plus the
    // schema-declared "by_role" subtree.
    auto* asm_ = pdc->GetDataAssembly();
    CHECK(asm_ != nullptr, "expected a vtkDataAssembly");
    if (asm_)
    {
      int root = vtkDataAssembly::GetRootNode();
      int namesNode = -1;
      CHECK(HasChildNamed(asm_, root, fides::kAutoNamesAssemblySubtree, &namesNode),
            "assembly missing auto-names subtree");
      if (namesNode >= 0)
      {
        CHECK(asm_->GetChildNodes(namesNode, false).size() == 2, "'names' should have 2 leaves");
        CHECK(HasChildNamed(asm_, namesNode, "fluid"), "'names' missing 'fluid'");
        CHECK(HasChildNamed(asm_, namesNode, "vapor"), "'names' missing 'vapor'");
      }
      CHECK(HasChildNamed(asm_, root, "by_role"), "assembly missing schema 'by_role' subtree");
    }
  }

  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
