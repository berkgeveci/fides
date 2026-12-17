//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Multi-dataset (datasets[]) schema read through the IR: an ADIOS2 file
// holding two variable groups is read with a JSON string schema that
// declares two named datasets plus an assembly. The IR must carry one
// named item per dataset in schema order, the per-item field values, and
// the schema's assembly tree verbatim.

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"
#include "TestUtilities.h"

#include <adios2.h>
#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using fides_test::Check;
using fides_test::RemoveBP;

namespace
{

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

// Find a child of an assembly node's children[] list by name; nullptr if absent.
const conduit::Node* FindChild(const conduit::Node& node, const std::string& name)
{
  if (!node.has_child("children"))
  {
    return nullptr;
  }
  const conduit::Node& children = node["children"];
  for (conduit::index_t i = 0; i < children.number_of_children(); ++i)
  {
    if (children[i].has_child("name") && children[i]["name"].as_string() == name)
    {
      return &children[i];
    }
  }
  return nullptr;
}

bool LeafReferences(const conduit::Node* leaf, const std::string& dataset)
{
  if (!leaf || !leaf->has_child("datasets"))
  {
    return false;
  }
  const conduit::Node& ds = (*leaf)["datasets"];
  for (conduit::index_t i = 0; i < ds.number_of_children(); ++i)
  {
    if (ds[i].as_string() == dataset)
    {
      return true;
    }
  }
  return false;
}

bool CheckAssembly(const conduit::Node& tree, const std::string& label)
{
  bool ok = Check(tree.has_child("name") && tree["name"].as_string() == "root",
                  label + ": assembly root named 'root'");
  const conduit::Node* byRole = FindChild(tree, "by_role");
  ok &= Check(byRole != nullptr, label + ": assembly has 'by_role'");
  if (!byRole)
  {
    return false;
  }
  ok &= Check(LeafReferences(FindChild(*byRole, "carrier"), "fluid"),
              label + ": by_role/carrier -> fluid");
  ok &= Check(LeafReferences(FindChild(*byRole, "tracer"), "vapor"),
              label + ": by_role/tracer -> vapor");
  return ok;
}

bool Run()
{
  bool ok = true;
  const std::string fileName = "pdc-roundtrip.bp";
  RemoveBP(fileName);
  WriteFixture(fileName);

  fides::io::DataSetReader reader(kSchema, fides::io::DataSetReader::DataModelInput::JSONString);

  // The datasets[] schema is multi-dataset, so GetDataSetNames is non-empty
  // and in declaration order.
  auto names = reader.GetDataSetNames();
  ok &= Check(names.size() == 2 && names[0] == "fluid" && names[1] == "vapor",
              "dataset names are [fluid, vapor]");

  // The schema assembly is available before any data is read.
  ok &= CheckAssembly(reader.GetSchemaAssembly(), "schema");

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto ir = reader.ReadDataSet(paths, selections);

  const conduit::Node& root = ir->GetOutputNode();
  ok &=
    Check(root.has_child("items") && root["items"].number_of_children() == 2, "IR has two items");
  if (!ok)
  {
    RemoveBP(fileName);
    return false;
  }

  // Each item is a one-partition uniform grid; density[0] distinguishes
  // fluid (0) from vapor (100).
  const char* expectedNames[2] = { "fluid", "vapor" };
  const double expectedFirst[2] = { 0.0, 100.0 };
  for (int i = 0; i < 2; ++i)
  {
    const conduit::Node& item = root["items"][i];
    const std::string label = std::string("item ") + expectedNames[i];
    ok &= Check(item.has_child("name") && item["name"].as_string() == expectedNames[i],
                label + ": name in schema order");
    ok &= Check(item.has_child("partitions") && item["partitions"].number_of_children() == 1,
                label + ": one partition");
    if (!item.has_child("partitions") || item["partitions"].number_of_children() != 1)
    {
      continue;
    }
    const conduit::Node& p = item["partitions"][0];
    ok &= Check(irtest::GeometryKind(p) == "uniform", label + ": uniform coords");
    int64_t dims[3];
    fides::ReadInt64Triple(p["geometry/values/dims"], dims);
    ok &= Check(dims[0] == 3 && dims[1] == 3 && dims[2] == 3, label + ": dims 3x3x3");
    ok &= Check(irtest::CellsKind(p) == "structured", label + ": structured cells");
    ok &= Check(p.has_child("fields") && p["fields"].number_of_children() == 1 &&
                  p["fields"][0]["name"].as_string() == "density" &&
                  irtest::AssociationOf(p["fields"][0]) == "points",
                label + ": single 'density' point field");
    if (!p.has_child("fields") || p["fields"].number_of_children() != 1)
    {
      continue;
    }
    fides::Buffer dens = fides::BufferFromNode(*ir, p["fields"][0], "values");
    ok &= Check(dens.IsValid() && dens.NumValues == 27 && dens.Type == fides::DataType::Float64,
                label + ": density is 27 float64 values");
    if (dens.IsValid() && dens.NumValues == 27 && dens.Type == fides::DataType::Float64)
    {
      ok &= Check(std::abs(dens.GetValue<double>(0) - expectedFirst[i]) < 1e-9,
                  label + ": density[0] expected " + std::to_string(expectedFirst[i]));
      ok &= Check(std::abs(dens.GetValue<double>(26) - (expectedFirst[i] + 26.0)) < 1e-9,
                  label + ": density[26]");
    }
  }

  // The IR carries the schema's assembly tree verbatim.
  ok &= Check(root.has_child("assembly"), "IR has /assembly/");
  if (root.has_child("assembly"))
  {
    ok &= CheckAssembly(root["assembly"], "IR");
  }

  RemoveBP(fileName);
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

  int rc = 0;
  try
  {
    rc = Run() ? 0 : 1;
  }
  catch (const std::exception& e)
  {
    std::cerr << "Exception: " << e.what() << std::endl;
    rc = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
