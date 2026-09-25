//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Multi-dataset write round-trip through the IR: build a two-item
// collection (uniform grids) plus an assembly, write it with
// fides::io::DataSetWriter, read it back with DataSetReader and check the
// items, field values and assembly survive. Also checks that two items
// sharing a name are rejected by the writer.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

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
using fides_test::WrapVec;

namespace
{

void AddUniformItem(fides::OutputBuilder& b, const std::string& name, double base)
{
  conduit::Node& item = b.AddItem();
  item["name"] = name;
  conduit::Node& part = b.AddPartition(item);
  const int64_t dims[3] = { 3, 3, 3 };
  const double origin[3] = { 0.0, 0.0, 0.0 };
  const double spacing[3] = { 0.1, 0.1, 0.1 };
  part["coordinate_system/type"] = "uniform";
  part["coordinate_system/dims"].set(dims, 3);
  part["coordinate_system/origin"].set(origin, 3);
  part["coordinate_system/spacing"].set(spacing, 3);
  part["cell_set/type"] = "structured";
  part["cell_set/dims"].set(dims, 3);

  std::vector<double> density(27);
  for (int i = 0; i < 27; ++i)
  {
    density[i] = base + i;
  }
  conduit::Node& field = part["fields"].append();
  field["name"] = "density";
  field["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
  b.BindBuffer(field, "values", WrapVec(std::move(density)));
}

void SetTwoLevelAssembly(fides::OutputBuilder& b)
{
  conduit::Node tree;
  tree["name"] = "root";
  conduit::Node& byRole = tree["children"].append();
  byRole["name"] = "by_role";
  conduit::Node& carrier = byRole["children"].append();
  carrier["name"] = "carrier";
  carrier["datasets"].append() = "fluid";
  conduit::Node& tracer = byRole["children"].append();
  tracer["name"] = "tracer";
  tracer["datasets"].append() = "vapor";
  b.SetAssembly(tree);
}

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

bool TestRoundTrip()
{
  bool ok = true;
  const std::string fileName = "pdc-write-roundtrip.bp";
  RemoveBP(fileName);

  fides::OutputBuilder b;
  AddUniformItem(b, "fluid", 0.0);
  AddUniformItem(b, "vapor", 100.0);
  SetTwoLevelAssembly(b);

  {
    fides::io::DataSetWriter writer(fileName, "BPFile");
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }

  // The datasets[] schema is embedded in the file, so use BPFile mode.
  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);
  auto names = reader.GetDataSetNames();
  ok &= Check(names.size() == 2 && names[0] == "fluid" && names[1] == "vapor",
              "dataset names round-trip in order");
  ok &= CheckAssembly(reader.GetSchemaAssembly(), "schema");

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto back = reader.ReadDataSet(paths, selections);
  const conduit::Node& root = back->GetOutputNode();
  ok &= Check(root.has_child("items") && root["items"].number_of_children() == 2,
              "two items read back");
  if (!root.has_child("items") || root["items"].number_of_children() != 2)
  {
    RemoveBP(fileName);
    return false;
  }

  const char* expectedNames[2] = { "fluid", "vapor" };
  const double expectedBase[2] = { 0.0, 100.0 };
  for (int i = 0; i < 2; ++i)
  {
    const conduit::Node& item = root["items"][i];
    const std::string label = std::string("item ") + expectedNames[i];
    ok &= Check(item["name"].as_string() == expectedNames[i], label + ": name");
    ok &= Check(item.has_child("partitions") && item["partitions"].number_of_children() == 1,
                label + ": one partition");
    if (!item.has_child("partitions") || item["partitions"].number_of_children() != 1)
    {
      continue;
    }
    const conduit::Node& p = item["partitions"][0];
    ok &= Check(p["coordinate_system/type"].as_string() == "uniform", label + ": uniform coords");
    const int64_t* dims = p["coordinate_system/dims"].as_int64_ptr();
    ok &= Check(dims[0] == 3 && dims[1] == 3 && dims[2] == 3, label + ": dims 3x3x3");
    const double* spacing = p["coordinate_system/spacing"].as_float64_ptr();
    ok &= Check(std::abs(spacing[0] - 0.1) < 1e-12 && std::abs(spacing[2] - 0.1) < 1e-12,
                label + ": spacing 0.1");
    ok &= Check(p["cell_set/type"].as_string() == "structured", label + ": structured cells");
    ok &= Check(p.has_child("fields") && p["fields"].number_of_children() == 1 &&
                  p["fields"][0]["name"].as_string() == "density",
                label + ": density field");
    if (!p.has_child("fields") || p["fields"].number_of_children() != 1)
    {
      continue;
    }
    fides::Buffer dens = fides::BufferFromNode(*back, p["fields"][0], "values");
    ok &= Check(dens.IsValid() && dens.NumValues == 27 && dens.Type == fides::DataType::Float64,
                label + ": density is 27 float64 values");
    if (dens.IsValid() && dens.NumValues == 27 && dens.Type == fides::DataType::Float64)
    {
      ok &=
        Check(std::abs(dens.GetValue<double>(0) - expectedBase[i]) < 1e-9, label + ": density[0]");
      ok &= Check(std::abs(dens.GetValue<double>(26) - (expectedBase[i] + 26.0)) < 1e-9,
                  label + ": density[26]");
    }
  }

  ok &= Check(root.has_child("assembly"), "IR has /assembly/");
  if (root.has_child("assembly"))
  {
    ok &= CheckAssembly(root["assembly"], "IR");
  }

  RemoveBP(fileName);
  return ok;
}

// Two items with the same name share an ADIOS variable group prefix and
// would silently overwrite each other; the writer must throw.
bool TestDuplicateNamesRejected()
{
  const std::string dupFile = "pdc-write-roundtrip-dup.bp";
  RemoveBP(dupFile);
  fides::OutputBuilder b;
  AddUniformItem(b, "fluid", 0.0);
  AddUniformItem(b, "fluid", 50.0);

  fides::io::DataSetWriter writer(dupFile, "BPFile");
  writer.BeginStep();
  bool threw = false;
  try
  {
    writer.Write(b);
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  bool ok = Check(threw, "Write should reject duplicate item names");
  writer.EndStep();
  writer.Close();
  RemoveBP(dupFile);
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
    bool ok = true;
    ok &= TestRoundTrip();
    ok &= TestDuplicateNamesRejected();
    rc = ok ? 0 : 1;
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
