//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads the committed pdc-collection.bp fixture (a datasets[] schema
// embedded as the fides/schema attribute) through the IR and checks the
// item names, the per-item field values and the schema-declared assembly.

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using fides_test::Check;

namespace
{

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

// Schema declares root -> by_role -> carrier|tracer and root -> by_phase ->
// liquid|gas, with carrier/liquid -> fluid and tracer/gas -> vapor.
bool CheckAssembly(const conduit::Node& tree, const std::string& label)
{
  bool ok = Check(tree.has_child("name") && tree["name"].as_string() == "root",
                  label + ": root named 'root'");
  const conduit::Node* byRole = FindChild(tree, "by_role");
  ok &= Check(byRole != nullptr, label + ": has 'by_role'");
  if (byRole)
  {
    ok &= Check(LeafReferences(FindChild(*byRole, "carrier"), "fluid"),
                label + ": by_role/carrier -> fluid");
    ok &= Check(LeafReferences(FindChild(*byRole, "tracer"), "vapor"),
                label + ": by_role/tracer -> vapor");
  }
  const conduit::Node* byPhase = FindChild(tree, "by_phase");
  ok &= Check(byPhase != nullptr, label + ": has 'by_phase'");
  if (byPhase)
  {
    ok &= Check(FindChild(*byPhase, "liquid") != nullptr, label + ": by_phase/liquid");
    ok &= Check(FindChild(*byPhase, "gas") != nullptr, label + ": by_phase/gas");
  }
  return ok;
}

// The IR field values may come back as float32 or float64; compare as double.
double ValueAt(const fides::Buffer& b, size_t i)
{
  switch (b.Type)
  {
    case fides::DataType::Float32:
      return static_cast<double>(b.GetValue<float>(i));
    case fides::DataType::Float64:
      return b.GetValue<double>(i);
    default:
      return std::nan("");
  }
}

bool Run(const std::string& dataDir)
{
  bool ok = true;
  const std::string fileName = dataDir + "/pdc-collection.bp";

  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);

  // datasets[] schema -> reader exposes per-item names.
  auto names = reader.GetDataSetNames();
  ok &= Check(names.size() == 2, "expected 2 dataset names, got " + std::to_string(names.size()));
  ok &= Check(std::find(names.begin(), names.end(), "fluid") != names.end(), "missing 'fluid'");
  ok &= Check(std::find(names.begin(), names.end(), "vapor") != names.end(), "missing 'vapor'");

  ok &= CheckAssembly(reader.GetSchemaAssembly(), "schema assembly");

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto ir = reader.ReadDataSet(paths, selections);
  const conduit::Node& root = ir->GetOutputNode();
  ok &=
    Check(root.has_child("items") && root["items"].number_of_children() == 2, "expected 2 items");
  if (!root.has_child("items") || root["items"].number_of_children() != 2)
  {
    return false;
  }
  const conduit::Node& items = root["items"];

  // Each item is a single uniform 3x2x2 partition with one point field.
  // The fixture holds: fluid/temperature = 1..12, vapor/density = 100..111.
  struct Expected
  {
    std::string name;
    std::string field;
    double first;
    double last;
  };
  const std::vector<Expected> expected = { { "fluid", "temperature", 1.0, 12.0 },
                                           { "vapor", "density", 100.0, 111.0 } };

  for (const auto& e : expected)
  {
    const conduit::Node* item = nullptr;
    for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
    {
      if (items[i].has_child("name") && items[i]["name"].as_string() == e.name)
      {
        item = &items[i];
        break;
      }
    }
    ok &= Check(item != nullptr, "no item named '" + e.name + "'");
    if (!item)
    {
      continue;
    }
    ok &= Check(item->has_child("partitions") && (*item)["partitions"].number_of_children() == 1,
                e.name + ": expected exactly 1 partition");
    if (!item->has_child("partitions") || (*item)["partitions"].number_of_children() != 1)
    {
      continue;
    }
    const conduit::Node& p = (*item)["partitions"][0];
    ok &= Check(irtest::GeometryKind(p) == "uniform", e.name + ": uniform coords");
    int64_t dims[3];
    fides::ReadInt64Triple(p["geometry/values/dims"], dims);
    ok &= Check(dims[0] == 3 && dims[1] == 2 && dims[2] == 2,
                e.name + ": dims " + std::to_string(dims[0]) + "x" + std::to_string(dims[1]) + "x" +
                  std::to_string(dims[2]) + " != 3x2x2");
    ok &= Check(irtest::CellsKind(p) == "structured", e.name + ": structured cells");

    const conduit::Node* field = nullptr;
    if (p.has_child("fields"))
    {
      const conduit::Node& fields = p["fields"];
      for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
      {
        if (fields[k]["name"].as_string() == e.field)
        {
          field = &fields[k];
          break;
        }
      }
    }
    ok &= Check(field != nullptr, e.name + ": missing field '" + e.field + "'");
    if (!field)
    {
      continue;
    }
    ok &= Check(irtest::AssociationOf(*field) == "points",
                e.name + "/" + e.field + ": point association");
    fides::Buffer buf = fides::BufferFromNode(*ir, *field, "values");
    ok &=
      Check(buf.IsValid() && buf.NumValues == 12 && buf.NumComponents == 1,
            e.name + "/" + e.field + ": " + std::to_string(buf.NumValues) + " tuples, expected 12");
    if (!buf.IsValid() || buf.NumValues != 12)
    {
      continue;
    }
    ok &= Check(std::abs(ValueAt(buf, 0) - e.first) < 1e-4,
                e.name + "/" + e.field + "[0] = " + std::to_string(ValueAt(buf, 0)) +
                  ", expected " + std::to_string(e.first));
    ok &= Check(std::abs(ValueAt(buf, 11) - e.last) < 1e-4,
                e.name + "/" + e.field + "[11] = " + std::to_string(ValueAt(buf, 11)) +
                  ", expected " + std::to_string(e.last));
  }

  ok &= Check(root.has_child("assembly"), "IR carries /assembly/");
  if (root.has_child("assembly"))
  {
    ok &= CheckAssembly(root["assembly"], "IR assembly");
  }
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int rc = 0;
  if (argc < 2)
  {
    std::cerr << "usage: test-pdc-collection-read <data-dir>" << std::endl;
    rc = 1;
  }
  else
  {
    try
    {
      rc = Run(argv[1]) ? 0 : 1;
    }
    catch (const std::exception& e)
    {
      std::cerr << "Exception: " << e.what() << std::endl;
      rc = 1;
    }
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
