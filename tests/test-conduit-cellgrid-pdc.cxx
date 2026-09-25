//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Tests the per-entry "cell_types" filter for cell_grid schemas. Builds one
// in-memory Conduit node holding two cell types (a hex and a tet), then reads
// it as a multiple datasets schema whose two items are each filtered to a
// contain a single cell type. The expected output of ReadDataSet() is a
// collection IR with one single-type cell_grid item per entry.

#include <fides/FidesOptions.h>

#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

bool Check(bool ok, const std::string& msg)
{
  if (!ok)
  {
    std::cerr << "FAILED: " << msg << "\n";
  }
  return ok;
}

void AddCellType(conduit::Node& node,
                 const std::string& type,
                 const std::string& shape,
                 int nCorners,
                 const std::vector<double>& pts)
{
  node["cell_types"].append().set(type);
  node[type + "/shape"] = shape;

  node["shape/" + type + "/function_space"] = std::string("HGRAD");
  node["shape/" + type + "/basis"] = std::string("C");
  node["shape/" + type + "/order"] = static_cast<std::int32_t>(1);
  node["shape/" + type + "/dof_sharing"] = std::string("coordinates");
  node["shape/" + type + "/values"] = "coordinates/" + type;
  node["shape/" + type + "/connectivity"] = type + "/conn";

  node["scalar0/" + type + "/function_space"] = std::string("HGRAD");
  node["scalar0/" + type + "/basis"] = std::string("C");
  node["scalar0/" + type + "/order"] = static_cast<std::int32_t>(1);
  node["scalar0/" + type + "/dof_sharing"] = std::string("");
  node["scalar0/" + type + "/values"] = "scalar0/" + type;
  node["scalar0/" + type + "/connectivity"] = type + "/conn";

  node["variables/coordinates/" + type + "/data"].set(pts);
  node["variables/coordinates/" + type + "/shape"].set(std::vector<std::int64_t>{ nCorners, 3 });
  node["variables/coordinates/" + type + "/dtype"] = std::string("double");

  std::vector<std::int64_t> conn(nCorners);
  for (int i = 0; i < nCorners; ++i)
  {
    conn[i] = i;
  }
  node["variables/" + type + "/conn/data"].set(conn);
  node["variables/" + type + "/conn/shape"].set(std::vector<std::int64_t>{ 1, nCorners });
  node["variables/" + type + "/conn/dtype"] = std::string("int64");

  std::vector<double> scalar0(nCorners);
  for (int i = 0; i < nCorners; ++i)
  {
    scalar0[i] = 1.0 + i;
  }
  node["variables/scalar0/" + type + "/data"].set(scalar0);
  node["variables/scalar0/" + type + "/shape"].set(std::vector<std::int64_t>{ nCorners });
  node["variables/scalar0/" + type + "/dtype"] = std::string("double");
}

bool TestPerTypePDC(const std::string& schemaPath)
{
  conduit::Node node;

  // Set attributes needed by both cells, regardless of type
  node["shape/space"] = std::string("\xE2\x84\x9D\xC2\xB3");
  node["shape/components"] = static_cast<std::int32_t>(3);
  node["shape/is_shape"] = static_cast<std::int32_t>(1);

  node["scalar0/space"] = std::string("\xE2\x84\x9D");
  node["scalar0/components"] = static_cast<std::int32_t>(1);

  // Create the 8 corners of a hexahedron and add the cell
  std::vector<double> hexPts{
    0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1
  };
  AddCellType(node, "vtkDGHex", "hexahedron", 8, hexPts);

  // Create the 4 corners of a tetrahedron and add the cell
  std::vector<double> tetPts{ 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  AddCellType(node, "vtkDGTet", "tetrahedron", 4, tetPts);

  std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);

  fides::io::DataSetReader reader(schemaPath);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };
  fides::metadata::MetaData selections;

  auto ir = reader.ReadDataSet(paths, selections);
  fides::io::ExternalDataRegistry::Instance().Unregister(token);

  const conduit::Node& root = ir->GetOutputNode();
  bool ok = Check(root.has_child("items"), "expected a collection with items");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& items = root["items"];
  ok = ok &&
    Check(items.number_of_children() == 2,
          "expected 2 items (one per datasets[] entry), got " +
            std::to_string(items.number_of_children()));

  // Each item must be a single-type cell grid whose cell type matches the
  // datasets[] entry's cell_types filter.
  const std::map<std::string, std::string> expectedType{ { "hex", "vtkDGHex" },
                                                         { "tet", "vtkDGTet" } };
  std::map<std::string, int> itemsPerType;
  for (conduit::index_t i = 0; i < items.number_of_children(); ++i)
  {
    const conduit::Node& item = items[i];
    ok = ok && Check(item.has_child("name"), "item carries a name");
    const std::string name = item.has_child("name") ? item["name"].as_string() : "";
    ok = ok &&
      Check(item.has_child("partitions") && item["partitions"].number_of_children() >= 1,
            "item '" + name + "' has no partition");
    if (!item.has_child("partitions") || item["partitions"].number_of_children() < 1)
    {
      continue;
    }
    const conduit::Node& part = item["partitions"][0];
    ok = ok && Check(part.has_child("cell_grid"), "partition of '" + name + "' is not a cell_grid");
    if (!part.has_child("cell_grid"))
    {
      continue;
    }
    const conduit::Node& cg = part["cell_grid"];
    ok = ok &&
      Check(cg.has_child("cell_types") && cg["cell_types"].number_of_children() == 1,
            "item '" + name + "' is not single-type (the cell_types filter did not restrict it)");
    if (!cg.has_child("cell_types"))
    {
      continue;
    }
    for (conduit::index_t t = 0; t < cg["cell_types"].number_of_children(); ++t)
    {
      const std::string ct = cg["cell_types"][t]["cell_type_name"].as_string();
      itemsPerType[ct]++;
      auto it = expectedType.find(name);
      ok = ok &&
        Check(it != expectedType.end() && it->second == ct,
              "item '" + name + "' carries cell type " + ct);
    }
    // The attributes must only describe the item's own cell type.
    if (cg.has_child("attributes"))
    {
      const conduit::Node& attrs = cg["attributes"];
      for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
      {
        const conduit::Node& pct = attrs[j]["per_cell_type"];
        ok = ok &&
          Check(pct.number_of_children() == 1 &&
                  pct[0]["cell_type_name"].as_string() ==
                    cg["cell_types"][0]["cell_type_name"].as_string(),
                "attribute '" + attrs[j]["name"].as_string() + "' of item '" + name +
                  "' is restricted to the item's cell type");
      }
    }
  }
  ok = ok &&
    Check(itemsPerType.size() == 2 && itemsPerType["vtkDGHex"] == 1 &&
            itemsPerType["vtkDGTet"] == 1,
          "expected exactly one hex item and one tet item");

  if (ok)
  {
    std::cout << "TestPerTypePDC passed (2 single-type items: hex, tet)\n";
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-conduit-cellgrid-pdc.json\n";
    return 1;
  }

  bool ok = TestPerTypePDC(argv[1]);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
