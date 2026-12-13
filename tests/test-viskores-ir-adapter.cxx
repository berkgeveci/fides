//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Materializes the standard fixtures with the public Viskores adapter
// (ReadDataSet + fides::ToViskores / ToViskoresCollection) and checks the
// item / partition structure, and takes a named collection through
// FromViskoresCollection and back.
//
// Usage: test-viskores-ir-adapter <fides/tests source dir>

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include "TestUtilities.h"

#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/DataSetBuilderUniform.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

using fides_test::Check;

namespace
{

/// Number of items in the IR and whether they are named (a collection).
conduit::index_t NumberOfItems(const fides::OutputBuilder& ir)
{
  const conduit::Node& root = ir.GetOutputNode();
  return root.has_child("items") ? root["items"].number_of_children() : 0;
}

bool HasNamedItems(const fides::OutputBuilder& ir)
{
  return NumberOfItems(ir) > 0 && ir.GetOutputNode()["items"][0].has_child("name");
}

bool TestStructured(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/structured.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  ok &= Check(NumberOfItems(*ir) == 1 && !HasNamedItems(*ir), "structured: single unnamed item");
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() == 2, "structured: two partitions");
  if (pds.GetNumberOfPartitions() < 1)
  {
    return false;
  }
  const auto& ds = pds.GetPartition(0);
  ok &= Check(ds.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
              "structured: CellSetStructured<3>");
  if (ds.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
  {
    auto cs = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
    auto dims = cs.GetPointDimensions();
    ok &= Check(dims[0] == 6 && dims[1] == 6 && dims[2] == 9, "structured: dims 6 6 9");
  }
  ok &= Check(ds.HasPointField("density"), "structured: density point field");
  ok &= Check(ds.GetNumberOfPoints() == 6 * 6 * 9, "structured: point count");

  // A single item is also a collection of one.
  auto coll = fides::ToViskoresCollection(*ir);
  ok &= Check(coll.size() == 1 && coll[0].GetNumberOfPartitions() == 2,
              "structured: ToViskoresCollection gives the one item");
  return ok;
}

bool TestUniform(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/cartesian.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() >= 1, "uniform: partitions");
  for (viskores::Id i = 0; i < pds.GetNumberOfPartitions(); ++i)
  {
    const auto& ds = pds.GetPartition(i);
    ok &= Check(ds.GetCoordinateSystem()
                  .GetData()
                  .IsType<viskores::cont::ArrayHandleUniformPointCoordinates>(),
                "uniform: ArrayHandleUniformPointCoordinates");
    ok &= Check(ds.HasPointField("density"), "uniform: density point field");
    // The block start is folded into the local origin.
    const conduit::Node& part = ir->GetOutputNode()["items"][0]["partitions"][i];
    if (part.has_path("cell_set/start"))
    {
      const conduit::int64* start = part["cell_set/start"].as_int64_ptr();
      const double* spacing = part["coordinate_system/spacing"].as_float64_ptr();
      auto coords = ds.GetCoordinateSystem()
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
      auto origin = coords.ReadPortal().GetOrigin();
      ok &= Check(std::abs(origin[0] - static_cast<double>(start[0]) * spacing[0]) < 1e-6,
                  "uniform: start folded into local origin");
    }
  }
  return ok;
}

bool TestSingleType(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/vtk-uns-grid-2.json");
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = src + "/data/tris-blocks.bp";
  reader.ReadMetaData(paths);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  auto pds = fides::ToViskores(*ir);
  ok &= Check(pds.GetNumberOfPartitions() >= 1, "single_type: partitions");
  if (pds.GetNumberOfPartitions() < 1)
  {
    return false;
  }
  const auto& ds = pds.GetPartition(0);
  ok &= Check(ds.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>(),
              "single_type: CellSetSingleType");
  ok &= Check(ds.GetNumberOfCells() > 0, "single_type: has cells");
  ok &= Check(ds.HasPointField("dpot") && ds.HasPointField("dpot2"), "single_type: fields");
  return ok;
}

bool TestCollection(const std::string& src)
{
  bool ok = true;
  const std::string file = src + "/data/pdc-collection.bp";
  fides::io::DataSetReader reader(file, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", file } };
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  ok &= Check(NumberOfItems(*ir) == 2 && HasNamedItems(*ir), "collection: two named items");
  auto coll = fides::ToViskoresCollection(*ir);
  ok &= Check(coll.size() == 2, "collection: two PartitionedDataSets");
  for (const auto& pds : coll)
  {
    ok &= Check(pds.GetNumberOfPartitions() >= 1, "collection: item has partitions");
  }
  // ToViskores is the first item.
  if (coll.size() == 2)
  {
    ok &= Check(fides::ToViskores(*ir).GetNumberOfPartitions() == coll[0].GetNumberOfPartitions(),
                "collection: ToViskores gives the first item");
  }
  return ok;
}

// Named Viskores data sets -> collection IR -> Viskores again.
bool TestCollectionFromViskores()
{
  bool ok = true;
  auto makeItem = [](viskores::Id nx, viskores::FloatDefault value) {
    auto ds = viskores::cont::DataSetBuilderUniform::Create(
      viskores::Id3(nx, 2, 2), viskores::Vec3f(0.0f), viskores::Vec3f(1.0f));
    std::vector<viskores::FloatDefault> values(static_cast<size_t>(ds.GetNumberOfPoints()), value);
    ds.AddPointField("rho", values);
    viskores::cont::PartitionedDataSet pds;
    pds.AppendPartition(ds);
    return pds;
  };
  const std::vector<std::string> names = { "inner", "outer" };
  const std::vector<viskores::cont::PartitionedDataSet> datasets = { makeItem(2, 1.0f),
                                                                     makeItem(3, 2.0f) };

  fides::OutputBuilder builder;
  fides::FromViskoresCollection(names, datasets, builder);
  const conduit::Node& items = builder.GetOutputNode()["items"];
  ok &= Check(items.number_of_children() == 2, "from-collection: two items");
  if (items.number_of_children() != 2)
  {
    return false;
  }
  ok &= Check(items[0]["name"].as_string() == "inner" && items[1]["name"].as_string() == "outer",
              "from-collection: item names in order");

  auto coll = fides::ToViskoresCollection(builder);
  ok &= Check(coll.size() == 2, "from-collection: two PartitionedDataSets back");
  if (coll.size() == 2)
  {
    ok &= Check(coll[0].GetPartition(0).GetNumberOfPoints() == 8 &&
                  coll[1].GetPartition(0).GetNumberOfPoints() == 12,
                "from-collection: each item keeps its own mesh");
    ok &= Check(coll[0].GetPartition(0).HasPointField("rho") &&
                  coll[1].GetPartition(0).HasPointField("rho"),
                "from-collection: fields kept");
  }

  bool threw = false;
  try
  {
    fides::OutputBuilder other;
    fides::FromViskoresCollection({ "only-one-name" }, datasets, other);
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  ok &= Check(threw, "from-collection: names and data sets must pair up");
  return ok;
}

// A custom type the importer does not know is refused with an error naming
// it, whether it is that of the coordinate system, of the cell set or of a
// field's custom block (docs/dev/ir.md, "Custom types and partitioning").
bool TestUnknownCustomTypes()
{
  bool ok = true;
  const std::vector<double> xyz = { 0, 0, 0, 1, 0, 0, 0, 1, 0 };
  const std::vector<int64_t> conn = { 0, 1, 2 };
  const std::vector<double> values = { 1, 2, 3 };
  auto build =
    [&](const std::string& coordType, const std::string& cellType, const std::string& fieldType) {
      auto ir = std::make_shared<fides::OutputBuilder>();
      conduit::Node& part = ir->AddPartition(ir->AddItem());
      part["coordinate_system/type"] = coordType;
      ir->BindBuffer(part["coordinate_system"], "values", fides_test::WrapVec<double>(xyz, 3));
      part["cell_set/type"] = cellType;
      part["cell_set/shape"] = "triangle";
      part["cell_set/verts_per_cell"] = static_cast<conduit::int32>(3);
      ir->BindBuffer(part["cell_set"], "connectivity", fides_test::WrapVec<int64_t>(conn));
      conduit::Node& field = part["fields"].append();
      field["name"] = "f";
      field["association"] = "points";
      ir->BindBuffer(field, "values", fides_test::WrapVec<double>(values));
      if (!fieldType.empty())
      {
        field["custom/type"] = fieldType;
      }
      return ir;
    };
  auto errorOf = [](const fides::OutputBuilder& ir) {
    try
    {
      fides::ToViskores(ir);
    }
    catch (const std::exception& e)
    {
      return std::string(e.what());
    }
    return std::string();
  };

  auto known = build("array", "single_type", "");
  ok &= Check(errorOf(*known).empty(), "custom types: the plain partition materializes");
  const std::string coords = errorOf(*build("acme/thing", "single_type", ""));
  ok &= Check(coords.find("acme/thing") != std::string::npos &&
                coords.find("coordinate_system") != std::string::npos,
              "custom types: an unknown coordinate system type is refused: " + coords);
  const std::string cells = errorOf(*build("array", "acme/cells", ""));
  ok &= Check(cells.find("acme/cells") != std::string::npos &&
                cells.find("cell_set") != std::string::npos,
              "custom types: an unknown cell set type is refused: " + cells);
  const std::string field = errorOf(*build("array", "single_type", "acme/field"));
  ok &=
    Check(field.find("acme/field") != std::string::npos && field.find("'f'") != std::string::npos,
          "custom types: an unknown field custom type is refused: " + field);
  const std::string following =
    errorOf(*build("array", "single_type", "fides/xgc_field_following"));
  ok &= Check(following.find("fides/xgc") != std::string::npos,
              "custom types: a field-following field needs XGC coordinates: " + following);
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
    std::cerr << "Usage: " << argv[0] << " <fides/tests source dir>" << std::endl;
    rc = 1;
  }
  else
  {
    const std::string src = argv[1];
    bool ok = true;
    try
    {
      ok &= TestStructured(src);
      ok &= TestUniform(src);
      ok &= TestSingleType(src);
      ok &= TestCollection(src);
      ok &= TestCollectionFromViskores();
      ok &= TestUnknownCustomTypes();
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL: exception: " << e.what() << std::endl;
      ok = false;
    }
    if (ok)
    {
      std::cout << "test-viskores-ir-adapter passed" << std::endl;
    }
    else
    {
      std::cerr << "test-viskores-ir-adapter FAILED" << std::endl;
      rc = 1;
    }
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
