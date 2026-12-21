//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Custom types and partitioning (docs/dev/ir.md, "Custom types"), checked
// on the IR alone, without a backend: the reader passes custom arrays and
// values through, groups units into partitions, and records the units of
// each partition and of each partitioned array. Uses the XGC and GTC test
// files.
//
// usage: test-custom-types <tests/data directory>

#include <fides/DataSetReader.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using fides_test::Check;

namespace
{

using Paths = std::unordered_map<std::string, std::string>;

std::string DataDir;

Paths XGCPaths()
{
  return { { "mesh", DataDir + "/xgc.mesh.bp" },
           { "3d", DataDir + "/xgc.3d.bp" },
           { "units", DataDir + "/xgc.units.bp" } };
}

/// An XGC data model: rz and connectivity shared by every partition,
/// dpot and psi with the given array options, nphi = 4 planes grouped as
/// \c partitioning says.
std::string XGCModel(const std::string& partitioning,
                     const std::string& dpotOptions = "",
                     const std::string& extraCoordinateArrays = "",
                     const std::string& extraValues = "")
{
  return R"({"xgc": {
    "data_sources": [{"name": "mesh", "filename_mode": "input"},
                     {"name": "3d", "filename_mode": "input"},
                     {"name": "units", "filename_mode": "input"}],
    "partitioning": )" +
    partitioning + R"(,
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/xgc",
      "arrays": {"rz_values": {"array_type": "basic", "data_source": "mesh", "variable": "rz",
                               "static": true, "distribution": "shared"})" +
    extraCoordinateArrays + R"(},
      "values": {"is_cylindrical": false, "label": "plane", "scale": 0.5,
                 "nphi": {"source": "scalar", "data_source": "3d", "variable": "nphi"})" +
    extraValues + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/xgc",
      "arrays": {"connectivity": {"array_type": "basic", "data_source": "mesh",
                                  "variable": "nd_connect_list", "static": true,
                                  "is_vector": "false"}}},
    "fields": [
      {"name": "dpot", "association": "points",
       "array": {"array_type": "basic", "data_source": "3d", "variable": "dpot",
                 "is_vector": "false")" +
    dpotOptions + R"(}},
      {"name": "psi", "association": "points",
       "array": {"array_type": "basic", "data_source": "mesh", "variable": "psi", "static": true}}
    ]}})";
}

std::shared_ptr<fides::OutputBuilder> Read(const std::string& model,
                                           fides::metadata::MetaData selections = {})
{
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  const Paths paths = XGCPaths();
  reader.ReadMetaData(paths);
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(0));
  return reader.ReadDataSet(paths, selections);
}

const conduit::Node& FieldOf(const conduit::Node& partition, const std::string& name)
{
  const conduit::Node& fields = partition["fields"];
  for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
  {
    if (fields[k]["name"].as_string() == name)
    {
      return fields[k];
    }
  }
  throw std::runtime_error("no field " + name + " in " + partition.path());
}

/// The message of the std::exception \c f throws, or "" when it throws
/// nothing.
template <typename F>
std::string ErrorOf(F&& f)
{
  try
  {
    f();
  }
  catch (const std::exception& e)
  {
    return e.what();
  }
  return std::string();
}

bool Contains(const std::string& s, const std::string& part)
{
  return s.find(part) != std::string::npos;
}

bool TestPassThroughAndUnits()
{
  bool ok = true;
  const std::string model = XGCModel(
    R"({"type": "unit_groups", "count": {"source": "scalar", "data_source": "3d", "variable": "nphi"},
        "group_size": 2, "overlap": 1, "wrap": true})",
    R"(, "extra_units": 1)");

  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  ok &= Check(reader.GetCustomTypes() == std::set<std::string>{ "test/xgc" },
              "GetCustomTypes names the custom types before any read");
  const auto md = reader.ReadMetaData(XGCPaths());
  ok &= Check(md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems == 2,
              "NUMBER_OF_BLOCKS is the number of unit groups");

  auto ir = Read(model);
  const conduit::Node& parts = ir->GetOutputNode()["items"][0]["partitions"];
  ok &= Check(parts.number_of_children() == 2, "two partitions");
  const conduit::index_t pointsPerPlane = 20694;
  for (conduit::index_t p = 0; p < 2; ++p)
  {
    const conduit::Node& part = parts[p];
    const conduit::Node& units = part["units"];
    ok &= Check(units["start"].to_int64() == 2 * p && units["count"].to_int64() == 3 &&
                  units["total"].to_int64() == 4 && units["partitions"].to_int64() == 2 &&
                  units["overlap"].dtype().is_int64() && units["overlap"].to_int64() == 1 &&
                  units["wrap"].dtype().is_uint8() && units["wrap"].to_uint8() == 1,
                "units of partition " + std::to_string(p) + ": " + units.to_yaml());

    const conduit::Node& cs = part["coordinate_system"];
    ok &= Check(cs["type"].as_string() == "test/xgc", "custom coordinate system type");
    ok &= Check(cs["rz_values"].dtype().number_of_elements() == 2 * pointsPerPlane &&
                  !cs.has_child("rz_values_units"),
                "a shared array is bound whole, without units");
    ok &= Check(cs["is_cylindrical"].dtype().is_uint8() && cs["is_cylindrical"].to_uint8() == 0,
                "a boolean value becomes uint8");
    ok &= Check(cs["label"].as_string() == "plane" && cs["scale"].to_float64() == 0.5,
                "string and number values");
    ok &= Check(cs["nphi"].dtype().is_int64() && cs["nphi"].to_int64() == 4,
                "a value read from the data becomes int64");
    ok &= Check(part["cell_set/type"].as_string() == "test/xgc" &&
                  part["cell_set/connectivity"].dtype().number_of_elements() == 3 * 41087,
                "custom cell set with its array");

    const conduit::Node& dpot = FieldOf(part, "dpot");
    ok &= Check(dpot["values_units/start"].to_int64() == 2 * p &&
                  dpot["values_units/count"].to_int64() == 4 &&
                  dpot["values"].dtype().number_of_elements() == 4 * pointsPerPlane,
                "auto: dpot has a block per unit, so it is partitioned (with its extra unit)");
    const conduit::Node& psi = FieldOf(part, "psi");
    ok &= Check(!psi.has_child("values_units") &&
                  psi["values"].dtype().number_of_elements() == pointsPerPlane,
                "auto: psi has one block, so it is shared");
  }
  ok &= Check(parts[0]["coordinate_system/rz_values"].data_ptr() ==
                parts[1]["coordinate_system/rz_values"].data_ptr(),
              "a shared array is one buffer bound in every partition");

  // dpot of partition 1 holds planes 2, 3, 0, 1: its third plane is plane 0.
  fides::metadata::MetaData one;
  one.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
  auto selected = Read(model, one);
  const conduit::Node& only = selected->GetOutputNode()["items"][0]["partitions"];
  ok &= Check(only.number_of_children() == 1 && only[0]["units/start"].to_int64() == 2,
              "BLOCK_SELECTION selects unit groups");
  const double* p1 = static_cast<const double*>(FieldOf(only[0], "dpot")["values"].element_ptr(0));
  const double* p0 = static_cast<const double*>(FieldOf(parts[0], "dpot")["values"].element_ptr(0));
  ok &= Check(p1[2 * pointsPerPlane + 17] == p0[17], "the wrapped unit is plane 0");
  return ok;
}

bool TestGroupArithmetic()
{
  bool ok = true;
  // The (start, count) of every partition, and the overlap and wrap that
  // every partition records (all must agree; -1 if they do not).
  int64_t overlap = 0;
  int64_t wrap = 0;
  auto unitsOf = [&overlap, &wrap](const std::string& partitioning) {
    std::vector<std::pair<int64_t, int64_t>> result;
    auto ir = Read(XGCModel(partitioning, R"(, "distribution": "partitioned")"));
    const conduit::Node& parts = ir->GetOutputNode()["items"][0]["partitions"];
    overlap = parts[0]["units/overlap"].to_int64();
    wrap = parts[0]["units/wrap"].to_int64();
    for (conduit::index_t p = 0; p < parts.number_of_children(); ++p)
    {
      result.emplace_back(parts[p]["units/start"].to_int64(), parts[p]["units/count"].to_int64());
      if (parts[p]["units/overlap"].to_int64() != overlap ||
          parts[p]["units/wrap"].to_int64() != wrap)
      {
        overlap = wrap = -1;
      }
    }
    return result;
  };
  using V = std::vector<std::pair<int64_t, int64_t>>;
  ok &= Check(unitsOf(R"({"type": "unit_groups", "count": 4})") ==
                V{ { 0, 1 }, { 1, 1 }, { 2, 1 }, { 3, 1 } },
              "constant count, group_size 1: one unit per partition");
  ok &= Check(overlap == 0 && wrap == 0, "no overlap and no wrap are recorded");
  ok &= Check(unitsOf(R"({"type": "unit_groups", "count": 4, "group_size": 2, "overlap": 1})") ==
                V{ { 0, 3 }, { 2, 2 } },
              "without wrap, the last group's overlap is cut at the end");
  ok &= Check(overlap == 1 && wrap == 0, "the overlap is recorded, without wrap");
  ok &= Check(unitsOf(R"({"type": "unit_groups", "count": 4, "group_size": 3})") == V{ { 0, 4 } },
              "fewer than two groups: one partition with every unit and no overlap");
  ok &= Check(unitsOf(R"({"type": "unit_groups", "count": 4, "group_size": 3, "overlap": 1,
                          "wrap": true})") == V{ { 0, 4 } } &&
                overlap == 0 && wrap == 1,
              "a single group records no overlap, whatever the data model says");
  ok &= Check(unitsOf(R"({"type": "unit_groups", "count": 3, "group_size": 1, "overlap": 1,
                          "wrap": true})") == V{ { 0, 2 }, { 1, 2 }, { 2, 2 } },
              "wrap: the last group's overlap continues at unit 0");
  ok &= Check(overlap == 1 && wrap == 1, "the overlap and wrap are recorded");
  return ok;
}

bool TestOptionalAndErrors()
{
  bool ok = true;
  const std::string partitioning = R"({"type": "unit_groups", "count": 4, "group_size": 4})";

  // Optional arrays and values that are not in the file are left out.
  auto ir = Read(XGCModel(
    partitioning,
    "",
    R"(, "missing": {"array_type": "basic", "data_source": "mesh", "variable": "no_such_variable",
                     "optional": true})",
    R"(, "delta": {"source": "scalar", "data_source": "mesh", "variable": "no_such_variable",
                   "optional": true},
         "psi_x": {"source": "scalar", "data_source": "units", "variable": "eq_x_psi"})"));
  const conduit::Node& cs = ir->GetOutputNode()["items"][0]["partitions"][0]["coordinate_system"];
  ok &= Check(!cs.has_child("missing") && !cs.has_child("delta") && cs.has_child("psi_x"),
              "optional array and value left out, the others read");

  const std::string missingArray = ErrorOf([&] {
    Read(XGCModel(partitioning,
                  "",
                  R"(, "missing": {"array_type": "basic", "data_source": "mesh",
                                     "variable": "no_such_variable"})"));
  });
  ok &= Check(Contains(missingArray, "coordinate_system array 'missing' could not be read") &&
                Contains(missingArray, "\"optional\": true"),
              "a missing array that is not optional is an error naming it: " + missingArray);

  const std::string badName = ErrorOf([&] {
    std::string model = XGCModel(partitioning);
    model.replace(model.find("test/xgc"), 8, "xgc");
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  });
  ok &= Check(Contains(badName, "must be namespaced"), "custom names are namespaced: " + badName);

  const std::string noPartitioning = ErrorOf([&] {
    fides::io::DataSetReader reader(
      R"({"m": {"data_sources": [{"name": "mesh", "filename_mode": "input"}],
              "coordinate_system": {"array": {"array_type": "basic", "data_source": "mesh",
                                              "variable": "rz", "distribution": "shared"}},
              "cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                           "data_source": "mesh", "variable": "nd_connect_list"}}})",
      fides::io::DataSetReader::DataModelInput::JSONString);
    const Paths paths = { { "mesh", DataDir + "/xgc.mesh.bp" } };
    reader.ReadMetaData(paths);
    reader.ReadDataSet(paths, fides::metadata::MetaData());
  });
  ok &= Check(Contains(noPartitioning, "coordinate_system ('rz'): distribution") &&
                Contains(noPartitioning, "need a partitioning"),
              "distribution without a partitioning: " + noPartitioning);

  for (const char* removed : { R"("array": {"array_type": "xgc_coordinates", "data_source": "mesh",
                                             "variable": "rz", "is_cylindrical": false})" })
  {
    const std::string error = ErrorOf([&] {
      fides::io::DataSetReader reader(
        std::string(R"({"m": {"data_sources": [{"name": "mesh", "filename_mode": "input"}],
                                "coordinate_system": {)") +
          removed + R"(}, "cell_set": {"cell_set_type": "custom", "name": "a/b"}}})",
        fides::io::DataSetReader::DataModelInput::JSONString);
    });
    ok &= Check(Contains(error, "was removed") && Contains(error, "custom types"),
                "the old XGC array types point to custom types: " + error);
  }
  const std::string oldPlanes = ErrorOf([&] {
    fides::io::DataSetReader reader(
      R"({"m": {"data_sources": [{"name": "mesh", "filename_mode": "input"}],
              "number_of_planes": {"source": "scalar", "data_source": "mesh", "variable": "n"},
              "coordinate_system": {"array": {"array_type": "custom", "name": "a/b"}},
              "cell_set": {"cell_set_type": "custom", "name": "a/b"}}})",
      fides::io::DataSetReader::DataModelInput::JSONString);
  });
  ok &= Check(Contains(oldPlanes, "partitioning"),
              "number_of_planes points to partitioning: " + oldPlanes);
  return ok;
}

bool TestGTCValues()
{
  bool ok = true;
  const std::string model =
    R"({"gtc": {"data_sources": [{"name": "source", "filename_mode": "input"}],
      "coordinate_system": {"array": {"array_type": "custom", "name": "fides/gtc", "arrays": {
        "x_values": {"array_type": "basic", "data_source": "source", "variable": "x",
                     "is_vector": "false"},
        "y_values": {"array_type": "basic", "data_source": "source", "variable": "y",
                     "is_vector": "false"},
        "z_values": {"array_type": "basic", "data_source": "source", "variable": "z",
                     "is_vector": "false"}}}},
      "cell_set": {"cell_set_type": "custom", "name": "fides/gtc",
        "arrays": {"igrid": {"array_type": "basic", "data_source": "source", "variable": "igrid"}},
        "values": {"num_planes": {"source": "scalar", "data_source": "source",
                                  "variable": "numPlanes"}}}}})";
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  const Paths paths = { { "source", DataDir + "/gtc.bp" } };
  reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(0));
  auto ir = reader.ReadDataSet(paths, selections);
  const conduit::Node& parts = ir->GetOutputNode()["items"][0]["partitions"];
  ok &= Check(parts.number_of_children() == 1 && !parts[0].has_child("units"),
              "without a partitioning: one partition per block, no units");
  ok &= Check(parts[0]["cell_set/num_planes"].to_int64() == 8 &&
                parts[0]["coordinate_system/x_values"].dtype().number_of_elements() == 8 * 2145,
              "GTC custom arrays and values");

  // The same with every ADIOS block of x in one partition: the GTC form
  // that also reads data written as several blocks.
  std::string partitioned = model;
  partitioned.insert(partitioned.find(R"("coordinate_system")"),
                     R"("partitioning": {"type": "unit_groups",
                         "count": {"source": "number_of_blocks", "data_source": "source",
                                   "variable": "x", "static": true},
                         "group_size": "all"},
                       )");
  fides::io::DataSetReader blocksReader(partitioned,
                                        fides::io::DataSetReader::DataModelInput::JSONString);
  blocksReader.ReadMetaData(paths);
  auto blocksIR = blocksReader.ReadDataSet(paths, selections);
  const conduit::Node& blocksParts = blocksIR->GetOutputNode()["items"][0]["partitions"];
  ok &=
    Check(blocksParts.number_of_children() == 1 && blocksParts[0]["units/count"].to_int64() == 1 &&
            blocksParts[0]["cell_set/num_planes"].to_int64() == 8 &&
            blocksParts[0]["coordinate_system/x_values"].dtype().number_of_elements() == 8 * 2145 &&
            !blocksParts[0]["coordinate_system"].has_child("x_values_num_components"),
          "GTC with every block in one partition: one partition of scalars");
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  if (argc < 2)
  {
    std::cerr << "usage: " << argv[0] << " <tests/data directory>\n";
    return 1;
  }
  DataDir = argv[1];
  bool ok = true;
  ok &= TestPassThroughAndUnits();
  ok &= TestGroupArithmetic();
  ok &= TestOptionalAndErrors();
  ok &= TestGTCValues();
  std::cout << (ok ? "test-custom-types passed" : "test-custom-types FAILED") << std::endl;
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
