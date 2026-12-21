//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Custom types and partitioning (docs/dev/ir.md, "Custom types and
// partitioning") over several steps, on the IR alone. The test writes a
// small BP file with one ADIOS block per unit, so that every value read can
// be checked: a static partitioned array written only in the first step is
// read in every step, by random access and step by step. A second file has
// ADIOS groups with different unit counts, read as the groups of a single
// data set and as the items of a datasets[] collection.
//
// It also checks, on the test data, GetCustomTypes() for the predefined XGC
// model and the GX data model read on the IR alone, and that the writer
// refuses a field with a custom block.
//
// usage: test-custom-partitioning <tests/data directory> [sst | mpi]
// (run in a scratch directory; it writes its BP files there; with "sst",
// it streams a partitioned data model over SST instead, and with "mpi",
// run on 2 ranks, each rank reads its own unit group)

#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#include <adios2.h>

#include <conduit.hpp>

#include <cstdint>
#include <filesystem>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using fides_test::Check;

namespace
{

using Paths = std::unordered_map<std::string, std::string>;

constexpr size_t NumUnits = 4;
constexpr size_t NumSteps = 3;
constexpr size_t NumPoints = 3;

const std::string UnitsFile = "custom-units.bp";

std::string DataDir;

/// The values of unit \c unit of the per-step array "f" in step \c step.
double FValue(size_t step, size_t unit, size_t i)
{
  return 100.0 * static_cast<double>(step) + 10.0 * static_cast<double>(unit) +
    static_cast<double>(i);
}

/// The values of unit \c unit of the static array "geom" (written once).
double GeomValue(size_t unit, size_t i)
{
  return 1000.0 * static_cast<double>(unit) + static_cast<double>(i);
}

/// Writes \c NumSteps steps under \c prefix: the unit count "nunits" in
/// every step; "rz", "conn" and "geom" (one block per unit) in the first
/// step only; "f" (one block per unit) in every step; "sparse", whose odd
/// units are empty blocks, and "empty", whose units all are, in every step.
void PutUnits(adios2::IO& io, adios2::Engine& engine, const std::string& prefix, size_t step)
{
  const std::int32_t nunits = static_cast<std::int32_t>(NumUnits);
  engine.Put(io.InquireVariable<std::int32_t>(prefix + "nunits"), nunits, adios2::Mode::Sync);
  if (step == 0)
  {
    const std::vector<double> rz(2 * NumPoints, 0.5);
    engine.Put(io.InquireVariable<double>(prefix + "rz"), rz.data(), adios2::Mode::Sync);
    const std::vector<std::int64_t> conn{ 0, 1, 2 };
    engine.Put(io.InquireVariable<std::int64_t>(prefix + "conn"), conn.data(), adios2::Mode::Sync);
    for (size_t unit = 0; unit < NumUnits; ++unit)
    {
      std::vector<double> geom(NumPoints);
      for (size_t i = 0; i < NumPoints; ++i)
      {
        geom[i] = GeomValue(unit, i);
      }
      engine.Put(io.InquireVariable<double>(prefix + "geom"), geom.data(), adios2::Mode::Sync);
    }
  }
  for (size_t unit = 0; unit < NumUnits; ++unit)
  {
    std::vector<double> f(NumPoints);
    for (size_t i = 0; i < NumPoints; ++i)
    {
      f[i] = FValue(step, unit, i);
    }
    engine.Put(io.InquireVariable<double>(prefix + "f"), f.data(), adios2::Mode::Sync);

    auto sparse = io.InquireVariable<double>(prefix + "sparse");
    sparse.SetSelection({ {}, { unit % 2 == 0 ? NumPoints : 0 } });
    engine.Put(sparse, f.data(), adios2::Mode::Sync);
    auto empty = io.InquireVariable<double>(prefix + "empty");
    empty.SetSelection({ {}, { 0 } });
    engine.Put(empty, f.data(), adios2::Mode::Sync);
  }
}

void DefineUnits(adios2::IO& io, const std::string& prefix)
{
  io.DefineVariable<std::int32_t>(prefix + "nunits");
  io.DefineVariable<double>(prefix + "rz", {}, {}, { 2 * NumPoints });
  io.DefineVariable<std::int64_t>(prefix + "conn", {}, {}, { 3 });
  io.DefineVariable<double>(prefix + "geom", {}, {}, { NumPoints });
  io.DefineVariable<double>(prefix + "f", {}, {}, { NumPoints });
  io.DefineVariable<double>(prefix + "sparse", {}, {}, { NumPoints });
  io.DefineVariable<double>(prefix + "empty", {}, {}, { NumPoints });
}

/// Writes \c filename with the variables of every prefix in \c prefixes.
void WriteUnits(const std::string& filename, const std::vector<std::string>& prefixes)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write-units");
  io.SetEngine("BP5");
  for (const auto& prefix : prefixes)
  {
    DefineUnits(io, prefix);
  }
  auto writer = io.Open(filename, adios2::Mode::Write);
  for (size_t step = 0; step < NumSteps; ++step)
  {
    writer.BeginStep();
    for (const auto& prefix : prefixes)
    {
      PutUnits(io, writer, prefix, step);
    }
    writer.EndStep();
  }
  writer.Close();
}

/// A data set body over the written variables: a custom coordinate system
/// with the static "rz" (shared) and "geom" (partitioned, auto) arrays, a
/// custom cell set, the static "geom" as a field partitioned explicitly,
/// and "f". Two groups of two units, each with the first unit of the next.
std::string Body(const std::string& fields = "",
                 const std::string& extraArrays = "",
                 const std::string& extraValues = "")
{
  return R"(
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                     "group_size": 2, "overlap": 1, "wrap": true},
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/units",
      "arrays": {
        "rz_values": {"array_type": "basic", "data_source": "source", "variable": "rz",
                      "static": true},
        "geom_values": {"array_type": "basic", "data_source": "source", "variable": "geom",
                        "static": true})" +
    extraArrays + R"(},
      "values": {"count": {"source": "scalar", "data_source": "source", "variable": "nunits"})" +
    extraValues + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/units",
      "arrays": {"connectivity": {"array_type": "basic", "data_source": "source",
                                  "variable": "conn", "static": true}}},
    "fields": [
      {"name": "geom", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "geom",
                 "static": true, "distribution": "partitioned"}},
      {"name": "f", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f"}})" +
    fields + R"(
    ])";
}

std::string Model(const std::string& fields = "",
                  const std::string& extraArrays = "",
                  const std::string& extraValues = "",
                  const std::string& source = R"("filename_mode": "input")")
{
  return R"({"units": {
    "data_sources": [{"name": "source", )" +
    source + R"(}],)" + Body(fields, extraArrays, extraValues) + "}}";
}

/// Reads step \c step of \c model from \c paths.
std::shared_ptr<fides::OutputBuilder> ReadModel(const std::string& model,
                                                const Paths& paths,
                                                size_t step = 0,
                                                fides::metadata::MetaData selections = {})
{
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  reader.ReadMetaData(paths);
  return irtest::ReadStep(reader, paths, step, selections);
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

Paths UnitsPaths()
{
  return { { "source", UnitsFile } };
}

/// The values of \c leaf as doubles.
std::vector<double> ValuesOf(const fides::OutputBuilder& ir,
                             const conduit::Node& node,
                             const std::string& key)
{
  return irtest::AsDoubles(fides::BufferFromNode(ir, node, key));
}

/// The values a partition holding \c units has for an array with \c value.
template <typename F>
std::vector<double> Expected(const std::vector<size_t>& units, F&& value)
{
  std::vector<double> result;
  for (size_t unit : units)
  {
    for (size_t i = 0; i < NumPoints; ++i)
    {
      result.push_back(value(unit, i));
    }
  }
  return result;
}

/// Checks one item read from step \c step: two partitions holding units
/// {0, 1, 2} and {2, 3, 0}, the static arrays and the step's "f".
bool CheckStep(const fides::OutputBuilder& ir,
               const conduit::Node& item,
               size_t step,
               const std::string& label)
{
  bool ok = true;
  const conduit::Node& parts = irtest::Partitions(item);
  if (!Check(parts.number_of_children() == 2, label + ": two partitions"))
  {
    return false;
  }
  const std::vector<std::vector<size_t>> units{ { 0, 1, 2 }, { 2, 3, 0 } };
  for (conduit::index_t p = 0; p < 2; ++p)
  {
    const std::string where = label + ", partition " + std::to_string(p);
    const conduit::Node& part = parts[p];
    const auto& u = units[static_cast<size_t>(p)];
    ok &= Check(part["units/start"].to_int64() == 2 * p && part["units/count"].to_int64() == 3,
                where + ": units");
    const conduit::Node& cs = part["coordinate_system"];
    ok &= Check(ValuesOf(ir, cs, "rz_values").size() == 2 * NumPoints,
                where + ": the static shared array");
    ok &= Check(ValuesOf(ir, cs, "geom_values") == Expected(u, GeomValue) &&
                  cs["geom_values_units/start"].to_int64() == 2 * p &&
                  cs["geom_values_units/count"].to_int64() == 3,
                where + ": the static partitioned custom array (auto)");
    ok &= Check(ValuesOf(ir, part["cell_set"], "connectivity").size() == 3,
                where + ": the static cell set array");
    const conduit::Node* geom = irtest::FindField(part, "geom");
    ok &= Check(geom && ValuesOf(ir, *geom, "values") == Expected(u, GeomValue),
                where + ": the static partitioned field");
    const conduit::Node* f = irtest::FindField(part, "f");
    ok &= Check(f &&
                  ValuesOf(ir, *f, "values") ==
                    Expected(u, [step](size_t unit, size_t i) { return FValue(step, unit, i); }),
                where + ": f of the step");
  }
  return ok;
}

const conduit::Node& FirstItem(const fides::OutputBuilder& ir)
{
  return ir.GetOutputNode()["items"][0];
}

/// A static partitioned array written only in the first step is read in
/// every step, in any order, by random access; and step by step.
bool TestStaticPartitionedSteps()
{
  bool ok = true;
  fides::io::DataSetReader reader(Model(), fides::io::DataSetReader::DataModelInput::JSONString);
  const Paths paths = UnitsPaths();
  reader.ReadMetaData(paths);
  for (size_t step : { 2, 0, 1, 2 })
  {
    auto ir = irtest::ReadStep(reader, paths, step);
    ok &= CheckStep(*ir, FirstItem(*ir), step, "random access, step " + std::to_string(step));
  }

  fides::io::DataSetReader stepper(Model(), fides::io::DataSetReader::DataModelInput::JSONString);
  for (size_t step = 0; step < NumSteps; ++step)
  {
    if (!Check(stepper.PrepareNextStep(paths) == fides::StepStatus::OK,
               "step by step: step " + std::to_string(step)))
    {
      return false;
    }
    auto ir = stepper.ReadDataSet(paths, fides::metadata::MetaData());
    ok &= CheckStep(*ir, FirstItem(*ir), step, "step by step, step " + std::to_string(step));
  }
  return ok;
}

/// "optional": true covers a variable that is not in the source only: any
/// other failure to read an optional entry is an error. A partitioned field
/// whose variable is not in the file is absent, as without a partitioning.
bool TestOptionalAndMissing()
{
  bool ok = true;
  const Paths paths = UnitsPaths();

  auto ir = ReadModel(Model(R"(,
      {"name": "missing", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "no_such_variable",
                 "distribution": "partitioned"}})",
                            R"(,
        "absent": {"array_type": "basic", "data_source": "source",
                   "variable": "no_such_variable", "optional": true},
        "present": {"array_type": "basic", "data_source": "source", "variable": "geom",
                    "static": true, "optional": true})",
                            R"(,
        "absent_value": {"source": "scalar", "data_source": "source",
                         "variable": "no_such_variable", "optional": true},
        "present_value": {"source": "scalar", "data_source": "source", "variable": "nunits",
                          "optional": true})"),
                      paths,
                      1);
  const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
  bool leftOut = parts.number_of_children() == 2;
  for (conduit::index_t p = 0; leftOut && p < 2; ++p)
  {
    const conduit::Node& cs = parts[p]["coordinate_system"];
    leftOut = !cs.has_child("absent") && !cs.has_child("absent_value") &&
      ValuesOf(*ir, cs, "present") == ValuesOf(*ir, cs, "geom_values") &&
      cs["present_value"].to_int64() == static_cast<conduit::int64>(NumUnits) &&
      cs["count"].to_int64() == static_cast<conduit::int64>(NumUnits) &&
      irtest::FindField(parts[p], "missing") == nullptr && irtest::FindField(parts[p], "f");
  }
  ok &= Check(leftOut,
              "optional entries not in the file are left out and those in it read, and a "
              "partitioned field whose variable is not in the file is absent");

  // The same missing field without a partitioning: absent too.
  auto plain = ReadModel(R"({"plain": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "coordinate_system": {"array": {"array_type": "basic", "data_source": "source",
                                    "variable": "f"}},
    "cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                 "data_source": "source", "variable": "conn", "static": true},
    "fields": [{"name": "missing", "association": "points",
                "array": {"array_type": "basic", "data_source": "source",
                          "variable": "no_such_variable"}}]}})",
                         paths,
                         1);
  const conduit::Node& plainParts = irtest::Partitions(FirstItem(*plain));
  ok &= Check(plainParts.number_of_children() > 0 &&
                irtest::FindField(plainParts[0], "missing") == nullptr,
              "without a partitioning, a field whose variable is not in the file is absent");

  const std::string notOptional = ErrorOf([&] {
    ReadModel(Model("",
                    R"(,
        "absent": {"array_type": "basic", "data_source": "source",
                   "variable": "no_such_variable"})"),
              paths);
  });
  ok &= Check(Contains(notOptional, "coordinate_system array 'absent' could not be read"),
              "an array that is not optional and not in the file is an error: " + notOptional);

  // "f" has a block per unit: it cannot be shared by every partition. That
  // is an error even for an optional array, which may only be absent.
  const std::string optionalError = ErrorOf([&] {
    ReadModel(Model("",
                    R"(,
        "bad": {"array_type": "basic", "data_source": "source", "variable": "f",
                "distribution": "shared", "optional": true})"),
              paths);
  });
  ok &= Check(
    Contains(optionalError, "coordinate_system array 'bad' ('f') is shared by every partition") &&
      Contains(optionalError, "must read as one array"),
    "a failed read of an optional array is not swallowed: " + optionalError);
  return ok;
}

/// BLOCK_SELECTION selects unit groups: a group that does not exist is
/// refused; a subset reads its groups' units, with an array's extra units
/// wrapped around to unit 0.
bool TestBlockSelection()
{
  bool ok = true;
  const Paths paths = UnitsPaths();
  const std::string model = Model(R"(,
      {"name": "f_next", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f",
                 "extra_units": 1}})");

  fides::metadata::MetaData outOfRange;
  outOfRange.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 0, 2 }));
  const std::string error = ErrorOf([&] { ReadModel(model, paths, 1, outOfRange); });
  ok &= Check(Contains(error, "BLOCK_SELECTION has block 2") && Contains(error, "2 groups"),
              "a unit group that does not exist is refused: " + error);

  fides::metadata::MetaData second;
  second.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
  auto ir = ReadModel(model, paths, 1, second);
  const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
  if (!Check(parts.number_of_children() == 1, "a subset: one partition"))
  {
    return false;
  }
  const conduit::Node& part = parts[0];
  ok &= Check(part["units/start"].to_int64() == 2 && part["units/count"].to_int64() == 3 &&
                part["units/total"].to_int64() == 4 && part["units/partitions"].to_int64() == 2,
              "a subset: the partition is the second group");
  const conduit::Node* next = irtest::FindField(part, "f_next");
  const auto fOfStep1 = [](size_t unit, size_t i) { return FValue(1, unit, i); };
  ok &= Check(next && (*next)["values_units/start"].to_int64() == 2 &&
                (*next)["values_units/count"].to_int64() == 4 &&
                ValuesOf(*ir, *next, "values") == Expected({ 2, 3, 0, 1 }, fOfStep1),
              "a subset: the extra unit continues the wrapped group (units 2, 3, 0, 1)");
  const conduit::Node* f = irtest::FindField(part, "f");
  ok &= Check(f && ValuesOf(*ir, *f, "values") == Expected({ 2, 3, 0 }, fOfStep1),
              "a subset: the group's own units");
  return ok;
}

/// Empty unit blocks (BP5 stores them) read as nothing for their units: a
/// partition whose units are all empty has a typed empty array (docs/dev/
/// ir.md, "Empty blocks").
bool TestEmptyUnits()
{
  bool ok = true;
  auto ir = ReadModel(Model("",
                            R"(,
        "sparse_values": {"array_type": "basic", "data_source": "source", "variable": "sparse",
                          "distribution": "partitioned"},
        "empty_values": {"array_type": "basic", "data_source": "source", "variable": "empty",
                         "distribution": "partitioned"})"),
                      UnitsPaths(),
                      1);
  const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
  if (!Check(parts.number_of_children() == 2, "empty units: two partitions"))
  {
    return false;
  }
  const auto fOfStep1 = [](size_t unit, size_t i) { return FValue(1, unit, i); };
  const std::vector<std::vector<size_t>> nonEmpty{ { 0, 2 }, { 2, 0 } };
  for (conduit::index_t p = 0; p < 2; ++p)
  {
    const conduit::Node& cs = parts[p]["coordinate_system"];
    ok &= Check(ValuesOf(*ir, cs, "sparse_values") ==
                  Expected(nonEmpty[static_cast<size_t>(p)], fOfStep1),
                "empty units: the values of the non-empty units, partition " + std::to_string(p));
    const fides::Buffer empty = fides::BufferFromNode(*ir, cs, "empty_values");
    ok &= Check(empty.IsTypedEmpty() && empty.Type == fides::DataType::Float64,
                "empty units: a typed empty array, partition " + std::to_string(p));
  }
  return ok;
}

/// The same data model on an in-memory Conduit node: the Conduit source
/// counts a variable's blocks and reads a selection of them as one array,
/// which is all a partitioning needs. Its variables have no steps; step 1
/// is selected to check that the static ones read regardless.
bool TestConduitSource()
{
  bool ok = true;
  conduit::Node node;
  node["variables/nunits/data"].set(static_cast<conduit::int32>(NumUnits));
  node["variables/rz/data"].set(std::vector<double>(2 * NumPoints, 0.5));
  node["variables/rz/shape"].set(std::vector<conduit::int64>{ 2 * NumPoints });
  node["variables/conn/data"].set(std::vector<conduit::int64>{ 0, 1, 2 });
  node["variables/conn/shape"].set(std::vector<conduit::int64>{ 3 });
  for (size_t unit = 0; unit < NumUnits; ++unit)
  {
    std::vector<double> geom(NumPoints);
    std::vector<double> f(NumPoints);
    for (size_t i = 0; i < NumPoints; ++i)
    {
      geom[i] = GeomValue(unit, i);
      f[i] = FValue(1, unit, i);
    }
    for (const auto& var : { std::make_pair("geom", geom), std::make_pair("f", f) })
    {
      conduit::Node& block = node["variables/" + std::string(var.first) + "/blocks"].append();
      block["data"].set(var.second);
      block["shape"].set(std::vector<conduit::int64>{ static_cast<conduit::int64>(NumPoints) });
    }
  }
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
  const Paths paths = { { "source", token } };
  try
  {
    auto ir = ReadModel(Model("",
                              R"(,
        "absent": {"array_type": "basic", "data_source": "source",
                   "variable": "no_such_variable", "optional": true})",
                              R"(,
        "absent_value": {"source": "scalar", "data_source": "source",
                         "variable": "no_such_variable", "optional": true})",
                              R"("type": "conduit")"),
                        paths,
                        1);
    ok &= CheckStep(*ir, FirstItem(*ir), 1, "Conduit source");
    const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
    ok &=
      Check(parts.number_of_children() == 2 && !parts[0]["coordinate_system"].has_child("absent") &&
              !parts[0]["coordinate_system"].has_child("absent_value"),
            "Conduit source: optional entries not in the node are left out");
  }
  catch (const std::exception& e)
  {
    std::cerr << "Conduit source: " << e.what() << std::endl;
    ok = false;
  }
  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  return ok;
}

/// The value of the scalar "first", written in the first step only.
constexpr std::int32_t FirstValue = 7;

/// Checks one item of the count-per-step file read from step \c step: one
/// partition per unit of the step, holding the step's "f", with the step's
/// count as a value and the static "first".
bool CheckCountStep(const fides::OutputBuilder& ir,
                    size_t step,
                    size_t count,
                    const std::string& label)
{
  const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
  bool ok = parts.number_of_children() == static_cast<conduit::index_t>(count);
  for (conduit::index_t p = 0; ok && p < parts.number_of_children(); ++p)
  {
    const auto unit = static_cast<size_t>(p);
    const auto expected =
      Expected({ unit }, [step](size_t u, size_t i) { return FValue(step, u, i); });
    const conduit::Node& cs = parts[p]["coordinate_system"];
    const conduit::Node* field = irtest::FindField(parts[p], "f");
    ok = parts[p]["units/total"].to_int64() == static_cast<conduit::int64>(count) &&
      cs["count"].to_int64() == static_cast<conduit::int64>(count) &&
      cs["first"].to_int64() == FirstValue && ValuesOf(ir, cs, "f_values") == expected && field &&
      ValuesOf(ir, *field, "values") == expected;
  }
  return Check(ok, label + ": one partition per unit of the step");
}

/// A unit count that changes between steps: within a read the count is
/// read once, and every read reads it again, for the selected step when
/// reading by random access. A scalar value read from the data is the
/// selected step's; a static one is read from the first step that holds it.
bool TestCountPerStep()
{
  bool ok = true;
  const std::string filename = "custom-units-count.bp";
  const std::vector<size_t> counts{ 4, 2, 3 };
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
    adios2::ADIOS adios;
    auto io = adios.DeclareIO("write-count");
    io.SetEngine("BP5");
    auto nunits = io.DefineVariable<std::int32_t>("nunits");
    auto first = io.DefineVariable<std::int32_t>("first");
    auto f = io.DefineVariable<double>("f", {}, {}, { NumPoints });
    auto writer = io.Open(filename, adios2::Mode::Write);
    for (size_t step = 0; step < counts.size(); ++step)
    {
      writer.BeginStep();
      writer.Put(nunits, static_cast<std::int32_t>(counts[step]), adios2::Mode::Sync);
      if (step == 0)
      {
        writer.Put(first, FirstValue, adios2::Mode::Sync);
      }
      for (size_t unit = 0; unit < counts[step]; ++unit)
      {
        std::vector<double> values(NumPoints);
        for (size_t i = 0; i < NumPoints; ++i)
        {
          values[i] = FValue(step, unit, i);
        }
        writer.Put(f, values.data(), adios2::Mode::Sync);
      }
      writer.EndStep();
    }
    writer.Close();
  }
  const std::string model = R"({"count": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "scalar", "data_source": "source", "variable": "nunits"}},
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/units",
      "arrays": {"f_values": {"array_type": "basic", "data_source": "source", "variable": "f",
                              "distribution": "partitioned"}},
      "values": {"count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                 "first": {"source": "scalar", "data_source": "source", "variable": "first",
                           "static": true}}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/units"},
    "fields": [{"name": "f", "association": "points",
                "array": {"array_type": "basic", "data_source": "source", "variable": "f"}}]}})";
  const Paths paths = { { "source", filename } };
  {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    for (size_t step = 0; step < counts.size(); ++step)
    {
      const std::string label = "count per step, step " + std::to_string(step);
      if (!Check(reader.PrepareNextStep(paths) == fides::StepStatus::OK, label))
      {
        return false;
      }
      try
      {
        auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
        ok &= CheckCountStep(*ir, step, counts[step], label);
      }
      catch (const std::exception& e)
      {
        // The step was left open, so no further step can be read.
        return Check(false, label + ": " + e.what());
      }
    }
  }

  // Random access, out of order. NUMBER_OF_BLOCKS, asked outside a read,
  // counts the groups of the first step.
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  const auto metaData = reader.ReadMetaData(paths);
  ok &= Check(metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems ==
                counts[0],
              "count per step, random access: NUMBER_OF_BLOCKS of the first step");
  for (size_t step : { 2, 1, 0, 2, 1 })
  {
    const std::string label = "count per step, random access, step " + std::to_string(step);
    try
    {
      auto ir = irtest::ReadStep(reader, paths, step);
      ok &= CheckCountStep(*ir, step, counts[step], label);
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, label + ": " + e.what());
    }
  }
  return ok;
}

const std::string SparseFile = "custom-units-sparse.bp";

/// The value of a scalar written in step \c step only.
std::int32_t ScalarOf(size_t step)
{
  return static_cast<std::int32_t>(10 * (step + 1));
}

/// Writes \c SparseFile with ADIOS2 engine \c engine: "nunits" and "f" (one
/// block per unit) in every step, and variables written in a single step
/// only: "early" (one block per unit) and "early_scalar" in step 0, "once"
/// (one block per unit) and "once_scalar" in step 1, and "late" and
/// "late_scalar" in step 2. Their values are those of "f" and \c ScalarOf
/// of the step that holds them. "params" is a single block of two values,
/// {step, 0.5}, in every step, and "once_shared" that of step 1 in step 1
/// only.
void WriteSparse(const std::string& engine)
{
  std::error_code ec;
  std::filesystem::remove_all(SparseFile, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write-sparse");
  io.SetEngine(engine);
  auto nunits = io.DefineVariable<std::int32_t>("nunits");
  auto params = io.DefineVariable<double>("params", {}, {}, { 2 });
  auto onceShared = io.DefineVariable<double>("once_shared", {}, {}, { 2 });
  const std::vector<std::string> arrays{ "f", "early", "once", "late" };
  const std::vector<std::string> scalars{ "early_scalar", "once_scalar", "late_scalar" };
  for (const auto& name : arrays)
  {
    io.DefineVariable<double>(name, {}, {}, { NumPoints });
  }
  for (const auto& name : scalars)
  {
    io.DefineVariable<std::int32_t>(name);
  }
  auto writer = io.Open(SparseFile, adios2::Mode::Write);
  for (size_t step = 0; step < NumSteps; ++step)
  {
    writer.BeginStep();
    writer.Put(nunits, static_cast<std::int32_t>(NumUnits), adios2::Mode::Sync);
    writer.Put(io.InquireVariable<std::int32_t>(scalars[step]), ScalarOf(step), adios2::Mode::Sync);
    const std::vector<double> paramValues{ static_cast<double>(step), 0.5 };
    writer.Put(params, paramValues.data(), adios2::Mode::Sync);
    if (step == 1)
    {
      writer.Put(onceShared, paramValues.data(), adios2::Mode::Sync);
    }
    for (size_t unit = 0; unit < NumUnits; ++unit)
    {
      std::vector<double> values(NumPoints);
      for (size_t i = 0; i < NumPoints; ++i)
      {
        values[i] = FValue(step, unit, i);
      }
      writer.Put(io.InquireVariable<double>("f"), values.data(), adios2::Mode::Sync);
      writer.Put(io.InquireVariable<double>(arrays[step + 1]), values.data(), adios2::Mode::Sync);
    }
    writer.EndStep();
  }
  writer.Close();
}

/// A data model over \c SparseFile: the partitioning of \c Body (unless
/// \c partitioned is false: then each of the four blocks of "f" is a
/// partition), a custom coordinate system with "f" and \c extraArrays, and
/// \c extraValues.
std::string SparseModel(const std::string& extraArrays,
                        const std::string& extraValues,
                        bool partitioned = true)
{
  const std::string partitioning = partitioned ? R"(
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                     "group_size": 2, "overlap": 1, "wrap": true},)"
                                               : "";
  const std::string distribution = partitioned ? R"(,
                              "distribution": "partitioned")"
                                               : "";
  return R"({"sparse": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],)" +
    partitioning + R"(
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/units",
      "arrays": {"f_values": {"array_type": "basic", "data_source": "source", "variable": "f")" +
    distribution + "}" + extraArrays + R"(},
      "values": {"count": {"source": "scalar", "data_source": "source", "variable": "nunits"})" +
    extraValues + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/units"},
    "fields": [{"name": "f", "association": "points",
                "array": {"array_type": "basic", "data_source": "source", "variable": "f"}}]}})";
}

/// The units of each partition of \c SparseModel(..., partitioned).
std::vector<std::vector<size_t>> SparseUnits(bool partitioned)
{
  if (partitioned)
  {
    return { { 0, 1, 2 }, { 2, 3, 0 } };
  }
  return { { 0 }, { 1 }, { 2 }, { 3 } };
}

/// Checks the optional entries of \c ir, read from step \c step, whose
/// partitions hold \c units: the arrays and values of a variable the step
/// holds are read, the others left out. The static entries of a variable
/// written in step 0 are there in every step, as is the non-optional
/// static "early_required_*"; \c once is whether those of a variable
/// written in step 1 are.
bool CheckOptionalStep(const fides::OutputBuilder& ir,
                       size_t step,
                       bool once,
                       const std::vector<std::vector<size_t>>& units,
                       const std::string& label)
{
  const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
  if (!Check(parts.number_of_children() == static_cast<conduit::index_t>(units.size()),
             label + ": " + std::to_string(units.size()) + " partitions"))
  {
    return false;
  }
  bool ok = true;
  const auto values = [step](size_t unit, size_t i) { return FValue(step, unit, i); };
  const auto early = [](size_t unit, size_t i) { return FValue(0, unit, i); };
  const auto onceValues = [](size_t unit, size_t i) { return FValue(1, unit, i); };
  for (conduit::index_t p = 0; p < parts.number_of_children(); ++p)
  {
    const conduit::Node& cs = parts[p]["coordinate_system"];
    const auto& u = units[static_cast<size_t>(p)];
    const std::string partition = label + ", partition " + std::to_string(p);
    for (const auto& entry : { std::make_pair(std::string("early"), size_t{ 0 }),
                               std::make_pair(std::string("late"), size_t{ 2 }) })
    {
      const std::string where = partition + ", " + entry.first;
      const std::string array = entry.first + "_values";
      const std::string value = entry.first + "_value";
      if (entry.second == step)
      {
        ok &= Check(cs.has_child(array) && ValuesOf(ir, cs, array) == Expected(u, values) &&
                      cs.has_child(value) && cs[value].to_int64() == ScalarOf(step),
                    where + ": read in the step that holds it");
      }
      else
      {
        ok &= Check(!cs.has_child(array) && !cs.has_child(value),
                    where + ": left out of a step that does not hold it");
      }
    }
    for (const std::string& name : { std::string("early_static"), std::string("early_required") })
    {
      ok &= Check(cs.has_child(name + "_values") &&
                    ValuesOf(ir, cs, name + "_values") == Expected(u, early) &&
                    cs.has_child(name + "_value") && cs[name + "_value"].to_int64() == ScalarOf(0),
                  partition + ", " + name + ": the static entries of step 0");
    }
    if (once)
    {
      ok &= Check(cs.has_child("once_values") &&
                    ValuesOf(ir, cs, "once_values") == Expected(u, onceValues) &&
                    cs.has_child("once_shared_values") &&
                    ValuesOf(ir, cs, "once_shared_values") == std::vector<double>{ 1.0, 0.5 } &&
                    cs.has_child("once_value") && cs["once_value"].to_int64() == ScalarOf(1),
                  partition + ": the static entries read from step 1");
    }
    else
    {
      ok &= Check(!cs.has_child("once_values") && !cs.has_child("once_shared_values") &&
                    !cs.has_child("once_value"),
                  partition + ": the static entries of step 1 left out");
    }
  }
  return ok;
}

/// "optional": true leaves out an entry whose variable is not in the step
/// the read is for: the selected step by random access, whatever step the
/// engine is at, and the current step step by step. A static one is left
/// out only when no step holds it, and step by step, from the steps before
/// the first that holds it: from there on, it keeps the value read in that
/// step (partitioned, shared or without a partitioning). Both engines are
/// read: counting the blocks of the engine's current step, BP4 (absolute
/// steps) found none of a variable missing from step 0, where BP5 (steps
/// relative to the variable's) found those of its first step.
bool TestOptionalAtStep(const std::string& engine)
{
  bool ok = true;
  WriteSparse(engine);
  const std::string arrays = R"(,
        "early_values": {"array_type": "basic", "data_source": "source", "variable": "early",
                         "optional": true},
        "late_values": {"array_type": "basic", "data_source": "source", "variable": "late",
                        "optional": true},
        "early_static_values": {"array_type": "basic", "data_source": "source",
                                "variable": "early", "static": true, "optional": true},
        "early_required_values": {"array_type": "basic", "data_source": "source",
                                  "variable": "early", "static": true},
        "once_values": {"array_type": "basic", "data_source": "source", "variable": "once",
                        "static": true, "optional": true},
        "once_shared_values": {"array_type": "basic", "data_source": "source",
                               "variable": "once_shared", "static": true, "optional": true})";
  const std::string values = R"(,
        "early_value": {"source": "scalar", "data_source": "source", "variable": "early_scalar",
                        "optional": true},
        "late_value": {"source": "scalar", "data_source": "source", "variable": "late_scalar",
                       "optional": true},
        "early_static_value": {"source": "scalar", "data_source": "source",
                               "variable": "early_scalar", "static": true, "optional": true},
        "early_required_value": {"source": "scalar", "data_source": "source",
                                 "variable": "early_scalar", "static": true},
        "once_value": {"source": "scalar", "data_source": "source", "variable": "once_scalar",
                       "static": true, "optional": true})";
  const Paths paths = { { "source", SparseFile } };

  for (bool partitioned : { true, false })
  {
    const std::string model = SparseModel(arrays, values, partitioned);
    const auto units = SparseUnits(partitioned);
    const std::string kind = engine + (partitioned ? " optional" : " optional, no partitioning");

    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths);
    for (size_t step : { 2, 0, 1, 2 })
    {
      const std::string label = kind + ", random access, step " + std::to_string(step);
      try
      {
        auto ir = irtest::ReadStep(reader, paths, step);
        ok &= CheckOptionalStep(*ir, step, true, units, label);
      }
      catch (const std::exception& e)
      {
        ok &= Check(false, label + ": " + e.what());
      }
    }

    // Step by step only the current step is known: the static entries of
    // step 1 are not in step 0, and are kept from step 1 on.
    fides::io::DataSetReader stepper(model, fides::io::DataSetReader::DataModelInput::JSONString);
    for (size_t step = 0; step < NumSteps; ++step)
    {
      const std::string label = kind + ", step by step, step " + std::to_string(step);
      if (!Check(stepper.PrepareNextStep(paths) == fides::StepStatus::OK, label))
      {
        return false;
      }
      try
      {
        auto ir = stepper.ReadDataSet(paths, fides::metadata::MetaData());
        ok &= CheckOptionalStep(*ir, step, step >= 1, units, label);
      }
      catch (const std::exception& e)
      {
        return Check(false, label + ": " + e.what());
      }
    }
  }
  return ok;
}

/// Checks the static auto array "once_values" of \c ir: partitioned, with
/// the values of step 1, the only step that holds it.
bool CheckStaticAuto(const fides::OutputBuilder& ir, const std::string& label)
{
  const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
  if (!Check(parts.number_of_children() == 2, label + ": two partitions"))
  {
    return false;
  }
  bool ok = true;
  const std::vector<std::vector<size_t>> units{ { 0, 1, 2 }, { 2, 3, 0 } };
  const auto values = [](size_t unit, size_t i) { return FValue(1, unit, i); };
  for (conduit::index_t p = 0; p < 2; ++p)
  {
    const conduit::Node& cs = parts[p]["coordinate_system"];
    ok &=
      Check(ValuesOf(ir, cs, "once_values") == Expected(units[static_cast<size_t>(p)], values) &&
              cs["once_values_units/start"].to_int64() == 2 * p &&
              cs["once_values_units/count"].to_int64() == 3,
            label + ", partition " + std::to_string(p) +
              ": the static array is partitioned, with the values of step 1");
  }
  return ok;
}

/// A static "auto" array is partitioned when the first step that holds it,
/// which it is read from, has a block per unit: by random access, whatever
/// step is selected or the engine is at. Both engines are read, as in
/// \c TestOptionalAtStep. Step by step, the step a static array is first
/// read in is the first that holds it (TestStaticPartitionedSteps).
bool TestStaticAutoAtStep(const std::string& engine)
{
  bool ok = true;
  WriteSparse(engine);
  const std::string model = SparseModel(R"(,
        "once_values": {"array_type": "basic", "data_source": "source", "variable": "once",
                        "static": true})",
                                        "");
  const Paths paths = { { "source", SparseFile } };

  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  reader.ReadMetaData(paths);
  for (size_t step : { 0, 2, 1, 0 })
  {
    const std::string label = engine + " static auto, random access, step " + std::to_string(step);
    try
    {
      ok &= CheckStaticAuto(*irtest::ReadStep(reader, paths, step), label);
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, label + ": " + e.what());
    }
  }
  return ok;
}

/// Writes \c filename with one step: "nunits" = \c units (and the same as
/// the one-value array "nunits_array"), "f" (one block of NumPoints values
/// per unit, FValue(0, unit, i)) and "one" (a single block of NumPoints
/// values, GeomValue(0, i)).
void WriteNUnits(const std::string& filename, size_t units)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write-n-units");
  io.SetEngine("BP5");
  auto nunits = io.DefineVariable<std::int32_t>("nunits");
  auto f = io.DefineVariable<double>("f", {}, {}, { NumPoints });
  auto one = io.DefineVariable<double>("one", {}, {}, { NumPoints });
  auto unitsArray = io.DefineVariable<std::int32_t>("nunits_array", {}, {}, { 1 });
  auto writer = io.Open(filename, adios2::Mode::Write);
  writer.BeginStep();
  writer.Put(nunits, static_cast<std::int32_t>(units), adios2::Mode::Sync);
  const std::int32_t unitsValue = static_cast<std::int32_t>(units);
  writer.Put(unitsArray, &unitsValue, adios2::Mode::Sync);
  for (size_t unit = 0; unit < units; ++unit)
  {
    std::vector<double> values(NumPoints);
    for (size_t i = 0; i < NumPoints; ++i)
    {
      values[i] = FValue(0, unit, i);
    }
    writer.Put(f, values.data(), adios2::Mode::Sync);
  }
  std::vector<double> oneValues(NumPoints);
  for (size_t i = 0; i < NumPoints; ++i)
  {
    oneValues[i] = GeomValue(0, i);
  }
  writer.Put(one, oneValues.data(), adios2::Mode::Sync);
  writer.EndStep();
  writer.Close();
}

/// A data model over a WriteNUnits file with \c partitioning: a custom
/// coordinate system with "f" partitioned, "one" (auto) and \c arrays, and
/// the fields "f" (auto) and \c fields.
std::string NUnitsModel(const std::string& partitioning,
                        const std::string& arrays = "",
                        const std::string& fields = "")
{
  return R"({"n": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "partitioning": )" +
    partitioning + R"(,
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/units",
      "arrays": {"f_values": {"array_type": "basic", "data_source": "source", "variable": "f",
                              "distribution": "partitioned"},
                 "one_values": {"array_type": "basic", "data_source": "source",
                                "variable": "one"})" +
    arrays + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/units"},
    "fields": [{"name": "f", "association": "points",
                "array": {"array_type": "basic", "data_source": "source", "variable": "f"}})" +
    fields + R"(]}})";
}

/// The units of unit group \c units, as read by every partition, for each
/// \c (start, count) and units list expected: checks \c units/start and
/// \c units/count of every partition, and that the partitioned \c key of
/// the coordinate system (or field \c key when \c field) holds the values
/// of the listed units of "f".
bool CheckUnitsRead(const fides::OutputBuilder& ir,
                    const std::vector<std::pair<int64_t, int64_t>>& groups,
                    const std::vector<std::vector<size_t>>& unitsRead,
                    const std::string& key,
                    bool field,
                    const std::string& label)
{
  const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
  if (!Check(parts.number_of_children() == static_cast<conduit::index_t>(groups.size()),
             label + ": " + std::to_string(groups.size()) + " partitions, not " +
               std::to_string(parts.number_of_children())))
  {
    return false;
  }
  bool ok = true;
  const auto f = [](size_t unit, size_t i) { return FValue(0, unit, i); };
  for (size_t p = 0; p < groups.size(); ++p)
  {
    const conduit::Node& part = parts[static_cast<conduit::index_t>(p)];
    const std::string where = label + ", partition " + std::to_string(p);
    ok &= Check(part["units/start"].to_int64() == groups[p].first &&
                  part["units/count"].to_int64() == groups[p].second,
                where + ": units {" + std::to_string(part["units/start"].to_int64()) + ", " +
                  std::to_string(part["units/count"].to_int64()) + "}");
    const conduit::Node* node = field ? irtest::FindField(part, key) : &part["coordinate_system"];
    const std::string valuesKey = field ? "values" : key;
    ok &= Check(node && ValuesOf(ir, *node, valuesKey) == Expected(unitsRead[p], f) &&
                  (*node)[valuesKey + "_units/start"].to_int64() == groups[p].first &&
                  (*node)[valuesKey + "_units/count"].to_int64() ==
                    static_cast<conduit::int64>(unitsRead[p].size()),
                where + ": the values of the units read of " + key);
  }
  return ok;
}

/// With wrap, an overlap or extra_units that would make a group read a unit
/// twice is refused, naming the values: a group holds each unit once, and
/// an array's extra units may close the ring back to the group's first
/// unit, no further. The largest accepted values read right. Without wrap,
/// a large overlap is cut at the end. extra_units on a shared array is
/// refused; on an auto array that turns out shared it is ignored.
bool TestOverlapBounds()
{
  bool ok = true;
  const std::string file4 = "custom-units-4.bp";
  const std::string file5 = "custom-units-5.bp";
  WriteNUnits(file4, 4);
  WriteNUnits(file5, 5);
  const Paths paths4 = { { "source", file4 } };
  const Paths paths5 = { { "source", file5 } };
  auto partitioning = [](const std::string& rest) {
    return R"({"type": "unit_groups",
               "count": {"source": "scalar", "data_source": "source", "variable": "nunits"}, )" +
      rest + "}";
  };
  const std::string extraField = R"(,
      {"name": "f_extra", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f",
                 "distribution": "partitioned", "extra_units": EXTRA}})";
  auto withExtra = [&extraField](int64_t extra) {
    std::string field = extraField;
    field.replace(field.find("EXTRA"), 5, std::to_string(extra));
    return field;
  };
  auto attempt = [&ok](const std::string& where, const std::function<bool()>& check) {
    try
    {
      ok &= check();
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, where + ": " + e.what());
    }
  };

  // 4 units, 2 groups of 2: an overlap of 2 makes each group hold all 4.
  const std::string overlap2 = partitioning(R"("group_size": 2, "overlap": 2, "wrap": true)");
  attempt("overlap 2 of 4 units", [&] {
    auto ir = ReadModel(NUnitsModel(overlap2, "", withExtra(1)), paths4);
    return CheckUnitsRead(*ir,
                          { { 0, 4 }, { 2, 4 } },
                          { { 0, 1, 2, 3 }, { 2, 3, 0, 1 } },
                          "f_values",
                          false,
                          "overlap 2 of 4 units") &&
      CheckUnitsRead(*ir,
                     { { 0, 4 }, { 2, 4 } },
                     { { 0, 1, 2, 3, 0 }, { 2, 3, 0, 1, 2 } },
                     "f_extra",
                     true,
                     "overlap 2 of 4 units, extra_units 1 closes the ring");
  });
  const std::string overlap3 = ErrorOf([&] {
    ReadModel(NUnitsModel(partitioning(R"("group_size": 2, "overlap": 3, "wrap": true)")), paths4);
  });
  ok &= Check(Contains(overlap3, "overlap 3 with wrap") && Contains(overlap3, "at most 2"),
              "an overlap of 3 of 4 units, 2 per group, is refused: " + overlap3);
  const std::string extra2 =
    ErrorOf([&] { ReadModel(NUnitsModel(overlap2, "", withExtra(2)), paths4); });
  ok &= Check(Contains(extra2, "('f'): extra_units 2 with wrap") && Contains(extra2, "at most 1"),
              "extra_units past the group's first unit again is refused: " + extra2);

  // The reviewer's case: 2 units, a group each, overlap 3 would read 0, 1, 0, 1.
  const std::string twoUnits = ErrorOf([&] {
    ReadModel(NUnitsModel(R"({"type": "unit_groups", "count": 2, "group_size": 1, "overlap": 3,
                              "wrap": true})"),
              paths4);
  });
  ok &= Check(Contains(twoUnits, "overlap 3 with wrap") && Contains(twoUnits, "at most 1"),
              "overlap 3 of 2 units is refused: " + twoUnits);

  // A single group holds every unit and no overlap: extra_units 1 closes
  // the ring (what a periodic XGC model with one partition reads).
  const std::string single = partitioning(R"("group_size": 8, "overlap": 1, "wrap": true)");
  attempt("a single group", [&] {
    auto ir = ReadModel(NUnitsModel(single, "", withExtra(1)), paths4);
    return CheckUnitsRead(*ir, { { 0, 4 } }, { { 0, 1, 2, 3 } }, "f_values", false, "one group") &&
      CheckUnitsRead(*ir, { { 0, 4 } }, { { 0, 1, 2, 3, 0 } }, "f_extra", true, "one group");
  });
  const std::string singleExtra2 =
    ErrorOf([&] { ReadModel(NUnitsModel(single, "", withExtra(2)), paths4); });
  ok &=
    Check(Contains(singleExtra2, "extra_units 2 with wrap") && Contains(singleExtra2, "at most 1"),
          "a single group: extra_units 2 is refused: " + singleExtra2);

  // 5 units in 2 groups of 3 and 2: the larger group bounds the overlap.
  attempt("overlap 2 of 5 units", [&] {
    auto ir = ReadModel(NUnitsModel(partitioning(R"("group_size": 2, "overlap": 2, "wrap": true)")),
                        paths5);
    return CheckUnitsRead(*ir,
                          { { 0, 5 }, { 3, 4 } },
                          { { 0, 1, 2, 3, 4 }, { 3, 4, 0, 1 } },
                          "f_values",
                          false,
                          "overlap 2 of 5 units");
  });
  const std::string overlap5 = ErrorOf([&] {
    ReadModel(NUnitsModel(partitioning(R"("group_size": 2, "overlap": 3, "wrap": true)")), paths5);
  });
  ok &= Check(Contains(overlap5, "overlap 3 with wrap") && Contains(overlap5, "group of 3") &&
                Contains(overlap5, "at most 2"),
              "overlap 3 of 5 units in groups of 3 and 2 is refused: " + overlap5);

  // Without wrap nothing is read twice: the overlap is cut at the end.
  attempt("a large overlap without wrap", [&] {
    auto ir = ReadModel(
      NUnitsModel(partitioning(R"("group_size": 2, "overlap": 9)"), "", withExtra(9)), paths4);
    return CheckUnitsRead(*ir,
                          { { 0, 4 }, { 2, 2 } },
                          { { 0, 1, 2, 3 }, { 2, 3 } },
                          "f_extra",
                          true,
                          "a large overlap and extra_units without wrap");
  });

  // The largest int64 as overlap and extra_units: they are compared with
  // the room left and never added to a unit index, which would overflow.
  // With wrap both are refused, naming the bound; without, both are cut at
  // the last unit.
  const std::string most = std::to_string(std::numeric_limits<int64_t>::max());
  const std::string mostOverlap = ErrorOf([&] {
    ReadModel(NUnitsModel(R"({"type": "unit_groups", "count": 2, "group_size": 1, "overlap": )" +
                          most + R"(, "wrap": true})"),
              paths4);
  });
  ok &= Check(Contains(mostOverlap, "overlap " + most + " with wrap") &&
                Contains(mostOverlap, "at most 1"),
              "the largest overlap of 2 units with wrap is refused: " + mostOverlap);
  const std::string mostExtra = ErrorOf([&] {
    ReadModel(NUnitsModel(overlap2, "", withExtra(std::numeric_limits<int64_t>::max())), paths4);
  });
  ok &= Check(Contains(mostExtra, "extra_units " + most + " with wrap") &&
                Contains(mostExtra, "at most 1"),
              "the largest extra_units with wrap is refused: " + mostExtra);
  attempt("the largest overlap and extra_units without wrap", [&] {
    auto ir = ReadModel(NUnitsModel(partitioning(R"("group_size": 2, "overlap": )" + most),
                                    "",
                                    withExtra(std::numeric_limits<int64_t>::max())),
                        paths4);
    return CheckUnitsRead(*ir,
                          { { 0, 4 }, { 2, 2 } },
                          { { 0, 1, 2, 3 }, { 2, 3 } },
                          "f_values",
                          false,
                          "the largest overlap without wrap") &&
      CheckUnitsRead(*ir,
                     { { 0, 4 }, { 2, 2 } },
                     { { 0, 1, 2, 3 }, { 2, 3 } },
                     "f_extra",
                     true,
                     "the largest overlap and extra_units without wrap");
  });
  // A group of one unit each, the overlap cut to the units that follow.
  attempt("the largest overlap of single units without wrap", [&] {
    const std::string ones = partitioning(R"("group_size": 1, "overlap": )" + most);
    auto ir = ReadModel(NUnitsModel(ones), paths4);
    return CheckUnitsRead(*ir,
                          { { 0, 4 }, { 1, 3 }, { 2, 2 }, { 3, 1 } },
                          { { 0, 1, 2, 3 }, { 1, 2, 3 }, { 2, 3 }, { 3 } },
                          "f_values",
                          false,
                          "the largest overlap of single units without wrap");
  });

  // extra_units on a shared array is refused when the reader is built; on
  // an auto array that turns out shared, it is ignored.
  const std::string shared = ErrorOf([&] {
    fides::io::DataSetReader reader(NUnitsModel(overlap2,
                                                R"(,
        "bad": {"array_type": "basic", "data_source": "source", "variable": "one",
                "distribution": "shared", "extra_units": 1})"),
                                    fides::io::DataSetReader::DataModelInput::JSONString);
  });
  ok &= Check(Contains(shared, "coordinate_system array 'bad': extra_units is for a partitioned"),
              "extra_units on a shared array is refused: " + shared);
  attempt("extra_units on an auto array that is shared", [&] {
    auto ir = ReadModel(NUnitsModel(overlap2,
                                    R"(,
        "one_extra": {"array_type": "basic", "data_source": "source", "variable": "one",
                      "extra_units": 1})"),
                        paths4);
    const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
    bool same = parts.number_of_children() == 2;
    for (conduit::index_t p = 0; same && p < 2; ++p)
    {
      const conduit::Node& cs = parts[p]["coordinate_system"];
      same = ValuesOf(*ir, cs, "one_extra") == Expected({ 0 }, GeomValue) &&
        !cs.has_child("one_extra_units");
    }
    return Check(same, "extra_units on an auto array that turns out shared is ignored");
  });
  return ok;
}

/// The groups of a partitioning whose units do not divide evenly
/// (docs/dev/ir.md: count / group_size groups, the first count % groups of
/// which hold one more unit; each also holds the first overlap units of the
/// next, wrapped to unit 0 or cut at the end), with the values of the units
/// of a partitioned array, of an array with extra units and of a shared
/// array, with and without BLOCK_SELECTION.
bool TestRemainderGroups()
{
  bool ok = true;
  const std::string file5 = "custom-units-5.bp";
  const std::string file9 = "custom-units-9.bp";
  WriteNUnits(file5, 5);
  WriteNUnits(file9, 9);
  auto partitioning = [](const std::string& rest) {
    return R"({"type": "unit_groups",
               "count": {"source": "scalar", "data_source": "source", "variable": "nunits"}, )" +
      rest + "}";
  };
  const std::string extraField = R"(,
      {"name": "f_extra", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f",
                 "distribution": "partitioned", "extra_units": 1}})";
  struct Case
  {
    std::string Label;
    std::string File;
    std::string Partitioning;
    std::vector<std::pair<int64_t, int64_t>> Groups;
    std::vector<std::vector<size_t>> Units;
    std::vector<std::vector<size_t>> ExtraUnits;
  };
  const std::vector<Case> cases{
    { "5 units, groups of 2, overlap 1, wrap",
      file5,
      partitioning(R"("group_size": 2, "overlap": 1, "wrap": true)"),
      { { 0, 4 }, { 3, 3 } },
      { { 0, 1, 2, 3 }, { 3, 4, 0 } },
      { { 0, 1, 2, 3, 4 }, { 3, 4, 0, 1 } } },
    { "5 units, groups of 2, overlap 1, no wrap",
      file5,
      partitioning(R"("group_size": 2, "overlap": 1)"),
      { { 0, 4 }, { 3, 2 } },
      { { 0, 1, 2, 3 }, { 3, 4 } },
      { { 0, 1, 2, 3, 4 }, { 3, 4 } } },
    { "9 units, groups of 4",
      file9,
      partitioning(R"("group_size": 4)"),
      { { 0, 5 }, { 5, 4 } },
      { { 0, 1, 2, 3, 4 }, { 5, 6, 7, 8 } },
      { { 0, 1, 2, 3, 4, 5 }, { 5, 6, 7, 8 } } },
  };
  for (const auto& c : cases)
  {
    const Paths paths = { { "source", c.File } };
    try
    {
      const std::string model = NUnitsModel(c.Partitioning, "", extraField);
      auto ir = ReadModel(model, paths);
      ok &= CheckUnitsRead(*ir, c.Groups, c.Units, "f_values", false, c.Label);
      ok &= CheckUnitsRead(*ir, c.Groups, c.ExtraUnits, "f_extra", true, c.Label + ", extra");
      const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
      bool shared = parts.number_of_children() == 2;
      for (conduit::index_t p = 0; shared && p < 2; ++p)
      {
        const conduit::Node& cs = parts[p]["coordinate_system"];
        shared = ValuesOf(*ir, cs, "one_values") == Expected({ 0 }, GeomValue) &&
          !cs.has_child("one_values_units");
      }
      ok &= Check(shared, c.Label + ": the shared array in every partition");

      // Each group alone, and both in the other order.
      for (const std::vector<size_t>& ids :
           { std::vector<size_t>{ 1 }, std::vector<size_t>{ 0 }, std::vector<size_t>{ 1, 0 } })
      {
        fides::metadata::MetaData selections;
        selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>(ids));
        std::vector<std::pair<int64_t, int64_t>> groups;
        std::vector<std::vector<size_t>> units;
        std::vector<std::vector<size_t>> extra;
        std::string label = c.Label + ", BLOCK_SELECTION {";
        for (size_t id : ids)
        {
          groups.push_back(c.Groups[id]);
          units.push_back(c.Units[id]);
          extra.push_back(c.ExtraUnits[id]);
          label += " " + std::to_string(id);
        }
        label += " }";
        auto selected = ReadModel(model, paths, 0, selections);
        ok &= CheckUnitsRead(*selected, groups, units, "f_values", false, label) &&
          CheckUnitsRead(*selected, groups, extra, "f_extra", true, label + ", extra");
      }
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, c.Label + ": " + e.what());
    }
  }
  return ok;
}

/// A data set over a WriteNUnits file (data source "source") with
/// \c partitioning (left out when empty), a coordinate system \c coordinates,
/// a cell set \c cells and \c fields.
std::string RawModel(
  const std::string& partitioning,
  const std::string& coordinates,
  const std::string& cells = R"({"cell_set_type": "custom", "name": "test/units"})",
  const std::string& fields = "",
  const std::string& sources = R"({"name": "source", "filename_mode": "input"})")
{
  return R"({"m": {"data_sources": [)" + sources + "]," +
    (partitioning.empty() ? std::string() : R"("partitioning": )" + partitioning + ",") +
    R"("coordinate_system": {"array": )" + coordinates + R"(}, "cell_set": )" + cells +
    R"(, "fields": [)" + fields + "]}}";
}

/// Malformed data models are refused with a message that names the
/// problem: the partitioning, its count (read from the data too), custom
/// objects, distributed arrays, fields and cell sets.
bool TestMalformed()
{
  bool ok = true;
  const std::string file4 = "custom-units-4.bp";
  const std::string file5 = "custom-units-5.bp";
  const std::string file0 = "custom-units-0.bp";
  WriteNUnits(file4, 4);
  WriteNUnits(file5, 5);
  WriteNUnits(file0, 0);
  const std::string custom = R"({"array_type": "custom", "name": "test/units",
      "arrays": {"f_values": {"array_type": "basic", "data_source": "source", "variable": "f"}}})";
  auto withArray = [](const std::string& array) {
    return R"({"array_type": "custom", "name": "test/units", "arrays": {"a": )" + array + "}}";
  };
  auto withValue = [](const std::string& value) {
    return R"({"array_type": "custom", "name": "test/units", "values": {"v": )" + value + "}}";
  };
  const std::string units = R"({"type": "unit_groups", "count": 4})";
  auto counted = [](const std::string& count) {
    return R"({"type": "unit_groups", "count": )" + count + "}";
  };
  auto field = [](const std::string& rest) { return R"({"name": "f", )" + rest + "}"; };
  const std::string fArray =
    R"("array": {"array_type": "basic", "data_source": "source", "variable": "f"})";
  struct Case
  {
    std::string Label;
    std::string Model;
    std::string Expected;
    std::string File; // read from this file; empty: refused when built
  };
  const std::vector<Case> cases{
    // The partitioning.
    { "partitioning not an object", RawModel("4", custom), "partitioning must be an object", "" },
    { "partitioning type",
      RawModel(R"({"type": "groups", "count": 4})", custom),
      "partitioning: type must be \"unit_groups\"",
      "" },
    { "no count",
      RawModel(R"({"type": "unit_groups"})", custom),
      "partitioning: count (an integer or a value object) is required",
      "" },
    { "count 0", RawModel(counted("0"), custom), "partitioning: count must be positive", "" },
    { "count a string",
      RawModel(counted(R"("4")"), custom),
      "partitioning: count must be an integer or a value object",
      "" },
    { "group_size 0",
      RawModel(R"({"type": "unit_groups", "count": 4, "group_size": 0})", custom),
      "partitioning: group_size must be an integer >= 1 or \"all\"",
      "" },
    { "group_size a word",
      RawModel(R"({"type": "unit_groups", "count": 4, "group_size": "some"})", custom),
      "partitioning: group_size must be an integer >= 1 or \"all\"",
      "" },
    { "overlap -1",
      RawModel(R"({"type": "unit_groups", "count": 4, "overlap": -1})", custom),
      "partitioning: overlap must be an integer >= 0",
      "" },
    { "wrap a string",
      RawModel(R"({"type": "unit_groups", "count": 4, "wrap": "yes"})", custom),
      "partitioning: wrap must be a boolean",
      "" },
    { "partitioning with an unknown key",
      RawModel(R"({"type": "unit_groups", "count": 4, "overlp": 1})", custom),
      "partitioning: unknown key 'overlp'",
      "" },
    { "custom coordinate system with an unknown key",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "array": {}})"),
      "unknown key 'array' in a custom type",
      "" },
    { "custom cell set with an unknown key",
      RawModel(units, custom, R"({"cell_set_type": "custom", "name": "test/units", "value": {}})"),
      "cell_set: unknown key 'value' in a custom type",
      "" },
    { "number_of_blocks with an unknown key",
      RawModel(counted(R"({"source": "number_of_blocks", "data_source": "source",
                           "variable": "f", "step": 0})"),
               custom),
      "count from number_of_blocks has an unknown key 'step'",
      "" },
    { "number_of_blocks without a variable",
      RawModel(counted(R"({"source": "number_of_blocks", "data_source": "source"})"), custom),
      "count from number_of_blocks needs a data_source and a variable",
      "" },
    { "number_of_blocks of an unknown data source",
      RawModel(counted(R"({"source": "number_of_blocks", "data_source": "nope",
                           "variable": "f"})"),
               custom),
      "partitioning: count: data_source.nope was not found",
      "" },
    { "number_of_blocks static not a boolean",
      RawModel(counted(R"({"source": "number_of_blocks", "data_source": "source",
                           "variable": "f", "static": 1})"),
               custom),
      "partitioning: count: static must be a boolean",
      "" },
    // The count read from the data.
    { "count of a missing variable",
      RawModel(counted(R"({"source": "scalar", "data_source": "source",
                           "variable": "no_such_variable"})"),
               custom),
      "partitioning: the count value is empty",
      file4 },
    { "count 0 in the data",
      RawModel(counted(R"({"source": "scalar", "data_source": "source", "variable": "nunits"})"),
               custom),
      "partitioning: the count read from the data is 0; it must be positive",
      file0 },
    { "number_of_blocks of a missing variable",
      RawModel(counted(R"({"source": "number_of_blocks", "data_source": "source",
                           "variable": "no_such_variable"})"),
               custom),
      "the number of blocks of 'no_such_variable', which has none in the step read",
      file4 },
    // The largest count in one group with wrap: its units and one extra
    // unit cannot be counted. Refused when the extra units are checked,
    // before any unit is listed (which would allocate them all).
    { "extra_units 1 with the largest count",
      RawModel(R"({"type": "unit_groups", "count": 9223372036854775807, "group_size": "all",
                   "wrap": true})",
               withArray(R"({"array_type": "basic", "data_source": "source", "variable": "f",
                             "distribution": "partitioned", "extra_units": 1})")),
      "coordinate_system array 'a' ('f'): extra_units 1 with a group of 9223372036854775807 units "
      "makes more units than can be counted",
      file4 },
    // The same count without extra units: the array has no block for the
    // group's last unit, which is found without listing the units.
    { "the largest count for 4 blocks",
      RawModel(R"({"type": "unit_groups", "count": 9223372036854775807, "group_size": "all",
                   "wrap": true})",
               withArray(R"({"array_type": "basic", "data_source": "source", "variable": "f",
                             "distribution": "partitioned"})")),
      "coordinate_system array 'a' ('f') is partitioned, with a block for each unit: unit group "
      "0 reads up to unit 9223372036854775806, but there are only 4 blocks",
      file4 },
    // A group for each of them: more groups than can be listed.
    { "the largest count in groups of one",
      RawModel(R"({"type": "unit_groups", "count": 9223372036854775807})", custom),
      "partitioning: 9223372036854775807 unit groups are more than can be listed in memory",
      file4 },
    // Custom objects.
    { "custom type without a name",
      RawModel(units, R"({"array_type": "custom"})"),
      "coordinate_system: a custom type needs a name",
      "" },
    { "custom name /x",
      RawModel(units, R"({"array_type": "custom", "name": "/x"})"),
      "the custom type name '/x' must be namespaced",
      "" },
    { "custom name x/",
      RawModel(units, R"({"array_type": "custom", "name": "x/"})"),
      "the custom type name 'x/' must be namespaced",
      "" },
    { "custom arrays not an object",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": []})"),
      "coordinate_system: arrays must be an object",
      "" },
    { "custom array not an object",
      RawModel(units, withArray("1")),
      "coordinate_system array 'a' must be an array object",
      "" },
    { "custom array optional not a boolean",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "optional": "yes"})")),
      "coordinate_system array 'a': optional must be a boolean",
      "" },
    { "custom values not an object",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "values": [1]})"),
      "coordinate_system: values must be an object",
      "" },
    { "custom value null",
      RawModel(units, withValue("null")),
      "coordinate_system value 'v' must be a boolean, a number, a string or a value object",
      "" },
    { "custom value list",
      RawModel(units, withValue("[1, 2]")),
      "coordinate_system value 'v' must be a boolean, a number, a string or a value object",
      "" },
    { "custom value optional not a boolean",
      RawModel(units,
               withValue(R"({"source": "scalar", "data_source": "source", "variable": "nunits",
                             "optional": 1})")),
      "coordinate_system value 'v': optional must be a boolean",
      "" },
    { "custom value read empty",
      RawModel(units, withValue(R"({"source": "array", "values": []})")),
      "coordinate_system value 'v' is empty",
      file4 },
    // Names that would overwrite another child of the custom type's IR
    // node: its type, another array or value, an array's siblings.
    { "custom value named type",
      RawModel(units, R"({"array_type": "custom", "name": "example/mesh",
                          "values": {"type": "example/other"}})"),
      "coordinate_system value 'type': 'type' is reserved",
      "" },
    { "custom array named type",
      RawModel(units, R"({"array_type": "custom", "name": "example/mesh", "arrays": {
                  "type": {"array_type": "basic", "data_source": "source", "variable": "f"}}})"),
      "coordinate_system array 'type': 'type' is reserved",
      "" },
    { "custom cell set value named type",
      RawModel(units, custom, R"({"cell_set_type": "custom", "name": "example/cells",
                                  "values": {"type": 1}})"),
      "cell_set value 'type': 'type' is reserved",
      "" },
    { "field custom value named type",
      RawModel(units,
               custom,
               R"({"cell_set_type": "custom", "name": "test/units"})",
               field(R"("association": "points", )" + fArray +
                     R"(, "custom": {"name": "example/field", "values": {"type": "x/y"}})")),
      "field 'f' custom value 'type': 'type' is reserved",
      "" },
    { "custom array and value of one name",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "a": {"array_type": "basic", "data_source": "source", "variable": "f"}},
                  "values": {"a": 1}})"),
      "coordinate_system: the name 'a' is used twice (array 'a' and value 'a')",
      "" },
    { "custom value named as an array's units",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "a": {"array_type": "basic", "data_source": "source", "variable": "f"}},
                  "values": {"a_units": 1}})"),
      "coordinate_system value 'a_units': the name 'a_units' is reserved for array 'a' (basic)",
      "" },
    { "custom array named as an array's number of components",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "a": {"array_type": "basic", "data_source": "source", "variable": "f"},
                  "a_num_components": {"array_type": "basic", "data_source": "source",
                                       "variable": "f"}}})"),
      "coordinate_system array 'a_num_components': the name 'a_num_components' is reserved "
      "for array 'a' (basic)",
      "" },
    // Each kind of array writes its own names: a uniform one its type,
    // dims, origin, spacing and start, the others their axes.
    { "custom value named as a uniform array's dims",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "mesh": {"array_type": "uniform_point_coordinates",
                           "dimensions": {"source": "array", "values": [2, 2, 2]}}},
                  "values": {"mesh_dims": 1}})"),
      "coordinate_system value 'mesh_dims': the name 'mesh_dims' is reserved for array 'mesh' "
      "(uniform_point_coordinates)",
      "" },
    { "custom array named as a uniform array's type",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "mesh_type": {"array_type": "basic", "data_source": "source", "variable": "f"},
                  "mesh": {"array_type": "uniform_point_coordinates",
                           "dimensions": {"source": "array", "values": [2, 2, 2]}}}})"),
      "coordinate_system array 'mesh_type': the name 'mesh_type' is reserved for array 'mesh' "
      "(uniform_point_coordinates)",
      "" },
    { "custom value named as a cartesian product's axis",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "mesh": {"array_type": "cartesian_product",
                    "x_array": {"array_type": "basic", "data_source": "source", "variable": "f"},
                    "y_array": {"array_type": "basic", "data_source": "source", "variable": "f"},
                    "z_array": {"array_type": "basic", "data_source": "source", "variable": "f"}}},
                  "values": {"mesh_y_values": 1}})"),
      "coordinate_system value 'mesh_y_values': the name 'mesh_y_values' is reserved for array "
      "'mesh' (cartesian_product)",
      "" },
    { "custom value named as a composite array's number of components",
      RawModel(units, R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "mesh": {"array_type": "composite",
                    "x_array": {"array_type": "basic", "data_source": "source", "variable": "f"},
                    "y_array": {"array_type": "basic", "data_source": "source", "variable": "f"},
                    "z_array": {"array_type": "basic", "data_source": "source", "variable": "f"}}},
                  "values": {"mesh_z_values_num_components": 1}})"),
      "coordinate_system value 'mesh_z_values_num_components': the name "
      "'mesh_z_values_num_components' is reserved for array 'mesh' (composite)",
      "" },
    { "custom value named with a path",
      RawModel(units, R"({"array_type": "custom", "name": "test/units",
                          "values": {"type/x": 1}})"),
      "coordinate_system value 'type/x': a name is a path in the IR",
      "" },
    { "custom cell set without a name",
      RawModel(units, custom, R"({"cell_set_type": "custom"})"),
      "cell_set: a custom type needs a name",
      "" },
    { "custom arrays with different numbers of blocks",
      RawModel("",
               R"({"array_type": "custom", "name": "test/units", "arrays": {
                  "four": {"array_type": "basic", "data_source": "source", "variable": "f"},
                  "five": {"array_type": "basic", "data_source": "other", "variable": "f"}}})",
               R"({"cell_set_type": "custom", "name": "test/units"})",
               "",
               R"({"name": "source", "filename_mode": "input"},
                  {"name": "other", "filename_mode": "input"})"),
      "coordinate_system array 'four' has 4 blocks for 5 partitions: an array needs one block, "
      "or one per partition",
      file4 },
    // Distributed arrays.
    { "distribution unknown",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "distribution": "sometimes"})")),
      "coordinate_system array 'a': distribution must be \"auto\", \"shared\" or \"partitioned\"",
      "" },
    { "extra_units negative",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "extra_units": -1})")),
      "coordinate_system array 'a': extra_units must be an integer >= 0",
      "" },
    { "extra_units a string",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "extra_units": "1"})")),
      "coordinate_system array 'a': extra_units must be an integer >= 0",
      "" },
    { "is_vector unknown",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "is_vector": "maybe"})")),
      "Unrecognized value for is_vector: maybe",
      "" },
    { "is_vector a boolean",
      RawModel(units, withArray(R"({"array_type": "basic", "data_source": "source",
                                    "variable": "f", "is_vector": true})")),
      "coordinate_system array 'a': is_vector must be the string \"true\", \"false\" or "
      "\"auto\"",
      "" },
    // Fields and cell sets.
    { "field without an association",
      RawModel(
        units, custom, R"({"cell_set_type": "custom", "name": "test/units"})", field(fArray)),
      "must provide a valid association (points or cell_set)",
      "" },
    { "field without an array",
      RawModel(units,
               custom,
               R"({"cell_set_type": "custom", "name": "test/units"})",
               field(R"("association": "points")")),
      "must provide an array object",
      "" },
    { "field custom not an object",
      RawModel(units,
               custom,
               R"({"cell_set_type": "custom", "name": "test/units"})",
               field(R"("association": "points", )" + fArray + R"(, "custom": "test/f")")),
      "field 'f': custom must be an object",
      "" },
    { "field custom without a name",
      RawModel(units,
               custom,
               R"({"cell_set_type": "custom", "name": "test/units"})",
               field(R"("association": "points", )" + fArray + R"(, "custom": {})")),
      "field 'f' custom: a custom type needs a name",
      "" },
    { "partitioning next to datasets",
      R"({"m": {"data_sources": [{"name": "source", "filename_mode": "input"}],
                "partitioning": {"type": "unit_groups", "count": 4},
                "datasets": [{"name": "a", "coordinate_system": {"array": )" +
        custom + R"(}, "cell_set": {"cell_set_type": "custom", "name": "test/units"}}]}})",
      "Schema 'partitioning' must be inside each 'datasets' entry that uses it",
      "" },
    { "removed cell set type",
      RawModel("", custom, R"({"cell_set_type": "xgc"})"),
      "cell_set_type 'xgc' was removed: describe XGC, GTC and GX data with custom types",
      "" },
  };
  for (const auto& c : cases)
  {
    const std::string error = ErrorOf([&] {
      fides::io::DataSetReader reader(c.Model,
                                      fides::io::DataSetReader::DataModelInput::JSONString);
      if (!c.File.empty())
      {
        const Paths paths = { { "source", c.File }, { "other", file5 } };
        reader.ReadMetaData(paths);
        irtest::ReadStep(reader, paths, 0);
      }
    });
    ok &=
      Check(Contains(error, c.Expected),
            "malformed, " + c.Label + ": expected \"" + c.Expected + "\", got \"" + error + "\"");
  }
  return ok;
}

/// Arrays whose blocks do not fit the units are refused: an auto array with
/// neither one block nor one per unit (it is taken for shared, and reads as
/// several arrays), and a partitioned array with fewer blocks than units.
bool TestBlocksDoNotFitUnits()
{
  bool ok = true;
  const std::string file4 = "custom-units-4.bp";
  WriteNUnits(file4, 4);
  const Paths paths = { { "source", file4 } };
  auto model = [](const std::string& count, const std::string& distribution) {
    return RawModel(R"({"type": "unit_groups", "count": )" + count + "}",
                    R"({"array_type": "custom", "name": "test/units", "arrays": {
                        "f_values": {"array_type": "basic", "data_source": "source",
                                     "variable": "f")" +
                      distribution + "}}}");
  };
  // 4 blocks for 2 units.
  const std::string autoError = ErrorOf([&] { ReadModel(model("2", ""), paths); });
  ok &= Check(Contains(autoError,
                       "coordinate_system array 'f_values' ('f') is shared by every "
                       "partition and must read as one array, but it reads as 4"),
              "an auto array with 4 blocks for 2 units is refused: " + autoError);
  // 4 blocks for 5 units: the fifth unit's block does not exist.
  const std::string partitionedError =
    ErrorOf([&] { ReadModel(model("5", R"(, "distribution": "partitioned")"), paths); });
  ok &= Check(Contains(partitionedError,
                       "coordinate_system array 'f_values' ('f') is partitioned, with a block "
                       "for each unit: unit group 4 reads up to unit 4, but there are only 4 "
                       "blocks"),
              "a partitioned array with 4 blocks for 5 units is refused: " + partitionedError);
  return ok;
}

/// A static partitioned array is checked against the blocks of the step it
/// was first read from: step by step, a later step that writes the variable
/// with fewer blocks does not refuse a unit group already read, which keeps
/// the values of the first step. A group that was not read before is read
/// from the later step, and refused when its unit has no block there.
bool TestStaticBlocksOfFirstRead()
{
  bool ok = true;
  const std::string file = "custom-static-blocks.bp";
  const std::vector<size_t> blocksOfStep{ 4, 2 };
  {
    std::error_code ec;
    std::filesystem::remove_all(file, ec);
    adios2::ADIOS adios;
    auto io = adios.DeclareIO("write-static-blocks");
    io.SetEngine("BP5");
    auto geom = io.DefineVariable<double>("geom", {}, {}, { NumPoints });
    auto writer = io.Open(file, adios2::Mode::Write);
    for (size_t step = 0; step < blocksOfStep.size(); ++step)
    {
      writer.BeginStep();
      for (size_t unit = 0; unit < blocksOfStep[step]; ++unit)
      {
        std::vector<double> values(NumPoints);
        for (size_t i = 0; i < NumPoints; ++i)
        {
          values[i] = step == 0 ? GeomValue(unit, i) : -1.0;
        }
        writer.Put(geom, values.data(), adios2::Mode::Sync);
      }
      writer.EndStep();
    }
    writer.Close();
  }
  const Paths paths = { { "source", file } };
  const std::string model = RawModel(R"({"type": "unit_groups", "count": 4})",
                                     R"({"array_type": "custom", "name": "test/units", "arrays": {
                 "geom_values": {"array_type": "basic", "data_source": "source",
                                 "variable": "geom", "static": true,
                                 "distribution": "partitioned"}}})");
  auto group = [](size_t id) {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::BLOCK_SELECTION(),
                   fides::metadata::Vector<size_t>(std::vector<size_t>{ id }));
    return selections;
  };
  // Whether partition \c p of the item read holds the step-0 values of
  // \c unit.
  auto holdsUnit = [](const fides::OutputBuilder& ir, conduit::index_t p, size_t unit) {
    const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
    return p < parts.number_of_children() &&
      ValuesOf(ir, parts[p]["coordinate_system"], "geom_values") == Expected({ unit }, GeomValue);
  };
  using Reader = fides::io::DataSetReader;
  try
  {
    // Every group in the first step, the one of unit 3 again in the second.
    Reader reader(model, Reader::DataModelInput::JSONString);
    if (!Check(reader.PrepareNextStep(paths) == fides::StepStatus::OK, "static blocks: step 0"))
    {
      return false;
    }
    auto first = reader.ReadDataSet(paths, fides::metadata::MetaData());
    for (size_t unit = 0; unit < 4; ++unit)
    {
      ok &= Check(holdsUnit(*first, static_cast<conduit::index_t>(unit), unit),
                  "static blocks: step 0, unit " + std::to_string(unit));
    }
    if (!Check(reader.PrepareNextStep(paths) == fides::StepStatus::OK, "static blocks: step 1"))
    {
      return false;
    }
    const std::string cachedError = ErrorOf([&] {
      auto second = reader.ReadDataSet(paths, group(3));
      ok &= Check(irtest::Partitions(FirstItem(*second)).number_of_children() == 1 &&
                    holdsUnit(*second, 0, 3),
                  "static blocks: step 1, unit 3 keeps the values of step 0");
    });
    ok &= Check(cachedError.empty(),
                "static blocks: step 1, unit 3 is read from the cache: " + cachedError);

    // Only the group of unit 3 in the first step: the one of unit 2 is read
    // from the second, which has no block for it.
    Reader partial(model, Reader::DataModelInput::JSONString);
    if (!Check(partial.PrepareNextStep(paths) == fides::StepStatus::OK,
               "static blocks, one group: step 0"))
    {
      return false;
    }
    auto one = partial.ReadDataSet(paths, group(3));
    ok &= Check(holdsUnit(*one, 0, 3), "static blocks, one group: step 0, unit 3");
    if (!Check(partial.PrepareNextStep(paths) == fides::StepStatus::OK,
               "static blocks, one group: step 1"))
    {
      return false;
    }
    const std::string missingError = ErrorOf([&] { partial.ReadDataSet(paths, group(2)); });
    ok &= Check(Contains(missingError, "block 2"),
                "static blocks, one group: step 1, unit 2 has no block: " + missingError);
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("static blocks: ") + e.what());
  }
  return ok;
}

/// A field's custom block on the IR with a partitioning: its shared and
/// partitioned arrays (with their units) and its values, per partition, next
/// to the field's values; GetCustomTypes lists its type.
bool TestFieldCustomBlock()
{
  bool ok = true;
  const std::string file4 = "custom-units-4.bp";
  WriteNUnits(file4, 4);
  const std::string model = NUnitsModel(R"({"type": "unit_groups",
      "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
      "group_size": 2, "overlap": 1, "wrap": true})",
                                        "",
                                        R"(,
      {"name": "g", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f"},
       "custom": {"name": "test/field",
                  "arrays": {"shared": {"array_type": "basic", "data_source": "source",
                                        "variable": "one"},
                             "part": {"array_type": "basic", "data_source": "source",
                                      "variable": "f", "distribution": "partitioned",
                                      "extra_units": 1}},
                  "values": {"k": 3, "label": "g",
                             "n": {"source": "scalar", "data_source": "source",
                                   "variable": "nunits"}}}})");
  try
  {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    ok &= Check(reader.GetCustomTypes() == std::set<std::string>{ "test/field", "test/units" },
                "field custom block: GetCustomTypes lists its type");
    const Paths paths = { { "source", file4 } };
    reader.ReadMetaData(paths);
    auto ir = irtest::ReadStep(reader, paths, 0);
    const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
    if (!Check(parts.number_of_children() == 2, "field custom block: two partitions"))
    {
      return false;
    }
    const std::vector<std::vector<size_t>> units{ { 0, 1, 2 }, { 2, 3, 0 } };
    const std::vector<std::vector<size_t>> withExtra{ { 0, 1, 2, 3 }, { 2, 3, 0, 1 } };
    const auto f = [](size_t unit, size_t i) { return FValue(0, unit, i); };
    for (conduit::index_t p = 0; p < 2; ++p)
    {
      const std::string where = "field custom block, partition " + std::to_string(p);
      const conduit::Node* g = irtest::FindField(parts[p], "g");
      if (!Check(g && g->has_child("custom"), where + ": the field has its custom block"))
      {
        ok = false;
        continue;
      }
      const conduit::Node& custom = (*g)["custom"];
      ok &= Check(ValuesOf(*ir, *g, "values") == Expected(units[static_cast<size_t>(p)], f),
                  where + ": the field's own values");
      ok &= Check(custom["type"].as_string() == "test/field", where + ": the type");
      ok &= Check(ValuesOf(*ir, custom, "shared") == Expected({ 0 }, GeomValue) &&
                    !custom.has_child("shared_units"),
                  where + ": the shared array");
      ok &= Check(ValuesOf(*ir, custom, "part") == Expected(withExtra[static_cast<size_t>(p)], f) &&
                    custom["part_units/start"].to_int64() == 2 * p &&
                    custom["part_units/count"].to_int64() == 4,
                  where + ": the partitioned array, with its units");
      ok &= Check(custom["k"].to_int64() == 3 && custom["label"].as_string() == "g" &&
                    custom["n"].to_int64() == 4,
                  where + ": the values");
    }
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("field custom block: ") + e.what());
  }
  return ok;
}

/// A count of 1 makes a single group, which records no overlap whatever the
/// data model says: an auto array with its one block is partitioned, and
/// with wrap an extra unit closes the ring on unit 0. A count read from an
/// array variable reads like one from a scalar.
bool TestCountEdges()
{
  bool ok = true;
  const std::string file1 = "custom-units-1.bp";
  const std::string file4 = "custom-units-4.bp";
  WriteNUnits(file1, 1);
  WriteNUnits(file4, 4);
  const std::string extraField = R"(,
      {"name": "f_extra", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f",
                 "distribution": "partitioned", "extra_units": 1}})";
  try
  {
    auto ir = ReadModel(NUnitsModel(R"({"type": "unit_groups",
        "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
        "group_size": 2, "overlap": 1, "wrap": true})",
                                    "",
                                    extraField),
                        { { "source", file1 } });
    ok &= CheckUnitsRead(*ir, { { 0, 1 } }, { { 0 } }, "f_values", false, "count 1") &&
      CheckUnitsRead(*ir, { { 0, 1 } }, { { 0, 0 } }, "f_extra", true, "count 1, extra unit");
    const conduit::Node& part = irtest::Partitions(FirstItem(*ir))[0];
    const conduit::Node& cs = part["coordinate_system"];
    ok &= Check(part["units/total"].to_int64() == 1 && part["units/partitions"].to_int64() == 1 &&
                  part["units/overlap"].to_int64() == 0 && part["units/wrap"].to_int64() == 1,
                "count 1: a single group, without overlap");
    ok &= Check(ValuesOf(*ir, cs, "one_values") == Expected({ 0 }, GeomValue) &&
                  cs["one_values_units/start"].to_int64() == 0 &&
                  cs["one_values_units/count"].to_int64() == 1,
                "count 1: an auto array of one block is partitioned");
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("count 1: ") + e.what());
  }
  try
  {
    auto ir = ReadModel(NUnitsModel(R"({"type": "unit_groups",
        "count": {"source": "array_variable", "data_source": "source",
                  "variable": "nunits_array"},
        "group_size": 2})"),
                        { { "source", file4 } });
    ok &= CheckUnitsRead(*ir,
                         { { 0, 2 }, { 2, 2 } },
                         { { 0, 1 }, { 2, 3 } },
                         "f_values",
                         false,
                         "count from an array variable");
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("count from an array variable: ") + e.what());
  }
  return ok;
}

/// The value of component \c c of point \c i of unit \c unit of "vec".
double VecValue(size_t unit, size_t i, size_t c)
{
  return 100.0 * static_cast<double>(unit) + 10.0 * static_cast<double>(i) + static_cast<double>(c);
}

/// A partitioned array whose blocks are NumPoints x 3 reads, like a shared
/// one, with the components "is_vector" gives a block: "true" and "auto" (a
/// 2-D block, also the default when it is left out) give 3, "false" gives
/// scalars. As a field and as a custom array.
bool TestPartitionedComponents()
{
  bool ok = true;
  const std::string filename = "custom-units-vector.bp";
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
    adios2::ADIOS adios;
    auto io = adios.DeclareIO("write-vector");
    io.SetEngine("BP5");
    auto nunits = io.DefineVariable<std::int32_t>("nunits");
    auto vec = io.DefineVariable<double>("vec", {}, {}, { NumPoints, 3 });
    auto one = io.DefineVariable<double>("one", {}, {}, { NumPoints, 3 });
    auto writer = io.Open(filename, adios2::Mode::Write);
    writer.BeginStep();
    writer.Put(nunits, static_cast<std::int32_t>(NumUnits), adios2::Mode::Sync);
    for (size_t unit = 0; unit < NumUnits; ++unit)
    {
      std::vector<double> values;
      for (size_t i = 0; i < NumPoints; ++i)
      {
        for (size_t c = 0; c < 3; ++c)
        {
          values.push_back(VecValue(unit, i, c));
        }
      }
      writer.Put(vec, values.data(), adios2::Mode::Sync);
      if (unit == 0)
      {
        writer.Put(one, values.data(), adios2::Mode::Sync);
      }
    }
    writer.EndStep();
    writer.Close();
  }
  auto array = [](const std::string& variable, const std::string& options) {
    return R"({"array_type": "basic", "data_source": "source", "variable": ")" + variable + R"(")" +
      options + "}";
  };
  const std::string model = R"({"vector": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                     "group_size": 2, "overlap": 1, "wrap": true},
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/units",
      "arrays": {"vec_true": )" +
    array("vec", R"(, "is_vector": "true")") + R"(,
                 "vec_auto": )" +
    array("vec", R"(, "is_vector": "auto", "distribution": "partitioned")") + R"(,
                 "vec_false": )" +
    array("vec", R"(, "is_vector": "false")") + R"(,
                 "vec_default": )" +
    array("vec", "") + R"(,
                 "vec_static": )" +
    array("vec", R"(, "is_vector": "true", "static": true)") + R"(,
                 "one_shared": )" +
    array("one", R"(, "is_vector": "auto")") + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/units"},
    "fields": [{"name": "vec", "association": "points",
                "array": )" +
    array("vec", R"(, "is_vector": "auto")") + R"(},
               {"name": "vec_scalars", "association": "points",
                "array": )" +
    array("vec", R"(, "is_vector": "false")") + R"(}]}})";

  const std::vector<std::vector<size_t>> units{ { 0, 1, 2 }, { 2, 3, 0 } };
  try
  {
    auto ir = ReadModel(model, { { "source", filename } });
    const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
    if (!Check(parts.number_of_children() == 2, "components: two partitions"))
    {
      return false;
    }
    for (conduit::index_t p = 0; p < 2; ++p)
    {
      std::vector<double> expected;
      for (size_t unit : units[static_cast<size_t>(p)])
      {
        for (size_t i = 0; i < NumPoints; ++i)
        {
          for (size_t c = 0; c < 3; ++c)
          {
            expected.push_back(VecValue(unit, i, c));
          }
        }
      }
      const std::string where = "components, partition " + std::to_string(p);
      const conduit::Node& cs = parts[p]["coordinate_system"];
      auto hasComponents = [&](const conduit::Node& node, const std::string& key, int n) {
        const fides::Buffer b = fides::BufferFromNode(*ir, node, key);
        return b.NumComponents == n && b.NumValues * static_cast<size_t>(n) == expected.size() &&
          irtest::AsDoubles(b) == expected;
      };
      ok &= Check(hasComponents(cs, "vec_true", 3) && cs["vec_true_num_components"].to_int() == 3,
                  where + ": is_vector true, 3 components");
      ok &= Check(hasComponents(cs, "vec_auto", 3), where + ": is_vector auto, 3 components");
      ok &= Check(hasComponents(cs, "vec_false", 1) && !cs.has_child("vec_false_num_components"),
                  where + ": is_vector false, scalars");
      ok &=
        Check(hasComponents(cs, "vec_default", 3), where + ": no is_vector (auto), 3 components");
      ok &= Check(hasComponents(cs, "vec_static", 3), where + ": static, 3 components");
      const fides::Buffer shared = fides::BufferFromNode(*ir, cs, "one_shared");
      ok &= Check(shared.NumComponents == 3 && shared.NumValues == NumPoints,
                  where + ": a shared array of one 2-D block, 3 components");
      const conduit::Node* vecField = irtest::FindField(parts[p], "vec");
      const conduit::Node* scalarField = irtest::FindField(parts[p], "vec_scalars");
      ok &= Check(vecField && hasComponents(*vecField, "values", 3) &&
                    (*vecField)["values_num_components"].to_int() == 3,
                  where + ": a partitioned vector field");
      ok &= Check(scalarField && hasComponents(*scalarField, "values", 1),
                  where + ": a partitioned scalar field");
    }
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("components: ") + e.what());
  }
  return ok;
}

/// A custom type's values are one set for the whole read, bound in every
/// partition: with a partitioning, BLOCK_SELECTION selects unit groups, and
/// a value read from an array does not take them for ADIOS blocks.
bool TestValuesIgnoreBlockSelection()
{
  bool ok = true;
  WriteSparse("BP5");
  const std::string model = SparseModel("", R"(,
        "params": {"source": "array_variable", "data_source": "source", "variable": "params"},
        "params_dims": {"source": "variable_dimensions", "data_source": "source",
                        "variable": "params"})");
  const Paths paths = { { "source", SparseFile } };
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  reader.ReadMetaData(paths);
  // Group 1 is the second partition; "params" has a single ADIOS block.
  fides::metadata::MetaData second;
  second.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
  for (size_t step : { 2, 1 })
  {
    const std::string label = "values and BLOCK_SELECTION, step " + std::to_string(step);
    try
    {
      auto ir = irtest::ReadStep(reader, paths, step, second);
      const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
      if (!Check(parts.number_of_children() == 1, label + ": one partition"))
      {
        ok = false;
        continue;
      }
      const conduit::Node& cs = parts[0]["coordinate_system"];
      const conduit::Node& values = cs["params"];
      const conduit::Node& dims = cs["params_dims"];
      ok &= Check(parts[0]["units/start"].to_int64() == 2 && values.dtype().is_float64() &&
                    values.dtype().number_of_elements() == 2 &&
                    values.as_float64_ptr()[0] == static_cast<double>(step) &&
                    values.as_float64_ptr()[1] == 0.5 && dims.to_int64() == 2,
                  label + ": the values of the step's only block");
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, label + ": " + e.what());
    }
  }
  return ok;
}

/// An ADIOS group of the groups file: its name and number of units. The
/// values of its arrays are those of the units file plus \c Offset, so that
/// a value read from another group shows.
struct UnitGroup
{
  std::string Name;
  size_t Units;
  double Offset;
};

const std::string GroupsFile = "custom-units-groups.bp";

const std::vector<UnitGroup>& UnitGroups()
{
  static const std::vector<UnitGroup> groups{ { "a", 4, 0.0 }, { "b", 2, 50000.0 } };
  return groups;
}

const UnitGroup& GroupNamed(const std::string& name)
{
  for (const auto& group : UnitGroups())
  {
    if (group.Name == name)
    {
      return group;
    }
  }
  throw std::runtime_error("no unit group " + name);
}

/// Writes \c NumSteps steps of the groups of UnitGroups(), each with its own
/// unit count: under "<group>/", "nunits" and "f" (one block per unit) in
/// every step, and "geom" (one block per unit) and "conn" in the first step
/// only. Also a group "plain" of an ordinary data set: "points" (three 3D
/// points) and "conn" in the first step, and "f" (three values) in every
/// step.
void WriteGroups()
{
  std::error_code ec;
  std::filesystem::remove_all(GroupsFile, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write-groups");
  io.SetEngine("BP5");
  for (const auto& group : UnitGroups())
  {
    io.DefineVariable<std::int32_t>(group.Name + "/nunits");
    io.DefineVariable<double>(group.Name + "/f", {}, {}, { NumPoints });
    io.DefineVariable<double>(group.Name + "/geom", {}, {}, { NumPoints });
    io.DefineVariable<std::int64_t>(group.Name + "/conn", {}, {}, { 3 });
  }
  auto points = io.DefineVariable<double>("plain/points", {}, {}, { NumPoints, 3 });
  auto plainConn = io.DefineVariable<std::int64_t>("plain/conn", {}, {}, { 3 });
  auto plainF = io.DefineVariable<double>("plain/f", {}, {}, { NumPoints });
  auto writer = io.Open(GroupsFile, adios2::Mode::Write);
  const std::vector<std::int64_t> conn{ 0, 1, 2 };
  for (size_t step = 0; step < NumSteps; ++step)
  {
    writer.BeginStep();
    for (const auto& group : UnitGroups())
    {
      writer.Put(io.InquireVariable<std::int32_t>(group.Name + "/nunits"),
                 static_cast<std::int32_t>(group.Units),
                 adios2::Mode::Sync);
      for (size_t unit = 0; unit < group.Units; ++unit)
      {
        std::vector<double> f(NumPoints);
        std::vector<double> geom(NumPoints);
        for (size_t i = 0; i < NumPoints; ++i)
        {
          f[i] = FValue(step, unit, i) + group.Offset;
          geom[i] = GeomValue(unit, i) + group.Offset;
        }
        writer.Put(io.InquireVariable<double>(group.Name + "/f"), f.data(), adios2::Mode::Sync);
        if (step == 0)
        {
          writer.Put(
            io.InquireVariable<double>(group.Name + "/geom"), geom.data(), adios2::Mode::Sync);
        }
      }
      if (step == 0)
      {
        writer.Put(
          io.InquireVariable<std::int64_t>(group.Name + "/conn"), conn.data(), adios2::Mode::Sync);
      }
    }
    std::vector<double> f(NumPoints);
    for (size_t i = 0; i < NumPoints; ++i)
    {
      f[i] = FValue(step, 0, i);
    }
    writer.Put(plainF, f.data(), adios2::Mode::Sync);
    if (step == 0)
    {
      const std::vector<double> xyz{ 0, 0, 0, 1, 0, 0, 0, 1, 0 };
      writer.Put(points, xyz.data(), adios2::Mode::Sync);
      writer.Put(plainConn, conn.data(), adios2::Mode::Sync);
    }
    writer.EndStep();
  }
  writer.Close();
}

/// A data set body over a group of the groups file: one partition per unit
/// (wrapped), a custom coordinate system \c name with the static "geom"
/// (partitioned, auto) and the count and \c label as values, a custom cell
/// set \c name with the static "conn", and the fields "f" (auto) and "f_next"
/// (partitioned, with the next unit).
std::string GroupBody(const std::string& name, const std::string& label)
{
  return R"(
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                     "wrap": true},
    "coordinate_system": {"array": {"array_type": "custom", "name": ")" +
    name + R"(",
      "arrays": {"geom_values": {"array_type": "basic", "data_source": "source",
                                 "variable": "geom", "static": true}},
      "values": {"count": {"source": "scalar", "data_source": "source", "variable": "nunits"},
                 "label": ")" +
    label + R"("}}},
    "cell_set": {"cell_set_type": "custom", "name": ")" +
    name + R"(",
      "arrays": {"connectivity": {"array_type": "basic", "data_source": "source",
                                  "variable": "conn", "static": true}}},
    "fields": [
      {"name": "f", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f"}},
      {"name": "f_next", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f",
                 "distribution": "partitioned", "extra_units": 1}}
    ])";
}

/// Checks an item read from step \c step of group \c group with the custom
/// type \c name and value \c label: one partition per unit of \c units.
bool CheckGroupItem(const fides::OutputBuilder& ir,
                    const conduit::Node& item,
                    const UnitGroup& group,
                    size_t step,
                    const std::vector<size_t>& units,
                    const std::string& name,
                    const std::string& label,
                    const std::string& where)
{
  const conduit::Node& parts = irtest::Partitions(item);
  if (!Check(parts.number_of_children() == static_cast<conduit::index_t>(units.size()),
             where + ": " + std::to_string(units.size()) + " partitions, not " +
               std::to_string(parts.number_of_children())))
  {
    return false;
  }
  const auto total = static_cast<conduit::int64>(group.Units);
  const double offset = group.Offset;
  const auto f = [step, offset](size_t u, size_t i) { return FValue(step, u, i) + offset; };
  const auto geom = [offset](size_t u, size_t i) { return GeomValue(u, i) + offset; };
  bool ok = true;
  for (size_t p = 0; p < units.size(); ++p)
  {
    const conduit::Node& part = parts[static_cast<conduit::index_t>(p)];
    const size_t unit = units[p];
    const size_t next = (unit + 1) % group.Units;
    const auto start = static_cast<conduit::int64>(unit);
    const conduit::Node& cs = part["coordinate_system"];
    const conduit::Node* fField = irtest::FindField(part, "f");
    const conduit::Node* nextField = irtest::FindField(part, "f_next");
    const std::string at = where + ", partition " + std::to_string(p);
    ok &= Check(part["units/start"].to_int64() == start && part["units/count"].to_int64() == 1 &&
                  part["units/total"].to_int64() == total &&
                  part["units/partitions"].to_int64() == total,
                at + ": units");
    ok &= Check(cs["type"].as_string() == name && cs["count"].to_int64() == total &&
                  cs["label"].as_string() == label && part["cell_set/type"].as_string() == name,
                at + ": the custom nodes");
    ok &= Check(ValuesOf(ir, cs, "geom_values") == Expected({ unit }, geom) &&
                  cs["geom_values_units/start"].to_int64() == start &&
                  ValuesOf(ir, part["cell_set"], "connectivity").size() == 3,
                at + ": the static arrays");
    ok &= Check(fField && ValuesOf(ir, *fField, "values") == Expected({ unit }, f) &&
                  (*fField)["values_units/start"].to_int64() == start,
                at + ": f of the step");
    ok &= Check(nextField && ValuesOf(ir, *nextField, "values") == Expected({ unit, next }, f) &&
                  (*nextField)["values_units/start"].to_int64() == start &&
                  (*nextField)["values_units/count"].to_int64() == 2,
                at + ": f with the next unit");
  }
  return ok;
}

/// All units 0..n-1 of \c group.
std::vector<size_t> AllUnits(const UnitGroup& group)
{
  std::vector<size_t> units(group.Units);
  for (size_t u = 0; u < group.Units; ++u)
  {
    units[u] = u;
  }
  return units;
}

/// A single-data-set schema with a partitioning over a file whose groups
/// have different unit counts: the count is read in the group read, whether
/// the groups are read as items or one is selected with GROUP_SELECTION.
bool TestGroups()
{
  bool ok = true;
  const Paths paths = { { "source", GroupsFile } };
  const std::string model = R"({"groups": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],)" +
    GroupBody("test/units", "group") + "}}";
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  for (const auto& group : UnitGroups())
  {
    const auto metaData = reader.ReadMetaData(paths, group.Name);
    ok &=
      Check(metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems ==
              group.Units,
            "groups: NUMBER_OF_BLOCKS of group " + group.Name);
  }
  // Without a group there is no count, as there is no variable: no blocks,
  // as for a data model without a partitioning.
  const std::string noGroup = ErrorOf([&] {
    const auto metaData = reader.ReadMetaData(paths);
    ok &=
      Check(metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems == 0,
            "groups: NUMBER_OF_BLOCKS without a group is 0");
  });
  ok &= Check(noGroup.empty(), "groups: ReadMetaData without a group does not throw: " + noGroup);
  for (size_t step : { 1, 0 })
  {
    const std::string where = "groups, step " + std::to_string(step);
    try
    {
      // Every group, as an item each.
      auto ir = irtest::ReadStep(reader, paths, step);
      for (const auto& group : UnitGroups())
      {
        const conduit::Node* item = irtest::FindItem(*ir, group.Name);
        ok &= Check(item != nullptr, where + ": an item for group " + group.Name) &&
          CheckGroupItem(*ir,
                         *item,
                         group,
                         step,
                         AllUnits(group),
                         "test/units",
                         "group",
                         where + ", item " + group.Name);
      }
      // One group, selected.
      for (const auto& group : UnitGroups())
      {
        fides::metadata::MetaData selections;
        selections.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(group.Name));
        auto one = irtest::ReadStep(reader, paths, step, selections);
        ok &= CheckGroupItem(*one,
                             FirstItem(*one),
                             group,
                             step,
                             AllUnits(group),
                             "test/units",
                             "group",
                             where + ", GROUP_SELECTION " + group.Name);
      }
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, where + ": " + e.what());
    }
  }
  return ok;
}

/// A collection of the groups file: items "a" and "b" with a partitioning
/// and their own custom types, and "plain", an ordinary data set.
std::string CollectionModel()
{
  return R"({"collection": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "datasets": [
      {"name": "a", )" +
    GroupBody("test/a", "item a") + R"(},
      {"name": "b", )" +
    GroupBody("test/b", "item b") + R"(},
      {"name": "plain",
       "coordinate_system": {"array": {"array_type": "basic", "data_source": "source",
                                       "variable": "points", "is_vector": "true",
                                       "static": true}},
       "cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                    "data_source": "source", "variable": "conn", "static": true},
       "fields": [{"name": "f", "association": "points",
                   "array": {"array_type": "basic", "data_source": "source",
                             "variable": "f"}}]}
    ]}})";
}

/// Checks the items of a collection read from step \c step: \c units are the
/// units read of each partitioned item (an item left out is not checked),
/// and "plain", when read, is its one triangle with the step's "f".
bool CheckCollection(const fides::OutputBuilder& ir,
                     size_t step,
                     const std::map<std::string, std::vector<size_t>>& units,
                     bool plain,
                     const std::string& where)
{
  bool ok = Check(irtest::Items(ir).number_of_children() ==
                    static_cast<conduit::index_t>(units.size() + (plain ? 1 : 0)),
                  where + ": the items read");
  for (const auto& entry : units)
  {
    const conduit::Node* item = irtest::FindItem(ir, entry.first);
    if (!Check(item != nullptr, where + ": item " + entry.first))
    {
      ok = false;
      continue;
    }
    ok &= CheckGroupItem(ir,
                         *item,
                         GroupNamed(entry.first),
                         step,
                         entry.second,
                         "test/" + entry.first,
                         "item " + entry.first,
                         where + ", item " + entry.first);
  }
  if (plain)
  {
    const conduit::Node* item = irtest::FindItem(ir, "plain");
    const conduit::Node* part = nullptr;
    if (item && irtest::Partitions(*item).number_of_children() == 1)
    {
      part = &irtest::Partitions(*item)[0];
    }
    const conduit::Node* f = part ? irtest::FindField(*part, "f") : nullptr;
    ok &= Check(part && !part->has_child("units") && irtest::NumberOfPoints(ir, *part) == 3 &&
                  irtest::NumberOfCells(ir, *part) == 1 && f &&
                  ValuesOf(ir, *f, "values") ==
                    Expected({ 0 }, [step](size_t u, size_t i) { return FValue(step, u, i); }),
                where + ": the ordinary item");
  }
  return ok;
}

/// Custom types and partitionings in the items of a datasets[] collection,
/// next to an ordinary item: each item reads its own count, custom types and
/// values under its name, and block selections apply per item.
bool TestCollection()
{
  bool ok = true;
  const Paths paths = { { "source", GroupsFile } };
  using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;
  const auto a = AllUnits(GroupNamed("a"));
  const auto b = AllUnits(GroupNamed("b"));
  fides::io::DataSetReader reader(CollectionModel(),
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  ok &= Check(reader.GetCustomTypes() == std::set<std::string>{ "test/a", "test/b" },
              "collection: GetCustomTypes lists the types of every item");
  reader.ReadMetaData(paths);
  for (const auto& expected :
       std::vector<std::pair<std::string, size_t>>{ { "a", 4 }, { "b", 2 }, { "plain", 1 } })
  {
    const auto metaData = reader.ReadMetaData(paths, expected.first);
    ok &=
      Check(metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems ==
              expected.second,
            "collection: NUMBER_OF_BLOCKS of item " + expected.first);
  }

  auto attempt = [&ok](const std::string& where, const std::function<bool()>& check) {
    try
    {
      ok &= check();
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, where + ": " + e.what());
    }
  };
  // Step 1 first: the static arrays are only in step 0.
  for (size_t step : { 1, 0, 1 })
  {
    const std::string where = "collection, step " + std::to_string(step);
    attempt(where, [&] {
      return CheckCollection(
        *irtest::ReadStep(reader, paths, step), step, { { "a", a }, { "b", b } }, true, where);
    });
  }

  attempt("collection, a block selection per item", [&] {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::DATASET_BLOCK_SELECTION(),
                   BlockMap({ { "a", { 3, 1 } }, { "b", { 1 } } }));
    return CheckCollection(*irtest::ReadStep(reader, paths, 1, selections),
                           1,
                           { { "a", { 3, 1 } }, { "b", { 1 } } },
                           true,
                           "collection, a block selection per item");
  });
  attempt("collection, a block selection for one item", [&] {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::DATASET_BLOCK_SELECTION(), BlockMap({ { "a", { 2 } } }));
    return CheckCollection(*irtest::ReadStep(reader, paths, 1, selections),
                           1,
                           { { "a", { 2 } }, { "b", b } },
                           true,
                           "collection, a block selection for one item");
  });
  attempt("collection, a shared block selection", [&] {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1, 0 }));
    fides::metadata::Vector<fides::metadata::String> items;
    items.Data = { fides::metadata::String("a"), fides::metadata::String("b") };
    selections.Set(fides::keys::DATASET_SELECTION(), items);
    return CheckCollection(*irtest::ReadStep(reader, paths, 1, selections),
                           1,
                           { { "a", { 1, 0 } }, { "b", { 1, 0 } } },
                           false,
                           "collection, a shared block selection");
  });

  // A unit group that item "b" does not have: refused, naming the item.
  fides::metadata::MetaData outOfRange;
  outOfRange.Set(fides::keys::DATASET_BLOCK_SELECTION(),
                 BlockMap({ { "a", { 3 } }, { "b", { 2 } } }));
  const std::string error = ErrorOf([&] { irtest::ReadStep(reader, paths, 1, outOfRange); });
  ok &=
    Check(Contains(error, "BLOCK_SELECTION has block 2") && Contains(error, "'b'") &&
            Contains(error, "2 groups"),
          "collection: a unit group an item does not have is refused, naming the item: " + error);
  // The reader stays usable, and the items read right after the refusal.
  attempt("collection, after a refused read", [&] {
    return CheckCollection(*irtest::ReadStep(reader, paths, 0),
                           0,
                           { { "a", a }, { "b", b } },
                           true,
                           "collection, after a refused read");
  });

  // Step by step.
  fides::io::DataSetReader stepper(CollectionModel(),
                                   fides::io::DataSetReader::DataModelInput::JSONString);
  for (size_t step = 0; step < NumSteps; ++step)
  {
    const std::string where = "collection, step by step, step " + std::to_string(step);
    if (!Check(stepper.PrepareNextStep(paths) == fides::StepStatus::OK, where))
    {
      return false;
    }
    try
    {
      ok &= CheckCollection(*stepper.ReadDataSet(paths, fides::metadata::MetaData()),
                            step,
                            { { "a", a }, { "b", b } },
                            true,
                            where);
    }
    catch (const std::exception& e)
    {
      // The step was left open, so no further step can be read.
      return Check(false, where + ": " + e.what());
    }
  }
  return ok;
}

/// An empty BLOCK_SELECTION reads no blocks and leaves the item without
/// partitions (docs/dev/ir.md, "Top-level shape"), with a partitioning (no
/// unit groups) and without one (no ADIOS blocks), and for an item of a
/// collection through DATASET_BLOCK_SELECTION. An array that is not in the
/// file is still an error when blocks are selected.
bool TestEmptyBlockSelection()
{
  bool ok = true;
  fides::metadata::MetaData none;
  none.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>());
  auto attempt = [&ok](const std::string& where, const std::function<bool()>& check) {
    try
    {
      ok &= check();
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, where + ": " + e.what());
    }
  };

  attempt("empty selection, partitioned", [&] {
    auto ir = ReadModel(Model(), UnitsPaths(), 1, none);
    return Check(irtest::Items(*ir).number_of_children() == 1 &&
                   irtest::Partitions(FirstItem(*ir)).number_of_children() == 0,
                 "empty selection, partitioned: one item without partitions");
  });

  WriteSparse("BP5");
  const Paths sparsePaths = { { "source", SparseFile } };
  attempt("empty selection, not partitioned", [&] {
    auto ir = ReadModel(SparseModel("", "", false), sparsePaths, 1, none);
    return Check(irtest::Items(*ir).number_of_children() == 1 &&
                   irtest::Partitions(FirstItem(*ir)).number_of_children() == 0,
                 "empty selection, not partitioned: one item without partitions");
  });

  // A missing array that is not optional is still an error once blocks are
  // selected, with a partitioning and without.
  const std::string missing = R"(,
        "absent": {"array_type": "basic", "data_source": "source",
                   "variable": "no_such_variable"})";
  attempt("empty selection, a missing array", [&] {
    auto partitioned = ReadModel(Model("", missing), UnitsPaths(), 1, none);
    auto plain = ReadModel(SparseModel(missing, "", false), sparsePaths, 1, none);
    return Check(irtest::Partitions(FirstItem(*partitioned)).number_of_children() == 0 &&
                   irtest::Partitions(FirstItem(*plain)).number_of_children() == 0,
                 "empty selection: a missing array is not read");
  });
  fides::metadata::MetaData first;
  first.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 0 }));
  const std::string partitionedError =
    ErrorOf([&] { ReadModel(Model("", missing), UnitsPaths(), 1, first); });
  const std::string plainError =
    ErrorOf([&] { ReadModel(SparseModel(missing, "", false), sparsePaths, 1, first); });
  ok &= Check(Contains(partitionedError, "array 'absent' could not be read") &&
                Contains(plainError, "array 'absent' could not be read"),
              "a selected block of a missing array is an error: " + partitionedError + " / " +
                plainError);

  attempt("empty selection, collection", [&] {
    using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::DATASET_BLOCK_SELECTION(),
                   BlockMap({ { "a", {} }, { "plain", {} } }));
    const Paths paths = { { "source", GroupsFile } };
    fides::io::DataSetReader reader(CollectionModel(),
                                    fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths);
    auto ir = irtest::ReadStep(reader, paths, 1, selections);
    const conduit::Node* a = irtest::FindItem(*ir, "a");
    const conduit::Node* b = irtest::FindItem(*ir, "b");
    const conduit::Node* plain = irtest::FindItem(*ir, "plain");
    return Check(a && irtest::Partitions(*a).number_of_children() == 0 && b &&
                   irtest::Partitions(*b).number_of_children() == 2 &&
                   (!plain || irtest::Partitions(*plain).number_of_children() == 0),
                 "empty selection, collection: the item selected with none has no partitions");
  });
  return ok;
}

/// GetCustomTypes() for the predefined XGC model, made from the attributes
/// of a BP file. The field-following type of dpot comes from the wildcard
/// field's expansion, which ReadMetaData does: before it, only the
/// coordinate system and cell set types are listed.
bool TestPredefinedXGCCustomTypes()
{
  bool ok = true;
  fides::io::DataSetReader reader(DataDir + "/xgc-attr.bp",
                                  fides::io::DataSetReader::DataModelInput::BPFile);
  const auto before = reader.GetCustomTypes();
  ok &= Check(before == std::set<std::string>{ "fides/xgc" },
              "predefined XGC: the coordinate system and cell set type before ReadMetaData");
  const Paths paths = { { "3d", DataDir + "/" },
                        { "mesh", DataDir + "/" },
                        { "diag", DataDir + "/" } };
  reader.ReadMetaData(paths);
  const auto after = reader.GetCustomTypes();
  ok &= Check(after == std::set<std::string>{ "fides/xgc", "fides/xgc_field_following" },
              "predefined XGC: and the field-following type once the fields are expanded");
  return ok;
}

/// A wildcard field cannot have a custom block: the fields it expands to
/// are made from the file's attributes, which do not carry it.
bool TestWildcardCustomRefused()
{
  const std::string error = ErrorOf([&] {
    fides::io::DataSetReader reader(
      R"({"wildcard": {
          "data_sources": [{"name": "source", "filename_mode": "input"}],
          "coordinate_system": {"array": {"array_type": "basic", "data_source": "source",
                                          "variable": "rz"}},
          "cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                       "data_source": "source", "variable": "conn"},
          "fields": [{"variable_list_attribute_name": "Fides_Variable_List",
                      "variable_association_attribute_name": "Fides_Variable_Associations",
                      "array": {"array_type": "basic", "data_source": "source", "variable": ""},
                      "custom": {"name": "test/field"}}]}})",
      fides::io::DataSetReader::DataModelInput::JSONString);
  });
  return Check(Contains(error, "wildcard field") && Contains(error, "custom block"),
               "a wildcard field with a custom block is refused: " + error);
}

/// Only the array of a coordinate system is custom: a field's array, an
/// array of a custom type, of a cartesian product or of a cell set cannot
/// be "array_type": "custom".
bool TestCustomArrayRefused()
{
  const std::string custom = R"({"array_type": "custom", "name": "test/inner"})";
  const std::string basic = R"({"array_type": "basic", "data_source": "source", "variable": "f"})";
  const std::string coordinates =
    R"({"array_type": "custom", "name": "test/coordinates", "arrays": {"inner": )" + custom + "}}";
  auto errorOf =
    [](const std::string& coordinateArray, const std::string& cellSet, const std::string& fields) {
      return ErrorOf([&] {
        fides::io::DataSetReader reader(
          R"({"m": {"data_sources": [{"name": "source", "filename_mode": "input"}],
                    "coordinate_system": {"array": )" +
            coordinateArray + R"(}, "cell_set": )" + cellSet + R"(, "fields": [)" + fields + "]}}",
          fides::io::DataSetReader::DataModelInput::JSONString);
      });
    };
  const std::string singleType = R"({"cell_set_type": "single_type", "cell_type": "triangle",
                                     "data_source": "source", "variable": "conn"})";
  bool ok = true;

  const std::string field = errorOf(
    basic, singleType, R"({"name": "f", "association": "points", "array": )" + custom + "}");
  ok &= Check(Contains(field, "field 'f'") && Contains(field, "custom block"),
              "a field's array cannot be custom: " + field);

  const std::string nested = errorOf(coordinates, singleType, "");
  ok &= Check(Contains(nested, "coordinate_system array 'inner': array_type \"custom\""),
              "an array of a custom type cannot be custom: " + nested);

  const std::string axis = errorOf(R"({"array_type": "cartesian_product", "x_array": )" + custom +
                                     ", \"y_array\": " + basic + ", \"z_array\": " + basic + "}",
                                   singleType,
                                   "");
  ok &= Check(Contains(axis, "coordinate_system x_array: array_type \"custom\""),
              "an axis of a cartesian product cannot be custom: " + axis);

  const std::string cellSetArray =
    errorOf(basic,
            R"({"cell_set_type": "explicit", "cell_types": )" + custom +
              ", \"number_of_vertices\": " + basic + ", \"connectivity\": " + basic + "}",
            "");
  ok &= Check(Contains(cellSetArray,
                       "array_type \"custom\" is only for the array of a "
                       "coordinate_system"),
              "an array of a cell set cannot be custom: " + cellSetArray);

  const std::string customCellSet = errorOf(
    basic,
    R"({"cell_set_type": "custom", "name": "test/cells", "arrays": {"inner": )" + custom + "}}",
    "");
  ok &= Check(Contains(customCellSet, "cell_set array 'inner': array_type \"custom\""),
              "an array of a custom cell set cannot be custom: " + customCellSet);
  return ok;
}

/// The custom types an item of \c ir records (items/[i]/custom_types).
std::vector<std::string> CustomTypesOf(const conduit::Node& item)
{
  std::vector<std::string> types;
  if (item.has_child("custom_types"))
  {
    const conduit::Node& list = item["custom_types"];
    for (conduit::index_t i = 0; i < list.number_of_children(); ++i)
    {
      types.push_back(list[i].as_string());
    }
  }
  return types;
}

/// Every item records the custom types its data model declares, as
/// GetCustomTypes() lists them for it, whether or not the fields with a
/// custom block were selected or are in the step: a single data set, the
/// items of a collection, and the predefined XGC model. An item without
/// custom types has no custom_types.
bool TestCustomTypesOnItems()
{
  bool ok = true;
  auto attempt = [&ok](const std::string& where, const std::function<bool()>& check) {
    try
    {
      ok &= check();
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, where + ": " + e.what());
    }
  };
  const std::string model = Model(R"(,
      {"name": "g", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "f"},
       "custom": {"name": "test/field", "values": {"k": 1}}},
      {"name": "absent", "association": "points",
       "array": {"array_type": "basic", "data_source": "source", "variable": "no_such_variable"},
       "custom": {"name": "test/absent"}})");
  const std::vector<std::string> all{ "test/absent", "test/field", "test/units" };
  attempt("custom types, a data set", [&] {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(UnitsPaths());
    // Only "f" is selected: the custom fields are not read.
    fides::metadata::MetaData selections;
    fides::metadata::Vector<fides::metadata::FieldInformation> fields;
    fields.Data.push_back(fides::metadata::FieldInformation("f", fides::FieldAssociation::Points));
    selections.Set(fides::keys::FIELDS(), fields);
    auto ir = irtest::ReadStep(reader, UnitsPaths(), 1, selections);
    const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
    bool unread = parts.number_of_children() == 2;
    for (conduit::index_t p = 0; unread && p < 2; ++p)
    {
      unread = irtest::FindField(parts[p], "g") == nullptr &&
        irtest::FindField(parts[p], "absent") == nullptr;
    }
    auto all3 = irtest::ReadStep(reader, UnitsPaths(), 1);
    return Check(unread, "custom types: the custom fields are not read") &&
      Check(CustomTypesOf(FirstItem(*ir)) == all,
            "custom types: the item lists the types of unselected fields") &&
      Check(CustomTypesOf(FirstItem(*all3)) == all &&
              std::set<std::string>(all.begin(), all.end()) == reader.GetCustomTypes(),
            "custom types: and of a field absent from the step, as GetCustomTypes() does") &&
      Check(FirstItem(*all3)["custom_types"].dtype().is_list() &&
              FirstItem(*all3)["custom_types"][0].dtype().is_string(),
            "custom types: a list of strings");
  });

  attempt("custom types, a collection", [&] {
    const Paths paths = { { "source", GroupsFile } };
    fides::io::DataSetReader reader(CollectionModel(),
                                    fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths);
    auto ir = irtest::ReadStep(reader, paths, 1);
    const conduit::Node* a = irtest::FindItem(*ir, "a");
    const conduit::Node* b = irtest::FindItem(*ir, "b");
    const conduit::Node* plain = irtest::FindItem(*ir, "plain");
    return Check(a && CustomTypesOf(*a) == std::vector<std::string>{ "test/a" } && b &&
                   CustomTypesOf(*b) == std::vector<std::string>{ "test/b" } && plain &&
                   !plain->has_child("custom_types"),
                 "custom types: each item of a collection lists its own, an ordinary one none");
  });

  attempt("custom types, groups read as items", [&] {
    const Paths paths = { { "source", GroupsFile } };
    fides::io::DataSetReader reader(R"({"groups": {
      "data_sources": [{"name": "source", "filename_mode": "input"}],)" +
                                      GroupBody("test/units", "group") + "}}",
                                    fides::io::DataSetReader::DataModelInput::JSONString);
    reader.ReadMetaData(paths, "a");
    auto ir = irtest::ReadStep(reader, paths, 1);
    bool listed = irtest::Items(*ir).number_of_children() == 2;
    for (conduit::index_t i = 0; listed && i < 2; ++i)
    {
      listed = CustomTypesOf(irtest::Items(*ir)[i]) == std::vector<std::string>{ "test/units" };
    }
    return Check(listed, "custom types: every group read as an item lists them");
  });

  attempt("custom types, a data model without", [&] {
    auto ir = ReadModel(SparseModel("", "", false), { { "source", SparseFile } }, 1);
    auto plain = ReadModel(R"({"plain": {
      "data_sources": [{"name": "source", "filename_mode": "input"}],
      "coordinate_system": {"array": {"array_type": "basic", "data_source": "source",
                                      "variable": "f"}},
      "cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                   "data_source": "source", "variable": "conn", "static": true}}})",
                           UnitsPaths(),
                           1);
    return Check(CustomTypesOf(FirstItem(*ir)) == std::vector<std::string>{ "test/units" } &&
                   !FirstItem(*plain).has_child("custom_types"),
                 "custom types: none recorded without custom types");
  });

  attempt("custom types, predefined XGC", [&] {
    fides::io::DataSetReader reader(DataDir + "/xgc-attr.bp",
                                    fides::io::DataSetReader::DataModelInput::BPFile);
    const Paths paths = { { "3d", DataDir + "/" },
                          { "mesh", DataDir + "/" },
                          { "diag", DataDir + "/" } };
    reader.ReadMetaData(paths);
    auto ir = irtest::ReadStep(reader, paths, 0);
    return Check(CustomTypesOf(FirstItem(*ir)) ==
                   std::vector<std::string>{ "fides/xgc", "fides/xgc_field_following" },
                 "custom types: the predefined XGC model lists its field-following type");
  });
  return ok;
}

constexpr size_t BlockRows = 3;
constexpr size_t BlockColumns = 4;

/// Writes \c filename with 2 steps of GTC-like data split into \c blocks
/// ADIOS blocks (1 or 3) of the same values: "x", a 3 x 4 array in step 0
/// only (values 0..11), "phi" (values 100 * step + 0..11) in every step,
/// and, as single blocks, "igrid" (3 integers) in step 0 and the scalar
/// "num_planes" in every step.
void WriteBlocks(const std::string& filename, size_t blocks)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
  adios2::ADIOS adios;
  auto io = adios.DeclareIO("write-blocks");
  io.SetEngine("BP5");
  const size_t rows = BlockRows / blocks;
  auto x = io.DefineVariable<float>("x", {}, {}, { rows, BlockColumns });
  auto phi = io.DefineVariable<float>("phi", {}, {}, { rows, BlockColumns });
  auto igrid = io.DefineVariable<std::int32_t>("igrid", {}, {}, { 3 });
  auto planes = io.DefineVariable<std::int32_t>("num_planes");
  auto writer = io.Open(filename, adios2::Mode::Write);
  for (size_t step = 0; step < 2; ++step)
  {
    writer.BeginStep();
    for (size_t b = 0; b < blocks; ++b)
    {
      std::vector<float> xs;
      std::vector<float> phis;
      for (size_t i = b * rows * BlockColumns; i < (b + 1) * rows * BlockColumns; ++i)
      {
        xs.push_back(static_cast<float>(i));
        phis.push_back(static_cast<float>(100 * step + i));
      }
      if (step == 0)
      {
        writer.Put(x, xs.data(), adios2::Mode::Sync);
      }
      writer.Put(phi, phis.data(), adios2::Mode::Sync);
    }
    if (step == 0)
    {
      const std::vector<std::int32_t> grid{ 7, 8, 9 };
      writer.Put(igrid, grid.data(), adios2::Mode::Sync);
    }
    writer.Put(planes, static_cast<std::int32_t>(BlockRows), adios2::Mode::Sync);
    writer.EndStep();
  }
  writer.Close();
}

/// A GTC-like data model over a WriteBlocks file: one unit per block of
/// "x", all in one partition.
std::string BlocksModel(bool shared)
{
  const std::string sharedArray = shared ? R"(,
                 "x_shared": {"array_type": "basic", "data_source": "source", "variable": "x",
                              "static": true, "distribution": "shared",
                              "is_vector": "false"})"
                                         : "";
  return R"({"gtc": {
    "data_sources": [{"name": "source", "filename_mode": "input"}],
    "partitioning": {"type": "unit_groups",
                     "count": {"source": "number_of_blocks", "data_source": "source",
                               "variable": "x", "static": true},
                     "group_size": "all"},
    "coordinate_system": {"array": {"array_type": "custom", "name": "test/gtc",
      "arrays": {"x_values": {"array_type": "basic", "data_source": "source", "variable": "x",
                              "static": true, "is_vector": "false"})" +
    sharedArray + R"(}}},
    "cell_set": {"cell_set_type": "custom", "name": "test/gtc",
      "arrays": {"igrid": {"array_type": "basic", "data_source": "source", "variable": "igrid",
                           "static": true}},
      "values": {"num_planes": {"source": "scalar", "data_source": "source",
                                "variable": "num_planes"}}},
    "fields": [{"name": "phi", "association": "points",
                "array": {"array_type": "basic", "data_source": "source", "variable": "phi"}}]}})";
}

/// Checks a read of step \c step of a WriteBlocks file of \c blocks blocks:
/// one partition with the values of every block, whatever the number of
/// blocks.
bool CheckBlocks(const fides::OutputBuilder& ir,
                 size_t blocks,
                 size_t step,
                 const std::string& label)
{
  const conduit::Node& parts = irtest::Partitions(FirstItem(ir));
  if (!Check(parts.number_of_children() == 1, label + ": one partition"))
  {
    return false;
  }
  const conduit::Node& part = parts[0];
  std::vector<double> xs;
  std::vector<double> phis;
  for (size_t i = 0; i < BlockRows * BlockColumns; ++i)
  {
    xs.push_back(static_cast<double>(i));
    phis.push_back(static_cast<double>(100 * step + i));
  }
  const auto total = static_cast<conduit::int64>(blocks);
  bool ok =
    Check(part["units/start"].to_int64() == 0 && part["units/count"].to_int64() == total &&
            part["units/total"].to_int64() == total && part["units/partitions"].to_int64() == 1 &&
            part["units/overlap"].to_int64() == 0,
          label + ": the partition holds every block");
  const conduit::Node& cs = part["coordinate_system"];
  const fides::Buffer x = fides::BufferFromNode(ir, cs, "x_values");
  ok &= Check(x.NumComponents == 1 && irtest::AsDoubles(x) == xs &&
                cs["x_values_units/count"].to_int64() == total,
              label + ": the blocks of x concatenated, partitioned (auto)");
  ok &= Check(blocks != 1 || ValuesOf(ir, cs, "x_shared") == xs,
              label + ": one block: x shared reads the same values");
  ok &= Check(ValuesOf(ir, part["cell_set"], "igrid") == std::vector<double>{ 7, 8, 9 } &&
                part["cell_set/num_planes"].to_int64() == static_cast<conduit::int64>(BlockRows),
              label + ": the cell set");
  const conduit::Node* phi = irtest::FindField(part, "phi");
  ok &= Check(phi && ValuesOf(ir, *phi, "values") == phis, label + ": the blocks of phi");
  return ok;
}

/// A partitioning whose count is the number of ADIOS blocks of a variable,
/// all in one group, reads data written as several blocks as one partition,
/// as it reads the same data written as one block (GTC). BLOCK_SELECTION
/// {0} selects it; {1} does not exist.
bool TestAllBlocksInOnePartition()
{
  bool ok = true;
  for (size_t blocks : { size_t{ 1 }, size_t{ 3 } })
  {
    const std::string filename = "custom-blocks-" + std::to_string(blocks) + ".bp";
    const std::string kind = std::to_string(blocks) + " blocks";
    WriteBlocks(filename, blocks);
    const Paths paths = { { "source", filename } };
    try
    {
      fides::io::DataSetReader reader(BlocksModel(blocks == 1),
                                      fides::io::DataSetReader::DataModelInput::JSONString);
      const auto metaData = reader.ReadMetaData(paths);
      ok &= Check(
        metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems == 1,
        kind + ": NUMBER_OF_BLOCKS is 1");
      for (size_t step : { size_t{ 1 }, size_t{ 0 } })
      {
        ok &= CheckBlocks(*irtest::ReadStep(reader, paths, step),
                          blocks,
                          step,
                          kind + ", random access, step " + std::to_string(step));
      }
      // The count from a variable of every step, counted in the step read.
      std::string perStep = BlocksModel(blocks == 1);
      const std::string staticCount = R"("variable": "x", "static": true},)";
      perStep.replace(perStep.find(staticCount), staticCount.size(), R"("variable": "phi"},)");
      fides::io::DataSetReader perStepReader(perStep,
                                             fides::io::DataSetReader::DataModelInput::JSONString);
      perStepReader.ReadMetaData(paths);
      ok &= CheckBlocks(*irtest::ReadStep(perStepReader, paths, 1),
                        blocks,
                        1,
                        kind + ", count from a variable of the step");

      fides::metadata::MetaData first;
      first.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 0 }));
      ok &= CheckBlocks(
        *irtest::ReadStep(reader, paths, 1, first), blocks, 1, kind + ", BLOCK_SELECTION {0}");
      fides::metadata::MetaData second;
      second.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
      const std::string error = ErrorOf([&] { irtest::ReadStep(reader, paths, 1, second); });
      ok &= Check(Contains(error, "BLOCK_SELECTION has block 1") && Contains(error, "1 groups"),
                  kind + ": BLOCK_SELECTION {1} is refused: " + error);

      fides::io::DataSetReader stepper(BlocksModel(blocks == 1),
                                       fides::io::DataSetReader::DataModelInput::JSONString);
      for (size_t step = 0; step < 2; ++step)
      {
        const std::string label = kind + ", step by step, step " + std::to_string(step);
        if (!Check(stepper.PrepareNextStep(paths) == fides::StepStatus::OK, label))
        {
          return false;
        }
        ok &= CheckBlocks(
          *stepper.ReadDataSet(paths, fides::metadata::MetaData()), blocks, step, label);
      }
    }
    catch (const std::exception& e)
    {
      ok &= Check(false, kind + ": " + e.what());
    }
  }

  // "all" makes one group: an overlap is refused.
  const std::string overlap = ErrorOf([&] {
    std::string model = BlocksModel(false);
    model.replace(model.find(R"("group_size": "all")"), 19, R"("group_size": "all", "overlap": 1)");
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  });
  ok &= Check(Contains(overlap, "group_size \"all\"") && Contains(overlap, "no overlap"),
              "group_size all with an overlap is refused: " + overlap);
  return ok;
}

/// A partitioning needs a custom coordinate system and a custom cell set:
/// built-in ones would read BLOCK_SELECTION as ADIOS block ids. It is
/// refused when the reader is built, in a data set, in a datasets[] item and
/// in a cell grid. A SPATIAL_SELECTION does not apply to custom coordinates,
/// so it reads every unit group of a partitioned model.
bool TestPartitioningNeedsCustomTypes()
{
  bool ok = true;
  const std::string partitioning = R"("partitioning": {"type": "unit_groups", "count": 4},)";
  const std::string basicCoordinates =
    R"("coordinate_system": {"array": {"array_type": "basic", "data_source": "source",
                                       "variable": "f"}},)";
  const std::string customCoordinates =
    R"("coordinate_system": {"array": {"array_type": "custom", "name": "test/units"}},)";
  const std::string singleType =
    R"("cell_set": {"cell_set_type": "single_type", "cell_type": "triangle",
                    "data_source": "source", "variable": "conn"})";
  const std::string customCells =
    R"("cell_set": {"cell_set_type": "custom", "name": "test/units"})";
  auto errorOf = [](const std::string& model) {
    return ErrorOf([&] {
      fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    });
  };
  const std::string sources = R"("data_sources": [{"name": "source", "filename_mode": "input"}],)";

  const std::string coordinates =
    errorOf("{\"m\": {" + sources + partitioning + basicCoordinates + customCells + "}}");
  ok &= Check(Contains(coordinates, "partitioning is only supported with a custom coordinate") &&
                Contains(coordinates, "the coordinate system is not custom"),
              "a partitioning with basic coordinates is refused: " + coordinates);
  const std::string cells =
    errorOf("{\"m\": {" + sources + partitioning + customCoordinates + singleType + "}}");
  ok &= Check(Contains(cells, "partitioning is only supported") &&
                Contains(cells, "the cell set is not custom"),
              "a partitioning with a single-type cell set is refused: " + cells);
  const std::string uniform =
    errorOf("{\"m\": {" + sources + partitioning +
            R"("coordinate_system": {"array": {"array_type": "uniform_point_coordinates",
        "dimensions": {"source": "array", "values": [2, 2, 2]}}},
       "cell_set": {"cell_set_type": "structured",
                    "dimensions": {"source": "array", "values": [2, 2, 2]}}}})");
  ok &=
    Check(Contains(uniform, "partitioning is only supported"),
          "a partitioning with uniform coordinates and structured cells is refused: " + uniform);
  const std::string item = errorOf("{\"c\": {" + sources + R"("datasets": [
      {"name": "a", )" + partitioning +
                                   customCoordinates + customCells + R"(},
      {"name": "b", )" + partitioning +
                                   basicCoordinates + customCells + "}]}}");
  ok &= Check(Contains(item, "partitioning is only supported"),
              "a partitioning with basic coordinates in a datasets[] item is refused: " + item);
  const std::string cellGrid =
    errorOf("{\"g\": {" + sources + partitioning + R"("cell_attributes": [], "cell_types": []}})");
  ok &= Check(Contains(cellGrid, "partitioning is not supported in a cell grid"),
              "a partitioning in a cell grid is refused: " + cellGrid);

  // Custom coordinates report a spatial selection as unsupported: it is
  // ignored, and every unit group is read.
  try
  {
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::SPATIAL_SELECTION(),
                   fides::metadata::SpatialBounds({ 1e9, 2e9 }, { 1e9, 2e9 }, { 1e9, 2e9 }));
    auto ir = ReadModel(Model(), UnitsPaths(), 1, selections);
    ok &= CheckStep(*ir, FirstItem(*ir), 1, "a spatial selection of a partitioned model");
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("a spatial selection of a partitioned model: ") + e.what());
  }
  return ok;
}

/// The writer refuses a field with a custom block.
bool TestWriterRefusesCustomField()
{
  fides::OutputBuilder ir;
  conduit::Node& part = ir.AddPartition(ir.AddItem());
  irtest::SetExplicitPoints<double>(ir, part, { 0, 0, 0, 1, 0, 0, 0, 1, 0 });
  irtest::SetSingleTypeCells(ir, part, "triangle", { 0, 1, 2 });
  conduit::Node& field = irtest::AddField<double>(
    ir, part, "f", fides::FieldAssociation::Points, std::vector<double>{ 1, 2, 3 });
  field["custom/type"] = "test/field";
  const std::string error = ErrorOf([&] {
    auto writer = irtest::MakeWriter("custom-field.bp");
    writer->BeginStep();
    writer->Write(ir);
    writer->EndStep();
  });
  return Check(Contains(error, "custom block") && Contains(error, "'f'"),
               "the writer refuses a field with a custom block: " + error);
}

/// GX on the IR alone: the fides/gx coordinate system carries the Fourier
/// arrays and the values of tests/test-gx.json, the cell set only its type.
bool TestGXOnIR()
{
  bool ok = true;
  fides::io::DataSetReader reader(DataDir + "/../test-gx.json");
  ok &= Check(reader.GetCustomTypes() == std::set<std::string>{ "fides/gx" }, "GX: GetCustomTypes");
  const Paths paths = { { "source", DataDir + "/test-gx.bp" } };
  reader.ReadMetaData(paths);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
  if (!Check(parts.number_of_children() == 1, "GX: one partition"))
  {
    return false;
  }
  const conduit::Node& cs = parts[0]["coordinate_system"];
  ok &= Check(cs["type"].as_string() == "fides/gx" && !parts[0].has_child("units"),
              "GX: a fides/gx coordinate system, without units");
  bool arrays = true;
  for (const char* key : { "xm_values",
                           "xn_values",
                           "rmnc_values",
                           "zmns_values",
                           "lmns_values",
                           "nfp_values",
                           "phi_values" })
  {
    arrays = arrays && fides::BufferFromNode(*ir, cs, key).IsValid();
  }
  ok &= Check(arrays, "GX: every Fourier array is bound");
  const fides::Buffer xm = fides::BufferFromNode(*ir, cs, "xm_values");
  const fides::Buffer rmnc = fides::BufferFromNode(*ir, cs, "rmnc_values");
  const size_t amplitudes = rmnc.NumValues * static_cast<size_t>(rmnc.NumComponents);
  ok &= Check(xm.NumValues > 0 && amplitudes % xm.NumValues == 0,
              "GX: rmnc holds one amplitude per mode and surface");
  ok &= Check(cs["num_theta"].dtype().is_int64() && cs["num_theta"].to_int64() == 50 &&
                cs["num_zeta"].to_int64() == 20 && cs["surface_min_index"].to_int64() == 190 &&
                cs["surface_max_index"].to_int64() == 200,
              "GX: the values of the data model");
  ok &= Check(parts[0]["cell_set/type"].as_string() == "fides/gx" &&
                parts[0]["cell_set"].number_of_children() == 1,
              "GX: the cell set has only its type");
  return ok;
}

/// The partitioned data model of TestStaticPartitionedSteps streamed over
/// SST, writer and reader in one process: every step reads as from the
/// file, the static arrays written in the first step only included.
bool TestSST()
{
  const std::string stream = "custom-units-sst";
  // A contact file left by a killed run would make the reader wait for a
  // dead writer.
  std::error_code ec;
  std::filesystem::remove(stream + ".sst", ec);
  // The writer's Open waits for the reader to connect, so it runs on its
  // own thread.
  std::string writeError;
  std::thread writer([&]() {
    try
    {
      adios2::ADIOS adios;
      auto io = adios.DeclareIO("write-units-sst");
      io.SetEngine("SST");
      DefineUnits(io, "");
      auto engine = io.Open(stream, adios2::Mode::Write);
      for (size_t step = 0; step < NumSteps; ++step)
      {
        engine.BeginStep();
        PutUnits(io, engine, "", step);
        engine.EndStep();
      }
      engine.Close();
    }
    catch (const std::exception& e)
    {
      writeError = e.what();
    }
  });

  bool ok = true;
  try
  {
    fides::DataSourceParams sourceParams{ { "engine_type", "SST" } };
    fides::Params params{ { "source", sourceParams } };
    fides::io::DataSetReader reader(
      Model(), fides::io::DataSetReader::DataModelInput::JSONString, true, params);
    const Paths paths = { { "source", stream } };
    size_t step = 0;
    while (true)
    {
      const auto status = reader.PrepareNextStep(paths);
      if (status == fides::StepStatus::NotReady)
      {
        continue;
      }
      if (status == fides::StepStatus::EndOfStream)
      {
        break;
      }
      const std::string where = "sst, step " + std::to_string(step);
      if (!Check(step < NumSteps, where + ": more steps than written"))
      {
        ok = false;
        break;
      }
      auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
      ok &= CheckStep(*ir, FirstItem(*ir), step, where);
      ++step;
    }
    ok &= Check(step == NumSteps, "sst: read " + std::to_string(step) + " steps");
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, std::string("sst: read failed: ") + e.what());
  }
  writer.join();
  ok &= Check(writeError.empty(), "sst: write failed: " + writeError);
  return ok;
}

#if FIDES_USE_MPI
/// Each MPI rank reads its own unit group of a partitioned data model with
/// BLOCK_SELECTION, through a reader on MPI_COMM_WORLD (2 ranks: one group
/// each).
bool TestMPI()
{
  const std::string filename = "custom-units-mpi.bp";
  if (irtest::Rank() == 0)
  {
    WriteUnits(filename, { "" });
  }
  irtest::Barrier();
  const int rank = irtest::Rank();
  const size_t group = static_cast<size_t>(rank) % 2;
  const std::string label = "mpi, rank " + std::to_string(rank);
  bool ok = true;
  try
  {
    fides::io::DataSetReader reader(
      Model(), fides::io::DataSetReader::DataModelInput::JSONString, false, MPI_COMM_WORLD);
    const Paths paths = { { "source", filename } };
    reader.ReadMetaData(paths);
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ group }));
    const std::vector<std::vector<size_t>> units{ { 0, 1, 2 }, { 2, 3, 0 } };
    for (size_t step : { size_t{ 2 }, size_t{ 0 } })
    {
      const std::string where = label + ", step " + std::to_string(step);
      auto ir = irtest::ReadStep(reader, paths, step, selections);
      const conduit::Node& parts = irtest::Partitions(FirstItem(*ir));
      if (!Check(parts.number_of_children() == 1, where + ": one partition"))
      {
        ok = false;
        continue;
      }
      const conduit::Node& part = parts[0];
      const auto& u = units[group];
      const conduit::Node* f = irtest::FindField(part, "f");
      ok &= Check(part["units/start"].to_int64() == static_cast<conduit::int64>(2 * group) &&
                    part["units/count"].to_int64() == 3,
                  where + ": the rank's unit group");
      ok &= Check(ValuesOf(*ir, part["coordinate_system"], "geom_values") == Expected(u, GeomValue),
                  where + ": the static partitioned array");
      ok &= Check(f &&
                    ValuesOf(*ir, *f, "values") ==
                      Expected(u, [step](size_t unit, size_t i) { return FValue(step, unit, i); }),
                  where + ": f of the step");
    }
  }
  catch (const std::exception& e)
  {
    ok &= Check(false, label + ": " + e.what());
  }
  return irtest::AllRanks(ok);
}
#endif

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  if (argc < 2)
  {
    std::cerr << "usage: " << argv[0] << " <tests/data directory>" << std::endl;
#if FIDES_USE_MPI
    MPI_Finalize();
#endif
    return 1;
  }
  DataDir = argv[1];
  bool ok = true;
#if FIDES_USE_MPI
  if (argc > 2 && std::string(argv[2]) == "mpi")
  {
    // Registered separately, to run on 2 ranks.
    ok = TestMPI();
    if (irtest::Rank() == 0)
    {
      std::cout << (ok ? "test-custom-partitioning mpi passed"
                       : "test-custom-partitioning mpi FAILED")
                << std::endl;
    }
    MPI_Finalize();
    return ok ? 0 : 1;
  }
#endif
  if (argc > 2 && std::string(argv[2]) == "sst")
  {
    // Registered separately, since it needs ADIOS2 with SST.
    ok = TestSST();
    std::cout << (ok ? "test-custom-partitioning sst passed"
                     : "test-custom-partitioning sst FAILED")
              << std::endl;
#if FIDES_USE_MPI
    MPI_Finalize();
#endif
    return ok ? 0 : 1;
  }
  try
  {
    WriteUnits(UnitsFile, { "" });
    ok &= TestStaticPartitionedSteps();
    ok &= TestOptionalAndMissing();
    ok &= TestBlockSelection();
    ok &= TestEmptyUnits();
    ok &= TestConduitSource();
    ok &= TestCountPerStep();
    ok &= TestOptionalAtStep("BP4");
    ok &= TestOptionalAtStep("BP5");
    ok &= TestStaticAutoAtStep("BP4");
    ok &= TestStaticAutoAtStep("BP5");
    ok &= TestValuesIgnoreBlockSelection();
    ok &= TestPartitionedComponents();
    ok &= TestOverlapBounds();
    ok &= TestRemainderGroups();
    ok &= TestMalformed();
    ok &= TestBlocksDoNotFitUnits();
    ok &= TestStaticBlocksOfFirstRead();
    ok &= TestFieldCustomBlock();
    ok &= TestCountEdges();
    WriteGroups();
    ok &= TestGroups();
    ok &= TestCollection();
    ok &= TestEmptyBlockSelection();
    ok &= TestPredefinedXGCCustomTypes();
    ok &= TestWildcardCustomRefused();
    ok &= TestCustomArrayRefused();
    ok &= TestPartitioningNeedsCustomTypes();
    ok &= TestCustomTypesOnItems();
    ok &= TestAllBlocksInOnePartition();
    ok &= TestWriterRefusesCustomField();
    ok &= TestGXOnIR();
  }
  catch (const std::exception& e)
  {
    std::cerr << "unexpected exception: " << e.what() << std::endl;
    ok = false;
  }
  std::cout << (ok ? "test-custom-partitioning passed" : "test-custom-partitioning FAILED")
            << std::endl;
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return ok ? 0 : 1;
}
