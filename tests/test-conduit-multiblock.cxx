//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Tests Conduit variables with more than one block. A variable stores its
// blocks under "variables/<name>/blocks/<i>/{data,shape[,start]}", and each
// block becomes one partition of the output, the same way ADIOS2 blocks do.
// Covers the ConduitDataSource API directly, a cell_grid model, an
// unstructured_grid model and a uniform grid with per-block starts, with and
// without a block selection, and variables with no blocks on this rank,
// checking the IR the reader produces.

#include <fides/FidesOptions.h>

#include <fides/ConduitDataSource.h>
#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/OutputBuilder.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
// clang-format on

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

bool Check(bool ok, const std::string& msg)
{
  if (!ok)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return ok;
}

/// The partitions of the single item of \c ir, or nullptr when it has none.
const conduit::Node* Partitions(const fides::OutputBuilder& ir)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items") || root["items"].number_of_children() != 1 ||
      !root["items"][0].has_child("partitions"))
  {
    return nullptr;
  }
  return &root["items"][0]["partitions"];
}

size_t NumberOfPartitions(const fides::OutputBuilder& ir)
{
  const conduit::Node* parts = Partitions(ir);
  return parts ? static_cast<size_t>(parts->number_of_children()) : 0;
}

/// Value \c i of a float64 buffer bound at \c parent[key], or NaN.
double ValueAt(const fides::OutputBuilder& ir,
               const conduit::Node& parent,
               const std::string& key,
               size_t i)
{
  fides::Buffer buffer = fides::BufferFromNode(ir, parent, key);
  if (!buffer.IsValid() || buffer.Type != fides::DataType::Float64 ||
      i >= buffer.NumValues * static_cast<size_t>(buffer.NumComponents))
  {
    return std::nan("");
  }
  return buffer.GetPointer<double>()[i];
}

/// Number of tuples of the buffer bound at \c parent[key], or 0.
size_t TuplesAt(const fides::OutputBuilder& ir, const conduit::Node& parent, const std::string& key)
{
  fides::Buffer buffer = fides::BufferFromNode(ir, parent, key);
  return buffer.IsValid() ? buffer.NumValues : 0;
}

const conduit::Node* FindChildNamed(const conduit::Node& list,
                                    const std::string& key,
                                    const std::string& name)
{
  for (conduit::index_t i = 0; i < list.number_of_children(); ++i)
  {
    if (list[i][key].as_string() == name)
    {
      return &list[i];
    }
  }
  return nullptr;
}

fides::metadata::MetaData SelectBlocks(const std::vector<size_t>& blocks)
{
  fides::metadata::MetaData selections;
  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data = blocks;
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  return selections;
}

/// Appends a block to variable \c name under the multi-block layout.
template <typename T>
void AddBlock(conduit::Node& node,
              const std::string& name,
              const std::vector<T>& data,
              const std::vector<std::int64_t>& shape)
{
  conduit::Node& block = node["variables/" + name + "/blocks"].append();
  block["data"].set(data);
  block["shape"].set(shape);
}

// ---------------------------------------------------------------------------
// ConduitDataSource API
// ---------------------------------------------------------------------------

bool TestDataSource()
{
  conduit::Node node;

  // "v" has two blocks of 3-component tuples; the second one has a start, and
  // an int32 shape and start (any integer dtype is accepted).
  AddBlock<double>(node, "v", { 0, 1, 2, 3, 4, 5 }, { 2, 3 });
  AddBlock<double>(node, "v", { 6, 7, 8 }, { 1, 3 });
  node["variables/v/blocks"].child(1)["shape"].set(std::vector<std::int32_t>{ 1, 3 });
  node["variables/v/blocks"].child(1)["start"].set(std::vector<std::int32_t>{ 5, 0 });
  node["variables/v/dtype"] = std::string("double");

  // "e" has an empty block list: it exists, but has no blocks on this rank.
  node["variables/e/blocks"].set_dtype(conduit::DataType::list());

  // "m" has blocks of different types and no declared dtype; "md" is the same
  // with a declared dtype.
  for (const std::string name : { "m", "md" })
  {
    AddBlock<double>(node, name, { 1, 2 }, { 2 });
    AddBlock<float>(node, name, { 3, 4 }, { 2 });
  }
  node["variables/md/dtype"] = std::string("double");

  // "z" has a block with an empty shape.
  AddBlock<double>(node, "z", { 1, 2 }, { 2 });
  node["variables/z/blocks"].child(0)["shape"].reset();

  // "s" uses the single-block layout.
  node["variables/s/data"].set(std::vector<double>{ 10, 11 });
  node["variables/s/shape"].set(std::vector<std::int64_t>{ 2 });

  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);

  // The path helper expects a schema document whose root is an object.
  auto doc = std::make_shared<rapidjson::Document>();
  doc->Parse(R"({ "model": {} })");

  fides::io::ConduitDataSource source;
  source.SetSchemaDocument(doc);
  source.OpenSource(token);

  bool ok = true;
  ok = ok && Check(source.GetNumberOfBlocks("v") == 2, "v should have 2 blocks");
  ok = ok && Check(source.GetNumberOfBlocks("s") == 1, "s should have 1 block");
  ok =
    ok && Check(source.GetNumberOfBlocks("missing") == 0, "missing variable should have 0 blocks");

  // All blocks: one array per block.
  auto arrays = source.ReadVariable("v", fides::metadata::MetaData());
  ok = ok && Check(arrays.size() == 2, "ReadVariable(v) should return 2 arrays");
  if (arrays.size() == 2)
  {
    ok = ok && Check(arrays[0].NumValues == 2 && arrays[0].NumComponents == 3, "block 0 layout");
    ok = ok && Check(arrays[1].NumValues == 1 && arrays[1].NumComponents == 3, "block 1 layout");
    ok = ok && Check(arrays[1].GetValue<double>(2) == 8.0, "block 1 values");
  }

  // Block selection, in the requested order.
  arrays = source.ReadVariable("v", SelectBlocks({ 1, 0 }));
  ok = ok &&
    Check(arrays.size() == 2 && arrays[0].NumValues == 1 && arrays[1].NumValues == 2,
          "ReadVariable(v) with selection {1, 0}");

  // Empty selection: nothing to read.
  arrays = source.ReadVariable("v", SelectBlocks({}));
  ok = ok && Check(arrays.empty(), "ReadVariable(v) with an empty selection should be empty");

  // Single-block variables keep working, and honor a selection of block 0.
  arrays = source.ReadVariable("s", SelectBlocks({ 0 }));
  ok = ok && Check(arrays.size() == 1 && arrays[0].GetValue<double>(1) == 11.0, "ReadVariable(s)");

  // Out-of-range selection.
  bool threw = false;
  try
  {
    source.ReadVariable("v", SelectBlocks({ 2 }));
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  ok = ok && Check(threw, "selecting block 2 of v should throw");

  // Multi-block read: the selected blocks as one contiguous array.
  arrays = source.ReadMultiBlockVariable("v", fides::metadata::MetaData());
  ok = ok && Check(arrays.size() == 1, "ReadMultiBlockVariable(v) should return 1 array");
  if (arrays.size() == 1)
  {
    ok = ok &&
      Check(arrays[0].NumValues == 3 && arrays[0].NumComponents == 3,
            "ReadMultiBlockVariable(v) layout");
    bool match = true;
    for (size_t i = 0; i < 9; ++i)
    {
      match = match && arrays[0].GetValue<double>(i) == static_cast<double>(i);
    }
    ok = ok && Check(match, "ReadMultiBlockVariable(v) values");
  }

  // Dimensions: [dims..., starts...] per selected block.
  auto dims = source.GetVariableDimensions("v", SelectBlocks({ 1 }));
  ok = ok && Check(dims.size() == 1, "GetVariableDimensions(v) should return 1 array");
  if (dims.size() == 1)
  {
    ok = ok &&
      Check(dims[0].NumValues == 4 && dims[0].GetValue<size_t>(0) == 1 &&
              dims[0].GetValue<size_t>(1) == 3 && dims[0].GetValue<size_t>(2) == 5 &&
              dims[0].GetValue<size_t>(3) == 0,
            "GetVariableDimensions(v) for block 1 should be [1, 3, 5, 0]");
  }

  // A variable with an empty block list reads as nothing.
  ok = ok && Check(source.GetNumberOfBlocks("e") == 0, "e should have 0 blocks");
  ok = ok &&
    Check(source.ReadVariable("e", fides::metadata::MetaData()).empty(),
          "ReadVariable(e) should be empty");
  ok = ok &&
    Check(source.ReadMultiBlockVariable("e", fides::metadata::MetaData()).empty(),
          "ReadMultiBlockVariable(e) should be empty");
  ok = ok &&
    Check(source.GetVariableDimensions("e", fides::metadata::MetaData()).empty(),
          "GetVariableDimensions(e) should be empty");
  std::string emptyName = "e";
  ok = ok && Check(source.GetVariableShape(emptyName).empty(), "GetVariableShape(e)");

  // Blocks of different types without a declared dtype are an error, even if
  // only blocks of one type are selected.
  threw = false;
  try
  {
    source.ReadVariable("m", SelectBlocks({ 0 }));
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  ok = ok && Check(threw, "reading m, whose blocks differ in type, should throw");

  // With a declared dtype, all blocks are read as that type.
  arrays = source.ReadVariable("md", fides::metadata::MetaData());
  ok = ok &&
    Check(arrays.size() == 2 && arrays[0].Type == fides::DataType::Float64 &&
            arrays[1].Type == fides::DataType::Float64 && arrays[1].GetValue<double>(1) == 4.0,
          "ReadVariable(md) should return two double arrays");

  // A block in a block list must have a shape to have dimensions.
  threw = false;
  try
  {
    source.GetVariableDimensions("z", fides::metadata::MetaData());
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  ok = ok && Check(threw, "GetVariableDimensions(z), whose block has no shape, should throw");

  // Shape: the first block's, since v has no variable-level shape.
  std::string varName = "v";
  ok = ok &&
    Check(source.GetVariableShape(varName) == std::vector<size_t>{ 2, 3 }, "GetVariableShape(v)");

  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  if (ok)
  {
    std::cout << "TestDataSource passed" << std::endl;
  }
  return ok;
}

// ---------------------------------------------------------------------------
// cell_grid model
// ---------------------------------------------------------------------------

constexpr size_t NumCellGridBlocks = 3;

/// One vtkDGHex per block, translated by the block index along x, with
/// per-corner scalar0 values 100 * block + corner.
void BuildMultiBlockCellGridNode(conduit::Node& node)
{
  node["cell_types"].append().set(std::string("vtkDGHex"));
  node["vtkDGHex/shape"] = std::string("hexahedron");

  node["shape/space"] = std::string("ℝ³");
  node["shape/components"] = static_cast<std::int32_t>(3);
  node["shape/is_shape"] = static_cast<std::int32_t>(1);
  node["shape/vtkDGHex/function_space"] = std::string("HGRAD");
  node["shape/vtkDGHex/basis"] = std::string("C");
  node["shape/vtkDGHex/order"] = static_cast<std::int32_t>(1);
  node["shape/vtkDGHex/dof_sharing"] = std::string("coordinates");
  node["shape/vtkDGHex/values"] = std::string("coordinates/dg points");
  node["shape/vtkDGHex/connectivity"] = std::string("vtkDGHex/conn");

  node["scalar0/space"] = std::string("ℝ¹");
  node["scalar0/components"] = static_cast<std::int32_t>(1);
  node["scalar0/is_shape"] = static_cast<std::int32_t>(0);
  node["scalar0/vtkDGHex/function_space"] = std::string("HGRAD");
  node["scalar0/vtkDGHex/basis"] = std::string("C");
  node["scalar0/vtkDGHex/order"] = static_cast<std::int32_t>(1);
  node["scalar0/vtkDGHex/dof_sharing"] = std::string("");
  node["scalar0/vtkDGHex/values"] = std::string("scalar0/dg scalar0");
  node["scalar0/vtkDGHex/connectivity"] = std::string("vtkDGHex/conn");

  for (size_t b = 0; b < NumCellGridBlocks; ++b)
  {
    std::vector<double> points;
    for (int i = 0; i < 8; i++)
    {
      points.push_back(((i & 1) ? 1.0 : 0.0) + static_cast<double>(b));
      points.push_back((i & 2) ? 1.0 : 0.0);
      points.push_back((i & 4) ? 1.0 : 0.0);
    }
    AddBlock<double>(node, "coordinates/dg points", points, { 8, 3 });

    std::vector<double> scalar0(8);
    for (int i = 0; i < 8; i++)
    {
      scalar0[i] = 100.0 * static_cast<double>(b) + i;
    }
    AddBlock<double>(node, "scalar0/dg scalar0", scalar0, { 8 });

    std::vector<std::int64_t> conn{ 0, 1, 2, 3, 4, 5, 6, 7 };
    AddBlock<std::int64_t>(node, "vtkDGHex/conn", conn, { 1, 8 });
  }
}

/// Checks that partition \c part of \c ir is the cell grid of block \c block.
bool CheckCellGridBlock(const fides::OutputBuilder& ir, const conduit::Node& part, size_t block)
{
  const std::string which = "partition from block " + std::to_string(block);
  if (!Check(part.has_child("cell_grid"), which + " should be a cell grid"))
  {
    return false;
  }
  const conduit::Node& cg = part["cell_grid"];
  const conduit::Node* shape = FindChildNamed(cg["attributes"], "name", "shape");
  const conduit::Node* scalar0 = FindChildNamed(cg["attributes"], "name", "scalar0");
  bool ok = Check(shape && scalar0, which + " is missing the shape or scalar0 attribute");
  if (!ok)
  {
    return false;
  }

  const conduit::Node* shapeHex =
    FindChildNamed((*shape)["per_cell_type"], "cell_type_name", "vtkDGHex");
  ok = ok && Check(shapeHex != nullptr, which + " shape has no vtkDGHex entry");
  if (shapeHex)
  {
    const conduit::Node& roles = (*shapeHex)["roles"];
    ok =
      ok && Check(TuplesAt(ir, roles["connectivity"], "data") == 1, which + " should have 1 cell");
    // Corner 0 sits at x = block, corner 1 at x = block + 1.
    ok = ok &&
      Check(ValueAt(ir, roles["values"], "data", 0) == static_cast<double>(block) &&
              ValueAt(ir, roles["values"], "data", 3) == static_cast<double>(block + 1),
            which + " has wrong x coordinates");
  }

  const conduit::Node* scalarHex =
    FindChildNamed((*scalar0)["per_cell_type"], "cell_type_name", "vtkDGHex");
  ok = ok && Check(scalarHex != nullptr, which + " scalar0 has no vtkDGHex entry");
  if (scalarHex)
  {
    const conduit::Node& values = (*scalarHex)["roles/values"];
    ok = ok && Check(TuplesAt(ir, values, "data") == 8, which + " scalar0 tuples");
    bool match = true;
    for (size_t i = 0; i < 8; i++)
    {
      match = match && ValueAt(ir, values, "data", i) == 100.0 * static_cast<double>(block) + i;
    }
    ok = ok && Check(match, which + " scalar0 values");
  }
  return ok;
}

bool TestCellGrid(const std::string& schemaPath)
{
  conduit::Node node;
  BuildMultiBlockCellGridNode(node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(schemaPath);
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  bool ok = Check(nBlocks.NumberOfItems == NumCellGridBlocks,
                  "cell grid should report " + std::to_string(NumCellGridBlocks) + " blocks, got " +
                    std::to_string(nBlocks.NumberOfItems));

  // All blocks.
  {
    auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
    ok = ok &&
      Check(NumberOfPartitions(*ir) == NumCellGridBlocks,
            "expected " + std::to_string(NumCellGridBlocks) + " cell grid partitions, got " +
              std::to_string(NumberOfPartitions(*ir)));
    for (size_t p = 0; ok && p < NumberOfPartitions(*ir); ++p)
    {
      ok = ok && CheckCellGridBlock(*ir, (*Partitions(*ir))[static_cast<conduit::index_t>(p)], p);
    }
  }

  // A selection of blocks 2 and 0, from the same reader. The static "shape"
  // role cached by the read above must not be reused for this selection.
  {
    auto ir = reader.ReadDataSet(paths, SelectBlocks({ 2, 0 }));
    ok = ok &&
      Check(NumberOfPartitions(*ir) == 2,
            "expected 2 selected cell grid partitions, got " +
              std::to_string(NumberOfPartitions(*ir)));
    if (NumberOfPartitions(*ir) == 2)
    {
      ok = ok && CheckCellGridBlock(*ir, (*Partitions(*ir))[0], 2);
      ok = ok && CheckCellGridBlock(*ir, (*Partitions(*ir))[1], 0);
    }
  }

  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  if (ok)
  {
    std::cout << "TestCellGrid passed" << std::endl;
  }
  return ok;
}

// ---------------------------------------------------------------------------
// unstructured_grid model
// ---------------------------------------------------------------------------

const char* UnstructuredSchema = R"({
  "unstructured_grid": {
    "data_sources": [ { "name": "source", "type": "conduit" } ],
    "coordinate_system": {
      "array": { "array_type": "basic", "data_source": "source", "variable": "points" }
    },
    "cell_set": {
      "cell_set_type": "single_type",
      "cell_type": "hexahedron",
      "data_source": "source",
      "variable": "connectivity"
    },
    "fields": [
      { "name": "temperature", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "temperature" } }
    ]
  }
})";

bool TestUnstructured()
{
  // Two blocks, each one hexahedron; block b has temperature 10 * b + point.
  conduit::Node node;
  for (size_t b = 0; b < 2; ++b)
  {
    std::vector<double> points;
    for (int i = 0; i < 8; i++)
    {
      points.push_back(((i & 1) ? 1.0 : 0.0) + 2.0 * static_cast<double>(b));
      points.push_back((i & 2) ? 1.0 : 0.0);
      points.push_back((i & 4) ? 1.0 : 0.0);
    }
    AddBlock<double>(node, "points", points, { 8, 3 });
    AddBlock<std::int64_t>(node, "connectivity", { 0, 1, 3, 2, 4, 5, 7, 6 }, { 8 });
    std::vector<double> temperature(8);
    for (int i = 0; i < 8; i++)
    {
      temperature[i] = 10.0 * static_cast<double>(b) + i;
    }
    AddBlock<double>(node, "temperature", temperature, { 8 });
  }

  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(UnstructuredSchema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());

  bool ok =
    Check(NumberOfPartitions(*ir) == 2,
          "expected 2 unstructured partitions, got " + std::to_string(NumberOfPartitions(*ir)));
  for (size_t p = 0; ok && p < NumberOfPartitions(*ir); ++p)
  {
    const std::string which = "unstructured partition " + std::to_string(p);
    const conduit::Node& part = (*Partitions(*ir))[static_cast<conduit::index_t>(p)];
    ok = ok &&
      Check(part.has_path("geometry/values") &&
              !fides::IsArrayDescriptor(part["geometry"], "values") && part.has_child("cells") &&
              part["cells"].number_of_children() == 1 && part["cells"][0].has_child("shape") &&
              part["cells"][0]["shape"].as_string() == "hexahedron" &&
              !part["cells"][0].has_child("offsets"),
            which + " should have array coordinates and single_type cells");
    if (!ok)
    {
      break;
    }
    const fides::Buffer connectivity = fides::BufferFromNode(*ir, part["cells"][0], "connectivity");
    ok = ok &&
      Check(TuplesAt(*ir, part["geometry"], "values") == 8 && connectivity.IsValid() &&
              connectivity.NumValues == 1 && connectivity.NumComponents == 8,
            which + " should have 8 points and one hexahedron's connectivity");
    ok = ok &&
      Check(ValueAt(*ir, part["geometry"], "values", 0) == 2.0 * static_cast<double>(p),
            which + " has wrong x coordinates");
    const conduit::Node* temperature = FindChildNamed(part["fields"], "name", "temperature");
    ok = ok && Check(temperature != nullptr, which + " is missing temperature");
    if (temperature)
    {
      bool match = TuplesAt(*ir, *temperature, "values") == 8;
      for (size_t i = 0; match && i < 8; i++)
      {
        match = ValueAt(*ir, *temperature, "values", i) == 10.0 * static_cast<double>(p) + i;
      }
      ok = ok && Check(match, which + " temperature values");
    }
  }

  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  if (ok)
  {
    std::cout << "TestUnstructured passed" << std::endl;
  }
  return ok;
}

// ---------------------------------------------------------------------------
// uniform grid with per-block starts
// ---------------------------------------------------------------------------

const char* UniformSchema = R"({
  "uniform_grid": {
    "data_sources": [ { "name": "source", "type": "conduit" } ],
    "coordinate_system": {
      "array": {
        "array_type": "uniform_point_coordinates",
        "dimensions": { "source": "variable_dimensions", "data_source": "source",
                        "variable": "density" },
        "origin": { "source": "array", "values": [ 0.0, 0.0, 0.0 ] },
        "spacing": { "source": "array", "values": [ 1.0, 1.0, 1.0 ] }
      }
    },
    "cell_set": {
      "cell_set_type": "structured",
      "dimensions": { "source": "variable_dimensions", "data_source": "source",
                      "variable": "density" }
    },
    "fields": [
      { "name": "density", "association": "points",
        "array": { "array_type": "basic", "data_source": "source", "variable": "density" } }
    ]
  }
})";

bool TestUniform()
{
  // Two 3x2x2 blocks side by side along x: block b starts at x = 2 * b and has
  // density 10 * b + point. Shape and start are stored x first.
  conduit::Node node;
  for (size_t b = 0; b < 2; ++b)
  {
    std::vector<double> density(12);
    for (int i = 0; i < 12; i++)
    {
      density[i] = 10.0 * static_cast<double>(b) + i;
    }
    AddBlock<double>(node, "density", density, { 3, 2, 2 });
    node["variables/density/blocks"].child(b)["start"].set(
      std::vector<std::int64_t>{ 2 * static_cast<std::int64_t>(b), 0, 0 });
  }

  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(UniformSchema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());

  bool ok = Check(NumberOfPartitions(*ir) == 2,
                  "expected 2 uniform partitions, got " + std::to_string(NumberOfPartitions(*ir)));
  for (size_t p = 0; ok && p < NumberOfPartitions(*ir); ++p)
  {
    const std::string which = "uniform partition " + std::to_string(p);
    const conduit::Node& part = (*Partitions(*ir))[static_cast<conduit::index_t>(p)];
    ok = ok &&
      Check(fides::IsArrayDescriptor(part["geometry"], "values") &&
              part["geometry/values/kind"].as_string() == "uniform" && part.has_child("cells") &&
              part["cells"].number_of_children() == 1 &&
              part["cells"][0].has_path("structured/dims"),
            which + " should be a uniform structured grid");
    if (!ok)
    {
      break;
    }
    // The local extent is [start, start + dims - 1] along each axis.
    const conduit::Node& structured = part["cells"][0]["structured"];
    const auto dims = structured["dims"].as_int64_array();
    ok = ok && Check(structured.has_child("start"), which + " should carry its block start");
    if (!ok)
    {
      break;
    }
    const auto start = structured["start"].as_int64_array();
    const std::int64_t x0 = 2 * static_cast<std::int64_t>(p);
    ok = ok &&
      Check(start[0] == x0 && start[1] == 0 && start[2] == 0 && dims[0] == 3 && dims[1] == 2 &&
              dims[2] == 2,
            which + " has the wrong extent");
    // The partition's origin: the global origin (0) moved by start * spacing (1).
    const auto origin = part["geometry/values/origin"].as_float64_array();
    ok = ok &&
      Check(origin[0] == static_cast<double>(x0) && origin[1] == 0.0 && origin[2] == 0.0,
            which + " has the wrong origin");
    const conduit::Node* density = FindChildNamed(part["fields"], "name", "density");
    ok = ok &&
      Check(density != nullptr && TuplesAt(*ir, *density, "values") == 12,
            which + " should have 12 density values");
    if (density)
    {
      bool match = true;
      for (size_t i = 0; match && i < 12; i++)
      {
        match = ValueAt(*ir, *density, "values", i) == 10.0 * static_cast<double>(p) + i;
      }
      ok = ok && Check(match, which + " density values");
    }
  }

  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  if (ok)
  {
    std::cout << "TestUniform passed" << std::endl;
  }
  return ok;
}

// ---------------------------------------------------------------------------
// no blocks on this rank
// ---------------------------------------------------------------------------

/// Reads a node whose variables all have empty block lists, as a rank that was
/// handed none of the blocks would, and expects an empty output.
bool TestNoBlocks(const std::string& label,
                  const char* schema,
                  const std::vector<std::string>& variables)
{
  conduit::Node node;
  for (const auto& name : variables)
  {
    node["variables/" + name + "/blocks"].set_dtype(conduit::DataType::list());
  }

  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(schema, fides::io::DataSetReader::DataModelInput::JSONString);
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  bool ok = Check(nBlocks.NumberOfItems == 0,
                  label + " with no blocks should report 0 blocks, got " +
                    std::to_string(nBlocks.NumberOfItems));

  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  ok = ok &&
    Check(NumberOfPartitions(*ir) == 0,
          label + " with no blocks should have 0 partitions, got " +
            std::to_string(NumberOfPartitions(*ir)));

  fides::io::ExternalDataRegistry::Instance().Unregister(token);
  if (ok)
  {
    std::cout << "TestNoBlocks(" << label << ") passed" << std::endl;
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
    std::cerr << "Usage: " << argv[0] << " /path/to/test-conduit-cellgrid.json\n";
    return 1;
  }

  bool ok = true;
  try
  {
    ok = TestDataSource() && ok;
    ok = TestCellGrid(argv[1]) && ok;
    ok = TestUnstructured() && ok;
    ok = TestUniform() && ok;
    ok = TestNoBlocks(
           "unstructured", UnstructuredSchema, { "points", "connectivity", "temperature" }) &&
      ok;
    ok = TestNoBlocks("uniform", UniformSchema, { "density" }) && ok;
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAIL: exception: " << e.what() << std::endl;
    ok = false;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
