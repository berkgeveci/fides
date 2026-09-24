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
// without a block selection, and variables with no blocks on this rank.

#include <fides/FidesOptions.h>

#if !FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_USE_CONDUIT=ON
#endif

#include <fides/ConduitDataSource.h>
#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
// clang-format on

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDataArray.h>
#include <vtkFiltersCellGrid.h>
#include <vtkIOCellGrid.h>
#include <vtkImageData.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkStringToken.h>
#include <vtkUnstructuredGrid.h>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <mutex>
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

void EnsureCellGridRegistration()
{
  static std::once_flag once;
  std::call_once(once, []() {
    vtkFiltersCellGrid::RegisterCellsAndResponders();
    vtkIOCellGrid::RegisterCellsAndResponders();
  });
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

  auto wrapped = fides::WrapExternal(&node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);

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

/// Checks that \c cg is the cell grid of block \c block.
bool CheckCellGridBlock(vtkCellGrid* cg, size_t block)
{
  const std::string which = "partition from block " + std::to_string(block);
  bool ok = Check(cg != nullptr, which + " should be a vtkCellGrid");
  if (!cg)
  {
    return false;
  }
  ok = ok && Check(cg->GetNumberOfCells() == 1, which + " should have 1 cell");

  double bounds[6];
  cg->GetBounds(bounds);
  ok = ok &&
    Check(std::abs(bounds[0] - static_cast<double>(block)) < 1e-12 &&
            std::abs(bounds[1] - static_cast<double>(block + 1)) < 1e-12,
          which + " has wrong x bounds");

  auto* scalar0 = cg->GetCellAttributeByName("scalar0");
  ok = ok && Check(scalar0 != nullptr, which + " is missing scalar0");
  if (scalar0)
  {
    auto info = scalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    ok = ok && Check(values && values->GetNumberOfTuples() == 8, which + " scalar0 tuples");
    if (values)
    {
      bool match = true;
      for (vtkIdType i = 0; i < values->GetNumberOfTuples(); i++)
      {
        match = match && values->GetComponent(i, 0) == 100.0 * static_cast<double>(block) + i;
      }
      ok = ok && Check(match, which + " scalar0 values");
    }
  }
  return ok;
}

bool TestCellGrid(const std::string& schemaPath)
{
  EnsureCellGridRegistration();

  conduit::Node node;
  BuildMultiBlockCellGridNode(node);
  auto wrapped = fides::WrapExternal(&node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(schemaPath);
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  bool ok = Check(nBlocks.NumberOfItems == NumCellGridBlocks,
                  "cell grid should report " + std::to_string(NumCellGridBlocks) + " blocks, got " +
                    std::to_string(nBlocks.NumberOfItems));

  // All blocks.
  {
    auto container =
      reader.ReadDataSet(paths, fides::metadata::MetaData(), fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    ok = ok &&
      Check(output->GetNumberOfPartitions() == NumCellGridBlocks,
            "expected " + std::to_string(NumCellGridBlocks) + " cell grid partitions, got " +
              std::to_string(output->GetNumberOfPartitions()));
    for (unsigned int p = 0; p < output->GetNumberOfPartitions(); ++p)
    {
      ok =
        ok && CheckCellGridBlock(vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(p)), p);
    }
  }

  // A selection of blocks 2 and 0. This uses a new reader: the cell grid model
  // caches static roles (here "shape") on its first read, and a reader always
  // reads the same blocks of a static role on a given rank.
  {
    fides::io::DataSetReader selectingReader(schemaPath);
    auto container =
      selectingReader.ReadDataSet(paths, SelectBlocks({ 2, 0 }), fides::DataSetType::VTK);
    auto output = fides::GetAsVTKPDS(*container);
    ok = ok &&
      Check(output->GetNumberOfPartitions() == 2,
            "expected 2 selected cell grid partitions, got " +
              std::to_string(output->GetNumberOfPartitions()));
    if (output->GetNumberOfPartitions() == 2)
    {
      ok =
        ok && CheckCellGridBlock(vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0)), 2);
      ok =
        ok && CheckCellGridBlock(vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(1)), 0);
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

  auto wrapped = fides::WrapExternal(&node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(UnstructuredSchema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  auto container = reader.ReadDataSet(paths, fides::metadata::MetaData(), fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool ok = Check(output->GetNumberOfPartitions() == 2,
                  "expected 2 unstructured partitions, got " +
                    std::to_string(output->GetNumberOfPartitions()));
  for (unsigned int p = 0; ok && p < output->GetNumberOfPartitions(); ++p)
  {
    const std::string which = "unstructured partition " + std::to_string(p);
    auto* ug = vtkUnstructuredGrid::SafeDownCast(output->GetPartition(p));
    ok = ok && Check(ug != nullptr, which + " should be a vtkUnstructuredGrid");
    if (!ug)
    {
      break;
    }
    ok = ok &&
      Check(ug->GetNumberOfCells() == 1 && ug->GetNumberOfPoints() == 8,
            which + " should have 1 cell and 8 points");
    ok = ok && Check(std::abs(ug->GetBounds()[0] - 2.0 * p) < 1e-12, which + " has wrong x bounds");
    auto* temperature = ug->GetPointData()->GetArray("temperature");
    ok = ok && Check(temperature != nullptr, which + " is missing temperature");
    if (temperature)
    {
      bool match = true;
      for (vtkIdType i = 0; i < temperature->GetNumberOfTuples(); i++)
      {
        match = match && temperature->GetComponent(i, 0) == 10.0 * p + i;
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

  auto wrapped = fides::WrapExternal(&node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(UniformSchema,
                                  fides::io::DataSetReader::DataModelInput::JSONString);
  auto container = reader.ReadDataSet(paths, fides::metadata::MetaData(), fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  bool ok =
    Check(output->GetNumberOfPartitions() == 2,
          "expected 2 uniform partitions, got " + std::to_string(output->GetNumberOfPartitions()));
  for (unsigned int p = 0; ok && p < output->GetNumberOfPartitions(); ++p)
  {
    const std::string which = "uniform partition " + std::to_string(p);
    auto* image = vtkImageData::SafeDownCast(output->GetPartition(p));
    ok = ok && Check(image != nullptr, which + " should be a vtkImageData");
    if (!image)
    {
      break;
    }
    int extent[6];
    image->GetExtent(extent);
    const int x0 = 2 * static_cast<int>(p);
    ok = ok &&
      Check(extent[0] == x0 && extent[1] == x0 + 2 && extent[2] == 0 && extent[3] == 1 &&
              extent[4] == 0 && extent[5] == 1,
            which + " has the wrong extent");
    ok = ok && Check(std::abs(image->GetBounds()[0] - x0) < 1e-12, which + " has wrong x bounds");
    auto* density = image->GetPointData()->GetArray("density");
    ok = ok &&
      Check(density != nullptr && density->GetNumberOfTuples() == 12,
            which + " should have 12 density values");
    if (density)
    {
      bool match = true;
      for (vtkIdType i = 0; i < density->GetNumberOfTuples(); i++)
      {
        match = match && density->GetComponent(i, 0) == 10.0 * p + i;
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

  auto wrapped = fides::WrapExternal(&node);
  const std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };

  fides::io::DataSetReader reader(schema, fides::io::DataSetReader::DataModelInput::JSONString);
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  bool ok = Check(nBlocks.NumberOfItems == 0,
                  label + " with no blocks should report 0 blocks, got " +
                    std::to_string(nBlocks.NumberOfItems));

  auto container = reader.ReadDataSet(paths, fides::metadata::MetaData(), fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);
  ok = ok &&
    Check(output->GetNumberOfPartitions() == 0,
          label + " with no blocks should have 0 partitions, got " +
            std::to_string(output->GetNumberOfPartitions()));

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
