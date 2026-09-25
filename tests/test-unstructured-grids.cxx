//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/viskores/Adapter.h>

#include <adios2.h>

#include <viskores/CellShape.h>
#include <viskores/VectorAnalysis.h>
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/cont/UnknownArrayHandle.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

struct SourceSpec
{
  std::string Name;
  std::string FilenameMode;
  std::string Filename;
};

struct GridCase
{
  std::string Name;
  bool SingleType = true;
  fides::CellShape SingleShape = fides::CellShape::Triangle;
  std::vector<viskores::Vec3f> Points;
  std::vector<viskores::UInt8> CellTypes;
  std::vector<viskores::IdComponent> NumVerts;
  std::vector<viskores::Id> Connectivity;
};

struct BlockData
{
  std::vector<float> Points;
  std::vector<float> PointScalar;
  std::vector<float> PointVector;
  std::vector<float> CellScalar;
  std::vector<float> CellVector;
};

struct ReadConfig
{
  std::string Label;
  std::string DataModel;
  fides::io::DataSetReader::DataModelInput InputType =
    fides::io::DataSetReader::DataModelInput::JSONFile;
  std::unordered_map<std::string, std::string> Paths;
  std::size_t NumberOfBlocks = 1;
  bool SelectBlock = false;
  std::size_t SelectedBlock = 0;
};

bool Check(bool condition, const std::string& message)
{
  if (!condition)
    std::cerr << message << std::endl;
  return condition;
}

bool NearlyEqual(float lhs, float rhs)
{
  return std::fabs(lhs - rhs) <= 1e-5f;
}

bool NearlyEqual(const viskores::Vec3f& lhs, const viskores::Vec3f& rhs)
{
  return viskores::MagnitudeSquared(lhs - rhs) <= static_cast<viskores::FloatDefault>(1e-10);
}

std::string Sanitize(std::string value)
{
  for (char& c : value)
    if (!std::isalnum(static_cast<unsigned char>(c)))
      c = '-';
  return value;
}

std::vector<viskores::Vec3f> MakePoints(std::size_t nPoints)
{
  std::vector<viskores::Vec3f> points;
  points.reserve(nPoints);
  for (std::size_t i = 0; i < nPoints; ++i)
  {
    points.emplace_back(
      static_cast<float>(i % 5), static_cast<float>((i / 5) % 5), static_cast<float>(i / 25));
  }
  return points;
}

GridCase MakeSingleCase(const std::string& name,
                        fides::CellShape shape,
                        std::size_t nPoints,
                        const std::vector<std::vector<viskores::Id>>& cells)
{
  GridCase grid;
  grid.Name = name;
  grid.SingleType = true;
  grid.SingleShape = shape;
  grid.Points = MakePoints(nPoints);
  grid.CellTypes.assign(cells.size(), static_cast<viskores::UInt8>(shape));
  grid.NumVerts.assign(cells.size(), fides::GetCellShapeNumberOfPoints(shape));
  for (const auto& cell : cells)
    grid.Connectivity.insert(grid.Connectivity.end(), cell.begin(), cell.end());
  return grid;
}

GridCase MakeExplicitCase(const std::string& name,
                          std::size_t nPoints,
                          const std::vector<viskores::UInt8>& shapes,
                          const std::vector<std::vector<viskores::Id>>& cells)
{
  GridCase grid;
  grid.Name = name;
  grid.SingleType = false;
  grid.Points = MakePoints(nPoints);
  grid.CellTypes = shapes;
  for (const auto& cell : cells)
  {
    grid.NumVerts.push_back(static_cast<viskores::IdComponent>(cell.size()));
    grid.Connectivity.insert(grid.Connectivity.end(), cell.begin(), cell.end());
  }
  return grid;
}

std::vector<GridCase> MakeGridCases()
{
  std::vector<GridCase> grids;
  grids.push_back(MakeSingleCase("single-vertex", fides::CellShape::Vertex, 3, { { 0 }, { 2 } }));
  grids.push_back(MakeSingleCase("single-line", fides::CellShape::Line, 4, { { 0, 1 }, { 2, 3 } }));
  grids.push_back(
    MakeSingleCase("single-triangle", fides::CellShape::Triangle, 4, { { 0, 1, 2 }, { 0, 2, 3 } }));
  grids.push_back(
    MakeSingleCase("single-quad", fides::CellShape::Quad, 6, { { 0, 1, 4, 3 }, { 1, 2, 5, 4 } }));
  grids.push_back(MakeSingleCase(
    "single-tetrahedron", fides::CellShape::Tetra, 5, { { 0, 1, 2, 3 }, { 1, 2, 3, 4 } }));
  grids.push_back(MakeSingleCase("single-hexahedron",
                                 fides::CellShape::Hexahedron,
                                 12,
                                 { { 0, 1, 2, 3, 4, 5, 6, 7 }, { 1, 8, 9, 2, 5, 10, 11, 6 } }));
  grids.push_back(MakeSingleCase(
    "single-wedge", fides::CellShape::Wedge, 9, { { 0, 1, 2, 3, 4, 5 }, { 3, 4, 5, 6, 7, 8 } }));
  grids.push_back(MakeSingleCase(
    "single-pyramid", fides::CellShape::Pyramid, 8, { { 0, 1, 2, 3, 4 }, { 3, 2, 5, 6, 7 } }));

  grids.push_back(MakeExplicitCase("explicit-homogeneous-triangles",
                                   4,
                                   { viskores::CELL_SHAPE_TRIANGLE, viskores::CELL_SHAPE_TRIANGLE },
                                   { { 0, 1, 2 }, { 0, 2, 3 } }));
  grids.push_back(MakeExplicitCase("explicit-mixed-2d",
                                   6,
                                   { viskores::CELL_SHAPE_TRIANGLE, viskores::CELL_SHAPE_QUAD },
                                   { { 0, 1, 3 }, { 1, 2, 5, 4 } }));
  grids.push_back(MakeExplicitCase("explicit-mixed-3d",
                                   23,
                                   { viskores::CELL_SHAPE_TETRA,
                                     viskores::CELL_SHAPE_HEXAHEDRON,
                                     viskores::CELL_SHAPE_WEDGE,
                                     viskores::CELL_SHAPE_PYRAMID },
                                   { { 0, 1, 2, 3 },
                                     { 4, 5, 6, 7, 8, 9, 10, 11 },
                                     { 12, 13, 14, 15, 16, 17 },
                                     { 18, 19, 20, 21, 22 } }));
  return grids;
}

viskores::Vec3f ExpectedPoint(const GridCase& grid, std::size_t index, std::size_t block)
{
  viskores::Vec3f point = grid.Points[index];
  point[0] += static_cast<float>(block) * 20.f;
  return point;
}

float ExpectedPointScalar(std::size_t index, std::size_t block)
{
  return 100.f + static_cast<float>(block) * 1000.f + static_cast<float>(index) * 1.25f;
}

viskores::Vec3f ExpectedPointVector(std::size_t index, std::size_t block)
{
  const float base = 200.f + static_cast<float>(block) * 1000.f + static_cast<float>(index) * 3.f;
  return { base, base + 1.f, base + 2.f };
}

float ExpectedCellScalar(std::size_t index, std::size_t block)
{
  return 300.f + static_cast<float>(block) * 1000.f + static_cast<float>(index) * 2.5f;
}

viskores::Vec3f ExpectedCellVector(std::size_t index, std::size_t block)
{
  const float base = 400.f + static_cast<float>(block) * 1000.f + static_cast<float>(index) * 4.f;
  return { base, base + 1.f, base + 2.f };
}

BlockData MakeBlockData(const GridCase& grid, std::size_t block)
{
  BlockData data;
  data.Points.reserve(grid.Points.size() * 3);
  data.PointScalar.reserve(grid.Points.size());
  data.PointVector.reserve(grid.Points.size() * 3);
  data.CellScalar.reserve(grid.CellTypes.size());
  data.CellVector.reserve(grid.CellTypes.size() * 3);

  for (std::size_t i = 0; i < grid.Points.size(); ++i)
  {
    const auto point = ExpectedPoint(grid, i, block);
    data.Points.push_back(point[0]);
    data.Points.push_back(point[1]);
    data.Points.push_back(point[2]);
    data.PointScalar.push_back(ExpectedPointScalar(i, block));

    const auto vec = ExpectedPointVector(i, block);
    data.PointVector.push_back(vec[0]);
    data.PointVector.push_back(vec[1]);
    data.PointVector.push_back(vec[2]);
  }

  for (std::size_t i = 0; i < grid.CellTypes.size(); ++i)
  {
    data.CellScalar.push_back(ExpectedCellScalar(i, block));

    const auto vec = ExpectedCellVector(i, block);
    data.CellVector.push_back(vec[0]);
    data.CellVector.push_back(vec[1]);
    data.CellVector.push_back(vec[2]);
  }

  return data;
}

std::vector<std::int64_t> ConnectivityAsInt64(const GridCase& grid)
{
  std::vector<std::int64_t> values;
  values.reserve(grid.Connectivity.size());
  for (auto value : grid.Connectivity)
    values.push_back(static_cast<std::int64_t>(value));
  return values;
}

std::vector<std::int32_t> NumVertsAsInt32(const GridCase& grid)
{
  std::vector<std::int32_t> values;
  values.reserve(grid.NumVerts.size());
  for (auto value : grid.NumVerts)
    values.push_back(static_cast<std::int32_t>(value));
  return values;
}

std::vector<std::uint8_t> CellTypesAsUInt8(const GridCase& grid)
{
  std::vector<std::uint8_t> values;
  values.reserve(grid.CellTypes.size());
  for (auto value : grid.CellTypes)
    values.push_back(static_cast<std::uint8_t>(value));
  return values;
}

void AddCommonAttributes(adios2::IO& io, const GridCase& grid)
{
  const std::array<std::string, 4> fieldNames = {
    "point_scalar", "point_vector", "cell_scalar", "cell_vector"
  };
  const std::array<std::string, 4> fieldAssociations = {
    "points", "points", "cell_set", "cell_set"
  };
  const std::array<std::string, 4> fieldVectors = { "false", "true", "false", "true" };

  io.DefineAttribute<std::string>("Fides_Coordinates_Variable", "points");
  io.DefineAttribute<std::string>("Fides_Connectivity_Variable", "connectivity");
  io.DefineAttribute<std::string>("Fides_Variable_List", fieldNames.data(), fieldNames.size());
  io.DefineAttribute<std::string>(
    "Fides_Variable_Associations", fieldAssociations.data(), fieldAssociations.size());
  io.DefineAttribute<std::string>(
    "Fides_Variable_Vectors", fieldVectors.data(), fieldVectors.size());

  if (grid.SingleType)
  {
    io.DefineAttribute<std::string>("Fides_Data_Model", "unstructured_single");
    io.DefineAttribute<std::string>("Fides_Cell_Type",
                                    fides::ConvertCellShapeToString(grid.SingleShape));
  }
  else
  {
    io.DefineAttribute<std::string>("Fides_Data_Model", "unstructured");
    io.DefineAttribute<std::string>("Fides_Cell_Types_Variable", "cell_types");
    io.DefineAttribute<std::string>("Fides_Num_Vertices_Variable", "num_verts");
  }
}

std::string MakeDataSourcesJSON(const std::vector<SourceSpec>& sources)
{
  std::ostringstream json;
  json << "    \"data_sources\": [\n";
  for (std::size_t i = 0; i < sources.size(); ++i)
  {
    const auto& source = sources[i];
    json << "      {\n";
    json << "        \"name\": \"" << source.Name << "\",\n";
    json << "        \"filename_mode\": \"" << source.FilenameMode << "\"";
    if (!source.Filename.empty())
      json << ",\n        \"filename\": \"" << source.Filename << "\"\n";
    else
      json << "\n";
    json << "      }";
    if (i + 1 < sources.size())
      json << ",";
    json << "\n";
  }
  json << "    ],\n";
  return json.str();
}

std::string MakeFieldJSON(const std::string& name,
                          const std::string& association,
                          const std::string& source,
                          bool isVector)
{
  std::ostringstream json;
  json << "      {\n";
  json << "        \"name\": \"" << name << "\",\n";
  json << "        \"association\": \"" << association << "\",\n";
  json << "        \"array\": {\n";
  json << "          \"array_type\": \"basic\",\n";
  json << "          \"data_source\": \"" << source << "\",\n";
  json << "          \"variable\": \"" << name << "\",\n";
  json << "          \"is_vector\": \"" << (isVector ? "true" : "false") << "\"\n";
  json << "        }\n";
  json << "      }";
  return json.str();
}

std::string MakeJSON(const GridCase& grid,
                     const std::vector<SourceSpec>& sources,
                     const std::string& meshSource,
                     const std::string& fieldSource)
{
  std::ostringstream json;
  json << "{\n";
  json << "  \"unstructured_grid_test\": {\n";
  json << MakeDataSourcesJSON(sources);
  json << "    \"coordinate_system\": {\n";
  json << "      \"array\": {\n";
  json << "        \"array_type\": \"basic\",\n";
  json << "        \"data_source\": \"" << meshSource << "\",\n";
  json << "        \"variable\": \"points\",\n";
  json << "        \"is_vector\": \"true\",\n";
  json << "        \"static\": true\n";
  json << "      }\n";
  json << "    },\n";
  json << "    \"cell_set\": {\n";
  if (grid.SingleType)
  {
    json << "      \"cell_set_type\": \"single_type\",\n";
    json << "      \"cell_type\": \"" << fides::ConvertCellShapeToString(grid.SingleShape)
         << "\",\n";
    json << "      \"data_source\": \"" << meshSource << "\",\n";
    json << "      \"variable\": \"connectivity\",\n";
    json << "      \"static\": true\n";
  }
  else
  {
    json << "      \"cell_set_type\": \"explicit\",\n";
    json << "      \"connectivity\": {\n";
    json << "        \"array_type\": \"basic\",\n";
    json << "        \"data_source\": \"" << meshSource << "\",\n";
    json << "        \"variable\": \"connectivity\",\n";
    json << "        \"static\": true\n";
    json << "      },\n";
    json << "      \"cell_types\": {\n";
    json << "        \"array_type\": \"basic\",\n";
    json << "        \"data_source\": \"" << meshSource << "\",\n";
    json << "        \"variable\": \"cell_types\",\n";
    json << "        \"static\": true\n";
    json << "      },\n";
    json << "      \"number_of_vertices\": {\n";
    json << "        \"array_type\": \"basic\",\n";
    json << "        \"data_source\": \"" << meshSource << "\",\n";
    json << "        \"variable\": \"num_verts\",\n";
    json << "        \"static\": true\n";
    json << "      },\n";
    json << "      \"static\": true\n";
  }
  json << "    },\n";
  json << "    \"fields\": [\n";
  json << MakeFieldJSON("point_scalar", "points", fieldSource, false) << ",\n";
  json << MakeFieldJSON("point_vector", "points", fieldSource, true) << ",\n";
  json << MakeFieldJSON("cell_scalar", "cell_set", fieldSource, false) << ",\n";
  json << MakeFieldJSON("cell_vector", "cell_set", fieldSource, true) << "\n";
  json << "    ]\n";
  json << "  }\n";
  json << "}\n";
  return json.str();
}

void WriteTextFile(const std::string& fileName, const std::string& contents)
{
  std::ofstream out(fileName);
  out << contents;
}

void WriteDataFile(const std::string& fileName,
                   const GridCase& grid,
                   std::size_t nBlocks,
                   const std::string& schema = "",
                   bool predefinedAttributes = false)
{
  std::filesystem::remove_all(fileName);

#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif

  auto io = adios.DeclareIO("test-unstructured-grids");
  io.SetEngine("BPFile");
  if (!schema.empty())
    io.DefineAttribute<std::string>("fides/schema", schema);
  if (predefinedAttributes)
    AddCommonAttributes(io, grid);

  const adios2::Dims pointShape{ grid.Points.size(), 3 };
  const adios2::Dims pointScalarShape{ grid.Points.size() };
  const adios2::Dims pointVectorShape{ grid.Points.size(), 3 };
  const adios2::Dims cellScalarShape{ grid.CellTypes.size() };
  const adios2::Dims cellVectorShape{ grid.CellTypes.size(), 3 };
  const adios2::Dims connShape{ grid.Connectivity.size() };
  const adios2::Dims numVertsShape{ grid.NumVerts.size() };

  auto pointsVar = io.DefineVariable<float>("points", {}, {}, pointShape);
  auto connectivityVar = io.DefineVariable<std::int64_t>("connectivity", {}, {}, connShape);
  auto pointScalarVar = io.DefineVariable<float>("point_scalar", {}, {}, pointScalarShape);
  auto pointVectorVar = io.DefineVariable<float>("point_vector", {}, {}, pointVectorShape);
  auto cellScalarVar = io.DefineVariable<float>("cell_scalar", {}, {}, cellScalarShape);
  auto cellVectorVar = io.DefineVariable<float>("cell_vector", {}, {}, cellVectorShape);
  adios2::Variable<std::uint8_t> cellTypesVar;
  adios2::Variable<std::int32_t> numVertsVar;
  if (!grid.SingleType)
  {
    cellTypesVar = io.DefineVariable<std::uint8_t>("cell_types", {}, {}, numVertsShape);
    numVertsVar = io.DefineVariable<std::int32_t>("num_verts", {}, {}, numVertsShape);
  }

  auto writer = io.Open(fileName, adios2::Mode::Write);
  const auto connectivity = ConnectivityAsInt64(grid);
  const auto cellTypes = CellTypesAsUInt8(grid);
  const auto numVerts = NumVertsAsInt32(grid);

  writer.BeginStep();
  for (std::size_t block = 0; block < nBlocks; ++block)
  {
    const auto blockData = MakeBlockData(grid, block);
    writer.Put(pointsVar, blockData.Points.data(), adios2::Mode::Sync);
    writer.Put(connectivityVar, connectivity.data(), adios2::Mode::Sync);
    if (!grid.SingleType)
    {
      writer.Put(cellTypesVar, cellTypes.data(), adios2::Mode::Sync);
      writer.Put(numVertsVar, numVerts.data(), adios2::Mode::Sync);
    }
    writer.Put(pointScalarVar, blockData.PointScalar.data(), adios2::Mode::Sync);
    writer.Put(pointVectorVar, blockData.PointVector.data(), adios2::Mode::Sync);
    writer.Put(cellScalarVar, blockData.CellScalar.data(), adios2::Mode::Sync);
    writer.Put(cellVectorVar, blockData.CellVector.data(), adios2::Mode::Sync);
  }
  writer.EndStep();
  writer.Close();
}

bool ValidateFieldMetadata(const fides::metadata::MetaData& metadata, const std::string& label)
{
  using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;
  const auto& fields = metadata.Get<FieldInfoType>(fides::keys::FIELDS());
  bool result = Check(fields.Data.size() == 4,
                      label + ": expected 4 fields, got " + std::to_string(fields.Data.size()));

  const std::set<std::pair<std::string, fides::FieldAssociation>> expected = {
    { "point_scalar", fides::FieldAssociation::Points },
    { "point_vector", fides::FieldAssociation::Points },
    { "cell_scalar", fides::FieldAssociation::Cells },
    { "cell_vector", fides::FieldAssociation::Cells }
  };
  std::set<std::pair<std::string, fides::FieldAssociation>> actual;
  for (const auto& field : fields.Data)
    actual.insert({ field.Name, field.Association });

  for (const auto& field : expected)
    result =
      Check(actual.find(field) != actual.end(), label + ": missing field " + field.first) && result;

  return result;
}

template <typename VecLike>
viskores::Vec3f MakeVec3f(const VecLike& value)
{
  return { static_cast<viskores::FloatDefault>(value[0]),
           static_cast<viskores::FloatDefault>(value[1]),
           static_cast<viskores::FloatDefault>(value[2]) };
}

template <typename ArrayType, typename ExpectedFunctor>
bool ValidateVec3TypedArray(const ArrayType& array,
                            std::size_t expectedSize,
                            const ExpectedFunctor& expectedFunctor,
                            const std::string& label,
                            const std::string& valueName)
{
  auto portal = array.ReadPortal();
  bool result = Check(static_cast<std::size_t>(portal.GetNumberOfValues()) == expectedSize,
                      label + ": wrong tuple count for " + valueName);
  if (!result)
    return result;

  for (std::size_t i = 0; i < expectedSize; ++i)
  {
    const auto expected = expectedFunctor(i);
    const auto actual = MakeVec3f(portal.Get(static_cast<viskores::Id>(i)));
    result =
      Check(NearlyEqual(actual, expected), label + ": wrong value for " + valueName) && result;
  }
  return result;
}

template <typename ComponentType, typename ExpectedFunctor>
bool ValidateVec3Components(const viskores::cont::UnknownArrayHandle& array,
                            std::size_t expectedSize,
                            const ExpectedFunctor& expectedFunctor,
                            const std::string& label,
                            const std::string& valueName)
{
  return ValidateVec3TypedArray(array.ExtractArrayFromComponents<ComponentType>(),
                                expectedSize,
                                expectedFunctor,
                                label,
                                valueName);
}

template <typename ExpectedFunctor>
bool ValidateVec3Array(const viskores::cont::UnknownArrayHandle& array,
                       std::size_t expectedSize,
                       const ExpectedFunctor& expectedFunctor,
                       const std::string& label,
                       const std::string& valueName)
{
  if (array.GetNumberOfComponentsFlat() != 3)
  {
    return Check(false,
                 label + ": expected 3 components for " + valueName + ", got " +
                   std::to_string(array.GetNumberOfComponentsFlat()));
  }

  if (array.IsBaseComponentType<float>())
    return ValidateVec3Components<float>(array, expectedSize, expectedFunctor, label, valueName);
  if (array.IsBaseComponentType<double>())
    return ValidateVec3Components<double>(array, expectedSize, expectedFunctor, label, valueName);

  return Check(false,
               label + ": unsupported component type for " + valueName + " (" +
                 array.GetValueTypeName() + ", " + array.GetStorageTypeName() + ")");
}

bool ValidateCoordinates(const viskores::cont::DataSet& dataSet,
                         const GridCase& grid,
                         std::size_t block,
                         const std::string& label)
{
  const auto coords = dataSet.GetCoordinateSystem().GetData();
  return ValidateVec3Array(
    coords,
    grid.Points.size(),
    [&](std::size_t index) { return ExpectedPoint(grid, index, block); },
    label,
    "coordinates");
}

template <typename CellSetType>
bool ValidateCellConnectivity(const CellSetType& cellSet,
                              const GridCase& grid,
                              std::size_t cellIndex,
                              std::size_t& connOffset,
                              const std::string& label)
{
  const auto nVerts = grid.NumVerts[cellIndex];
  bool result =
    Check(cellSet.GetNumberOfPointsInCell(static_cast<viskores::Id>(cellIndex)) == nVerts,
          label + ": wrong number of vertices for cell " + std::to_string(cellIndex));

  viskores::cont::ArrayHandle<viskores::Id> ids;
  cellSet.GetIndices(static_cast<viskores::Id>(cellIndex), ids);
  auto portal = ids.ReadPortal();
  for (viskores::IdComponent i = 0; i < nVerts; ++i)
  {
    const auto expected = grid.Connectivity[connOffset + static_cast<std::size_t>(i)];
    result = Check(portal.Get(i) == expected,
                   label + ": wrong connectivity for cell " + std::to_string(cellIndex)) &&
      result;
  }
  connOffset += static_cast<std::size_t>(nVerts);
  return result;
}

bool ValidateCellSet(const viskores::cont::DataSet& dataSet,
                     const GridCase& grid,
                     const std::string& label)
{
  bool result =
    Check(dataSet.GetNumberOfCells() == static_cast<viskores::Id>(grid.CellTypes.size()),
          label + ": wrong cell count");
  if (!result)
    return result;

  std::size_t connOffset = 0;
  if (grid.SingleType)
  {
    result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>(),
                   label + ": expected CellSetSingleType") &&
      result;
    auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
    result = Check(cellSet.GetCellShapeAsId() == grid.CellTypes[0],
                   label + ": wrong single-type cell shape") &&
      result;
    for (std::size_t i = 0; i < grid.CellTypes.size(); ++i)
      result = ValidateCellConnectivity(cellSet, grid, i, connOffset, label) && result;
  }
  else
  {
    result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetExplicit<>>(),
                   label + ": expected CellSetExplicit") &&
      result;
    auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetExplicit<>>();
    for (std::size_t i = 0; i < grid.CellTypes.size(); ++i)
    {
      result = Check(cellSet.GetCellShape(static_cast<viskores::Id>(i)) == grid.CellTypes[i],
                     label + ": wrong explicit cell shape") &&
        result;
      result = ValidateCellConnectivity(cellSet, grid, i, connOffset, label) && result;
    }
  }
  return result;
}

bool ValidateScalarField(const viskores::cont::DataSet& dataSet,
                         const std::string& name,
                         bool pointField,
                         std::size_t expectedSize,
                         std::size_t block,
                         const std::string& label)
{
  bool result = Check(pointField ? dataSet.HasPointField(name) : dataSet.HasCellField(name),
                      label + ": missing field " + name);
  if (!result)
    return result;

  auto array = dataSet.GetField(name).GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
  auto portal = array.ReadPortal();
  result = Check(static_cast<std::size_t>(portal.GetNumberOfValues()) == expectedSize,
                 label + ": wrong tuple count for " + name) &&
    result;
  if (!result)
    return result;

  for (std::size_t i = 0; i < expectedSize; ++i)
  {
    const float expected =
      pointField ? ExpectedPointScalar(i, block) : ExpectedCellScalar(i, block);
    result = Check(NearlyEqual(portal.Get(static_cast<viskores::Id>(i)), expected),
                   label + ": wrong value for " + name) &&
      result;
  }
  return result;
}

bool ValidateVectorField(const viskores::cont::DataSet& dataSet,
                         const std::string& name,
                         bool pointField,
                         std::size_t expectedSize,
                         std::size_t block,
                         const std::string& label)
{
  bool result = Check(pointField ? dataSet.HasPointField(name) : dataSet.HasCellField(name),
                      label + ": missing field " + name);
  if (!result)
    return result;

  return ValidateVec3Array(
    dataSet.GetField(name).GetData(),
    expectedSize,
    [&](std::size_t index) {
      return pointField ? ExpectedPointVector(index, block) : ExpectedCellVector(index, block);
    },
    label,
    name);
}

bool ValidatePartition(const viskores::cont::DataSet& dataSet,
                       const GridCase& grid,
                       std::size_t block,
                       const std::string& label)
{
  bool result = Check(dataSet.GetNumberOfPoints() == static_cast<viskores::Id>(grid.Points.size()),
                      label + ": wrong point count");
  result = ValidateCoordinates(dataSet, grid, block, label) && result;
  result = ValidateCellSet(dataSet, grid, label) && result;
  result =
    ValidateScalarField(dataSet, "point_scalar", true, grid.Points.size(), block, label) && result;
  result =
    ValidateVectorField(dataSet, "point_vector", true, grid.Points.size(), block, label) && result;
  result =
    ValidateScalarField(dataSet, "cell_scalar", false, grid.CellTypes.size(), block, label) &&
    result;
  result =
    ValidateVectorField(dataSet, "cell_vector", false, grid.CellTypes.size(), block, label) &&
    result;
  return result;
}

int ReadAndValidate(const GridCase& grid, const ReadConfig& config)
{
  bool result = true;
  fides::io::DataSetReader reader(config.DataModel, config.InputType);
  auto metadata = reader.ReadMetaData(config.Paths);
  const auto& nBlocks = metadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  result = Check(nBlocks.NumberOfItems == config.NumberOfBlocks,
                 config.Label + ": expected " + std::to_string(config.NumberOfBlocks) +
                   " blocks, got " + std::to_string(nBlocks.NumberOfItems)) &&
    result;
  result = ValidateFieldMetadata(metadata, config.Label) && result;

  fides::metadata::MetaData selections;
  if (config.SelectBlock)
  {
    fides::metadata::Vector<size_t> blockSelection;
    blockSelection.Data.push_back(config.SelectedBlock);
    selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  }

  auto ir = reader.ReadDataSet(config.Paths, selections);
  viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
  const std::size_t expectedPartitions = config.SelectBlock ? 1 : config.NumberOfBlocks;
  result = Check(output.GetNumberOfPartitions() == static_cast<viskores::Id>(expectedPartitions),
                 config.Label + ": wrong partition count") &&
    result;
  if (output.GetNumberOfPartitions() != static_cast<viskores::Id>(expectedPartitions))
    return 1;

  for (viskores::Id i = 0; i < output.GetNumberOfPartitions(); ++i)
  {
    const std::size_t block =
      config.SelectBlock ? config.SelectedBlock : static_cast<std::size_t>(i);
    result = ValidatePartition(output.GetPartition(i), grid, block, config.Label) && result;
  }
  return result ? 0 : 1;
}

int ReadAndValidateJSONFileAndSchemaAttribute(const GridCase& grid,
                                              const std::string& base,
                                              const std::string& jsonFile,
                                              const std::string& schemaFile,
                                              ReadConfig config)
{
  int retVal = 0;

  // Validate the schema from a JSON file first.
  config.Label = base + "-json-file";
  config.DataModel = jsonFile;
  config.InputType = fides::io::DataSetReader::DataModelInput::JSONFile;
  retVal |= ReadAndValidate(grid, config);

  // Then validate the same JSON schema stored as the BP fides/schema attribute.
  config.Label = base + "-schema-attribute";
  config.DataModel = schemaFile;
  config.InputType = fides::io::DataSetReader::DataModelInput::BPFile;
  retVal |= ReadAndValidate(grid, config);

  return retVal;
}

int RunInputJSONFileCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-json-file-input");
  const auto bpFile = base + ".bp";
  const auto jsonFile = base + ".json";
  const auto schema = MakeJSON(grid, { { "source", "input", "" } }, "source", "source");
  WriteDataFile(bpFile, grid, 1, schema);
  WriteTextFile(jsonFile, schema);

  ReadConfig config;
  config.Paths["source"] = bpFile;
  return ReadAndValidateJSONFileAndSchemaAttribute(grid, base, jsonFile, bpFile, config);
}

int RunJSONStringCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-json-string");
  const auto bpFile = base + ".bp";
  WriteDataFile(bpFile, grid, 1);

  ReadConfig config;
  config.Label = base;
  config.DataModel = MakeJSON(grid, { { "source", "input", "" } }, "source", "source");
  config.InputType = fides::io::DataSetReader::DataModelInput::JSONString;
  config.Paths["source"] = bpFile;
  return ReadAndValidate(grid, config);
}

int RunRelativeJSONFileCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-json-file-relative");
  const auto bpFile = base + ".bp";
  const auto jsonFile = base + ".json";
  const auto schema = MakeJSON(grid, { { "source", "relative", bpFile } }, "source", "source");
  WriteDataFile(bpFile, grid, 1, schema);
  WriteTextFile(jsonFile, schema);

  ReadConfig config;
  return ReadAndValidateJSONFileAndSchemaAttribute(grid, base, jsonFile, bpFile, config);
}

int RunPredefinedCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-predefined");
  const auto bpFile = base + ".bp";
  WriteDataFile(bpFile, grid, 1, "", true);

  ReadConfig config;
  config.Label = base;
  config.DataModel = bpFile;
  config.InputType = fides::io::DataSetReader::DataModelInput::BPFile;
  config.Paths["source"] = bpFile;
  return ReadAndValidate(grid, config);
}

int RunMultiSourceCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-multi-source");
  const auto meshFile = base + "-mesh.bp";
  const auto fieldsFile = base + "-fields.bp";
  const auto jsonFile = base + ".json";
  const auto schema =
    MakeJSON(grid, { { "mesh", "input", "" }, { "fields", "input", "" } }, "mesh", "fields");
  WriteDataFile(meshFile, grid, 1, schema);
  WriteDataFile(fieldsFile, grid, 1);
  WriteTextFile(jsonFile, schema);

  ReadConfig config;
  config.Paths["mesh"] = meshFile;
  config.Paths["fields"] = fieldsFile;
  return ReadAndValidateJSONFileAndSchemaAttribute(grid, base, jsonFile, meshFile, config);
}

int RunBlockSelectionCase(const GridCase& grid)
{
  const auto base = Sanitize(grid.Name + "-block-selection");
  const auto bpFile = base + ".bp";
  const auto jsonFile = base + ".json";
  const auto schema = MakeJSON(grid, { { "source", "input", "" } }, "source", "source");
  WriteDataFile(bpFile, grid, 2, schema);
  WriteTextFile(jsonFile, schema);

  ReadConfig config;
  config.Paths["source"] = bpFile;
  config.NumberOfBlocks = 2;
  config.SelectBlock = true;
  config.SelectedBlock = 1;
  return ReadAndValidateJSONFileAndSchemaAttribute(grid, base, jsonFile, bpFile, config);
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

  int retVal = 0;
  const auto grids = MakeGridCases();

  for (const auto& grid : grids)
  {
    retVal |= RunInputJSONFileCase(grid);
    retVal |= RunJSONStringCase(grid);
    retVal |= RunRelativeJSONFileCase(grid);
    retVal |= RunPredefinedCase(grid);
    retVal |= RunMultiSourceCase(grid);
    retVal |= RunBlockSelectionCase(grid);
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
