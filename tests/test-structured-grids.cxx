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
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include <adios2.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

enum class GridType
{
  Uniform,
  Rectilinear,
  Structured
};

enum class DimensionSource
{
  Inline,
  ArrayVariable,
  PointVariableDimensions,
  CellVariableDimensions
};

enum class ModelSource
{
  ExternalJSON,
  EmbeddedSchema,
  PredefinedAttribute
};

struct GridCase
{
  std::string Name;
  viskores::Id3 Dims;
  int LogicalDimension;
};

struct TestCase
{
  GridType Grid;
  GridCase Dims;
  DimensionSource DimSource;
  ModelSource Model;
  bool UseDimensionVariable;
};

const viskores::Vec3f Origin(1.25f, -2.5f, 3.75f);
const viskores::Vec3f Spacing(0.5f, 1.25f, 2.0f);

bool NearlyEqual(double lhs, double rhs, double eps = 1e-5)
{
  return std::abs(lhs - rhs) <= eps;
}

std::string GridName(GridType grid)
{
  switch (grid)
  {
    case GridType::Uniform:
      return "uniform";
    case GridType::Rectilinear:
      return "rectilinear";
    case GridType::Structured:
      return "structured";
  }
  return "unknown";
}

std::string DimensionSourceName(DimensionSource source)
{
  switch (source)
  {
    case DimensionSource::Inline:
      return "inline";
    case DimensionSource::ArrayVariable:
      return "array-variable";
    case DimensionSource::PointVariableDimensions:
      return "point-variable-dimensions";
    case DimensionSource::CellVariableDimensions:
      return "cell-variable-dimensions";
  }
  return "unknown";
}

std::string ModelSourceName(ModelSource source, bool useDimensionVariable)
{
  switch (source)
  {
    case ModelSource::ExternalJSON:
      return "external-json";
    case ModelSource::EmbeddedSchema:
      return "embedded-schema";
    case ModelSource::PredefinedAttribute:
      return useDimensionVariable ? "predefined-dimension-variable" : "predefined-array-variable";
  }
  return "unknown";
}

std::string TestName(const TestCase& test)
{
  std::ostringstream out;
  out << GridName(test.Grid) << '-' << test.Dims.Name << '-' << DimensionSourceName(test.DimSource)
      << '-' << ModelSourceName(test.Model, test.UseDimensionVariable);
  return out.str();
}

bool Check(bool condition, const std::string& message)
{
  if (!condition)
    std::cerr << message << std::endl;
  return condition;
}

std::size_t NumberOfPoints(const viskores::Id3& dims)
{
  return static_cast<std::size_t>(dims[0] * dims[1] * dims[2]);
}

viskores::Id3 CellDimensions(const GridCase& dims)
{
  return viskores::Id3(dims.Dims[0] - 1,
                       dims.LogicalDimension >= 2 ? dims.Dims[1] - 1 : 1,
                       dims.LogicalDimension == 3 ? dims.Dims[2] - 1 : 1);
}

std::size_t NumberOfCells(const GridCase& dims)
{
  auto cellDims = CellDimensions(dims);
  return static_cast<std::size_t>(cellDims[0] * cellDims[1] * cellDims[2]);
}

std::vector<std::size_t> ReversedPointShape(const viskores::Id3& dims)
{
  return { static_cast<std::size_t>(dims[2]),
           static_cast<std::size_t>(dims[1]),
           static_cast<std::size_t>(dims[0]) };
}

std::vector<std::size_t> CellShape(const GridCase& dims)
{
  auto cellDims = CellDimensions(dims);
  if (dims.LogicalDimension == 1)
    return { static_cast<std::size_t>(cellDims[0]) };
  if (dims.LogicalDimension == 2)
    return { static_cast<std::size_t>(cellDims[1]), static_cast<std::size_t>(cellDims[0]) };
  return { static_cast<std::size_t>(cellDims[2]),
           static_cast<std::size_t>(cellDims[1]),
           static_cast<std::size_t>(cellDims[0]) };
}

std::vector<std::size_t> VectorShape(std::vector<std::size_t> shape)
{
  shape.push_back(3);
  return shape;
}

adios2::Dims ToDims(const std::vector<std::size_t>& shape)
{
  return adios2::Dims(shape.begin(), shape.end());
}

template <typename T>
adios2::Variable<T> DefineArray(adios2::IO& io,
                                const std::string& name,
                                const std::vector<std::size_t>& shape)
{
  adios2::Dims adiosShape = ToDims(shape);
  adios2::Dims start(adiosShape.size(), 0);
  return io.DefineVariable<T>(name, adiosShape, start, adiosShape, adios2::ConstantDims);
}

std::size_t PointIndex(const viskores::Id3& dims, viskores::Id i, viskores::Id j, viskores::Id k)
{
  return static_cast<std::size_t>((k * dims[1] + j) * dims[0] + i);
}

std::size_t CellIndex(const GridCase& dims, viskores::Id i, viskores::Id j, viskores::Id k)
{
  auto cellDims = CellDimensions(dims);
  return static_cast<std::size_t>((k * cellDims[1] + j) * cellDims[0] + i);
}

void PointLogicalIndex(const viskores::Id3& dims,
                       std::size_t index,
                       viskores::Id& i,
                       viskores::Id& j,
                       viskores::Id& k)
{
  i = static_cast<viskores::Id>(index % static_cast<std::size_t>(dims[0]));
  index /= static_cast<std::size_t>(dims[0]);
  j = static_cast<viskores::Id>(index % static_cast<std::size_t>(dims[1]));
  k = static_cast<viskores::Id>(index / static_cast<std::size_t>(dims[1]));
}

void CellLogicalIndex(const GridCase& dims,
                      std::size_t index,
                      viskores::Id& i,
                      viskores::Id& j,
                      viskores::Id& k)
{
  auto cellDims = CellDimensions(dims);
  i = static_cast<viskores::Id>(index % static_cast<std::size_t>(cellDims[0]));
  index /= static_cast<std::size_t>(cellDims[0]);
  j = static_cast<viskores::Id>(index % static_cast<std::size_t>(cellDims[1]));
  k = static_cast<viskores::Id>(index / static_cast<std::size_t>(cellDims[1]));
}

float PointScalarValue(viskores::Id i, viskores::Id j, viskores::Id k)
{
  return 1000.f + static_cast<float>(i) + 10.f * static_cast<float>(j) +
    100.f * static_cast<float>(k);
}

float CellScalarValue(viskores::Id i, viskores::Id j, viskores::Id k)
{
  return 2000.f + static_cast<float>(i) + 10.f * static_cast<float>(j) +
    100.f * static_cast<float>(k);
}

viskores::Vec3f PointVectorValue(viskores::Id i, viskores::Id j, viskores::Id k)
{
  float base = PointScalarValue(i, j, k);
  return viskores::Vec3f(base + 0.125f, base + 0.25f, base + 0.5f);
}

viskores::Vec3f CellVectorValue(viskores::Id i, viskores::Id j, viskores::Id k)
{
  float base = CellScalarValue(i, j, k);
  return viskores::Vec3f(base + 0.625f, base + 0.75f, base + 0.875f);
}

float RectCoordValue(int axis, viskores::Id index)
{
  float axisOffset = 20.0f;
  if (axis == 0)
    axisOffset = 0.0f;
  else if (axis == 1)
    axisOffset = 10.0f;
  return Origin[axis] + axisOffset + Spacing[axis] * static_cast<float>(index) +
    0.125f * static_cast<float>(index * index);
}

viskores::Vec3f StructuredCoordValue(viskores::Id i, viskores::Id j, viskores::Id k)
{
  return viskores::Vec3f(Origin[0] + Spacing[0] * static_cast<float>(i) +
                           0.01f * static_cast<float>(j) + 0.02f * static_cast<float>(k),
                         Origin[1] + Spacing[1] * static_cast<float>(j) +
                           0.03f * static_cast<float>(i),
                         Origin[2] + Spacing[2] * static_cast<float>(k) +
                           0.04f * static_cast<float>(i) + 0.05f * static_cast<float>(j));
}

std::vector<float> MakePointScalars(const viskores::Id3& dims)
{
  std::vector<float> values;
  values.reserve(NumberOfPoints(dims));
  for (viskores::Id k = 0; k < dims[2]; ++k)
  {
    for (viskores::Id j = 0; j < dims[1]; ++j)
    {
      for (viskores::Id i = 0; i < dims[0]; ++i)
      {
        values.push_back(PointScalarValue(i, j, k));
      }
    }
  }
  return values;
}

std::vector<float> MakePointVectors(const viskores::Id3& dims)
{
  std::vector<float> values;
  values.reserve(NumberOfPoints(dims) * 3);
  for (viskores::Id k = 0; k < dims[2]; ++k)
  {
    for (viskores::Id j = 0; j < dims[1]; ++j)
    {
      for (viskores::Id i = 0; i < dims[0]; ++i)
      {
        auto vec = PointVectorValue(i, j, k);
        values.push_back(vec[0]);
        values.push_back(vec[1]);
        values.push_back(vec[2]);
      }
    }
  }
  return values;
}

std::vector<float> MakeCellScalars(const GridCase& dims)
{
  std::vector<float> values;
  values.reserve(NumberOfCells(dims));
  auto cellDims = CellDimensions(dims);
  for (viskores::Id k = 0; k < cellDims[2]; ++k)
  {
    for (viskores::Id j = 0; j < cellDims[1]; ++j)
    {
      for (viskores::Id i = 0; i < cellDims[0]; ++i)
      {
        values.push_back(CellScalarValue(i, j, k));
      }
    }
  }
  return values;
}

std::vector<float> MakeCellVectors(const GridCase& dims)
{
  std::vector<float> values;
  values.reserve(NumberOfCells(dims) * 3);
  auto cellDims = CellDimensions(dims);
  for (viskores::Id k = 0; k < cellDims[2]; ++k)
  {
    for (viskores::Id j = 0; j < cellDims[1]; ++j)
    {
      for (viskores::Id i = 0; i < cellDims[0]; ++i)
      {
        auto vec = CellVectorValue(i, j, k);
        values.push_back(vec[0]);
        values.push_back(vec[1]);
        values.push_back(vec[2]);
      }
    }
  }
  return values;
}

std::vector<float> MakeStructuredCoordinates(const viskores::Id3& dims)
{
  std::vector<float> values;
  values.reserve(NumberOfPoints(dims) * 3);
  for (viskores::Id k = 0; k < dims[2]; ++k)
  {
    for (viskores::Id j = 0; j < dims[1]; ++j)
    {
      for (viskores::Id i = 0; i < dims[0]; ++i)
      {
        auto coord = StructuredCoordValue(i, j, k);
        values.push_back(coord[0]);
        values.push_back(coord[1]);
        values.push_back(coord[2]);
      }
    }
  }
  return values;
}

std::vector<float> MakeRectCoordinates(int axis, viskores::Id count)
{
  std::vector<float> values;
  values.reserve(static_cast<std::size_t>(count));
  for (viskores::Id i = 0; i < count; ++i)
  {
    values.push_back(RectCoordValue(axis, i));
  }
  return values;
}

std::string ValueArray(const std::vector<double>& values)
{
  std::ostringstream out;
  out << R"({"source":"array","values":[)";
  for (std::size_t i = 0; i < values.size(); ++i)
  {
    if (i > 0)
      out << ',';
    out << values[i];
  }
  out << "]}";
  return out.str();
}

std::string ValueArrayVariable(const std::string& variable)
{
  return R"({"source":"array_variable","data_source":"source","variable":")" + variable + R"("})";
}

std::string ValueVariableDimensions(const std::string& variable, bool cellAssociated)
{
  std::string value =
    R"({"source":"variable_dimensions","data_source":"source","variable":")" + variable + R"(")";
  if (cellAssociated)
    value += R"(,"association":"cell_set")";
  value += "}";
  return value;
}

std::string DimensionValue(const TestCase& test)
{
  switch (test.DimSource)
  {
    case DimensionSource::Inline:
      return ValueArray({ static_cast<double>(test.Dims.Dims[0]),
                          static_cast<double>(test.Dims.Dims[1]),
                          static_cast<double>(test.Dims.Dims[2]) });
    case DimensionSource::ArrayVariable:
      return ValueArrayVariable("dims");
    case DimensionSource::PointVariableDimensions:
      return ValueVariableDimensions("point_scalar", false);
    case DimensionSource::CellVariableDimensions:
      return ValueVariableDimensions("cell_scalar", true);
  }
  return "{}";
}

std::string BasicArray(const std::string& variable, bool isVector)
{
  std::string json =
    R"({"array_type":"basic","data_source":"source","variable":")" + variable + R"(")";
  json += isVector ? R"(,"is_vector":"true")" : R"(,"is_vector":"false")";
  json += "}";
  return json;
}

std::string FieldsJSON()
{
  std::ostringstream out;
  out << R"("fields":[)"
      << R"({"name":"point_scalar","association":"points","array":)"
      << BasicArray("point_scalar", false) << "},"
      << R"({"name":"point_vector","association":"points","array":)"
      << BasicArray("point_vector", true) << "},"
      << R"({"name":"cell_scalar","association":"cell_set","array":)"
      << BasicArray("cell_scalar", false) << "},"
      << R"({"name":"cell_vector","association":"cell_set","array":)"
      << BasicArray("cell_vector", true) << "}]";
  return out.str();
}

std::string SchemaJSON(const TestCase& test)
{
  const std::string dims = DimensionValue(test);
  std::ostringstream out;
  out
    << R"({"structured_grid_matrix":{"data_sources":[{"name":"source","filename_mode":"input"}],)";

  if (test.Grid == GridType::Uniform)
  {
    out << R"("coordinate_system":{"array":{"array_type":"uniform_point_coordinates","dimensions":)"
        << dims << R"(,"origin":)"
        << (test.DimSource == DimensionSource::ArrayVariable
              ? ValueArrayVariable("origin")
              : ValueArray({ Origin[0], Origin[1], Origin[2] }))
        << R"(,"spacing":)"
        << (test.DimSource == DimensionSource::ArrayVariable
              ? ValueArrayVariable("spacing")
              : ValueArray({ Spacing[0], Spacing[1], Spacing[2] }))
        << R"(}},)";
  }
  else if (test.Grid == GridType::Rectilinear)
  {
    out << R"("coordinate_system":{"array":{"array_type":"cartesian_product","x_array":)"
        << BasicArray("x", false) << R"(,"y_array":)" << BasicArray("y", false) << R"(,"z_array":)"
        << BasicArray("z", false) << R"(}},)";
  }
  else
  {
    out << R"("coordinate_system":{"array":)" << BasicArray("points", true) << R"(},)";
  }

  out << R"("cell_set":{"cell_set_type":"structured","dimensions":)" << dims << "}," << FieldsJSON()
      << "}}";
  return out.str();
}

void AddPredefinedAttributes(adios2::IO& io, const TestCase& test)
{
  if (test.Grid == GridType::Uniform)
  {
    io.DefineAttribute<std::string>("Fides_Data_Model", "uniform");
    io.DefineAttribute<std::string>("Fides_Origin", "origin");
    io.DefineAttribute<std::string>("Fides_Spacing", "spacing");
  }
  else if (test.Grid == GridType::Rectilinear)
  {
    io.DefineAttribute<std::string>("Fides_Data_Model", "rectilinear");
    io.DefineAttribute<std::string>("Fides_X_Variable", "x");
    io.DefineAttribute<std::string>("Fides_Y_Variable", "y");
    io.DefineAttribute<std::string>("Fides_Z_Variable", "z");
  }
  else
  {
    throw std::runtime_error(
      "No predefined Fides attribute model exists for curvilinear structured grids.");
  }

  if (test.UseDimensionVariable)
    io.DefineAttribute<std::string>("Fides_Dimension_Variable", "point_scalar");
  else
    io.DefineAttribute<std::string>("Fides_Dimensions", "dims");

  std::vector<std::string> names = { "point_scalar", "point_vector", "cell_scalar", "cell_vector" };
  std::vector<std::string> associations = { "points", "points", "cell_set", "cell_set" };
  std::vector<std::string> vectors = { "false", "true", "false", "true" };
  io.DefineAttribute<std::string>("Fides_Variable_List", names.data(), names.size());
  io.DefineAttribute<std::string>(
    "Fides_Variable_Associations", associations.data(), associations.size());
  io.DefineAttribute<std::string>("Fides_Variable_Vectors", vectors.data(), vectors.size());
}

void RemoveBP(const std::string& filename)
{
  std::filesystem::remove_all(filename);
  std::filesystem::remove_all(filename + ".dir");
}

void WriteFixture(const TestCase& test, const std::string& filename, const std::string& schema)
{
  RemoveBP(filename);

#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif
  auto io = adios.DeclareIO(TestName(test));

  if (test.Model == ModelSource::EmbeddedSchema)
    io.DefineAttribute<std::string>("fides/schema", schema);
  else if (test.Model == ModelSource::PredefinedAttribute)
    AddPredefinedAttributes(io, test);

  std::vector<std::uint64_t> dims = { static_cast<std::uint64_t>(test.Dims.Dims[0]),
                                      static_cast<std::uint64_t>(test.Dims.Dims[1]),
                                      static_cast<std::uint64_t>(test.Dims.Dims[2]) };
  std::vector<double> origin = { Origin[0], Origin[1], Origin[2] };
  std::vector<double> spacing = { Spacing[0], Spacing[1], Spacing[2] };

  auto dimsVar = DefineArray<std::uint64_t>(io, "dims", { 3 });
  auto originVar = DefineArray<double>(io, "origin", { 3 });
  auto spacingVar = DefineArray<double>(io, "spacing", { 3 });

  auto pointScalar = MakePointScalars(test.Dims.Dims);
  auto pointVector = MakePointVectors(test.Dims.Dims);
  auto cellScalar = MakeCellScalars(test.Dims);
  auto cellVector = MakeCellVectors(test.Dims);

  auto pointScalarVar = DefineArray<float>(io, "point_scalar", ReversedPointShape(test.Dims.Dims));
  auto pointVectorVar =
    DefineArray<float>(io, "point_vector", VectorShape(ReversedPointShape(test.Dims.Dims)));
  auto cellScalarVar = DefineArray<float>(io, "cell_scalar", CellShape(test.Dims));
  auto cellVectorVar = DefineArray<float>(io, "cell_vector", VectorShape(CellShape(test.Dims)));

  adios2::Variable<float> xVar;
  adios2::Variable<float> yVar;
  adios2::Variable<float> zVar;
  std::vector<float> x;
  std::vector<float> y;
  std::vector<float> z;
  if (test.Grid == GridType::Rectilinear)
  {
    x = MakeRectCoordinates(0, test.Dims.Dims[0]);
    y = MakeRectCoordinates(1, test.Dims.Dims[1]);
    z = MakeRectCoordinates(2, test.Dims.Dims[2]);
    xVar = DefineArray<float>(io, "x", { static_cast<std::size_t>(test.Dims.Dims[0]) });
    yVar = DefineArray<float>(io, "y", { static_cast<std::size_t>(test.Dims.Dims[1]) });
    zVar = DefineArray<float>(io, "z", { static_cast<std::size_t>(test.Dims.Dims[2]) });
  }

  adios2::Variable<float> pointsVar;
  std::vector<float> points;
  if (test.Grid == GridType::Structured)
  {
    points = MakeStructuredCoordinates(test.Dims.Dims);
    pointsVar = DefineArray<float>(io, "points", VectorShape(ReversedPointShape(test.Dims.Dims)));
  }

  auto writer = io.Open(filename, adios2::Mode::Write);
  writer.Put(dimsVar, dims.data(), adios2::Mode::Sync);
  writer.Put(originVar, origin.data(), adios2::Mode::Sync);
  writer.Put(spacingVar, spacing.data(), adios2::Mode::Sync);
  writer.Put(pointScalarVar, pointScalar.data(), adios2::Mode::Sync);
  writer.Put(pointVectorVar, pointVector.data(), adios2::Mode::Sync);
  writer.Put(cellScalarVar, cellScalar.data(), adios2::Mode::Sync);
  writer.Put(cellVectorVar, cellVector.data(), adios2::Mode::Sync);
  if (test.Grid == GridType::Rectilinear)
  {
    writer.Put(xVar, x.data(), adios2::Mode::Sync);
    writer.Put(yVar, y.data(), adios2::Mode::Sync);
    writer.Put(zVar, z.data(), adios2::Mode::Sync);
  }
  if (test.Grid == GridType::Structured)
    writer.Put(pointsVar, points.data(), adios2::Mode::Sync);
  writer.Close();
}

std::vector<std::size_t> SampleIndices(std::size_t count)
{
  if (count == 0)
    return {};
  if (count == 1)
    return { 0 };
  return { 0, count / 2, count - 1 };
}

bool ValidateStructuredCellSet(const viskores::cont::DataSet& ds,
                               const GridCase& dims,
                               const std::string& label)
{
  bool result = true;
  const auto& cellSet = ds.GetCellSet();
  if (dims.LogicalDimension == 1)
  {
    using CellSetType = viskores::cont::CellSetStructured<1>;
    result =
      result && Check(cellSet.IsType<CellSetType>(), label + ": expected CellSetStructured<1>");
    if (cellSet.IsType<CellSetType>())
    {
      auto structured = cellSet.AsCellSet<CellSetType>();
      result = result &&
        Check(structured.GetPointDimensions() == dims.Dims[0],
              label + ": wrong 1D point dimensions");
    }
  }
  else if (dims.LogicalDimension == 2)
  {
    using CellSetType = viskores::cont::CellSetStructured<2>;
    result =
      result && Check(cellSet.IsType<CellSetType>(), label + ": expected CellSetStructured<2>");
    if (cellSet.IsType<CellSetType>())
    {
      auto structured = cellSet.AsCellSet<CellSetType>();
      auto pointDims = structured.GetPointDimensions();
      result = result &&
        Check(pointDims[0] == dims.Dims[0] && pointDims[1] == dims.Dims[1],
              label + ": wrong 2D point dimensions");
    }
  }
  else
  {
    using CellSetType = viskores::cont::CellSetStructured<3>;
    result =
      result && Check(cellSet.IsType<CellSetType>(), label + ": expected CellSetStructured<3>");
    if (cellSet.IsType<CellSetType>())
    {
      auto structured = cellSet.AsCellSet<CellSetType>();
      result = result &&
        Check(structured.GetPointDimensions() == dims.Dims, label + ": wrong 3D point dimensions");
    }
  }

  result = result &&
    Check(static_cast<std::size_t>(ds.GetNumberOfPoints()) == NumberOfPoints(dims.Dims),
          label + ": wrong number of points");
  result = result &&
    Check(static_cast<std::size_t>(ds.GetNumberOfCells()) == NumberOfCells(dims),
          label + ": wrong number of cells");
  return result;
}

bool ValidateUniformCoordinates(const viskores::cont::DataSet& ds, const std::string& label)
{
  bool result = true;
  using CoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  auto coords = ds.GetCoordinateSystem().GetData();
  result =
    result && Check(coords.IsType<CoordType>(), label + ": expected uniform point coordinates");
  if (!coords.IsType<CoordType>())
    return result;

  auto uniform = coords.AsArrayHandle<CoordType>();
  auto portal = uniform.ReadPortal();
  auto origin = portal.GetOrigin();
  auto spacing = portal.GetSpacing();
  for (int axis = 0; axis < 3; ++axis)
  {
    result =
      result && Check(NearlyEqual(origin[axis], Origin[axis]), label + ": wrong uniform origin");
    result =
      result && Check(NearlyEqual(spacing[axis], Spacing[axis]), label + ": wrong uniform spacing");
  }
  return result;
}

bool ValidateRectilinearCoordinates(const viskores::cont::DataSet& ds,
                                    const viskores::Id3& dims,
                                    const std::string& label)
{
  bool result = true;
  using CoordType = viskores::cont::ArrayHandleCartesianProduct<viskores::cont::ArrayHandle<float>,
                                                                viskores::cont::ArrayHandle<float>,
                                                                viskores::cont::ArrayHandle<float>>;
  auto coords = ds.GetCoordinateSystem().GetData();
  result =
    result && Check(coords.IsType<CoordType>(), label + ": expected cartesian-product coordinates");
  if (!coords.IsType<CoordType>())
    return result;

  auto rect = coords.AsArrayHandle<CoordType>();
  auto x = rect.GetFirstArray().ReadPortal();
  auto y = rect.GetSecondArray().ReadPortal();
  auto z = rect.GetThirdArray().ReadPortal();
  result = result && Check(x.GetNumberOfValues() == dims[0], label + ": wrong x coordinate count");
  result = result && Check(y.GetNumberOfValues() == dims[1], label + ": wrong y coordinate count");
  result = result && Check(z.GetNumberOfValues() == dims[2], label + ": wrong z coordinate count");

  for (auto idx : SampleIndices(static_cast<std::size_t>(dims[0])))
    result = result &&
      Check(NearlyEqual(x.Get(static_cast<viskores::Id>(idx)), RectCoordValue(0, idx)),
            label + ": wrong x coordinate value");
  for (auto idx : SampleIndices(static_cast<std::size_t>(dims[1])))
    result = result &&
      Check(NearlyEqual(y.Get(static_cast<viskores::Id>(idx)), RectCoordValue(1, idx)),
            label + ": wrong y coordinate value");
  for (auto idx : SampleIndices(static_cast<std::size_t>(dims[2])))
    result = result &&
      Check(NearlyEqual(z.Get(static_cast<viskores::Id>(idx)), RectCoordValue(2, idx)),
            label + ": wrong z coordinate value");
  return result;
}

bool ValidateStructuredCoordinates(const viskores::cont::DataSet& ds,
                                   const viskores::Id3& dims,
                                   const std::string& label)
{
  bool result = true;
  using CoordType = viskores::cont::ArrayHandleRuntimeVec<float>;
  auto coords = ds.GetCoordinateSystem().GetData();
  result =
    result && Check(coords.IsType<CoordType>(), label + ": expected explicit vector coordinates");
  if (!coords.IsType<CoordType>())
    return result;

  auto explicitCoords = coords.AsArrayHandle<CoordType>();
  result = result &&
    Check(static_cast<std::size_t>(explicitCoords.GetNumberOfValues()) == NumberOfPoints(dims),
          label + ": wrong explicit coordinate count");
  result = result &&
    Check(explicitCoords.GetNumberOfComponents() == 3,
          label + ": wrong explicit coordinate components");

  auto portal = explicitCoords.ReadPortal();
  for (auto idx : SampleIndices(NumberOfPoints(dims)))
  {
    viskores::Id i = 0;
    viskores::Id j = 0;
    viskores::Id k = 0;
    PointLogicalIndex(dims, idx, i, j, k);
    auto expected = StructuredCoordValue(i, j, k);
    auto actual = portal.Get(static_cast<viskores::Id>(idx));
    for (int comp = 0; comp < 3; ++comp)
      result = result &&
        Check(NearlyEqual(actual[comp], expected[comp]),
              label + ": wrong explicit coordinate value");
  }
  return result;
}

bool ValidateScalarField(const viskores::cont::DataSet& ds,
                         const std::string& name,
                         viskores::cont::Field::Association association,
                         std::size_t expectedCount,
                         const std::string& label)
{
  bool result = Check(ds.HasField(name, association), label + ": missing scalar field " + name);
  if (!ds.HasField(name, association))
    return result;

  auto field = ds.GetField(name, association);
  using ArrayType = viskores::cont::ArrayHandle<float>;
  result =
    result && Check(field.GetData().IsType<ArrayType>(), label + ": scalar field has wrong type");
  if (!field.GetData().IsType<ArrayType>())
    return result;

  auto array = field.GetData().AsArrayHandle<ArrayType>();
  result = result &&
    Check(static_cast<std::size_t>(array.GetNumberOfValues()) == expectedCount,
          label + ": scalar field has wrong value count");
  return result;
}

bool ValidateVectorField(const viskores::cont::DataSet& ds,
                         const std::string& name,
                         viskores::cont::Field::Association association,
                         std::size_t expectedCount,
                         const std::string& label)
{
  bool result = Check(ds.HasField(name, association), label + ": missing vector field " + name);
  if (!ds.HasField(name, association))
    return result;

  auto field = ds.GetField(name, association);
  using ArrayType = viskores::cont::ArrayHandleRuntimeVec<float>;
  result =
    result && Check(field.GetData().IsType<ArrayType>(), label + ": vector field has wrong type");
  if (!field.GetData().IsType<ArrayType>())
    return result;

  auto array = field.GetData().AsArrayHandle<ArrayType>();
  result = result &&
    Check(static_cast<std::size_t>(array.GetNumberOfValues()) == expectedCount,
          label + ": vector field has wrong value count");
  result = result &&
    Check(array.GetNumberOfComponents() == 3, label + ": vector field has wrong components");
  return result;
}

bool ValidateFieldValues(const viskores::cont::DataSet& ds,
                         const GridCase& dims,
                         const std::string& label)
{
  bool result = true;
  result = result &&
    ValidateScalarField(ds,
                        "point_scalar",
                        viskores::cont::Field::Association::Points,
                        NumberOfPoints(dims.Dims),
                        label);
  result = result &&
    ValidateVectorField(ds,
                        "point_vector",
                        viskores::cont::Field::Association::Points,
                        NumberOfPoints(dims.Dims),
                        label);
  result =
    result &&
    ValidateScalarField(
      ds, "cell_scalar", viskores::cont::Field::Association::Cells, NumberOfCells(dims), label);
  result =
    result &&
    ValidateVectorField(
      ds, "cell_vector", viskores::cont::Field::Association::Cells, NumberOfCells(dims), label);
  if (!result)
    return result;

  auto pointScalar = ds.GetField("point_scalar", viskores::cont::Field::Association::Points)
                       .GetData()
                       .AsArrayHandle<viskores::cont::ArrayHandle<float>>();
  auto pointVector = ds.GetField("point_vector", viskores::cont::Field::Association::Points)
                       .GetData()
                       .AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<float>>();
  auto pointScalarPortal = pointScalar.ReadPortal();
  auto pointVectorPortal = pointVector.ReadPortal();
  for (auto idx : SampleIndices(NumberOfPoints(dims.Dims)))
  {
    viskores::Id i = 0;
    viskores::Id j = 0;
    viskores::Id k = 0;
    PointLogicalIndex(dims.Dims, idx, i, j, k);
    auto expectedScalar = PointScalarValue(i, j, k);
    auto expectedVector = PointVectorValue(i, j, k);
    result = result &&
      Check(NearlyEqual(pointScalarPortal.Get(static_cast<viskores::Id>(idx)), expectedScalar),
            label + ": wrong point scalar value");
    auto actualVector = pointVectorPortal.Get(static_cast<viskores::Id>(idx));
    for (int comp = 0; comp < 3; ++comp)
      result = result &&
        Check(NearlyEqual(actualVector[comp], expectedVector[comp]),
              label + ": wrong point vector value");
  }

  auto cellScalar = ds.GetField("cell_scalar", viskores::cont::Field::Association::Cells)
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandle<float>>();
  auto cellVector = ds.GetField("cell_vector", viskores::cont::Field::Association::Cells)
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandleRuntimeVec<float>>();
  auto cellScalarPortal = cellScalar.ReadPortal();
  auto cellVectorPortal = cellVector.ReadPortal();
  for (auto idx : SampleIndices(NumberOfCells(dims)))
  {
    viskores::Id i = 0;
    viskores::Id j = 0;
    viskores::Id k = 0;
    CellLogicalIndex(dims, idx, i, j, k);
    auto expectedScalar = CellScalarValue(i, j, k);
    auto expectedVector = CellVectorValue(i, j, k);
    result = result &&
      Check(NearlyEqual(cellScalarPortal.Get(static_cast<viskores::Id>(idx)), expectedScalar),
            label + ": wrong cell scalar value");
    auto actualVector = cellVectorPortal.Get(static_cast<viskores::Id>(idx));
    for (int comp = 0; comp < 3; ++comp)
      result = result &&
        Check(NearlyEqual(actualVector[comp], expectedVector[comp]),
              label + ": wrong cell vector value");
  }

  return result;
}

bool ValidateOutput(const TestCase& test, const viskores::cont::PartitionedDataSet& output)
{
  const std::string label = TestName(test);
  bool result =
    Check(output.GetNumberOfPartitions() == 1,
          label + ": expected 1 partition, got " + std::to_string(output.GetNumberOfPartitions()));
  if (output.GetNumberOfPartitions() != 1)
    return result;

  const auto& ds = output.GetPartition(0);
  result = result && ValidateStructuredCellSet(ds, test.Dims, label);
  if (test.Grid == GridType::Uniform)
    result = result && ValidateUniformCoordinates(ds, label);
  else if (test.Grid == GridType::Rectilinear)
    result = result && ValidateRectilinearCoordinates(ds, test.Dims.Dims, label);
  else
    result = result && ValidateStructuredCoordinates(ds, test.Dims.Dims, label);
  result = result && ValidateFieldValues(ds, test.Dims, label);
  return result;
}

void WriteTextFile(const std::string& filename, const std::string& contents)
{
  std::ofstream out(filename);
  out << contents;
}

bool RunTest(const TestCase& test)
{
  const std::string label = TestName(test);
  const std::string bpFile = label + ".bp";
  const std::string jsonFile = label + ".json";
  const std::string schema = SchemaJSON(test);

  WriteFixture(test, bpFile, schema);
  if (test.Model == ModelSource::ExternalJSON)
    WriteTextFile(jsonFile, schema);

  try
  {
    std::unordered_map<std::string, std::string> paths;
    paths["source"] = bpFile;

    std::shared_ptr<fides::OutputBuilder> ir;
    if (test.Model == ModelSource::ExternalJSON)
    {
      fides::io::DataSetReader reader(jsonFile);
      reader.ReadMetaData(paths);
      ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
    }
    else
    {
      fides::io::DataSetReader reader(bpFile, fides::io::DataSetReader::DataModelInput::BPFile);
      reader.ReadMetaData(paths);
      ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
    }
    return ValidateOutput(test, fides::ToViskores(*ir));
  }
  catch (const std::exception& e)
  {
    std::cerr << label << ": caught exception: " << e.what() << std::endl;
    return false;
  }
}

std::vector<TestCase> BuildTestCases()
{
  const std::vector<GridCase> dims = { { "1d", viskores::Id3(5, 1, 1), 1 },
                                       { "2d", viskores::Id3(4, 3, 1), 2 },
                                       { "3d", viskores::Id3(4, 3, 2), 3 } };
  const std::vector<GridType> grids = { GridType::Uniform,
                                        GridType::Rectilinear,
                                        GridType::Structured };

  std::vector<TestCase> tests;
  for (auto grid : grids)
  {
    for (const auto& dim : dims)
    {
      for (auto dimSource : { DimensionSource::Inline,
                              DimensionSource::ArrayVariable,
                              DimensionSource::PointVariableDimensions })
      {
        tests.push_back({ grid, dim, dimSource, ModelSource::ExternalJSON, false });
        tests.push_back({ grid, dim, dimSource, ModelSource::EmbeddedSchema, false });
      }

      if (grid == GridType::Uniform || grid == GridType::Rectilinear)
      {
        tests.push_back(
          { grid, dim, DimensionSource::ArrayVariable, ModelSource::PredefinedAttribute, false });
        tests.push_back({ grid,
                          dim,
                          DimensionSource::PointVariableDimensions,
                          ModelSource::PredefinedAttribute,
                          true });
      }

      if (dim.LogicalDimension == 3)
      {
        tests.push_back(
          { grid, dim, DimensionSource::CellVariableDimensions, ModelSource::ExternalJSON, false });
        tests.push_back({ grid,
                          dim,
                          DimensionSource::CellVariableDimensions,
                          ModelSource::EmbeddedSchema,
                          false });
      }
    }
  }
  return tests;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  static_cast<void>(argc);
  static_cast<void>(argv);
#endif

  int retVal = 0;
  for (const auto& test : BuildTestCases())
  {
    std::cout << "Running " << TestName(test) << std::endl;
    if (!RunTest(test))
      retVal = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
