//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/internal/predefined/DataModelFactory.h>
#include <fides/internal/predefined/InternalMetadataSource.h>
#include <fides/internal/predefined/SupportedDataModels.h>

#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/prettywriter.h)
#include FIDES_RAPIDJSON(rapidjson/stringbuffer.h)
// clang-format on

#include "SchemaValidator.h"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

using Paths = std::unordered_map<std::string, std::string>;
using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;

bool Check(bool condition, const std::string& message)
{
  if (!condition)
    std::cerr << message << std::endl;
  return condition;
}

bool CheckInRange(double value, double minValue, double maxValue, const std::string& message)
{
  return Check(value >= minValue && value <= maxValue, message + ". Got " + std::to_string(value));
}

bool CheckNear(double value, double expected, double tolerance, const std::string& message)
{
  return Check(std::abs(value - expected) <= tolerance,
               message + ". Got " + std::to_string(value) + ", expected " +
                 std::to_string(expected));
}

bool CheckNumberOfSteps(const fides::metadata::MetaData& metaData,
                        std::size_t expectedSteps,
                        const std::string& label)
{
  bool result =
    Check(metaData.Has(fides::keys::NUMBER_OF_STEPS()), label + ": missing step metadata");
  if (!result)
    return result;

  const auto& nSteps = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS());
  result = Check(nSteps.NumberOfItems == expectedSteps,
                 label + ": expected " + std::to_string(expectedSteps) + " steps, got " +
                   std::to_string(nSteps.NumberOfItems)) &&
    result;
  return result;
}

bool CheckTimeArray(const fides::metadata::MetaData& metaData,
                    const std::vector<double>& expectedTime,
                    const std::string& label)
{
  bool result = Check(metaData.Has(fides::keys::TIME_ARRAY()), label + ": missing time array");
  if (!result)
    return result;

  const auto& time = metaData.Get<fides::metadata::Vector<double>>(fides::keys::TIME_ARRAY());
  result = Check(time.Data.size() == expectedTime.size(),
                 label + ": expected " + std::to_string(expectedTime.size()) +
                   " time values, got " + std::to_string(time.Data.size())) &&
    result;
  for (std::size_t i = 0; i < std::min(time.Data.size(), expectedTime.size()); ++i)
  {
    result =
      CheckNear(time.Data[i], expectedTime[i], 1e-6, label + ": unexpected time value") && result;
  }
  return result;
}

bool CheckTimeValue(const fides::metadata::MetaData& metaData,
                    double expectedTime,
                    const std::string& label)
{
  bool result = Check(metaData.Has(fides::keys::TIME_VALUE()), label + ": missing time value");
  if (!result)
    return result;

  const auto& time = metaData.Get<fides::metadata::Time>(fides::keys::TIME_VALUE());
  result = CheckNear(time.Data, expectedTime, 1e-6, label + ": unexpected time value") && result;
  return result;
}

bool CheckMetaData(const fides::metadata::MetaData& metaData,
                   std::size_t expectedBlocks,
                   std::size_t expectedFields,
                   const std::string& label)
{
  bool result = true;
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  result = Check(nBlocks.NumberOfItems == expectedBlocks,
                 label + ": expected " + std::to_string(expectedBlocks) + " blocks, got " +
                   std::to_string(nBlocks.NumberOfItems)) &&
    result;

  const auto& fields = metaData.Get<FieldInfoType>(fides::keys::FIELDS());
  result = Check(fields.Data.size() == expectedFields,
                 label + ": expected " + std::to_string(expectedFields) + " fields, got " +
                   std::to_string(fields.Data.size())) &&
    result;
  return result;
}

bool CheckFieldInfo(const fides::metadata::MetaData& metaData,
                    const std::vector<fides::metadata::FieldInformation>& expectedFields,
                    const std::string& label)
{
  bool result = Check(metaData.Has(fides::keys::FIELDS()), label + ": missing field metadata");
  if (!result)
    return result;

  const auto& fields = metaData.Get<FieldInfoType>(fides::keys::FIELDS());
  result = Check(fields.Data.size() == expectedFields.size(),
                 label + ": expected " + std::to_string(expectedFields.size()) + " fields, got " +
                   std::to_string(fields.Data.size())) &&
    result;
  for (std::size_t i = 0; i < std::min(fields.Data.size(), expectedFields.size()); ++i)
  {
    result = Check(fields.Data[i].Name == expectedFields[i].Name,
                   label + ": unexpected field name " + fields.Data[i].Name) &&
      result;
    result = Check(fields.Data[i].Association == expectedFields[i].Association,
                   label + ": unexpected association for field " + fields.Data[i].Name) &&
      result;
  }
  return result;
}

fides::metadata::MetaData MakeUnstructuredSelections(bool selectStep,
                                                     std::size_t blockIndex = 1,
                                                     std::size_t stepIndex = 2)
{
  fides::metadata::MetaData selections;

  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data.push_back(blockIndex);
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);

  FieldInfoType fieldSelection;
  fieldSelection.Data.push_back(
    fides::metadata::FieldInformation("dpot2", fides::FieldAssociation::Points));
  selections.Set(fides::keys::FIELDS(), fieldSelection);

  if (selectStep)
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(stepIndex));

  return selections;
}

viskores::cont::PartitionedDataSet ReadViskores(fides::io::DataSetReader& reader,
                                                const Paths& paths,
                                                const fides::metadata::MetaData& selections)
{
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::Viskores);
  return fides::GetAsViskoresPDS(*container);
}

viskores::cont::PartitionedDataSet ReadViskores(fides::io::DataSetReader& reader,
                                                const fides::metadata::MetaData& selections)
{
  auto container = reader.ReadDataSet(selections, fides::DataSetType::Viskores);
  return fides::GetAsViskoresPDS(*container);
}

bool CheckPartitionCount(const viskores::cont::PartitionedDataSet& output,
                         viskores::Id expected,
                         const std::string& label)
{
  return Check(output.GetNumberOfPartitions() == expected,
               label + ": expected " + std::to_string(expected) + " partitions, got " +
                 std::to_string(output.GetNumberOfPartitions()));
}

template <typename CellSetType>
bool CheckFirstTriangleConnectivity(const CellSetType& cellSet, const std::string& label)
{
  bool result = true;
  const std::array<viskores::Id3, 2> expected = { viskores::Id3{ 2, 8, 0 },
                                                  viskores::Id3{ 8, 14, 0 } };
  for (viskores::Id cellIndex = 0; cellIndex < 2; ++cellIndex)
  {
    result = Check(cellSet.GetNumberOfPointsInCell(cellIndex) == 3,
                   label + ": expected triangle cell " + std::to_string(cellIndex)) &&
      result;

    viskores::cont::ArrayHandle<viskores::Id> indices;
    cellSet.GetIndices(cellIndex, indices);
    auto portal = indices.ReadPortal();
    for (viskores::IdComponent pointIndex = 0; pointIndex < 3; ++pointIndex)
    {
      result =
        Check(portal.Get(pointIndex) == expected[static_cast<std::size_t>(cellIndex)][pointIndex],
              label + ": unexpected connectivity for cell " + std::to_string(cellIndex)) &&
        result;
    }
  }
  return result;
}

template <typename T>
bool CheckScalarRange(const viskores::cont::DataSet& dataSet,
                      const std::string& fieldName,
                      viskores::cont::Field::Association association,
                      double minLower,
                      double minUpper,
                      double maxLower,
                      double maxUpper,
                      const std::string& label)
{
  bool result =
    Check(dataSet.HasField(fieldName, association), label + ": missing field " + fieldName);
  if (!result)
    return result;

  auto array =
    dataSet.GetField(fieldName).GetData().AsArrayHandle<viskores::cont::ArrayHandle<T>>();
  auto rangeArray = viskores::cont::ArrayRangeCompute(array);
  auto range = rangeArray.ReadPortal().Get(0);
  result =
    CheckInRange(range.Min, minLower, minUpper, label + ": unexpected " + fieldName + " minimum") &&
    result;
  result =
    CheckInRange(range.Max, maxLower, maxUpper, label + ": unexpected " + fieldName + " maximum") &&
    result;
  return result;
}

bool CheckSingleTypeTriangleGeometry(const viskores::cont::DataSet& dataSet,
                                     viskores::Id expectedCells,
                                     const std::string& label)
{
  bool result = true;
  result = Check(dataSet.GetNumberOfCells() == expectedCells,
                 label + ": expected " + std::to_string(expectedCells) + " cells, got " +
                   std::to_string(dataSet.GetNumberOfCells())) &&
    result;
  result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>(),
                 label + ": expected CellSetSingleType") &&
    result;
  if (dataSet.GetCellSet().IsType<viskores::cont::CellSetSingleType<>>())
  {
    auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
    result = CheckFirstTriangleConnectivity(cellSet, label) && result;
  }
  return result;
}

bool CheckExplicitTriangleGeometry(const viskores::cont::DataSet& dataSet,
                                   viskores::Id expectedCells,
                                   const std::string& label)
{
  bool result = true;
  result = Check(dataSet.GetNumberOfCells() == expectedCells,
                 label + ": expected " + std::to_string(expectedCells) + " cells, got " +
                   std::to_string(dataSet.GetNumberOfCells())) &&
    result;
  result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetExplicit<>>(),
                 label + ": expected CellSetExplicit") &&
    result;
  if (dataSet.GetCellSet().IsType<viskores::cont::CellSetExplicit<>>())
  {
    auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetExplicit<>>();
    result = CheckFirstTriangleConnectivity(cellSet, label) && result;
  }
  return result;
}

bool CheckDpot2Range(const viskores::cont::DataSet& dataSet,
                     double minLower,
                     double minUpper,
                     double maxLower,
                     double maxUpper,
                     const std::string& label)
{
  return CheckScalarRange<float>(dataSet,
                                 "dpot2",
                                 viskores::cont::Field::Association::Points,
                                 minLower,
                                 minUpper,
                                 maxLower,
                                 maxUpper,
                                 label);
}

bool CheckSelectedDpot2DataSet(const viskores::cont::DataSet& dataSet,
                               viskores::Id expectedCells,
                               double minLower,
                               double minUpper,
                               double maxLower,
                               double maxUpper,
                               const std::string& label)
{
  bool result = true;
  result =
    Check(dataSet.GetNumberOfFields() == 2, label + ": expected selected field plus coordinates") &&
    result;
  result = CheckSingleTypeTriangleGeometry(dataSet, expectedCells, label) && result;
  result = CheckDpot2Range(dataSet, minLower, minUpper, maxLower, maxUpper, label) && result;
  return result;
}

bool CheckFullDpotDataSet(const viskores::cont::DataSet& dataSet,
                          viskores::Id expectedCells,
                          double minLower,
                          double minUpper,
                          double maxLower,
                          double maxUpper,
                          const std::string& label)
{
  bool result = true;
  result =
    Check(dataSet.GetNumberOfFields() == 3, label + ": expected two fields plus coordinates") &&
    result;
  result = CheckSingleTypeTriangleGeometry(dataSet, expectedCells, label) && result;
  result = Check(dataSet.HasField("dpot", viskores::cont::Field::Association::Points),
                 label + ": missing field dpot") &&
    result;
  result = CheckDpot2Range(dataSet, minLower, minUpper, maxLower, maxUpper, label) && result;
  return result;
}

bool CheckSelectedDpot2Output(const viskores::cont::PartitionedDataSet& output,
                              viskores::Id expectedCells,
                              double minLower,
                              double minUpper,
                              double maxLower,
                              double maxUpper,
                              const std::string& label)
{
  bool result = CheckPartitionCount(output, 1, label);
  if (output.GetNumberOfPartitions() != 1)
    return false;

  result =
    CheckSelectedDpot2DataSet(
      output.GetPartition(0), expectedCells, minLower, minUpper, maxLower, maxUpper, label) &&
    result;
  return result;
}

bool TestUnstructuredSingle(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy tris-blocks.bp";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-2.json");
  Paths paths{ { "source", dataDir + "/tris-blocks.bp" } };

  const auto metaData = reader.ReadMetaData(paths);
  bool result = CheckMetaData(metaData, 2, 2, label);
  result = CheckFieldInfo(metaData,
                          { { "dpot", fides::FieldAssociation::Points },
                            { "dpot2", fides::FieldAssociation::Points } },
                          label) &&
    result;
  auto output = ReadViskores(reader, paths, MakeUnstructuredSelections(false));
  result = CheckSelectedDpot2Output(output, 48, 0.1486, 0.1487, 0.8513, 0.851331, label) && result;
  return result;
}

bool TestUnstructuredExplicit(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy tris-explicit.bp";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-3.json");
  Paths paths{ { "source", dataDir + "/tris-explicit.bp" } };

  bool result = true;
  const auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  result = Check(nBlocks.NumberOfItems == 1,
                 label + ": expected 1 block, got " + std::to_string(nBlocks.NumberOfItems)) &&
    result;

  auto output = ReadViskores(reader, paths, fides::metadata::MetaData());
  result = CheckPartitionCount(output, 1, label) && result;
  if (output.GetNumberOfPartitions() != 1)
    return false;

  const auto& dataSet = output.GetPartition(0);
  result = CheckExplicitTriangleGeometry(dataSet, 96, label) && result;
  return result;
}

bool TestUnstructuredNoFields(const std::string& dataDir)
{
  const std::string label = "legacy tris.bp";
  const std::string dataModel = R"(
{
  "VTK_Unstr_No_Fields": {
    "data_sources": [
      {
        "name": "source",
        "filename_mode": "input"
      }
    ],
    "coordinate_system": {
      "array": {
        "array_type": "basic",
        "data_source": "source",
        "variable": "points",
        "static": true
      }
    },
    "cell_set": {
      "cell_set_type": "single_type",
      "cell_type": "triangle",
      "data_source": "source",
      "variable": "connectivity",
      "static": true
    }
  }
})";

  fides::io::DataSetReader reader(dataModel, fides::io::DataSetReader::DataModelInput::JSONString);
  Paths paths{ { "source", dataDir + "/tris.bp" } };

  const auto metaData = reader.ReadMetaData(paths);
  bool result =
    Check(metaData.Has(fides::keys::NUMBER_OF_BLOCKS()), label + ": missing block metadata");
  if (metaData.Has(fides::keys::NUMBER_OF_BLOCKS()))
  {
    const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
    result = Check(nBlocks.NumberOfItems == 1,
                   label + ": expected 1 block, got " + std::to_string(nBlocks.NumberOfItems)) &&
      result;
  }
  result =
    Check(!metaData.Has(fides::keys::FIELDS()), label + ": expected no field metadata") && result;

  auto output = ReadViskores(reader, paths, fides::metadata::MetaData());
  result = CheckPartitionCount(output, 1, label) && result;
  if (output.GetNumberOfPartitions() != 1)
    return false;

  const auto& dataSet = output.GetPartition(0);
  result =
    Check(dataSet.GetNumberOfFields() == 1, label + ": expected coordinates and no fields") &&
    result;
  result = CheckSingleTypeTriangleGeometry(dataSet, 96, label) && result;
  return result;
}

bool TestSchemaAttributeFile(const std::string& dataDir)
{
  const std::string filename = dataDir + "/tris-blocks-schema-as-json-string.bp";
  const std::string label = "legacy tris-blocks-schema-as-json-string.bp";
  bool result = Check(fides::io::DataSetReader::CheckForDataModelAttribute(filename),
                      label + ": expected Fides schema attribute to be detected");

  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  Paths paths{ { "source", filename } };
  const auto metaData = reader.ReadMetaData(paths);
  result = CheckMetaData(metaData, 1, 2, label) && result;
  result = CheckFieldInfo(metaData,
                          { { "dpot", fides::FieldAssociation::Points },
                            { "dpot2", fides::FieldAssociation::Points } },
                          label) &&
    result;

  auto output = ReadViskores(reader, paths, MakeUnstructuredSelections(false, 0));
  result = CheckSelectedDpot2Output(output, 96, 0.1486, 0.1487, 0.8513, 0.851331, label) && result;
  return result;
}

bool TestStepSelection(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy tris-blocks-time.bp step selection";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-2.json");
  Paths paths{ { "source", dataDir + "/tris-blocks-time.bp" } };

  const auto metaData = reader.ReadMetaData(paths);
  bool result = CheckMetaData(metaData, 4, 2, label);
  result = CheckNumberOfSteps(metaData, 5, label) && result;
  result = CheckFieldInfo(metaData,
                          { { "dpot", fides::FieldAssociation::Points },
                            { "dpot2", fides::FieldAssociation::Points } },
                          label) &&
    result;
  auto output = ReadViskores(reader, paths, MakeUnstructuredSelections(true));
  result = CheckSelectedDpot2Output(output, 24, 0.1978, 0.1979, 0.998, 0.999, label) && result;
  return result;
}

bool TestStreamingRead(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy tris-blocks-time.bp streaming";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-2.json");
  Paths paths{ { "source", dataDir + "/tris-blocks-time.bp" } };
  auto selections = MakeUnstructuredSelections(false);

  bool result = true;
  reader.PrepareNextStep(paths);
  const auto metaData = reader.ReadMetaData(paths);
  result = CheckMetaData(metaData, 4, 2, label) && result;
  result = CheckFieldInfo(metaData,
                          { { "dpot", fides::FieldAssociation::Points },
                            { "dpot2", fides::FieldAssociation::Points } },
                          label) &&
    result;
  ReadViskores(reader, paths, selections);
  reader.PrepareNextStep(paths);
  ReadViskores(reader, paths, selections);
  reader.PrepareNextStep(paths);
  auto output = ReadViskores(reader, paths, selections);
  result = CheckSelectedDpot2Output(output, 24, 0.1978, 0.1979, 0.998, 0.999, label) && result;
  return result;
}

bool TestSeparateSourcesStreaming(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy separate mesh and fields BP4";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-sep.json");
  Paths paths{ { "mesh", dataDir + "/" }, { "fields", dataDir + "/" } };
  auto selections = MakeUnstructuredSelections(false);

  bool result = true;
  reader.PrepareNextStep(paths);
  const auto metaData = reader.ReadMetaData(paths);
  result = CheckMetaData(metaData, 4, 2, label) && result;
  result = CheckFieldInfo(metaData,
                          { { "dpot", fides::FieldAssociation::Points },
                            { "dpot2", fides::FieldAssociation::Points } },
                          label) &&
    result;
  ReadViskores(reader, paths, selections);
  reader.PrepareNextStep(paths);
  ReadViskores(reader, paths, selections);
  reader.PrepareNextStep(paths);
  auto output = ReadViskores(reader, paths, selections);
  result = CheckSelectedDpot2Output(output, 24, 0.1978, 0.1979, 0.998, 0.999, label) && result;
  return result;
}

bool CheckStaticMeshCoordinates(const viskores::cont::DataSet& dataSet, const std::string& label)
{
  auto coords = dataSet.GetCoordinateSystem();
  auto coordsHandle =
    coords.GetData().AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec<float, 3>>>();

  coordsHandle.SyncControlArray();
  auto bufferInfo = coordsHandle.GetBuffers()[0].GetHostBufferInfo();
  auto transfer = bufferInfo.TransferOwnership();

  std::vector<float> xs;
  std::vector<float> ys;
  std::vector<float> zs;
  for (viskores::BufferSizeType i = 0; i < transfer.Size / viskores::BufferSizeType(sizeof(float));)
  {
    xs.emplace_back(reinterpret_cast<float*>(transfer.Memory)[i++]);
    ys.emplace_back(reinterpret_cast<float*>(transfer.Memory)[i++]);
    zs.emplace_back(reinterpret_cast<float*>(transfer.Memory)[i++]);
  }

  bool result = true;
  auto xRange = std::minmax_element(xs.begin(), xs.end());
  auto yRange = std::minmax_element(ys.begin(), ys.end());
  auto zRange = std::minmax_element(zs.begin(), zs.end());
  result =
    CheckInRange(*xRange.first, -0.487465, -0.487463, label + ": unexpected x minimum") && result;
  result = Check(*xRange.second == 0.0f, label + ": unexpected x maximum") && result;
  result =
    CheckInRange(*yRange.first, -4.26156e-08, -4.26154e-08, label + ": unexpected y minimum") &&
    result;
  result =
    CheckInRange(*yRange.second, 0.487463, 0.487464, label + ": unexpected y maximum") && result;
  result = Check(*zRange.first == -0.5f, label + ": unexpected z minimum") && result;
  result = Check(*zRange.second == 0.5f, label + ": unexpected z maximum") && result;

  transfer.Delete(transfer.Container);
  return result;
}

bool TestStaticMeshStreaming(const std::string& jsonDir, const std::string& dataDir)
{
  const std::string label = "legacy tris-blocks-time.bp static mesh";
  fides::io::DataSetReader reader(jsonDir + "/vtk-uns-grid-2.json");
  Paths paths{ { "source", dataDir + "/tris-blocks-time.bp" } };

  auto metaData = reader.ReadMetaData(paths);
  auto selections = MakeUnstructuredSelections(false);
  const auto nSteps =
    metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS()).NumberOfItems;
  bool result = CheckNumberOfSteps(metaData, 5, label);

  for (std::size_t step = 0; step < nSteps; ++step)
  {
    (void)step;
    reader.PrepareNextStep(paths);
    auto output = ReadViskores(reader, paths, selections);
    result = CheckPartitionCount(output, 1, label) && result;
    if (output.GetNumberOfPartitions() == 1)
      result = CheckStaticMeshCoordinates(output.GetPartition(0), label) && result;
  }
  return result;
}

enum class StructuredCoordinateKind
{
  Uniform,
  Explicit,
  Rectilinear
};

bool CheckUniformCoordinates(const viskores::cont::DataSet& dataSet, const std::string& label)
{
  bool result = true;
  using CoordType = viskores::cont::ArrayHandleUniformPointCoordinates;
  auto coords = dataSet.GetCoordinateSystem().GetData();
  result =
    Check(coords.IsType<CoordType>(), label + ": expected uniform point coordinates") && result;
  if (!coords.IsType<CoordType>())
    return result;

  auto uniform = coords.AsArrayHandle<CoordType>();
  auto portal = uniform.ReadPortal();
  const auto origin = portal.GetOrigin();
  const auto spacing = portal.GetSpacing();
  for (int axis = 0; axis < 3; ++axis)
  {
    result = CheckNear(origin[axis], 0.0, 1e-6, label + ": unexpected origin") && result;
    result = CheckNear(spacing[axis], 0.1, 1e-6, label + ": unexpected spacing") && result;
  }
  return result;
}

bool CheckRectilinearCoordinates(const viskores::cont::DataSet& dataSet,
                                 const viskores::Id3& expectedDimensions,
                                 const std::array<double, 3>& expectedFirst,
                                 const std::array<double, 3>& expectedLast,
                                 const std::string& label)
{
  bool result = true;
  using CoordType = viskores::cont::ArrayHandleCartesianProduct<viskores::cont::ArrayHandle<float>,
                                                                viskores::cont::ArrayHandle<float>,
                                                                viskores::cont::ArrayHandle<float>>;
  auto coords = dataSet.GetCoordinateSystem().GetData();
  result =
    Check(coords.IsType<CoordType>(), label + ": expected cartesian-product coordinates") && result;
  if (!coords.IsType<CoordType>())
    return result;

  auto rectilinear = coords.AsArrayHandle<CoordType>();
  auto x = rectilinear.GetFirstArray().ReadPortal();
  auto y = rectilinear.GetSecondArray().ReadPortal();
  auto z = rectilinear.GetThirdArray().ReadPortal();
  const std::array<viskores::Id, 3> actualSizes = { x.GetNumberOfValues(),
                                                    y.GetNumberOfValues(),
                                                    z.GetNumberOfValues() };
  for (int axis = 0; axis < 3; ++axis)
  {
    result = Check(actualSizes[static_cast<std::size_t>(axis)] == expectedDimensions[axis],
                   label + ": unexpected rectilinear coordinate count") &&
      result;
  }
  if (!result)
    return result;

  result = CheckNear(x.Get(0), expectedFirst[0], 1e-5, label + ": unexpected first x coordinate") &&
    result;
  result =
    CheckNear(x.Get(actualSizes[0] - 1), expectedLast[0], 1e-5, label + ": unexpected last x") &&
    result;
  result = CheckNear(y.Get(0), expectedFirst[1], 1e-5, label + ": unexpected first y coordinate") &&
    result;
  result =
    CheckNear(y.Get(actualSizes[1] - 1), expectedLast[1], 1e-5, label + ": unexpected last y") &&
    result;
  result = CheckNear(z.Get(0), expectedFirst[2], 1e-5, label + ": unexpected first z coordinate") &&
    result;
  result =
    CheckNear(z.Get(actualSizes[2] - 1), expectedLast[2], 1e-5, label + ": unexpected last z") &&
    result;
  return result;
}

bool CheckExplicitVectorCoordinates(const viskores::cont::DataSet& dataSet,
                                    const std::string& label)
{
  bool result = true;
  auto coords = dataSet.GetCoordinateSystem().GetData();
  result = Check(coords.GetNumberOfValues() == dataSet.GetNumberOfPoints(),
                 label + ": coordinate count does not match point count") &&
    result;

  using RuntimeVecType = viskores::cont::ArrayHandleRuntimeVec<float>;
  using VecType = viskores::cont::ArrayHandle<viskores::Vec<float, 3>>;
  const bool expectedType = coords.IsType<RuntimeVecType>() || coords.IsType<VecType>();
  result = Check(expectedType, label + ": expected explicit vector coordinates") && result;
  if (coords.IsType<RuntimeVecType>())
  {
    auto explicitCoords = coords.AsArrayHandle<RuntimeVecType>();
    result = Check(explicitCoords.GetNumberOfComponents() == 3,
                   label + ": expected 3 coordinate components") &&
      result;
  }

  const auto ranges = dataSet.GetCoordinateSystem().GetRange();
  for (int axis = 0; axis < 3; ++axis)
  {
    result = Check(std::isfinite(ranges[axis].Min) && std::isfinite(ranges[axis].Max),
                   label + ": expected finite coordinate range") &&
      result;
    result = Check(ranges[axis].Min < ranges[axis].Max,
                   label + ": expected non-degenerate coordinate range") &&
      result;
  }
  return result;
}

bool CheckStructuredDataSet(const viskores::cont::PartitionedDataSet& output,
                            const viskores::Id3& expectedDimensions,
                            const viskores::Id3& expectedSecondPartitionDimensions,
                            const std::string& fieldName,
                            double minLower,
                            double minUpper,
                            double maxLower,
                            double maxUpper,
                            const std::string& label,
                            StructuredCoordinateKind coordinateKind)
{
  bool result = CheckPartitionCount(output, 2, label);
  if (output.GetNumberOfPartitions() != 2)
    return false;

  for (viskores::Id partition = 0; partition < output.GetNumberOfPartitions(); ++partition)
  {
    const auto& dataSet = output.GetPartition(partition);
    const auto partitionLabel = label + " partition " + std::to_string(partition);
    const auto expectedPartitionDimensions =
      partition == 0 ? expectedDimensions : expectedSecondPartitionDimensions;
    result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
                   partitionLabel + ": expected CellSetStructured<3>") &&
      result;
    if (dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
    {
      auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
      auto dimensions = cellSet.GetPointDimensions();
      result = Check(dimensions == expectedPartitionDimensions,
                     partitionLabel + ": unexpected dimensions " + std::to_string(dimensions[0]) +
                       " " + std::to_string(dimensions[1]) + " " + std::to_string(dimensions[2])) &&
        result;
    }
    result = Check(dataSet.HasField(fieldName, viskores::cont::Field::Association::Points),
                   partitionLabel + ": missing field " + fieldName) &&
      result;
  }

  const auto& dataSet = output.GetPartition(0);
  result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
                 label + ": expected CellSetStructured<3>") &&
    result;
  if (dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
  {
    auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
    auto dimensions = cellSet.GetPointDimensions();
    result = Check(dimensions == expectedDimensions,
                   label + ": unexpected dimensions " + std::to_string(dimensions[0]) + " " +
                     std::to_string(dimensions[1]) + " " + std::to_string(dimensions[2])) &&
      result;
  }

  result = CheckScalarRange<float>(dataSet,
                                   fieldName,
                                   viskores::cont::Field::Association::Points,
                                   minLower,
                                   minUpper,
                                   maxLower,
                                   maxUpper,
                                   label) &&
    result;
  if (coordinateKind == StructuredCoordinateKind::Uniform)
    result = CheckUniformCoordinates(dataSet, label) && result;
  else if (coordinateKind == StructuredCoordinateKind::Rectilinear)
    result =
      CheckRectilinearCoordinates(
        dataSet, expectedDimensions, { -1.22396, -1.25, 0.0 }, { -0.0260415, 1.25, 0.9 }, label) &&
      result;
  else
    result = CheckExplicitVectorCoordinates(dataSet, label) && result;
  return result;
}

bool TestStructuredFile(const std::string& dataModel,
                        const viskores::Id3& expectedDimensions,
                        const viskores::Id3& expectedSecondPartitionDimensions,
                        const std::string& fieldName,
                        double minLower,
                        double minUpper,
                        double maxLower,
                        double maxUpper,
                        const std::string& label,
                        StructuredCoordinateKind coordinateKind)
{
  fides::io::DataSetReader reader(dataModel);
  reader.ReadMetaData();
  auto output = ReadViskores(reader, fides::metadata::MetaData());
  return CheckStructuredDataSet(output,
                                expectedDimensions,
                                expectedSecondPartitionDimensions,
                                fieldName,
                                minLower,
                                minUpper,
                                maxLower,
                                maxUpper,
                                label,
                                coordinateKind);
}

bool TestStructuredLegacyFiles(const std::string& jsonDir)
{
  bool result = true;
  result = TestStructuredFile(jsonDir + "/cartesian.json",
                              { 6, 6, 9 },
                              { 6, 7, 9 },
                              "density",
                              0.2029,
                              0.20301,
                              0.7104,
                              0.71042,
                              "legacy cartesian.bp",
                              StructuredCoordinateKind::Uniform) &&
    result;
  result = TestStructuredFile(jsonDir + "/structured.json",
                              { 6, 6, 9 },
                              { 6, 7, 9 },
                              "density",
                              0.2029,
                              0.20301,
                              0.7104,
                              0.71042,
                              "legacy structured.bp",
                              StructuredCoordinateKind::Explicit) &&
    result;
  result = TestStructuredFile(jsonDir + "/rectilinear.json",
                              { 24, 33, 11 },
                              { 24, 33, 11 },
                              "scalars",
                              0.0,
                              0.0,
                              10.3964,
                              10.39641,
                              "legacy rectilinear.bp",
                              StructuredCoordinateKind::Rectilinear) &&
    result;
  return result;
}

bool ValidatePredefinedSchema(const std::string& filename,
                              const std::string& schemaFile,
                              const std::string& label)
{
  std::shared_ptr<fides::predefined::InternalMetadataSource> metadataSource(
    new fides::predefined::InternalMetadataSource(filename));
  auto dataModel =
    fides::predefined::DataModelFactory::GetInstance().CreateDataModel(metadataSource);
  auto& document = dataModel->GetDOM();

  rapidjson::StringBuffer buffer;
  rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
  document.Accept(writer);

  SchemaValidator validator(schemaFile);
  bool result =
    Check(validator.SetDocument(buffer.GetString()), label + ": generated invalid JSON");
  result = Check(validator.Validate(), label + ": generated schema did not validate") && result;
  return result;
}

enum class PredefinedOutputKind
{
  Uniform,
  Rectilinear,
  Unstructured,
  UnstructuredSingle
};

bool CheckPredefinedOutput(const viskores::cont::PartitionedDataSet& output,
                           PredefinedOutputKind kind,
                           double dpot2MinLower,
                           double dpot2MinUpper,
                           double dpot2MaxLower,
                           double dpot2MaxUpper,
                           const std::string& label)
{
  bool result = CheckPartitionCount(output, 1, label);
  if (output.GetNumberOfPartitions() != 1)
    return false;

  const auto& dataSet = output.GetPartition(0);
  if (kind == PredefinedOutputKind::Uniform)
  {
    result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
                   label + ": expected CellSetStructured<3>") &&
      result;
    if (dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
    {
      auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
      result = Check(cellSet.GetPointDimensions() == viskores::Id3{ 6, 12, 9 },
                     label + ": unexpected uniform dimensions") &&
        result;
    }
    result = CheckUniformCoordinates(dataSet, label) && result;
    result = CheckScalarRange<float>(dataSet,
                                     "density",
                                     viskores::cont::Field::Association::Points,
                                     0.2029,
                                     0.20301,
                                     0.7104,
                                     0.71042,
                                     label) &&
      result;
  }
  else if (kind == PredefinedOutputKind::Rectilinear)
  {
    result = Check(dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>(),
                   label + ": expected CellSetStructured<3>") &&
      result;
    if (dataSet.GetCellSet().IsType<viskores::cont::CellSetStructured<3>>())
    {
      auto cellSet = dataSet.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
      result = Check(cellSet.GetPointDimensions() == viskores::Id3{ 47, 33, 11 },
                     label + ": unexpected rectilinear dimensions") &&
        result;
    }
    result = CheckRectilinearCoordinates(
               dataSet, { 47, 33, 11 }, { -1.22396, -1.25, 0.0 }, { 1.17188, 1.25, 0.9 }, label) &&
      result;
    result = CheckScalarRange<float>(dataSet,
                                     "scalars",
                                     viskores::cont::Field::Association::Points,
                                     0.0,
                                     0.0,
                                     10.3964,
                                     10.39641,
                                     label) &&
      result;
  }
  else if (kind == PredefinedOutputKind::Unstructured)
  {
    result = CheckExplicitTriangleGeometry(dataSet, 96, label) && result;
  }
  else
  {
    result = CheckFullDpotDataSet(
               dataSet, 96, dpot2MinLower, dpot2MinUpper, dpot2MaxLower, dpot2MaxUpper, label) &&
      result;
  }
  return result;
}

bool TestPredefinedFile(const std::string& dataDir,
                        const std::string& schemaFile,
                        const std::string& dataModelName,
                        const std::string& bpFile,
                        PredefinedOutputKind kind,
                        const std::vector<fides::metadata::FieldInformation>& expectedFields,
                        std::size_t expectedSteps = 0,
                        double dpot2MinLower = 0.0,
                        double dpot2MinUpper = 0.0,
                        double dpot2MaxLower = 0.0,
                        double dpot2MaxUpper = 0.0)
{
  const std::string filename = dataDir + "/" + bpFile;
  const std::string label = "legacy predefined " + dataModelName + " (" + bpFile + ")";
  bool result = Check(fides::io::DataSetReader::CheckForDataModelAttribute(filename),
                      label + ": missing predefined data model attribute");

  fides::predefined::InternalMetadataSource metadataSource(filename);
  result = Check(metadataSource.GetDataModelName() == dataModelName,
                 label + ": unexpected predefined data model name") &&
    result;

  Paths paths{ { "source", filename } };
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  const auto metaData = reader.ReadMetaData(paths);
  result =
    Check(metaData.Has(fides::keys::NUMBER_OF_BLOCKS()), label + ": missing block metadata") &&
    result;
  if (metaData.Has(fides::keys::NUMBER_OF_BLOCKS()))
  {
    const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
    result = Check(nBlocks.NumberOfItems == 1,
                   label + ": expected 1 block, got " + std::to_string(nBlocks.NumberOfItems)) &&
      result;
  }
  if (!expectedFields.empty())
    result = CheckFieldInfo(metaData, expectedFields, label) && result;
  if (expectedSteps > 0)
  {
    result = CheckNumberOfSteps(metaData, expectedSteps, label) && result;
    result = CheckTimeArray(metaData, { 0.1, 1.1, 2.1, 3.1, 4.1 }, label) && result;
  }

  reader.PrepareNextStep(paths);
  if (expectedSteps > 0)
    result = CheckTimeValue(reader.ReadMetaData(paths), 0.1, label) && result;
  auto output = ReadViskores(reader, paths, fides::metadata::MetaData());
  result = CheckPredefinedOutput(
             output, kind, dpot2MinLower, dpot2MinUpper, dpot2MaxLower, dpot2MaxUpper, label) &&
    result;
  result = ValidatePredefinedSchema(filename, schemaFile, label) && result;
  return result;
}

bool TestPredefinedLegacyFiles(const std::string& dataDir, const std::string& schemaFile)
{
  bool result = true;
  result = TestPredefinedFile(dataDir,
                              schemaFile,
                              "uniform",
                              "cartesian-attr.bp",
                              PredefinedOutputKind::Uniform,
                              { { "density", fides::FieldAssociation::Points } }) &&
    result;
  result = TestPredefinedFile(dataDir,
                              schemaFile,
                              "rectilinear",
                              "rectilinear-attr.bp",
                              PredefinedOutputKind::Rectilinear,
                              { { "scalars", fides::FieldAssociation::Points } }) &&
    result;
  result = TestPredefinedFile(dataDir,
                              schemaFile,
                              "unstructured",
                              "tris-explicit-attr.bp",
                              PredefinedOutputKind::Unstructured,
                              {}) &&
    result;
  result = TestPredefinedFile(dataDir,
                              schemaFile,
                              "unstructured_single",
                              "tris-blocks-attr.bp",
                              PredefinedOutputKind::UnstructuredSingle,
                              { { "dpot", fides::FieldAssociation::Points },
                                { "dpot2", fides::FieldAssociation::Points } },
                              0,
                              0.1486,
                              0.1487,
                              0.8513,
                              0.851331) &&
    result;
  result = TestPredefinedFile(dataDir,
                              schemaFile,
                              "unstructured_single",
                              "tris-blocks-time-attr.bp",
                              PredefinedOutputKind::UnstructuredSingle,
                              { { "dpot", fides::FieldAssociation::Points },
                                { "dpot2", fides::FieldAssociation::Points } },
                              5,
                              0.1635,
                              0.1636,
                              0.9364,
                              0.9365) &&
    result;
  return result;
}

}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int retVal = 0;
  try
  {
    if (argc != 4)
    {
      std::cerr << "Usage: " << argv[0] << " <json-dir> <data-dir> <schema-file>" << std::endl;
      retVal = 1;
    }
    else
    {
      const std::string jsonDir = argv[1];
      const std::string dataDir = argv[2];
      const std::string schemaFile = argv[3];

      bool result = true;
      result = TestUnstructuredSingle(jsonDir, dataDir) && result;
      result = TestUnstructuredExplicit(jsonDir, dataDir) && result;
      result = TestUnstructuredNoFields(dataDir) && result;
      result = TestSchemaAttributeFile(dataDir) && result;
      result = TestStepSelection(jsonDir, dataDir) && result;
      result = TestStreamingRead(jsonDir, dataDir) && result;
      result = TestSeparateSourcesStreaming(jsonDir, dataDir) && result;
      result = TestStaticMeshStreaming(jsonDir, dataDir) && result;
      result = TestStructuredLegacyFiles(jsonDir) && result;
      result = TestPredefinedLegacyFiles(dataDir, schemaFile) && result;
      retVal = result ? 0 : 1;
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "Error: " << e.what() << std::endl;
    retVal = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
