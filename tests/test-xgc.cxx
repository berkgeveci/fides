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

#include <viskores/cont/ArrayHandleStride.h>
#include <viskores/cont/CellSetExtrude.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/io/VTKDataSetWriter.h>

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <array>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using XGCCoordinates = viskores::cont::ArrayHandle<viskores::Vec3f_64>;

static void CheckClose(viskores::Float64 actual,
                       viskores::Float64 expected,
                       const std::string& message)
{
  if (std::abs(actual - expected) > 1.e-12)
    throw std::runtime_error(message);
}

static void CheckWedgeConnectivity(const viskores::cont::CellSetExtrude& cellSet,
                                   viskores::Id numberOfPlanes,
                                   viskores::Id numberOfPointsPerPlane,
                                   bool isPeriodic)
{
  constexpr viskores::Id numberOfCellsPerPlane = 41087;
  const viskores::Id lastCellPlane = isPeriodic ? numberOfPlanes - 1 : numberOfPlanes - 2;
  const std::array<viskores::Id, 3> planeCellIds = { 0,
                                                     numberOfCellsPerPlane / 2,
                                                     numberOfCellsPerPlane - 1 };
  const std::array<viskores::Id, 3> cellPlanes = { 0, lastCellPlane / 2, lastCellPlane };

  for (const viskores::Id planeCellId : planeCellIds)
  {
    viskores::Id basePointIds[6];
    cellSet.GetCellPointIds(planeCellId, basePointIds);
    for (const viskores::Id cellPlane : cellPlanes)
    {
      viskores::Id pointIds[6];
      cellSet.GetCellPointIds(cellPlane * numberOfCellsPerPlane + planeCellId, pointIds);
      const viskores::Id nextPlane = isPeriodic ? (cellPlane + 1) % numberOfPlanes : cellPlane + 1;
      for (viskores::IdComponent vertex = 0; vertex < 3; ++vertex)
      {
        const viskores::Id basePointId = basePointIds[vertex];
        if (pointIds[vertex] != cellPlane * numberOfPointsPerPlane + basePointId ||
            pointIds[vertex + 3] != nextPlane * numberOfPointsPerPlane + basePointId)
        {
          throw std::runtime_error("Incorrect XGC wedge connectivity at a plane boundary.");
        }
      }
    }
  }
}

static void CheckDataSet(const viskores::cont::DataSet& ds,
                         viskores::Id totalPlanes,
                         viskores::Id planesOwned,
                         viskores::Id planeStartId,
                         bool isPeriodic)
{
  const auto& cellSet = ds.GetCellSet();
  if (!cellSet.IsType<viskores::cont::CellSetExtrude>())
  {
    throw std::runtime_error("CellSet for XGC should be type CellSetExtrude");
  }

  const auto csXGC = cellSet.AsCellSet<viskores::cont::CellSetExtrude>();
  if (csXGC.GetIsPeriodic() != isPeriodic || csXGC.GetNumberOfPlanes() != planesOwned)
    throw std::runtime_error("Incorrect XGC cell-set plane layout.");

  const auto nextNode = csXGC.GetNextNodeArray().ReadPortal();
  if (nextNode.GetNumberOfValues() != csXGC.GetNumberOfPointsPerPlane())
    throw std::runtime_error("The XGC identity map has the wrong size.");
  for (viskores::Id pointId = 0; pointId < nextNode.GetNumberOfValues(); ++pointId)
  {
    if (nextNode.Get(pointId) != pointId)
      throw std::runtime_error("The XGC mesh must use identity inter-plane connectivity.");
  }

  const viskores::Id numPlanes = planesOwned;
  const viskores::Id numPointsPerPlane = cellSet.GetNumberOfPoints() / numPlanes;
  if (numPointsPerPlane != 20694)
  {
    throw std::runtime_error("There should be 20,694 points per plane in this dataset.");
  }
  if (numPointsPerPlane * numPlanes != cellSet.GetNumberOfPoints())
  {
    throw std::runtime_error("The total number of points in the cell set is incorrect");
  }
  const viskores::Id expectedCells = 41087 * (isPeriodic ? numPlanes : numPlanes - 1);
  if (cellSet.GetNumberOfCells() != expectedCells)
    throw std::runtime_error("The XGC cell count is incorrect.");

  CheckWedgeConnectivity(csXGC, numPlanes, numPointsPerPlane, isPeriodic);

  // CoordinateSystem checks
  if (ds.GetNumberOfCoordinateSystems() < 1)
  {
    throw std::runtime_error("XGC should have a coordinate system");
  }
  const auto& coordSys = ds.GetCoordinateSystem(0);
  if (numPointsPerPlane * numPlanes != coordSys.GetNumberOfPoints())
  {
    throw std::runtime_error("The total number of points in the coordinate system is incorrect");
  }
  const auto& coords = coordSys.GetData().AsArrayHandle<XGCCoordinates>();
  const auto coordsPortal = coords.ReadPortal();
  for (viskores::Id i = 0; i < coordsPortal.GetNumberOfValues(); ++i)
  {
    auto v = coordsPortal.Get(i);

    if (v[2] < -0.63904 || v[2] > 2.33904)
    {
      throw std::runtime_error(
        "z-coordinate out of bounds specified by the rz field in xgc.mesh.bp");
    }
    for (viskores::Id j = 0; j < 2; ++j)
    {
      if (!std::isfinite(v[j]))
      {
        throw std::runtime_error("XGC coordinates should not be nan or inf.");
      }
    }
  }

  for (viskores::Id localPlane = 0; localPlane < planesOwned; ++localPlane)
  {
    const auto point = coordsPortal.Get(localPlane * numPointsPerPlane);
    const viskores::Float64 radius = std::sqrt(point[0] * point[0] + point[1] * point[1]);
    const viskores::Float64 phi =
      (planeStartId + localPlane + 0.5) * viskores::TwoPi() / totalPlanes;
    CheckClose(point[0] / radius, std::cos(phi), "Incorrect XGC x coordinate.");
    CheckClose(point[1] / radius, std::sin(phi), "Incorrect XGC y coordinate.");
  }
}

template <typename T>
static void CheckField(const viskores::cont::DataSet& ds,
                       const std::string& vname,
                       const viskores::Range& minRange,
                       const viskores::Range& maxRange)
{
  if (!ds.HasField(vname))
  {
    throw std::runtime_error("Field not found: " + vname);
  }

  viskores::cont::ArrayHandle<viskores::Range> rangeArray = ds.GetField(vname).GetRange();
  auto vRange = rangeArray.ReadPortal().Get(0);
  if (!minRange.Contains(vRange.Min) || !maxRange.Contains(vRange.Max))
  {
    throw std::runtime_error("Range for " + vname + " is incorrect: [" +
                             std::to_string(vRange.Min) + ", " + std::to_string(vRange.Max) + "]");
  }
}

template <typename T>
static void CheckField(const viskores::cont::DataSet& ds, const std::string& vname)
{
  viskores::Range r(-1e20, 1e20);
  CheckField<T>(ds, vname, r, r);
}

static void CheckPointFieldSize(const viskores::cont::DataSet& ds, const std::string& fieldName)
{
  if (ds.GetField(fieldName).GetData().GetNumberOfValues() != ds.GetNumberOfPoints())
    throw std::runtime_error("Incorrect point-field size for " + fieldName);
}

static void CheckPhiField(const viskores::cont::DataSet& ds,
                          viskores::Id totalPlanes,
                          viskores::Id planeStartId)
{
  const auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>();
  const viskores::Id numberOfPlanes = cellSet.GetNumberOfPlanes();
  const viskores::Id numberOfPointsPerPlane = cellSet.GetNumberOfPointsPerPlane();
  const auto phi = ds.GetField("Phi")
                     .GetData()
                     .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                     .ReadPortal();
  CheckPointFieldSize(ds, "Phi");
  for (viskores::Id localPlane = 0; localPlane < numberOfPlanes; ++localPlane)
  {
    const viskores::Float64 expected =
      (planeStartId + localPlane + 0.5) * viskores::TwoPi() / totalPlanes;
    CheckClose(
      phi.Get(localPlane * numberOfPointsPerPlane), expected, "Incorrect derived XGC Phi value.");
  }
}

static void Check2DPointField(const viskores::cont::DataSet& ds, const std::string& fieldName)
{
  const auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>();
  const auto field = ds.GetField(fieldName)
                       .GetData()
                       .AsArrayHandle<viskores::cont::ArrayHandleStride<viskores::Float64>>()
                       .ReadPortal();
  CheckPointFieldSize(ds, fieldName);
  const viskores::Id pointsPerPlane = cellSet.GetNumberOfPointsPerPlane();
  for (const viskores::Id pointId : std::array<viskores::Id, 3>{ 0, 17, pointsPerPlane - 1 })
  {
    const viskores::Float64 expected = field.Get(pointId);
    for (viskores::Id plane = 1; plane < cellSet.GetNumberOfPlanes(); ++plane)
      CheckClose(field.Get(plane * pointsPerPlane + pointId),
                 expected,
                 "The 2D XGC point field was not replicated.");
  }
}

static void CheckMappedDpot(const viskores::cont::DataSet& ds)
{
  const auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>();
  const auto dpot = ds.GetField("dpot")
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                      .ReadPortal();
  const viskores::Id pointsPerPlane = cellSet.GetNumberOfPointsPerPlane();
  const std::array<viskores::Id, 3> pointIds = { 0, 17, pointsPerPlane - 1 };
  const std::array<viskores::Float64, 3> firstPlaneValues = { -0.0091763088260148912,
                                                              0.40443551753818663,
                                                              -0.00012696936355250667 };
  const std::array<viskores::Float64, 3> seamPlaneValues = { -0.0092475054395815739,
                                                             0.40855075190720469,
                                                             0.0011472374182000446 };
  for (std::size_t index = 0; index < pointIds.size(); ++index)
  {
    CheckClose(dpot.Get(pointIds[index]),
               firstPlaneValues[index],
               "The forward/reverse XGC dpot mapping is incorrect.");
    CheckClose(dpot.Get(3 * pointsPerPlane + pointIds[index]),
               seamPlaneValues[index],
               "The XGC dpot mapping did not wrap the periodic source planes.");
  }
}

static void CheckPartitionMatchesReference(const viskores::cont::DataSet& partition,
                                           const viskores::cont::DataSet& reference,
                                           viskores::Id totalPlanes,
                                           viskores::Id planeStartId)
{
  const auto partitionCoordinates =
    partition.GetCoordinateSystem().GetData().AsArrayHandle<XGCCoordinates>();
  const auto referenceCoordinates =
    reference.GetCoordinateSystem().GetData().AsArrayHandle<XGCCoordinates>();
  const auto partitionCoordinatesPortal = partitionCoordinates.ReadPortal();
  const auto referenceCoordinatesPortal = referenceCoordinates.ReadPortal();
  const auto partitionDpot = partition.GetField("dpot")
                               .GetData()
                               .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                               .ReadPortal();
  const auto referenceDpot = reference.GetField("dpot")
                               .GetData()
                               .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                               .ReadPortal();
  const auto partitionPhi = partition.GetField("Phi")
                              .GetData()
                              .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                              .ReadPortal();
  const auto referencePhi = reference.GetField("Phi")
                              .GetData()
                              .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                              .ReadPortal();

  const auto partitionCellSet = partition.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>();
  const auto referenceCellSet = reference.GetCellSet().AsCellSet<viskores::cont::CellSetExtrude>();
  const viskores::Id pointsPerPlane = partitionCellSet.GetNumberOfPointsPerPlane();
  if (referenceCellSet.GetNumberOfPointsPerPlane() != pointsPerPlane)
    throw std::runtime_error("Partition and reference XGC meshes have different plane sizes.");

  for (viskores::Id localPlane = 0; localPlane < partitionCellSet.GetNumberOfPlanes(); ++localPlane)
  {
    const viskores::Id referencePlane = (planeStartId + localPlane) % totalPlanes;
    const viskores::Id partitionOffset = localPlane * pointsPerPlane;
    const viskores::Id referenceOffset = referencePlane * pointsPerPlane;
    for (viskores::Id pointId = 0; pointId < pointsPerPlane; ++pointId)
    {
      const auto partitionPoint = partitionCoordinatesPortal.Get(partitionOffset + pointId);
      const auto referencePoint = referenceCoordinatesPortal.Get(referenceOffset + pointId);
      for (viskores::IdComponent component = 0; component < 3; ++component)
      {
        CheckClose(partitionPoint[component],
                   referencePoint[component],
                   "Partitioned XGC coordinates do not match the full read.");
      }
      CheckClose(partitionDpot.Get(partitionOffset + pointId),
                 referenceDpot.Get(referenceOffset + pointId),
                 "Partitioned XGC field data do not match the full read.");
    }

    CheckClose(std::cos(partitionPhi.Get(partitionOffset)),
               std::cos(referencePhi.Get(referenceOffset)),
               "Partitioned XGC Phi does not match the full read.");
    CheckClose(std::sin(partitionPhi.Get(partitionOffset)),
               std::sin(referencePhi.Get(referenceOffset)),
               "Partitioned XGC Phi does not match the full read.");
  }
}

static void CheckPlaneInsertion(const std::string& dataModelFile)
{
  {
    fides::io::DataSetReader reader(dataModelFile);
    reader.ReadMetaData();
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
    selections.Set(fides::keys::fusion::PLANE_INSERTION(), fides::metadata::Size(0));
    auto ir = reader.ReadDataSet(selections);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 1)
      throw std::runtime_error("Zero XGC plane insertion changed the partition count.");
    CheckDataSet(output.GetPartition(0), 4, 4, 0, true);
  }

  fides::io::DataSetReader reader(dataModelFile);
  reader.ReadMetaData();
  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
  selections.Set(fides::keys::fusion::PLANE_INSERTION(), fides::metadata::Size(1));
  // Plane insertion is an option of the Viskores importer: the read
  // ignores it, ToViskores rejects it.
  auto ir = reader.ReadDataSet(selections);
  try
  {
    fides::ToViskores(*ir, selections);
  }
  catch (const std::runtime_error& error)
  {
    if (std::string(error.what()).find("field-following interpolation") != std::string::npos)
      return;
    throw;
  }
  throw std::runtime_error(
    "XGC plane insertion should fail until field-following interpolation exists.");
}

// The fusion options belong to the Viskores importer: the IR does not
// depend on them, and one IR gives either periodicity.
static void CheckOptionsOnlyAtImport(const std::string& multiBlockDataModelFile)
{
  fides::metadata::MetaData plain;
  plain.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
  fides::metadata::MetaData withOptions = plain;
  withOptions.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(false));
  withOptions.Set(fides::keys::fusion::PLANE_INSERTION(), fides::metadata::Size(0));

  fides::io::DataSetReader reader(multiBlockDataModelFile);
  reader.ReadMetaData();
  auto ir = reader.ReadDataSet(plain);
  fides::io::DataSetReader otherReader(multiBlockDataModelFile);
  otherReader.ReadMetaData();
  auto irWithOptions = otherReader.ReadDataSet(withOptions);
  conduit::Node info;
  if (ir->GetOutputNode().diff(irWithOptions->GetOutputNode(), info))
  {
    throw std::runtime_error("The XGC IR depends on the fusion options: " + info.to_yaml());
  }

  // Both partitions hold three planes in the IR (their units); the last
  // one holds plane 0 again, which a non-periodic import drops.
  const conduit::Node& partitions = ir->GetOutputNode()["items"][0]["partitions"];
  for (conduit::index_t p = 0; p < 2; ++p)
  {
    const conduit::Node& units = partitions[p]["units"];
    if (units["start"].to_int64() != 2 * p || units["count"].to_int64() != 3 ||
        units["total"].to_int64() != 4 || units["partitions"].to_int64() != 2 ||
        partitions[p]["coordinate_system/type"].as_string() != "fides/xgc")
    {
      throw std::runtime_error("Unexpected XGC IR: " + partitions[p].to_yaml());
    }
  }
  // dpot holds the partition's planes and the next one (extra_units: 1).
  const conduit::Node* dpotNode = nullptr;
  const conduit::Node& fields = partitions[1]["fields"];
  for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
  {
    if (fields[k]["name"].as_string() == "dpot")
    {
      dpotNode = &fields[k];
    }
  }
  if (dpotNode == nullptr)
  {
    throw std::runtime_error("The XGC IR has no dpot field.");
  }
  const conduit::Node& dpot = *dpotNode;
  if (dpot["values_units/start"].to_int64() != 2 || dpot["values_units/count"].to_int64() != 4 ||
      dpot["custom/type"].as_string() != "fides/xgc_field_following")
  {
    throw std::runtime_error("Unexpected XGC dpot IR: " + dpot.to_yaml());
  }

  for (const bool periodic : { true, false })
  {
    fides::metadata::MetaData options;
    options.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(periodic));
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, options);
    if (output.GetNumberOfPartitions() != 2)
      throw std::runtime_error("Expected two XGC partitions.");
    CheckDataSet(output.GetPartition(0), 4, 3, 0, false);
    CheckDataSet(output.GetPartition(1), 4, periodic ? 3 : 2, 2, false);
    CheckPointFieldSize(output.GetPartition(1), "dpot");
  }
}

static void CheckMultiBlock(const std::string& singleBlockDataModelFile,
                            const std::string& multiBlockDataModelFile)
{
  for (const bool globalPeriodic : { true, false })
  {
    fides::io::DataSetReader referenceReader(singleBlockDataModelFile);
    fides::io::DataSetReader reader(multiBlockDataModelFile);
    referenceReader.ReadMetaData();
    reader.ReadMetaData();

    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
    selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(),
                   fides::metadata::Bool(globalPeriodic));
    selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));

    auto referenceIr = referenceReader.ReadDataSet(selections);
    viskores::cont::PartitionedDataSet referenceOutput =
      fides::ToViskores(*referenceIr, selections);
    if (referenceOutput.GetNumberOfPartitions() != 1)
      throw std::runtime_error("The single-block XGC reader retained another reader's layout.");
    const auto& reference = referenceOutput.GetPartition(0);

    auto ir = reader.ReadDataSet(selections);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 2)
      throw std::runtime_error("Expected two XGC partitions.");

    const viskores::Id expectedPlanes[2] = { 3, globalPeriodic ? 3 : 2 };
    const viskores::Id expectedStarts[2] = { 0, 2 };
    viskores::Id totalCells = 0;
    for (viskores::Id partition = 0; partition < 2; ++partition)
    {
      const auto& dataSet = output.GetPartition(partition);
      CheckDataSet(dataSet, 4, expectedPlanes[partition], expectedStarts[partition], false);
      CheckPointFieldSize(dataSet, "dpot");
      Check2DPointField(dataSet, "psi");
      CheckPhiField(dataSet, 4, expectedStarts[partition]);
      CheckPartitionMatchesReference(dataSet, reference, 4, expectedStarts[partition]);
      totalCells += dataSet.GetNumberOfCells();
    }
    if (totalCells != 41087 * (globalPeriodic ? 4 : 3))
      throw std::runtime_error("Incorrect global XGC cell count.");
  }

  fides::io::DataSetReader referenceReader(singleBlockDataModelFile);
  fides::io::DataSetReader reader(multiBlockDataModelFile);
  referenceReader.ReadMetaData();
  reader.ReadMetaData();
  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
  selections.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
  selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));
  auto ir = reader.ReadDataSet(selections);
  viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
  if (output.GetNumberOfPartitions() != 1)
    throw std::runtime_error("Expected one selected XGC partition.");
  CheckDataSet(output.GetPartition(0), 4, 3, 2, false);
  CheckPointFieldSize(output.GetPartition(0), "dpot");
  Check2DPointField(output.GetPartition(0), "psi");

  fides::metadata::MetaData referenceSelections;
  referenceSelections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
  referenceSelections.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));
  auto referenceIr = referenceReader.ReadDataSet(referenceSelections);
  viskores::cont::PartitionedDataSet referenceOutput =
    fides::ToViskores(*referenceIr, referenceSelections);
  if (referenceOutput.GetNumberOfPartitions() != 1)
    throw std::runtime_error("Expected one reference XGC partition.");
  CheckPartitionMatchesReference(output.GetPartition(0), referenceOutput.GetPartition(0), 4, 2);
}

static void CheckReaderIsolation(const std::string& singleBlockDataModelFile,
                                 const std::string& multiBlockDataModelFile)
{
  {
    fides::io::DataSetReader singleBlockReader(singleBlockDataModelFile);
    fides::io::DataSetReader multiBlockReader(multiBlockDataModelFile);
    const auto singleBlockMetadata = singleBlockReader.ReadMetaData();
    const auto multiBlockMetadata = multiBlockReader.ReadMetaData();
    if (singleBlockMetadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS())
            .NumberOfItems != 1 ||
        multiBlockMetadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS())
            .NumberOfItems != 2)
    {
      throw std::runtime_error("XGC reader configuration leaked between data models.");
    }
  }

  {
    fides::io::DataSetReader multiBlockReader(multiBlockDataModelFile);
    fides::io::DataSetReader singleBlockReader(singleBlockDataModelFile);
    const auto multiBlockMetadata = multiBlockReader.ReadMetaData();
    const auto singleBlockMetadata = singleBlockReader.ReadMetaData();
    if (multiBlockMetadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS())
            .NumberOfItems != 2 ||
        singleBlockMetadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS())
            .NumberOfItems != 1)
    {
      throw std::runtime_error("XGC reader construction order changed the block layout.");
    }
  }
}

static void CheckReaderReuse(const std::string& singleBlockDataModelFile,
                             const std::string& multiBlockDataModelFile)
{
  {
    fides::io::DataSetReader reader(singleBlockDataModelFile);
    reader.ReadMetaData();
    for (const bool isPeriodic : { true, false, true })
    {
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
      selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(),
                     fides::metadata::Bool(isPeriodic));
      auto ir = reader.ReadDataSet(selections);
      viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
      if (output.GetNumberOfPartitions() != 1)
        throw std::runtime_error("Reused XGC reader returned the wrong partition count.");
      CheckDataSet(output.GetPartition(0), 4, 4, 0, isPeriodic);
    }
  }

  {
    fides::io::DataSetReader reader(multiBlockDataModelFile);
    reader.ReadMetaData();
    const std::array<size_t, 4> blockIds = { 0, 1, 1, 0 };
    const std::array<bool, 4> periodicity = { true, true, false, false };
    const std::array<viskores::Id, 4> expectedPlanes = { 3, 3, 2, 3 };
    const std::array<viskores::Id, 4> expectedStarts = { 0, 2, 2, 0 };
    for (std::size_t index = 0; index < blockIds.size(); ++index)
    {
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
      selections.Set(fides::keys::BLOCK_SELECTION(),
                     fides::metadata::Vector<size_t>({ blockIds[index] }));
      selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(),
                     fides::metadata::Bool(periodicity[index]));
      auto ir = reader.ReadDataSet(selections);
      viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
      if (output.GetNumberOfPartitions() != 1)
        throw std::runtime_error("Reused XGC reader retained an earlier block selection.");
      CheckDataSet(output.GetPartition(0), 4, expectedPlanes[index], expectedStarts[index], false);
    }

    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
    selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), fides::metadata::Bool(false));
    auto ir = reader.ReadDataSet(selections);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 2)
      throw std::runtime_error("Reused XGC reader retained an earlier block selection.");
    CheckDataSet(output.GetPartition(0), 4, 3, 0, false);
    CheckDataSet(output.GetPartition(1), 4, 2, 2, false);
  }
}

// The data model declares a field-following field (dpot), so the mesh is
// rotated by half a plane whether or not dpot is read: leaving it out of
// FIELDS gives the same points and Phi.
static void CheckPlaneOffsetWithoutDpot(const std::string& dataModelFile)
{
  auto read = [&](bool withDpot) {
    fides::io::DataSetReader reader(dataModelFile);
    reader.ReadMetaData();
    fides::metadata::MetaData selections;
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
    selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));
    if (!withDpot)
    {
      fides::metadata::Vector<fides::metadata::FieldInformation> fields;
      fields.Data.emplace_back("pot0", fides::FieldAssociation::WholeDataSet);
      selections.Set(fides::keys::FIELDS(), fields);
    }
    auto ir = reader.ReadDataSet(selections);
    const conduit::Node& item = ir->GetOutputNode()["items"][0];
    bool listed = false;
    for (conduit::index_t t = 0; t < item["custom_types"].number_of_children(); ++t)
    {
      listed |= item["custom_types"][t].as_string() == "fides/xgc_field_following";
    }
    if (!listed)
    {
      throw std::runtime_error("The XGC item does not list fides/xgc_field_following.");
    }
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 1)
      throw std::runtime_error("Expected one XGC partition.");
    return output.GetPartition(0);
  };
  const viskores::cont::DataSet withDpot = read(true);
  const viskores::cont::DataSet withoutDpot = read(false);
  if (!withDpot.HasPointField("dpot") || withoutDpot.HasPointField("dpot"))
    throw std::runtime_error("The FIELDS selection did not leave dpot out.");
  CheckDataSet(withoutDpot, 4, 4, 0, true);
  CheckPhiField(withoutDpot, 4, 0);
  const auto a =
    withDpot.GetCoordinateSystem().GetData().AsArrayHandle<XGCCoordinates>().ReadPortal();
  const auto b =
    withoutDpot.GetCoordinateSystem().GetData().AsArrayHandle<XGCCoordinates>().ReadPortal();
  const auto phiA = withDpot.GetField("Phi")
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                      .ReadPortal();
  const auto phiB = withoutDpot.GetField("Phi")
                      .GetData()
                      .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                      .ReadPortal();
  if (a.GetNumberOfValues() != b.GetNumberOfValues() ||
      phiA.GetNumberOfValues() != phiB.GetNumberOfValues())
    throw std::runtime_error("Leaving dpot out changed the XGC mesh size.");
  for (viskores::Id i = 0; i < a.GetNumberOfValues(); ++i)
  {
    if (a.Get(i) != b.Get(i) || phiA.Get(i) != phiB.Get(i))
      throw std::runtime_error("Leaving dpot out moved the XGC mesh.");
  }
}

// The importer reads an XGC point field as one value per mesh point whatever
// components the IR gives it: dpot without "is_vector": "false" reads a
// plane (a 1 x N block) as one tuple of N components, and gives the same
// data sets.
static void CheckWithoutIsVector(const std::string& dataModelFile, viskores::Id numPartitions)
{
  std::ifstream file(dataModelFile);
  std::stringstream text;
  text << file.rdbuf();
  std::string json = text.str();
  const std::string variable = "\"variable\": \"dpot\",";
  const std::string isVector = "\"is_vector\": \"false\",";
  const auto at = json.find(variable);
  const auto key = at == std::string::npos ? at : json.find(isVector, at);
  if (key == std::string::npos || key - at > variable.size() + 16)
    throw std::runtime_error("Expected dpot to have is_vector false in " + dataModelFile);
  json.erase(key, isVector.size());

  const std::string dir = dataModelFile.substr(0, dataModelFile.find_last_of("/\\") + 1);
  std::unordered_map<std::string, std::string> paths;
  for (const char* source : { "mesh", "3d", "diag", "units", "ff_hdp_fwd", "ff_hdp_rev" })
  {
    paths[source] = dir;
  }

  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));

  fides::io::DataSetReader referenceReader(dataModelFile);
  referenceReader.ReadMetaData();
  auto referenceIr = referenceReader.ReadDataSet(selections);
  const auto reference = fides::ToViskores(*referenceIr, selections);

  fides::io::DataSetReader reader(json, fides::io::DataSetReader::DataModelInput::JSONString);
  reader.ReadMetaData(paths);
  auto ir = reader.ReadDataSet(paths, selections);
  const auto output = fides::ToViskores(*ir, selections);

  if (reference.GetNumberOfPartitions() != numPartitions ||
      output.GetNumberOfPartitions() != numPartitions)
    throw std::runtime_error("Unexpected number of XGC partitions without is_vector.");
  for (viskores::Id p = 0; p < numPartitions; ++p)
  {
    CheckPointFieldSize(output.GetPartition(p), "dpot");
    const auto a = reference.GetPartition(p)
                     .GetField("dpot")
                     .GetData()
                     .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                     .ReadPortal();
    const auto b = output.GetPartition(p)
                     .GetField("dpot")
                     .GetData()
                     .AsArrayHandle<viskores::cont::ArrayHandle<viskores::Float64>>()
                     .ReadPortal();
    if (a.GetNumberOfValues() != b.GetNumberOfValues())
      throw std::runtime_error("dpot without is_vector has another size.");
    for (viskores::Id i = 0; i < a.GetNumberOfValues(); ++i)
    {
      if (a.Get(i) != b.Get(i))
        throw std::runtime_error("dpot without is_vector has other values.");
    }
  }
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc < 3)
  {
    std::cerr << argv[0]
              << " <name of the json file> <name of the multiblock json file>"
                 " <optional write data>\n";
    return 1;
  }

  bool writeVTK = false;
  if (argc >= 4)
    writeVTK = std::atoi(argv[3]) == 1;

  CheckReaderIsolation(argv[1], argv[2]);

  for (const bool isPeriodic : { true, false })
  {
    std::string dataModelFile = std::string(argv[1]);
    fides::io::DataSetReader reader(dataModelFile);

    reader.ReadMetaData();

    fides::metadata::MetaData selections;
    fides::metadata::Bool periodic(isPeriodic);
    selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), periodic);

    fides::metadata::Index idx(2);
    selections.Set(fides::keys::STEP_SELECTION(), idx);

    fides::metadata::Bool addR(true), addPhi(true), addPsi(true);
    selections.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
    selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);
    selections.Set(fides::keys::fusion::ADD_PSI_FIELD(), addPsi);

    auto ir = reader.ReadDataSet(selections);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 1)
      throw std::runtime_error("Expected one XGC partition.");

    const auto& ds = output.GetPartition(0);

    CheckDataSet(ds, 4, 4, 0, isPeriodic);
    CheckPointFieldSize(ds, "dpot");
    CheckMappedDpot(ds);
    CheckPhiField(ds, 4, 0);

    CheckField<viskores::Float64>(
      ds, "pot0", viskores::Range(1.67863, 1.67865), viskores::Range(90.7623, 90.7625));
    CheckField<viskores::Float64>(
      ds, "dpot", viskores::Range(-13.8599, -13.8596), viskores::Range(14.4420, 14.4423));

    CheckField<viskores::Float64>(
      ds, "R", viskores::Range(1.060, 1.061), viskores::Range(2.339, 2.34));
    CheckField<viskores::Float64>(
      ds, "Psi", viskores::Range(-.001, 0.001), viskores::Range(0.02463, 0.02464));

    viskores::Float64 phiMin = viskores::TwoPi() * 0.125;
    viskores::Float64 phiMax = viskores::TwoPi() * 0.875;
    CheckField<viskores::Float64>(ds,
                                  "Phi",
                                  viskores::Range(phiMin - 0.01, phiMin + 0.01),
                                  viskores::Range(phiMax - 0.01, phiMax + 0.01));

    if (writeVTK)
    {
      std::string fname = "xgc-output.vtk";
      std::cout << "writing output in vtk format to " << fname << std::endl;
      viskores::io::VTKDataSetWriter writer(fname);
      writer.WriteDataSet(ds);
    }
  }

  CheckPlaneInsertion(argv[1]);
  CheckWithoutIsVector(argv[1], 1);
  CheckWithoutIsVector(argv[2], 2);

  //Do a time varying test.
  std::string dataModelFile = std::string(argv[1]);
  fides::io::DataSetReader reader(dataModelFile);

  auto metaData = reader.ReadMetaData();

  bool val = true;
  fides::metadata::Bool addR(val), addPhi(val), addPsi(val);
  metaData.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
  metaData.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);
  metaData.Set(fides::keys::fusion::ADD_PSI_FIELD(), addPsi);

  int stepCount = 0;
  while (true)
  {
    std::cout << "Step= " << stepCount << std::endl;
    fides::StepStatus status = reader.PrepareNextStep();
    if (status == fides::StepStatus::EndOfStream)
    {
      break;
    }

    auto ir = reader.ReadDataSet(metaData);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, metaData);
    if (output.GetNumberOfPartitions() != 1)
    {
      throw std::runtime_error("Streaming XGC: expected 1 output block, got " +
                               std::to_string(output.GetNumberOfPartitions()));
    }
    const auto& ds = output.GetPartition(0);
    CheckDataSet(ds, 4, 4, 0, true);
    CheckPointFieldSize(ds, "dpot");
    CheckPhiField(ds, 4, 0);

    CheckField<viskores::Float64>(ds, "pot0");
    CheckField<viskores::Float64>(ds, "dpot");

    CheckField<viskores::Float64>(
      ds, "R", viskores::Range(1.060, 1.061), viskores::Range(2.339, 2.34));
    CheckField<viskores::Float64>(
      ds, "Psi", viskores::Range(-.001, 0.001), viskores::Range(0.02463, 0.02464));

    viskores::Float64 phiMin = viskores::TwoPi() * 0.125;
    viskores::Float64 phiMax = viskores::TwoPi() * 0.875;
    CheckField<viskores::Float64>(ds,
                                  "Phi",
                                  viskores::Range(phiMin - 0.01, phiMin + 0.01),
                                  viskores::Range(phiMax - 0.01, phiMax + 0.01));

    stepCount++;
  }
  // xgc.3d.bp, the step source, has 10 steps.
  if (stepCount != 10)
  {
    throw std::runtime_error("Streaming XGC read " + std::to_string(stepCount) +
                             " steps instead of 10.");
  }

  CheckMultiBlock(argv[1], argv[2]);
  CheckPlaneOffsetWithoutDpot(argv[1]);
  CheckReaderReuse(argv[1], argv[2]);
  CheckOptionsOnlyAtImport(argv[2]);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
