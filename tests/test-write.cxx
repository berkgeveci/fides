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
#include <fides/DataSetWriter.h>

#include <vtkm/VectorAnalysis.h>
#include <vtkm/cont/ArrayHandleCartesianProduct.h>
#include <vtkm/cont/ArrayHandleUniformPointCoordinates.h>
#include <vtkm/cont/ArrayPortalToIterators.h>
#include <vtkm/cont/CellSetStructured.h>
#include <vtkm/cont/DataSetBuilderExplicit.h>
#include <vtkm/cont/DataSetBuilderRectilinear.h>
#include <vtkm/cont/DataSetBuilderUniform.h>

#include <random>
#include <string>
#include <vector>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

class RandomNumbers {
public:
  RandomNumbers() : Gen(0), Dist(0, 1) {}

  vtkm::FloatDefault RandomFloat(vtkm::FloatDefault v0, vtkm::FloatDefault v1) {
    auto r = this->Dist(this->Gen);
    return v0 + (v1 - v0) * r;
  }

  template <typename T> T RandomVal(T v0, T v1) {
    vtkm::FloatDefault t = this->Dist(this->Gen);
    vtkm::FloatDefault dV = static_cast<vtkm::FloatDefault>(v1 - v0);

    return v0 + static_cast<T>(t * dV);
  }

private:
  std::default_random_engine Gen;
  std::uniform_real_distribution<vtkm::FloatDefault> Dist;
};

vtkm::cont::ArrayHandle<vtkm::FloatDefault>
MakeArray(std::size_t numValues, RandomNumbers &randomNumbers) {
  std::vector<vtkm::FloatDefault> arr;

  arr.resize(numValues);
  for (auto &v : arr) {
    v = randomNumbers.RandomFloat(-100, 100);
  }

  return vtkm::cont::make_ArrayHandle(arr, vtkm::CopyFlag::On);
}

vtkm::cont::ArrayHandle<vtkm::Vec3f>
MakeVecArray(std::size_t numValues, RandomNumbers &randomNumbers) {
  std::vector<vtkm::Vec3f> arr;

  arr.resize(numValues);
  for (auto &v : arr) {
    v[0] = randomNumbers.RandomFloat(-100, 100);
    v[1] = randomNumbers.RandomFloat(-100, 100);
    v[2] = randomNumbers.RandomFloat(-100, 100);
  }

  return vtkm::cont::make_ArrayHandle(arr, vtkm::CopyFlag::On);
}

vtkm::cont::PartitionedDataSet
DataSetsByRank(const std::vector<vtkm::cont::DataSet> &dataSets, int rank,
               int numRanks) {
  int numDataSets = static_cast<int>(dataSets.size());
  int nPer = numDataSets / numRanks;

  int i0 = rank * nPer, i1 = (rank + 1) * nPer;
  if (rank == numRanks - 1) {
    i1 = dataSets.size();
  }

  vtkm::cont::PartitionedDataSet pds;
  for (int i = i0; i < i1; i++) {
    pds.AppendPartition(dataSets[i]);
  }

  return pds;
}

void AddFields(vtkm::cont::DataSet &ds, RandomNumbers &randomNumbers) {
  std::size_t numPoints = static_cast<std::size_t>(ds.GetNumberOfPoints());
  std::size_t numCells = static_cast<std::size_t>(ds.GetNumberOfCells());

  // Add scalar fields.
  ds.AddPointField("varPoint", MakeArray(numPoints, randomNumbers));
  ds.AddCellField("varCell", MakeArray(numCells, randomNumbers));

  // Add vector fields.
  ds.AddPointField("vecPoint", MakeVecArray(numPoints, randomNumbers));
  ds.AddCellField("vecCell", MakeVecArray(numCells, randomNumbers));
}

std::vector<vtkm::cont::PartitionedDataSet>
MakeUniformData(int totalNumBlocks, int rank, int numRanks,
                RandomNumbers &randomNumbers) {
  std::vector<vtkm::cont::DataSet> dataSets;
  for (int i = 0; i < totalNumBlocks; i++) {
    vtkm::Vec3f spacing, origin;
    vtkm::Id3 dim;

    for (int j = 0; j < 3; j++) {
      spacing[j] = randomNumbers.RandomFloat(0.1, 10.);
      origin[j] = randomNumbers.RandomFloat(-100, 100);
      dim[j] = randomNumbers.RandomVal<int>(2, 10);
    }

    auto ds = vtkm::cont::DataSetBuilderUniform::Create(dim, origin, spacing);
    AddFields(ds, randomNumbers);
    dataSets.push_back(ds);
  }

  std::vector<vtkm::cont::PartitionedDataSet> ret;
  ret.push_back(DataSetsByRank(dataSets, rank, numRanks));
  return ret;
}

std::vector<vtkm::cont::PartitionedDataSet>
MakeRectilinearData(int totalNumBlocks, int rank, int numRanks,
                    RandomNumbers &randomNumbers) {
  std::vector<vtkm::cont::DataSet> dataSets;
  for (int i = 0; i < totalNumBlocks; i++) {
    std::vector<vtkm::FloatDefault> coords[3];

    for (int j = 0; j < 3; j++) {
      coords[j].resize(randomNumbers.RandomVal<int>(2, 20));
      auto v0 = randomNumbers.RandomFloat(-100, 100);
      for (auto &v : coords[j])
        v = v0 + randomNumbers.RandomFloat(.1, 10);
    }

    auto ds = vtkm::cont::DataSetBuilderRectilinear::Create(
        coords[0], coords[1], coords[2]);
    AddFields(ds, randomNumbers);
    dataSets.push_back(ds);
  }

  std::vector<vtkm::cont::PartitionedDataSet> ret;
  ret.push_back(DataSetsByRank(dataSets, rank, numRanks));
  return ret;
}

vtkm::cont::ArrayHandle<vtkm::Id>
MakeConnectivity(size_t numCoords, size_t numPtsPerCell,
                 RandomNumbers &randomNumbers) {
  size_t numCells = randomNumbers.RandomVal<size_t>(numCoords, 3 * numCoords);
  size_t totalNum = numCells * numPtsPerCell;
  std::vector<vtkm::Id> connectivity(totalNum, 0);

  for (auto &c : connectivity) {
    c = randomNumbers.RandomVal<vtkm::Id>(0, numCoords - 1);
  }

  auto connArray =
      vtkm::cont::make_ArrayHandle(connectivity, vtkm::CopyFlag::On);
  return connArray;
}

std::vector<vtkm::cont::PartitionedDataSet>
MakeUnstructuredSingleData(int totalNumBlocks, int rank, int numRanks,
                           RandomNumbers &randomNumbers) {
  std::vector<vtkm::cont::PartitionedDataSet> ret;

  constexpr int numShapes = 8;

  for (int shapeIdx = 0; shapeIdx < numShapes; shapeIdx++) {
    std::vector<vtkm::cont::DataSet> dataSets;
    for (int i = 0; i < totalNumBlocks; i++) {
      size_t numCoords = randomNumbers.RandomVal<size_t>(10, 100);
      auto coords = MakeVecArray(numCoords, randomNumbers);

      vtkm::cont::DataSet ds;
      if (shapeIdx == 0) {
        auto connArray = MakeConnectivity(numCoords, 1, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagVertex(), 1, connArray);
      } else if (shapeIdx == 1) {
        auto connArray = MakeConnectivity(numCoords, 2, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagLine(), 2, connArray);
      } else if (shapeIdx == 2) {
        auto connArray = MakeConnectivity(numCoords, 3, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagTriangle(), 3, connArray);
      } else if (shapeIdx == 3) {
        auto connArray = MakeConnectivity(numCoords, 4, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagQuad(), 4, connArray);
      } else if (shapeIdx == 4) {
        auto connArray = MakeConnectivity(numCoords, 4, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagTetra(), 4, connArray);
      } else if (shapeIdx == 5) {
        auto connArray = MakeConnectivity(numCoords, 8, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagHexahedron(), 8, connArray);
      } else if (shapeIdx == 6) {
        auto connArray = MakeConnectivity(numCoords, 6, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagWedge(), 6, connArray);
      } else if (shapeIdx == 7) {
        auto connArray = MakeConnectivity(numCoords, 5, randomNumbers);
        ds = vtkm::cont::DataSetBuilderExplicit::Create(
            coords, vtkm::CellShapeTagPyramid(), 5, connArray);
      }

      AddFields(ds, randomNumbers);
      dataSets.push_back(ds);
    }
    ret.push_back(DataSetsByRank(dataSets, rank, numRanks));
  }
  return ret;
}

std::vector<vtkm::cont::PartitionedDataSet>
MakeExplicitData(int totalNumBlocks, int rank, int numRanks,
                 RandomNumbers &randomNumbers) {
  std::vector<vtkm::cont::PartitionedDataSet> ret;

  std::vector<vtkm::cont::DataSet> dataSets;
  for (int i = 0; i < totalNumBlocks; i++) {
    // This is directly from the VTK-m user guide, example 7.4, but randomizes
    // the point coordinates. Array of point coordinates.
    std::vector<vtkm::Vec3f_32> pointCoordinates(8);
    for (size_t i = 0; i < 8; ++i) {
      pointCoordinates[i] = vtkm::Vec3f_32(randomNumbers.RandomFloat(0, 1),
                                           randomNumbers.RandomFloat(0, 1),
                                           randomNumbers.RandomFloat(0, 1));
    }

    // Array of shapes.
    std::vector<vtkm::UInt8> shapes;
    shapes.push_back(vtkm::CELL_SHAPE_TRIANGLE);
    shapes.push_back(vtkm::CELL_SHAPE_QUAD);
    shapes.push_back(vtkm::CELL_SHAPE_TRIANGLE);
    shapes.push_back(vtkm::CELL_SHAPE_POLYGON);
    shapes.push_back(vtkm::CELL_SHAPE_TRIANGLE);

    // Shuffling shapes leads to nonsense geometry, but it doesn't matter for
    // this application:
    std::mt19937 g1(rank);
    std::shuffle(shapes.begin(), shapes.end(), g1);

    // Array of number of indices per cell.
    std::vector<vtkm::IdComponent> numIndices;
    numIndices.push_back(3);
    numIndices.push_back(4);
    numIndices.push_back(3);
    numIndices.push_back(5);
    numIndices.push_back(3);

    // Do the same shuffle for the indices so it's less absurd:
    std::mt19937 g2(rank);
    std::shuffle(numIndices.begin(), numIndices.end(), g2);

    // Connectivity array.
    std::vector<vtkm::Id> connectivity;
    connectivity.push_back(0); // Cell 0
    connectivity.push_back(2);
    connectivity.push_back(1);
    connectivity.push_back(0); // Cell 1
    connectivity.push_back(4);
    connectivity.push_back(3);
    connectivity.push_back(2);
    connectivity.push_back(1); // Cell 2
    connectivity.push_back(2);
    connectivity.push_back(5);
    connectivity.push_back(2); // Cell 3
    connectivity.push_back(3);
    connectivity.push_back(7);
    connectivity.push_back(6);
    connectivity.push_back(5);
    connectivity.push_back(3); // Cell 4
    connectivity.push_back(4);
    connectivity.push_back(7);

    std::shuffle(connectivity.begin(), connectivity.end(), g2);

    // Copy these arrays into a DataSet.
    vtkm::cont::DataSetBuilderExplicit dataSetBuilder;

    vtkm::cont::DataSet ds = dataSetBuilder.Create(pointCoordinates, shapes,
                                                   numIndices, connectivity);

    AddFields(ds, randomNumbers);
    dataSets.push_back(ds);
  }
  ret.push_back(DataSetsByRank(dataSets, rank, numRanks));
  return ret;
}

vtkm::cont::PartitionedDataSet ReadData(int numBlocks, int rank, int numRanks,
                                        const std::string &fname) {
  int nPer = numBlocks / numRanks;
  int b0 = rank * nPer, b1 = (rank + 1) * nPer;
  if (rank == numRanks - 1) {
    b1 = numBlocks;
  }

  fides::metadata::Vector<std::size_t> blockSelection;
  for (int bid = b0; bid < b1; bid++) {
    blockSelection.Data.push_back(static_cast<std::size_t>(bid));
  }

  fides::io::DataSetReader reader(fname, "fides/schema");
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = fname;
  auto metaData = reader.ReadMetaData(paths);
  metaData.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  auto output = reader.ReadDataSet(paths, metaData);

  return output;
}

int ValidateScalarArray(
    const vtkm::cont::ArrayHandle<vtkm::FloatDefault> &arr1,
    const vtkm::cont::ArrayHandle<vtkm::FloatDefault> &arr2) {
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> basicArr1(arr1);
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> basicArr2(arr2);

  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues()) {
    std::cerr << "Wrong number of values in array" << std::endl;
    return 1;
  }

  const vtkm::FloatDefault *buff1 = basicArr1.GetReadPointer();
  const vtkm::FloatDefault *buff2 = basicArr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id i = 0; i < numVals; i++) {
    if (vtkm::Abs(buff1[i] - buff2[i]) > eps) {
      std::cerr << "Wrong array value at index " << i << ": " << buff1[i] << " "
                << buff2[i] << std::endl;
      return 1;
    }
  }

  return 0;
}

int ValidateVectorArray(const vtkm::cont::ArrayHandle<vtkm::Vec3f> &arr1,
                        const vtkm::cont::ArrayHandle<vtkm::Vec3f> &arr2) {
  vtkm::cont::ArrayHandleBasic<vtkm::Vec3f> basicArr1(arr1);
  vtkm::cont::ArrayHandleBasic<vtkm::Vec3f> basicArr2(arr2);

  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues()) {
    std::cerr << __FILE__ << ":" << __LINE__
              << " Wrong number of values in array" << std::endl;
    return 1;
  }

  const vtkm::Vec3f *buff1 = basicArr1.GetReadPointer();
  const vtkm::Vec3f *buff2 = basicArr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id i = 0; i < numVals; i++) {
    if (vtkm::Magnitude(buff1[i] - buff2[i]) > eps) {
      std::cerr << __FILE__ << ":" << __LINE__ << " Wrong array value at index "
                << i << ": " << buff1[i] << " " << buff2[i] << std::endl;
      return 1;
    }
  }

  return 0;
}

int ValidateScalar(const vtkm::cont::Field &field1,
                   const vtkm::cont::Field &field2) {
  auto arr1 =
      field1.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
  auto arr2 =
      field2.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues()) {
    std::cerr << __FILE__ << ":" << __LINE__
              << "Wrong number of values in field " << field1.GetName()
              << std::endl;
    return 1;
  }
  const vtkm::FloatDefault *buff1 = arr1.GetReadPointer();
  const vtkm::FloatDefault *buff2 = arr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id k = 0; k < numVals; k++) {
    if (vtkm::Abs(buff1[k] - buff2[k]) > eps) {
      std::cerr << __FILE__ << ":" << __LINE__
                << " Wrong field value: " << field1.GetName() << " at " << k
                << ": " << buff1[k] << " " << buff2[k] << std::endl;
      return 1;
    }
  }
  return 0;
}

int ValidateVector(const vtkm::cont::Field &field1,
                   const vtkm::cont::Field &field2) {
  auto arr1 =
      field1.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();
  auto arr2 =
      field2.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();

  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues()) {
    std::cerr << __FILE__ << ":" << __LINE__
              << "Wrong number of values in field " << field1.GetName()
              << std::endl;
    return 1;
  }
  const vtkm::Vec3f *buff1 = arr1.GetReadPointer();
  const vtkm::Vec3f *buff2 = arr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id k = 0; k < numVals; k++) {
    if (vtkm::Magnitude(buff1[k] - buff2[k]) > eps) {
      std::cerr << __FILE__ << ":" << __LINE__
                << " Wrong field value: " << field1.GetName() << " at " << k
                << ": " << buff1[k] << " " << buff2[k] << std::endl;
      return 1;
    }
  }
  return 0;
}

int ValidateFields(const vtkm::cont::DataSet &ds1,
                   const vtkm::cont::DataSet &ds2) {
  vtkm::IdComponent numFields = ds1.GetNumberOfFields();
  if (numFields != ds2.GetNumberOfFields()) {
    std::cerr << "Wrong number of fields in data set" << std::endl;
    return 1;
  }

  for (vtkm::IdComponent j = 0; j < numFields; j++) {
    auto field1 = ds1.GetField(j);
    auto field2 = ds2.GetField(j);

    if (field1.GetName() != field2.GetName()) {
      std::cerr << "Field names do not match for data set: " << field1.GetName()
                << " " << field2.GetName() << std::endl;
      return 1;
    }
    if (field1.GetAssociation() != field2.GetAssociation()) {
      std::cerr << "Field assocation do not match for data set: "
                << field1.GetName() << " " << field2.GetName() << std::endl;
      return 1;
    }

    if (field1.GetData()
            .IsType<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>() &&
        field2.GetData()
            .IsType<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>()) {
      if (ValidateScalar(field1, field2) != 0) {
        return 1;
      }
    } else if (field1.GetData()
                   .IsType<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>() &&
               field2.GetData()
                   .IsType<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>()) {
      if (ValidateVector(field1, field2) != 0) {
        return 1;
      }
    } else {
      std::cerr << "Field data type do not match: " << field1.GetName() << " "
                << field2.GetName() << std::endl;
      return 1;
    }
  }

  return 0;
}

int ValidateUniformDataSet(const vtkm::cont::DataSet &ds1,
                           const vtkm::cont::DataSet &ds2) {
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;
  using UniformCellType = vtkm::cont::CellSetStructured<3>;

  if (!ds2.GetCoordinateSystem().GetData().IsType<UniformCoordType>()) {
    std::cerr << "Wrong dataset type." << std::endl;
    return 1;
  }

  auto ucoords1 = ds1.GetCoordinateSystem().GetData().Cast<UniformCoordType>();
  auto origin1 = ucoords1.ReadPortal().GetOrigin();
  auto spacing1 = ucoords1.ReadPortal().GetSpacing();
  auto cellSet1 = ds1.GetCellSet().Cast<UniformCellType>();
  auto dim1 = cellSet1.GetPointDimensions();

  auto ucoords2 = ds2.GetCoordinateSystem().GetData().Cast<UniformCoordType>();
  auto origin2 = ucoords2.ReadPortal().GetOrigin();
  auto spacing2 = ucoords2.ReadPortal().GetSpacing();
  auto cellSet2 = ds2.GetCellSet().Cast<UniformCellType>();
  auto dim2 = cellSet2.GetPointDimensions();

  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();
  if (dim1 != dim2) {
    std::cerr << "Uniform dataset dimensions do not match: " << dim1 << " "
              << dim2 << std::endl;
    return 1;
  }
  if (vtkm::MagnitudeSquared(origin1 - origin2) > eps) {
    std::cerr << "Uniform dataset origins do not match: " << origin1 << " "
              << origin2 << std::endl;
    return 1;
  }
  if (vtkm::MagnitudeSquared(spacing1 - spacing2) > eps) {
    std::cerr << "Uniform dataset spacings do not match: " << spacing1 << " "
              << spacing2 << std::endl;
    return 1;
  }

  return 0;
}

int ValidateRectilinearDataSet(const vtkm::cont::DataSet &ds1,
                               const vtkm::cont::DataSet &ds2) {
  using RectilinearCoordType = vtkm::cont::ArrayHandleCartesianProduct<
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>,
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>,
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>>;
  using StructuredCellType = vtkm::cont::CellSetStructured<3>;

  if (!ds2.GetCoordinateSystem().GetData().IsType<RectilinearCoordType>()) {
    std::cerr << "Wrong dataset type." << std::endl;
    return 1;
  }

  const auto &coords1 =
      ds1.GetCoordinateSystem().GetData().Cast<RectilinearCoordType>();
  const auto &storage1 = coords1.GetStorage();
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords1x(
      storage1.GetFirstArray());
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords1y(
      storage1.GetSecondArray());
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords1z(
      storage1.GetThirdArray());
  auto cellSet1 = ds1.GetCellSet().Cast<StructuredCellType>();
  auto dim1 = cellSet1.GetPointDimensions();

  const auto &coords2 =
      ds2.GetCoordinateSystem().GetData().Cast<RectilinearCoordType>();
  const auto &storage2 = coords2.GetStorage();
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords2x(
      storage2.GetFirstArray());
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords2y(
      storage2.GetSecondArray());
  vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault> coords2z(
      storage2.GetThirdArray());
  auto cellSet2 = ds2.GetCellSet().Cast<StructuredCellType>();
  auto dim2 = cellSet2.GetPointDimensions();

  if (dim1 != dim2) {
    std::cerr << "Rectilinear cellset dimensions do not match: " << dim1 << " "
              << dim2 << std::endl;
    return 1;
  }

  if (ValidateScalarArray(coords1x, coords2x) != 0 ||
      ValidateScalarArray(coords1y, coords2y) != 0 ||
      ValidateScalarArray(coords1z, coords2z) != 0) {
    std::cerr << __FILE__ << ":" << __LINE__
              << " Rectilinear coordinates are wrong" << std::endl;
    return 1;
  }

  return 0;
}

int ValidateUnstructuredSingleTypeDataSet(const vtkm::cont::DataSet &ds1,
                                          const vtkm::cont::DataSet &ds2) {
  using UnstructuredSingleType = vtkm::cont::CellSetSingleType<>;
  using UnstructuredCoordsType = vtkm::cont::ArrayHandle<vtkm::Vec3f>;

  if (!ds1.GetCoordinateSystem().GetData().IsType<UnstructuredCoordsType>() ||
      !ds2.GetCoordinateSystem().GetData().IsType<UnstructuredCoordsType>() ||
      !ds1.GetCellSet().IsType<UnstructuredSingleType>() ||
      !ds2.GetCellSet().IsType<UnstructuredSingleType>()) {
    std::cerr << "Wrong dataset type." << std::endl;
    return 1;
  }

  const auto &coords1 =
      ds1.GetCoordinateSystem().GetData().Cast<UnstructuredCoordsType>();
  const auto &coords2 =
      ds2.GetCoordinateSystem().GetData().Cast<UnstructuredCoordsType>();

  if (ValidateVectorArray(coords1, coords2) != 0) {
    std::cerr << "Unstructured coordinates do not match" << std::endl;
    return 1;
  }

  const auto &cellSet1 = ds1.GetCellSet().Cast<UnstructuredSingleType>();
  const auto &cellSet2 = ds2.GetCellSet().Cast<UnstructuredSingleType>();
  vtkm::Id numCells1 = cellSet1.GetNumberOfCells();
  vtkm::Id numCells2 = cellSet2.GetNumberOfCells();
  if (numCells1 != cellSet2.GetNumberOfCells()) {
    std::cerr << "UnstructuredSingleType has wrong number of cells"
              << std::endl;
    return 1;
  }

  if (cellSet1.GetCellShapeAsId() != cellSet2.GetCellShapeAsId()) {
    std::cerr << "UnstructuredSingleType cell types do not match" << std::endl;
    return 1;
  }

  for (vtkm::Id i = 0; i < numCells1; i++) {
    vtkm::cont::ArrayHandle<vtkm::Id> ids1, ids2;

    vtkm::Id nids1 = cellSet1.GetNumberOfPointsInCell(i);
    if (nids1 != cellSet2.GetNumberOfPointsInCell(i)) {
      std::cerr << "Wrong number of points in cell at cell index " << i
                << std::endl;
      return 1;
    }

    cellSet1.GetIndices(i, ids1);
    cellSet2.GetIndices(i, ids2);

    auto ids1ReadPortal = ids1.ReadPortal();
    auto ids2ReadPortal = ids2.ReadPortal();
    for (vtkm::Id j = 0; j < nids1; j++) {
      if (ids1ReadPortal.Get(j) != ids2ReadPortal.Get(j)) {
        std::cerr << "Wrong connectivity index at cell index " << i
                  << ", pointIndex " << j << std::endl;
        return 1;
      }
    }
  }

  return 0;
}

int ValidateExplicitDataSet(const vtkm::cont::DataSet &ds1,
                            const vtkm::cont::DataSet &ds2) {
  using Explicit = vtkm::cont::CellSetExplicit<>;
  using UnstructuredCoordsType = vtkm::cont::ArrayHandle<vtkm::Vec3f>;

  const auto &coords1 =
      ds1.GetCoordinateSystem().GetData().Cast<UnstructuredCoordsType>();
  const auto &coords2 =
      ds2.GetCoordinateSystem().GetData().Cast<UnstructuredCoordsType>();

  int retVal = 0;
  if (ValidateVectorArray(coords1, coords2) != 0) {
    std::cerr << __FILE__ << ":" << __LINE__
              << " Unstructured coordinates do not match\n";
    retVal = 1;
  }

  const vtkm::cont::CellSetExplicit<> &cellSet1 =
      ds1.GetCellSet().Cast<Explicit>();
  const auto &cellSet2 = ds2.GetCellSet().Cast<Explicit>();
  vtkm::Id numCells1 = cellSet1.GetNumberOfCells();
  vtkm::Id numCells2 = cellSet2.GetNumberOfCells();

  if (numCells1 != numCells2) {
    std::cerr << __FILE__ << ":" << __LINE__
              << " The recovered number of cells is " << numCells2
              << " but the expected number of cells is " << numCells1 << "\n";
    retVal = 1;
  }

  for (vtkm::Id i = 0; i < numCells1; ++i) {
    vtkm::Id nids1 = cellSet1.GetNumberOfPointsInCell(i);
    if (nids1 != cellSet2.GetNumberOfPointsInCell(i)) {
      std::cerr << __FILE__ << ":" << __LINE__
                << " Wrong number of points in cell at cell index " << i
                << "\n";
      retVal = 1;
    }

    auto shape1 = cellSet1.GetCellShape(i);
    auto shape2 = cellSet2.GetCellShape(i);
    if (shape1 != shape2) {
      std::cerr << __FILE__ << ":" << __LINE__ << " Wrong shape at index " << i
                << "\n";
      retVal = 1;
    }
  }

  auto conn1 = cellSet1.GetConnectivityArray(vtkm::TopologyElementTagCell(),
                                             vtkm::TopologyElementTagPoint());
  ;
  auto conn2 = cellSet2.GetConnectivityArray(vtkm::TopologyElementTagCell(),
                                             vtkm::TopologyElementTagPoint());
  ;
  auto rp1 = conn1.ReadPortal();
  auto rp2 = conn2.ReadPortal();
  if (rp1.GetNumberOfValues() != rp2.GetNumberOfValues()) {
    std::cerr
        << __FILE__ << ":" << __LINE__
        << " Wrong number of values in the recovered connectivity array.\n";
    retVal = 1;
  }
  for (vtkm::Id i = 0; i < rp1.GetNumberOfValues(); ++i) {
    if (rp1.Get(i) != rp2.Get(i)) {
      std::cerr << __FILE__ << ":" << __LINE__
                << " Connectivity wrong at index " << i << "\n";
      retVal = 1;
    }
  }
  return retVal;
}

int ValidateDataSets(const vtkm::cont::PartitionedDataSet &pds1,
                     const vtkm::cont::PartitionedDataSet &pds2) {
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;
  using RectilinearCoordType = vtkm::cont::ArrayHandleCartesianProduct<
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>,
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>,
      vtkm::cont::ArrayHandle<vtkm::FloatDefault>>;
  using UnstructuredSingleType = vtkm::cont::CellSetSingleType<>;
  using Explicit = vtkm::cont::CellSetExplicit<>;

  if (pds1.GetNumberOfPartitions() != pds2.GetNumberOfPartitions()) {
    std::cerr << __FILE__ << ":" << __LINE__
              << " Number of datasets does not match: "
              << pds2.GetNumberOfPartitions() << " should be "
              << pds1.GetNumberOfPartitions() << std::endl;
    return 1;
  }

  // Validate the field data for each data set.
  vtkm::Id numDataSets = pds1.GetNumberOfPartitions();
  for (vtkm::Id i = 0; i < numDataSets; i++) {
    const auto &ds1 = pds1.GetPartition(i);
    const auto &ds2 = pds2.GetPartition(i);

    if (ValidateFields(ds1, ds2) != 0) {
      std::cerr << __FILE__ << ":" << __LINE__ << " Fields are invalid.\n";
      return 1;
    }

    if (ds1.GetCoordinateSystem().GetData().IsType<UniformCoordType>()) {
      if (ValidateUniformDataSet(ds1, ds2) != 0) {
        std::cerr << __FILE__ << ":" << __LINE__
                  << " Uniform dataset is invalid.\n";
        return 1;
      }
    } else if (ds1.GetCoordinateSystem()
                   .GetData()
                   .IsType<RectilinearCoordType>()) {
      if (ValidateRectilinearDataSet(ds1, ds2) != 0) {
        std::cerr << __FILE__ << ":" << __LINE__
                  << " Rectilinear dataset is invalid.\n";
        return 1;
      }
    } else if (ds1.GetCellSet().IsType<UnstructuredSingleType>()) {
      if (ValidateUnstructuredSingleTypeDataSet(ds1, ds2)) {
        std::cerr << __FILE__ << ":" << __LINE__
                  << " Unstructured dataset is invalid.\n";
        return 1;
      }
    } else if (ds1.GetCellSet().IsType<Explicit>()) {
      if (ValidateExplicitDataSet(ds1, ds2)) {
        std::cerr << __FILE__ << ":" << __LINE__
                  << " Explicit dataset is invalid.\n";
        return 1;
      }
    } else {
      std::string err = std::string(__FILE__) + ":" + std::to_string(__LINE__) +
                        " Unrecognized CellSet type.\n";
      throw std::domain_error(err);
    }
  }

  return 0;
}

int RunTests(const std::vector<int> &blocksPerRank,
             const std::string &dataSetType, int rank, int numRanks,
             RandomNumbers &randomNumbers) {
  int retVal = 0;
  for (auto &num : blocksPerRank) {
    //    std::cout<<"********************************************************"<<std::endl;
    //    std::cout<<"BlocksPerRank= "<<num<<std::endl;
    //    std::cout<<"********************************************************"<<std::endl;

    int totalNumBlocks = num * numRanks;
    std::vector<vtkm::cont::PartitionedDataSet> vecPDS1;
    if (dataSetType == "uniform") {
      vecPDS1 = MakeUniformData(totalNumBlocks, rank, numRanks, randomNumbers);
    } else if (dataSetType == "rectilinear") {
      vecPDS1 =
          MakeRectilinearData(totalNumBlocks, rank, numRanks, randomNumbers);
    } else if (dataSetType == "unstructured_single") {
      vecPDS1 = MakeUnstructuredSingleData(totalNumBlocks, rank, numRanks,
                                           randomNumbers);
    } else if (dataSetType == "explicit") {
      vecPDS1 = MakeExplicitData(totalNumBlocks, rank, numRanks, randomNumbers);
    } else {
      throw std::domain_error("Unrecognized dataset type " + dataSetType);
    }

    for (const auto &pds1 : vecPDS1) {
      fides::io::DataSetWriter writer("test.bp");
      writer.Write(pds1, "BPFile");
      auto pds2 = ReadData(totalNumBlocks, rank, numRanks, "test.bp");
      retVal = ValidateDataSets(pds1, pds2);
      if (retVal != 0) {
        return retVal;
      }
    }
  }

  return retVal;
}

int main(int argc, char **argv) {
  int rank = 0, numRanks = 1;
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &numRanks);
#endif

  RandomNumbers randomNumbers;
  std::vector<std::string> dataSetTypes = {"uniform", "rectilinear",
                                           "unstructured_single", "explicit"};

  int retVal = 0;
  for (auto &dsType : dataSetTypes) {
    // Currently: Constant number of blocks per rank.
    // TODO: Test that one rank has two datasets, and another has none.
    // TODO: Make sure it works with multiple blocks/rank:
    std::vector<int> blocksPerRank = {1, 2, 3, 4, 5};
    int status = RunTests(blocksPerRank, dsType, rank, numRanks, randomNumbers);
    if (status) {
      retVal = 1;
      // If the test fails here, you can't continue in MPI mode for some reason:
#ifdef FIDES_USE_MPI
      return MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    }
    // Varying number of blocks per rank.
    for (auto &n : blocksPerRank) {
      n = randomNumbers.RandomVal<int>(1, 10);
    }

    status = RunTests(blocksPerRank, dsType, rank, numRanks, randomNumbers);
    if (status) {
      retVal = status;
    }
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
