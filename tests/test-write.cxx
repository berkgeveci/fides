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
#include <vtkm/cont/CellSetStructured.h>
#include <vtkm/cont/ArrayHandleCartesianProduct.h>
#include <vtkm/cont/ArrayHandleUniformPointCoordinates.h>
#include <vtkm/cont/ArrayPortalToIterators.h>
#include <vtkm/cont/DataSetBuilderUniform.h>

#include <string>
#include <vector>
#include <random>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

vtkm::cont::ArrayHandle<vtkm::FloatDefault>
MakeField(const vtkm::cont::DataSet& dataSet, bool pointCentered, std::default_random_engine& gen,
          std::uniform_real_distribution<vtkm::FloatDefault>& dist)
{
  std::size_t numValues;

  if (pointCentered)
  {
    numValues = static_cast<size_t>(dataSet.GetNumberOfPoints());
  }
  else
  {
    numValues = static_cast<size_t>(dataSet.GetCellSet().GetNumberOfCells());
  }

  std::vector<vtkm::FloatDefault> arr;

  arr.resize(numValues);
  for (auto & v : arr)
  {
    v = dist(gen);
  }

  return vtkm::cont::make_ArrayHandle(arr, vtkm::CopyFlag::On);
}

vtkm::cont::ArrayHandle<vtkm::Vec3f>
MakeVecField(const vtkm::cont::DataSet& dataSet, bool pointCentered, std::default_random_engine& gen,
          std::uniform_real_distribution<vtkm::FloatDefault>& dist)
{
  std::size_t numValues;

  if (pointCentered)
  {
    numValues = static_cast<size_t>(dataSet.GetNumberOfPoints());
  }
  else
  {
    numValues = static_cast<size_t>(dataSet.GetCellSet().GetNumberOfCells());
  }

  std::vector<vtkm::Vec3f> arr;

  arr.resize(numValues);
  for (auto & v : arr)
  {
    v[0] = dist(gen);
    v[1] = dist(gen);
    v[2] = dist(gen);
  }

  return vtkm::cont::make_ArrayHandle(arr, vtkm::CopyFlag::On);
}

vtkm::cont::PartitionedDataSet
MakeUniformData(int totalNumBlocks, int rank, int numRanks)
{
  vtkm::cont::DataSetBuilderUniform dsb;
  vtkm::cont::PartitionedDataSet pds;

  std::vector<vtkm::cont::DataSet> dataSets;
  std::default_random_engine gen(0);

  vtkm::FloatDefault v0(-100), v1(100);
  std::uniform_real_distribution<vtkm::FloatDefault> floatDist(v0, v1);

  vtkm::FloatDefault v2(0.1), v3(10);
  std::uniform_real_distribution<vtkm::FloatDefault> posFloatDist(v2, v3);
  std::uniform_int_distribution<int> dimDist(2, 10);

  for (int i = 0; i < totalNumBlocks; i++)
  {
    vtkm::Vec3f spacing, origin;
    vtkm::Id3 dim;

    for (int j = 0; j < 3; j++)
    {
      spacing[j] = posFloatDist(gen);
      origin[j] = posFloatDist(gen);
      dim[j] = dimDist(gen);
    }

    auto ds = vtkm::cont::DataSetBuilderUniform::Create(dim, origin, spacing);

    //Add scalar fields.
    ds.AddPointField("varPoint", MakeField(ds, true, gen, floatDist));
    ds.AddCellField("varCell", MakeField(ds, false, gen, floatDist));

    //Add vector fields.
    ds.AddPointField("vecPoint", MakeVecField(ds, true, gen, floatDist));
    ds.AddCellField("vecCell", MakeVecField(ds, false, gen, floatDist));

    dataSets.push_back(ds);
  }

  int numDataSets = static_cast<int>(dataSets.size());
  int nPer = numDataSets / numRanks;

  int i0 = rank * nPer, i1 = (rank+1)*nPer;
  if (rank == numRanks-1)
  {
    i1 = static_cast<int>(dataSets.size());
  }

  for (int i = i0; i < i1; i++)
  {
    pds.AppendPartition(dataSets[static_cast<size_t>(i)]);
  }

  return pds;
}

vtkm::cont::PartitionedDataSet
ReadData(int numBlocks, int rank, int numRanks, const std::string& fname)
{
  int nPer = numBlocks / numRanks;
  int b0 = rank * nPer, b1 = (rank+1)*nPer;
  if (rank == numRanks-1)
  {
    b1 = numBlocks;
  }

  fides::metadata::Vector<std::size_t> blockSelection;
  for (int bid = b0; bid < b1; bid++)
  {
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

int
ValidateScalar(const vtkm::cont::Field& field1,
               const vtkm::cont::Field& field2)
{
  auto arr1 = field1.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
  auto arr2 = field2.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues())
  {
    std::cerr<<"Wrong number of values in field "<<field1.GetName()<<std::endl;
    return 1;
  }
  const vtkm::FloatDefault *buff1 = arr1.GetReadPointer();
  const vtkm::FloatDefault *buff2 = arr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id k = 0; k < numVals; k++)
  {
    if (vtkm::Abs(buff1[k]-buff2[k]) > eps)
    {
      std::cerr<<"Wrong field value: "<<field1.GetName()<<" at "<<k<<": "<<buff1[k]<<" "<<buff2[k]<<std::endl;
      return 1;
    }
  }
  return 0;
}

int
ValidateVector(const vtkm::cont::Field& field1,
               const vtkm::cont::Field& field2)
{
  auto arr1 = field1.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();
  auto arr2 = field2.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();

  vtkm::Id numVals = arr1.GetNumberOfValues();
  if (numVals != arr2.GetNumberOfValues())
  {
    std::cerr<<"Wrong number of values in field "<<field1.GetName()<<std::endl;
    return 1;
  }
  const vtkm::Vec3f *buff1 = arr1.GetReadPointer();
  const vtkm::Vec3f *buff2 = arr2.GetReadPointer();
  const auto eps = std::numeric_limits<vtkm::FloatDefault>::epsilon();

  for (vtkm::Id k = 0; k < numVals; k++)
  {
    if (vtkm::Magnitude(buff1[k]-buff2[k]) > eps)
    {
      std::cerr<<"Wrong field value: "<<field1.GetName()<<" at "<<k<<": "<<buff1[k]<<" "<<buff2[k]<<std::endl;
      return 1;
    }
  }
  return 0;
}

int
ValidateFields(const vtkm::cont::DataSet& ds1, const vtkm::cont::DataSet& ds2)
{
  vtkm::IdComponent numFields = ds1.GetNumberOfFields();
  if (numFields != ds2.GetNumberOfFields())
  {
    std::cerr<<"Wrong number of fields in data set"<<std::endl;
    return 1;
  }

  for (vtkm::IdComponent j = 0; j < numFields; j++)
  {
    auto field1 = ds1.GetField(j);
    auto field2 = ds2.GetField(j);

    if (field1.GetName() != field2.GetName())
    {
      std::cerr<<"Field names do not match for data set: "<<field1.GetName()<<" "<<field2.GetName()<<std::endl;
      return 1;
    }
    if (field1.GetAssociation() != field2.GetAssociation())
    {
      std::cerr<<"Field assocation do not match for data set: "<<field1.GetName()<<" "<<field2.GetName()<<std::endl;
      return 1;
    }

    if (field1.GetData().IsType<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>() &&
        field2.GetData().IsType<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>())
    {
      if (ValidateScalar(field1, field2) != 0)
      {
        return 1;
      }
    }
    else if (field1.GetData().IsType<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>() &&
             field2.GetData().IsType<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>())
    {
      if (ValidateVector(field1, field2) != 0)
      {
        return 1;
      }
    }
    else
    {
      field1.PrintSummary(std::cout);
      field2.PrintSummary(std::cout);
      std::cerr<<"Field data type do not match: "<<field1.GetName()<<" "<<field2.GetName()<<std::endl;
      return 1;
    }
  }

  return 0;
}

int
ValidateUniformDataSet(const vtkm::cont::DataSet& ds1, const vtkm::cont::DataSet& ds2)
{
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;
  using UniformCellType = vtkm::cont::CellSetStructured<3>;

  if (! ds2.GetCoordinateSystem().GetData().IsType<UniformCoordType>())
  {
    std::cerr<<"Wrong dataset type."<<std::endl;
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
  if (dim1 != dim2)
  {
    std::cerr<<"Uniform dataset dimensions do not match: "<<dim1<<" "<<dim2<<std::endl;
    return 1;
  }
  if (vtkm::MagnitudeSquared(origin1-origin2) > eps)
  {
    std::cerr<<"Uniform dataset origins do not match: "<<origin1<<" "<<origin2<<std::endl;
    return 1;
  }
  if (vtkm::MagnitudeSquared(spacing1-spacing2) > eps)
  {
    std::cerr<<"Uniform dataset spacings do not match: "<<spacing1<<" "<<spacing2<<std::endl;
    return 1;
  }

  return 0;
}

int
ValidateDataSets(const vtkm::cont::PartitionedDataSet& pds1, const vtkm::cont::PartitionedDataSet& pds2)
{
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;

  if (pds1.GetNumberOfPartitions() != pds2.GetNumberOfPartitions())
  {
    std::cerr<<"Number of datasets does not match: "<<pds2.GetNumberOfPartitions()<<" should be "<<pds1.GetNumberOfPartitions()<<std::endl;
    return 1;
  }

  //Validate the field data for each data set.
  vtkm::Id numDataSets = pds1.GetNumberOfPartitions();
  for (vtkm::Id i = 0; i < numDataSets; i++)
  {
    const auto &ds1 = pds1.GetPartition(i);
    const auto &ds2 = pds2.GetPartition(i);

    if (ValidateFields(ds1, ds2) != 0)
    {
      return 1;
    }

    if (ds1.GetCoordinateSystem().GetData().IsType<UniformCoordType>())
    {
      if (ValidateUniformDataSet(ds1, ds2) != 0)
      {
        return 1;
      }
    }
  }

  return 0;
}

int RunTests(const std::vector<int> &blocksPerRank, const std::string& dataSetType, int rank, int numRanks)
{
  int retVal = 0;
  for (auto &num : blocksPerRank)
  {
    int totalNumBlocks = num * numRanks;
    vtkm::cont::PartitionedDataSet pds1;
    if (dataSetType == "uniform")
    {
      pds1 = MakeUniformData(totalNumBlocks, rank, numRanks);
    }

    fides::io::DataSetWriter writer("test.bp");
    writer.Write(pds1, "BPFile");
    auto pds2 = ReadData(totalNumBlocks, rank, numRanks, "test.bp");
    retVal = ValidateDataSets(pds1, pds2);

    if (retVal != 0)
    {
      return retVal;
    }
  }

  return retVal;
}

int main(int argc, char** argv)
{
  int rank = 0, numRanks = 1;
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &numRanks);
#endif

  int retVal = 0;
  std::vector<std::string> dataSetTypes = {"uniform"};

  for (auto &dsType : dataSetTypes)
  {
    //Constant number of blocks per rank.
    std::vector<int> blocksPerRank = {1,2,3,4,5};
    retVal = RunTests(blocksPerRank, dsType, rank, numRanks);
    if (retVal != 0)
    {
      return retVal;
    }

    //Varying number of blocks per rank.
    std::default_random_engine gen(0);
    std::uniform_int_distribution<int> numDist(1, 10);
    for (auto& n : blocksPerRank)
    {
      n = numDist(gen);
    }

    retVal = RunTests(blocksPerRank, dsType, rank, numRanks);
    if (retVal != 0)
    {
      return retVal;
    }
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
