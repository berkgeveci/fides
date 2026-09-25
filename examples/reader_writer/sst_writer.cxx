//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Fides headers MUST be included before <mpi.h> to prevent legacy MPI C++
// binding linker errors (e.g., undefined reference to MPI::Comm).
#include <fides/DataSetReader.h>
#include <fides/viskores/Adapter.h>

#include <viskores/VectorAnalysis.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/ArrayPortalToIterators.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/DataSetBuilderExplicit.h>
#include <viskores/cont/DataSetBuilderRectilinear.h>
#include <viskores/cont/DataSetBuilderUniform.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <numeric>
#include <random>
#include <string>
#include <vector>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

class RandomNumbers
{
public:
  RandomNumbers()
    : Gen(0)
    , Dist(0, 1)
  {
  }

  viskores::FloatDefault RandomFloat(viskores::FloatDefault v0, viskores::FloatDefault v1)
  {
    auto r = this->Dist(this->Gen);
    return v0 + (v1 - v0) * r;
  }

  template <typename T>
  T RandomVal(T v0, T v1)
  {
    viskores::FloatDefault t = this->Dist(this->Gen);
    viskores::FloatDefault dV = static_cast<viskores::FloatDefault>(v1 - v0);

    return v0 + static_cast<T>(t * dV);
  }

  template <typename T>
  std::vector<T> RandomVec(T v0, T v1, std::size_t n)
  {
    std::vector<T> vec(n);
    do
    {
      for (auto& val : vec)
      {
        val = this->RandomVal(v0, v1);
      }
    } while (std::accumulate(vec.begin(), vec.end(), 0) == 0);
    //We don't want a vector full of 0, so if we get that, try again.

    return vec;
  }

private:
  std::default_random_engine Gen;
  std::uniform_real_distribution<viskores::FloatDefault> Dist;
};

viskores::cont::ArrayHandle<viskores::FloatDefault> MakeArray(std::size_t numValues,
                                                              RandomNumbers& randomNumbers)
{
  std::vector<viskores::FloatDefault> arr;

  arr.resize(numValues);
  for (auto& v : arr)
  {
    v = randomNumbers.RandomFloat(-100, 100);
  }

  return viskores::cont::make_ArrayHandle(arr, viskores::CopyFlag::On);
}

std::vector<viskores::Vec3f> MakeVecVector(std::size_t numValues,
                                           viskores::FloatDefault minVal,
                                           viskores::FloatDefault maxVal,
                                           RandomNumbers& randomNumbers)
{
  std::vector<viskores::Vec3f> arr;
  arr.resize(numValues);
  for (auto& v : arr)
  {
    v[0] = randomNumbers.RandomFloat(minVal, maxVal);
    v[1] = randomNumbers.RandomFloat(minVal, maxVal);
    v[2] = randomNumbers.RandomFloat(minVal, maxVal);
  }
  return arr;
}

viskores::cont::ArrayHandle<viskores::Vec3f> MakeVecArray(std::size_t numValues,
                                                          RandomNumbers& randomNumbers)
{
  auto arr = MakeVecVector(numValues, -100, 100, randomNumbers);
  return viskores::cont::make_ArrayHandle(arr, viskores::CopyFlag::On);
}

viskores::cont::PartitionedDataSet DataSetsByRank(
  const std::vector<viskores::cont::DataSet>& dataSets,
  int rank,
  const std::vector<int>& blocksPerRank)
{
  int offset = 0;
  for (std::size_t i = 0; i < static_cast<size_t>(rank); i++)
  {
    offset += blocksPerRank[i];
  }

  viskores::cont::PartitionedDataSet pds;
  for (int i = 0; i < blocksPerRank[rank]; i++)
  {
    pds.AppendPartition(dataSets[offset + i]);
  }
  return pds;
}

void AddFields(viskores::cont::DataSet& ds, RandomNumbers& randomNumbers)
{
  std::size_t numPoints = static_cast<std::size_t>(ds.GetNumberOfPoints());
  std::size_t numCells = static_cast<std::size_t>(ds.GetNumberOfCells());

  // Add scalar fields.
  ds.AddPointField("varPoint", MakeArray(numPoints, randomNumbers));
  ds.AddCellField("varCell", MakeArray(numCells, randomNumbers));

  // Add vector fields.
  ds.AddPointField("vecPoint", MakeVecArray(numPoints, randomNumbers));
  ds.AddCellField("vecCell", MakeVecArray(numCells, randomNumbers));
}

std::vector<viskores::cont::PartitionedDataSet> MakeUniformData(const std::vector<int>& numBlocks,
                                                                int rank,
                                                                RandomNumbers& randomNumbers)
{
  int totalNumBlocks = std::accumulate(numBlocks.begin(), numBlocks.end(), 0);

  std::vector<viskores::cont::DataSet> dataSets;
  for (int i = 0; i < totalNumBlocks; i++)
  {
    viskores::Vec3f spacing, origin;
    viskores::Id3 dim;

    for (int j = 0; j < 3; j++)
    {
      spacing[j] = randomNumbers.RandomFloat(0.1, 10.);
      origin[j] = randomNumbers.RandomFloat(-100, 100);
      dim[j] = randomNumbers.RandomVal<int>(2, 10);
    }

    auto ds = viskores::cont::DataSetBuilderUniform::Create(dim, origin, spacing);
    AddFields(ds, randomNumbers);
    dataSets.push_back(ds);
  }

  std::vector<viskores::cont::PartitionedDataSet> ret;
  ret.push_back(DataSetsByRank(dataSets, rank, numBlocks));
  return ret;
}

int main(int argc, char** argv)
{
  // If we launch the writer and reader together in MPMD mode with MPI
  // (we do this when running the SST tests), then we need to split
  // MPI_COMM_WORLD into two communicators, one for the writer and one for the reader.
  // If they're launched separately, we can just use MPI_COMM_WORLD.
  int globalRank = 0, totalRanks = 1;
  int writerRank = 0, writerRanks = 1;
  const unsigned int color = 1;

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &globalRank);
  MPI_Comm_size(MPI_COMM_WORLD, &totalRanks);

  MPI_Comm writerComm;
  MPI_Comm_split(MPI_COMM_WORLD, color, globalRank, &writerComm);

  MPI_Comm_rank(writerComm, &writerRank);
  MPI_Comm_size(writerComm, &writerRanks);
#endif

  int retVal = 0;
  RandomNumbers randomNumbers;

  std::string fname = "sst-test.bp";
#if FIDES_USE_MPI
  fides::io::ViskoresDataSetWriter writer(fname, writerComm, "SST");
#else
  fides::io::ViskoresDataSetWriter writer(fname, "SST");
#endif

  for (int step = 0; step < 4; step++)
  {
    auto pds = MakeUniformData({ 1 }, 0, randomNumbers);
    if (writerRank == 0)
    {
      std::cout << "Write step: " << step << std::endl;
    }
    writer.BeginStep();
    writer.Write(pds[0]);
    writer.EndStep();
  }

  writer.Close();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
