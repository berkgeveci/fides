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

#include <string>
#include <unordered_map>
#include <vector>

#include <viskores/cont/Algorithm.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/worklet/DispatcherMapTopology.h>
#include <viskores/worklet/ScatterPermutation.h>
#include <viskores/worklet/WorkletMapTopology.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

class CheckTopology : public viskores::worklet::WorkletVisitCellsWithPoints
{
public:
  using ControlSignature = void(CellSetIn cellset, FieldInCell trueConn, FieldOutCell outCells);
  using ExecutionSignature = void(PointIndices, _2, _3);
  using InputDomain = _1;
  using ScatterType = viskores::worklet::ScatterPermutation<>;

  template <typename ConnType>
  VISKORES_EXEC void operator()(const ConnType& inputConn,
                                const viskores::Id3& trueConn,
                                bool& isTrue) const
  {
    isTrue = true;
    for (int i = 0; i < 3; i++)
    {
      if (inputConn[i] != trueConn[i])
      {
        isTrue = false;
        break;
      }
    }
  }
};

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << "/path/to.json /path/to/dataroot\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/tris-explicit.bp";
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (nBlocks.NumberOfItems != 1)
  {
    std::cerr << "Error: expected 1 blocks, got " << nBlocks.NumberOfItems << std::endl;
    retVal = 1;
  }
  fides::metadata::MetaData selections;

  // Return types can always be "auto" to reduce verbosity and increase resilience
  // to future changes. Making them explicit here for clarity.
  std::unique_ptr<fides::DataContainer> container =
    reader.ReadDataSet(paths, selections, fides::DataSetType::Viskores);
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);

  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output blocks, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }
  viskores::cont::DataSet ds = output.GetPartition(0);

  std::vector<viskores::Id3> groundTruth = { { 2, 8, 0 }, { 8, 14, 0 } };
  groundTruth.resize(96);
  viskores::cont::ArrayHandle<bool> result;
  auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetExplicit<>>();
  std::vector<viskores::Id> cellsToVisit;
  cellsToVisit.push_back(0);
  cellsToVisit.push_back(1);
  viskores::worklet::ScatterPermutation<> scatter(
    viskores::cont::make_ArrayHandle(cellsToVisit, viskores::CopyFlag::Off));
  viskores::worklet::DispatcherMapTopology<CheckTopology> dispatcher(scatter);
  dispatcher.Invoke(
    cellSet, viskores::cont::make_ArrayHandle(groundTruth, viskores::CopyFlag::Off), result);
  bool ret = viskores::cont::Algorithm::Reduce(result, true, viskores::Product{});
  if (!ret)
  {
    std::cerr << "Error: The topology does not match the ground truth." << std::endl;
    retVal = 1;
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
