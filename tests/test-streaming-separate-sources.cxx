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

#include <viskores/Version.h>
#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayRangeCompute.h>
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
  paths["mesh"] = std::string(argv[2]);
  paths["fields"] = std::string(argv[2]);
  reader.PrepareNextStep(paths);
  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (nBlocks.NumberOfItems != 4)
  {
    std::cerr << "Error: expected 4 blocks, got " << nBlocks.NumberOfItems << std::endl;
    retVal = 1;
  }
  using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;
  const auto& fields = metaData.Get<FieldInfoType>(fides::keys::FIELDS());
  if (fields.Data.size() != 2)
  {
    std::cerr << "Error: expected 2 arrays, got " << fields.Data.size() << std::endl;
    retVal = 1;
  }
  fides::metadata::MetaData selections;
  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data.push_back(1);
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  FieldInfoType fieldSelection;
  fieldSelection.Data.push_back(
    fides::metadata::FieldInformation("dpot2", viskores::cont::Field::Association::Points));
  selections.Set(fides::keys::FIELDS(), fieldSelection);
  reader.ReadDataSet(paths, selections);
  reader.PrepareNextStep(paths);
  reader.ReadDataSet(paths, selections);
  reader.PrepareNextStep(paths);
  std::unique_ptr<fides::DataContainer> container = reader.ReadDataSet(paths, selections);
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output blocks, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }
  viskores::cont::DataSet ds = output.GetPartition(0);
  viskores::IdComponent nFields = ds.GetNumberOfFields();

  // Two fields: One for the output; another one for the coordinates.
  if (nFields != 2)
  {
    std::cerr << "Error: expected 1 output arry, got " << nFields << std::endl;
    retVal = 1;
  }
  if (!ds.HasField("dpot2", viskores::cont::Field::Association::Points))
  {
    std::cerr << "Error: expected a dpot2 array. Did not get it." << std::endl;
    retVal = 1;
  }
  std::vector<viskores::Id3> groundTruth = { { 2, 8, 0 }, { 8, 14, 0 } };
  groundTruth.resize(24);
  viskores::cont::ArrayHandle<bool> result;
  auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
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
  const auto& dpot2Field = ds.GetField("dpot2");
  const auto& dpot2Handle =
    dpot2Field.GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
  viskores::cont::ArrayHandle<viskores::Range> rangeArray =
    viskores::cont::ArrayRangeCompute(dpot2Handle);
  auto rangePortal = rangeArray.ReadPortal();
  if (rangePortal.Get(0).Min > 0.1979 || rangePortal.Get(0).Min < 0.1978)
  {
    std::cerr << "Unexpected dpot2 range." << std::endl;
    retVal = 1;
  }
  if (rangePortal.Get(0).Max > 0.999 || rangePortal.Get(0).Max < 0.998)
  {
    std::cerr << "Unexpected dpot2 range." << std::endl;
    retVal = 1;
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
