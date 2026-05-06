//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/FidesOptions.h>

#if !FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_USE_CONDUIT=ON (and possibly -DConduit_ROOT=<path/to/conduit>)
#endif

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>

#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/worklet/DispatcherMapTopology.h>
#include <viskores/worklet/ScatterPermutation.h>
#include <viskores/worklet/WorkletMapTopology.h>

#include <memory>
#include <string>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  conduit::Node node;
  std::string yamlContents;

  if (argc < 3)
  {
    std::cerr << "Error: expected 2 arguments.\nUsage:\n  " << argv[0]
              << " <path to yaml file> <path to fides data model>" << std::endl;
    return 1;
  }

  std::cout << "Parsing yaml file: " << argv[1] << std::endl;
  const std::string yamlPath = argv[1];
  std::ifstream in(yamlPath);
  std::ostringstream sstr;
  sstr << in.rdbuf();
  yamlContents = sstr.str();

  fides::io::DataSetReader reader(argv[2]);

  int retVal = 0;

  node.parse(yamlContents);

  auto wrappedNode = fides::WrapExternal(&node);
  std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrappedNode);

  std::cout << "Got a token: " << token << std::endl;

  const std::unordered_map<std::string, std::string> tokens{ { "source", token } };

  auto metaData = reader.ReadMetaData(tokens);

  auto container = reader.ReadDataSet(tokens, metaData);
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output block, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }

  viskores::cont::DataSet ds = output.GetPartition(0);
  viskores::cont::UnknownCellSet cellSet = ds.GetCellSet();
  viskores::cont::CellSetStructured<3> css =
    cellSet.AsCellSet<viskores::cont::CellSetStructured<3>>();
  auto dims = css.GetPointDimensions();
  std::cout << dims[0] << " " << dims[1] << " " << dims[2] << std::endl;

  if (dims[0] != 6 || dims[1] != 12 || dims[2] != 9)
  {
    std::cerr << "Dimensions do not match for partition 0. Expected 6 12 9" << std::endl;
    retVal = 1;
  }

  const auto& denField = ds.GetField("density");
  const auto& denHandle = denField.GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
  viskores::cont::ArrayHandle<viskores::Range> rangeArray =
    viskores::cont::ArrayRangeCompute(denHandle);
  auto rangePortal = rangeArray.ReadPortal();
  if (rangePortal.Get(0).Min > 0.20301 || rangePortal.Get(0).Min < 0.2029)
  {
    std::cerr << "Unexpected density min range. Got " << rangePortal.Get(0).Min << std::endl;
    retVal = 1;
  }
  if (rangePortal.Get(0).Max > 0.71042 || rangePortal.Get(0).Max < 0.7104)
  {
    std::cerr << "Unexpected density max range. Got " << rangePortal.Get(0).Max << std::endl;
    retVal = 1;
  }


  std::cout << "Unregistering the token I got: " << token << std::endl;

  fides::io::ExternalDataRegistry::Instance().Unregister(token);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
