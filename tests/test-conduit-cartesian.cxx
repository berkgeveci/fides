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

#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>

#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/worklet/DispatcherMapTopology.h>
#include <viskores/worklet/ScatterPermutation.h>
#include <viskores/worklet/WorkletMapTopology.h>

#include <cmath>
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

  std::string token = fides::io::ExternalDataRegistry::Instance().Register(&node);

  std::cout << "Got a token: " << token << std::endl;

  const std::unordered_map<std::string, std::string> tokens{ { "source", token } };

  auto metaData = reader.ReadMetaData(tokens);

  auto ir = reader.ReadDataSet(tokens, metaData);
  viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, metaData);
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

  // Serve the next "step" from a different node through the same reader:
  // the source must rebind to the newly registered node instead of going
  // on reading the first one.
  {
    conduit::Node second(node);
    conduit::float64_array density = second["variables/density/data"].value();
    const double firstValue = density[0];
    for (conduit::index_t i = 0; i < density.number_of_elements(); ++i)
    {
      density[i] = 2.0 * density[i];
    }
    std::string token2 = fides::io::ExternalDataRegistry::Instance().Register(&second);
    const std::unordered_map<std::string, std::string> tokens2{ { "source", token2 } };
    auto ir2 = reader.ReadDataSet(tokens2, metaData);
    const conduit::Node& field = ir2->GetOutputNode()["items"][0]["partitions"][0]["fields"][0];
    fides::Buffer values = fides::BufferFromNode(*ir2, field, "values");
    double got = 0.0;
    if (values.IsValid() && values.Type == fides::DataType::Float32)
    {
      got = values.GetValue<float>(0);
    }
    else if (values.IsValid() && values.Type == fides::DataType::Float64)
    {
      got = values.GetValue<double>(0);
    }
    if (std::abs(got - 2.0 * firstValue) > 1e-6 * std::abs(firstValue))
    {
      std::cerr << "Reading through a second registered node returned the first node's data."
                << std::endl;
      retVal = 1;
    }
    // ir2 points into `second`: drop it before the node goes away.
    ir2.reset();
    fides::io::ExternalDataRegistry::Instance().Unregister(token2);
  }

  std::cout << "Unregistering the token I got: " << token << std::endl;

  fides::io::ExternalDataRegistry::Instance().Unregister(token);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
