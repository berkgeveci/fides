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
#include <fides/FidesDataSetWriter.h>
#if FIDES_USE_MPI
#include <mpi.h>
#endif
#include <string>
#include <unordered_map>

#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/DataSet.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/source/Wavelet.h>

namespace
{
std::tuple<viskores::FloatDefault, viskores::FloatDefault> ComputeRTDataRange(
  const viskores::cont::DataSet& ds)
{
  const auto& rtField = ds.GetField("RTData");
  const auto& rtHandle =
    rtField.GetData().AsArrayHandle<viskores::cont::ArrayHandle<viskores::FloatDefault>>();
  viskores::cont::ArrayHandle<viskores::Range> rangeArray =
    viskores::cont::ArrayRangeCompute(rtHandle);
  auto rangePortal = rangeArray.ReadPortal();

  return std::tuple<viskores::FloatDefault, viskores::FloatDefault>{ rangePortal.Get(0).Min,
                                                                     rangePortal.Get(0).Max };
}

int CheckWrittenData(const std::string& fname,
                     viskores::FloatDefault originalMin,
                     viskores::FloatDefault originalMax)
{
  int retVal = 0;

  // Read the wavelet dataset back in, ADIOS should decompress appropriately
  fides::io::DataSetReader reader(fname, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = fname;
  auto metaData = reader.ReadMetaData(paths);
  auto container = reader.ReadDataSet(paths, metaData);
  auto output = fides::GetAsViskoresPDS(*container);
  const auto& processedDataSet = output.GetPartition(0);

  // Get the range of the decompressed RTData array
  double processedMin, processedMax;
  std::tie(processedMin, processedMax) = ComputeRTDataRange(processedDataSet);

  if (processedMin != originalMin)
  {
    std::cerr << "Wrong decompressed min, got " << processedMin << ", expected " << originalMin
              << std::endl;
    retVal = 1;
  }

  if (processedMax != originalMax)
  {
    std::cerr << "Wrong decompressed max, got " << processedMax << ", expected " << originalMax
              << std::endl;
    retVal = 1;
  }
  return retVal;
}

} // end anonymous namespace


int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  int retVal = 0;

  if (argc < 2)
  {
    std::cout << "Path to ADIOS2 config file required" << std::endl;
    return 1;
  }

  // Create a wavelet
  viskores::source::Wavelet wavelet;
  wavelet.SetExtent(viskores::Id3(-10), viskores::Id3(10));
  viskores::cont::DataSet originalDataSet = wavelet.Execute();

  // Get the original range of the RTData array
  viskores::FloatDefault originalMin, originalMax;
  std::tie(originalMin, originalMax) = ComputeRTDataRange(originalDataSet);

  // Write the wavelet dataset to disk, the config file specifies the RTData compression
  std::string fname = "wavelet.bp";

  {
    fides::io::FidesDataSetWriter writer(fname);
    writer.SetAdiosConfigFile(argv[1]);
    writer.BeginStep();
    writer.Write(viskores::cont::PartitionedDataSet(originalDataSet));
    writer.EndStep();
    writer.Close();
  }
  retVal |= CheckWrittenData(fname, originalMin, originalMax);

  // Two steps in one file, the append use case.
  fname = "wavelet2.bp";
  {
    fides::io::FidesDataSetWriter writer(fname);
    writer.SetAdiosConfigFile(argv[1]);
    for (int step = 0; step < 2; ++step)
    {
      writer.BeginStep();
      writer.Write(viskores::cont::PartitionedDataSet(originalDataSet));
      writer.EndStep();
    }
    writer.Close();
  }
  retVal |= CheckWrittenData(fname, originalMin, originalMax);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
