//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "DataSetReader.h"

#include <mpi.h>
#include <string>
#include <unordered_map>
#include <vector>

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  int retVal = 0;
  adis::io::reader::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  // paths["the-source"] = "tris.bp";
  paths["the-source"] = std::string(argv[2]) + "/tris-blocks.bp";
  auto metaData = reader.ReadMetaData(paths);
  auto& nBlocks =
    metaData.Get<adis::metadata::Size>(adis::keys::NUMBER_OF_BLOCKS());
  if (nBlocks.NumberOfItems != 2)
  {
    std::cerr << "Error: expected 2 blocks, got " << nBlocks.NumberOfItems << std::endl;
    retVal = 1;
  }
  adis::metadata::MetaData selections;
  adis::metadata::Vector<size_t> blockSelection;
  blockSelection.Data.push_back(1);
  selections.Set(adis::keys::BLOCK_SELECTION(), blockSelection);
  vtkm::cont::MultiBlock output =
    reader.ReadDataSet(paths, selections);
  if (output.GetNumberOfBlocks() != 1)
  {
    std::cerr << "Error: expected 1 output blocks, got " << output.GetNumberOfBlocks() << std::endl;
    retVal = 1;
  }
  MPI_Finalize();
  return retVal;
}