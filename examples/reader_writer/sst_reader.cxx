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
#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <viskores/cont/CellSetExtrude.h>
#include <viskores/cont/ColorTable.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/filter/clean_grid/CleanGrid.h>

#ifdef USE_VISKORES_RENDERING
#include <viskores/rendering/Camera.h>
#include <viskores/rendering/CanvasRayTracer.h>
#include <viskores/rendering/MapperPoint.h>
#include <viskores/rendering/Scene.h>
#include <viskores/rendering/View3D.h>
#endif
#include <viskores/io/VTKDataSetWriter.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <string>
#include <unordered_map>
#include <vector>

int main(int argc, char** argv)
{
  // If we launch the writer and reader together in MPMD mode with MPI
  // (we do this when running the SST tests), then we need to split
  // MPI_COMM_WORLD into two communicators, one for the writer and one for the reader.
  // If they're launched separately, we can just use MPI_COMM_WORLD.
  int globalRank = 0, totalRanks = 1;
  int readerRank = 0, readerRanks = 1;
  const unsigned int color = 2;

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &globalRank);
  MPI_Comm_size(MPI_COMM_WORLD, &totalRanks);

  MPI_Comm readerComm;
  MPI_Comm_split(MPI_COMM_WORLD, color, globalRank, &readerComm);

  MPI_Comm_rank(readerComm, &readerRank);
  MPI_Comm_size(readerComm, &readerRanks);
#endif

  // if we're running this as part of a test, we can make some
  // assumptions that will let us do some checks.
  // since we're running in MPMD mode in that case, we can determine the number
  // of writer ranks.
  bool doTests = false;
  if (argc > 1)
  {
    doTests = std::string(argv[1]) == "test";
  }

  int numWriters = totalRanks - readerRanks;
  int blocksPerWriter = 1;
  int numBlocks = blocksPerWriter * numWriters;
  int blocksPerReader = numBlocks / readerRanks;

  int b0 = readerRank * blocksPerReader;
  int b1 = (readerRank + 1) * blocksPerReader;
  if (readerRank == readerRanks - 1)
    b1 = numBlocks;

  fides::metadata::Vector<std::size_t> blockSelection;
  for (int b = b0; b < b1; b++)
    blockSelection.Data.push_back(b);
  std::cout << readerRank << ":: " << b0 << " " << b1 << std::endl;

  std::string fname = "sst-test.bp";

  fides::DataSourceParams sourceParams;
  sourceParams["engine_type"] = "SST";
  fides::Params params;
  params["source"] = sourceParams;

#if FIDES_USE_MPI
  fides::io::DataSetReader reader(
    fname, fides::io::DataSetReader::DataModelInput::BPFile, true, readerComm, params);
#else
  fides::io::DataSetReader reader(
    fname, fides::io::DataSetReader::DataModelInput::BPFile, true, params);
#endif

  size_t step = 0;
  int retVal = 0;
  while (true)
  {
    auto status = reader.PrepareNextStep();
    if (status == fides::StepStatus::NotReady)
    {
      std::cout << "Not ready...." << std::endl;
      continue;
    }
    else if (status == fides::StepStatus::EndOfStream)
    {
      std::cout << "Stream is done" << std::endl;
      break;
    }

    auto metadata = reader.ReadMetaData();
    const auto& nBlocks = metadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
    if (doTests && nBlocks.NumberOfItems != static_cast<size_t>(numBlocks))
    {
      std::cerr << "Error: expected " << numBlocks << " blocks, got " << nBlocks.NumberOfItems
                << std::endl;
      retVal = 1;
    }

    fides::metadata::MetaData selections;
    selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
    auto container = reader.ReadDataSet(selections);
    auto output = fides::GetAsViskoresPDS(*container);
    if (readerRank == 0)
    {
      std::cout << "Reader step: " << step << std::endl;
    }

    if (doTests && output.GetNumberOfPartitions() != blocksPerReader)
    {
      std::cerr << "Error: expected " << blocksPerReader << " output blocks, got "
                << output.GetNumberOfPartitions() << std::endl;
      retVal = 1;
    }

    step++;
  }
  reader.Close();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
