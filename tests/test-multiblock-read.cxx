//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

// Checks ADIOSDataSource::ReadMultiBlockVariable(), which reads several
// blocks of a variable into one contiguous array, when the blocks have
// different sizes. Each block has to land right after the previous one,
// whether the next block is larger or smaller.

#include <fides/ADIOSDataSource.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>

#include <adios2.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

namespace
{

// Block b holds BlockSizes[b] consecutive values, continuing where block
// b - 1 stopped, so the blocks concatenated in order are 0, 1, 2, ...
const std::vector<size_t> BlockSizes = { 3, 5, 2 };

std::vector<double> BlockValues(size_t block)
{
  double first = 0.0;
  for (size_t b = 0; b < block; ++b)
  {
    first += static_cast<double>(BlockSizes[b]);
  }
  std::vector<double> values(BlockSizes[block]);
  for (size_t i = 0; i < values.size(); ++i)
  {
    values[i] = first + static_cast<double>(i);
  }
  return values;
}

void WriteFile(const std::string& fileName)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_SELF);
#else
  adios2::ADIOS adios;
#endif
  adios2::IO io = adios.DeclareIO("writer");
  io.SetEngine("BP5");
  auto var = io.DefineVariable<double>("values", {}, {}, { 1 });

  adios2::Engine engine = io.Open(fileName, adios2::Mode::Write);
  engine.BeginStep();
  for (size_t block = 0; block < BlockSizes.size(); ++block)
  {
    const std::vector<double> values = BlockValues(block);
    var.SetSelection({ {}, { values.size() } });
    engine.Put(var, values.data(), adios2::Mode::Sync);
  }
  engine.EndStep();
  engine.Close();
}

// Reads \c blocks (all blocks when empty) as one array and compares it
// against the blocks' values concatenated in the order requested.
bool CheckRead(fides::io::ADIOSDataSource& source, const std::vector<size_t>& blocks)
{
  fides::metadata::MetaData selections;
  std::vector<size_t> expectedBlocks = blocks;
  std::string label = "all blocks";
  if (blocks.empty())
  {
    for (size_t block = 0; block < BlockSizes.size(); ++block)
    {
      expectedBlocks.push_back(block);
    }
  }
  else
  {
    fides::metadata::Vector<size_t> blockSelection;
    blockSelection.Data = blocks;
    selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
    label = "blocks";
    for (size_t block : blocks)
    {
      label += " " + std::to_string(block);
    }
  }

  std::vector<double> expected;
  for (size_t block : expectedBlocks)
  {
    const std::vector<double> values = BlockValues(block);
    expected.insert(expected.end(), values.begin(), values.end());
  }

  std::vector<fides::RawArray> arrays = source.ReadMultiBlockVariable("values", selections);
  source.DoAllReads();

  if (arrays.size() != 1 || arrays[0].NumValues != expected.size() ||
      arrays[0].Type != fides::GetDataType<double>())
  {
    std::cerr << "Error: unexpected array layout reading " << label << std::endl;
    return false;
  }
  const double* actual = static_cast<const double*>(arrays[0].Data.get());
  for (size_t i = 0; i < expected.size(); ++i)
  {
    if (actual[i] != expected[i])
    {
      std::cerr << "Error: reading " << label << ", value " << i << " is " << actual[i]
                << " but expected " << expected[i] << std::endl;
      return false;
    }
  }
  return true;
}

int Run(const std::string& fileName)
{
  std::filesystem::remove_all(fileName);
  WriteFile(fileName);

#if FIDES_USE_MPI
  fides::io::ADIOSDataSource source(MPI_COMM_SELF);
#else
  fides::io::ADIOSDataSource source;
#endif
  source.Mode = fides::io::FileNameMode::Input;
  source.StreamingMode = false;
  source.OpenSource(fileName);

  bool ok = true;
  ok = CheckRead(source, {}) && ok;
  // A larger block after a smaller one, and the other way around.
  ok = CheckRead(source, { 0, 1 }) && ok;
  ok = CheckRead(source, { 1, 2 }) && ok;
  // Not in file order.
  ok = CheckRead(source, { 2, 0 }) && ok;
  ok = CheckRead(source, { 1 }) && ok;
  return ok ? 0 : 1;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  const std::string fileName = "multiblock-read.bp";
  int retVal = 1;
  try
  {
    retVal = Run(fileName);
  }
  catch (const std::exception& e)
  {
    std::cerr << "Unexpected exception: " << e.what() << std::endl;
    retVal = 1;
  }
  // The data source is gone by now; don't leave the generated file behind.
  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  if (retVal == 0)
  {
    std::cout << "Test passed" << std::endl;
  }
  return retVal;
}
