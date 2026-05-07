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
#include <fides/FidesTypes.h>
#include <fides/Keys.h>

#include <adios2.h>
#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <viskores/VectorAnalysis.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

constexpr viskores::Id3 BlockDims{ 5, 4, 3 };
constexpr viskores::Vec3f BlockSpacing{ 1.f, 1.f, 1.f };

bool NearlyEqual(const viskores::Vec3f& lhs, const viskores::Vec3f& rhs)
{
  const auto eps = std::numeric_limits<viskores::FloatDefault>::epsilon();
  return viskores::MagnitudeSquared(lhs - rhs) <= eps;
}

void WriteCellAssociatedFile(const std::string& fileName)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif

  auto io = adios.DeclareIO("structured-cell-association");
  auto var = io.DefineVariable<float>("varCell", { 2, 3, 8 }, {}, {});
  auto writer = io.Open(fileName, adios2::Mode::Write);

  std::vector<float> blockValues(
    static_cast<std::size_t>((BlockDims[0] - 1) * (BlockDims[1] - 1) * (BlockDims[2] - 1)));
  for (std::size_t i = 0; i < blockValues.size(); ++i)
  {
    blockValues[i] = static_cast<float>(i);
  }

  var.SetSelection({ { 0, 0, 0 }, { 2, 3, 4 } });
  writer.Put(var, blockValues.data());

  var.SetSelection({ { 0, 0, 4 }, { 2, 3, 4 } });
  writer.Put(var, blockValues.data());

  writer.Close();
}

int ValidateInlineDimensions(const std::string& jsonPath)
{
  int retVal = 0;

  fides::io::DataSetReader reader(jsonPath);
  auto metaData = reader.ReadMetaData();
  if (metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems != 1)
  {
    std::cerr << "Inline dimensions metadata reported the wrong number of blocks." << std::endl;
    retVal = 1;
  }

  std::unique_ptr<fides::DataContainer> container = reader.ReadDataSet(fides::metadata::MetaData());
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Inline dimensions read produced the wrong number of partitions." << std::endl;
    return 1;
  }

  const auto& ds = output.GetPartition(0);
  auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
  if (cellSet.GetPointDimensions() != BlockDims)
  {
    std::cerr << "Inline dimensions produced the wrong structured dimensions." << std::endl;
    retVal = 1;
  }

  auto coords = ds.GetCoordinateSystem()
                  .GetData()
                  .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
  auto portal = coords.ReadPortal();
  const viskores::Vec3f expectedOrigin(1.5f, 2.5f, 3.5f);
  const viskores::Vec3f expectedSpacing(0.5f, 1.0f, 2.0f);
  if (!NearlyEqual(portal.GetOrigin(), expectedOrigin))
  {
    std::cerr << "Inline dimensions produced the wrong origin." << std::endl;
    retVal = 1;
  }
  if (!NearlyEqual(portal.GetSpacing(), expectedSpacing))
  {
    std::cerr << "Inline dimensions produced the wrong spacing." << std::endl;
    retVal = 1;
  }

  return retVal;
}

int ValidateCellAssociatedDimensions(const std::string& jsonPath)
{
  int retVal = 0;
  const std::string fileName = "structured-cell-association.bp";

  WriteCellAssociatedFile(fileName);

  fides::io::DataSetReader reader(
    jsonPath, fides::io::DataSetReader::DataModelInput::JSONFile, fides::Params(), true);
  std::unordered_map<std::string, std::string> paths = { { "source", fileName } };
  auto metaData = reader.ReadMetaData(paths);
  if (metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems != 2)
  {
    std::cerr << "Cell-associated dimensions metadata reported the wrong number of blocks."
              << std::endl;
    retVal = 1;
  }

  std::unique_ptr<fides::DataContainer> container =
    reader.ReadDataSet(paths, fides::metadata::MetaData());
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);
  if (output.GetNumberOfPartitions() != 2)
  {
    std::cerr << "Cell-associated dimensions read produced the wrong number of partitions."
              << std::endl;
    return 1;
  }

  const viskores::Vec3f expectedOrigins[] = { viskores::Vec3f(0.f, 0.f, 0.f),
                                              viskores::Vec3f(4.f, 0.f, 0.f) };

  for (viskores::Id i = 0; i < output.GetNumberOfPartitions(); ++i)
  {
    const auto& ds = output.GetPartition(i);
    auto cellSet = ds.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<3>>();
    if (cellSet.GetPointDimensions() != BlockDims)
    {
      std::cerr << "Cell-associated dimensions produced the wrong structured dimensions."
                << std::endl;
      retVal = 1;
    }

    auto coords = ds.GetCoordinateSystem()
                    .GetData()
                    .AsArrayHandle<viskores::cont::ArrayHandleUniformPointCoordinates>();
    auto portal = coords.ReadPortal();
    if (!NearlyEqual(portal.GetOrigin(), expectedOrigins[i]))
    {
      std::cerr << "Cell-associated dimensions produced the wrong origin for partition " << i
                << std::endl;
      retVal = 1;
    }
    if (!NearlyEqual(portal.GetSpacing(), BlockSpacing))
    {
      std::cerr << "Cell-associated dimensions produced the wrong spacing for partition " << i
                << std::endl;
      retVal = 1;
    }
  }

  return retVal;
}

}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc < 3)
  {
    std::cerr << "Paths to the inline and cell-associated JSON files are required." << std::endl;
    return 1;
  }

  int retVal = 0;
  retVal |= ValidateInlineDimensions(argv[1]);
  retVal |= ValidateCellAssociatedDimensions(argv[2]);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
