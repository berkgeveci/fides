//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetReader.h>
#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif
#include <string>
#include <unordered_map>

#include <vtkm/cont/ArrayRangeCompute.h>
#include <vtkm/io/writer/VTKDataSetWriter.h>

int main(int argc, char** argv)
{
  if (argc < 3)
  {
    std::cerr << "Usage ./test-gtc <name of the json file> <path of data source folder>"
                 "<optional write data>\n";
    std::cerr << "Example: ./test-gtc ~/fides/tests/test-gtc.json ~/fides/tests/data 1\n"
                 "\tThis outputs the data in .vtk format.\n";
    return 0;
  }

#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  bool writeVTK = false;
  if (argc == 4)
  {
    writeVTK = std::atoi(argv[3]) == 1;
  }
  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/gtc.bp";

  std::cout << "Reading: " << paths["source"] << std::endl;
  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::Index idx(1);
  metaData.Set(fides::keys::STEP_SELECTION(), idx);

  vtkm::cont::PartitionedDataSet output = reader.ReadDataSet(paths, metaData);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output block, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }
  vtkm::cont::DataSet ds = output.GetPartition(0);

  vtkm::cont::DynamicCellSet cellSet = ds.GetCellSet();

  if (!cellSet.IsType<vtkm::cont::CellSetSingleType<>>())
  {
    std::cerr << "Wrong cell type. Expected CellSetSingleType." << std::endl;
    retVal = 1;
  }

  vtkm::cont::CellSetSingleType<> css = cellSet.Cast<vtkm::cont::CellSetSingleType<>>();

  if (css.GetNumberOfCells() != 593872)
  {
    std::cerr << "Wrong number of cells." << std::endl;
    std::cerr << css.GetNumberOfCells() << std::endl;
    retVal = 1;
  }
  if (css.GetCellShapeAsId() != vtkm::CellShapeTagWedge::Id)
  {
    std::cerr << "Wrong cell type." << std::endl;
    retVal = 1;
  }

  vtkm::Id nPts = ds.GetNumberOfPoints();

  if (nPts != 306520)
  {
    std::cerr << "Wrong number of points." << std::endl;
    retVal = 1;
  }

  const auto& phi = ds.GetField("phi");
  const auto& b = ds.GetField("b");

  if (phi.GetNumberOfValues() != nPts || b.GetNumberOfValues() != nPts)
  {
    std::cerr << "Wrong number of points in variable." << std::endl;
    retVal = 1;
  }

  const auto& phiHandle = phi.GetData().AsArrayHandle<vtkm::cont::ArrayHandle<float>>();
  auto rangeArray = vtkm::cont::ArrayRangeCompute(phiHandle);
  auto rangePortal = rangeArray.ReadPortal();

  if (!(rangePortal.Get(0).Min > -7.34e-12 || rangePortal.Get(0).Max < 8.78e-12))
  {
    std::cerr << "Wrong range for phi variable." << std::endl;
    retVal = 1;
  }

  const auto& bHandle = b.GetData().AsArrayHandle<vtkm::cont::ArrayHandle<float>>();
  rangeArray = vtkm::cont::ArrayRangeCompute(bHandle);
  rangePortal = rangeArray.ReadPortal();

  if (!(rangePortal.Get(0).Min > 0.762 || rangePortal.Get(0).Max < 1.485))
  {
    std::cerr << "Wrong range for b variable." << std::endl;
    retVal = 1;
  }
  if (writeVTK)
  {
    auto& outputData = output.GetPartition(0);
    std::cout << "writing output in vtk format...\n";
    vtkm::io::VTKDataSetWriter writer("gtc-output.vtk");
    writer.WriteDataSet(outputData);
  }
#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
