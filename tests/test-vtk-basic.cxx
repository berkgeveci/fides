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

#include <vtkCellData.h>
#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkUnstructuredGrid.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

#include <iostream>
#include <string>
#include <unordered_map>

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to.json /path/to/dataroot\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/tris-blocks.bp";

  auto metaData = reader.ReadMetaData(paths);
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (nBlocks.NumberOfItems != 2)
  {
    std::cerr << "Error: expected 2 blocks, got " << nBlocks.NumberOfItems << std::endl;
    retVal = 1;
  }

  fides::metadata::MetaData selections;
  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data.push_back(1);
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);

  using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;
  FieldInfoType fieldSelection;
  fieldSelection.Data.push_back(
    fides::metadata::FieldInformation("dpot2", fides::FieldAssociation::Points));
  selections.Set(fides::keys::FIELDS(), fieldSelection);

  // Return types can always be "auto" to reduce verbosity and increase resilience
  // to future changes. Making them explicit here for clarity.
  std::unique_ptr<fides::DataContainer> container =
    reader.ProposedReadDataSet(paths, selections, fides::DataSetType::VTK);
  vtkSmartPointer<vtkPartitionedDataSet> output = fides::GetAsVTKPDS(*container);

  if (output->GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output partition, got " << output->GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }

  auto* ds = output->GetPartition(0);
  auto* ugrid = vtkUnstructuredGrid::SafeDownCast(ds);
  if (!ugrid)
  {
    std::cerr << "Error: expected vtkUnstructuredGrid, got different type" << std::endl;
    return 1;
  }

  if (ugrid->GetNumberOfPoints() == 0)
  {
    std::cerr << "Error: unstructured grid has no points" << std::endl;
    retVal = 1;
  }

  if (ugrid->GetNumberOfCells() == 0)
  {
    std::cerr << "Error: unstructured grid has no cells" << std::endl;
    retVal = 1;
  }

  // Check that dpot2 field is present
  auto* dpot2 = ugrid->GetPointData()->GetArray("dpot2");
  if (!dpot2)
  {
    std::cerr << "Error: expected dpot2 array in point data" << std::endl;
    retVal = 1;
  }
  else
  {
    double range[2];
    dpot2->GetRange(range);
    if (range[0] > 0.1487 || range[0] < 0.1486)
    {
      std::cerr << "Unexpected dpot2 min range. Got " << range[0] << std::endl;
      retVal = 1;
    }
    if (range[1] > 0.851331 || range[1] < 0.8513)
    {
      std::cerr << "Unexpected dpot2 max range. Got " << range[1] << std::endl;
      retVal = 1;
    }
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
