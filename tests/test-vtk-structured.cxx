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

#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkSmartPointer.h>
#include <vtkStructuredGrid.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

#include <iostream>
#include <string>

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/structured.json\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);

  auto metaData = reader.ReadMetaData();

  auto container = reader.ReadDataSet(fides::metadata::MetaData(), fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);
  if (output->GetNumberOfPartitions() != 2)
  {
    std::cerr << "Error: expected 2 output partitions, got " << output->GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }

  auto* ds = output->GetPartition(0);
  auto* sgrid = vtkStructuredGrid::SafeDownCast(ds);
  if (!sgrid)
  {
    std::cerr << "Error: expected vtkStructuredGrid, got different type" << std::endl;
    return 1;
  }

  int dims[3];
  sgrid->GetDimensions(dims);
  std::cout << dims[0] << " " << dims[1] << " " << dims[2] << std::endl;
  if (dims[0] != 6 || dims[1] != 6 || dims[2] != 9)
  {
    std::cerr << "Dimensions do not match for partition 0. Expected 6 6 9, got " << dims[0] << " "
              << dims[1] << " " << dims[2] << std::endl;
    retVal = 1;
  }

  auto* density = sgrid->GetPointData()->GetArray("density");
  if (!density)
  {
    std::cerr << "Error: expected density array in point data" << std::endl;
    retVal = 1;
  }
  else
  {
    double range[2];
    density->GetRange(range);
    if (range[0] > 0.20301 || range[0] < 0.2029)
    {
      std::cerr << "Unexpected density min range. Got " << range[0] << std::endl;
      retVal = 1;
    }
    if (range[1] > 0.71042 || range[1] < 0.7104)
    {
      std::cerr << "Unexpected density max range. Got " << range[1] << std::endl;
      retVal = 1;
    }
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
