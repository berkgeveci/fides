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
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>

#include <iostream>

int main()
{
  std::cout << "Testing Fides downstream linkage..." << std::endl;

  // Make sure the headers are found and we can use the Fides namespace
  fides::DataContainer container;

  // Ensure we can link against the compiled library symbols. We can pass
  // a fake path, because we won't actually call ReadDataSet(), so it doesn't
  // matter that the file doesn't exist.
  fides::io::DataSetReader reader("dummy_path.json");

  std::cout << "Successfully compiled and linked against Fides!" << std::endl;

  return 0;
}
