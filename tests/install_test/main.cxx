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
#include <fides/DataSetWriter.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#if FIDES_USE_VISKORES
#include <fides/viskores/Adapter.h>
#endif

#include <conduit.hpp>

#include <iostream>

int main(int argc, char** argv)
{
  std::cout << "Testing Fides downstream linkage..." << std::endl;

  // Conduit is a required dependency and the options header must say so.
#if !FIDES_USE_CONDUIT
#error FIDES_USE_CONDUIT must be defined to 1 in FidesOptions.h
#endif

  // Make sure the headers are found and the public IR types are usable.
  fides::OutputBuilder builder;
  conduit::Node& item = builder.AddItem();
  builder.AddPartition(item);
  if (builder.GetOutputNode()["items"].number_of_children() != 1)
  {
    std::cerr << "FATAL: OutputBuilder did not record the item." << std::endl;
    return 1;
  }

  if (argc >= 2)
  {
    std::string filepath(argv[1]);
    std::cout << "Reading metadata from " << filepath.c_str() << std::endl;
    fides::io::DataSetReader reader(filepath);
  }

  std::cout << "Successfully compiled, linked and ran a Fides-based application." << std::endl;

  return 0;
}
