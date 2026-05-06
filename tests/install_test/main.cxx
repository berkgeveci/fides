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
// TODO: Uncomment this line when the writer side has scrubbed all its public
// TODO: headers so they don't leak backend types.
// #include <fides/DataSetWriter.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/PartitionInfo.h>

#include <iostream>

int main(int argc, char** argv)
{
  std::cout << "Testing Fides downstream linkage..." << std::endl;

  // Ensure the shared library's runtime state matches the compiled header state

  bool headerHasVtk = false;
#if FIDES_USE_VTK
  headerHasVtk = true;
#endif

  if (fides::HasVTKSupport() != headerHasVtk)
  {
    std::cerr << "FATAL: VTK runtime state (" << fides::HasVTKSupport()
              << ") does not match header macro (" << headerHasVtk << ")!" << std::endl;
    return 1;
  }

  bool headerHasViskores = false;
#if FIDES_USE_VISKORES
  headerHasViskores = true;
#endif

  if (fides::HasViskoresSupport() != headerHasViskores)
  {
    std::cerr << "FATAL: Viskores runtime state (" << fides::HasViskoresSupport()
              << ") does not match header macro (" << headerHasViskores << ")!" << std::endl;
    return 1;
  }

  bool headerHasConduit = false;
#if FIDES_USE_CONDUIT
  headerHasConduit = true;
#endif

  if (fides::HasConduitSupport() != headerHasConduit)
  {
    std::cerr << "FATAL: Conduit runtime state (" << fides::HasConduitSupport()
              << ") does not match header macro (" << headerHasConduit << ")!" << std::endl;
    return 1;
  }

  // Make sure the headers are found and we can use the Fides namespace
  fides::DataContainer container;

  if (argc >= 2)
  {
    std::string filepath(argv[1]);
    std::cout << "Reading metadata from " << filepath.c_str() << std::endl;
    fides::io::DataSetReader reader(filepath);
  }

  std::cout << "Successfully compiled, linked and ran a Fides-based application." << std::endl;

  return 0;
}
