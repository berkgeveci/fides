//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_CONDUIT_DIR=<path/to/conduit>
#endif

#include <fides/ConduitNodeRegistry.h>
#include <fides/DataSetReader.h>

// #include <viskores/Version.h>
// #include <viskores/cont/Algorithm.h>
// #include <viskores/cont/ArrayRangeCompute.h>
// #include <viskores/worklet/DispatcherMapTopology.h>
// #include <viskores/worklet/ScatterPermutation.h>
// #include <viskores/worklet/WorkletMapTopology.h>

#include <memory>
#include <string>

#include "conduit.hpp"

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  conduit::Node node;
  std::string yamlContents;

  if (argc < 3)
  {
    std::cerr << "Error: expected 2 arguments.\nUsage:\n  " << argv[0]
              << " <path to yaml file> <path to fides data model>" << std::endl;
    return 1;
  }

  std::cout << "Parsing yaml file: " << argv[1] << std::endl;
  const std::string yamlPath = argv[1];
  std::ifstream in(yamlPath);
  std::ostringstream sstr;
  sstr << in.rdbuf();
  yamlContents = sstr.str();

  fides::io::DataSetReader reader(argv[2]);

  int retVal = 0;

  node.parse(yamlContents);

  std::string token = fides::io::ConduitNodeRegistry::Instance().RegisterExternal(&node);

  std::cout << "Got a token: " << token << std::endl;

  const std::unordered_map<std::string, std::string> tokens{ { "source", token } };

  reader.ReadMetaData(tokens);

  fides::metadata::MetaData selections;
  reader.ReadDataSet(tokens, selections);

  std::cout << "Unregistering the token I got: " << token << std::endl;

  fides::io::ConduitNodeRegistry::Instance().Unregister(token);

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
