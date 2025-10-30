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

  conduit::Node n;
  std::string yamlContents("{my: 'data', a: { b: { c: 'd', e: 64.0 }}}");

  if (argc >= 2)
  {
    std::cout << "Parsing yaml file: " << argv[1] << std::endl;
    const std::string yamlPath = argv[1];
    std::ifstream in(yamlPath);
    std::ostringstream sstr;
    sstr << in.rdbuf();
    yamlContents = sstr.str();
  }

  int retVal = 0;

  n.parse(yamlContents);

  std::string token = fides::io::ConduitNodeRegistry::Instance().RegisterExternal(&n);

  std::cout << "Got a token: " << token << std::endl;

  // std::shared_ptr<conduit::Node> nodePtr = fides::io::ConduitNodeRegistry::Instance().Get(token);
  // std::cout << "Got the conduit object back: " << std::endl;
  // nodePtr->print();
  // std::cout << std::endl;

  std::string jsonString = R"(
{
  "VTK_Unstr_3": {
    "data_sources": [
      {
      "type": "conduit",
      "name": "source"
      }
    ],
    "coordinate_system" : {
      "array" : {
        "array_type" : "basic",
        "data_source": "source",
        "variable" : "points",
        "static" : true
      }
    },
    "cell_set": {
      "cell_set_type" : "explicit",
       "connectivity" : {
        "array_type" : "basic",
        "data_source": "source",
        "variable" : "connectivity"
        },
       "cell_types" : {
        "array_type" : "basic",
        "data_source": "source",
        "variable" : "cell_types"
        },
       "number_of_vertices" : {
        "array_type" : "basic",
        "data_source": "source",
        "variable" : "num_verts"
        },
     "static" : true
    }
  }
})";

  fides::io::DataSetReader reader(jsonString, fides::io::DataSetReader::DataModelInput::JSONString);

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
