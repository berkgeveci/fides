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

#include <string>
#include <unordered_map>
#include <vector>

#include <viskores/Version.h>
#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/PartitionedDataSet.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

std::string jsonString = R"(
{
  "VTK_Unstr_3": {
    "data_sources": [
      {
      "name": "source",
      "filename_mode": "input"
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

int check_reader(fides::io::DataSetReader& reader,
                 const std::unordered_map<std::string, std::string>& paths = {},
                 bool streamSteps = false)
{
  if (streamSteps)
  {
    reader.PrepareNextStep(paths);
  }

  auto metaData = reader.ReadMetaData(paths);
  int retVal = 0;
  const auto& nBlocks = metaData.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (nBlocks.NumberOfItems != 1)
  {
    std::cerr << "Error: expected 1 blocks, got " << nBlocks.NumberOfItems << std::endl;
    retVal = 1;
  }

  fides::metadata::MetaData selections;
  std::unique_ptr<fides::DataContainer> container = reader.ReadDataSet(paths, selections);
  viskores::cont::PartitionedDataSet output = fides::GetAsViskoresPDS(*container);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output blocks, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }
  return retVal;
}

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/json/dir /path/to/data/dir\n";
    return 1;
  }

  std::string jsonDir = argv[1];
  std::string dataDir = argv[2];

  // this tests the different ways of creating a DataSetReader because there
  // are several different scenarios for using Fides to read. Also generated new BP5 files
  // for this since most of our old test datasets are BP3/4

  int retVal = 0;

  /****** Case: data model in JSON file, BP engine, no streaming ******/
  std::string jsonFile = jsonDir + "/test-constructors.json";
  std::unordered_map<std::string, std::string> paths;

  //testing the json file with relative path provided in the bp file and nothing in the paths passed in
  std::cout << "****** Testing JSON file with BP engine no streaming ******" << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: data model in JSON file, BP engine, streaming ******/
  std::cout << "****** Testing JSON file with BP engine streaming ******" << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

  /****** Case: data model in JSON string, BP engine, no streaming ******/
  std::string dataFile = dataDir + "/tris-explicit-bp5-no-md.bp";
  paths["source"] = dataFile;
  std::cout << "****** Testing JSON string with BP engine no streaming ******" << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(jsonString,
                                    fides::io::DataSetReader::DataModelInput::JSONString);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonString, fides::io::DataSetReader::DataModelInput::JSONString, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }


  /****** Case: data model in JSON string, BP engine, streaming ******/
  std::cout << "****** Testing JSON string with BP engine streaming ******" << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonString, fides::io::DataSetReader::DataModelInput::JSONString, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }


  /****** Case: data model in BP file (in fides/schema), BP engine, no streaming ******/
  dataFile = dataDir + "/uniform-bp5-schema.bp";
  paths.clear();
  std::cout
    << "****** Testing BP file containing fides/schema attribute with BP engine no streaming ******"
    << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(dataFile, fides::io::DataSetReader::DataModelInput::BPFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: data model in BP file (in fides/schema), BP engine, streaming ******/
  std::cout
    << "****** Testing BP file containing fides/schema attribute with BP engine streaming ******"
    << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

  /****** Case: data model in BP file (in fides metadata), BP engine, no streaming ******/
  dataFile = dataDir + "/rectilinear-bp5-md.bp";
  paths.clear();
  paths["source"] = dataFile;
  std::cout << "****** Testing BP file containing fides metadata with BP engine no streaming ******"
            << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(dataFile, fides::io::DataSetReader::DataModelInput::BPFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: data model in BP file (in fides metadata), BP engine, streaming ******/
  std::cout << "****** Testing BP file containing fides metadata with BP engine streaming ******"
            << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

  /****** Case: testing multiple sources in json, BP engine, no streaming ******/
  jsonFile = jsonDir + "/test-constructors-sep.json";
  paths.clear();
  std::cout << "****** Testing multiple sources in json, BP engine no streaming ******"
            << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: testing multiple sources in json, BP engine, streaming ******/
  std::cout << "****** Testing multiple sources in json, BP engine streaming ******" << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      jsonFile, fides::io::DataSetReader::DataModelInput::JSONFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

  /****** Case: data model in BP file (in fides/schema) separate sources, BP engine, no streaming ******/
  dataFile = dataDir + "/tris-blocks-mesh-bp5-schema.bp";
  paths.clear();
  std::cout << "****** Testing BP file containing fides/schema attribute, separate sources with BP "
               "engine no streaming ******"
            << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(dataFile, fides::io::DataSetReader::DataModelInput::BPFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: data model in BP file (in fides/schema) separate sources, BP engine, streaming ******/
  std::cout << "****** Testing BP file containing fides/schema attribute, separate sources with BP "
               "engine streaming ******"
            << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

  /****** Case: data model in BP file (in fides/schema) separate sources, BP engine, no streaming, need paths ******/
  dataFile = dataDir + "/tris-blocks-mesh-bp5-schema-input.bp";
  paths.clear();
  paths["mesh"] = dataDir + "/tris-blocks-mesh-bp5-schema-input.bp";
  paths["fields"] = dataDir + "/tris-blocks-fields-bp5-no-md.bp";
  std::cout << "****** Testing BP file containing fides/schema attribute, separate sources with BP "
               "engine no streaming, need paths ******"
            << std::endl;
  {
    std::cout << "testing constructor 1" << std::endl;
    fides::io::DataSetReader reader(dataFile, fides::io::DataSetReader::DataModelInput::BPFile);
    retVal |= check_reader(reader, paths);
  }

  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, false /* streamSteps */);
    retVal |= check_reader(reader, paths);
  }

  /****** Case: data model in BP file (in fides/schema) separate sources, BP engine, streaming, need paths ******/
  std::cout << "****** Testing BP file containing fides/schema attribute, separate sources with BP "
               "engine streaming, need paths ******"
            << std::endl;
  {
    std::cout << "testing constructor 2" << std::endl;
    fides::io::DataSetReader reader(
      dataFile, fides::io::DataSetReader::DataModelInput::BPFile, true /* streamSteps */);
    retVal |= check_reader(reader, paths, true);
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
