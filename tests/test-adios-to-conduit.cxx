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

#include <adios2.h>
#include <conduit.hpp>

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

template <typename T>
void ConvertVariableToConduit(adios2::IO& io,
                              adios2::Engine& reader,
                              const std::string& varName,
                              conduit::Node& node)
{
  adios2::Variable<T> var = io.InquireVariable<T>(varName);
  if (var)
  {
    std::vector<T> varData;
    auto shape = var.Shape();

    // Calculate total size
    size_t totalSize = 1;
    for (const auto& dim : shape)
    {
      totalSize *= dim;
    }
    varData.resize(totalSize);

    reader.Get(var, varData.data());
    reader.PerformGets();

    // Store in conduit node
    conduit::Node& varNode = node["variables"][varName];
    varNode["data"].set(varData);

    // Store shape
    std::vector<int64_t> shapeVec(shape.begin(), shape.end());
    varNode["shape"].set(shapeVec);

    varNode["dtype"] = conduit::DataType::id_to_name(varNode["data"].dtype().id());

    // Print data for debugging
    std::cout << "data for variable " << varName << ":" << std::endl;
    std::cout << "  shape: [";
    for (size_t i = 0; i < shapeVec.size(); ++i)
    {
      std::cout << shapeVec[i];
      if (i < shapeVec.size() - 1)
        std::cout << ", ";
    }
    std::cout << "]" << std::endl;
    std::cout << "  dtype: " << varNode["dtype"].as_string() << std::endl;
  }
}

void ProcessVariable(adios2::IO& io,
                     adios2::Engine& reader,
                     const std::string& varName,
                     conduit::Node& node)
{
  // Get variable type and dispatch to appropriate template function
  std::string type = io.VariableType(varName);

  std::cout << "variable_name: " << varName << "\tType: " << type << std::endl;

  if (type == "double")
  {
    ConvertVariableToConduit<double>(io, reader, varName, node);
  }
  else if (type == "float")
  {
    ConvertVariableToConduit<float>(io, reader, varName, node);
  }
  else if (type == "int32_t")
  {
    ConvertVariableToConduit<int32_t>(io, reader, varName, node);
  }
  else if (type == "int64_t")
  {
    ConvertVariableToConduit<int64_t>(io, reader, varName, node);
  }
  else if (type == "uint32_t")
  {
    ConvertVariableToConduit<uint32_t>(io, reader, varName, node);
  }
  else if (type == "uint64_t")
  {
    ConvertVariableToConduit<uint64_t>(io, reader, varName, node);
  }
  else
  {
    std::cerr << "Warning: Unsupported type " << type << " for variable " << varName << std::endl;
  }
}

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int retVal = 0;

  // Default paths
  std::string inputBpFile = "data/cartesian.bp";
  std::string outputYamlFile = "data/cartesian-conduit.yaml";

  // Parse command line arguments
  if (argc >= 2)
  {
    inputBpFile = argv[1];
  }
  if (argc >= 3)
  {
    outputYamlFile = argv[2];
  }

  if (argc >= 2)
  {
    std::cout << "Reading from: " << inputBpFile << std::endl;
    std::cout << "Writing to: " << outputYamlFile << std::endl;
  }

  try
  {
    conduit::Node node;

#ifdef FIDES_USE_MPI
    adios2::ADIOS adios(MPI_COMM_WORLD);
#else
    adios2::ADIOS adios;
#endif

    adios2::IO io = adios.DeclareIO("CartesianReader");
    adios2::Engine reader = io.Open(inputBpFile, adios2::Mode::Read);

    while (reader.BeginStep() == adios2::StepStatus::OK)
    {
      size_t currentStep = reader.CurrentStep();
      std::cout << "Current step is " << currentStep << std::endl;

      // Get all available variables
      auto availableVariables = io.AvailableVariables();

      for (const auto& varPair : availableVariables)
      {
        const std::string& varName = varPair.first;
        const auto& varInfo = varPair.second;

        std::cout << "variable_name: " << varName;
        for (const auto& infoPair : varInfo)
        {
          std::cout << "\t" << infoPair.first << ": " << infoPair.second;
        }
        std::cout << std::endl;

        ProcessVariable(io, reader, varName, node);
      }

      reader.EndStep();
    }

    reader.Close();

    // Save the conduit node to YAML
    node.save(outputYamlFile, "yaml");
    std::cout << "Saved conduit node to " << outputYamlFile << std::endl;
  }
  catch (std::exception& e)
  {
    std::cerr << "Error: " << e.what() << std::endl;
    retVal = 1;
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
