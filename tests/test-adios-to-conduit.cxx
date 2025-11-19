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

#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

namespace fs = std::filesystem;

template <typename T>
void ConvertVariableToConduit(adios2::IO& io,
                              adios2::Engine& reader,
                              const std::string& varName,
                              conduit::Node& node,
                              const std::string& type)
{
  adios2::Variable<T> var = io.InquireVariable<T>(varName);
  if (!var)
  {
    return;
  }

  const std::vector<size_t> shape = var.Shape();
  auto blocksInfo = reader.BlocksInfo(var, reader.CurrentStep());

  std::vector<T> varData;

  if (blocksInfo.empty())
  {
    size_t totalSize = 1;
    for (const auto& dim : shape)
    {
      totalSize *= dim;
    }
    varData.resize(totalSize, T{});
    std::cout << "  Warning: No blocks found, using zero-initialized data" << std::endl;
  }
  else
  {
    // Read all blocks and concatenate them
    for (size_t blockIdx = 0; blockIdx < blocksInfo.size(); ++blockIdx)
    {
      var.SetBlockSelection(blockIdx);

      size_t blockSize = 1;
      for (const auto& dim : blocksInfo[blockIdx].Count)
      {
        blockSize *= dim;
      }

      std::vector<T> blockData(blockSize);
      reader.Get(var, blockData.data(), adios2::Mode::Sync);
      varData.insert(varData.end(), blockData.begin(), blockData.end());
    }
  }

  // Store in conduit node
  conduit::Node& varNode = node["variables"][varName];
  varNode["data"].set(varData);

  std::vector<int64_t> shapeVec(shape.begin(), shape.end());
  // TODO: test this, make robust. when is this swap needed?
  if (shapeVec.size() >= 3)
  {
    // swap first and third values for consistency with adios data
    int64_t temp = shapeVec[0];
    shapeVec[0] = shapeVec[2];
    shapeVec[2] = temp;
  }
  varNode["shape"].set(shapeVec);

  varNode["dtype"].set(type);

  // Print summary
  std::cout << "  shape: [";
  for (size_t i = 0; i < shapeVec.size(); ++i)
  {
    std::cout << shapeVec[i];
    if (i < shapeVec.size() - 1)
    {
      std::cout << ", ";
    }
  }
  std::cout << "]" << std::endl;
}

void ProcessVariable(adios2::IO& io,
                     adios2::Engine& reader,
                     const std::string& varName,
                     conduit::Node& node)
{
  const std::string type = io.VariableType(varName);
  std::cout << varName << " (" << type << "): ";

  // TODO: handle more types as needed
  if (type == "double")
  {
    ConvertVariableToConduit<double>(io, reader, varName, node, type);
  }
  else if (type == "float")
  {
    ConvertVariableToConduit<float>(io, reader, varName, node, type);
  }
  else if (type == "int8_t")
  {
    ConvertVariableToConduit<int8_t>(io, reader, varName, node, type);
  }
  else if (type == "int16_t")
  {
    ConvertVariableToConduit<int16_t>(io, reader, varName, node, type);
  }
  else if (type == "int32_t")
  {
    ConvertVariableToConduit<int32_t>(io, reader, varName, node, type);
  }
  else if (type == "int64_t")
  {
    ConvertVariableToConduit<int64_t>(io, reader, varName, node, type);
  }
  else if (type == "uint8_t")
  {
    ConvertVariableToConduit<uint8_t>(io, reader, varName, node, type);
  }
  else if (type == "uint16_t")
  {
    ConvertVariableToConduit<uint16_t>(io, reader, varName, node, type);
  }
  else if (type == "uint32_t")
  {
    ConvertVariableToConduit<uint32_t>(io, reader, varName, node, type);
  }
  else if (type == "uint64_t")
  {
    ConvertVariableToConduit<uint64_t>(io, reader, varName, node, type);
  }
  else
  {
    throw std::runtime_error("Unsupported variable type: " + type);
  }
}

int convert(const std::string& inputBpFile, const std::string& outputYamlFile)
{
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
      const size_t currentStep = reader.CurrentStep();
      std::cout << "\nStep " << currentStep << ":" << std::endl;

      const auto availableVariables = io.AvailableVariables();
      std::cout << "Found " << availableVariables.size() << " variables" << std::endl;

      for (const auto& varPair : availableVariables)
      {
        ProcessVariable(io, reader, varPair.first, node);
      }

      reader.EndStep();
    }

    reader.Close();

    node.save(outputYamlFile, "yaml");
    std::cout << "\nSaved to: " << outputYamlFile << std::endl;

    return 0;
  }
  catch (std::exception& e)
  {
    std::cerr << "Error: " << e.what() << std::endl;
    return 1;
  }
}

int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int retVal = 0;

  if (argc == 3)
  {
    std::string inputBpFile = argv[1];
    std::string outputYamlFile = argv[2];

    std::cout << "Reading from: " << inputBpFile << std::endl;
    std::cout << "Writing to: " << outputYamlFile << std::endl;

    retVal = convert(inputBpFile, outputYamlFile);
  }
  else if (argc == 2)
  {
    // No arguments - convert every BP file in data/ to data/conduit/
    std::string inputDir = argv[1];
    std::string outputDir = inputDir + "/conduit";

    std::cout << "Converting all BP files from " << inputDir << "/ to " << outputDir << "/"
              << std::endl;
    fs::create_directories(outputDir);

    // Find all .bp files in data/
    for (const auto& entry : fs::directory_iterator(inputDir))
    {
      if (entry.path().extension() == ".bp")
      {
        std::string inputBpFile = entry.path().string();
        std::string baseName = entry.path().stem().string(); // filename without .bp
        std::string outputYamlFile = outputDir + "/" + baseName + "-conduit.yaml";

        std::cout << "\nConverting: " << inputBpFile << " -> " << outputYamlFile << std::endl;

        int result = convert(inputBpFile, outputYamlFile);
        if (result != 0)
        {
          std::cerr << "Failed to convert " << inputBpFile << std::endl;
          retVal = result;
        }
      }
    }

    std::cout << "\nConversion complete!" << std::endl;
  }


#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
