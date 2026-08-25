//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

#include <fides/ADIOSDataSource.h>
#include <fides/Keys.h>
#include <fides/internal/Array.h>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
#include FIDES_RAPIDJSON(rapidjson/istreamwrapper.h)
// clang-format on

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{

constexpr std::size_t ExpectedBlockCount = 8;

void Check(bool condition, const std::string& message)
{
  if (!condition)
  {
    throw std::runtime_error(message);
  }
}

std::shared_ptr<rapidjson::Document> ReadJSON(const std::string& fileName)
{
  std::ifstream stream(fileName);
  Check(stream.good(), "Could not open " + fileName);

  rapidjson::IStreamWrapper input(stream);
  auto document = std::make_shared<rapidjson::Document>();
  document->ParseStream(input);
  Check(!document->HasParseError(), "Could not parse " + fileName);
  Check(document->IsObject() && document->MemberCount() == 1,
        fileName + " does not contain a single Fides data model");
  return document;
}

void CollectArrays(const rapidjson::Value& value, std::vector<const rapidjson::Value*>& arrays)
{
  if (value.IsObject())
  {
    if (value.HasMember("array_type"))
    {
      arrays.push_back(&value);
    }
    for (auto member = value.MemberBegin(); member != value.MemberEnd(); ++member)
    {
      CollectArrays(member->value, arrays);
    }
  }
  else if (value.IsArray())
  {
    for (const auto& element : value.GetArray())
    {
      CollectArrays(element, arrays);
    }
  }
}

std::string ArrayLabel(const rapidjson::Value& arrayJSON)
{
  std::ostringstream label;
  label << arrayJSON["array_type"].GetString();
  if (arrayJSON.HasMember("variable"))
  {
    label << " array for variable '" << arrayJSON["variable"].GetString() << "'";
  }
  return label.str();
}

void TestSupportedArray(fides::datamodel::Array& array,
                        const rapidjson::Value& arrayJSON,
                        const std::string& label,
                        fides::datamodel::DataSourcesType& sources)
{
  const std::unordered_map<std::string, std::string> paths;
  std::vector<std::pair<double, double>> allRanges;
  Check(array.GetBlockMinMax(paths, sources, fides::metadata::MetaData{}, allRanges),
        label + " did not provide block min/max metadata");
  Check(allRanges.size() == ExpectedBlockCount,
        label + " returned " + std::to_string(allRanges.size()) + " ranges instead of 8");

  fides::io::IsVector isVector = fides::io::IsVector::Auto;
  if (arrayJSON.HasMember("is_vector"))
  {
    const std::string value = arrayJSON["is_vector"].GetString();
    if (value == "true")
    {
      isVector = fides::io::IsVector::Yes;
    }
    else if (value == "false")
    {
      isVector = fides::io::IsVector::No;
    }
  }
  const auto& source = sources[arrayJSON["data_source"].GetString()];
  const auto blocks = source->ReadVariable(arrayJSON["variable"].GetString(),
                                           fides::metadata::MetaData{},
                                           isVector,
                                           fides::io::ReadMode::Sync);
  Check(blocks.size() == allRanges.size(), label + " metadata and data block counts differ");
  for (std::size_t blockIndex = 0; blockIndex < blocks.size(); ++blockIndex)
  {
    std::cout << "  * Block " << blockIndex << " range: [" << allRanges[blockIndex].first << ", "
              << allRanges[blockIndex].second << "]" << std::endl;
    const auto& block = blocks[blockIndex];
    const std::size_t numberOfValues =
      block.NumValues * static_cast<std::size_t>(block.NumComponents);
    Check(block.IsValid() && numberOfValues > 0, label + " contains an empty block");
    double minimum = fides::datamodel::GetRawArrayValueAs<double>(block, 0);
    double maximum = minimum;
    for (std::size_t valueIndex = 1; valueIndex < numberOfValues; ++valueIndex)
    {
      const double value = fides::datamodel::GetRawArrayValueAs<double>(block, valueIndex);
      minimum = std::min(minimum, value);
      maximum = std::max(maximum, value);
    }
    Check(allRanges[blockIndex] == std::make_pair(minimum, maximum),
          label + " returned a range that does not match its block values");
  }

  const std::vector<std::size_t> selectedBlocks{ 7, 2, 5, 0 };
  fides::metadata::MetaData selections;
  fides::metadata::Vector<std::size_t> blockSelection;
  blockSelection.Data = selectedBlocks;
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);

  std::vector<std::pair<double, double>> selectedRanges;
  Check(array.GetBlockMinMax(paths, sources, selections, selectedRanges),
        label + " did not provide selected block min/max metadata");
  Check(selectedRanges.size() == selectedBlocks.size(),
        label + " returned the wrong number of selected ranges");
  for (std::size_t i = 0; i < selectedBlocks.size(); ++i)
  {
    Check(selectedRanges[i] == allRanges[selectedBlocks[i]],
          label + " did not preserve BLOCK_SELECTION ordering");
  }

  blockSelection.Data.clear();
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);
  selectedRanges.emplace_back(-1.0, 1.0);
  Check(array.GetBlockMinMax(paths, sources, selections, selectedRanges),
        label + " rejected an empty block selection");
  Check(selectedRanges.empty(), label + " returned ranges for an empty block selection");
}

void TestUnsupportedArray(fides::datamodel::Array& array,
                          const std::string& label,
                          fides::datamodel::DataSourcesType& sources)
{
  std::cout << "  * Bounds query unsupported" << std::endl;
  std::vector<std::pair<double, double>> ranges{ { -2.0, 3.0 } };
  Check(!array.GetBlockMinMax({}, sources, fides::metadata::MetaData{}, ranges),
        label + " unexpectedly reported block min/max metadata support");
  Check(ranges.empty(), label + " returned false but did not clear ranges");
}

void TestDataModel(const std::string& fileName,
                   bool& sawBasic,
                   bool& sawUniform,
                   bool& sawCartesian)
{
  std::cout << "## Testing arrays in " << fileName << std::endl;

  auto document = ReadJSON(fileName);
  const rapidjson::Value& dataModel = document->MemberBegin()->value;
  const rapidjson::Value& sourceJSON = dataModel["data_sources"][0];

#if FIDES_USE_MPI
  auto source = std::make_shared<fides::io::ADIOSDataSource>(MPI_COMM_WORLD);
#else
  auto source = std::make_shared<fides::io::ADIOSDataSource>();
#endif
  source->Mode = fides::io::FileNameMode::Relative;
  source->FileName = sourceJSON["filename"].GetString();
  source->RelativePath = std::filesystem::path(fileName).parent_path().string() + "/";
  source->StreamingMode = false;
  source->SetSchemaDocument(document);

  fides::datamodel::DataSourcesType sources;
  sources[sourceJSON["name"].GetString()] = source;

  std::vector<const rapidjson::Value*> arrayObjects;
  CollectArrays(dataModel, arrayObjects);
  for (const rapidjson::Value* arrayJSON : arrayObjects)
  {
    const std::string arrayType = (*arrayJSON)["array_type"].GetString();
    const std::string label = ArrayLabel(*arrayJSON) + " in " + fileName;
    fides::datamodel::Array array;
    array.ProcessJSON(*arrayJSON, sources);

    std::cout << "* Checking " << ArrayLabel(*arrayJSON) << std::endl;

    if (arrayType == "basic")
    {
      sawBasic = true;
      TestSupportedArray(array, *arrayJSON, label, sources);
    }
    else if (arrayType == "uniform_point_coordinates")
    {
      sawUniform = true;
      TestUnsupportedArray(array, label, sources);
    }
    else if (arrayType == "cartesian_product")
    {
      sawCartesian = true;
      TestUnsupportedArray(array, label, sources);
    }
    else
    {
      throw std::runtime_error("Unexpected array implementation in test fixture: " + arrayType);
    }
  }

  source->Close();
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int result = 0;
  try
  {
    Check(argc == 4,
          "Expected paths to the uniform, rectilinear, and explicit 8-block data models");

    bool sawBasic = false;
    bool sawUniform = false;
    bool sawCartesian = false;
    for (int i = 1; i < argc; ++i)
    {
      TestDataModel(argv[i], sawBasic, sawUniform, sawCartesian);
    }
    Check(sawBasic && sawUniform && sawCartesian,
          "The fixtures did not exercise every applicable Array implementation");
  }
  catch (const std::exception& error)
  {
    std::cerr << error.what() << std::endl;
    result = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return result;
}
