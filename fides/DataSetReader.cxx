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
#include <fides/DataSourceFactory.h>
#include <fides/OutputBuilder.h>
#include <fides/internal/predefined/DataModelFactory.h>
#include <fides/internal/predefined/DataModelHelperFunctions.h>
#include <fides/internal/predefined/InternalMetadataSource.h>

#include <algorithm>
#include <ios>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/document.h)
#include FIDES_RAPIDJSON(rapidjson/error/en.h)
#include FIDES_RAPIDJSON(rapidjson/filereadstream.h)
// clang-format on

#include <fides/DataSource.h>
#include <fides/Keys.h>
#include <fides/internal/AssemblyNodeName.h>
#include <fides/internal/CellGridAttribute.h>
#include <fides/internal/CellGridModel.h>
#include <fides/internal/DataSetModel.h>
#include <fides/internal/DatasetList.h>
#include <fides/internal/tack_layout/TackLayoutModel.h>

namespace fides
{
namespace io
{

namespace
{

std::string baseFileName(std::string const& path)
{
  return path.substr(path.find_last_of("/\\") + 1);
}

/// Extracts a double value from a RawArray element, regardless of the underlying type.
double GetRawArrayValueAsDouble(const fides::RawArray& raw, size_t index)
{
  switch (raw.Type)
  {
    case fides::DataType::Float64:
      return raw.GetValue<double>(index);
    case fides::DataType::Float32:
      return static_cast<double>(raw.GetValue<float>(index));
    case fides::DataType::Int8:
      return static_cast<double>(raw.GetValue<int8_t>(index));
    case fides::DataType::Int16:
      return static_cast<double>(raw.GetValue<int16_t>(index));
    case fides::DataType::Int32:
      return static_cast<double>(raw.GetValue<int32_t>(index));
    case fides::DataType::Int64:
      return static_cast<double>(raw.GetValue<int64_t>(index));
    case fides::DataType::UInt8:
      return static_cast<double>(raw.GetValue<uint8_t>(index));
    case fides::DataType::UInt16:
      return static_cast<double>(raw.GetValue<uint16_t>(index));
    case fides::DataType::UInt32:
      return static_cast<double>(raw.GetValue<uint32_t>(index));
    case fides::DataType::UInt64:
      return static_cast<double>(raw.GetValue<uint64_t>(index));
    default:
      throw std::runtime_error("GetRawArrayValueAsDouble: unknown type");
  }
}

/// Copies a RawArray to a vector<double>, converting from the underlying type.
void CopyRawArrayToDoubleVector(const fides::RawArray& raw, std::vector<double>& out)
{
  out.resize(raw.NumValues);
  for (size_t i = 0; i < raw.NumValues; i++)
  {
    out[i] = GetRawArrayValueAsDouble(raw, i);
  }
}

} // end anon namespace

using DataSourceType = fides::io::DataSource;
using DataSourcesType = std::unordered_map<std::string, std::shared_ptr<DataSourceType>>;

class DataSetReader::DataSetReaderImpl
{
public:
  /// One schema-declared dataset. A legacy single-dataset schema yields
  /// one entry with an empty Name; a `datasets[]` schema yields one entry
  /// per child, Name doubling as the ADIOS variable group prefix and the
  /// DATASET_SELECTION key.
  struct DatasetEntry
  {
    std::string Name;
    std::shared_ptr<fides::datamodel::DataObjectModel> Model;
    /// The body's JSON when it is not the schema's own (a group's expanded
    /// template, an entry from the data), kept alive with the model.
    std::shared_ptr<rapidjson::Document> Body;
  };

  /// A `datasets` entry of the schema: one dataset, or a group whose names
  /// are in the data (`{name, names, each}`), expanded when the data is read.
  struct DatasetSpec
  {
    DatasetEntry Fixed;
    bool IsGroup = false;
    std::string GroupName;
    std::string Where;
    std::shared_ptr<rapidjson::Document> Names;
    std::shared_ptr<rapidjson::Document> Each;
    /// The group's datasets by name, kept from read to read.
    std::map<std::string, DatasetEntry> Members;
  };

  DataSetReaderImpl(const std::string& dataModel,
                    DataModelInput inputType,
                    bool streamSteps,
                    const Params& params,
                    bool createSharedPoints)
    : StreamingMode(streamSteps)
  {
#if FIDES_USE_MPI
    this->Comm = MPI_COMM_NULL;
#endif
    this->SetupReader(dataModel, inputType, params, createSharedPoints);
  }

#if FIDES_USE_MPI
  DataSetReaderImpl(const std::string& dataModel,
                    DataModelInput inputType,
                    bool streamSteps,
                    MPI_Comm comm,
                    const Params& params,
                    bool createSharedPoints)
    : StreamingMode(streamSteps)
  {
    this->Comm = comm;
    this->SetupReader(dataModel, inputType, params, createSharedPoints);
  }
#endif

  virtual ~DataSetReaderImpl() { this->Cleanup(); }

  void SetupReader(const std::string& dataModel,
                   DataModelInput inputType,
                   const Params& params,
                   bool createSharedPoints)
  {
    this->Cleanup();
    if (inputType == DataModelInput::BPFile)
    {
      this->ADIOSStreamSetup(dataModel, params);
      // due to BP5 (also applies to SST), we have to make sure
      // that we call BeginStep on this source before we can try
      // to read the metadata from it. This only applies when
      // we're using the streaming mode instead of random access.
      if (this->StreamingMode)
      {
        this->InternalSourceBeginStep();
      }
      this->ParseDataModel();
    }
    else
    {
      this->DataModelDocument = std::make_shared<rapidjson::Document>(
        DataSetReaderImpl::GetJSONDocument(dataModel, inputType));
      DataSetReaderImpl::ParsingChecks(*this->DataModelDocument, dataModel, inputType);
      this->ReadJSON(*this->DataModelDocument);
    }
    std::string relativePath;
    if (inputType != DataModelInput::JSONString)
    {
      size_t pos = dataModel.find_last_of("\\/");
      if (pos != std::string::npos)
      {
        relativePath = dataModel.substr(0, pos + 1);
      }
      else
      {
        relativePath = "./";
      }
    }
    for (const auto& it : this->DataSources)
    {
      ADIOSDataSource* adiosSrc = dynamic_cast<ADIOSDataSource*>(it.second.get());
      if (adiosSrc)
      {
        // Only ADIOSDataSource supports CreateSharedPoints / StreamingMode
        adiosSrc->CreateSharedPoints = createSharedPoints;
        adiosSrc->RelativePath = relativePath;
        // Propagate the reader's streaming choice. ADIOSDataSource defaults
        // StreamingMode=true, but the reader's streamSteps argument is the
        // ground truth; downstream code (any path that opens a source) must
        // see the right mode from the start, not after a per-method override.
        adiosSrc->StreamingMode = this->StreamingMode;
      }
    }

    this->SetDataSourceParameters(params);
  }

  void ADIOSStreamSetup(const std::string& filename, const Params& params)
  {
    // need to check here for which engine is being used, but at this point we don't
    // actually know which source name maps to the adios file we're opening (unless there's
    // only one source).
    // Because of this, we need to set some conditions. At least for now, we need to limit
    // to a single SST source (but there can be a BP source with it as well).
    // Also in the case of multiple sources where one is SST, we require that the JSON be provided
    // in the BP file.
    std::string engineType = "BPFile";
    if (params.size() == 1)
    {
      const auto& source = params.begin()->second;
      for (const auto& param : source)
      {
        if (param.first == "engine_type" && param.second == "SST")
        {
          engineType = "SST";
        }
      }
    }
    else if (params.size() > 1)
    {
      int numSST = 0;
      for (const auto& source : params)
      {
        for (const auto& param : source.second)
        {
          if (param.first == "engine_type" && param.second == "SST")
          {
            numSST++;
          }
        }
      }

      if (numSST > 1)
      {
        throw std::runtime_error("Currently only one SST source is allowed.");
      }
    }

    // when the filename is an ADIOS file/stream
    // we need to create a temporary holder for this initial data source so we can open it
    // and read the fides/schema attribute or other fides metadata from it.
    // once we've processed the json, then we can set this source to the actual data source
    // and get rid of this temporary holder for it. Note that it will still be the same
    // DataSource object, because in cases like SST, we don't want to have to open another reader.
#if FIDES_USE_MPI
    this->InternalSource = std::make_shared<fides::io::ADIOSDataSource>(this->Comm);
#else
    this->InternalSource = std::make_shared<fides::io::ADIOSDataSource>();
#endif
    this->InternalSource->Mode = fides::io::FileNameMode::Input;
    this->InternalSource->FileName = filename;
    this->InternalSource->StreamingMode = this->StreamingMode;
    this->InternalSource->SetEngineType(engineType);
    this->InternalSource->OpenSource(filename);
  }

  // Only used when we are loading JSON/metadata from an adios stream/file
  void ParseDataModel()
  {
    // check first for fides/schema and use that if it exists
    if (this->InternalSource->GetAttributeType("fides/schema") == "string")
    {
      auto schema = this->InternalSource->ReadAttribute<std::string>("fides/schema");
      if (!schema.empty())
      {
        this->DataModelDocument = std::make_shared<rapidjson::Document>(
          DataSetReaderImpl::GetJSONDocument(schema[0], DataModelInput::JSONString));
        DataSetReaderImpl::ParsingChecks(
          *this->DataModelDocument, schema[0], DataModelInput::JSONString);
        this->ReadJSON(*this->DataModelDocument);
        this->UpdateDataSources();
        return;
      }
    }

    // fides/schema didn't exist, so see if we can find the fides metadata
    // in this case the bp file passed in becomes our MetadataSource
    // which is used to select a predefined data model
    this->MetadataSource.reset(new fides::predefined::InternalMetadataSource(this->InternalSource));
    auto dm = predefined::DataModelFactory::GetInstance().CreateDataModel(this->MetadataSource);
    this->ReadJSON(dm->GetDOM());
    this->UpdateDataSources();
  }

  void UpdateDataSources()
  {
    // we have InternalSource which is the source we opened to read the json, now we need to
    // reconcile it with a source in DataSources. In the case of BP files, this isn't really that
    // important, because we could open the file multiple times, but for other engines, we want to
    // ensure we only open it once.
    // Note: we have been supporting the case where the passed in BP file only contains the schema or
    // metadata (for example, see the xgc test). So we may not necessarily match up InternalSource
    // with one of the DataSources, but that's not an issue since we won't need to read any other data
    // from that file.
    if (!this->InternalSource)
    {
      return;
    }

    // the file that contains the json can use relative or input for filename_mode
    int numInputFiles = 0;
    std::string tmpName;
    for (auto& ds : this->DataSources)
    {
      ADIOSDataSource* source = dynamic_cast<ADIOSDataSource*>(ds.second.get());

      if (source == nullptr)
      {
        throw std::runtime_error("Metadata can only be provided by an ADIOS data source");
      }

      if (source->Mode == FileNameMode::Input)
      {
        numInputFiles++;
        if (numInputFiles > 1)
        {
          tmpName.clear();
          continue;
        }
        tmpName = ds.first;
      }
      else
      {
        auto internalName = baseFileName(this->InternalSource->FileName);
        auto sourceName = baseFileName(source->FileName);
        if (internalName == sourceName)
        {
          this->DataSources[ds.first] = this->InternalSource;
          this->InternalSource = nullptr;
        }
      }
    }

    if (!tmpName.empty() and this->InternalSource)
    {
      this->DataSources[tmpName] = this->InternalSource;
      this->InternalSource = nullptr;
    }
  }

  void Cleanup()
  {
    this->DataSources.clear();
    this->Datasets.clear();
  }

  static rapidjson::Document GetJSONDocument(const std::string& dataModel, DataModelInput inputType)
  {
    rapidjson::Document d;
    if (inputType == DataModelInput::JSONFile)
    {
      FILE* fp = std::fopen(dataModel.c_str(), "rb");
      if (!fp)
      {
        throw std::ios_base::failure("Unable to open metadata file; does '" + dataModel +
                                     "' exist?");
      }
      std::vector<char> buffer(65536);
      rapidjson::FileReadStream is(fp, buffer.data(), buffer.size());
      d.ParseStream(is);
      std::fclose(fp);
    }
    else if (inputType == DataModelInput::JSONString)
    {
      rapidjson::StringStream s(dataModel.c_str());
      d.ParseStream(s);
    }
    else
    {
      throw std::runtime_error(
        "DataModelInput should be either Filename or String containing JSON");
    }
    return d;
  }

  void SetDataSourceParameters(const Params& params)
  {
    for (const auto& p : params)
    {
      this->SetDataSourceParameters(p.first, p.second);
    }
  }

  void SetDataSourceParameters(const std::string& source, const DataSourceParams& params)
  {
    auto it = this->DataSources.find(source);
    if (it == this->DataSources.end())
    {
      throw std::runtime_error("Source name was not found in DataSources.");
    }
    auto& ds = *(it->second);
    ds.SetDataSourceParameters(params);
  }

  void SetDataSourceIO(const std::string& source, void* io)
  {
    auto it = this->DataSources.find(source);
    if (it == this->DataSources.end())
    {
      throw std::runtime_error("Source name was not found in DataSources.");
    }
    ADIOSDataSource* adiosSrc = dynamic_cast<ADIOSDataSource*>(it->second.get());
    if (!adiosSrc)
    {
      std::cerr << "Ignoring SetDataSourceIO() call for non-ADIOS data source " << it->first
                << std::endl;
      return;
    }
    adiosSrc->SetDataSourceIO(io);
  }

  void SetDataSourceIO(const std::string& source, const std::string& io)
  {
    auto it = this->DataSources.find(source);
    if (it == this->DataSources.end())
    {
      throw std::runtime_error("Source name was not found in DataSources.");
    }
    ADIOSDataSource* adiosSrc = dynamic_cast<ADIOSDataSource*>(it->second.get());
    if (!adiosSrc)
    {
      std::cerr << "Ignoring SetDataSourceIO() call for non-ADIOS data source " << it->first
                << std::endl;
      return;
    }
    adiosSrc->SetDataSourceIO(io);
  }

  template <typename ValueType>
  void ProcessDataSources(const ValueType& dataSources)
  {
    for (auto& dataSource : dataSources)
    {
      if (!dataSource.IsObject())
      {
        throw std::runtime_error("data_sources must contain data_source objects.");
      }
      if (!dataSource.GetObject().HasMember("name"))
      {
        throw std::runtime_error("data_source objects must have name.");
      }
      std::string name = dataSource.GetObject()["name"].GetString();
      if (name.empty())
      {
        throw std::runtime_error("data_source name must be a non-empty string.");
      }
      std::string type = "adios";
      if (dataSource.GetObject().HasMember("type"))
      {
        type = dataSource.GetObject()["type"].GetString();
      }
#if FIDES_USE_MPI
      std::shared_ptr<DataSourceType> source = fides::io::MakeDataSource(type, this->Comm);
#else
      std::shared_ptr<DataSourceType> source = fides::io::MakeDataSource(type);
#endif
      source->SetSchemaDocument(this->DataModelDocument);
      if (type == "adios")
      {
        ADIOSDataSource* ads = dynamic_cast<ADIOSDataSource*>(source.get());

        if (ads == nullptr)
        {
          throw std::logic_error("Internal error: Factory failed to return ADIOSDataSource");
        }

        if (!dataSource.GetObject().HasMember("filename_mode"))
        {
          throw std::runtime_error("ADIOS data_source objects must have filename_mode.");
        }
        std::string filename_mode = dataSource.GetObject()["filename_mode"].GetString();
        if (filename_mode.empty())
        {
          throw std::runtime_error("ADIOS data_source objects must have non-empty filename_mode.");
        }
        if (filename_mode == "input")
        {
          ads->Mode = fides::io::FileNameMode::Input;
        }
        else if (filename_mode == "relative")
        {
          ads->Mode = fides::io::FileNameMode::Relative;
          if (!dataSource.GetObject().HasMember("filename"))
          {
            throw std::runtime_error("data_source objects must have filename.");
          }
          ads->FileName = dataSource.GetObject()["filename"].GetString();
        }
        else
        {
          throw std::runtime_error("data_source filename_mode must be input or relative.");
        }
      }

      this->DataSources[name] = source;
    }
  }

  size_t GetNumberOfSteps(const std::unordered_map<std::string, std::string>& paths)
  {
    if (this->StepSource.empty())
    {
      return this->GetCellGridNumberOfSteps(paths);
    }
    auto sourceIter = this->DataSources.find(this->StepSource);
    if (sourceIter == this->DataSources.end())
    {
      return 0;
    }
    return sourceIter->second->GetNumberOfSteps();
  }

  /// A cell-grid schema has no step_information unless the file has time
  /// values; its steps are those of the cell grid's data source. Returns 0
  /// when there is no cell grid or it has no data source. A source that
  /// cannot be opened throws, as it does when the cell grid is read.
  size_t GetCellGridNumberOfSteps(const std::unordered_map<std::string, std::string>& paths)
  {
    for (const auto& ds : this->Datasets)
    {
      auto* cellGrid = dynamic_cast<fides::datamodel::CellGridModel*>(ds.Model.get());
      if (!cellGrid || cellGrid->Attributes.empty())
      {
        continue;
      }
      const std::string& sourceName = cellGrid->Attributes.front()->DataSourceName;
      auto sourceIter = this->DataSources.find(sourceName);
      if (sourceIter == this->DataSources.end() || !sourceIter->second)
      {
        return 0;
      }
      sourceIter->second->OpenSource(paths, sourceName);
      return sourceIter->second->GetNumberOfSteps();
    }
    return 0;
  }

  void ProcessStepInformation(const rapidjson::Value& sinf)
  {
    if (!sinf.IsObject())
    {
      throw std::runtime_error("step_information needs to be an object.");
    }
    auto sInf = sinf.GetObject();
    if (!sInf.HasMember("data_source"))
    {
      throw std::runtime_error("step_information needs a data_source.");
    }
    this->StepSource = sInf["data_source"].GetString();
    if (sInf.HasMember("variable"))
    {
      this->TimeVariable = sInf["variable"].GetString();
    }
  }

  static void ParsingChecks(rapidjson::Document& document,
                            const std::string& fileName,
                            DataModelInput inputType)
  {
    std::string nameStr;
    if (inputType == DataModelInput::JSONFile)
    {
      nameStr = fileName;
    }
    else if (inputType == DataModelInput::JSONString)
    {
      nameStr = "the passed string";
    }

    if (document.HasParseError())
    {
      throw std::logic_error("Unable to parse " + nameStr + " as a json file. Error: " +
                             rapidjson::GetParseError_En(document.GetParseError()));
    }
    if (!document.IsObject())
    {
      throw std::logic_error("Unable to parse '" + nameStr + "' as a json file; is it valid json?");
    }

    auto m = document.GetObject().begin();
    if (m == document.GetObject().end())
    {
      throw std::logic_error("There is no data in '" + nameStr +
                             "'; there is nothing that can be achieved with this file/string.");
    }
    if (!m->value.IsObject())
    {
      throw std::logic_error("Unable to create a sensible object from '" + nameStr +
                             "'; aborting.");
    }
  }

  /// True when the schema declared a `datasets[]` block (multi-dataset
  /// PDC). More than one entry, or one entry with a non-empty name.
  bool IsMultiDataset() const
  {
    return this->HasDatasets || this->Datasets.size() > 1 ||
      (this->Datasets.size() == 1 && !this->Datasets.front().Name.empty());
  }

  /// The first/primary model — the single model for legacy schemas, or
  /// the first dataset of a `datasets[]` schema (used for whole-schema
  /// queries like step/time that are shared across PDC peers).
  fides::datamodel::DataObjectModel& PrimaryModel() const
  {
    if (this->Datasets.empty())
    {
      throw std::runtime_error("The schema's datasets are described in the data, and the data "
                               "lists none.");
    }
    return *this->Datasets.front().Model;
  }

  /// One dataset from its `datasets` entry (`{name, data_set}`, or the body
  /// beside the name); \c keep holds the JSON the entry lives in.
  DatasetEntry MakeEntry(const std::string& name,
                         const rapidjson::Value& entry,
                         std::shared_ptr<rapidjson::Document> keep)
  {
    const rapidjson::Value* body = &entry;
    if (entry.IsObject() && entry.HasMember("data_set"))
    {
      body = &entry["data_set"];
    }
    else if (entry.IsObject() && entry.HasMember("cell_grid"))
    {
      body = &entry["cell_grid"];
    }
    if (!body->IsObject())
    {
      throw std::runtime_error("Dataset '" + name + "' has no body (data_set).");
    }
    // PDC peers share one step axis; reject a per-dataset
    // step_information that would silently disagree with the
    // top-level StepSource.
    if (body->HasMember("step_information") ||
        (entry.IsObject() && entry.HasMember("step_information")))
    {
      throw std::runtime_error(
        "step_information must be at the schema top level, not inside dataset '" + name +
        "'. PDC peers share a single step axis; move it next to 'datasets'.");
    }
    auto model = this->BuildModelFor(*body);
    model->ProcessJSON(*body, this->DataSources);
    return { name, std::move(model), std::move(keep) };
  }

  /// What a pointer in the schema (`{"attribute": path}`, an optional
  /// `data_source`, else the first) points to.
  void LoadPointer(const rapidjson::Value& pointer,
                   const std::unordered_map<std::string, std::string>& paths,
                   conduit::Node& out,
                   const std::string& where)
  {
    const std::string source =
      pointer.HasMember("data_source") ? pointer["data_source"].GetString() : this->FirstSourceName;
    auto it = this->DataSources.find(source);
    if (it == this->DataSources.end() || !it->second)
    {
      throw std::runtime_error(where + ": unknown data source '" + source + "'.");
    }
    it->second->OpenSource(paths, source);
    const std::string path = pointer["attribute"].GetString();
    if (!it->second->ReadAttributeTree(path, out))
    {
      throw std::runtime_error(where + ": the data source '" + source + "' has no attribute '" +
                               path + "', which the schema points to.");
    }
  }

  /// Makes the list of datasets for this read when some are described in
  /// the data: a group's names, or the entries themselves. A dataset that
  /// stays keeps its model (and what the model keeps, such as static arrays).
  void ResolveDatasets(const std::unordered_map<std::string, std::string>& paths)
  {
    if (!this->DatasetsFromData)
    {
      return;
    }
    std::vector<DatasetEntry> resolved;
    this->GroupMembers.clear();
    if (this->DatasetsPointer)
    {
      conduit::Node tree;
      this->LoadPointer(*this->DatasetsPointer, paths, tree, "datasets");
      auto json = fides::datamodel::datasets::ToJson(tree);
      std::vector<std::pair<std::string, const rapidjson::Value*>> entries;
      if (json->IsArray())
      {
        for (const auto& entry : json->GetArray())
        {
          if (!entry.IsObject() || !entry.HasMember("name") || !entry["name"].IsString())
          {
            throw std::runtime_error("datasets: each entry in the data needs a 'name'.");
          }
          entries.emplace_back(entry["name"].GetString(), &entry);
        }
      }
      else if (json->IsObject())
      {
        for (auto it = json->MemberBegin(); it != json->MemberEnd(); ++it)
        {
          entries.emplace_back(it->name.GetString(), &it->value);
        }
      }
      else
      {
        throw std::runtime_error("datasets: the data's entries must be a list or an object.");
      }
      std::map<std::string, DatasetEntry> kept;
      for (const auto& [name, entry] : entries)
      {
        // An entry whose description is unchanged keeps its model.
        auto own = fides::datamodel::datasets::Expand(*entry, name);
        auto previous = this->DataEntries.find(name);
        const bool same = previous != this->DataEntries.end() &&
          static_cast<const rapidjson::Value&>(*previous->second.Body) ==
            static_cast<const rapidjson::Value&>(*own);
        kept[name] = same ? previous->second : this->MakeEntry(name, *own, own);
        resolved.push_back(kept[name]);
      }
      this->DataEntries = std::move(kept);
    }
    else
    {
      for (auto& spec : this->DatasetSpecs)
      {
        if (!spec.IsGroup)
        {
          resolved.push_back(spec.Fixed);
          continue;
        }
        std::vector<std::string> names;
        if (fides::datamodel::datasets::IsPointer(*spec.Names))
        {
          conduit::Node tree;
          this->LoadPointer(*spec.Names, paths, tree, spec.Where + "/names");
          names = fides::datamodel::datasets::NamesOf(tree, spec.Where + "/names");
        }
        else
        {
          names = fides::datamodel::datasets::NamesOf(*spec.Names, spec.Where + "/names");
        }
        std::map<std::string, DatasetEntry> members;
        for (const auto& name : names)
        {
          auto previous = spec.Members.find(name);
          if (previous != spec.Members.end())
          {
            members[name] = previous->second;
          }
          else
          {
            auto body = fides::datamodel::datasets::Expand(*spec.Each, name);
            members[name] = this->MakeEntry(name, *body, body);
          }
          resolved.push_back(members[name]);
          if (!spec.GroupName.empty())
          {
            this->GroupMembers[spec.GroupName].push_back(name);
          }
        }
        spec.Members = std::move(members);
      }
    }
    std::set<std::string> seen;
    this->DataSetNames.clear();
    for (const auto& entry : resolved)
    {
      if (entry.Name.empty())
      {
        throw std::runtime_error("datasets: a dataset in the data has an empty name.");
      }
      if (!seen.insert(entry.Name).second)
      {
        throw std::runtime_error("datasets: '" + entry.Name +
                                 "' is listed twice (in the schema or the data).");
      }
      this->DataSetNames.push_back(entry.Name);
    }
    this->Datasets = std::move(resolved);
  }



  /// Build a model for a schema body, by its members: `cell_attributes` →
  /// CellGridModel; `coordinate_system` → DataSetModel; `geometry`, `cells`
  /// and `fields` → TackLayoutModel (docs/dev/tack-layout.md). Works for
  /// legacy bodies and `datasets[]` entry bodies alike.
  std::unique_ptr<fides::datamodel::DataObjectModel> BuildModelFor(const rapidjson::Value& obj)
  {
    const bool hasCellAttributes = obj.HasMember("cell_attributes");
    const bool hasCoordinateSystem = obj.HasMember("coordinate_system");
    if (hasCellAttributes && hasCoordinateSystem)
    {
      throw std::runtime_error("Schema contains both 'cell_attributes' and "
                               "'coordinate_system' — model type is ambiguous.");
    }
    if (hasCellAttributes)
    {
      return std::make_unique<fides::datamodel::CellGridModel>();
    }
    if (hasCoordinateSystem)
    {
      return std::make_unique<fides::datamodel::DataSetModel>();
    }
    if (obj.HasMember("geometry") || obj.HasMember("cells"))
    {
      return std::make_unique<fides::datamodel::TackLayoutModel>();
    }
    throw std::runtime_error(
      "Schema body must contain 'cell_attributes' (cell_grid model), "
      "'coordinate_system' (dataset model), or 'geometry', 'cells' and 'fields' "
      "(tack layout). Predefined data models (uniform, "
      "rectilinear, unstructured, unstructured_single, xgc, gtc) are activated by "
      "the Fides_Data_Model ADIOS attribute on a .bp file, not by JSON, and are "
      "not currently supported inside a datasets[] collection; expand them into "
      "the full coordinate_system + cell_set + fields body or use a single-dataset "
      "schema instead.");
  }

  /// One node of the schema's assembly tree. \c Datasets holds leaf
  /// references to collection items by name; several children of the root
  /// are independent hierarchies over the same item set.
  struct AssemblyNode
  {
    std::string Name;
    std::vector<AssemblyNode> Children;
    std::vector<std::string> Datasets;
  };

  /// Convert an AssemblyNode tree into the IR's /assembly/ layout
  /// ({name, children[], datasets[]}).
  static void AssemblyToConduit(const AssemblyNode& in, conduit::Node& out)
  {
    out["name"] = in.Name;
    if (!in.Datasets.empty())
    {
      conduit::Node& datasets = out["datasets"];
      for (const auto& name : in.Datasets)
      {
        datasets.append() = name;
      }
    }
    if (!in.Children.empty())
    {
      conduit::Node& children = out["children"];
      for (const auto& child : in.Children)
      {
        AssemblyToConduit(child, children.append());
      }
    }
  }

  /// The assembly for this read: a leaf naming a group lists its datasets;
  /// with the entries in the data, the leaves are checked here.
  void ExpandAssembly(const AssemblyNode& in, AssemblyNode& out) const
  {
    out.Name = in.Name;
    for (const auto& name : in.Datasets)
    {
      auto group = this->GroupMembers.find(name);
      if (group != this->GroupMembers.end())
      {
        out.Datasets.insert(out.Datasets.end(), group->second.begin(), group->second.end());
        continue;
      }
      if (std::find(this->DataSetNames.begin(), this->DataSetNames.end(), name) ==
          this->DataSetNames.end())
      {
        if (this->GroupNames.count(name) > 0)
        {
          continue; // a group without datasets in this run
        }
        throw std::runtime_error("Schema 'assembly' references unknown dataset '" + name + "'.");
      }
      out.Datasets.push_back(name);
    }
    for (const auto& child : in.Children)
    {
      out.Children.emplace_back();
      this->ExpandAssembly(child, out.Children.back());
    }
  }

  /// Recursively translate the JSON assembly tree into an AssemblyNode,
  /// validating every leaf `datasets` reference against the declared
  /// dataset names.
  void ParseAssemblyTree(const rapidjson::Value& json,
                         AssemblyNode& out,
                         const std::set<std::string>& declaredNames,
                         bool check = true)
  {
    if (!json.IsObject())
    {
      throw std::runtime_error("Schema 'assembly' node must be an object.");
    }
    if (json.HasMember("name"))
    {
      if (!json["name"].IsString())
      {
        throw std::runtime_error("Schema 'assembly' node 'name' must be a string.");
      }
      out.Name = json["name"].GetString();
      if (!IsValidAssemblyNodeName(out.Name))
      {
        throw std::runtime_error(
          "Schema 'assembly' node name '" + out.Name +
          "' is not a valid vtkDataAssembly node name. Names must start with a "
          "letter or underscore; subsequent characters may be letters, digits, "
          "underscores, hyphens, or periods; and the name \"dataset\" is reserved "
          "by VTK.");
      }
      if (out.Name == fides::kAutoNamesAssemblySubtree)
      {
        throw std::runtime_error(
          "Schema 'assembly' node name '" + out.Name +
          "' is reserved by Fides for the reader-synthesized auto-names subtree.");
      }
    }
    if (json.HasMember("datasets"))
    {
      if (!json["datasets"].IsArray())
      {
        throw std::runtime_error(
          "Schema 'assembly' node 'datasets' must be an array of dataset name strings.");
      }
      std::set<std::string> seenHere;
      for (const auto& ds : json["datasets"].GetArray())
      {
        if (!ds.IsString())
        {
          throw std::runtime_error("Schema 'assembly' 'datasets' entries must be strings.");
        }
        std::string name = ds.GetString();
        if (check && declaredNames.count(name) == 0)
        {
          throw std::runtime_error("Schema 'assembly' references unknown dataset '" + name +
                                   "'. Every name in a leaf 'datasets' list must match a "
                                   "schema-declared datasets[].name.");
        }
        if (!seenHere.insert(name).second)
        {
          throw std::runtime_error("Schema 'assembly' leaf lists dataset '" + name +
                                   "' twice. Each name may appear at most once per leaf.");
        }
        out.Datasets.push_back(name);
      }
    }
    if (json.HasMember("children"))
    {
      if (!json["children"].IsArray())
      {
        throw std::runtime_error("Schema 'assembly' 'children' must be an array.");
      }
      for (const auto& child : json["children"].GetArray())
      {
        out.Children.emplace_back();
        this->ParseAssemblyTree(child, out.Children.back(), declaredNames, check);
      }
    }
  }

  void ReadJSON(rapidjson::Document& document)
  {
    // Fides schemas are wrapped in a single, arbitrary root key (its name
    // identifies the data model but is otherwise ignored). Picking the
    // schema body via .begin() would silently consume the textually-first
    // member if a sibling were ever introduced, so insist on the
    // single-key invariant up front.
    if (document.GetObject().MemberCount() != 1)
    {
      throw std::runtime_error(
        "Fides schema must contain exactly one top-level key wrapping the schema body (got " +
        std::to_string(document.GetObject().MemberCount()) + ").");
    }
    auto m = document.GetObject().begin();
    const rapidjson::Value& obj = m->value;

    if (!obj.HasMember("data_sources"))
    {
      throw std::runtime_error("Missing data_sources member.");
    }
    this->ProcessDataSources(obj["data_sources"].GetArray());

    this->Datasets.clear();
    this->DataSetNames.clear();
    this->DatasetSpecs.clear();
    this->DataEntries.clear();
    this->GroupMembers.clear();
    this->GroupNames.clear();
    this->DatasetsPointer.reset();
    this->DatasetsFromData = false;
    this->HasDatasets = obj.HasMember("datasets");
    this->FirstSourceName.clear();
    const auto& sourcesJson = obj["data_sources"];
    if (sourcesJson.IsArray() && !sourcesJson.Empty() && sourcesJson[0].IsObject() &&
        sourcesJson[0].HasMember("name") && sourcesJson[0]["name"].IsString())
    {
      this->FirstSourceName = sourcesJson[0]["name"].GetString();
    }

    if (obj.HasMember("datasets"))
    {
      // Multi-dataset (PDC) schema: `datasets` lists named entries, each
      // carrying its own `data_set` / `cell_grid` body (inline or wrapped).
      // Name doubles as the ADIOS group prefix and the DATASET_SELECTION key.
      // An entry {name, names, each} is a group of datasets whose names are
      // in the data, `each` their entry with {dataset} for the name; and
      // `datasets` may be a pointer to the entries in the data. Those are
      // made when the data is read (ResolveDatasets).
      const auto& datasets = obj["datasets"];
      if (fides::datamodel::datasets::IsPointer(datasets))
      {
        this->DatasetsPointer = std::make_shared<rapidjson::Document>();
        this->DatasetsPointer->CopyFrom(datasets, this->DatasetsPointer->GetAllocator());
        this->DatasetsFromData = true;
      }
      else
      {
        std::vector<const rapidjson::Value*> items;
        if (datasets.IsArray())
        {
          for (const auto& entry : datasets.GetArray())
          {
            items.push_back(&entry);
          }
        }
        else if (datasets.IsObject() && datasets.HasMember("names"))
        {
          items.push_back(&datasets);
        }
        else
        {
          throw std::runtime_error("Schema 'datasets' member must be an array, a group "
                                   "({names, each}) or a pointer into the data.");
        }
        std::set<std::string> seenNames;
        for (size_t i = 0; i < items.size(); ++i)
        {
          const auto& entry = *items[i];
          const std::string where = "datasets/" + std::to_string(i);
          if (entry.IsObject() && entry.HasMember("names"))
          {
            DatasetSpec spec;
            spec.IsGroup = true;
            spec.Where = where;
            for (auto it = entry.MemberBegin(); it != entry.MemberEnd(); ++it)
            {
              const std::string key = it->name.GetString();
              if (key != "name" && key != "names" && key != "each")
              {
                throw std::runtime_error(where + ": a group has 'name', 'names' and 'each'; '" +
                                         key + "' is not one of them.");
              }
            }
            if (entry.HasMember("name"))
            {
              if (!entry["name"].IsString() || entry["name"].GetStringLength() == 0)
              {
                throw std::runtime_error(where + ": a group's 'name' is a non-empty string.");
              }
              spec.GroupName = entry["name"].GetString();
              if (!seenNames.insert(spec.GroupName).second)
              {
                throw std::runtime_error("Schema 'datasets' lists name '" + spec.GroupName +
                                         "' twice. Each entry must have a unique name.");
              }
              this->GroupNames.insert(spec.GroupName);
            }
            if (!entry.HasMember("each") || !entry["each"].IsObject())
            {
              throw std::runtime_error(where + ": a group needs 'each', its datasets' entry.");
            }
            spec.Names = std::make_shared<rapidjson::Document>();
            spec.Names->CopyFrom(entry["names"], spec.Names->GetAllocator());
            spec.Each = std::make_shared<rapidjson::Document>();
            spec.Each->CopyFrom(entry["each"], spec.Each->GetAllocator());
            this->DatasetSpecs.push_back(std::move(spec));
            this->DatasetsFromData = true;
            continue;
          }
          if (!entry.IsObject() || !entry.HasMember("name"))
          {
            throw std::runtime_error("Schema 'datasets' entry " + std::to_string(i) +
                                     " missing 'name'.");
          }
          // A dataset name is a plain label (and the ADIOS group prefix of
          // its variables): any non-empty string. VTK's node-name rule applies
          // to assembly nodes only; the VTK builder makes a node name for each
          // dataset itself.
          if (!entry["name"].IsString() || entry["name"].GetStringLength() == 0)
          {
            throw std::runtime_error("Schema 'datasets' entry " + std::to_string(i) +
                                     " must have a non-empty string 'name'.");
          }
          const std::string name = entry["name"].GetString();
          if (!seenNames.insert(name).second)
          {
            throw std::runtime_error("Schema 'datasets' lists name '" + name +
                                     "' twice. Each entry must have a unique name.");
          }
          DatasetSpec spec;
          spec.Fixed = this->MakeEntry(name, entry, nullptr);
          this->Datasets.push_back(spec.Fixed);
          this->DataSetNames.push_back(name);
          this->DatasetSpecs.push_back(std::move(spec));
        }
      }
    }
    else
    {
      // Legacy single-dataset schema: the whole body IS the model body;
      // one nameless entry.
      auto model = this->BuildModelFor(obj);
      model->ProcessJSON(obj, this->DataSources);
      this->Datasets.push_back({ std::string{}, std::move(model), nullptr });
    }

    if (obj.HasMember("step_information"))
    {
      this->ProcessStepInformation(obj["step_information"]);
    }

    // Optional top-level assembly (multi-dataset only). Name-referenced;
    // validated against declared dataset names so typos fail at parse.
    this->HasAssembly = false;
    this->Assembly = AssemblyNode{};
    this->SchemaAssembly.reset();
    if (obj.HasMember("assembly"))
    {
      if (!this->IsMultiDataset())
      {
        throw std::runtime_error("Schema 'assembly' requires a multi-dataset 'datasets[]' block.");
      }
      // A group's name stands for its datasets; with the entries in the
      // data, the names are checked when the data is read.
      std::set<std::string> declaredNames(this->DataSetNames.begin(), this->DataSetNames.end());
      declaredNames.insert(this->GroupNames.begin(), this->GroupNames.end());
      this->ParseAssemblyTree(
        obj["assembly"], this->Assembly, declaredNames, this->DatasetsPointer == nullptr);
      this->HasAssembly = true;
      AssemblyToConduit(this->Assembly, this->SchemaAssembly);
    }
  }

  fides::metadata::MetaData ReadMetaData(const std::unordered_map<std::string, std::string>& paths,
                                         const std::string& groupName)
  {
    fides::metadata::MetaData metaData;
    this->ResolveDatasets(paths);

    if (this->IsMultiDataset() && groupName.empty())
    {
      // Aggregated view across all datasets: FIELDS is the union deduped
      // by (name, association). NUMBER_OF_BLOCKS is per-dataset only —
      // omit it here; callers query a specific dataset via
      // ReadMetaData(<name>).
      fides::metadata::Vector<fides::metadata::FieldInformation> fields;
      std::set<std::pair<std::string, fides::FieldAssociation>> seen;
      for (const auto& ds : this->Datasets)
      {
        auto infos = ds.Model->CollectFieldInformation(this->MetadataSource, this->DataSources);
        for (auto& f : infos)
        {
          if (seen.emplace(f.Name, f.Association).second)
          {
            fields.Data.push_back(std::move(f));
          }
        }
      }
      if (!fields.Data.empty())
      {
        metaData.Set(fides::keys::FIELDS(), fields);
      }
    }
    else
    {
      // Single dataset, or a specific dataset/group requested. In
      // multi-dataset mode the group name selects the dataset (its name
      // is the group prefix); fall back to the primary model otherwise.
      fides::datamodel::DataObjectModel* model = &this->PrimaryModel();
      if (this->IsMultiDataset() && !groupName.empty())
      {
        for (const auto& ds : this->Datasets)
        {
          if (ds.Name == groupName)
          {
            model = ds.Model.get();
            break;
          }
        }
      }
      size_t nBlocks = model->GetNumberOfBlocks(paths, this->DataSources, groupName);
      metaData.Set(fides::keys::NUMBER_OF_BLOCKS(), fides::metadata::Size(nBlocks));

      auto fieldInfos = model->CollectFieldInformation(this->MetadataSource, this->DataSources);
      if (!fieldInfos.empty())
      {
        fides::metadata::Vector<fides::metadata::FieldInformation> fields;
        fields.Data = std::move(fieldInfos);
        metaData.Set(fides::keys::FIELDS(), fields);
      }
    }

    auto it = this->DataSources.find(this->StepSource);
    if (it != this->DataSources.end())
    {
      auto ds = it->second;
      ds->OpenSource(paths, this->StepSource);

      // StreamingMode only gets set on the first PrepareNextStep, but
      // for streaming PrepareNextStep has to be called before ReadMetaData anyway
      if (this->StreamingMode)
      {
        // assumes time value is defined globally in this step, i.e for all groups.
        // if the time value is defined inside the group, then metadata::MetaData() will
        // need to set GROUP_SELECTION
        auto timeVec = ds->GetScalarVariable(this->TimeVariable, metadata::MetaData());
        if (!timeVec.empty())
        {
          auto& timeRA = timeVec[0];
          if (timeRA.NumValues == 1)
          {
            double timeVal = GetRawArrayValueAsDouble(timeRA, 0);
            fides::metadata::Time time(timeVal);
            metaData.Set(fides::keys::TIME_VALUE(), time);
          }
        }
      }
      else
      {
        // assumes time array is defined globally, i.e for all groups.
        // if the time array is defined inside the group, then metadata::MetaData() will
        // need to set GROUP_SELECTION
        auto timeVec = ds->GetTimeArray(this->TimeVariable, metadata::MetaData());
        if (!timeVec.empty())
        {
          auto& timeRA = timeVec[0];
          fides::metadata::Vector<double> time;
          CopyRawArrayToDoubleVector(timeRA, time.Data);
          metaData.Set(fides::keys::TIME_ARRAY(), time);
        }
      }
    }

    size_t nSteps = this->GetNumberOfSteps(paths);
    if (nSteps > 0)
    {
      fides::metadata::Size nStepsM(nSteps);
      metaData.Set(fides::keys::NUMBER_OF_STEPS(), nStepsM);
    }

    return metaData;
  }

  std::set<std::string> GetGroupNames(const std::unordered_map<std::string, std::string>& paths)
  {
    // In multi-dataset mode the "groups" are the declared dataset names
    // (the unification — dataset name = group prefix).
    if (this->IsMultiDataset())
    {
      this->ResolveDatasets(paths);
      return std::set<std::string>(this->DataSetNames.begin(), this->DataSetNames.end());
    }
    auto it = this->DataSources.find(this->StepSource);
    if (it != this->DataSources.end())
    {
      auto ds = it->second;
      ds->OpenSource(paths, this->StepSource);
      return this->PrimaryModel().GetGroupNames(paths, this->DataSources);
    }
    return {};
  }

  /// Unified item enumeration. For a `datasets[]` schema returns the
  /// schema-declared names in declaration order; \c paths is ignored.
  /// For a single-dataset schema read against a multi-group `.bp`,
  /// queries the step source via \c GetGroupNames and returns the
  /// discovered groups in name-sorted order. With an empty \c paths and
  /// a single-dataset schema, no source can be opened so the result is
  /// empty.
  std::vector<std::string> GetDataSetNames(
    const std::unordered_map<std::string, std::string>& paths)
  {
    if (this->IsMultiDataset())
    {
      this->ResolveDatasets(paths);
      return this->DataSetNames;
    }
    if (paths.empty())
    {
      return {};
    }
    auto groups = this->GetGroupNames(paths);
    return std::vector<std::string>(groups.begin(), groups.end());
  }


  void DoAllReads()
  {
    for (const auto& source : this->DataSources)
    {
      source.second->DoAllReads();
    }
  }

  // For BeginStep, we loop on a DataSource if its status is NotReady, because
  // otherwise with multiple sources, we can get into a weird situation where
  // step i for DataSource A may take longer to write than step i for DataSource B.
  // So if we return NotReady in this situation, then on the next call to BeginStep,
  // DataSource A may finally be ready for step i, but it's possible that DataSource
  // B is ready for i+1. Or we could run into an ADIOS error, due to not having an
  // EndStep for DataSource B before the next BeginStep in this type of situation.
  // Also this function only returns EndOfStream when all DataSources have reached
  // EndOfStream. In a situation with multiple source, users shouldn't need to worry
  // about when a single DataSource reaches EndOfStream, because Fides handles this internally
  // (e.g., having the variables making up a mesh marked as static and only reading initially).
  // So the user should only care about PrepareNextStep returning EndOfStream when all
  // DataSources are at the end of their Streams.
  StepStatus BeginStep(const std::unordered_map<std::string, std::string>& paths)
  {
    // PrepareNextStep flips this->StreamingMode to true on first call even if
    // the reader was constructed with streamSteps=false. Propagate so any
    // source not yet opened is opened in streaming mode rather than the
    // SetupReader-time setting; without this, BeginStep against a BP5 source
    // opened in random-access mode throws. StreamingMode lives on
    // ADIOSDataSource only, so cast first.
    for (const auto& source : this->DataSources)
    {
      ADIOSDataSource* adiosSrc = dynamic_cast<ADIOSDataSource*>(source.second.get());
      if (adiosSrc)
      {
        adiosSrc->StreamingMode = this->StreamingMode;
      }
    }
    // We can't have OpenSource and BeginStep in the same loop because if we have multiple
    // sources and they are SST, we may get a hang depending on the settings of SST.
    // Note that if the SST writer settings has RendezvousReaderCount >= 1, then we may
    // still hang anyway.
    for (const auto& source : this->DataSources)
    {
      auto& ds = *(source.second);
      std::string name = source.first;
      ds.OpenSource(paths, name);
    }

    StepStatus retVal = StepStatus::EndOfStream;
    for (const auto& source : this->DataSources)
    {
      auto& ds = *(source.second);
      std::string name = source.first;
      auto rc = ds.BeginStep();
      while (rc == StepStatus::NotReady)
      {
        rc = ds.BeginStep();
      }
      if (rc == StepStatus::OK)
      {
        retVal = StepStatus::OK;
      }
      else if (rc == StepStatus::OtherError)
      {
        // Before we were changing StepStatus to NotReady in this case, but it causes an infinite loop.
        // The only time I've seen OtherError is in SST when the writer crashed or was interrupted by me.
        // I think we should just warn the user that there was an OtherError but change it to EndOfStream
        // and try to process other sources.
        std::cerr << "WARNING: BeginStep for source '" << name << "' returned OtherError"
                  << std::endl;
        retVal = StepStatus::EndOfStream;
      }
    }
    return retVal;
  }

  StepStatus InternalSourceBeginStep()
  {
    // In the case of streaming mode (whether it's SST or BP5), we may only have the InternalSource
    // at this point, so we need to BeginStep for it. This is separate so we can call it separately
    // from other data sources. The DataSource has a flag for DoNotCallNextBeginStep, which we set to
    // true in this case. Then when the user calls reader.PrepareNextStep(), BeginStep will only get
    // called on the other DataSources, not the one that is the InternalSource.
    StepStatus retVal = StepStatus::EndOfStream;
    if (this->InternalSource)
    {
      auto rc = this->InternalSource->BeginStep();
      while (rc == StepStatus::NotReady)
      {
        rc = this->InternalSource->BeginStep();
      }
      if (rc == StepStatus::OK)
      {
        retVal = StepStatus::OK;
      }
    }
    this->InternalSource->DoNotCallNextBeginStep = true;
    return retVal;
  }

  void EndStep()
  {
    for (const auto& source : this->DataSources)
    {
      source.second->EndStep();
    }
  }

  // Core orchestration: reads data model objects into the IR.
  /// Drop FIELDS entries the model does not own, so a caller selection
  /// spanning PDC peers doesn't trip a sub-model's "unknown field" guard.
  void FilterFieldsForModel(fides::metadata::MetaData& sel,
                            fides::datamodel::DataObjectModel& model)
  {
    if (!sel.Has(fides::keys::FIELDS()) || model.SelectsFieldsByName())
    {
      return;
    }
    using FieldVec = fides::metadata::Vector<fides::metadata::FieldInformation>;
    const auto& wanted = sel.Get<FieldVec>(fides::keys::FIELDS());
    auto known = model.CollectFieldInformation(this->MetadataSource, this->DataSources);
    std::set<std::pair<std::string, fides::FieldAssociation>> knownSet;
    for (const auto& f : known)
    {
      knownSet.emplace(f.Name, f.Association);
    }
    FieldVec filtered;
    for (const auto& f : wanted.Data)
    {
      if (knownSet.count({ f.Name, f.Association }))
      {
        filtered.Data.push_back(f);
      }
    }
    sel.Set(fides::keys::FIELDS(), filtered);
  }

  /// Resolve the block selection of item \c name: its DATASET_BLOCK_SELECTION
  /// entry if there is one, the shared BLOCK_SELECTION (if any) otherwise.
  static void SelectItemBlocks(fides::metadata::MetaData& sel, const std::string& name)
  {
    if (!sel.Has(fides::keys::DATASET_BLOCK_SELECTION()))
    {
      return;
    }
    using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;
    const auto& perItem = sel.Get<BlockMap>(fides::keys::DATASET_BLOCK_SELECTION()).Data;
    auto it = perItem.find(name);
    if (it != perItem.end())
    {
      sel.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>(it->second));
    }
    sel.Remove(fides::keys::DATASET_BLOCK_SELECTION());
  }

  /// Refuse a DATASET_BLOCK_SELECTION entry whose name is none of \c names
  /// (the items, or groups, of what is read). No item would use it, and the
  /// item it was meant for would silently read BLOCK_SELECTION or all of its
  /// blocks instead: on every rank, for a reader that splits blocks among
  /// ranks. An entry for an item that DATASET_SELECTION leaves out is fine.
  template <typename Names>
  static void CheckItemBlockNames(const fides::metadata::MetaData& selections, const Names& names)
  {
    if (!selections.Has(fides::keys::DATASET_BLOCK_SELECTION()))
    {
      return;
    }
    using BlockMap = fides::metadata::Map<std::string, std::vector<size_t>>;
    for (const auto& entry : selections.Get<BlockMap>(fides::keys::DATASET_BLOCK_SELECTION()).Data)
    {
      if (std::find(names.begin(), names.end(), entry.first) != names.end())
      {
        continue;
      }
      std::string known;
      for (const auto& name : names)
      {
        known += (known.empty() ? "'" : ", '") + name + "'";
      }
      throw std::runtime_error(
        "DATASET_BLOCK_SELECTION has an entry for '" + entry.first +
        "', which is not the name of an item to read from (" +
        (known.empty() ? "there are no named items" : "the items are " + known) +
        "). An item without an entry reads BLOCK_SELECTION, or all of its "
        "blocks.");
    }
  }

  /// Wildcard fields (field lists taken from attributes of the file) are
  /// placeholders until they are expanded, which collecting the field
  /// information does. ReadMetaData does it on the way; a caller that goes
  /// straight to ReadDataSet must get the same model.
  void ExpandWildcardFields(fides::datamodel::DataObjectModel& model)
  {
    model.CollectFieldInformation(this->MetadataSource, this->DataSources);
  }

  void ReadDataSetInternal(const std::unordered_map<std::string, std::string>& paths,
                           const fides::metadata::MetaData& selections,
                           fides::OutputBuilder& builder)
  {
    // DATASET_SELECTION: the unified item filter (empty/absent = all),
    // applied to both the datasets[] path and the group-iteration path.
    std::set<std::string> wanted;
    if (selections.Has(fides::keys::DATASET_SELECTION()))
    {
      const auto& names = selections.Get<fides::metadata::Vector<fides::metadata::String>>(
        fides::keys::DATASET_SELECTION());
      for (const auto& n : names.Data)
      {
        wanted.insert(n.Data);
      }
    }
    auto isWanted = [&](const std::string& name) {
      return wanted.empty() || wanted.count(name) > 0;
    };
    if (this->IsMultiDataset())
    {
      this->ResolveDatasets(paths);
      // One collection item per selected datasets[] entry; the entry name
      // is the ADIOS group prefix.
      std::vector<std::string> itemNames;
      itemNames.reserve(this->Datasets.size());
      for (const auto& ds : this->Datasets)
      {
        itemNames.push_back(ds.Name);
      }
      CheckItemBlockNames(selections, itemNames);
      for (const auto& ds : this->Datasets)
      {
        if (!isWanted(ds.Name))
        {
          continue;
        }
        conduit::Node& item = builder.AddItem();
        item["name"] = ds.Name;
        fides::metadata::MetaData perDataset = selections;
        perDataset.Remove(fides::keys::DATASET_SELECTION());
        perDataset.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(ds.Name));
        SelectItemBlocks(perDataset, ds.Name);
        this->ExpandWildcardFields(*ds.Model);
        this->FilterFieldsForModel(perDataset, *ds.Model);
        ds.Model->Read(paths, this->DataSources, perDataset, builder, item);
      }
      if (this->HasAssembly && !this->DatasetsFromData)
      {
        builder.SetAssembly(this->SchemaAssembly);
      }
      else if (this->HasAssembly)
      {
        AssemblyNode expanded;
        this->ExpandAssembly(this->Assembly, expanded);
        conduit::Node assembly;
        AssemblyToConduit(expanded, assembly);
        builder.SetAssembly(assembly);
      }
      return;
    }

    // Single-dataset schema. Group-iteration unification: a source with
    // multiple ADIOS variable groups and no explicit GROUP_SELECTION
    // produces one collection item per (selected) group.
    auto& model = this->PrimaryModel();
    this->ExpandWildcardFields(model);
    if (!selections.Has(fides::keys::GROUP_SELECTION()))
    {
      auto groups = model.GetGroupNames(paths, this->DataSources);
      if (groups.size() > 1)
      {
        CheckItemBlockNames(selections, groups);
        for (const auto& g : groups)
        {
          if (!isWanted(g))
          {
            continue;
          }
          conduit::Node& item = builder.AddItem();
          item["name"] = g;
          fides::metadata::MetaData perGroup = selections;
          perGroup.Remove(fides::keys::DATASET_SELECTION());
          perGroup.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(g));
          SelectItemBlocks(perGroup, g);
          model.Read(paths, this->DataSources, perGroup, builder, item);
        }
        return;
      }
    }

    // Legacy single read (one group or fewer, or an explicit
    // GROUP_SELECTION): one unnamed item. A DATASET_BLOCK_SELECTION entry
    // for the group read applies: the selected group, or the only group of
    // the source.
    conduit::Node& item = builder.AddItem();
    if (selections.Has(fides::keys::DATASET_BLOCK_SELECTION()))
    {
      const auto groups = model.GetGroupNames(paths, this->DataSources);
      CheckItemBlockNames(selections, groups);
      std::string group;
      if (selections.Has(fides::keys::GROUP_SELECTION()))
      {
        group = selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
      }
      else if (groups.size() == 1)
      {
        group = *groups.begin();
      }
      fides::metadata::MetaData single = selections;
      SelectItemBlocks(single, group);
      model.Read(paths, this->DataSources, single, builder, item);
      return;
    }
    model.Read(paths, this->DataSources, selections, builder, item);
  }

#if FIDES_USE_MPI
  MPI_Comm Comm = MPI_COMM_NULL;
#endif

  std::shared_ptr<rapidjson::Document> DataModelDocument;
  DataSourcesType DataSources;
  std::shared_ptr<fides::predefined::InternalMetadataSource> MetadataSource = nullptr;
  /// Schema-declared datasets. Single-dataset schema = 1 entry, empty
  /// Name; `datasets[]` schema = N named entries. With datasets described in
  /// the data, those of the last read (ResolveDatasets).
  std::vector<DatasetEntry> Datasets;
  /// The schema's `datasets` entries, groups among them, in order.
  std::vector<DatasetSpec> DatasetSpecs;
  /// The schema has `datasets` (a collection, however many it has).
  bool HasDatasets = false;
  /// Some datasets are described in the data: made when it is read.
  bool DatasetsFromData = false;
  /// `datasets` as a pointer to the entries in the data, and those entries'
  /// datasets of the last read, by name.
  std::shared_ptr<rapidjson::Document> DatasetsPointer;
  std::map<std::string, DatasetEntry> DataEntries;
  /// The groups' names, and their datasets in the last read.
  std::set<std::string> GroupNames;
  std::map<std::string, std::vector<std::string>> GroupMembers;
  /// The first data source the schema lists: a pointer's default.
  std::string FirstSourceName;
  /// Schema-declared dataset names (`datasets[]` order). Empty for a
  /// legacy single-dataset schema (the "is this a PDC schema?" probe).
  std::vector<std::string> DataSetNames;
  /// Optional assembly tree (multi-dataset schemas only).
  bool HasAssembly = false;
  AssemblyNode Assembly;
  /// The same tree in the IR's /assembly/ layout, for GetSchemaAssembly.
  conduit::Node SchemaAssembly;
  std::string StepSource;
  std::string TimeVariable;
  bool StreamingMode = false;
  // True when a ReadDataSet() that failed in streaming mode left the current
  // step open; see ReadDataSet() and PrepareNextStep().
  bool StepLeftOpenByFailedRead = false;

  std::shared_ptr<fides::io::ADIOSDataSource> InternalSource = nullptr;
};

DataSetReader::DataSetReader() = default;

bool DataSetReader::CheckForDataModelAttribute(const std::string& filename,
                                               const std::string& attrName /*="Fides_Data_Model"*/)
{
  bool found = false;
  auto source = std::make_shared<ADIOSDataSource>();
  source->Mode = fides::io::FileNameMode::Relative;
  source->FileName = filename;

  // Here we want to make sure when creating a data source that we don't start ADIOS in
  // MPI mode. vtkFidesReader::CanReadFile uses this function to see if it can read
  // a given ADIOS file. When running in parallel, only rank 0 will execute this, so we need
  // to make sure that we don't do collective calls.
  source->StreamingMode = false;
  source->OpenSource(filename, false);
  if (source->GetAttributeType(attrName) == "string")
  {
    std::vector<std::string> result = source->ReadAttribute<std::string>(attrName);
    if (!result.empty())
    {
      found = predefined::DataModelSupported(result[0]);
    }
  }
  if (!found)
  {
    // Fides_Data_Model attribute not found, now look for a fides/schema attribute
    std::string schemaAttr = "fides/schema";
    if (source->GetAttributeType(schemaAttr) == "string")
    {
      found = true;
    }
  }
  return found;
}

DataSetReader::DataSetReader(const std::string& dataModel,
                             DataModelInput inputType /*=DataModelInput::JSONFile*/,
                             const Params& params,
                             bool createSharedPoints /*=false*/)
  : DataSetReader(dataModel, inputType, false, params, createSharedPoints)
{
}

DataSetReader::DataSetReader(const std::string& dataModel,
                             DataModelInput inputType,
                             bool streamSteps,
                             const Params& params,
                             bool createSharedPoints /*=false*/)
  : Impl(new DataSetReaderImpl(dataModel, inputType, streamSteps, params, createSharedPoints))
{
}

#if FIDES_USE_MPI
DataSetReader::DataSetReader(const std::string& dataModel,
                             DataModelInput inputType,
                             bool streamSteps,
                             MPI_Comm comm,
                             const Params& params,
                             bool createSharedPoints /*=false*/)
{
  this->Impl.reset(
    new DataSetReaderImpl(dataModel, inputType, streamSteps, comm, params, createSharedPoints));
}
#endif

DataSetReader::~DataSetReader() = default;

fides::metadata::MetaData DataSetReader::ReadMetaData(
  const std::unordered_map<std::string, std::string>& paths,
  const std::string& groupName /*=""*/)
{
  return this->Impl->ReadMetaData(paths, groupName);
}

std::shared_ptr<fides::OutputBuilder> DataSetReader::ReadDataSet(
  const std::unordered_map<std::string, std::string>& paths,
  const fides::metadata::MetaData& selections)
{
  // The data model layer emits the IR directly: buffers are bound
  // zero-copy as they are requested and filled by the deferred reads
  // completed below (EndStep / DoAllReads). The IR is created outside the
  // try block so that it, and every buffer bound on it so far, is still
  // alive when a failed read flushes its pending Gets.
  auto ir = std::make_shared<fides::OutputBuilder>();

  try
  {
    this->Impl->ReadDataSetInternal(paths, selections, *ir);
  }
  catch (...)
  {
    // Variables read before the error may have queued deferred Gets. Flush
    // them now (their buffers are still held by the data sources, and by
    // the IR above) so they are not served by the next read's flush,
    // leaving the reader usable for a subsequent read.
    try
    {
      this->Impl->DoAllReads();
    }
    // The original error is what the caller needs to see, so a failure while
    // flushing is deliberately ignored.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (...)
    {
    }
    // When streaming, the step is left open so the caller can retry
    // ReadDataSet() on it (ending it here would lose the step for good with
    // engines like SST). If the caller moves on instead, PrepareNextStep()
    // ends it.
    this->Impl->StepLeftOpenByFailedRead = this->Impl->StreamingMode;
    throw;
  }

  if (this->Impl->StreamingMode)
  {
    // Cleared first: if EndStep() throws, PrepareNextStep() must not end
    // the step a second time.
    this->Impl->StepLeftOpenByFailedRead = false;
    this->Impl->EndStep();
  }
  else
  {
    this->Impl->DoAllReads();
  }
  return ir;
}

std::shared_ptr<fides::OutputBuilder> DataSetReader::ReadDataSet(
  const fides::metadata::MetaData& selections)
{
  return this->ReadDataSet(std::unordered_map<std::string, std::string>{}, selections);
}

const conduit::Node& DataSetReader::GetSchemaAssembly() const
{
  return this->Impl->SchemaAssembly;
}

void DataSetReader::SetDataSourceParameters(const std::string& source,
                                            const DataSourceParams& params)
{
  this->Impl->SetDataSourceParameters(source, params);
}

void DataSetReader::SetDataSourceIO(const std::string& source, void* io)
{
  this->Impl->SetDataSourceIO(source, io);
}

void DataSetReader::SetDataSourceIO(const std::string& source, const std::string& io)
{
  this->Impl->SetDataSourceIO(source, io);
}

std::vector<std::string> DataSetReader::GetDataSourceNames()
{
  std::vector<std::string> names;
  for (const auto& source : this->Impl->DataSources)
  {
    names.push_back(source.first);
  }
  return names;
}

std::set<std::string> DataSetReader::GetGroupNames(
  const std::unordered_map<std::string, std::string>& paths)
{
  return this->Impl->GetGroupNames(paths);
}

std::vector<std::string> DataSetReader::GetDataSetNames(
  const std::unordered_map<std::string, std::string>& paths)
{
  return this->Impl->GetDataSetNames(paths);
}

StepStatus DataSetReader::PrepareNextStep(const std::unordered_map<std::string, std::string>& paths)
{
  this->Impl->StreamingMode = true;
  if (this->Impl->StepLeftOpenByFailedRead)
  {
    // A failed ReadDataSet() left the current step open and the caller did
    // not retry it successfully. End it, or the engines would be asked to
    // begin a step while one is still open.
    this->Impl->StepLeftOpenByFailedRead = false;
    this->Impl->EndStep();
  }
  return this->Impl->BeginStep(paths);
}

void DataSetReader::Close()
{
  this->Impl->StepLeftOpenByFailedRead = false;
  for (const auto& source : this->Impl->DataSources)
  {
    source.second->Close();
  }
}

} // end namespace io
} // end namespace fides
