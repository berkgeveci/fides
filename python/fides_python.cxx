//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Python bindings for fides::io::DataSetReader and fides::io::DataSetWriter.
//
// The intermediate representation crosses the language boundary as
// conduit.Node objects: Reader.read() returns a Data object whose `node`
// is a zero-copy conduit.Node view of the IR, and Writer.write() accepts
// either such a Data or any conduit.Node laid out per docs/dev/ir.md.

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesOptions.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#if defined(FIDES_HAS_MPI4PY)
#include <mpi4py/mpi4py.h>
#endif
#endif

#include <conduit.hpp>
#include <conduit_python.hpp>

#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace py = pybind11;

namespace
{

using Paths = std::unordered_map<std::string, std::string>;

// --- Conduit interop -------------------------------------------------------

void EnsureConduitApi()
{
  static bool imported = false;
  if (!imported)
  {
    if (import_conduit() < 0)
    {
      throw py::error_already_set();
    }
    imported = true;
  }
}

conduit::Node* NodeFromPython(const py::handle& obj)
{
  EnsureConduitApi();
  if (!PyConduit_Node_Check(obj.ptr()))
  {
    throw py::type_error("expected a conduit.Node");
  }
  return PyConduit_Node_Get_Node_Ptr(obj.ptr());
}

/// A new conduit.Node owned by Python holding a deep copy of \c src.
py::object CopyNodeToPython(const conduit::Node& src)
{
  EnsureConduitApi();
  PyObject* obj = PyConduit_Node_Python_Create();
  if (!obj)
  {
    throw py::error_already_set();
  }
  PyConduit_Node_Get_Node_Ptr(obj)->set(src);
  return py::reinterpret_steal<py::object>(obj);
}

/// A new conduit.Node owned by Python whose leaves alias \c src.
py::object ViewNodeToPython(const conduit::Node& src)
{
  EnsureConduitApi();
  auto* view = new conduit::Node();
  view->set_external(src);
  PyObject* obj = PyConduit_Node_Python_Wrap(view, /*owns=*/1);
  if (!obj)
  {
    delete view;
    throw py::error_already_set();
  }
  return py::reinterpret_steal<py::object>(obj);
}

// --- MPI -------------------------------------------------------------------

#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
MPI_Comm CommFromPython(const py::handle& obj)
{
  static bool imported = false;
  if (!imported)
  {
    if (import_mpi4py() < 0)
    {
      throw py::error_already_set();
    }
    imported = true;
  }
  MPI_Comm* comm = PyMPIComm_Get(obj.ptr());
  if (!comm)
  {
    throw py::type_error("expected an mpi4py.MPI.Comm");
  }
  return *comm;
}
#endif

// --- MetaData <-> dict -----------------------------------------------------

struct KeyInfo
{
  fides::keys::KeyType Key;
  const char* Name;
};

const std::vector<KeyInfo>& Keys()
{
  static const std::vector<KeyInfo> keys = {
    { fides::keys::NUMBER_OF_BLOCKS(), "number_of_blocks" },
    { fides::keys::NUMBER_OF_STEPS(), "number_of_steps" },
    { fides::keys::BLOCK_SELECTION(), "block_selection" },
    { fides::keys::FIELDS(), "fields" },
    { fides::keys::STEP_SELECTION(), "step_selection" },
    { fides::keys::GROUP_SELECTION(), "group_selection" },
    { fides::keys::DATASET_SELECTION(), "dataset_selection" },
    { fides::keys::TIME_VALUE(), "time_value" },
    { fides::keys::TIME_ARRAY(), "time_array" },
    { fides::keys::PLANE_SELECTION(), "plane_selection" },
    { fides::keys::READ_AS_MULTIBLOCK(), "read_as_multiblock" },
    { fides::keys::fusion::PLANE_INSERTION(), "plane_insertion" },
    { fides::keys::fusion::ADD_R_FIELD(), "add_r_field" },
    { fides::keys::fusion::FUSION_PERIODIC_CELLSET(), "fusion_periodic_cellset" },
    { fides::keys::fusion::ADD_PHI_FIELD(), "add_phi_field" },
    { fides::keys::fusion::ADD_PSI_FIELD(), "add_psi_field" },
  };
  return keys;
}

fides::FieldAssociation AssociationFromPython(const py::handle& obj)
{
  const std::string s = py::str(obj);
  return fides::FieldAssociationFromString(s);
}

fides::metadata::FieldInformation FieldInfoFromPython(const py::handle& obj)
{
  if (py::isinstance<py::str>(obj))
  {
    return fides::metadata::FieldInformation(py::str(obj), fides::FieldAssociation::Points);
  }
  if (py::isinstance<py::dict>(obj))
  {
    py::dict d = py::reinterpret_borrow<py::dict>(obj);
    const std::string name = py::str(d["name"]);
    fides::FieldAssociation assoc = fides::FieldAssociation::Points;
    if (d.contains("association"))
    {
      assoc = AssociationFromPython(d["association"]);
    }
    return fides::metadata::FieldInformation(name, assoc);
  }
  if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj))
  {
    py::sequence seq = py::reinterpret_borrow<py::sequence>(obj);
    if (seq.size() != 2)
    {
      throw py::value_error("a field selection pair must be (name, association)");
    }
    return fides::metadata::FieldInformation(py::str(seq[0]), AssociationFromPython(seq[1]));
  }
  throw py::type_error("field selections are names, (name, association) pairs or dicts");
}

/// Python dict -> MetaData for the selection keys the reader understands.
fides::metadata::MetaData SelectionsFromPython(const py::object& obj)
{
  fides::metadata::MetaData md;
  if (obj.is_none())
  {
    return md;
  }
  py::dict d = py::reinterpret_borrow<py::dict>(obj);
  for (auto item : d)
  {
    const std::string name = py::str(item.first);
    py::handle value = item.second;
    if (name == "step_selection")
    {
      md.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(value.cast<size_t>()));
    }
    else if (name == "block_selection" || name == "plane_selection")
    {
      fides::metadata::Vector<size_t> v(value.cast<std::vector<size_t>>());
      md.Set(name == "block_selection" ? fides::keys::BLOCK_SELECTION()
                                       : fides::keys::PLANE_SELECTION(),
             v);
    }
    else if (name == "fields")
    {
      fides::metadata::Vector<fides::metadata::FieldInformation> v;
      for (auto f : py::reinterpret_borrow<py::sequence>(value))
      {
        v.Data.push_back(FieldInfoFromPython(f));
      }
      md.Set(fides::keys::FIELDS(), v);
    }
    else if (name == "group_selection")
    {
      md.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(py::str(value)));
    }
    else if (name == "dataset_selection")
    {
      fides::metadata::Vector<fides::metadata::String> v;
      for (auto s : py::reinterpret_borrow<py::sequence>(value))
      {
        v.Data.push_back(fides::metadata::String(py::str(s)));
      }
      md.Set(fides::keys::DATASET_SELECTION(), v);
    }
    else if (name == "plane_insertion")
    {
      md.Set(fides::keys::fusion::PLANE_INSERTION(), fides::metadata::Size(value.cast<size_t>()));
    }
    else if (name == "read_as_multiblock" || name == "add_r_field" || name == "add_phi_field" ||
             name == "add_psi_field" || name == "fusion_periodic_cellset")
    {
      fides::metadata::Bool b(value.cast<bool>());
      if (name == "read_as_multiblock")
        md.Set(fides::keys::READ_AS_MULTIBLOCK(), b);
      else if (name == "add_r_field")
        md.Set(fides::keys::fusion::ADD_R_FIELD(), b);
      else if (name == "add_phi_field")
        md.Set(fides::keys::fusion::ADD_PHI_FIELD(), b);
      else if (name == "add_psi_field")
        md.Set(fides::keys::fusion::ADD_PSI_FIELD(), b);
      else
        md.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), b);
    }
    else
    {
      throw py::key_error("unknown selection key '" + name + "'");
    }
  }
  return md;
}

/// MetaData -> Python dict, converting whichever item types are present.
py::dict MetaDataToPython(const fides::metadata::MetaData& md)
{
  using namespace fides::metadata;
  py::dict out;
  for (const auto& k : Keys())
  {
    if (!md.Has(k.Key))
    {
      continue;
    }
    py::object value = py::none();
    auto tryGet = [&](auto tag) -> bool
    {
      using T = decltype(tag);
      try
      {
        const T& item = md.Get<T>(k.Key);
        if constexpr (std::is_same_v<T, Size>)
          value = py::int_(item.NumberOfItems);
        else if constexpr (std::is_same_v<T, Index>)
          value = py::int_(item.Data);
        else if constexpr (std::is_same_v<T, Bool>)
          value = py::bool_(item.Value);
        else if constexpr (std::is_same_v<T, Time>)
          value = py::float_(item.Data);
        else if constexpr (std::is_same_v<T, String>)
          value = py::str(item.Data);
        else if constexpr (std::is_same_v<T, Vector<size_t>> || std::is_same_v<T, Vector<double>>)
          value = py::cast(item.Data);
        else if constexpr (std::is_same_v<T, Vector<String>>)
        {
          py::list l;
          for (const auto& s : item.Data)
            l.append(s.Data);
          value = l;
        }
        else if constexpr (std::is_same_v<T, Vector<FieldInformation>>)
        {
          py::list l;
          for (const auto& f : item.Data)
          {
            py::dict fd;
            fd["name"] = f.Name;
            fd["association"] = fides::FieldAssociationToString(f.Association);
            l.append(fd);
          }
          value = l;
        }
        else if constexpr (std::is_same_v<T, Set<size_t>>)
          value = py::cast(std::vector<size_t>(item.Data.begin(), item.Data.end()));
        return true;
      }
      catch (const std::runtime_error&)
      {
        return false;
      }
    };
    bool ok = tryGet(Size(0)) || tryGet(Index(0)) || tryGet(Bool(false)) || tryGet(Time(0.0)) ||
      tryGet(String()) || tryGet(Vector<size_t>()) || tryGet(Vector<double>()) ||
      tryGet(Vector<String>()) || tryGet(Vector<FieldInformation>()) || tryGet(Set<size_t>());
    if (ok)
    {
      out[py::str(k.Name)] = value;
    }
  }
  return out;
}

// --- Data: the IR handed to Python -----------------------------------------

/// Holds the OutputBuilder a read produced. `node` is a zero-copy
/// conduit.Node view into it, valid as long as this object lives.
class Data
{
public:
  explicit Data(std::shared_ptr<fides::OutputBuilder> builder)
    : Builder(std::move(builder))
  {
  }

  /// The view is created once and kept for the lifetime of this object so
  /// that children fetched from it (Conduit's Python API returns
  /// non-owning wrappers into the parent) stay valid as long as the Data.
  py::object Node()
  {
    if (this->View.is_none())
    {
      this->View = ViewNodeToPython(this->Builder->GetOutputNode());
    }
    return this->View;
  }
  std::string ToYaml() const { return this->Builder->DumpAsYaml(); }
  size_t NumberOfItems() const
  {
    const conduit::Node& root = this->Builder->GetOutputNode();
    return root.has_child("items") ? static_cast<size_t>(root["items"].number_of_children()) : 0;
  }
  const std::shared_ptr<fides::OutputBuilder>& GetBuilder() const { return this->Builder; }

private:
  std::shared_ptr<fides::OutputBuilder> Builder;
  py::object View = py::none();
};

// --- Reader ----------------------------------------------------------------

class Reader
{
public:
  using InputType = fides::io::DataSetReader::DataModelInput;

  Reader(const std::string& dataModel,
         InputType inputType,
         bool streamSteps,
         const py::object& params,
         bool createSharedPoints,
         const py::object& comm)
  {
    fides::Params p;
    if (!params.is_none())
    {
      p = params.cast<fides::Params>();
    }
#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
    if (!comm.is_none())
    {
      this->Impl = std::make_unique<fides::io::DataSetReader>(
        dataModel, inputType, streamSteps, CommFromPython(comm), p, createSharedPoints);
      return;
    }
#else
    if (!comm.is_none())
    {
      throw py::value_error("this build of the Fides bindings does not accept a communicator "
                            "(mpi4py was not found when it was configured)");
    }
#endif
    this->Impl = std::make_unique<fides::io::DataSetReader>(
      dataModel, inputType, streamSteps, p, createSharedPoints);
  }

  ~Reader()
  {
    for (const auto& t : this->Tokens)
    {
      fides::io::ExternalDataRegistry::Instance().Unregister(t.second);
    }
  }

  void SetDataSourcePath(const std::string& source, const std::string& path)
  {
    this->ReleaseToken(source);
    this->SourcePaths[source] = path;
  }

  void SetDataSourceNode(const std::string& source, const py::object& node)
  {
    conduit::Node* ptr = NodeFromPython(node);
    this->ReleaseToken(source);
    std::string token = fides::io::ExternalDataRegistry::Instance().Register(ptr);
    this->Tokens[source] = token;
    this->Nodes[source] = node; // keep the Python node alive
    this->SourcePaths[source] = token;
  }

  void SetDataSourceParameters(const std::string& source, const fides::DataSourceParams& params)
  {
    this->Impl->SetDataSourceParameters(source, params);
  }

  void SetDataSourceIO(const std::string& source, const std::string& ioAddress)
  {
    this->Impl->SetDataSourceIO(source, ioAddress);
  }

  py::dict ReadMetaData(const std::string& group, const py::object& paths)
  {
    return MetaDataToPython(this->Impl->ReadMetaData(this->ResolvePaths(paths), group));
  }

  Data Read(const py::object& selections, const py::object& paths)
  {
    auto md = SelectionsFromPython(selections);
    return Data(this->Impl->ReadDataSet(this->ResolvePaths(paths), md));
  }

  fides::StepStatus PrepareNextStep(const py::object& paths)
  {
    return this->Impl->PrepareNextStep(this->ResolvePaths(paths));
  }

  std::vector<std::string> GetDataSourceNames() { return this->Impl->GetDataSourceNames(); }

  std::vector<std::string> GetGroupNames(const py::object& paths)
  {
    auto names = this->Impl->GetGroupNames(this->ResolvePaths(paths));
    return std::vector<std::string>(names.begin(), names.end());
  }

  std::vector<std::string> GetDataSetNames(const py::object& paths)
  {
    return this->Impl->GetDataSetNames(this->ResolvePaths(paths));
  }

  py::object SchemaAssembly() const { return CopyNodeToPython(this->Impl->GetSchemaAssembly()); }

  py::dict GetPaths() const
  {
    py::dict d;
    for (const auto& kv : this->SourcePaths)
    {
      d[py::str(kv.first)] = kv.second;
    }
    return d;
  }

  void Close() { this->Impl->Close(); }

private:
  Paths ResolvePaths(const py::object& paths) const
  {
    if (paths.is_none())
    {
      return this->SourcePaths;
    }
    return paths.cast<Paths>();
  }

  void ReleaseToken(const std::string& source)
  {
    auto it = this->Tokens.find(source);
    if (it != this->Tokens.end())
    {
      fides::io::ExternalDataRegistry::Instance().Unregister(it->second);
      this->Tokens.erase(it);
      this->Nodes.erase(source);
    }
  }

  std::unique_ptr<fides::io::DataSetReader> Impl;
  Paths SourcePaths;
  std::map<std::string, std::string> Tokens;
  std::map<std::string, py::object> Nodes;
};

// --- Writer ----------------------------------------------------------------

class Writer
{
public:
  Writer(const std::string& outputFile, const std::string& engine, const py::object& comm)
  {
#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
    if (!comm.is_none())
    {
      this->Impl =
        std::make_unique<fides::io::DataSetWriter>(outputFile, CommFromPython(comm), engine);
      return;
    }
#else
    if (!comm.is_none())
    {
      throw py::value_error("this build of the Fides bindings does not accept a communicator "
                            "(mpi4py was not found when it was configured)");
    }
#endif
    this->Impl = std::make_unique<fides::io::DataSetWriter>(outputFile, engine);
  }

  void SetAdiosConfigFile(const std::string& path) { this->Impl->SetAdiosConfigFile(path); }
  void SetEngineParameters(const std::unordered_map<std::string, std::string>& params)
  {
    this->Impl->SetEngineParameters(params);
  }
  void SetWriteFields(const std::vector<std::string>& names)
  {
    this->Impl->SetWriteFields(std::set<std::string>(names.begin(), names.end()));
  }
  void SetWriteAllFields(bool all) { this->Impl->SetWriteAllFields(all); }

  void BeginStep() { this->Impl->BeginStep(); }
  void SetCurrentTime(double t) { this->Impl->SetCurrentTime(t); }

  void Write(const py::object& data)
  {
    auto builder = BuilderFromPython(data);
    this->Impl->Write(*builder);
    // ADIOS2 defers the puts until EndStep: keep the source alive until then.
    this->Pending.emplace_back(data, builder);
  }

  void EndStep()
  {
    this->Impl->EndStep();
    this->Pending.clear();
  }

  void Close()
  {
    this->Impl->Close();
    this->Pending.clear();
  }

  bool IsStepOpen() const { return this->Impl->IsStepOpen(); }

  static std::string GenerateSchema(const py::object& data)
  {
    return fides::io::DataSetWriter::GenerateSchema(*BuilderFromPython(data));
  }

private:
  /// A Data hands over its builder; a conduit.Node is adopted zero-copy.
  static std::shared_ptr<fides::OutputBuilder> BuilderFromPython(const py::object& obj)
  {
    if (py::isinstance<Data>(obj))
    {
      return obj.cast<const Data&>().GetBuilder();
    }
    conduit::Node* node = NodeFromPython(obj);
    auto builder = std::make_shared<fides::OutputBuilder>();
    builder->SetExternal(*node);
    return builder;
  }

  std::unique_ptr<fides::io::DataSetWriter> Impl;
  std::vector<std::pair<py::object, std::shared_ptr<fides::OutputBuilder>>> Pending;
};

} // anonymous namespace

PYBIND11_MODULE(_fides, m)
{
  m.doc() = "Fides: read ADIOS2 / Conduit data into a Conduit intermediate representation";
  m.attr("__version__") = FIDES_PY_VERSION;

#if FIDES_USE_MPI
  // ADIOS2 was built with MPI and needs it initialized. mpi4py, when
  // imported first, already did that and owns the lifecycle.
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized)
  {
    MPI_Init(nullptr, nullptr);
    py::module_::import("atexit").attr("register")(py::cpp_function(
      []()
      {
        int finalized = 0;
        MPI_Finalized(&finalized);
        if (!finalized)
        {
          MPI_Finalize();
        }
      }));
  }
#endif

  py::enum_<fides::StepStatus>(m, "StepStatus")
    .value("OK", fides::StepStatus::OK)
    .value("NotReady", fides::StepStatus::NotReady)
    .value("EndOfStream", fides::StepStatus::EndOfStream)
    .value("OtherError", fides::StepStatus::OtherError);

  py::enum_<Reader::InputType>(m, "InputType", "What the Reader's data_model argument holds")
    .value("JSONFile", Reader::InputType::JSONFile, "path to a JSON data model")
    .value("JSONString", Reader::InputType::JSONString, "the JSON data model itself")
    .value("BPFile",
           Reader::InputType::BPFile,
           "a BP file carrying a fides/schema attribute or a predefined-model attribute");

  py::class_<Data>(m, "Data", "The intermediate representation produced by Reader.read()")
    .def_property_readonly("node",
                           &Data::Node,
                           "Zero-copy conduit.Node view of the IR (docs/dev/ir.md). Valid "
                           "while this Data object is alive.")
    .def_property_readonly("number_of_items", &Data::NumberOfItems)
    .def("to_yaml", &Data::ToYaml)
    .def("__repr__",
         [](const Data& d)
         { return "<fides.Data with " + std::to_string(d.NumberOfItems()) + " item(s)>"; });

  py::class_<Reader>(m, "Reader", "Reads a Fides data model into the intermediate representation")
    .def(py::init<const std::string&,
                  Reader::InputType,
                  bool,
                  const py::object&,
                  bool,
                  const py::object&>(),
         py::arg("data_model"),
         py::arg("input_type") = Reader::InputType::JSONFile,
         py::arg("stream_steps") = false,
         py::arg("params") = py::none(),
         py::arg("create_shared_points") = false,
         py::arg("comm") = py::none(),
         "data_model: JSON file path, JSON string or BP file (see input_type).\n"
         "stream_steps: open sources in streaming mode (use prepare_next_step).\n"
         "params: {source: {parameter: value}} ADIOS2 engine parameters.\n"
         "comm: mpi4py communicator (optional).")
    .def("set_data_source_path",
         &Reader::SetDataSourcePath,
         py::arg("source"),
         py::arg("path"),
         "Path (file or stream name) for a data_sources[] entry of the model.")
    .def("set_data_source_node",
         &Reader::SetDataSourceNode,
         py::arg("source"),
         py::arg("node"),
         "Serve a data_sources[] entry of type 'conduit' from an in-memory conduit.Node. "
         "The reader keeps a reference to the node.")
    .def("set_data_source_parameters",
         &Reader::SetDataSourceParameters,
         py::arg("source"),
         py::arg("params"))
    .def("set_data_source_io",
         &Reader::SetDataSourceIO,
         py::arg("source"),
         py::arg("io_address"),
         "Inline engine only: the address of the adios2 IO object as a string.")
    .def("read_metadata",
         &Reader::ReadMetaData,
         py::arg("group") = std::string(),
         py::arg("paths") = py::none(),
         "Metadata as a dict: number_of_blocks, number_of_steps, fields "
         "([{name, association}]), time_array, ...")
    .def("read",
         &Reader::Read,
         py::arg("selections") = py::none(),
         py::arg("paths") = py::none(),
         "Read the data selected by `selections` ({step_selection, block_selection, fields, "
         "group_selection, dataset_selection, plane_insertion, add_r_field, ...}) and return "
         "it as a Data whose .node is the IR.")
    .def("prepare_next_step", &Reader::PrepareNextStep, py::arg("paths") = py::none())
    .def_property_readonly("data_source_names", &Reader::GetDataSourceNames)
    .def("group_names", &Reader::GetGroupNames, py::arg("paths") = py::none())
    .def("dataset_names", &Reader::GetDataSetNames, py::arg("paths") = py::none())
    .def_property_readonly("schema_assembly",
                           &Reader::SchemaAssembly,
                           "The datasets[] schema's assembly tree as a conduit.Node (copy).")
    .def_property_readonly("paths", &Reader::GetPaths)
    .def("close", &Reader::Close)
    .def_static("check_for_data_model_attribute",
                &fides::io::DataSetReader::CheckForDataModelAttribute,
                py::arg("filename"),
                py::arg("attribute") = std::string("Fides_Data_Model"));

  py::class_<Writer>(m, "Writer", "Writes the intermediate representation to ADIOS2")
    .def(py::init<const std::string&, const std::string&, const py::object&>(),
         py::arg("output_file"),
         py::arg("engine") = std::string("BPFile"),
         py::arg("comm") = py::none())
    .def("set_adios_config_file", &Writer::SetAdiosConfigFile, py::arg("path"))
    .def("set_engine_parameters", &Writer::SetEngineParameters, py::arg("params"))
    .def("set_write_fields", &Writer::SetWriteFields, py::arg("names"))
    .def("set_write_all_fields", &Writer::SetWriteAllFields, py::arg("write_all"))
    .def("begin_step", &Writer::BeginStep)
    .def("set_current_time", &Writer::SetCurrentTime, py::arg("time"))
    .def("write",
         &Writer::Write,
         py::arg("data"),
         "Write a Data (from Reader.read) or a conduit.Node in the IR layout for the current "
         "step. The object is kept alive until end_step().")
    .def("end_step", &Writer::EndStep)
    .def("close", &Writer::Close)
    .def_property_readonly("is_step_open", &Writer::IsStepOpen)
    .def_static("generate_schema",
                &Writer::GenerateSchema,
                py::arg("data"),
                "The JSON data model the writer embeds for this IR.");
}
