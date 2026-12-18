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
// The intermediate representation is the fides_ir package's: Reader.read()
// returns a fides_ir.Data, and Writer.write() accepts a fides_ir.Data, a
// fides_ir.IR or any conduit.Node laid out per docs/dev/ir.md. The IR crosses
// from one module to the other as a "fides.OutputBuilder" capsule
// (fides/OutputBuilderCapsule.h), which shares the builder.

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/unordered_map.h>
#include <nanobind/stl/vector.h>

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesOptions.h>
#include <fides/FidesTypes.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#include <fides/OutputBuilderCapsule.h>

#include "fides_ir_python_common.h"

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#if defined(FIDES_HAS_MPI4PY)
#include <mpi4py/mpi4py.h>
#endif
#endif

#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

namespace
{

using namespace fides_python;

using Paths = std::unordered_map<std::string, std::string>;

// --- MPI -------------------------------------------------------------------

#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
MPI_Comm CommFromPython(nb::handle obj)
{
  static bool imported = false;
  if (!imported)
  {
    if (import_mpi4py() < 0)
    {
      throw nb::python_error();
    }
    imported = true;
  }
  MPI_Comm* comm = PyMPIComm_Get(obj.ptr());
  if (!comm)
  {
    throw nb::type_error("expected an mpi4py.MPI.Comm");
  }
  return *comm;
}
#endif

// --- The IR as fides_ir.Data ---------------------------------------------

/// \c builder as a fides_ir.Data, through a capsule: the fides_ir module
/// owns the Data type, and both modules link the same libfides_ir.
nb::object DataFromBuilder(std::shared_ptr<fides::OutputBuilder> builder)
{
  PyObject* capsule = fides::OutputBuilderToCapsule(std::move(builder));
  if (capsule == nullptr)
  {
    throw nb::python_error();
  }
  return nb::module_::import_("fides_ir")
    .attr("Data")
    .attr("from_capsule")(nb::steal<nb::object>(capsule));
}

/// The builder of what Writer.write() and generate_schema() take: a
/// conduit.Node is adopted zero-copy, its leaves borrowed; a fides_ir.IR, a
/// fides_ir.Data or a capsule hands over its builder.
std::shared_ptr<fides::OutputBuilder> BuilderFromPython(nb::handle obj)
{
  EnsureConduitApi();
  if (PyConduit_Node_Check(obj.ptr()))
  {
    auto builder = std::make_shared<fides::OutputBuilder>();
    builder->SetExternal(*PyConduit_Node_Get_Node_Ptr(obj.ptr()));
    return builder;
  }
  auto builder = fides::OutputBuilderFromPython(obj.ptr());
  if (!builder)
  {
    throw nb::python_error();
  }
  return builder;
}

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
  };
  return keys;
}

/// list(obj), for a list or a tuple.
nb::list AsList(nb::handle obj)
{
  return nb::borrow<nb::list>(nb::module_::import_("builtins").attr("list")(obj));
}

fides::FieldAssociation AssociationFromPython(nb::handle obj)
{
  return fides::FieldAssociationFromString(ToString(obj));
}

/// A list or tuple (not a str, which is a sequence of characters) as a
/// sequence, or a TypeError naming the selection key.
nb::list SequenceFromPython(nb::handle obj, const std::string& key)
{
  if (!nb::isinstance<nb::list>(obj) && !nb::isinstance<nb::tuple>(obj))
  {
    throw nb::type_error(
      ("selection '" + key + "' must be a list or tuple, got " + TypeName(obj)).c_str());
  }
  return AsList(obj);
}

/// One entry of the `fields` selection. A bare name (or a dict without an
/// association) selects the field whatever it is attached to, so it is
/// listed under every association; the reader keeps the ones that exist.
void AppendFieldInfoFromPython(nb::handle obj, std::vector<fides::metadata::FieldInformation>& out)
{
  auto anyAssociation = [&out](const std::string& name) {
    for (auto assoc : { fides::FieldAssociation::Points,
                        fides::FieldAssociation::Cells,
                        fides::FieldAssociation::WholeDataSet })
    {
      out.emplace_back(name, assoc);
    }
  };
  if (nb::isinstance<nb::str>(obj))
  {
    anyAssociation(ToString(obj));
    return;
  }
  if (nb::isinstance<nb::dict>(obj))
  {
    nb::dict d = nb::borrow<nb::dict>(obj);
    if (!d.contains("name"))
    {
      throw nb::key_error("a field selection dict needs a 'name'");
    }
    const std::string name = ToString(d["name"]);
    if (d.contains("association"))
    {
      out.emplace_back(name, AssociationFromPython(d["association"]));
    }
    else
    {
      anyAssociation(name);
    }
    return;
  }
  if (nb::isinstance<nb::tuple>(obj) || nb::isinstance<nb::list>(obj))
  {
    nb::list seq = AsList(obj);
    if (nb::len(seq) != 2)
    {
      throw nb::value_error("a field selection pair must be (name, association)");
    }
    out.emplace_back(ToString(seq[0]), AssociationFromPython(seq[1]));
    return;
  }
  throw nb::type_error("field selections are names, (name, association) pairs or dicts");
}

/// Python dict -> MetaData for the selection keys the reader understands.
fides::metadata::MetaData SelectionsFromPython(nb::handle obj)
{
  fides::metadata::MetaData md;
  if (obj.is_none())
  {
    return md;
  }
  if (!nb::isinstance<nb::dict>(obj))
  {
    throw nb::type_error(
      ("selections must be a dict such as {'step_selection': 0}, got " + TypeName(obj)).c_str());
  }
  nb::dict d = nb::borrow<nb::dict>(obj);
  for (auto item : d)
  {
    const std::string name = ToString(item.first);
    nb::handle value = item.second;
    if (name == "step_selection")
    {
      md.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(nb::cast<size_t>(value)));
    }
    else if (name == "block_selection" || name == "plane_selection")
    {
      fides::metadata::Vector<size_t> v(
        nb::cast<std::vector<size_t>>(SequenceFromPython(value, name)));
      md.Set(name == "block_selection" ? fides::keys::BLOCK_SELECTION()
                                       : fides::keys::PLANE_SELECTION(),
             v);
    }
    else if (name == "fields")
    {
      fides::metadata::Vector<fides::metadata::FieldInformation> v;
      for (auto f : SequenceFromPython(value, name))
      {
        AppendFieldInfoFromPython(f, v.Data);
      }
      md.Set(fides::keys::FIELDS(), v);
    }
    else if (name == "group_selection")
    {
      md.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(ToString(value)));
    }
    else if (name == "dataset_selection")
    {
      fides::metadata::Vector<fides::metadata::String> v;
      for (auto s : SequenceFromPython(value, name))
      {
        v.Data.push_back(fides::metadata::String(ToString(s)));
      }
      md.Set(fides::keys::DATASET_SELECTION(), v);
    }
    else if (name == "read_as_multiblock")
    {
      md.Set(fides::keys::READ_AS_MULTIBLOCK(), fides::metadata::Bool(nb::cast<bool>(value)));
    }
    else if (name == "plane_insertion" || name == "add_r_field" || name == "add_phi_field" ||
             name == "add_psi_field" || name == "fusion_periodic_cellset")
    {
      // Options of the Viskores importer (fides::ToViskores), which does
      // every fusion transformation; a read ignores them.
      throw nb::key_error(("'" + name +
                           "' is an option of the Viskores importer (fides::ToViskores), not a "
                           "read selection: the IR a read returns does not depend on it")
                            .c_str());
    }
    else
    {
      throw nb::key_error(("unknown selection key '" + name + "'").c_str());
    }
  }
  return md;
}

/// MetaData -> Python dict, converting whichever item types are present.
nb::dict MetaDataToPython(const fides::metadata::MetaData& md)
{
  using namespace fides::metadata;
  nb::dict out;
  for (const auto& k : Keys())
  {
    if (!md.Has(k.Key))
    {
      continue;
    }
    nb::object value = nb::none();
    auto tryGet = [&](auto tag) -> bool {
      using T = decltype(tag);
      try
      {
        const T& item = md.Get<T>(k.Key);
        if constexpr (std::is_same_v<T, Size>)
          value = nb::int_(item.NumberOfItems);
        else if constexpr (std::is_same_v<T, Index>)
          value = nb::int_(item.Data);
        else if constexpr (std::is_same_v<T, Bool>)
          value = nb::bool_(item.Value);
        else if constexpr (std::is_same_v<T, Time>)
          value = nb::float_(item.Data);
        else if constexpr (std::is_same_v<T, String>)
          value = nb::str(item.Data.c_str());
        else if constexpr (std::is_same_v<T, Vector<size_t>> || std::is_same_v<T, Vector<double>>)
          value = nb::cast(item.Data);
        else if constexpr (std::is_same_v<T, Vector<String>>)
        {
          nb::list l;
          for (const auto& s : item.Data)
            l.append(nb::str(s.Data.c_str()));
          value = l;
        }
        else if constexpr (std::is_same_v<T, Vector<FieldInformation>>)
        {
          nb::list l;
          for (const auto& f : item.Data)
          {
            nb::dict fd;
            fd["name"] = nb::str(f.Name.c_str());
            fd["association"] = nb::str(fides::FieldAssociationToString(f.Association).c_str());
            l.append(fd);
          }
          value = l;
        }
        else if constexpr (std::is_same_v<T, Set<size_t>>)
          value = nb::cast(std::vector<size_t>(item.Data.begin(), item.Data.end()));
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
      out[nb::str(k.Name)] = value;
    }
  }
  return out;
}

// --- Reader ----------------------------------------------------------------

class Reader
{
public:
  using InputType = fides::io::DataSetReader::DataModelInput;

  Reader(const std::string& dataModel,
         InputType inputType,
         bool streamSteps,
         nb::handle params,
         bool createSharedPoints,
         nb::handle comm)
  {
    fides::Params p;
    if (!params.is_none())
    {
      p = nb::cast<fides::Params>(params);
    }
    // Opening a BP file or a stream can block (an SST reader waits for its
    // writer): let other Python threads run meanwhile.
#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
    if (!comm.is_none())
    {
      MPI_Comm mpiComm = CommFromPython(comm);
      nb::gil_scoped_release release;
      this->Impl = std::make_unique<fides::io::DataSetReader>(
        dataModel, inputType, streamSteps, mpiComm, p, createSharedPoints);
      return;
    }
#else
    if (!comm.is_none())
    {
      throw nb::value_error("this build of the Fides bindings does not accept a communicator "
                            "(mpi4py was not found when it was configured)");
    }
#endif
    nb::gil_scoped_release release;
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

  void SetDataSourceNode(const std::string& source, nb::handle node)
  {
    // The registry, the data source and every zero-copy buffer read from
    // the node share ownership of the Python object, so a Data read from
    // it stays valid after the node is replaced or the reader is gone.
    std::shared_ptr<conduit::Node> shared = ShareNodeFromPython(nb::borrow<nb::object>(node));
    this->ReleaseToken(source);
    std::string token = fides::io::ExternalDataRegistry::Instance().Register(std::move(shared));
    this->Tokens[source] = token;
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

  // The calls below do file or stream I/O and may block for a long time
  // (waiting for the next step of a stream). The arguments are converted
  // first, then the GIL is released for the Fides call so that other
  // Python threads keep running, and taken again to build the result.

  nb::dict ReadMetaData(const std::string& group, nb::handle paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    fides::metadata::MetaData md;
    {
      nb::gil_scoped_release release;
      md = this->Impl->ReadMetaData(resolved, group);
    }
    return MetaDataToPython(md);
  }

  nb::object Read(nb::handle selections, nb::handle paths)
  {
    const auto md = SelectionsFromPython(selections);
    const Paths resolved = this->ResolvePaths(paths);
    std::shared_ptr<fides::OutputBuilder> ir;
    {
      nb::gil_scoped_release release;
      ir = this->Impl->ReadDataSet(resolved, md);
    }
    return DataFromBuilder(std::move(ir));
  }

  fides::StepStatus PrepareNextStep(nb::handle paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    nb::gil_scoped_release release;
    return this->Impl->PrepareNextStep(resolved);
  }

  std::vector<std::string> GetDataSourceNames() { return this->Impl->GetDataSourceNames(); }

  std::vector<std::string> GetGroupNames(nb::handle paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    nb::gil_scoped_release release;
    auto names = this->Impl->GetGroupNames(resolved);
    return std::vector<std::string>(names.begin(), names.end());
  }

  std::vector<std::string> GetDataSetNames(nb::handle paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    nb::gil_scoped_release release;
    return this->Impl->GetDataSetNames(resolved);
  }

  nb::object SchemaAssembly() const { return CopyNodeToPython(this->Impl->GetSchemaAssembly()); }

  nb::dict GetPaths() const
  {
    nb::dict d;
    for (const auto& kv : this->SourcePaths)
    {
      d[nb::str(kv.first.c_str())] = nb::str(kv.second.c_str());
    }
    return d;
  }

  void Close()
  {
    nb::gil_scoped_release release;
    this->Impl->Close();
  }

private:
  Paths ResolvePaths(nb::handle paths) const
  {
    if (paths.is_none())
    {
      return this->SourcePaths;
    }
    return nb::cast<Paths>(paths);
  }

  void ReleaseToken(const std::string& source)
  {
    auto it = this->Tokens.find(source);
    if (it != this->Tokens.end())
    {
      fides::io::ExternalDataRegistry::Instance().Unregister(it->second);
      this->Tokens.erase(it);
    }
  }

  std::unique_ptr<fides::io::DataSetReader> Impl;
  Paths SourcePaths;
  std::map<std::string, std::string> Tokens;
};

// --- Writer ----------------------------------------------------------------

class Writer
{
public:
  Writer(const std::string& outputFile, const std::string& engine, nb::handle comm)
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
      throw nb::value_error("this build of the Fides bindings does not accept a communicator "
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

  // As in Reader, the GIL is released around the calls that do I/O (the
  // first BeginStep opens the engine, which blocks for an SST writer
  // waiting for its reader).
  void BeginStep()
  {
    nb::gil_scoped_release release;
    this->Impl->BeginStep();
  }
  void SetCurrentTime(double t) { this->Impl->SetCurrentTime(t); }

  void Write(nb::handle data)
  {
    auto builder = BuilderFromPython(data);
    // Pinned before the write: the BP engines copy the data inside Write,
    // but an engine may read the arrays as late as EndStep, and a write
    // that throws half way has already queued some of them.
    this->Pending.emplace_back(nb::borrow<nb::object>(data), builder);
    nb::gil_scoped_release release;
    this->Impl->Write(*builder);
  }

  void EndStep()
  {
    {
      nb::gil_scoped_release release;
      this->Impl->EndStep();
    }
    this->Pending.clear();
  }

  void Close()
  {
    {
      nb::gil_scoped_release release;
      this->Impl->Close();
    }
    this->Pending.clear();
  }

  bool IsStepOpen() const { return this->Impl->IsStepOpen(); }

  static std::string GenerateSchema(nb::handle data)
  {
    return fides::io::DataSetWriter::GenerateSchema(*BuilderFromPython(data));
  }

private:
  // Declared before Impl so that it outlives it: the writer's destructor
  // ends an open step and may still read the pinned arrays.
  std::vector<std::pair<nb::object, std::shared_ptr<fides::OutputBuilder>>> Pending;
  std::unique_ptr<fides::io::DataSetWriter> Impl;
};

} // anonymous namespace

NB_MODULE(_fides, m)
{
  m.doc() = "Fides: read ADIOS2 / Conduit data into a Conduit intermediate representation";
  m.attr("__version__") = nb::str(FIDES_PY_VERSION);
  // Whether this module was compiled against an MPI-enabled Fides / ADIOS2
  // (it then initializes MPI on import when nobody else has).
  m.attr("is_built_with_mpi") = nb::bool_(FIDES_USE_MPI != 0);

#if FIDES_USE_MPI
  // ADIOS2 was built with MPI and needs it initialized. mpi4py, when
  // imported first, already did that and owns the lifecycle.
  int initialized = 0;
  MPI_Initialized(&initialized);
  if (!initialized)
  {
    MPI_Init(nullptr, nullptr);
    nb::module_::import_("atexit").attr("register")(nb::cpp_function([]() {
      int finalized = 0;
      MPI_Finalized(&finalized);
      if (!finalized)
      {
        MPI_Finalize();
      }
    }));
  }
#endif

  nb::enum_<fides::StepStatus>(m, "StepStatus")
    .value("OK", fides::StepStatus::OK)
    .value("NotReady", fides::StepStatus::NotReady)
    .value("EndOfStream", fides::StepStatus::EndOfStream)
    .value("OtherError", fides::StepStatus::OtherError);

  nb::enum_<Reader::InputType>(m, "InputType", "What the Reader's data_model argument holds")
    .value("JSONFile", Reader::InputType::JSONFile, "path to a JSON data model")
    .value("JSONString", Reader::InputType::JSONString, "the JSON data model itself")
    .value("BPFile",
           Reader::InputType::BPFile,
           "a BP file carrying a fides/schema attribute or a predefined-model attribute");

  nb::class_<Reader>(m, "Reader", "Reads a Fides data model into the intermediate representation")
    .def(nb::init<const std::string&, Reader::InputType, bool, nb::handle, bool, nb::handle>(),
         nb::arg("data_model"),
         nb::arg("input_type") = Reader::InputType::JSONFile,
         nb::arg("stream_steps") = false,
         nb::arg("params") = nb::none(),
         nb::arg("create_shared_points") = false,
         nb::arg("comm") = nb::none(),
         "data_model: JSON file path, JSON string or BP file (see input_type).\n"
         "stream_steps: open sources in streaming mode (use prepare_next_step).\n"
         "params: {source: {parameter: value}} ADIOS2 engine parameters.\n"
         "comm: mpi4py communicator (optional).")
    .def("set_data_source_path",
         &Reader::SetDataSourcePath,
         nb::arg("source"),
         nb::arg("path"),
         "Path (file or stream name) for a data_sources[] entry of the model.")
    .def("set_data_source_node",
         &Reader::SetDataSourceNode,
         nb::arg("source"),
         nb::arg("node"),
         "Serve a data_sources[] entry of type 'conduit' from an in-memory conduit.Node. "
         "The reader and the Data objects read from the node keep it alive; call again "
         "with another node to serve the next step from it. Arrays the node only "
         "references (set_external) must be kept alive by the caller.")
    .def("set_data_source_parameters",
         &Reader::SetDataSourceParameters,
         nb::arg("source"),
         nb::arg("params"))
    .def("set_data_source_io",
         &Reader::SetDataSourceIO,
         nb::arg("source"),
         nb::arg("io_address"),
         "Inline engine only: the address of the adios2 IO object as a string.")
    .def("read_metadata",
         &Reader::ReadMetaData,
         nb::arg("group") = std::string(),
         nb::arg("paths") = nb::none(),
         "Metadata as a dict: number_of_blocks, number_of_steps, fields "
         "([{name, association}]), time_array, ...")
    .def("read",
         &Reader::Read,
         nb::arg("selections") = nb::none(),
         nb::arg("paths") = nb::none(),
         "Read the data selected by `selections` ({step_selection, block_selection, fields, "
         "group_selection, dataset_selection, read_as_multiblock}) and return "
         "it as a fides_ir.Data whose .node is the IR. `fields` is a list of names (the field "
         "whatever its association), (name, association) pairs or {name, association} dicts.")
    .def("prepare_next_step", &Reader::PrepareNextStep, nb::arg("paths") = nb::none())
    .def_prop_ro("data_source_names", &Reader::GetDataSourceNames)
    .def("group_names", &Reader::GetGroupNames, nb::arg("paths") = nb::none())
    .def("dataset_names", &Reader::GetDataSetNames, nb::arg("paths") = nb::none())
    .def_prop_ro("schema_assembly",
                 &Reader::SchemaAssembly,
                 "The datasets[] schema's assembly tree as a conduit.Node (copy).")
    .def_prop_ro("paths", &Reader::GetPaths)
    .def("close", &Reader::Close)
    .def_static("check_for_data_model_attribute",
                &fides::io::DataSetReader::CheckForDataModelAttribute,
                nb::arg("filename"),
                nb::arg("attribute") = std::string("Fides_Data_Model"));

  nb::class_<Writer>(m, "Writer", "Writes the intermediate representation to ADIOS2")
    .def(nb::init<const std::string&, const std::string&, nb::handle>(),
         nb::arg("output_file"),
         nb::arg("engine") = std::string("BPFile"),
         nb::arg("comm") = nb::none())
    .def("set_adios_config_file", &Writer::SetAdiosConfigFile, nb::arg("path"))
    .def("set_engine_parameters", &Writer::SetEngineParameters, nb::arg("params"))
    .def("set_write_fields", &Writer::SetWriteFields, nb::arg("names"))
    .def("set_write_all_fields", &Writer::SetWriteAllFields, nb::arg("write_all"))
    .def("begin_step", &Writer::BeginStep)
    .def("set_current_time", &Writer::SetCurrentTime, nb::arg("time"))
    .def("write",
         &Writer::Write,
         nb::arg("data"),
         "Write a fides_ir.Data (from Reader.read), a fides_ir.IR or a conduit.Node in the IR "
         "layout for the "
         "current step. The object is kept alive until end_step(). The arrays a conduit.Node "
         "only references (set_external) are borrowed: keep them alive until end_step(), or "
         "build an IR, whose bind() keeps them alive.")
    .def("end_step", &Writer::EndStep)
    .def("close", &Writer::Close)
    .def_prop_ro("is_step_open", &Writer::IsStepOpen)
    .def_static("generate_schema",
                &Writer::GenerateSchema,
                nb::arg("data"),
                "The JSON data model the writer embeds for this IR.");
}
