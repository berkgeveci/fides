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

/// The Python type of IR views: a subclass of conduit.Node, so that it is
/// accepted wherever a conduit.Node is, whose instances have a __dict__
/// in which the view can hold a reference to the owner of the memory it
/// aliases (plain conduit.Node objects cannot carry attributes).
py::object ViewNodeType()
{
  static PyObject* type = nullptr; // immortal: kept for the life of the interpreter
  if (type == nullptr)
  {
    py::object base = py::module_::import("conduit").attr("Node");
    py::dict ns;
    ns["__doc__"] = "conduit.Node view of a Fides intermediate representation; keeps the "
                    "data it aliases alive.";
    ns["__module__"] = "fides";
    py::object cls =
      py::module_::import("builtins").attr("type")("IRNode", py::make_tuple(base), ns);
    type = cls.release().ptr();
  }
  return py::reinterpret_borrow<py::object>(type);
}

/// A new conduit.Node owned by Python whose leaves alias \c src. The node
/// holds \c owner, which keeps the aliased memory valid, for as long as
/// the Python object lives.
py::object ViewNodeToPython(const conduit::Node& src, std::shared_ptr<void> owner)
{
  EnsureConduitApi();
  py::object view = ViewNodeType()();
  PyConduit_Node_Get_Node_Ptr(view.ptr())->set_external(src);
  auto* held = new std::shared_ptr<void>(std::move(owner));
  py::capsule capsule(held, [](void* p) { delete static_cast<std::shared_ptr<void>*>(p); });
  py::setattr(view, "_fides_owner", capsule);
  return view;
}

/// Shares ownership of a Python conduit.Node with C++: the object stays
/// referenced until the last copy of the shared_ptr is gone, wherever and
/// whenever that happens.
std::shared_ptr<conduit::Node> ShareNodeFromPython(const py::object& obj)
{
  conduit::Node* ptr = NodeFromPython(obj);
  struct Holder
  {
    explicit Holder(py::object o)
      : Object(std::move(o))
    {
    }
    ~Holder()
    {
      if (Py_IsInitialized())
      {
        py::gil_scoped_acquire gil;
        this->Object = py::object();
      }
      else
      {
        // The interpreter is gone; there is nothing left to release into.
        this->Object.release();
      }
    }
    py::object Object;
  };
  auto holder = std::make_shared<Holder>(obj);
  return std::shared_ptr<conduit::Node>(holder, ptr);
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

/// A list or tuple (not a str, which is a sequence of characters) as a
/// sequence, or a TypeError naming the selection key.
py::sequence SequenceFromPython(const py::handle& obj, const std::string& key)
{
  if (!py::isinstance<py::list>(obj) && !py::isinstance<py::tuple>(obj))
  {
    throw py::type_error("selection '" + key + "' must be a list or tuple, got " +
                         std::string(py::str(py::type::of(obj).attr("__name__"))));
  }
  return py::reinterpret_borrow<py::sequence>(obj);
}

/// One entry of the `fields` selection. A bare name (or a dict without an
/// association) selects the field whatever it is attached to, so it is
/// listed under every association; the reader keeps the ones that exist.
void AppendFieldInfoFromPython(const py::handle& obj,
                               std::vector<fides::metadata::FieldInformation>& out)
{
  auto anyAssociation = [&out](const std::string& name)
  {
    for (auto assoc : { fides::FieldAssociation::Points,
                        fides::FieldAssociation::Cells,
                        fides::FieldAssociation::WholeDataSet })
    {
      out.emplace_back(name, assoc);
    }
  };
  if (py::isinstance<py::str>(obj))
  {
    anyAssociation(py::str(obj));
    return;
  }
  if (py::isinstance<py::dict>(obj))
  {
    py::dict d = py::reinterpret_borrow<py::dict>(obj);
    if (!d.contains("name"))
    {
      throw py::key_error("a field selection dict needs a 'name'");
    }
    const std::string name = py::str(d["name"]);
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
  if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj))
  {
    py::sequence seq = py::reinterpret_borrow<py::sequence>(obj);
    if (seq.size() != 2)
    {
      throw py::value_error("a field selection pair must be (name, association)");
    }
    out.emplace_back(py::str(seq[0]), AssociationFromPython(seq[1]));
    return;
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
  if (!py::isinstance<py::dict>(obj))
  {
    throw py::type_error("selections must be a dict such as {'step_selection': 0}, got " +
                         std::string(py::str(py::type::of(obj).attr("__name__"))));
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
      SequenceFromPython(value, name);
      fides::metadata::Vector<size_t> v(value.cast<std::vector<size_t>>());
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
      md.Set(fides::keys::GROUP_SELECTION(), fides::metadata::String(py::str(value)));
    }
    else if (name == "dataset_selection")
    {
      fides::metadata::Vector<fides::metadata::String> v;
      for (auto s : SequenceFromPython(value, name))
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
/// conduit.Node view into it. The view shares ownership of the builder, so
/// it stays valid on its own; as everywhere in Conduit's Python API, the
/// children and numpy arrays fetched from it are only valid while it (or
/// this object) is alive.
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
      this->View = ViewNodeToPython(this->Builder->GetOutputNode(), this->Builder);
    }
    return this->View;
  }
  /// An independent conduit.Node: structure and arrays are copied, nothing
  /// refers back to the reader's buffers.
  py::object Copy() const { return CopyNodeToPython(this->Builder->GetOutputNode()); }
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
    // Opening a BP file or a stream can block (an SST reader waits for its
    // writer): let other Python threads run meanwhile.
#if FIDES_USE_MPI && defined(FIDES_HAS_MPI4PY)
    if (!comm.is_none())
    {
      MPI_Comm mpiComm = CommFromPython(comm);
      py::gil_scoped_release release;
      this->Impl = std::make_unique<fides::io::DataSetReader>(
        dataModel, inputType, streamSteps, mpiComm, p, createSharedPoints);
      return;
    }
#else
    if (!comm.is_none())
    {
      throw py::value_error("this build of the Fides bindings does not accept a communicator "
                            "(mpi4py was not found when it was configured)");
    }
#endif
    py::gil_scoped_release release;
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
    // The registry, the data source and every zero-copy buffer read from
    // the node share ownership of the Python object, so a Data read from
    // it stays valid after the node is replaced or the reader is gone.
    std::shared_ptr<conduit::Node> shared = ShareNodeFromPython(node);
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

  py::dict ReadMetaData(const std::string& group, const py::object& paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    fides::metadata::MetaData md;
    {
      py::gil_scoped_release release;
      md = this->Impl->ReadMetaData(resolved, group);
    }
    return MetaDataToPython(md);
  }

  Data Read(const py::object& selections, const py::object& paths)
  {
    const auto md = SelectionsFromPython(selections);
    const Paths resolved = this->ResolvePaths(paths);
    std::shared_ptr<fides::OutputBuilder> ir;
    {
      py::gil_scoped_release release;
      ir = this->Impl->ReadDataSet(resolved, md);
    }
    return Data(std::move(ir));
  }

  fides::StepStatus PrepareNextStep(const py::object& paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    py::gil_scoped_release release;
    return this->Impl->PrepareNextStep(resolved);
  }

  std::vector<std::string> GetDataSourceNames() { return this->Impl->GetDataSourceNames(); }

  std::vector<std::string> GetGroupNames(const py::object& paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    py::gil_scoped_release release;
    auto names = this->Impl->GetGroupNames(resolved);
    return std::vector<std::string>(names.begin(), names.end());
  }

  std::vector<std::string> GetDataSetNames(const py::object& paths)
  {
    const Paths resolved = this->ResolvePaths(paths);
    py::gil_scoped_release release;
    return this->Impl->GetDataSetNames(resolved);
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

  void Close()
  {
    py::gil_scoped_release release;
    this->Impl->Close();
  }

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

  // As in Reader, the GIL is released around the calls that do I/O (the
  // first BeginStep opens the engine, which blocks for an SST writer
  // waiting for its reader).
  void BeginStep()
  {
    py::gil_scoped_release release;
    this->Impl->BeginStep();
  }
  void SetCurrentTime(double t) { this->Impl->SetCurrentTime(t); }

  void Write(const py::object& data)
  {
    auto builder = BuilderFromPython(data);
    // Pinned before the write: the BP engines copy the data inside Write,
    // but an engine may read the arrays as late as EndStep, and a write
    // that throws half way has already queued some of them.
    this->Pending.emplace_back(data, builder);
    py::gil_scoped_release release;
    this->Impl->Write(*builder);
  }

  void EndStep()
  {
    {
      py::gil_scoped_release release;
      this->Impl->EndStep();
    }
    this->Pending.clear();
  }

  void Close()
  {
    {
      py::gil_scoped_release release;
      this->Impl->Close();
    }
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

  // Declared before Impl so that it outlives it: the writer's destructor
  // ends an open step and may still read the pinned arrays.
  std::vector<std::pair<py::object, std::shared_ptr<fides::OutputBuilder>>> Pending;
  std::unique_ptr<fides::io::DataSetWriter> Impl;
};

} // anonymous namespace

PYBIND11_MODULE(_fides, m)
{
  m.doc() = "Fides: read ADIOS2 / Conduit data into a Conduit intermediate representation";
  m.attr("__version__") = FIDES_PY_VERSION;
  // Whether this module was compiled against an MPI-enabled Fides / ADIOS2
  // (it then initializes MPI on import when nobody else has).
  m.attr("is_built_with_mpi") = py::bool_(FIDES_USE_MPI != 0);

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
                           "Zero-copy conduit.Node view of the IR (docs/dev/ir.md). The node "
                           "keeps the data it views alive, so it may outlive this Data and the "
                           "Reader. Children and numpy arrays fetched from it are views too: "
                           "keep the node (or this Data) alive while using them, or use copy().")
    .def("copy",
         &Data::Copy,
         "An independent conduit.Node holding a deep copy of the IR (arrays included).")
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
         "The reader and the Data objects read from the node keep it alive; call again "
         "with another node to serve the next step from it. Arrays the node only "
         "references (set_external) must be kept alive by the caller.")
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
         "it as a Data whose .node is the IR. `fields` is a list of names (the field "
         "whatever its association), (name, association) pairs or {name, association} dicts.")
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
