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
// such a Data, an IR built with fides.IR or any conduit.Node laid out per
// docs/dev/ir.md. Ownership follows the C++ rules of docs/dev/ir.md:
// Data.array() hands out one buffer that keeps only its own memory alive,
// IR.bind() makes the IR keep a bound array alive (OutputBuilder::BindBuffer).

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesOptions.h>
#include <fides/FidesTypes.h>
#include <fides/IRDecode.h>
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

/// \c ptr, which points into the Python object \c obj, as a shared_ptr
/// that keeps \c obj referenced until the last copy is gone, wherever and
/// whenever that happens.
std::shared_ptr<void> PinPython(py::object obj, void* ptr)
{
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
  auto holder = std::make_shared<Holder>(std::move(obj));
  return std::shared_ptr<void>(holder, ptr);
}

/// Shares ownership of a Python conduit.Node with C++.
std::shared_ptr<conduit::Node> ShareNodeFromPython(const py::object& obj)
{
  conduit::Node* ptr = NodeFromPython(obj);
  return std::static_pointer_cast<conduit::Node>(PinPython(obj, ptr));
}

/// A conduit.Node wrapping \c node without owning it, like the children
/// Conduit's Python API returns: valid while the tree holding \c node is.
py::object WrapNode(conduit::Node& node)
{
  EnsureConduitApi();
  PyObject* obj = PyConduit_Node_Python_Wrap(&node, 0);
  if (!obj)
  {
    throw py::error_already_set();
  }
  return py::reinterpret_steal<py::object>(obj);
}

// --- IR leaves as numpy arrays ---------------------------------------------

/// The path of \c node for an error message; "the IR root" for the root.
std::string Where(const conduit::Node& node)
{
  const std::string path = node.path();
  return path.empty() ? std::string("the IR root") : path;
}

/// The child of \c node named by one segment of a path: a child name, or a
/// position written as in Conduit's paths ("[0]") or bare ("0").
const conduit::Node& ChildAt(const conduit::Node& node, const std::string& segment)
{
  if (node.dtype().is_object() && node.has_child(segment))
  {
    return node.child(segment);
  }
  std::string digits = segment;
  if (digits.size() > 2 && digits.front() == '[' && digits.back() == ']')
  {
    digits = digits.substr(1, digits.size() - 2);
  }
  const bool isIndex =
    !digits.empty() && digits.find_first_not_of("0123456789") == std::string::npos;
  if (isIndex && (node.dtype().is_list() || node.dtype().is_object()))
  {
    const conduit::index_t index = std::stoll(digits);
    if (index < node.number_of_children())
    {
      return node.child(index);
    }
  }
  throw py::key_error("Fides IR: " + Where(node) + " has no child '" + segment + "'");
}

/// The node at \c path ("items/0/partitions/1/fields/0/values", or the
/// same in Conduit's notation "items/[0]/partitions/[1]/...") below
/// \c root, and its parent.
std::pair<const conduit::Node*, std::string> ResolveLeaf(const conduit::Node& root,
                                                         const std::string& path)
{
  std::vector<std::string> segments;
  size_t begin = 0;
  while (begin <= path.size())
  {
    size_t end = path.find('/', begin);
    if (end == std::string::npos)
    {
      end = path.size();
    }
    if (end > begin)
    {
      segments.push_back(path.substr(begin, end - begin));
    }
    begin = end + 1;
  }
  if (segments.empty())
  {
    throw py::key_error("Fides IR: an empty path names no array");
  }
  const conduit::Node* parent = &root;
  for (size_t i = 0; i + 1 < segments.size(); ++i)
  {
    parent = &ChildAt(*parent, segments[i]);
  }
  const std::string& key = segments.back();
  if (!parent->dtype().is_object() || !parent->has_child(key))
  {
    // A list entry is reached with ChildAt for the message, which also
    // covers a key that does not exist.
    const conduit::Node& child = ChildAt(*parent, key);
    throw py::key_error("Fides IR: " + Where(child) +
                        " is a list entry, not an array: name the array below it");
  }
  return { parent, key };
}

py::dtype DtypeOf(fides::DataType type)
{
  switch (type)
  {
    case fides::DataType::Float32:
      return py::dtype("float32");
    case fides::DataType::Float64:
      return py::dtype("float64");
    case fides::DataType::Int8:
      return py::dtype("int8");
    case fides::DataType::Int16:
      return py::dtype("int16");
    case fides::DataType::Int32:
      return py::dtype("int32");
    case fides::DataType::Int64:
      return py::dtype("int64");
    case fides::DataType::UInt8:
      return py::dtype("uint8");
    case fides::DataType::UInt16:
      return py::dtype("uint16");
    case fides::DataType::UInt32:
      return py::dtype("uint32");
    case fides::DataType::UInt64:
      return py::dtype("uint64");
  }
  throw std::runtime_error("unknown fides::DataType");
}

/// The fides::DataType of a numpy element type in the machine's byte order,
/// or false for one the IR does not hold (bool, complex, object, ...).
bool DataTypeOf(const py::dtype& dtype, fides::DataType& type)
{
  const char kind = dtype.kind();
  const auto size = dtype.itemsize();
  struct Entry
  {
    char Kind;
    py::ssize_t Size;
    fides::DataType Type;
  };
  static const Entry entries[] = {
    { 'f', 4, fides::DataType::Float32 }, { 'f', 8, fides::DataType::Float64 },
    { 'i', 1, fides::DataType::Int8 },    { 'i', 2, fides::DataType::Int16 },
    { 'i', 4, fides::DataType::Int32 },   { 'i', 8, fides::DataType::Int64 },
    { 'u', 1, fides::DataType::UInt8 },   { 'u', 2, fides::DataType::UInt16 },
    { 'u', 4, fides::DataType::UInt32 },  { 'u', 8, fides::DataType::UInt64 },
  };
  for (const auto& e : entries)
  {
    if (e.Kind == kind && e.Size == size)
    {
      type = e.Type;
      return true;
    }
  }
  return false;
}

/// The bulk leaf at \c path of \c builder's IR as a read-only numpy array
/// over fides::BufferFromNode's Buffer, shaped (n,) or (n, components).
/// Its base holds that Buffer's owner only, as a Buffer does in C++: the
/// array may outlive the IR and everything else read with it. A strided or
/// byte-swapped leaf comes back as a compacted copy.
///
/// A leaf the IR does not own (one stored in the Conduit node itself, or a
/// bare set_external) comes back as a copy too. A view of it would have to
/// keep the whole tree alive, and binding such a view into the same IR
/// would then make the IR keep itself alive forever.
py::array ArrayFromIR(const fides::OutputBuilder& builder, const std::string& path)
{
  const auto leafRef = ResolveLeaf(builder.GetOutputNode(), path);
  const conduit::Node& parent = *leafRef.first;
  const std::string& key = leafRef.second;
  const conduit::Node& leaf = parent.child(key);
  const conduit::DataType& dt = leaf.dtype();
  if (!dt.is_number())
  {
    throw py::type_error("Fides IR: " + Where(leaf) + " is not a numeric array (it holds " +
                         dt.name() + ")");
  }
  py::array array;
  if (dt.number_of_elements() == 0)
  {
    array = py::array(py::dtype(conduit::DataType::id_to_name(dt.id())), 0);
  }
  else
  {
    fides::Buffer buffer = fides::BufferFromNode(builder, parent, key);
    const void* first = leaf.element_ptr(0);
    const bool owned = buffer.Data.get() != first ||
      builder.LookupBufferLifetime(const_cast<void*>(first)) != nullptr;

    const auto n = static_cast<py::ssize_t>(buffer.NumValues);
    const auto c = static_cast<py::ssize_t>(buffer.NumComponents);
    const auto item = static_cast<py::ssize_t>(fides::SizeOfDataType(buffer.Type));
    std::vector<py::ssize_t> shape = { n };
    std::vector<py::ssize_t> strides = { item };
    if (c != 1)
    {
      shape = { n, c };
      strides = { c * item, item };
    }
    if (owned)
    {
      auto* owner = new std::shared_ptr<void>(buffer.Data);
      py::capsule base(owner, [](void* p) { delete static_cast<std::shared_ptr<void>*>(p); });
      array = py::array(DtypeOf(buffer.Type), shape, strides, buffer.Data.get(), base);
    }
    else
    {
      // Without a base, numpy copies the data.
      array = py::array(DtypeOf(buffer.Type), shape, strides, buffer.Data.get());
    }
  }
  // IR buffers are read-only views (docs/dev/ir.md).
  array.attr("setflags")(py::arg("write") = false);
  return array;
}

/// The array at \c path as fides::MaterializeArray gives it: a bulk leaf as
/// ArrayFromIR returns it, an array descriptor computed into a new array
/// that the numpy array owns.
py::array MaterializeFromIR(const fides::OutputBuilder& builder, const std::string& path)
{
  const auto leafRef = ResolveLeaf(builder.GetOutputNode(), path);
  if (!fides::IsArrayDescriptor(*leafRef.first, leafRef.second))
  {
    return ArrayFromIR(builder, path);
  }
  const fides::Buffer buffer = fides::MaterializeArray(builder, *leafRef.first, leafRef.second);
  const auto n = static_cast<py::ssize_t>(buffer.NumValues);
  const auto c = static_cast<py::ssize_t>(buffer.NumComponents);
  const auto item = static_cast<py::ssize_t>(fides::SizeOfDataType(buffer.Type));
  std::vector<py::ssize_t> shape = { n };
  std::vector<py::ssize_t> strides = { item };
  if (c != 1)
  {
    shape = { n, c };
    strides = { c * item, item };
  }
  py::array array;
  if (!buffer.Data)
  {
    array = py::array(DtypeOf(buffer.Type), shape, strides);
  }
  else
  {
    auto* owner = new std::shared_ptr<void>(buffer.Data);
    py::capsule base(owner, [](void* p) { delete static_cast<std::shared_ptr<void>*>(p); });
    array = py::array(DtypeOf(buffer.Type), shape, strides, buffer.Data.get(), base);
  }
  array.attr("setflags")(py::arg("write") = false);
  return array;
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
  auto anyAssociation = [&out](const std::string& name) {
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
    else if (name == "read_as_multiblock")
    {
      md.Set(fides::keys::READ_AS_MULTIBLOCK(), fides::metadata::Bool(value.cast<bool>()));
    }
    else if (name == "plane_insertion" || name == "add_r_field" || name == "add_phi_field" ||
             name == "add_psi_field" || name == "fusion_periodic_cellset")
    {
      // Options of the Viskores importer (fides::ToViskores), which does
      // every fusion transformation; a read ignores them.
      throw py::key_error("'" + name +
                          "' is an option of the Viskores importer (fides::ToViskores), not a "
                          "read selection: the IR a read returns does not depend on it");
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
    auto tryGet = [&](auto tag) -> bool {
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

// --- Capsules: the IR across extension modules ------------------------------

/// Other extension modules that produce or consume the IR in C++ (an
/// asynchronous service, for example) exchange it with these bindings as a
/// PyCapsule with this name. Its pointer is a heap-allocated
/// std::shared_ptr<fides::OutputBuilder>, which the capsule deletes. A module
/// that receives one copies the shared_ptr and so shares ownership of the
/// builder. Both sides must link the same libfides_core.
constexpr const char* BuilderCapsuleName = "fides.OutputBuilder";

py::capsule BuilderToCapsule(std::shared_ptr<fides::OutputBuilder> builder)
{
  auto* holder = new std::shared_ptr<fides::OutputBuilder>(std::move(builder));
  return py::capsule(holder, BuilderCapsuleName, [](PyObject* capsule) {
    delete static_cast<std::shared_ptr<fides::OutputBuilder>*>(
      PyCapsule_GetPointer(capsule, BuilderCapsuleName));
  });
}

std::shared_ptr<fides::OutputBuilder> BuilderFromCapsule(const py::capsule& capsule)
{
  if (capsule.name() == nullptr || std::string(capsule.name()) != BuilderCapsuleName)
  {
    throw py::type_error(std::string("expected a capsule named '") + BuilderCapsuleName + "'");
  }
  auto* holder = capsule.get_pointer<std::shared_ptr<fides::OutputBuilder>>();
  if (holder == nullptr || !*holder)
  {
    throw py::value_error("the capsule holds no OutputBuilder");
  }
  return *holder;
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
  size_t NumberOfItems() const { return NumberOfItemsOf(*this->Builder); }
  py::array Array(const std::string& path) const { return ArrayFromIR(*this->Builder, path); }
  py::array Materialize(const std::string& path) const
  {
    return MaterializeFromIR(*this->Builder, path);
  }
  const std::shared_ptr<fides::OutputBuilder>& GetBuilder() const { return this->Builder; }

  static size_t NumberOfItemsOf(const fides::OutputBuilder& builder)
  {
    const conduit::Node& root = builder.GetOutputNode();
    return root.has_child("items") ? static_cast<size_t>(root["items"].number_of_children()) : 0;
  }

private:
  std::shared_ptr<fides::OutputBuilder> Builder;
  py::object View = py::none();
};

// --- IR: an IR built in Python ---------------------------------------------

/// fides::OutputBuilder for Python: the structure is built with Conduit's
/// API on the nodes this hands out, and bulk arrays are attached with
/// bind(), which makes the IR keep them alive (OutputBuilder::BindBuffer),
/// so that no caller has to hold on to them until the IR is written.
class IR
{
public:
  IR()
    : Builder(std::make_shared<fides::OutputBuilder>())
  {
  }

  /// The root of the IR. Like the nodes add_item and add_partition return,
  /// and like every child Conduit's Python API returns, it does not own
  /// the tree: it is valid while this IR is.
  py::object Node() const { return WrapNode(this->Root()); }

  py::object AddItem(const py::object& name)
  {
    conduit::Node& item = this->Builder->AddItem();
    if (!name.is_none())
    {
      item["name"] = py::str(name).cast<std::string>();
    }
    return WrapNode(item);
  }

  py::object AddPartition(const py::object& item)
  {
    return WrapNode(this->Builder->AddPartition(this->Own(item, "item")));
  }

  void Bind(const py::object& parent, const std::string& key, const py::object& values)
  {
    conduit::Node& node = this->Own(parent, "parent");
    py::array array = py::array::ensure(values);
    if (!array)
    {
      throw py::type_error("bind: expected a numpy array (or anything numpy.asarray accepts)");
    }
    if (array.ndim() != 1 && array.ndim() != 2)
    {
      throw py::value_error("bind: expected an (n,) or an (n, components) array, got " +
                            std::to_string(array.ndim()) + " dimensions");
    }
    fides::DataType type;
    if (!DataTypeOf(array.dtype(), type))
    {
      throw py::type_error("bind: the IR holds float32/64 and (u)int8/16/32/64 arrays, got " +
                           std::string(py::str(array.dtype())));
    }
    // A Buffer is contiguous and in the machine's byte order: any other
    // array (a slice, a column, a byte-swapped array) is bound as such a
    // copy, which the IR then keeps alive. A suitable array is bound as is.
    py::object native = array.dtype().attr("newbyteorder")("=");
    array = py::array::ensure(
      py::module_::import("numpy").attr("ascontiguousarray")(array, py::arg("dtype") = native));
    const auto numValues = static_cast<size_t>(array.shape(0));
    const int numComponents = array.ndim() == 2 ? static_cast<int>(array.shape(1)) : 1;
    if (numComponents < 1)
    {
      throw py::value_error("bind: an (n, components) array needs at least one component");
    }
    void* data = const_cast<void*>(array.data());
    fides::Buffer buffer(PinPython(std::move(array), data), numValues, numComponents, type);
    this->Builder->BindBuffer(node, key, buffer);
  }

  void SetAssembly(const py::object& tree) { this->Builder->SetAssembly(*NodeFromPython(tree)); }

  py::array Array(const std::string& path) const { return ArrayFromIR(*this->Builder, path); }

  std::string ToYaml() const { return this->Builder->DumpAsYaml(); }
  size_t NumberOfItems() const { return Data::NumberOfItemsOf(*this->Builder); }
  const std::shared_ptr<fides::OutputBuilder>& GetBuilder() const { return this->Builder; }

private:
  conduit::Node& Root() const
  {
    // The builder hands out its tree read-only; an IR built in Python is
    // edited through Conduit's API, as a C++ producer edits the nodes
    // AddItem and AddPartition return.
    return const_cast<conduit::Node&>(this->Builder->GetOutputNode());
  }

  /// The conduit::Node behind \c obj, which must be a node of this IR.
  conduit::Node& Own(const py::object& obj, const std::string& what) const
  {
    conduit::Node* node = NodeFromPython(obj);
    const conduit::Node* root = node;
    while (root->parent() != nullptr)
    {
      root = root->parent();
    }
    if (root != &this->Root())
    {
      throw py::value_error(what +
                            " is not a node of this IR: use the nodes its add_item, "
                            "add_partition and node return, or nodes below them");
    }
    return *node;
  }

  std::shared_ptr<fides::OutputBuilder> Builder;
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
  /// A Data or an IR hands over its builder; a conduit.Node is adopted
  /// zero-copy, its leaves borrowed.
  static std::shared_ptr<fides::OutputBuilder> BuilderFromPython(const py::object& obj)
  {
    if (py::isinstance<Data>(obj))
    {
      return obj.cast<const Data&>().GetBuilder();
    }
    if (py::isinstance<IR>(obj))
    {
      return obj.cast<const IR&>().GetBuilder();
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
    py::module_::import("atexit").attr("register")(py::cpp_function([]() {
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
    .def("array",
         &Data::Array,
         py::arg("path"),
         "The array at `path` (\"items/0/partitions/1/fields/0/values\"; positions may "
         "also be written [0]) as a read-only numpy array, shaped (n,) or (n, components). "
         "Zero-copy: its base keeps that array's memory alive and nothing else, so it may "
         "outlive this Data, the Reader and the rest of the read. A strided or byte-swapped "
         "array comes back as a compacted copy, and so does an array the IR does not own "
         "(stored in the Conduit node itself, such as dims).")
    .def("materialize",
         &Data::Materialize,
         py::arg("path"),
         "The values of the array at `path`, as array() gives them for a stored array. An "
         "array descriptor (a node with a `kind`: soa, constant, counting, uniform, cartesian, "
         "view, strided, permutation, concatenate; docs/dev/tack-layout.md) is computed "
         "into a new read-only numpy array shaped (num_tuples,) or (num_tuples, "
         "num_components).")
    .def_property_readonly("number_of_items", &Data::NumberOfItems)
    .def("to_yaml", &Data::ToYaml)
    .def_static(
      "from_capsule",
      [](const py::capsule& capsule) { return Data(BuilderFromCapsule(capsule)); },
      py::arg("capsule"),
      "Wrap an IR another extension module produced in C++, handed over as a "
      "'fides.OutputBuilder' capsule (see capsule()). Zero-copy: the Data shares "
      "ownership of the builder.")
    .def(
      "capsule",
      [](const Data& d) { return BuilderToCapsule(d.GetBuilder()); },
      "This IR as a 'fides.OutputBuilder' capsule: a heap-allocated "
      "std::shared_ptr<fides::OutputBuilder> that the capsule deletes. For handing the IR "
      "to another extension module that links the same libfides_core.")
    .def("__repr__", [](const Data& d) {
      return "<fides.Data with " + std::to_string(d.NumberOfItems()) + " item(s)>";
    });

  py::class_<IR>(m,
                 "IR",
                 "An intermediate representation built in Python for Writer.write(). Build the "
                 "structure with Conduit's API on the nodes add_item and add_partition return "
                 "and attach bulk arrays with bind(), which keeps them alive.")
    .def(py::init<>())
    .def_property_readonly("node",
                           &IR::Node,
                           "The root conduit.Node of the IR. Like the nodes add_item and "
                           "add_partition return (and every child Conduit hands out), it does "
                           "not own the tree: keep this IR alive while using it.")
    .def("add_item",
         &IR::AddItem,
         py::arg("name") = py::none(),
         "Append a collection item (items/[i]), named for the assembly when `name` is given, "
         "and return its node.")
    .def("add_partition",
         &IR::AddPartition,
         py::arg("item"),
         "Append a partition to `item` (a node add_item returned) and return its node.")
    .def("bind",
         &IR::Bind,
         py::arg("parent"),
         py::arg("key"),
         py::arg("values"),
         "Attach `values` as parent[key] without copying, and keep it alive as long as the "
         "IR or any array read from it. An (n, components) array also writes "
         "parent[key + '_num_components']. An array that is not contiguous or not in the "
         "machine's byte order is bound as a contiguous copy. An empty array is bound as a "
         "typed zero-length leaf, as by OutputBuilder::BindBuffer. `parent` must be a node "
         "of this IR.")
    .def("set_assembly",
         &IR::SetAssembly,
         py::arg("tree"),
         "Copy an assembly tree ({name, children[], datasets[]}) into the IR's /assembly.")
    .def("array", &IR::Array, py::arg("path"), "The array at `path` as Data.array returns it.")
    .def(
      "capsule",
      [](const IR& ir) { return BuilderToCapsule(ir.GetBuilder()); },
      "This IR as a 'fides.OutputBuilder' capsule, as Data.capsule().")
    .def_property_readonly("number_of_items", &IR::NumberOfItems)
    .def("to_yaml", &IR::ToYaml)
    .def("__repr__", [](const IR& ir) {
      return "<fides.IR with " + std::to_string(ir.NumberOfItems()) + " item(s)>";
    });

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
         "group_selection, dataset_selection, read_as_multiblock}) and return "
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
         "Write a Data (from Reader.read), an IR or a conduit.Node in the IR layout for the "
         "current step. The object is kept alive until end_step(). The arrays a conduit.Node "
         "only references (set_external) are borrowed: keep them alive until end_step(), or "
         "build an IR, whose bind() keeps them alive.")
    .def("end_step", &Writer::EndStep)
    .def("close", &Writer::Close)
    .def_property_readonly("is_step_open", &Writer::IsStepOpen)
    .def_static("generate_schema",
                &Writer::GenerateSchema,
                py::arg("data"),
                "The JSON data model the writer embeds for this IR.");
}
