//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Python bindings for the Fides intermediate representation (fides_ir):
// fides_ir.IR, an IR built in Python, and fides_ir.Data, an IR handed to
// Python (by fides.Reader.read(), or as a capsule by another extension
// module). Ownership follows the C++ rules of docs/dev/ir.md: Data.array()
// hands out one buffer that keeps only its own memory alive, IR.bind() makes
// the IR keep a bound array alive (OutputBuilder::BindBuffer).

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <fides/IRDecode.h>
#include <fides/IRTypes.h>
#include <fides/OutputBuilder.h>
#include <fides/OutputBuilderCapsule.h>

#include "fides_ir_python_common.h"

#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace py = pybind11;

namespace
{

using namespace fides_python;

// --- IR views as conduit.Node ----------------------------------------------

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
    ns["__module__"] = "fides_ir";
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

// --- Capsules: the IR across extension modules ------------------------------

/// The IR of \c builder as a "fides.OutputBuilder" capsule
/// (fides/OutputBuilderCapsule.h).
py::capsule BuilderToCapsule(std::shared_ptr<fides::OutputBuilder> builder)
{
  PyObject* capsule = fides::OutputBuilderToCapsule(std::move(builder));
  if (capsule == nullptr)
  {
    throw py::error_already_set();
  }
  return py::reinterpret_steal<py::capsule>(capsule);
}

std::shared_ptr<fides::OutputBuilder> BuilderFromCapsule(const py::capsule& capsule)
{
  auto builder = fides::OutputBuilderFromCapsule(capsule.ptr());
  if (!builder)
  {
    throw py::error_already_set();
  }
  return builder;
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
  py::array Materialize(const std::string& path) const
  {
    return MaterializeFromIR(*this->Builder, path);
  }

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

} // anonymous namespace

PYBIND11_MODULE(_fides_ir, m)
{
  m.doc() = "The Fides intermediate representation: build, read and hand over an IR";
  m.attr("__version__") = FIDES_PY_VERSION;
  m.attr("capsule_name") = fides::OutputBuilderCapsuleName;

  py::class_<Data>(m,
                   "Data",
                   "An intermediate representation handed to Python, read-only: what "
                   "fides.Reader.read() returns, or an IR another extension module produced "
                   "(Data.from_capsule).")
    .def_property_readonly("node",
                           &Data::Node,
                           "Zero-copy conduit.Node view of the IR (docs/dev/ir.md). The node "
                           "keeps the data it views alive, so it may outlive this Data (and "
                           "the Reader that read it). Children and numpy arrays fetched from "
                           "it are views too: keep the node (or this Data) alive while using "
                           "them, or use copy().")
    .def("copy",
         &Data::Copy,
         "An independent conduit.Node holding a deep copy of the IR (arrays included).")
    .def("array",
         &Data::Array,
         py::arg("path"),
         "The array at `path` (\"items/0/partitions/1/fields/0/values\"; positions may "
         "also be written [0]) as a read-only numpy array, shaped (n,) or (n, components). "
         "Zero-copy: its base keeps that array's memory alive and nothing else, so it may "
         "outlive this Data and everything else that holds the IR. A strided or byte-swapped "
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
      "to another extension module that links the same libfides_ir "
      "(fides/OutputBuilderCapsule.h).")
    .def("__repr__", [](const Data& d) {
      return "<fides_ir.Data with " + std::to_string(d.NumberOfItems()) + " item(s)>";
    });

  py::class_<IR>(m,
                 "IR",
                 "An intermediate representation built in Python, for fides.Writer.write() "
                 "or any other consumer. Build the structure with Conduit's API on the nodes "
                 "add_item and add_partition return and attach bulk arrays with bind(), "
                 "which keeps them alive.")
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
    .def("materialize",
         &IR::Materialize,
         py::arg("path"),
         "The values of the array at `path` as Data.materialize returns them.")
    .def(
      "capsule",
      [](const IR& ir) { return BuilderToCapsule(ir.GetBuilder()); },
      "This IR as a 'fides.OutputBuilder' capsule, as Data.capsule().")
    .def_property_readonly("number_of_items", &IR::NumberOfItems)
    .def("to_yaml", &IR::ToYaml)
    .def("__repr__", [](const IR& ir) {
      return "<fides_ir.IR with " + std::to_string(ir.NumberOfItems()) + " item(s)>";
    });
}
