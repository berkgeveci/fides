//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Helpers shared by the fides_ir and fides Python modules: Conduit's Python
// C API and the pinning of Python objects that C++ shares. Private to the
// two modules (not installed); each compiles its own copy.

#ifndef fides_ir_python_common_h
#define fides_ir_python_common_h

#include <nanobind/nanobind.h>

#include <conduit.hpp>
#include <conduit_python.hpp>

#include <nanobind/stl/string.h>

#include <memory>
#include <string>
#include <utility>

namespace fides_python
{

namespace nb = nanobind;

// --- Conduit interop -------------------------------------------------------

inline void EnsureConduitApi()
{
  static bool imported = false;
  if (!imported)
  {
    if (import_conduit() < 0)
    {
      throw nb::python_error();
    }
    imported = true;
  }
}

inline conduit::Node* NodeFromPython(nb::handle obj)
{
  EnsureConduitApi();
  if (!PyConduit_Node_Check(obj.ptr()))
  {
    throw nb::type_error("expected a conduit.Node");
  }
  return PyConduit_Node_Get_Node_Ptr(obj.ptr());
}

/// A new conduit.Node owned by Python holding a deep copy of \c src.
inline nb::object CopyNodeToPython(const conduit::Node& src)
{
  EnsureConduitApi();
  PyObject* obj = PyConduit_Node_Python_Create();
  if (!obj)
  {
    throw nb::python_error();
  }
  PyConduit_Node_Get_Node_Ptr(obj)->set(src);
  return nb::steal<nb::object>(obj);
}

/// \c ptr, which points into the Python object \c obj, as a shared_ptr
/// that keeps \c obj referenced until the last copy is gone, wherever and
/// whenever that happens.
inline std::shared_ptr<void> PinPython(nb::object obj, void* ptr)
{
  struct Holder
  {
    explicit Holder(nb::object o)
      : Object(std::move(o))
    {
    }
    ~Holder()
    {
      if (Py_IsInitialized())
      {
        nb::gil_scoped_acquire gil;
        this->Object = nb::object();
      }
      else
      {
        // The interpreter is gone; there is nothing left to release into.
        this->Object.release();
      }
    }
    nb::object Object;
  };
  auto holder = std::make_shared<Holder>(std::move(obj));
  return std::shared_ptr<void>(holder, ptr);
}

/// Shares ownership of a Python conduit.Node with C++.
inline std::shared_ptr<conduit::Node> ShareNodeFromPython(const nb::object& obj)
{
  conduit::Node* ptr = NodeFromPython(obj);
  return std::static_pointer_cast<conduit::Node>(PinPython(obj, ptr));
}

/// A conduit.Node wrapping \c node without owning it, like the children
/// Conduit's Python API returns: valid while the tree holding \c node is.
inline nb::object WrapNode(conduit::Node& node)
{
  EnsureConduitApi();
  PyObject* obj = PyConduit_Node_Python_Wrap(&node, 0);
  if (!obj)
  {
    throw nb::python_error();
  }
  return nb::steal<nb::object>(obj);
}

/// str(obj), as a std::string.
inline std::string ToString(nb::handle obj)
{
  return nb::cast<std::string>(nb::str(obj));
}

/// The name of obj's type, for messages.
inline std::string TypeName(nb::handle obj)
{
  return ToString(obj.type().attr("__name__"));
}

} // namespace fides_python

#endif // fides_ir_python_common_h
