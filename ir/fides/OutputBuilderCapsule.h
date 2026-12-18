//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_OutputBuilderCapsule_H_
#define fides_OutputBuilderCapsule_H_

/// \file
/// The Fides IR between Python extension modules (docs/dev/ir.md, "Python").
///
/// An IR crosses from one extension module to another as a PyCapsule named
/// "fides.OutputBuilder", whose pointer is a heap-allocated
/// std::shared_ptr<fides::OutputBuilder> that the capsule deletes. The
/// receiver copies the shared_ptr: ownership is shared, not transferred.
/// fides_ir.IR.capsule() and fides_ir.Data.capsule() make one, and
/// fides_ir.Data.from_capsule() takes one; a C++ extension module uses the
/// functions below to do the same. Both sides must use the same libfides_ir.
///
/// Header-only, for code that includes Python.h: libfides_ir itself does not
/// depend on Python. Call these with the GIL held. Limited-API (abi3) safe.

#include <Python.h>

#include <fides/OutputBuilder.h>

#include <memory>
#include <utility>

namespace fides
{

inline constexpr const char* OutputBuilderCapsuleName = "fides.OutputBuilder";

/// A new reference to a capsule that shares ownership of \c builder, or
/// nullptr with a Python exception set.
inline PyObject* OutputBuilderToCapsule(std::shared_ptr<OutputBuilder> builder)
{
  if (!builder)
  {
    PyErr_SetString(PyExc_ValueError, "no OutputBuilder to put in a capsule");
    return nullptr;
  }
  auto* holder = new std::shared_ptr<OutputBuilder>(std::move(builder));
  PyObject* capsule = PyCapsule_New(holder, OutputBuilderCapsuleName, [](PyObject* c) {
    delete static_cast<std::shared_ptr<OutputBuilder>*>(
      PyCapsule_GetPointer(c, OutputBuilderCapsuleName));
  });
  if (capsule == nullptr)
  {
    delete holder;
  }
  return capsule;
}

/// The builder in \c capsule, shared with it, or an empty pointer with a
/// Python exception set when \c capsule is not a "fides.OutputBuilder"
/// capsule.
inline std::shared_ptr<OutputBuilder> OutputBuilderFromCapsule(PyObject* capsule)
{
  if (!PyCapsule_IsValid(capsule, OutputBuilderCapsuleName))
  {
    PyErr_Format(PyExc_TypeError, "expected a capsule named '%s'", OutputBuilderCapsuleName);
    return {};
  }
  auto* holder = static_cast<std::shared_ptr<OutputBuilder>*>(
    PyCapsule_GetPointer(capsule, OutputBuilderCapsuleName));
  if (holder == nullptr || !*holder)
  {
    PyErr_SetString(PyExc_ValueError, "the capsule holds no OutputBuilder");
    return {};
  }
  return *holder;
}

/// The builder of \c obj, shared with it: \c obj is a "fides.OutputBuilder"
/// capsule, or an object whose capsule() method returns one (fides_ir.IR,
/// fides_ir.Data). An empty pointer with a Python exception set otherwise.
inline std::shared_ptr<OutputBuilder> OutputBuilderFromPython(PyObject* obj)
{
  if (PyCapsule_CheckExact(obj))
  {
    return OutputBuilderFromCapsule(obj);
  }
  if (!PyObject_HasAttrString(obj, "capsule"))
  {
    // %R of the type: its fields are not part of the limited API
    PyErr_Format(PyExc_TypeError,
                 "expected a fides_ir.IR, a fides_ir.Data or a '%s' capsule, got %R",
                 OutputBuilderCapsuleName,
                 reinterpret_cast<PyObject*>(Py_TYPE(obj)));
    return {};
  }
  PyObject* capsule = PyObject_CallMethod(obj, "capsule", nullptr);
  if (capsule == nullptr)
  {
    return {};
  }
  std::shared_ptr<OutputBuilder> builder = OutputBuilderFromCapsule(capsule);
  Py_DECREF(capsule);
  return builder;
}

} // namespace fides

#endif // fides_OutputBuilderCapsule_H_
