#!/usr/bin/env python
"""Tests for the fides_ir Python package on its own.

usage: test_fides_ir.py

Builds and reads IRs with fides_ir alone (no reader, no writer, no ADIOS2),
and checks who keeps the arrays alive: the IR, the arrays read from it, and
the Data on the other side of a capsule. Fails if anything imports fides.
"""

import ctypes
import gc
import sys
import weakref

import numpy as np

import conduit
import fides_ir


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def collected(ref):
    gc.collect()
    return ref() is None


def mesh(ir, n=1000):
    """An IR with one partition whose points are a bound (n, 3) array."""
    part = ir.add_partition(ir.add_item("mesh"))
    part["geometry/space/family"] = "H1"
    points = np.random.default_rng(0).random((n, 3))
    ir.bind(part.fetch("geometry"), "values", points)
    return part, points


GEOMETRY = "items/0/partitions/0/geometry/values"


def test_bind_and_views():
    ir = fides_ir.IR()
    _, points = mesh(ir)
    expected = points.copy()
    ref = weakref.ref(points)
    address = points.__array_interface__["data"][0]
    del points
    check(not collected(ref), "the IR keeps a bound array alive")

    values = ir.array(GEOMETRY)
    check(values.__array_interface__["data"][0] == address, "ir.array does not copy")
    check(not values.flags.writeable, "IR arrays are read-only")
    check(values.shape == (1000, 3), "an (n, 3) array comes back as (n, 3)")
    first = ir.node.fetch("items").child(0).fetch("partitions").child(0)
    check(int(first["geometry/values_num_components"]) == 3,
          "bind writes values_num_components")

    del first, ir
    check(not collected(ref), "an array read from the IR keeps its buffer after the IR is gone")
    view = values[::2]
    del values
    check(not collected(ref), "a numpy view of it does too")
    check(np.array_equal(view, expected[::2]), "the values survive")
    del view
    check(collected(ref), "the last view frees the bound array")


def test_capsule_between_owners():
    # Python to Python, as between two libraries: the IR travels as a
    # "fides.OutputBuilder" capsule and the other side reads it as a Data.
    check(fides_ir.capsule_name == "fides.OutputBuilder", "the capsule's name")
    ir = fides_ir.IR()
    _, points = mesh(ir)
    ref = weakref.ref(points)
    del points
    capsule = ir.capsule()
    check(type(capsule).__name__ == "PyCapsule", "capsule() returns a PyCapsule")
    del ir
    check(not collected(ref), "the capsule keeps the IR")

    data = fides_ir.Data.from_capsule(capsule)
    del capsule
    check(not collected(ref), "the Data keeps the IR")
    check(data.number_of_items == 1 and "Data" in repr(data), "the same IR")
    node = data.node
    del data
    check(isinstance(node, conduit.Node), "Data.node is a conduit.Node")
    check(not collected(ref), "Data.node keeps the IR")
    empty = fides_ir.Data.from_capsule(fides_ir.IR().capsule())
    again = fides_ir.Data.from_capsule(empty.capsule())
    check(again.number_of_items == 0, "a Data's capsule hands over its IR")
    del node, empty, again
    check(collected(ref), "the IR is freed with the last Data")

    new = ctypes.pythonapi.PyCapsule_New
    new.restype = ctypes.py_object
    new.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_void_p]
    for name in (b"not.fides", None):
        try:
            fides_ir.Data.from_capsule(new(ctypes.c_void_p(1), name, None))
        except TypeError:
            continue
        raise AssertionError(f"a capsule named {name} must be rejected")


def test_materialize_descriptor():
    # A descriptor (docs/dev/tack-layout.md, "Array descriptors") over bound
    # arrays: materialize computes it, array() refuses it.
    ir = fides_ir.IR()
    part = ir.add_partition(ir.add_item())
    soa = part.fetch("geometry/values")
    soa["kind"] = "soa"
    soa["dtype"] = "float64"
    soa["num_tuples"] = np.int64(4)
    soa["num_components"] = np.int64(3)
    axes = [np.arange(4.0) + 10 * c for c in range(3)]
    for a in axes:
        ir.bind(soa["components"].append(), "values", a)
    got = ir.materialize(GEOMETRY)
    check(np.array_equal(got, np.stack(axes, axis=1)), f"soa materialized: {got}")
    check(not got.flags.writeable, "a materialized array is read-only")
    data = fides_ir.Data.from_capsule(ir.capsule())
    check(np.array_equal(data.materialize(GEOMETRY), got), "Data.materialize agrees")
    stored = ir.materialize("items/0/partitions/0/geometry/values/components/0/values")
    check(np.shares_memory(stored, axes[0]), "a stored array is not copied by materialize")
    try:
        ir.array(GEOMETRY)
    except (TypeError, KeyError):
        pass
    else:
        raise AssertionError("array() of a descriptor must raise")


def test_rejects():
    ir = fides_ir.IR()
    p = ir.add_partition(ir.add_item())
    other = fides_ir.IR()
    for parent in (other.add_partition(other.add_item()), conduit.Node()):
        try:
            ir.bind(parent, "values", np.zeros(3))
        except ValueError:
            continue
        raise AssertionError("bind accepts only nodes of its own IR")
    for values, error in ((np.zeros(3, dtype=bool), TypeError),
                          (np.zeros((2, 2, 2)), ValueError),
                          (np.zeros(3, dtype=np.complex128), TypeError)):
        try:
            ir.bind(p, "values", values)
        except error:
            continue
        raise AssertionError(f"bind of {values.dtype} {values.shape} should raise {error.__name__}")
    for path in ("items/0/partitions/0/nothing", "", "items/0"):
        try:
            ir.array(path)
        except KeyError:
            continue
        raise AssertionError(f"array({path!r}) should raise KeyError")
    ir.bind(p, "empty", np.zeros(0, dtype=np.int32))
    check(ir.array("items/0/partitions/0/empty").dtype == np.int32,
          "an empty array is bound as a typed zero-length leaf")


def main(argv):
    print("fides_ir", fides_ir.__version__)
    test_bind_and_views()
    test_capsule_between_owners()
    test_materialize_descriptor()
    test_rejects()
    check("fides" not in sys.modules, "fides_ir must not import fides")
    print("all fides_ir tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
