"""The Fides intermediate representation (IR) in Python.

An IR is a ``conduit.Node`` tree laid out as ``docs/dev/ir.md`` describes
(a data set is the tack layout's: a geometry, cell entries and fields in
spaces), together with the owners of the arrays it references. This package
builds and reads IRs without the rest of Fides: it needs Conduit and numpy
only. Fides' reader returns ``fides_ir.Data`` and its writer takes
``fides_ir.IR``; any other producer or consumer can use them too.

    import numpy as np
    import fides_ir

    ir = fides_ir.IR()
    part = ir.add_partition(ir.add_item("mesh"))
    part["geometry/space/family"] = "H1"
    ir.bind(part.fetch("geometry"), "values", points)   # (n, 3), not copied
    del points                                          # the IR keeps it alive

    values = ir.array("items/0/partitions/0/geometry/values")  # read-only view

Ownership: ``ir.bind(parent, key, array)`` makes the IR keep ``array``
alive. ``ir.array(path)`` and ``data.array(path)`` return read-only numpy
arrays whose base keeps that one array alive, so they may outlive the IR.
Nodes from ``ir.node`` or ``data.node`` and their children are Conduit
views: valid while the IR (or the ``Data.node`` they came from) is.

Between extension modules an IR travels as a ``"fides.OutputBuilder"``
capsule (``ir.capsule()``, ``data.capsule()``, ``Data.from_capsule(c)``);
C++ code takes one with ``fides/OutputBuilderCapsule.h``. Ownership is
shared, not transferred.
"""

# conduit must be importable: the bindings hand out conduit.Node objects and
# use Conduit's Python C API to accept them.
import conduit  # noqa: F401

from . import _fides_ir

Data = _fides_ir.Data
IR = _fides_ir.IR
capsule_name = _fides_ir.capsule_name
__version__ = _fides_ir.__version__

__all__ = ["Data", "IR", "capsule_name", "__version__"]
