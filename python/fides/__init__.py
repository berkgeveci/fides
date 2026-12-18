"""Python bindings for Fides.

Fides reads ADIOS2 files or streams (or in-memory Conduit nodes) described
by a JSON data model into a backend-agnostic intermediate representation, a
``conduit.Node`` tree whose layout is documented in ``docs/dev/ir.md``, and
writes such trees back to ADIOS2.

    import fides
    reader = fides.Reader("model.json")
    reader.set_data_source_path("source", "data.bp")
    meta = reader.read_metadata()
    data = reader.read({"step_selection": 0})
    node = data.node          # conduit.Node, zero-copy view of the read arrays

    density = data.array("items/0/partitions/0/fields/0/values")

    ir = fides.IR()
    part = ir.add_partition(ir.add_item())
    ...                       # structure with Conduit's API on `part`
    field = part["fields"].append()
    field["name"] = "density"
    field["association"] = "points"
    ir.bind(field, "values", density)   # the IR keeps `density` alive

    writer = fides.Writer("out.bp")
    writer.begin_step()
    writer.write(ir)          # an IR, a Data or any conduit.Node in the IR layout
    writer.end_step()
    writer.close()

``fides.IR`` and ``fides.Data`` are the ``fides_ir`` package's ``IR`` and
``Data``: the IR is its own package, which code that builds or reads IRs
without reading or writing files can use alone.

Ownership follows the C++ rules of ``docs/dev/ir.md``. ``data.array(path)``
is a read-only numpy array whose base keeps that one array's memory alive,
so it may outlive ``data``, ``reader`` and the rest of the read.
``ir.bind(parent, key, array)`` makes the IR keep ``array`` alive.

``data.node`` keeps everything the read produced alive (it may outlive
``data`` and ``reader``). As with any ``conduit.Node``, children and numpy
arrays fetched from it are views into it: keep the node alive while they are
in use, use ``data.array``, or take an independent deep copy with
``data.copy()``. A plain ``conduit.Node`` handed to ``Writer.write`` only
borrows the arrays it references with ``set_external``: keep them alive until
``end_step``.

MPI: an install may carry one build of the bindings per MPI ABI next to the
serial one (fides/_mpich/, fides/_openmpi/, ... from the fides-io-mpi wheel).
The MPI build is used when ``mpi4py.MPI`` was imported before ``fides`` (or
``CONDUIT_MPI_ABI`` names the ABI); it accepts mpi4py communicators in the
``Reader`` / ``Writer`` constructors.
"""

import importlib

# conduit must be importable: the bindings hand out conduit.Node objects and
# use Conduit's Python C API to accept them.
import conduit  # noqa: F401

# The IR's types: the reader returns fides_ir.Data, the writer takes them.
import fides_ir


def _load():
    try:
        from conduit._mpi_abi import mpi_abi
    except ImportError:  # older conduit: no MPI variant support
        mpi_abi = lambda: None  # noqa: E731
    abi = mpi_abi()
    if abi is not None:
        try:
            return importlib.import_module(f"{__name__}._{abi}._fides")
        except ImportError:
            pass  # no MPI build for this ABI installed: fall back to the default
    return importlib.import_module(f"{__name__}._fides")


_fides = _load()

# Whether the loaded bindings were compiled with MPI: reported by the module
# itself, so it is right for a plain MPI-enabled build as well as for the
# per-ABI builds of the fides-io-mpi wheel.
is_built_with_mpi = _fides.is_built_with_mpi

Data = fides_ir.Data
IR = fides_ir.IR
InputType = _fides.InputType
Reader = _fides.Reader
StepStatus = _fides.StepStatus
Writer = _fides.Writer
__version__ = _fides.__version__

__all__ = ["Data", "IR", "InputType", "Reader", "StepStatus", "Writer", "__version__",
           "is_built_with_mpi"]
