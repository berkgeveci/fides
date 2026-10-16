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

    writer = fides.Writer("out.bp")
    writer.begin_step()
    writer.write(node)        # any conduit.Node in the IR layout, or a Data
    writer.end_step()
    writer.close()

``data.node`` keeps the arrays it views alive on its own (it may outlive
``data`` and ``reader``). As with any ``conduit.Node``, children and numpy
arrays fetched from it are views into it: keep the node alive while they are
in use, or take an independent deep copy with ``data.copy()``.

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

Data = _fides.Data
InputType = _fides.InputType
Reader = _fides.Reader
StepStatus = _fides.StepStatus
Writer = _fides.Writer
__version__ = _fides.__version__

__all__ = ["Data", "InputType", "Reader", "StepStatus", "Writer", "__version__",
           "is_built_with_mpi"]
