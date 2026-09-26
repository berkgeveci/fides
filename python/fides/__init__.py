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
    node = data.node          # conduit.Node, zero-copy view; keep `data` alive

    writer = fides.Writer("out.bp")
    writer.begin_step()
    writer.write(node)        # any conduit.Node in the IR layout, or a Data
    writer.end_step()
    writer.close()
"""

# conduit must be importable: the bindings hand out conduit.Node objects and
# use Conduit's Python C API to accept them.
import conduit  # noqa: F401

from ._fides import (  # noqa: E402
    Data,
    InputType,
    Reader,
    StepStatus,
    Writer,
    __version__,
)

__all__ = ["Data", "InputType", "Reader", "StepStatus", "Writer", "__version__"]
