"""Checks of the installed fides-io wheel (with fides-ir, the -libs wheels,
llnl-conduit and adios2), with no test data: an IR built with fides_ir is
written to ADIOS2 by fides.Writer and read back by fides.Reader."""
import gc
import os
import sys
import tempfile
import weakref

import numpy as np

import fides
import fides_ir

print("fides", fides.__version__, "MPI build:", fides.is_built_with_mpi)
assert fides.IR is fides_ir.IR and fides.Data is fides_ir.Data
assert not fides.is_built_with_mpi

nx, ny, nz = 4, 3, 2
npts = nx * ny * nz
ir = fides_ir.IR()
part = ir.add_partition(ir.add_item("mesh"))
geometry = part.fetch("geometry")
geometry["space/family"] = "H1"
geometry["space/order"] = np.int32(1)
values = geometry.fetch("values")
values["kind"] = "uniform"
values["dtype"] = "float64"
values["num_tuples"] = np.int64(npts)
values["num_components"] = np.int64(3)
values["dims"] = np.array([nx, ny, nz], dtype=np.int64)
values["origin"] = np.array([0.0, 0.0, 0.0])
values["spacing"] = np.array([1.0, 1.0, 1.0])
cells = part["cells"].append()
cells["shape"] = "hexahedron"
cells["structured/dims"] = np.array([nx, ny, nz], dtype=np.int64)
cells["structured/start"] = np.array([0, 0, 0], dtype=np.int64)
field = part["fields"].append()
field["name"] = "temperature"
field["space/family"] = "H1"
field["space/order"] = np.int32(1)
# an array that owns its memory: the IR pins the owner of the memory it binds
# (np.linspace, for one, returns a view of another array)
temperature = np.linspace(0.0, 1.0, npts).copy()
expected = temperature.copy()
alive = weakref.ref(temperature)
ir.bind(field, "values", temperature)
del temperature, field, cells, values, geometry, part
gc.collect()
assert alive() is not None, "the IR keeps the bound array"

with tempfile.TemporaryDirectory() as d:
    out = os.path.join(d, "fides_io_test.bp")
    writer = fides.Writer(out)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()
    del ir
    gc.collect()
    assert alive() is None, "the writer released the IR's arrays"

    reader = fides.Reader(out, fides.InputType.BPFile)
    reader.set_data_source_path("source", out)
    meta = reader.read_metadata()
    print("metadata:", {k: meta[k] for k in ("number_of_blocks", "number_of_steps") if k in meta})
    data = reader.read()
    assert isinstance(data, fides_ir.Data)
    first = data.node.fetch("items").child(0).fetch("partitions").child(0)
    fields = first.fetch("fields")
    names = [fields.child(i)["name"] for i in range(fields.number_of_children())]
    got = data.array(f"items/0/partitions/0/fields/{names.index('temperature')}/values")
    assert np.array_equal(got, expected), got
    assert not got.flags.writeable
    points = data.materialize("items/0/partitions/0/geometry/values")
    assert points.shape == (npts, 3) and np.allclose(points[-1], [nx - 1, ny - 1, nz - 1])
    print(f"written and read back: {names}, {points.shape[0]} points")
    del first, fields, data, reader
print("fides-io ok, Python", sys.version.split()[0])
