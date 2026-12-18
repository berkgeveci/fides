"""Two-rank check of the fides-io-mpi add-on; run under mpiexec -n 2 with
the Fides tests directory as the only argument.

Imports mpi4py first (that selects the MPI ABI), reads a fixture with an
mpi4py communicator, writes it and an IR built with fides_ir collectively,
and reads both back.
"""
import os
import shutil
import sys

from mpi4py import MPI

import numpy as np

import fides
import fides_ir

comm = MPI.COMM_WORLD
rank, size = comm.Get_rank(), comm.Get_size()


def log(*a):
    print(f"[{rank}]", *a, flush=True)


def partitions(data):
    """The partitions of the first item. A view: valid while data is."""
    return data.node.fetch("items").child(0).fetch("partitions")


src = sys.argv[1]
log("fides", fides.__version__, "MPI build:", fides.is_built_with_mpi,
    "module:", fides.Reader.__module__)
assert fides.is_built_with_mpi, "mpi4py was imported first: the MPI build must be loaded"
assert fides.IR is fides_ir.IR and fides.Data is fides_ir.Data

# 1. A fixture, read with the communicator, written and read back.
reader = fides.Reader(os.path.join(src, "structured.json"), comm=comm)
data = reader.read()
assert isinstance(data, fides_ir.Data)
log("partitions on this rank:", partitions(data).number_of_children())
reader.close()

out = "fides_mpi_test.bp"
if rank == 0:
    shutil.rmtree(out, ignore_errors=True)
comm.Barrier()
writer = fides.Writer(out, comm=comm)
writer.set_write_fields(["density"])
writer.begin_step()
writer.write(data)
writer.end_step()
writer.close()
comm.Barrier()

again = fides.Reader(out, fides.InputType.BPFile, comm=comm)
again.set_data_source_path("source", out)
copy = again.read()  # keep the Data: Conduit's child nodes are views into it
n = partitions(copy).number_of_children()
log("fixture round trip; partitions read back:", n)

# 2. An IR built on each rank with fides_ir (one uniform partition, a
#    point field of the rank's values), written collectively.
nx, ny, nz = 4, 3, 2
ir = fides_ir.IR()
part = ir.add_partition(ir.add_item("mesh"))
geometry = part.fetch("geometry")
geometry["space/family"] = "H1"
geometry["space/order"] = np.int32(1)
values = geometry.fetch("values")
values["kind"] = "uniform"
values["dtype"] = "float64"
values["num_tuples"] = np.int64(nx * ny * nz)
values["num_components"] = np.int64(3)
values["dims"] = np.array([nx, ny, nz], dtype=np.int64)
values["origin"] = np.array([float(rank * (nx - 1)), 0.0, 0.0])
values["spacing"] = np.array([1.0, 1.0, 1.0])
cells = part["cells"].append()
cells["shape"] = "hexahedron"
cells["structured/dims"] = np.array([nx, ny, nz], dtype=np.int64)
cells["structured/start"] = np.array([0, 0, 0], dtype=np.int64)
field = part["fields"].append()
field["name"] = "rank_value"
field["space/family"] = "H1"
field["space/order"] = np.int32(1)
mine = np.full(nx * ny * nz, 10.0 + rank)
ir.bind(field, "values", mine)
del mine  # the IR keeps it

out = "fides_mpi_ir.bp"
if rank == 0:
    shutil.rmtree(out, ignore_errors=True)
comm.Barrier()
writer = fides.Writer(out, comm=comm)
writer.begin_step()
writer.write(ir)
writer.end_step()
writer.close()
comm.Barrier()

back = fides.Reader(out, fides.InputType.BPFile, comm=comm)
back.set_data_source_path("source", out)
got = back.read({"block_selection": [rank]})
fields = partitions(got).child(0).fetch("fields")
names = [fields.child(i)["name"] for i in range(fields.number_of_children())]
k = names.index("rank_value")
read = got.array(f"items/0/partitions/0/fields/{k}/values")
assert np.all(read == 10.0 + rank), read
log("fides_ir IR round trip ok: rank", rank, "reads back its own block")
