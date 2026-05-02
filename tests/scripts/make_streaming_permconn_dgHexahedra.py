"""Generate a multi-step dgHexahedra cell-grid BP fixture with permuted
connectivity across steps.

Used by test-vtk-cellgrid to verify the 'static_connectivity' per-role
cache flag. Step 0 writes the canonical connectivity; subsequent steps
write a per-cell-reversed permutation. A reader that caches the
connectivity at step 0 will see the original layout on every step; a
reader that re-issues the read will see the permuted layout starting
at step 1.

Floating-point variables are scaled by 1.1**step (same convention as
make_streaming_dgHexahedra) so values vs. connectivity behavior can be
distinguished independently.
"""

import json
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "/usr/local/scratch/installs/adios/master-release/lib/python3.13/site-packages")
import adios2  # noqa: E402
from adios2 import bindings  # noqa: E402


DG_TO_NUMPY = {
    "double": np.float64,
    "float": np.float32,
    "vtktypeint64": np.int64,
    "vtktypeint32": np.int32,
    "vtktypeuint64": np.uint64,
    "vtktypeuint32": np.uint32,
    "vtktypeint8": np.int8,
    "vtktypeuint8": np.uint8,
}

CELL_SHAPE = {
    "vtkDGHex": "hexahedron",
    "vtkDGTet": "tetrahedron",
    "vtkDGTri": "triangle",
    "vtkDGQuad": "quadrilateral",
}

N_STEPS = 2
SCALE_PER_STEP = 1.1


def main(input_dg: str, output_bp: str) -> None:
    with open(input_dg) as f:
        dg = json.load(f)

    arrays = {}
    for group_name, group_arrays in dg.get("arrays", {}).items():
        for arr_spec in group_arrays:
            name = arr_spec["name"]
            tuples = arr_spec["tuples"]
            components = arr_spec["components"]
            dtype = DG_TO_NUMPY.get(arr_spec["type"], np.float64)
            data = np.array(arr_spec["data"], dtype=dtype).reshape(tuples, components)
            arrays[(group_name, name)] = data

    cell_types = [c["type"] for c in dg.get("cell-types", [])]
    attributes = []
    for att in dg.get("attributes", []):
        attr_info = {
            "name": att["name"],
            "space": att["space"],
            "components": att["components"],
            "is_shape": att.get("shape", False),
            "cell_info": {},
        }
        for ct, ct_info in att.get("cell-info", {}).items():
            attr_info["cell_info"][ct] = {
                "function_space": ct_info["function-space"],
                "basis": ct_info["basis"],
                "order": ct_info["order"],
                "dof_sharing": ct_info.get("dof-sharing", ""),
                "values": ct_info["arrays"].get("values"),
                "connectivity": ct_info["arrays"].get("connectivity"),
            }
        attributes.append(attr_info)

    output_path = Path(output_bp)
    if output_path.exists():
        shutil.rmtree(output_path)

    adios = adios2.Adios()
    io = adios.declare_io("write")
    io.set_engine("BPFile")
    engine = io.open(output_bp, bindings.Mode.Write)

    io.define_attribute("cell_types", cell_types)
    for ct in cell_types:
        io.define_attribute(f"{ct}/shape", CELL_SHAPE.get(ct, "unknown"))
    for attr_info in attributes:
        aname = attr_info["name"]
        io.define_attribute(f"{aname}/space", attr_info["space"])
        io.define_attribute(f"{aname}/components", np.int32(attr_info["components"]))
        if attr_info["is_shape"]:
            io.define_attribute(f"{aname}/is_shape", np.int32(1))
        for ct, ct_info in attr_info["cell_info"].items():
            prefix = f"{aname}/{ct}"
            io.define_attribute(f"{prefix}/function_space", ct_info["function_space"])
            io.define_attribute(f"{prefix}/basis", ct_info["basis"])
            io.define_attribute(f"{prefix}/order", np.int32(ct_info["order"]))
            if ct_info["dof_sharing"]:
                io.define_attribute(f"{prefix}/dof_sharing", ct_info["dof_sharing"])
            if ct_info["values"]:
                g, n = ct_info["values"]
                io.define_attribute(f"{prefix}/values", f"{g}/{n}")
            if ct_info["connectivity"]:
                g, n = ct_info["connectivity"]
                io.define_attribute(f"{prefix}/connectivity", f"{g}/{n}")

    var_handles = {}
    for (group_name, arr_name), data in arrays.items():
        var_name = f"{group_name}/{arr_name}"
        var = io.define_variable(
            var_name,
            data,
            [],
            [],
            list(data.shape),
        )
        var_handles[var_name] = var

    # vtkDGHex/conn shape is (n_cells, n_dofs_per_cell). Per-cell reversal
    # produces a topologically-distinct but bytewise different array, so
    # any read at step >=1 will yield observably different bytes than
    # step 0.
    def permute_conn(conn: np.ndarray) -> np.ndarray:
        return conn[:, ::-1].copy()

    for step in range(N_STEPS):
        scale = SCALE_PER_STEP**step
        engine.begin_step()
        for (group_name, arr_name), data in arrays.items():
            var_name = f"{group_name}/{arr_name}"
            if np.issubdtype(data.dtype, np.floating):
                step_data = (data * scale).astype(data.dtype)
            elif var_name == "vtkDGHex/conn" and step > 0:
                step_data = permute_conn(data)
            else:
                step_data = data
            engine.put(var_handles[var_name], step_data, bindings.Mode.Sync)
        engine.end_step()
    engine.close()

    print(f"Wrote {output_bp} with {N_STEPS} steps "
          f"(connectivity permuted at step >= 1)")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"Usage: {sys.argv[0]} <input.dg> <output.bp>")
        sys.exit(1)
    main(sys.argv[1], sys.argv[2])
