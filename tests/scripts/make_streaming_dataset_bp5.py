"""Generate a multi-step BP5 fixture for the traditional DataSetModel path.

A minimal triangle mesh (3 points, 1 triangle) written into N ADIOS2
steps. The point and connectivity arrays are constant across steps;
the dpot field is multiplied by 1.1**step to make per-step values
distinguishable so a streaming reader test can catch a wrong-step read.

The shape mirrors the tris-blocks-time.bp BP4 fixture used by
test-streaming, just much smaller and in BP5 format.
"""

import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, "/usr/local/scratch/installs/adios/master-release/lib/python3.13/site-packages")
import adios2  # noqa: E402
from adios2 import bindings  # noqa: E402


N_STEPS = 3
SCALE_PER_STEP = 1.1


def main(output_bp: str) -> None:
    output_path = Path(output_bp)
    if output_path.exists():
        shutil.rmtree(output_path)

    # 3 points forming one triangle. Points are 2D [nPoints, 3] so the
    # CoordinateSystem reader sees Vec3 tuples; connectivity is 1D so
    # CellSetSingleType sees a flat sequence of vertex indices of length
    # nCells * vertsPerCell.
    points = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        dtype=np.float32,
    )
    connectivity = np.array([0, 1, 2], dtype=np.int32)
    base_dpot = np.array([0.5, 1.0, 1.5], dtype=np.float32)

    adios = adios2.Adios()
    io = adios.declare_io("write")
    io.set_engine("BPFile")
    engine = io.open(output_bp, bindings.Mode.Write)

    # Global arrays — single-rank writer fills the whole shape per step.
    # Fides reads these as one block per step (the natural traditional
    # dataset layout), in contrast to LocalArrays which would yield one
    # block per Put call.
    pts_var = io.define_variable(
        "points", points, list(points.shape), [0, 0], list(points.shape)
    )
    conn_var = io.define_variable(
        "connectivity",
        connectivity,
        list(connectivity.shape),
        [0],
        list(connectivity.shape),
    )
    dpot_var = io.define_variable(
        "dpot", base_dpot, list(base_dpot.shape), [0], list(base_dpot.shape)
    )

    for step in range(N_STEPS):
        scale = SCALE_PER_STEP**step
        engine.begin_step()
        # Put static variables only in step 0 — matches the existing
        # tris-blocks-time.bp BP4 fixture where points/connectivity have
        # one block while dpot has one per step. The schema's "static": true
        # tells Fides to cache these on first read.
        if step == 0:
            engine.put(pts_var, points, bindings.Mode.Sync)
            engine.put(conn_var, connectivity, bindings.Mode.Sync)
        engine.put(dpot_var, (base_dpot * scale).astype(np.float32), bindings.Mode.Sync)
        engine.end_step()
    engine.close()

    print(f"Wrote {output_bp} with {N_STEPS} steps "
          f"(dpot scaled by {SCALE_PER_STEP}**step)")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <output.bp>")
        sys.exit(1)
    main(sys.argv[1])
