#!/usr/bin/env python
"""Tests for the Fides Python bindings.

usage: test_fides.py <fides/tests source dir>

Reads the standard fixtures into the intermediate representation, serves a
data model from an in-memory conduit.Node, and round-trips hand-built and
read IR trees through the writer.
"""

import os
import shutil
import sys

import numpy as np

import conduit
import fides


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def partition(node, item=0, part=0):
    return node.fetch("items").child(item).fetch("partitions").child(part)


def test_read_structured(src):
    reader = fides.Reader(os.path.join(src, "structured.json"))
    meta = reader.read_metadata()
    check(meta["number_of_blocks"] == 2, f"expected 2 blocks, got {meta}")
    check([f["name"] for f in meta["fields"]] == ["density"], f"fields: {meta['fields']}")
    check(meta["fields"][0]["association"] == "points", "density is a point field")

    data = reader.read()
    check(isinstance(data, fides.Data), "read() returns fides.Data")
    check(data.number_of_items == 1, "one item")
    node = data.node
    check(isinstance(node, conduit.Node), "node is a conduit.Node")
    check(node.fetch("items").child(0).fetch("partitions").number_of_children() == 2, "2 partitions")

    p0 = partition(node)
    check(p0["coordinate_system/type"] == "array", "explicit points")
    check(p0["cell_set/type"] == "structured", "structured cells")
    dims = p0["cell_set/dims"]
    npts = int(np.prod(dims))
    pts = p0["coordinate_system/values"]
    check(pts.shape[0] == 3 * npts, f"points: {pts.shape} vs {npts}")
    check(int(p0["coordinate_system/values_num_components"]) == 3, "3 components")
    field = p0.fetch("fields").child(0)
    check(field["name"] == "density" and field["association"] == "points", "field entry")
    density = field["values"]
    check(density.shape[0] == npts, "one density value per point")
    check(np.isfinite(density).all(), "density values are finite")

    reader.close()

    # Selections: read only the second block. (A fresh reader: the fixture
    # marks its points `static`, and a static array cached by an earlier
    # read is reused as-is regardless of a changed block selection.)
    reader = fides.Reader(os.path.join(src, "structured.json"))
    one = reader.read({"block_selection": [1], "fields": ["density"]})
    check(one.node.fetch("items").child(0).fetch("partitions").number_of_children() == 1,
          "block selection yields one partition")
    p1 = partition(one.node)
    check(np.array_equal(p1["coordinate_system/values"],
                         partition(node, 0, 1)["coordinate_system/values"]),
          "block 1 points match the full read's second partition")
    check(np.array_equal(p1.fetch("fields").child(0)["values"], partition(node, 0, 1).fetch("fields").child(0)["values"]),
          "block 1 field matches the full read's second partition")
    reader.close()
    return density.copy(), dims.copy()


def test_read_with_paths(src):
    reader = fides.Reader(os.path.join(src, "vtk-uns-grid-2.json"))
    reader.set_data_source_path("source", os.path.join(src, "data", "tris-blocks.bp"))
    check(reader.paths == {"source": os.path.join(src, "data", "tris-blocks.bp")}, "paths kept")
    meta = reader.read_metadata()
    names = sorted(f["name"] for f in meta["fields"])
    check(names == ["dpot", "dpot2"], f"fields: {names}")
    data = reader.read({"fields": [("dpot", "points")]})
    p0 = partition(data.node)
    check(p0["cell_set/type"] == "single_type", "single_type cells")
    check(p0["cell_set/shape"] == "triangle", "triangles")
    check(p0.fetch("fields").number_of_children() == 1, "field selection honoured")


def test_conduit_source(src):
    # Serve cartesian-conduit.json from an in-memory node: the source
    # expects variables/<name>/{data, shape} with shape in (x, y, z) order.
    nx, ny, nz = 4, 3, 2
    values = np.arange(nx * ny * nz, dtype=np.float64)
    node = conduit.Node()
    node["variables/density/shape"].set(np.array([nx, ny, nz], dtype=np.int64))
    node["variables/density/data"].set_external(values)

    reader = fides.Reader(os.path.join(src, "cartesian-conduit.json"))
    reader.set_data_source_node("source", node)
    check(reader.data_source_names == ["source"], "one data source")
    meta = reader.read_metadata()
    check(meta["number_of_blocks"] == 1, f"expected 1 block, got {meta}")
    data = reader.read()
    p0 = partition(data.node)
    check(p0["coordinate_system/type"] == "uniform", "uniform coordinates")
    check(list(p0["coordinate_system/dims"]) == [nx, ny, nz], f"dims {p0['coordinate_system/dims']}")
    check(np.allclose(p0["coordinate_system/spacing"], [0.1, 0.1, 0.1]), "spacing from schema")
    got = p0.fetch("fields").child(0)["values"]
    check(np.array_equal(got, values), "field values served from the node")


def hand_built_ir():
    """A two-block uniform grid with a point field and a cell field."""
    nx, ny, nz = 4, 3, 2
    ir = conduit.Node()
    item = ir["items"].append()
    keep = []
    for block in range(2):
        p = item["partitions"].append()
        cs = p["coordinate_system"]
        cs["type"] = "uniform"
        cs["dims"].set(np.array([nx, ny, nz], dtype=np.int64))
        cs["origin"].set(np.array([0.0, 0.0, 0.0]))
        cs["spacing"].set(np.array([0.5, 1.0, 2.0]))
        cell = p["cell_set"]
        cell["type"] = "structured"
        cell["dims"].set(np.array([nx, ny, nz], dtype=np.int64))
        cell["start"].set(np.array([0, 0, block * (nz - 1)], dtype=np.int64))
        temp = np.arange(nx * ny * nz, dtype=np.float64) + 100.0 * block
        pres = np.arange((nx - 1) * (ny - 1) * (nz - 1), dtype=np.float32) + 0.5
        keep += [temp, pres]
        f = p["fields"].append()
        f["name"] = "temperature"
        f["association"] = "points"
        f["values"].set_external(temp)
        g = p["fields"].append()
        g["name"] = "pressure"
        g["association"] = "cells"
        g["values"].set_external(pres)
    return ir, keep


def test_write_roundtrip():
    filename = "python-uniform.bp"
    shutil.rmtree(filename, ignore_errors=True)
    ir, keep = hand_built_ir()

    schema = fides.Writer.generate_schema(ir)
    check('"uniform_point_coordinates"' in schema, f"schema: {schema[:200]}")

    writer = fides.Writer(filename)
    for step in range(2):
        writer.begin_step()
        writer.set_current_time(0.5 * step)
        writer.write(ir)
        writer.end_step()
    check(not writer.is_step_open, "step closed")
    writer.close()

    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    meta = reader.read_metadata()
    check(meta["number_of_blocks"] == 2, f"blocks: {meta}")
    check(meta["number_of_steps"] == 2, f"steps: {meta}")
    check(np.allclose(meta["time_array"], [0.0, 0.5]), f"time array: {meta.get('time_array')}")
    names = sorted(f["name"] for f in meta["fields"])
    check(names == ["pressure", "temperature"], f"fields: {names}")

    data = reader.read({"step_selection": 1})
    node = data.node
    check(node.fetch("items").child(0).fetch("partitions").number_of_children() == 2, "2 blocks")
    p1 = partition(node, 0, 1)
    check(p1["coordinate_system/type"] == "uniform", "uniform round trip")
    check(np.allclose(p1["coordinate_system/spacing"], [0.5, 1.0, 2.0]), "spacing")
    check(list(p1["cell_set/start"]) == [0, 0, 1], f"start: {p1['cell_set/start']}")
    fields = {p1.fetch("fields").child(i)["name"]: p1.fetch("fields").child(i)
              for i in range(p1.fetch("fields").number_of_children())}
    check(np.array_equal(fields["temperature"]["values"], keep[2]), "temperature block 1")
    check(fields["pressure"]["association"] == "cells", "cell association kept")
    check(np.array_equal(fields["pressure"]["values"], keep[3]), "pressure block 1")
    reader.close()


def test_write_from_data(src):
    # Read a fixture, write the Data back out unchanged, read it again.
    filename = "python-structured-copy.bp"
    shutil.rmtree(filename, ignore_errors=True)
    reader = fides.Reader(os.path.join(src, "structured.json"))
    data = reader.read()
    before = partition(data.node).fetch("fields").child(0)["values"].copy()

    writer = fides.Writer(filename)
    writer.set_write_fields(["density"])
    writer.begin_step()
    writer.write(data)
    writer.end_step()
    writer.close()

    again = fides.Reader(filename, fides.InputType.BPFile)
    again.set_data_source_path("source", filename)
    copy = again.read()
    p0 = partition(copy.node)
    check(p0["coordinate_system/type"] == "array", "explicit points survive")
    check(np.array_equal(p0.fetch("fields").child(0)["values"], before), "density survives")


def main(argv):
    if len(argv) != 2:
        print(__doc__)
        return 1
    src = argv[1]
    print("fides", fides.__version__)
    test_read_structured(src)
    test_read_with_paths(src)
    test_conduit_source(src)
    test_write_roundtrip()
    test_write_from_data(src)
    print("all Python binding tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
