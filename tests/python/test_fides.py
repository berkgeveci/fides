#!/usr/bin/env python
"""Tests for the Fides Python bindings.

usage: test_fides.py <fides/tests source dir>

Reads the standard fixtures into the intermediate representation, serves a
data model from an in-memory conduit.Node, and round-trips hand-built and
read IR trees through the writer.
"""

import gc
import os
import re
import shutil
import sys
import threading
import time
import weakref

import numpy as np

import conduit
import fides


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def partition(node, item=0, part=0):
    return node.fetch("items").child(item).fetch("partitions").child(part)


def geometry_kind(p):
    """The kind of a partition's points (docs/dev/tack-layout.md): a
    descriptor's kind, or "array" for stored points."""
    return p["geometry/values/kind"] if p.has_path("geometry/values/kind") else "array"


def cell_entry(p, b=0):
    return p.fetch("cells").child(b)


H1 = (("family", "H1"), ("order", 1))
L2_0 = (("family", "L2"), ("order", 0))
SPACES = {"points": H1, "cells": L2_0, "whole_dataset": (("family", "whole_dataset"),)}


def set_space(field, association):
    """A field's space in the tack layout's IR, for an association."""
    for key, value in SPACES[association]:
        field["space/" + key] = np.int32(value) if key == "order" else value


def association_of(field):
    """The association a field's space stands for."""
    family = field["space/family"]
    return {"H1": "points", "L2": "cells"}.get(family, family)


def field_values(field):
    """A field's values: its own, or its one cell block's."""
    if field.has_child("cell_blocks"):
        return field.fetch("cell_blocks").child(0)["values"]
    return field["values"]


def set_uniform(p, block, nx, ny, nz, origin=(0.0, 0.0, 0.0)):
    """A block of a uniform grid stacked along z: a uniform descriptor (its
    origin the partition's, the grid's origin moved by the start) and
    structured cells."""
    spacing = np.array([0.5, 1.0, 2.0])
    start = np.array([0, 0, block * (nz - 1)], dtype=np.int64)
    g = p["geometry"]
    set_space(g, "points")
    v = g["values"]
    v["kind"] = "uniform"
    v["dtype"] = "float64"
    v["num_tuples"] = np.int64(nx * ny * nz)
    v["num_components"] = np.int64(3)
    v["dims"].set(np.array([nx, ny, nz], dtype=np.int64))
    v["origin"].set(np.asarray(origin, dtype=np.float64) + start * spacing)
    v["spacing"].set(spacing)
    cell = p["cells"].append()
    cell["shape"] = "hexahedron"
    cell["structured/dims"].set(np.array([nx, ny, nz], dtype=np.int64))
    cell["structured/start"].set(start)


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
    check(geometry_kind(p0) == "array", "explicit points")
    check(p0.fetch("cells").number_of_children() == 1 and cell_entry(p0).has_child("structured"),
          "structured cells")
    dims = cell_entry(p0)["structured/dims"]
    npts = int(np.prod(dims))
    pts = p0["geometry/values"]
    check(pts.shape[0] == 3 * npts, f"points: {pts.shape} vs {npts}")
    check(int(p0["geometry/values_num_components"]) == 3, "3 components")
    field = p0.fetch("fields").child(0)
    check(field["name"] == "density" and association_of(field) == "points", "field entry")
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
    check(np.array_equal(p1["geometry/values"], partition(node, 0, 1)["geometry/values"]),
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
    check(p0.fetch("cells").number_of_children() == 1 and
          not cell_entry(p0).has_child("offsets"), "single_type cells")
    check(cell_entry(p0)["shape"] == "triangle", "triangles")
    check(int(cell_entry(p0)["connectivity_num_components"]) == 3, "rows of 3 corners")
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
    check(geometry_kind(p0) == "uniform", "uniform coordinates")
    dims = p0["geometry/values/dims"]
    check(list(dims) == [nx, ny, nz], f"dims {dims}")
    check(np.allclose(p0["geometry/values/spacing"], [0.1, 0.1, 0.1]), "spacing from schema")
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
        set_uniform(p, block, nx, ny, nz)
        temp = np.arange(nx * ny * nz, dtype=np.float64) + 100.0 * block
        pres = np.arange((nx - 1) * (ny - 1) * (nz - 1), dtype=np.float32) + 0.5
        keep += [temp, pres]
        f = p["fields"].append()
        f["name"] = "temperature"
        set_space(f, "points")
        f["values"].set_external(temp)
        g = p["fields"].append()
        g["name"] = "pressure"
        set_space(g, "cells")
        g["cell_blocks"].append()["values"].set_external(pres)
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
    check(geometry_kind(p1) == "uniform", "uniform round trip")
    check(np.allclose(p1["geometry/values/spacing"], [0.5, 1.0, 2.0]), "spacing")
    start = cell_entry(p1)["structured/start"]
    check(list(start) == [0, 0, 1], f"start: {start}")
    origin = p1["geometry/values/origin"]
    check(np.allclose(origin, [0.0, 0.0, 2.0]), f"the partition's origin: {origin}")
    fields = {p1.fetch("fields").child(i)["name"]: p1.fetch("fields").child(i)
              for i in range(p1.fetch("fields").number_of_children())}
    check(np.array_equal(field_values(fields["temperature"]), keep[2]), "temperature block 1")
    check(association_of(fields["pressure"]) == "cells", "cell association kept")
    check(np.array_equal(field_values(fields["pressure"]), keep[3]), "pressure block 1")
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
    check(geometry_kind(p0) == "array", "explicit points survive")
    check(np.array_equal(p0.fetch("fields").child(0)["values"], before), "density survives")


def churn(nbytes):
    """Collect garbage and recycle freed memory so that a dangling view
    would not keep showing the values it used to alias."""
    gc.collect()
    junk = [np.full(max(nbytes // 8, 1), -12345.0) for _ in range(8)]
    del junk
    gc.collect()


def test_node_outlives_data(src):
    model = os.path.join(src, "structured.json")
    reference = fides.Reader(model).read()
    expected = partition(reference.node).fetch("fields").child(0)["values"].copy()

    # The node is all that is kept: the Reader and the Data are temporaries.
    def read_node():
        return fides.Reader(model).read().node

    node = read_node()
    churn(expected.nbytes)
    check(isinstance(node, conduit.Node), "the view is a conduit.Node")
    check(np.array_equal(partition(node).fetch("fields").child(0)["values"], expected),
          "Data.node stays valid after its Data and Reader are gone")

    # Same for a temporary Data handed straight to the writer.
    filename = "python-temporary-data.bp"
    shutil.rmtree(filename, ignore_errors=True)
    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(fides.Reader(model).read().node)
    churn(expected.nbytes)
    writer.end_step()
    writer.close()
    again = fides.Reader(filename, fides.InputType.BPFile)
    again.set_data_source_path("source", filename)
    written = again.read().node  # children are views into the node: hold on to it
    check(np.array_equal(partition(written).fetch("fields").child(0)["values"], expected),
          "writing the node of a temporary Data writes the right values")

    # copy() is independent of everything.
    copy = fides.Reader(model).read().copy()
    churn(expected.nbytes)
    check(isinstance(copy, conduit.Node), "copy() returns a conduit.Node")
    check(np.array_equal(partition(copy).fetch("fields").child(0)["values"], expected),
          "copy() holds its own arrays")


def test_conduit_source_lifetime(src):
    model = os.path.join(src, "cartesian-conduit.json")
    nx, ny, nz = 40, 30, 20
    n = nx * ny * nz

    def make(offset):
        node = conduit.Node()
        node["variables/density/shape"].set(np.array([nx, ny, nz], dtype=np.int64))
        node["variables/density/data"].set(np.arange(n, dtype=np.float64) + offset)
        return node

    def values(data):
        return partition(data.node).fetch("fields").child(0)["values"]

    # One reader, a new node per step: each read must see the new node, and
    # the Data of earlier steps must survive their node being replaced.
    reader = fides.Reader(model)
    kept = []
    for step in range(3):
        node = make(1000.0 * step)
        reader.set_data_source_node("source", node)
        data = reader.read()
        got = values(data)
        check(got[0] == 1000.0 * step and got[-1] == 1000.0 * step + n - 1,
              f"step {step} read from the newly set node, got {got[0]}")
        kept.append(data)
    del node
    churn(8 * n)
    for step, data in enumerate(kept):
        check(values(data)[0] == 1000.0 * step, f"Data of step {step} valid after its node was replaced")
    reader.close()

    # A Data that outlives both the node it was read from and the reader.
    def read_and_drop():
        r = fides.Reader(model)
        r.set_data_source_node("source", make(7.0))
        return r.read()

    data = read_and_drop()
    churn(8 * n)
    got = values(data)
    check(got[0] == 7.0 and got[-1] == 7.0 + n - 1, "Data keeps its Conduit source node alive")


def test_write_strided_arrays():
    # numpy views with a stride (every other element, one column of an
    # (n, 3) array) become strided Conduit leaves: they must be written by
    # value, not as the first n elements of the underlying buffer.
    filename = "python-strided.bp"
    shutil.rmtree(filename, ignore_errors=True)
    ir, keep = hand_built_ir()
    npts = keep[0].size
    wide = np.arange(2 * npts, dtype=np.float64)
    xyz = np.arange(3 * npts, dtype=np.float64).reshape(npts, 3)
    p0 = partition(ir)
    for name, array in (("every_other", wide[::2]), ("column", xyz[:, 1])):
        f = p0["fields"].append()
        f["name"] = name
        set_space(f, "points")
        f["values"].set_external(array)
    p1 = partition(ir, 0, 1)
    for name, array in (("every_other", wide[1::2]), ("column", xyz[:, 2])):
        f = p1["fields"].append()
        f["name"] = name
        set_space(f, "points")
        f["values"].set_external(array)

    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    reader.read_metadata()
    data = reader.read()
    expected = [{"every_other": wide[::2], "column": xyz[:, 1]},
                {"every_other": wide[1::2], "column": xyz[:, 2]}]
    for block in range(2):
        fields = partition(data.node, 0, block).fetch("fields")
        got = {fields.child(i)["name"]: fields.child(i)["values"]
               for i in range(fields.number_of_children())}
        for name, array in expected[block].items():
            check(np.array_equal(got[name], array), f"strided field '{name}' of block {block}")


def test_write_rejects_mismatched_sizes():
    # A field shorter than its mesh used to be read past its end.
    ir, keep = hand_built_ir()
    short = np.arange(7, dtype=np.float64)
    f = partition(ir)["fields"].append()
    f["name"] = "short"
    set_space(f, "points")
    f["values"].set_external(short)
    filename = "python-short-field.bp"
    shutil.rmtree(filename, ignore_errors=True)
    writer = fides.Writer(filename)
    writer.begin_step()
    try:
        writer.write(ir)
    except RuntimeError as e:
        check("short" in str(e), f"error names the field: {e}")
    else:
        raise AssertionError("a field shorter than the mesh must be rejected")
    writer.end_step()
    writer.close()
    shutil.rmtree(filename, ignore_errors=True)


def test_selections():
    # A bare field name selects the field whatever its association; other
    # shapes of `selections` are errors, not "read everything".
    filename = "python-selections.bp"
    shutil.rmtree(filename, ignore_errors=True)
    ir, keep = hand_built_ir()
    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    reader.read_metadata()

    def names(selections):
        data = reader.read(selections)
        p = partition(data.node)
        if not p.has_child("fields"):
            return []
        fields = p.fetch("fields")
        return sorted(fields.child(i)["name"] for i in range(fields.number_of_children()))

    check(names({"fields": ["pressure"]}) == ["pressure"], "bare name selects a cell field")
    check(names({"fields": ["temperature"]}) == ["temperature"], "bare name selects a point field")
    check(names({"fields": [{"name": "pressure"}]}) == ["pressure"], "dict without association")
    check(names({"fields": [("pressure", "points")]}) == [], "explicit association is exact")
    check(names({"fields": [("pressure", "cells"), "temperature"]}) == ["pressure", "temperature"],
          "mixed selection forms")

    for bad in (0, "temperature", [("block_selection", [1])],
                {"fields": "temperature"}, {"block_selection": 1},
                {"dataset_selection": "a"}):
        try:
            reader.read(bad)
        except TypeError:
            pass
        else:
            raise AssertionError(f"selections={bad!r} must raise TypeError")
    try:
        reader.read({"no_such_key": 1})
    except KeyError:
        pass
    else:
        raise AssertionError("an unknown selection key must raise KeyError")
    reader.close()


def test_read_without_metadata(src):
    # A data model that takes its field list from attributes of the file:
    # read() without a read_metadata() first used to crash the interpreter.
    filename = os.path.join(src, "data", "tris-blocks-attr.bp")

    def field_names(call_metadata):
        reader = fides.Reader(filename, fides.InputType.BPFile)
        reader.set_data_source_path("source", filename)
        if call_metadata:
            reader.read_metadata()
        data = reader.read()
        fields = partition(data.node).fetch("fields")
        return sorted(fields.child(i)["name"] for i in range(fields.number_of_children()))

    expected = field_names(True)
    check(len(expected) > 0, "the fixture has fields")
    check(field_names(False) == expected, "read() without read_metadata() reads the same fields")


def test_write_whole_dataset_field():
    filename = "python-field-data.bp"
    shutil.rmtree(filename, ignore_errors=True)
    ir, keep = hand_built_ir()
    summaries = [np.array([1.0, 2.0, 3.0]), np.array([4.0])]
    for block, summary in enumerate(summaries):
        f = partition(ir, 0, block)["fields"].append()
        f["name"] = "summary"
        set_space(f, "whole_dataset")
        f["values"].set_external(summary)
    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    meta = reader.read_metadata()
    check({"name": "summary", "association": "whole_dataset"} in meta["fields"],
          f"whole-dataset field listed: {meta['fields']}")
    data = reader.read({"fields": ["summary"]})
    for block, summary in enumerate(summaries):
        fields = partition(data.node, 0, block).fetch("fields")
        check(fields.number_of_children() == 1 and
              fields.child(0)["space/family"] == "whole_dataset",
              f"block {block}: one whole-dataset field")
        # (Conduit hands a one-element leaf back as a scalar.)
        check(np.array_equal(np.atleast_1d(fields.child(0)["values"]), summary),
              f"block {block}: values")


def test_version_and_build_flags(src):
    # The package reports the Fides version (version.txt), not a placeholder.
    check(re.fullmatch(r"\d+\.\d+\.\d+", fides.__version__) is not None,
          f"__version__ is major.minor.patch: {fides.__version__!r}")
    with open(os.path.join(src, "..", "version.txt")) as f:
        expected = f.read().strip()
    check(fides.__version__.split(".")[:2] == expected.split(".")[:2],
          f"__version__ {fides.__version__} matches version.txt {expected}")
    # Reported by the compiled module, whichever way it was installed.
    check(isinstance(fides.is_built_with_mpi, bool), "is_built_with_mpi is a bool")
    check(fides.is_built_with_mpi == fides._fides.is_built_with_mpi,
          "is_built_with_mpi comes from the loaded module")


def test_blocking_calls_release_the_gil():
    # A reader waiting for the next step of a stream must not hold the GIL:
    # here the step it waits for is written by another Python thread, which
    # could never run otherwise (the test would hang).
    filename = "python-live-stream.bp"
    shutil.rmtree(filename, ignore_errors=True)

    def ir_for(step):
        ir, _ = hand_built_ir()
        for block in range(2):
            temperature = partition(ir, 0, block).fetch("fields").child(0)
            check(temperature["name"] == "temperature", "first hand-built field")
            temperature.fetch("values").set(np.full(24, float(step)))
        return ir

    def first_value(data):
        fields = partition(data.node).fetch("fields")
        for i in range(fields.number_of_children()):
            if fields.child(i)["name"] == "temperature":
                return fields.child(i)["values"][0]
        raise AssertionError("no temperature field")

    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir_for(0))
    writer.end_step()

    reader = fides.Reader(filename, fides.InputType.BPFile, stream_steps=True)
    reader.set_data_source_path("source", filename)
    check(reader.prepare_next_step() == fides.StepStatus.OK, "step 0 is there")
    check(first_value(reader.read()) == 0.0, "step 0 values")

    def write_next_step():
        time.sleep(0.5)
        writer.begin_step()
        writer.write(ir_for(1))
        writer.end_step()
        writer.close()

    thread = threading.Thread(target=write_next_step)
    thread.start()
    status = reader.prepare_next_step()  # blocks until the thread wrote step 1
    thread.join()
    check(status == fides.StepStatus.OK, f"step 1 arrived: {status}")
    check(first_value(reader.read()) == 1.0, "step 1 values")
    check(reader.prepare_next_step() == fides.StepStatus.EndOfStream, "stream ends")
    reader.close()


def test_write_strided_geometry_metadata():
    # The case from the 2026-10-16 review: an origin given as a numpy
    # slice representing [10, 20, 30] was written as [10, -99, 20].
    filename = "python-strided-origin.bp"
    shutil.rmtree(filename, ignore_errors=True)
    ir, keep = hand_built_ir()
    # The partitions' origins: [10, 20, 30] moved by each block's start.
    wides = [np.array([10.0, -99.0, 20.0, -99.0, 30.0 + 2.0 * block, -99.0])
             for block in range(2)]
    for block in range(2):
        values = partition(ir, 0, block)["geometry/values"]
        values.fetch("origin").set_external(wides[block][::2])
    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    reader.read_metadata()
    data = reader.read()
    for block in range(2):
        origin = partition(data.node, 0, block)["geometry/values/origin"]
        check(np.array_equal(origin, [10.0, 20.0, 30.0 + 2.0 * block]),
              f"block {block}: strided origin written by value, got {origin}")


FIELD0 = "items/0/partitions/0/fields/0/values"


def test_array_outlives_read(src):
    # Data.array: one buffer of the read, owning its memory like a
    # fides::Buffer in C++, so it outlives the Data and the Reader.
    model = os.path.join(src, "structured.json")
    reference = fides.Reader(model).read()
    expected = partition(reference.node).fetch("fields").child(0)["values"].copy()
    expected_points = partition(reference.node)["geometry/values"].copy()

    def read_arrays():
        data = fides.Reader(model).read()
        return (data.array(FIELD0),
                data.array("items/[0]/partitions/[0]/geometry/values"),
                data.array("items/0/partitions/0/cells/0/structured/dims"))

    density, points, dims = read_arrays()
    churn(expected.nbytes)
    check(np.array_equal(density, expected), "Data.array stays valid after its Data and Reader")
    check(points.shape == (expected_points.size // 3, 3), f"points shaped (n, 3): {points.shape}")
    check(np.array_equal(points.ravel(), expected_points), "points values")
    check(list(dims) == list(cell_entry(partition(reference.node))["structured/dims"]),
          "a small leaf stored in the node itself (dims) outlives the Data too")
    check(not density.flags.writeable, "IR arrays are read-only")
    check(density.base is not None, "the array's base holds its owner")

    data = fides.Reader(model).read()
    for path, error in (("items/0/partitions/9/fields", KeyError),
                        ("items/0/partitions/0/fields/0", KeyError),
                        ("items/0/partitions/0/cells/0/shape", TypeError),
                        ("", KeyError)):
        try:
            data.array(path)
        except error:
            continue
        raise AssertionError(f"Data.array({path!r}) should raise {error.__name__}")


def test_array_pins_only_its_buffer(src):
    # Reading from a conduit.Node: every buffer of the read is the node's
    # memory, so the node stays referenced exactly as long as an array
    # recovered from the read does, and no longer.
    nx, ny, nz = 4, 3, 2
    node = conduit.Node()
    node["variables/density/shape"].set(np.array([nx, ny, nz], dtype=np.int64))
    node["variables/density/data"].set(np.arange(nx * ny * nz, dtype=np.float64))
    gc.collect()
    baseline = sys.getrefcount(node)

    reader = fides.Reader(os.path.join(src, "cartesian-conduit.json"))
    reader.set_data_source_node("source", node)
    data = reader.read()
    values = data.array(FIELD0)
    del data
    reader.close()
    del reader
    gc.collect()
    check(sys.getrefcount(node) == baseline + 1,
          f"the array alone keeps the source node: {sys.getrefcount(node)} vs {baseline}")
    check(values[-1] == nx * ny * nz - 1, "values served from the node")
    del values
    gc.collect()
    check(sys.getrefcount(node) == baseline, "dropping the array releases the source node")


def uniform_partition(ir, item, block, nx=4, ny=3, nz=2):
    p = ir.add_partition(item)
    set_uniform(p, block, nx, ny, nz)
    return p


def add_field(ir, p, name, association, values):
    f = p["fields"].append()
    f["name"] = name
    set_space(f, association)
    ir.bind(f["cell_blocks"].append() if association == "cells" else f, "values", values)


def read_back(filename):
    reader = fides.Reader(filename, fides.InputType.BPFile)
    reader.set_data_source_path("source", filename)
    reader.read_metadata()
    return reader.read()


def fields_of(data, block):
    fields = partition(data.node, 0, block).fetch("fields")
    return {fields.child(i)["name"]: f"items/0/partitions/{block}/fields/{i}/" +
            ("cell_blocks/0/values" if fields.child(i).has_child("cell_blocks") else "values")
            for i in range(fields.number_of_children())}


def test_ir_bind_pins_arrays():
    # fides.IR.bind keeps the arrays alive (OutputBuilder::BindBuffer): the
    # caller drops its references right after binding.
    filename = "python-ir.bp"
    shutil.rmtree(filename, ignore_errors=True)
    npts, ncells = 4 * 3 * 2, 3 * 2 * 1
    ir = fides.IR()
    item = ir.add_item("mesh")
    expected, refs = [], []
    for block in range(2):
        p = uniform_partition(ir, item, block)
        temp = np.arange(npts, dtype=np.float64) + 100.0 * block
        pres = np.arange(ncells, dtype=np.float32) + 0.5 + block
        vel = np.arange(3 * npts, dtype=np.float32).reshape(npts, 3) * (block + 1)
        expected.append({"temperature": temp.copy(), "pressure": pres.copy(), "velocity": vel.copy()})
        refs += [weakref.ref(temp), weakref.ref(pres), weakref.ref(vel)]
        add_field(ir, p, "temperature", "points", temp)
        add_field(ir, p, "pressure", "cells", pres)
        add_field(ir, p, "velocity", "points", vel)
        del temp, pres, vel
    churn(8 * npts)
    check(all(r() is not None for r in refs), "the IR keeps the bound arrays alive")
    check(ir.number_of_items == 1, "one item")
    check(int(partition(ir.node).fetch("fields").child(2)["values_num_components"]) == 3,
          "an (n, 3) array writes values_num_components")

    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    data = read_back(filename)
    for block in range(2):
        paths = fields_of(data, block)
        for name, values in expected[block].items():
            check(np.array_equal(data.array(paths[name]), values), f"{name} of block {block}")
    check(data.array(fields_of(data, 0)["velocity"]).shape == (npts, 3), "velocity as (n, 3)")

    # An array recovered from the IR keeps its own buffer, and only it.
    kept = ir.array("items/0/partitions/1/fields/0/values")
    del ir
    gc.collect()
    check(refs[3]() is not None, "the recovered array keeps its buffer (block 1 temperature)")
    check(all(r() is None for i, r in enumerate(refs) if i != 3),
          "the other arrays were released with the IR")
    check(np.array_equal(kept, expected[1]["temperature"]), "the recovered array's values")
    del kept
    gc.collect()
    check(refs[3]() is None, "dropping the recovered array releases its buffer")


def test_ir_bind_copies_other_layouts():
    # bind: a slice, a column and a byte-swapped array are bound as
    # contiguous native copies; ir.array of a strided set_external leaf
    # comes back compacted.
    filename = "python-ir-layouts.bp"
    shutil.rmtree(filename, ignore_errors=True)
    npts = 4 * 3 * 2
    wide = np.arange(2 * npts, dtype=np.float64)
    xyz = np.arange(3 * npts, dtype=np.int32).reshape(npts, 3)
    swapped = (np.arange(npts, dtype=np.float64) * 0.25).astype(
        np.dtype(np.float64).newbyteorder("S"))
    ir = fides.IR()
    item = ir.add_item()
    for block in range(2):
        p = uniform_partition(ir, item, block)
        add_field(ir, p, "every_other", "points", wide[block::2])
        add_field(ir, p, "column", "points", xyz[:, block])
        add_field(ir, p, "swapped", "points", swapped)
    bound = ir.array("items/0/partitions/0/fields/0/values")
    check(not np.shares_memory(bound, wide), "a slice is bound as a copy")
    wide[:] = -1.0  # the copy is what was bound

    writer = fides.Writer(filename)
    writer.begin_step()
    writer.write(ir)
    writer.end_step()
    writer.close()

    data = read_back(filename)
    for block in range(2):
        paths = fields_of(data, block)
        check(np.array_equal(data.array(paths["every_other"]),
                             np.arange(2 * npts, dtype=np.float64)[block::2]),
              f"every_other of block {block}")
        check(np.array_equal(data.array(paths["column"]), xyz[:, block]), f"column of block {block}")
        check(np.array_equal(data.array(paths["swapped"]), np.arange(npts) * 0.25),
              f"swapped of block {block}")

    # A leaf set with Conduit's own set_external is borrowed, not bound:
    # ir.array of a strided one is a compacted copy.
    p = partition(ir.node)
    origin = np.array([10.0, -99.0, 20.0, -99.0, 30.0, -99.0])
    p["geometry/values"].fetch("origin").set_external(origin[::2])
    got = ir.array("items/0/partitions/0/geometry/values/origin")
    check(np.array_equal(got, [10.0, 20.0, 30.0]) and not np.shares_memory(got, origin),
          f"a strided leaf comes back compacted: {got}")


def test_ir_rejects():
    ir = fides.IR()
    p = ir.add_partition(ir.add_item())
    other = fides.IR()
    for parent in (other.add_partition(other.add_item()), conduit.Node()):
        try:
            ir.bind(parent, "values", np.zeros(3))
        except ValueError:
            continue
        raise AssertionError("bind accepts only nodes of its own IR")
    try:
        ir.add_partition(conduit.Node())
        raise AssertionError("add_partition accepts only items of its own IR")
    except ValueError:
        pass
    for values, error in ((np.zeros(3, dtype=bool), TypeError),
                          (np.zeros((2, 2, 2)), ValueError),
                          (np.zeros(3, dtype=np.complex128), TypeError)):
        try:
            ir.bind(p, "values", values)
        except error:
            continue
        raise AssertionError(f"bind of {values.dtype} {values.shape} should raise {error.__name__}")
    ir.bind(p, "empty", np.zeros(0))
    check(p.has_child("empty") and p["empty"].size == 0 and p["empty"].dtype == np.float64,
          "an empty array is bound as a typed zero-length leaf, as by BindBuffer")

    tree = conduit.Node()
    tree["name"] = "root"
    ir.set_assembly(tree)
    check(ir.node["assembly/name"] == "root", "set_assembly copies the tree")


def test_ir_array_bound_back_does_not_leak():
    # ir.array of a leaf the IR does not own (an origin stored in the node
    # itself) is a copy. Were it a view pinning the IR, binding it back
    # into the same IR would make the IR keep itself alive.
    ir = fides.IR()
    item = ir.add_item()
    p0 = uniform_partition(ir, item, 0)
    p1 = uniform_partition(ir, item, 1)
    big = np.arange(1000.0)
    ref = weakref.ref(big)
    add_field(ir, p0, "big", "points", big)
    del big
    origin = ir.array("items/0/partitions/0/geometry/values/origin")
    check(origin.base is None, "a leaf the IR does not own comes back as a copy")
    ir.bind(p1["geometry/values"], "origin", origin)
    check(np.array_equal(ir.array("items/0/partitions/1/geometry/values/origin"), [0, 0, 0]),
          "the copied origin is bound")
    del origin, p0, p1, item, ir
    gc.collect()
    check(ref() is None, "deleting the IR frees its arrays")


def test_ir_rebind_components():
    # Rebinding a vector leaf as a scalar drops its component count.
    ir = fides.IR()
    f = ir.add_partition(ir.add_item())["fields"].append()
    ir.bind(f, "values", np.zeros((4, 3)))
    check(int(f["values_num_components"]) == 3, "a vector writes values_num_components")
    ir.bind(f, "values", np.ones(4))
    check(not f.has_child("values_num_components"), "a scalar rebinding removes it")
    check(ir.array("items/0/partitions/0/fields/0/values").shape == (4,), "read back as 4 scalars")


def test_fusion_options_are_not_read_selections(src):
    # The fusion options belong to the Viskores importer (fides::ToViskores);
    # the IR a read returns does not depend on them.
    reader = fides.Reader(os.path.join(src, "structured.json"))
    for key, value in (("plane_insertion", 1), ("add_r_field", True),
                       ("fusion_periodic_cellset", False)):
        try:
            reader.read({key: value})
        except KeyError as error:
            check("Viskores importer" in str(error), f"{key}: {error}")
            continue
        raise AssertionError(f"read accepted the importer option '{key}'")


def test_capsule_roundtrip(src):
    # Data.capsule() / IR.capsule() / Data.from_capsule(): the IR crosses
    # extension modules as a shared_ptr<OutputBuilder> without being copied.
    import ctypes

    reader = fides.Reader(os.path.join(src, "structured.json"))
    data = reader.read()
    expected = data.array("items/0/partitions/0/fields/0/values").copy()
    cap = data.capsule()
    check(type(cap).__name__ == "PyCapsule", "capsule() returns a PyCapsule")
    again = fides.Data.from_capsule(cap)
    del data, cap, reader
    gc.collect()
    churn(4 * expected.size)
    got = again.array("items/0/partitions/0/fields/0/values")
    check(np.array_equal(got, expected), "the wrapped IR outlives the original Data and capsule")
    check(again.number_of_items == 1, "same IR")

    ir = fides.IR()
    p = uniform_partition(ir, ir.add_item("mesh"), 0)
    temp = np.arange(4 * 3 * 2, dtype=np.float64)
    add_field(ir, p, "temperature", "points", temp)
    viewed = fides.Data.from_capsule(ir.capsule())
    check(np.shares_memory(viewed.array("items/0/partitions/0/fields/0/values"), temp),
          "IR.capsule() shares the bound arrays")

    new = ctypes.pythonapi.PyCapsule_New
    new.restype = ctypes.py_object
    new.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_void_p]
    for name in (b"not.fides", None):
        try:
            fides.Data.from_capsule(new(ctypes.c_void_p(1), name, None))
        except TypeError:
            pass
        else:
            raise AssertionError(f"a capsule named {name} must be rejected")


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
    test_node_outlives_data(src)
    test_conduit_source_lifetime(src)
    test_write_strided_arrays()
    test_write_rejects_mismatched_sizes()
    test_selections()
    test_read_without_metadata(src)
    test_write_whole_dataset_field()
    test_version_and_build_flags(src)
    test_blocking_calls_release_the_gil()
    test_write_strided_geometry_metadata()
    test_array_outlives_read(src)
    test_array_pins_only_its_buffer(src)
    test_ir_bind_pins_arrays()
    test_ir_bind_copies_other_layouts()
    test_ir_rejects()
    test_fusion_options_are_not_read_selections(src)
    test_ir_array_bound_back_does_not_leak()
    test_ir_rebind_components()
    test_capsule_roundtrip(src)
    print("all Python binding tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
