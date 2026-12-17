#!/usr/bin/env python
"""Tests of the tack layout (docs/dev/tack-layout.md): a schema body with
geometry, cells and fields, read from an in-memory Conduit node.

usage: pytest test_tack_layout.py
   or: python test_tack_layout.py      (no pytest needed; ctest runs this)

Each test builds the data a producer would hand Fides, reads it with
fides.Reader and checks the IR: the cases of the design (a uniform grid,
explicit mixed cells, fixed cell blocks, blocks listed in the data, entries
described in the data), the selections and the errors.
"""

import json
import sys

import numpy as np

import conduit
import fides


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def raises(fn, text):
    try:
        fn()
    except Exception as e:  # noqa: BLE001 -- any error, its message checked
        check(text in str(e), f"expected an error mentioning {text!r}, got: {e}")
        return
    raise AssertionError(f"expected an error mentioning {text!r}")


class Data:
    """A Conduit node in the layout of Fides' Conduit data source. Arrays are
    set_external on numpy memory kept here, so tests can check the IR's
    arrays are views of it."""

    def __init__(self):
        self.node = conduit.Node()
        self.arrays = {}

    def variable(self, name, *blocks):
        """Variable `name`, one array per block (one block: a plain variable)."""
        blocks = [np.ascontiguousarray(b) for b in blocks]
        self.arrays[name] = blocks
        base = "variables/" + name
        if len(blocks) == 1:
            self.node[base + "/shape"] = np.array(blocks[0].shape, dtype=np.int64)
            self.node[base + "/data"].set_external(blocks[0].reshape(-1))
        else:
            for b in blocks:
                entry = self.node.fetch(base + "/blocks").append()
                entry["shape"] = np.array(b.shape, dtype=np.int64)
                entry["data"].set_external(b.reshape(-1))
        return name

    def attribute(self, path, value):
        self.node[path] = value


class Result:
    """A read's IR. Children of a conduit.Node are views into it, so the node
    is kept here for as long as they are used."""

    def __init__(self, data):
        self.data = data
        self.node = data.node
        self.parts = self.node.fetch("items").child(0).fetch("partitions")

    def array(self, path):
        return self.data.array(path)

    def materialize(self, path):
        return self.data.materialize(path)


def read(body, data, selections=None):
    schema = {"mesh": dict({"data_sources": [{"name": "source", "type": "conduit"}]}, **body)}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString)
    reader.set_data_source_node("source", data.node)
    return Result(reader.read(selections or {}))


def partitions(result):
    return result.parts


def field_named(partition, name):
    fields = partition["fields"]
    for i in range(fields.number_of_children()):
        if fields.child(i)["name"] == name:
            return fields.child(i)
    raise AssertionError(f"no field {name!r}")


H1 = {"family": "H1", "order": 1}
L2_0 = {"family": "L2", "order": 0}


# -- the cases of the design ----------------------------------------------------------------


def test_uniform_grid():
    """Two partitions of one image, stacked along z: origin and spacing are the
    whole grid's (one block, shared), dims and start each partition's."""
    d = Data()
    d.variable("dims", np.array([3, 3, 3]), np.array([3, 3, 3]))
    d.variable("start", np.array([0, 0, 0]), np.array([0, 0, 2]))
    d.variable("origin", np.array([1.0, 2.0, 3.0]))
    d.variable("spacing", np.array([0.5, 0.5, 0.5]))
    d.variable("density", np.arange(27.0), np.arange(27.0) + 100)
    d.variable("pressure", np.arange(8.0), np.arange(8.0) + 10)
    body = {
        "geometry": {
            "space": H1,
            "units": "m",
            "values": {"kind": "uniform", "dims": "dims", "origin": "origin",
                       "spacing": "spacing", "start": "start"},
        },
        "cells": [{"shape": "hexahedron", "structured": {"dims": "dims", "start": "start"}}],
        "fields": [
            {"name": "density", "space": H1, "units": "kg/m^3", "values": "density"},
            {"name": "pressure", "space": L2_0, "units": "Pa", "values": "pressure"},
        ],
    }
    result = read(body, d)
    parts = partitions(result)
    check(parts.number_of_children() == 2, "two partitions")
    second = parts.child(1)
    g = second["geometry"]
    check(g["space/family"] == "H1" and int(g["space/order"]) == 1, "geometry space")
    check(g["units"] == "m", "geometry units")
    check(g["values/kind"] == "uniform", "a uniform descriptor")
    np.testing.assert_allclose(g["values/origin"], [1.0, 2.0, 4.0])  # origin + start * spacing
    cells = second["cells"].child(0)
    check(cells["shape"] == "hexahedron", "shape")
    np.testing.assert_array_equal(cells["structured/dims"], [3, 3, 3])
    np.testing.assert_array_equal(cells["structured/start"], [0, 0, 2])
    density = field_named(second, "density")
    check(density["units"] == "kg/m^3", "field units")
    np.testing.assert_array_equal(result.array("items/0/partitions/1/fields/0/values"),
                                  np.arange(27.0) + 100)
    pressure = field_named(second, "pressure")
    check(pressure["space/family"] == "L2" and int(pressure["space/order"]) == 0, "L2 order 0")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/1/fields/1/cell_blocks/0/values"), np.arange(8.0) + 10)
    points = result.materialize("items/0/partitions/1/geometry/values")
    check(points.shape == (27, 3), "27 points")
    np.testing.assert_allclose(points[0], [1.0, 2.0, 4.0])
    np.testing.assert_allclose(points[-1], [2.0, 3.0, 5.0])


def test_explicit_mixed_cells():
    """VTK's explicit cells: one mixed entry; a point field and a cell field."""
    d = Data()
    points = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.5, 0.5, 1]], dtype=float)
    d.variable("points", points)
    d.variable("cell_types", np.array([10, 10], dtype=np.uint8))
    d.variable("offsets", np.array([0, 4, 8], dtype=np.int64))
    d.variable("connectivity", np.array([0, 1, 2, 4, 0, 2, 3, 4], dtype=np.int64))
    d.variable("temperature", np.arange(5.0))
    d.variable("pressure", np.array([7.0, 8.0]))
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"shape": "mixed", "cell_types": "cell_types", "offsets": "offsets",
                   "connectivity": "connectivity"}],
        "fields": [
            {"name": "temperature", "space": H1, "units": "K", "values": "temperature"},
            {"name": "pressure", "space": L2_0, "values": "pressure"},
        ],
    }
    result = read(body, d)
    p = partitions(result).child(0)
    check(p["cells"].child(0)["shape"] == "mixed", "mixed")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/cells/0/offsets"), [0, 4, 8])
    geometry = result.array("items/0/partitions/0/geometry/values")
    check(np.shares_memory(geometry, d.arrays["points"][0]), "points are the producer's memory")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/fields/1/cell_blocks/0/values"), [7.0, 8.0])


def two_blocks():
    """Two hexahedra and a wedge on 14 points, in two cell blocks."""
    d = Data()
    pts = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
                    [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
                    [2, 0, 0], [2, 1, 0], [2, 0, 1], [2, 1, 1],
                    [3, 0, 0], [3, 0, 1]], dtype=float)
    d.variable("points", pts)
    d.variable("hex_rows", np.array([[0, 1, 2, 3, 4, 5, 6, 7],
                                     [1, 8, 9, 2, 5, 10, 11, 6]], dtype=np.int64))
    d.variable("wedge_rows", np.array([[8, 12, 9, 10, 13, 11]], dtype=np.int64))
    return d


def test_fixed_cell_blocks():
    """Cell blocks the schema lists, a field per block, one array over all cells
    split into views, an L2 field of an order per cell."""
    d = two_blocks()
    d.variable("p_hex", np.array([1.0, 2.0]))
    d.variable("p_wedge", np.array([3.0]))
    d.variable("all_cells", np.array([10.0, 20.0, 30.0]))
    d.variable("u_hex", np.arange(8.0 + 27.0))  # orders 1 and 2
    d.variable("u_wedge", np.arange(6.0))         # order 1
    d.variable("u_orders_hex", np.array([1, 2], dtype=np.int32))
    d.variable("u_orders_wedge", np.array([1], dtype=np.int32))
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [
            {"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
            {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"},
        ],
        "fields": [
            {"name": "pressure", "space": L2_0, "values": ["p_hex", "p_wedge"]},
            {"name": "id", "space": {"family": "cells"}, "values": "all_cells"},
            {"name": "u", "space": {"family": "L2", "basis": "gauss_lobatto", "order": "per_cell"},
             "values": ["u_hex", "u_wedge"], "orders": ["u_orders_hex", "u_orders_wedge"]},
        ],
    }
    result = read(body, d)
    p = partitions(result).child(0)
    check(p["cells"].number_of_children() == 2, "two cell entries")
    check(p["cells"].child(1)["name"] == "wedges", "entry names")
    conn = result.array("items/0/partitions/0/cells/0/connectivity")
    check(conn.shape == (2, 8), "hexahedra rows of 8")
    ids = field_named(p, "id")
    check(ids["cell_blocks"].number_of_children() == 2, "a view per entry")
    a = result.array("items/0/partitions/0/fields/1/cell_blocks/0/values")
    b = result.array("items/0/partitions/0/fields/1/cell_blocks/1/values")
    np.testing.assert_array_equal(a, [10.0, 20.0])
    np.testing.assert_array_equal(b, [30.0])
    check(np.shares_memory(b, d.arrays["all_cells"][0]), "a view, not a copy")
    u = field_named(p, "u")
    check(u["space/order"] == "per_cell" and u["space/basis"] == "gauss_lobatto", "u's space")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/fields/2/cell_blocks/0/orders"), [1, 2])


def test_curved_geometry_with_dof_tables():
    """A quadratic geometry: its values the points first, a dof table per block,
    and how many of its values are points."""
    d = two_blocks()
    n_points = 14
    hex_dofs = np.arange(2 * 27, dtype=np.int64).reshape(2, 27) + n_points
    wedge_dofs = np.arange(18, dtype=np.int64).reshape(1, 18) + n_points + 54
    d.variable("hex_dofs", hex_dofs.reshape(-1))       # flat: regrouped per cell
    d.variable("wedge_dofs", wedge_dofs)
    d.variable("nodes", np.zeros((n_points + 54 + 18, 3)))
    d.variable("n_points", np.array([n_points]))
    body = {
        "geometry": {"space": {"family": "H1", "order": 2}, "values": "nodes",
                     "num_points": "n_points", "dof_table": ["hex_dofs", "wedge_dofs"]},
        "cells": [
            {"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
            {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"},
        ],
        "fields": [],
    }
    result = read(body, d)
    g = partitions(result).child(0)["geometry"]
    check(int(g["num_points"]) == n_points, "num_points")
    table = result.array("items/0/partitions/0/geometry/cell_blocks/0/dof_table")
    check(table.shape == (2, 27), "a row of 27 per hexahedron")


def test_point_ghosts_and_global_ids():
    """The points' ghost marks and global ids are the geometry's, one per point:
    at order 1 one per value, above it one per point of the first num_points;
    either may be a descriptor."""
    d = two_blocks()
    n = 14
    d.variable("point_ghosts", (np.arange(n) % 2).astype(np.uint8))
    d.variable("point_ids", np.arange(n, dtype=np.int64) + 100)
    body = {
        "geometry": {"space": H1, "values": "points", "ghosts": "point_ghosts",
                     "global_ids": "point_ids"},
        "cells": [
            {"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
            {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"},
        ],
        "fields": [],
    }
    result = read(body, d)
    ghosts = result.array("items/0/partitions/0/geometry/ghosts")
    check(np.shares_memory(ghosts, d.arrays["point_ghosts"][0]), "ghosts are the producer's")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/geometry/global_ids"),
                                  np.arange(n) + 100)

    # Above order 1: one per point, counted by num_points; ids by a descriptor.
    d.variable("nodes", np.zeros((n + 54 + 18, 3)))
    d.variable("n_points", np.array([n]))
    d.variable("hex_dofs", np.arange(54, dtype=np.int64) + n)
    d.variable("wedge_dofs", np.arange(18, dtype=np.int64) + n + 54)
    curved = dict(body, geometry={
        "space": {"family": "H1", "order": 2}, "values": "nodes", "num_points": "n_points",
        "dof_table": ["hex_dofs", "wedge_dofs"], "ghosts": "point_ghosts",
        "global_ids": {"kind": "counting", "start": 100, "dtype": "int64"}})
    result = read(curved, d)
    ids = result.materialize("items/0/partitions/0/geometry/global_ids")
    np.testing.assert_array_equal(ids, np.arange(n) + 100)
    check(result.array("items/0/partitions/0/geometry/ghosts").shape == (n,), "one per point")

    no_count = dict(curved, geometry={k: v for k, v in curved["geometry"].items()
                                      if k != "num_points"})
    raises(lambda: read(no_count, d), "give 'num_points'")
    d.variable("short_ids", np.arange(3, dtype=np.int64))
    raises(lambda: read(dict(body, geometry=dict(body["geometry"], global_ids="short_ids")), d),
           "has 3 tuples, expected 14")
    raises(lambda: read(dict(body, geometry=dict(body["geometry"], ghosts="{block}/g")), d),
           "one array over the points")
    raises(lambda: read(dict(body, fields=[{"name": "x", "space": H1, "values": "points",
                                            "ghosts": "point_ghosts"}]), d),
           "ghosts")


class Steps:
    """One reader over several reads, as over steps: each read hands it the
    data of that step."""

    def __init__(self, body):
        schema = {"mesh": dict({"data_sources": [{"name": "source", "type": "conduit"}]}, **body)}
        self.reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString)

    def read(self, data, selections=None):
        self.reader.set_data_source_node("source", data.node)
        return Result(self.reader.read(selections or {}))


def test_static_parts():
    """A static part's variables are read on the first read and kept (copied):
    a later step need not have them. A variable a part that is not static also
    uses is read every time."""
    first = two_blocks()
    first.variable("t", np.arange(14.0))
    cells = [{"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
             {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"}]
    body = {
        "geometry": {"space": H1, "values": "points", "static": True},
        "cells": [dict(c, static=True) for c in cells],
        "fields": [{"name": "t", "space": H1, "values": "t"}],
    }
    steps = Steps(body)
    one = steps.read(first)
    points = one.array("items/0/partitions/0/geometry/values")
    np.testing.assert_array_equal(points, first.arrays["points"][0])
    check(not np.shares_memory(points, first.arrays["points"][0]), "a static array is a copy")

    later = Data()                                   # no points, no cells
    later.variable("t", np.arange(14.0) + 100)
    two = steps.read(later)
    np.testing.assert_array_equal(two.array("items/0/partitions/0/geometry/values"),
                                  first.arrays["points"][0])
    np.testing.assert_array_equal(two.array("items/0/partitions/0/cells/1/connectivity"),
                                  first.arrays["wedge_rows"][0])
    np.testing.assert_array_equal(two.array("items/0/partitions/0/fields/0/values"),
                                  np.arange(14.0) + 100)

    # Without static, the later step lacks what the part reads.
    moving = Steps(dict(body, geometry={"space": H1, "values": "points"}))
    moving.read(first)
    raises(lambda: moving.read(later), "variable 'points' is not in data source 'source'")

    # A field over the same variable is not static: the variable is read every time.
    shared = Steps(dict(body, fields=[{"name": "x", "space": H1, "values": "points"}]))
    shared.read(first)
    moved = two_blocks()
    moved.arrays["points"][0] += 1.0
    again = shared.read(moved)
    np.testing.assert_array_equal(again.array("items/0/partitions/0/geometry/values"),
                                  first.arrays["points"][0] + 1.0)  # read again

    # Kept by block selection: another block is read on the read that asks for it.
    d = Data()
    pts = [np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float) + k for k in range(2)]
    d.variable("points", *pts)
    d.variable("tris", *[np.array([[0, 1, 2]], dtype=np.int64)] * 2)
    blocks = Steps({"geometry": {"space": H1, "values": "points", "static": True},
                    "cells": {"blocks": [{"name": "tris", "shape": "triangle"}],
                              "each": {"connectivity": "tris"}, "static": True},
                    "fields": []})
    for k in (0, 1, 0):
        r = blocks.read(d, {"block_selection": [k]})
        np.testing.assert_array_equal(r.array("items/0/partitions/0/geometry/values"), pts[k])

    raises(lambda: read(dict(body, geometry={"space": H1, "values": "points", "static": "yes"}),
                        first), "geometry/static: must be true or false")


def test_named_bases():
    """A solver's nodes defined once, in a data source of their own, and named by
    a field's space: read on the first read and kept (a later read's bases
    source may be empty); the IR has them as inline nodes, plus their name and
    identity."""
    d = two_blocks()
    d.variable("hexes/u", np.arange(2 * 27.0))
    b = Data()
    gl = np.random.default_rng(1).random((27, 3))
    b.variable("hex_gl_2", gl)
    b.attribute("identity", "solver 1.0, Gauss-Legendre")
    b.attribute("order", 2)
    body = {
        "data_sources": [{"name": "source", "type": "conduit"},
                         {"name": "bases", "type": "conduit"}],
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"}],
        "bases": [{"name": "gl", "data_source": "bases", "identity": {"attribute": "identity"},
                   "nodes": {"hexahedron": {"2": "hex_gl_2"}}}],
        "fields": [{"name": "u", "values": "{block}/u",
                    "space": {"family": "L2", "basis": "nodal", "nodes": "gl",
                              "order": {"attribute": "order", "data_source": "bases"},
                              "nodes_identity": "solver 1.0, Gauss-Legendre"}}],
    }

    def reader(b_node):
        r = fides.Reader(json.dumps({"mesh": body}), fides.InputType.JSONString)

        def step(bases):
            r.set_data_source_node("source", d.node)
            r.set_data_source_node("bases", bases.node)
            return Result(r.read({}))
        return step

    step = reader(b)
    one = step(b)
    space = partitions(one).child(0)["fields"].child(0)["space"]
    check(space["nodes_name"] == "gl", "the basis's name")
    check(int(space["order"]) == 2, "a pointer naming its data source")
    check(space["nodes_identity"] == "solver 1.0, Gauss-Legendre", "its identity")
    nodes = one.array("items/0/partitions/0/fields/0/space/nodes/hexahedron/2")
    np.testing.assert_array_equal(nodes, gl)
    later = Data()                                       # no nodes, no identity now
    later.attribute("order", 2)
    two = step(later)
    np.testing.assert_array_equal(
        two.array("items/0/partitions/0/fields/0/space/nodes/hexahedron/2"), gl)

    def fails(change, text):
        saved = json.dumps(body)
        change(body)
        try:
            raises(lambda: reader(b)(b), text)
        finally:
            body.clear()
            body.update(json.loads(saved))

    fails(lambda x: x["fields"][0]["space"].update(nodes_identity="other"),
          "expects basis 'gl' to be 'other'")
    fails(lambda x: x["fields"][0]["space"].update(nodes="lobatto"),
          "names basis 'lobatto', which 'bases' does not define")
    fails(lambda x: x.pop("bases"), "bases: is not given")
    fails(lambda x: x["bases"].append(x["bases"][0]), "names basis 'gl' again")


def items_of(result):
    items = result.node.fetch("items")
    return {items.child(i)["name"]: items.child(i) for i in range(items.number_of_children())}


def particles(d, name, n, k):
    d.variable(f"{name}/position", np.full((n, 3), float(k)))
    d.variable(f"{name}/weight", np.arange(float(n)) + k)


SPECIES = {"data_set": {
    "geometry": {"space": H1, "values": "{dataset}/position", "static": True},
    "cells": [],
    "fields": [{"name": "weight", "space": {"family": "points"},
                "values": "{dataset}/weight"}]}}


def test_a_group_of_datasets_named_in_the_data():
    """datasets: a fixed mesh beside a group of particle species whose names
    are in the data, each species' entry a template ({dataset}); the assembly
    names the group. Names may change between reads; a species that stays keeps
    its model (its static geometry)."""
    d = two_blocks()
    particles(d, "electrons", 3, 1)
    particles(d, "ions", 2, 2)
    d.attribute("fides/species", ["electrons", "ions"])
    body = {
        "datasets": [
            {"name": "mesh", "data_set": {
                "geometry": {"space": H1, "values": "points"},
                "cells": [{"shape": "hexahedron", "connectivity": "hex_rows"}],
                "fields": []}},
            {"name": "species", "names": {"attribute": "fides/species"}, "each": SPECIES},
        ],
        "assembly": {"name": "run", "children": [
            {"name": "domain", "datasets": ["mesh"]},
            {"name": "particles", "datasets": ["species"]}]},
    }
    steps = Steps(body)
    steps.reader.set_data_source_node("source", d.node)
    check(steps.reader.dataset_names() == ["mesh", "electrons", "ions"], "the names, resolved")
    one = steps.read(d)
    items = items_of(one)
    check(list(items) == ["mesh", "electrons", "ions"], f"items: {list(items)}")
    ions = items["ions"]["partitions"].child(0)
    np.testing.assert_array_equal(ions["fields"].child(0)["values"], [2.0, 3.0])
    assembly = one.node["assembly"]
    leaves = assembly["children"].child(1)["datasets"]
    check([leaves.child(i).value() for i in range(leaves.number_of_children())]
          == ["electrons", "ions"], "the group's leaf lists its datasets")

    # The next step: positrons appear; the electrons' positions are not written
    # again (static), the ions' are.
    later = two_blocks()
    particles(later, "ions", 2, 5)
    particles(later, "positrons", 4, 7)
    later.variable("electrons/weight", np.arange(3.0) + 10)
    later.attribute("fides/species", ["electrons", "ions", "positrons"])
    two = steps.read(later)
    items = items_of(two)
    check(list(items) == ["mesh", "electrons", "ions", "positrons"], f"items: {list(items)}")
    np.testing.assert_array_equal(items["electrons"]["partitions"].child(0)["geometry/values"],
                                  np.full((3, 3), 1.0).reshape(-1))
    np.testing.assert_array_equal(items["positrons"]["partitions"].child(0)["fields"]
                                  .child(0)["values"], np.arange(4.0) + 7)

    # Names in the schema; a group's name duplicating an entry's.
    fixed = dict(body, datasets=[body["datasets"][0],
                                 dict(body["datasets"][1], names=["ions"])])
    check(list(items_of(Steps(fixed).read(d))) == ["mesh", "ions"], "names in the schema")
    raises(lambda: Steps(dict(body, datasets=[body["datasets"][0],
                                              dict(body["datasets"][1], name="mesh")])),
           "lists name 'mesh' twice")
    raises(lambda: Steps(dict(body, assembly={"name": "run", "datasets": ["nothing"]})),
           "references unknown dataset 'nothing'")
    d.attribute("fides/species", ["ions", "mesh"])
    raises(lambda: Steps(body).read(d), "'mesh' is listed twice")


def test_datasets_described_in_the_data():
    """datasets: a pointer to the entries themselves, flattened as attributes
    (fides/datasets/0/name, fides/datasets/0/data_set/geometry/values, ...)."""
    d = Data()
    particles(d, "electrons", 3, 1)
    particles(d, "ions", 2, 2)
    for i, name in enumerate(["electrons", "ions"]):
        base = f"fides/datasets/{i}"
        d.attribute(f"{base}/name", name)
        d.attribute(f"{base}/data_set/geometry/values", f"{name}/position")
        d.attribute(f"{base}/data_set/geometry/space/family", "H1")
        d.attribute(f"{base}/data_set/geometry/space/order", 1)
        d.attribute(f"{base}/data_set/cells", conduit.Node())
        d.attribute(f"{base}/data_set/fields/0/name", "weight")
        d.attribute(f"{base}/data_set/fields/0/space/family", "points")
        d.attribute(f"{base}/data_set/fields/0/values", f"{name}/weight")
    body = {"datasets": {"attribute": "fides/datasets"},
            "assembly": {"name": "run", "datasets": ["ions"]}}
    one = Steps(body).read(d)
    items = items_of(one)
    check(list(items) == ["electrons", "ions"], f"items: {list(items)}")
    np.testing.assert_array_equal(items["ions"]["partitions"].child(0)["fields"].child(0)["values"],
                                  [2.0, 3.0])
    raises(lambda: Steps(dict(body, assembly={"name": "run", "datasets": ["muons"]})).read(d),
           "references unknown dataset 'muons'")


def test_counts_against_the_spaces():
    """An L2 field's values per cell entry are its cells' orders' (Q_p on a
    hexahedron, the product on a wedge), and an H1 dof table's rows as wide as
    its order's nodes; an order per cell is summed."""
    d = two_blocks()
    cells = [{"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
             {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"}]
    d.variable("hexes/u", np.arange(2 * 27.0))
    d.variable("wedges/u", np.arange(18.0))
    body = {"geometry": {"space": H1, "values": "points"}, "cells": cells,
            "fields": [{"name": "u", "space": {"family": "L2", "order": 2},
                        "values": "{block}/u"}]}
    read(body, d)
    d.variable("wedges/short", np.arange(17.0))
    short = dict(body, fields=[dict(body["fields"][0], values=["hexes/u", "wedges/short"])])
    raises(lambda: read(short, d), "has 17 values for cell entry 1 (wedge); its cells' orders "
                                   "need 18")

    # An order per cell: 8 + 27 values for orders 1 and 2.
    d.variable("hex_orders", np.array([1, 2], np.int32))
    d.variable("hexes/v", np.arange(35.0))
    d.variable("wedges/v", np.arange(6.0))
    per_cell = dict(body, fields=[{
        "name": "v", "space": {"family": "L2", "order": "per_cell"}, "values": "{block}/v",
        "orders": ["hex_orders", {"kind": "constant", "value": [1], "dtype": "int32"}]}])
    read(per_cell, d)
    d.variable("hexes/long", np.arange(36.0))
    long_ = dict(per_cell, fields=[dict(per_cell["fields"][0], values=["hexes/long", "wedges/v"])])
    raises(lambda: read(long_, d), "has 36 values for cell entry 0 (hexahedron)")

    # A dof table's width.
    d.variable("nodes", np.zeros((14 + 54 + 18, 3)))
    d.variable("n_points", np.array([14]))
    d.variable("hex_dofs", np.arange(2 * 20, dtype=np.int64).reshape(2, 20))
    d.variable("wedge_dofs", np.arange(18, dtype=np.int64).reshape(1, 18))
    curved = {"geometry": {"space": {"family": "H1", "order": 2}, "values": "nodes",
                           "num_points": "n_points", "dof_table": ["hex_dofs", "wedge_dofs"]},
              "cells": cells, "fields": []}
    raises(lambda: read(curved, d), "has rows of 20 for cell entry 0; a hexahedron of order 2 "
                                    "has 27 nodes")


def test_units_kept_as_attributes():
    """A field's units (and the geometry's) may be an attribute of the data."""
    d = two_blocks()
    d.variable("T", np.arange(14.0))
    d.attribute("T/units", "K")
    d.attribute("points/units", "mm")
    body = {"geometry": {"space": H1, "values": "points", "units": {"attribute": "points/units"}},
            "cells": [{"shape": "hexahedron", "connectivity": "hex_rows"}],
            "fields": [{"name": "T", "space": H1, "units": {"attribute": "T/units"},
                        "values": "T"}]}
    result = read(body, d)                       # holds the IR its views are into
    p = partitions(result).child(0)
    check(p["geometry/units"] == "mm" and p["fields"].child(0)["units"] == "K", "units")


def amr_data():
    """A hierarchy of two levels over two blocks (two writing ranks): block 0
    has a level-0 box and the level-1 box refining part of it, block 1 a second
    level-0 box. Level 0's domain is 4 x 4 x 4 cells."""
    d = Data()
    d.variable("domain_dims", np.array([5, 5, 5]))
    d.variable("origin", np.zeros(3))
    d.variable("dx0", np.ones(3))
    d.variable("ratios", np.array([2]))
    d.variable("box_lo", np.array([[0, 0, 0], [0, 0, 0]]), np.array([[0, 0, 2]]))
    d.variable("box_hi", np.array([[3, 3, 1], [3, 3, 3]]), np.array([[3, 3, 3]]))
    d.variable("box_level", np.array([0, 1]), np.array([0]))
    d.variable("density", np.arange(32 + 64.0), np.arange(32.0) + 1000)     # cells
    d.variable("phi", np.arange(75 + 125.0), np.arange(75.0))               # points
    d.variable("velocity", np.arange(3 * 96.0), np.arange(3 * 32.0))        # blocked
    return d


AMR = {
    "geometry": {"space": H1, "values": {"kind": "uniform", "dims": "domain_dims",
                                         "origin": "origin", "spacing": "dx0"}},
    "cells": [{"shape": "hexahedron",
               "boxes": {"lo": "box_lo", "hi": "box_hi", "level": "box_level"}}],
    "hierarchy": {"kind": "amr", "ratios": "ratios"},
    "fields": [
        {"name": "density", "space": L2_0, "values": "density"},
        {"name": "phi", "space": H1, "values": "phi"},
        {"name": "velocity", "space": L2_0, "components": 3, "component_layout": "blocked",
         "values": "velocity"},
    ],
}


def test_amr_hierarchy():
    """Boxes are cell indices, hi inclusive, a level each; a field's values are
    every box's end to end, one array a block, with offsets computed from the
    boxes (cells or points by the field's space). The item's hierarchy has
    every block's boxes, whatever blocks are selected."""
    d = amr_data()
    result = read(AMR, d)
    hierarchy = result.node["items"].child(0)["hierarchy"]
    check(hierarchy["kind"] == "amr", "kind")
    np.testing.assert_array_equal(hierarchy["ratios"], [2])
    np.testing.assert_array_equal(hierarchy["boxes/level"], [0, 1, 0])
    np.testing.assert_array_equal(hierarchy["boxes/block"], [0, 0, 1])
    np.testing.assert_array_equal(np.asarray(hierarchy["boxes/hi"]).reshape(-1, 3),
                                  [[3, 3, 1], [3, 3, 3], [3, 3, 3]])
    parts = partitions(result)
    check(parts.number_of_children() == 2, "a partition a block")
    p0 = parts.child(0)
    check(p0["cells"].child(0)["ghost_layers"] == 0, "no ghost layers")
    lo = result.array("items/0/partitions/0/cells/0/boxes/lo")
    check(lo.shape == (2, 3), "block 0's two boxes")
    density = field_named(p0, "density")["cell_blocks"].child(0)
    np.testing.assert_array_equal(density["offsets"], [0, 32, 96])
    values = result.array("items/0/partitions/0/fields/0/cell_blocks/0/values")
    check(np.shares_memory(values, d.arrays["density"][0]), "one buffer, the producer's")
    np.testing.assert_array_equal(field_named(p0, "phi")["offsets"], [0, 75, 200])
    velocity = field_named(p0, "velocity")["cell_blocks"].child(0)
    check(velocity["component_layout"] == "blocked" and velocity["components"] == 3, "blocked")
    np.testing.assert_array_equal(velocity["offsets"], [0, 32, 96])

    # One block selected: its partition, and still the whole hierarchy.
    one = read(AMR, d, {"block_selection": [1]})
    check(partitions(one).number_of_children() == 1, "one partition")
    np.testing.assert_array_equal(
        one.array("items/0/partitions/0/cells/0/boxes/lo"), [[0, 0, 2]])
    np.testing.assert_array_equal(
        field_named(partitions(one).child(0), "density")["cell_blocks"].child(0)["offsets"],
        [0, 32])
    np.testing.assert_array_equal(one.node["items"].child(0)["hierarchy/boxes/level"], [0, 1, 0])


def test_amr_ghost_layers_2d_and_errors():
    """Ghost layers grow every box; a 2D box's missing axis is lo 0, hi -1."""
    d = Data()
    d.variable("domain_dims", np.array([5, 5, 1]))
    d.variable("box_lo", np.array([[0, 0, 0]]))
    d.variable("box_hi", np.array([[3, 3, -1]]))
    d.variable("rho", np.arange(6 * 6.0))              # (4 + 2) x (4 + 2) cells, 1 layer
    d.variable("phi", np.arange(7 * 7.0))
    body = {"geometry": {"space": H1, "values": {"kind": "uniform", "dims": "domain_dims"}},
            "cells": [{"shape": "quad", "boxes": {"lo": "box_lo", "hi": "box_hi"},
                       "ghost_layers": 1}],
            "hierarchy": {"kind": "amr"},
            "fields": [{"name": "rho", "space": L2_0, "values": "rho"},
                       {"name": "phi", "space": H1, "values": "phi"}]}
    result = read(body, d)
    p = partitions(result).child(0)
    check(p["cells"].child(0)["ghost_layers"] == 1, "one ghost layer")
    np.testing.assert_array_equal(field_named(p, "rho")["cell_blocks"].child(0)["offsets"],
                                  [0, 36])
    np.testing.assert_array_equal(field_named(p, "phi")["offsets"], [0, 49])
    np.testing.assert_array_equal(result.node["items"].child(0)["hierarchy/boxes/level"], [0])

    d = amr_data()
    raises(lambda: read({k: v for k, v in AMR.items() if k != "hierarchy"}, d),
           "has boxes; give the 'hierarchy'")
    raises(lambda: read(dict(AMR, hierarchy={"kind": "amr"}), d),
           "has level 1, but the hierarchy has 1 level(s)")
    d.variable("short", np.arange(95.0), np.arange(32.0))
    raises(lambda: read(dict(AMR, fields=[{"name": "x", "space": L2_0, "values": "short"}]), d),
           "has 95 tuples, expected 96")
    raises(lambda: read(dict(AMR, fields=[{"name": "x", "space": {"family": "L2", "order": 1},
                                           "values": "density"}]), d), "is an AMR field")
    raises(lambda: read(dict(AMR, sets=[{"name": "s", "on": "points", "ids": "box_level"}]), d),
           "not read for an AMR hierarchy yet")
    raises(lambda: read(dict(AMR, fields=[{"name": "x", "space": L2_0, "components": 3,
                                           "component_layout": "blocked", "values": "density"}]),
                        d), "blocked components")


def octree_data():
    """Two root cells; tree 0 refined once (its 8 children), tree 1 a leaf: 10
    nodes in pre-order, every one with values."""
    d = Data()
    d.variable("root_dims", np.array([3, 2, 2]))
    d.variable("tree", np.array([0] * 9 + [1], np.int64))
    d.variable("level", np.array([0] + [1] * 8 + [0], np.uint8))
    d.variable("key", np.array([0, 0, 1, 2, 3, 4, 5, 6, 7, 0], np.uint64))
    d.variable("mask", np.array([0] * 9 + [1], np.uint8))
    d.variable("density", np.arange(10.0))
    return d


OCTREE = {
    "geometry": {"space": H1, "values": {"kind": "uniform", "dims": "root_dims"}},
    "cells": [{"shape": "hexahedron", "structured": {"dims": "root_dims"},
               "refined": {"kind": "octree", "tree": "tree", "level": "level", "key": "key"},
               "hidden": "mask"}],
    "fields": [{"name": "density", "space": L2_0, "values": "density"}],
}


def test_octree_forest():
    """A structured grid of roots refined into octrees: the cells are the nodes
    (tree, level, Morton key), every one stored; cell data one a node."""
    d = octree_data()
    result = read(OCTREE, d)
    cells = partitions(result).child(0)["cells"].child(0)
    check(cells["refined/kind"] == "octree", "an octree")
    np.testing.assert_array_equal(cells["structured/dims"], [3, 2, 2])
    key = result.array("items/0/partitions/0/cells/0/refined/key")
    check(np.shares_memory(key, d.arrays["key"][0]), "the producer's keys")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/cells/0/hidden"),
                                  [0] * 9 + [1])
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/fields/0/cell_blocks/0/values"), np.arange(10.0))

    d.variable("short", np.arange(9.0))
    raises(lambda: read(dict(OCTREE, fields=[{"name": "x", "space": L2_0, "values": "short"}]),
                        d), "has 9 tuples, expected 10")
    raises(lambda: read(dict(OCTREE, fields=[{"name": "x", "space": H1, "values": "density"}]),
                        d), "is on an octree's nodes")
    d.variable("short_key", np.arange(3, dtype=np.uint64))
    bad = dict(OCTREE["cells"][0], refined=dict(OCTREE["cells"][0]["refined"], key="short_key"))
    raises(lambda: read(dict(OCTREE, cells=[bad]), d), "has 3 tuples, expected 10")
    raises(lambda: read(dict(OCTREE, cells=[{"shape": "hexahedron", "connectivity": "tree",
                                             "refined": OCTREE["cells"][0]["refined"]}]), d),
           "refines a structured grid of roots")


def test_polydata_and_whole_dataset_fields():
    """vtkPolyData's kinds as entries of cells of any size (offsets and a flat
    connectivity, VTK's cell-array layout); one cell field over all of them,
    split per entry; a whole-data-set field of any length."""
    d = Data()
    d.variable("points", np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [2, 0, 0]],
                                  dtype=float))
    d.variable("vert_offsets", np.array([0, 1], np.int64))
    d.variable("vert_conn", np.array([4], np.int64))
    d.variable("line_offsets", np.array([0, 3], np.int64))
    d.variable("line_conn", np.array([0, 1, 4], np.int64))
    d.variable("poly_offsets", np.array([0, 3, 7], np.int64))
    d.variable("poly_conn", np.array([0, 1, 2, 0, 1, 2, 3], np.int64))
    d.variable("id", np.arange(4.0))                          # verts, lines, polys in order
    d.variable("time_history", np.array([0.0, 0.5, 1.0]))
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"shape": "poly_vertex", "offsets": "vert_offsets", "connectivity": "vert_conn"},
                  {"shape": "polyline", "offsets": "line_offsets", "connectivity": "line_conn"},
                  {"shape": "polygon", "offsets": "poly_offsets", "connectivity": "poly_conn"}],
        "fields": [{"name": "id", "space": L2_0, "values": "id"},
                   {"name": "time_history", "space": {"family": "whole_dataset"},
                    "values": "time_history"}],
    }
    result = read(body, d)
    p = partitions(result).child(0)
    check(p["cells"].child(2)["shape"] == "polygon", "the polygons")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/cells/2/offsets"), [0, 3, 7])
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/fields/0/cell_blocks/2/values"), [2.0, 3.0])
    history = field_named(p, "time_history")
    check(history["space/family"] == "whole_dataset", "a whole-data-set field")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/fields/1/values"),
                                  [0.0, 0.5, 1.0])
    raises(lambda: read(dict(body, cells=[{"shape": "polygon", "connectivity": "poly_conn"}]),
                        d), "need 'offsets' and 'connectivity'")
    raises(lambda: read(dict(body, fields=[{"name": "h", "space": {"family": "whole_dataset"},
                                            "values": ["time_history"] * 3}]), d),
           "is the whole data set's")


def blocks_in_the_data(d, blocks):
    """This run's blocks, listed in the data (flattened, as ADIOS2 attributes)."""
    for i, (name, shape) in enumerate(blocks):
        d.attribute(f"fides/blocks/{i}/name", name)
        d.attribute(f"fides/blocks/{i}/shape", shape)


def test_blocks_listed_in_the_data():
    """cells: {blocks, each}: the block list from an attribute, arrays by
    template; a field's order by pointer; a template's missing variable leaves
    its block without values."""
    d = two_blocks()
    blocks_in_the_data(d, [("hexes", "hexahedron"), ("wedges", "wedge")])
    d.variable("hexes/connectivity", d.arrays["hex_rows"][0])
    d.variable("wedges/connectivity", d.arrays["wedge_rows"][0])
    d.variable("hexes/ghosts", np.array([0, 1], dtype=np.uint8))
    d.variable("hexes/pressure", np.array([1.0, 2.0]))
    d.variable("wedges/pressure", np.array([3.0]))
    d.variable("hexes/u", np.arange(2 * 27.0))
    d.attribute("fides/fields/u/order", 2)
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": {"blocks": {"attribute": "fides/blocks"},
                  "each": {"connectivity": "{block}/connectivity", "ghosts": "{block}/ghosts"}},
        "fields": [
            {"name": "pressure", "space": L2_0, "values": "{block}/pressure"},
            {"name": "u", "space": {"family": "L2", "basis": "gauss_lobatto",
                                    "order": {"attribute": "fides/fields/u/order"}},
             "values": "{block}/u"},
        ],
    }
    result = read(body, d)
    p = partitions(result).child(0)
    cells = p["cells"]
    check(cells.child(0)["name"] == "hexes" and cells.child(1)["shape"] == "wedge", "the blocks")
    check(cells.child(0).has_child("ghosts"), "the hexahedra's ghosts")
    check(not cells.child(1).has_child("ghosts"), "no ghosts variable: none")
    u = field_named(p, "u")
    check(int(u["space/order"]) == 2, "order from the data")
    check(u["cell_blocks"].child(0).has_child("values"), "u on the hexahedra")
    check(not u["cell_blocks"].child(1).has_child("values"), "no u on the wedge")


def test_entries_described_in_the_data():
    """cells and fields pointers: each entry's metadata in the data."""
    d = two_blocks()
    d.attribute("fides/cells/0/name", "hexes")
    d.attribute("fides/cells/0/shape", "hexahedron")
    d.attribute("fides/cells/0/connectivity", "hex_rows")
    d.attribute("fides/cells/1/name", "wedges")
    d.attribute("fides/cells/1/shape", "wedge")
    d.attribute("fides/cells/1/connectivity", "wedge_rows")
    d.variable("p_hex", np.array([1.0, 2.0]))
    d.variable("p_wedge", np.array([3.0]))
    d.variable("temp", np.arange(14.0))
    d.attribute("fides/fields/pressure/space/family", "L2")
    d.attribute("fides/fields/pressure/space/order", 0)
    d.attribute("fides/fields/pressure/values/0", "p_hex")
    d.attribute("fides/fields/pressure/values/1", "p_wedge")
    d.attribute("fides/fields/temperature/space/family", "H1")
    d.attribute("fides/fields/temperature/space/order", 1)
    d.attribute("fides/fields/temperature/values", "temp")
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": {"attribute": "fides/cells"},
        "fields": {"attribute": "fides/fields"},
    }
    result = read(body, d)
    p = partitions(result).child(0)
    check(p["cells"].number_of_children() == 2, "two entries from the data")
    names = sorted(p["fields"].child(i)["name"] for i in range(p["fields"].number_of_children()))
    check(names == ["pressure", "temperature"], f"fields from the data: {names}")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/fields/0/cell_blocks/1/values"), [3.0])


def test_partitions_and_selections():
    """Each variable's blocks are the partitions; block and field selections."""
    d = Data()
    pts = [np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0]], dtype=float) + k for k in range(3)]
    d.variable("points", *pts)
    d.variable("tris", *[np.array([[0, 1, 2]], dtype=np.int64)] * 3)
    d.variable("t", *[np.full(3, float(k)) for k in range(3)])
    d.variable("q", *[np.full(1, float(k)) for k in range(3)])
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"shape": "triangle", "connectivity": "tris"}],
        "fields": [{"name": "t", "space": H1, "values": "t"},
                   {"name": "q", "space": L2_0, "values": "q"}],
    }
    every = read(body, d)
    check(partitions(every).number_of_children() == 3, "three partitions")
    one = read(body, d, {"block_selection": [2], "fields": ["q"]})
    p = partitions(one)
    check(p.number_of_children() == 1, "one block selected")
    check(p.child(0)["fields"].number_of_children() == 1, "one field selected")
    np.testing.assert_array_equal(one.array("items/0/partitions/0/fields/0/cell_blocks/0/values"),
                                  [2.0])


def test_sets():
    """Named sets: a point set by ids; a face set per cell entry by template (an
    entry without the variable has no members), in CGNS's side order; sets
    described in the data through a pointer."""
    d = two_blocks()
    d.variable("corner_ids", np.array([0, 13], dtype=np.int64))
    d.variable("hexes/wall_cells", np.array([1], dtype=np.int64))
    d.variable("hexes/wall_sides", np.array([4], dtype=np.uint8))
    body = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [
            {"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"},
            {"name": "wedges", "shape": "wedge", "connectivity": "wedge_rows"},
        ],
        "fields": [],
        "sets": [
            {"name": "corners", "on": "points", "ids": "corner_ids"},
            {"name": "wall", "on": "faces", "side_order": "cgns",
             "cells": "{block}/wall_cells", "sides": "{block}/wall_sides"},
        ],
    }
    result = read(body, d)
    sets = partitions(result).child(0)["sets"]
    check(sets.number_of_children() == 2, "two sets")
    check(sets.child(0)["on"] == "points", "a point set")
    np.testing.assert_array_equal(result.array("items/0/partitions/0/sets/0/ids"), [0, 13])
    wall = sets.child(1)
    check(wall["side_order"] == "cgns", "the side order")
    check(wall["cell_blocks"].number_of_children() == 2, "an entry per cell entry")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/sets/1/cell_blocks/0/sides"), [4])
    check(not wall["cell_blocks"].child(1).has_child("cells"), "no members on the wedges")

    # The same sets in the data: an object keyed by name.
    d.attribute("fides/sets/inflow/on", "faces")
    d.attribute("fides/sets/inflow/cells/0", "hexes/wall_cells")
    d.attribute("fides/sets/inflow/cells/1", "")
    d.attribute("fides/sets/inflow/sides/0", "hexes/wall_sides")
    d.attribute("fides/sets/inflow/sides/1", "")
    body["sets"] = {"attribute": "fides/sets"}
    result = read(body, d)
    inflow = partitions(result).child(0)["sets"].child(0)
    check(inflow["name"] == "inflow", "named by its key")
    np.testing.assert_array_equal(
        result.array("items/0/partitions/0/sets/0/cell_blocks/0/cells"), [1])

    # A set described in another data source: its pointers are read there.
    tags = Data()
    tags.variable("blade_cells", np.array([0], dtype=np.int64))
    tags.attribute("fides/sets/blade/cells/0", "blade_cells")
    tags.attribute("fides/sets/blade/cells/1", "")
    body["sets"] = [{"name": "blade", "data_source": "tags", "on": "cells",
                     "cells": {"attribute": "fides/sets/blade/cells"}}]
    schema = {"mesh": dict({"data_sources": [{"name": "source", "type": "conduit"},
                                             {"name": "tags", "type": "conduit"}]}, **body)}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString)
    reader.set_data_source_node("source", d.node)
    reader.set_data_source_node("tags", tags.node)
    other = Result(reader.read())
    np.testing.assert_array_equal(
        other.array("items/0/partitions/0/sets/0/cell_blocks/0/cells"), [0])

    body["sets"] = [{"name": "x", "on": "edges", "ids": "corner_ids"}]
    raises(lambda: read(body, d), "a set is on points, cells or faces")
    body["sets"] = [{"name": "x", "on": "faces", "cells": "{block}/wall_cells"}]
    raises(lambda: read(body, d), "needs 'sides'")


def test_pointers_into_an_adios2_file():
    """The block list, an order and a descriptor as flattened ADIOS2 attributes
    of a BP file (fides/blocks/0/name, ...), read through the same pointers."""
    try:
        import adios2
    except ImportError:
        print("skip: no adios2 Python module")
        return
    import os
    import tempfile
    d = two_blocks()
    path = os.path.join(tempfile.mkdtemp(), "run.bp")
    arrays = {
        "points": d.arrays["points"][0],
        "hexes/connectivity": d.arrays["hex_rows"][0],
        "wedges/connectivity": d.arrays["wedge_rows"][0],
        "hexes/u": np.arange(2 * 27.0),
        "wedges/u": np.arange(18.0),
    }
    with adios2.Stream(path, "w") as out:
        for _ in out.steps(1):
            for name, a in arrays.items():
                a = np.ascontiguousarray(a)
                out.write(name, a, list(a.shape), [0] * a.ndim, list(a.shape))
            for i, (name, shape) in enumerate([("hexes", "hexahedron"), ("wedges", "wedge")]):
                out.write_attribute(f"fides/blocks/{i}/name", name)
                out.write_attribute(f"fides/blocks/{i}/shape", shape)
            out.write_attribute("fides/fields/u/order", np.array([2], np.int32))
            out.write_attribute("fides/fields/temperature/values/kind", "constant")
            out.write_attribute("fides/fields/temperature/values/value", np.array([300.0]))
            out.write_attribute("fides/fields/temperature/values/size", np.array([14], np.int64))
    schema = {"run": {
        "data_sources": [{"name": "source", "filename_mode": "input"}],
        "geometry": {"space": H1, "values": "points"},
        "cells": {"blocks": {"attribute": "fides/blocks"},
                  "each": {"connectivity": "{block}/connectivity"}},
        "fields": [
            {"name": "u", "space": {"family": "L2", "order": {"attribute": "fides/fields/u/order"}},
             "values": "{block}/u"},
            {"name": "temperature", "space": H1,
             "values": {"attribute": "fides/fields/temperature/values"}},
        ],
    }}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString)
    reader.set_data_source_path("source", path)
    result = Result(reader.read())
    p = partitions(result).child(0)
    cells = p["cells"]
    check(cells.number_of_children() == 2 and cells.child(1)["name"] == "wedges", "the blocks")
    check(result.array("items/0/partitions/0/cells/1/connectivity").shape == (1, 6), "wedge rows")
    u = field_named(p, "u")
    check(int(u["space/order"]) == 2, "an int32 attribute")
    temperature = field_named(p, "temperature")
    check(temperature["values/kind"] == "constant", "a descriptor from attributes")
    np.testing.assert_array_equal(
        result.materialize("items/0/partitions/0/fields/1/values"), np.full(14, 300.0))


def test_numbers_in_an_adios2_file():
    """A grid's dims, origin and spacing as variables of a BP file: ADIOS2 reads
    are deferred to the end of the step, so the model completes them before it
    reads the numbers."""
    try:
        import adios2
    except ImportError:
        print("skip: no adios2 Python module")
        return
    import os
    import tempfile
    path = os.path.join(tempfile.mkdtemp(), "grid.bp")
    with adios2.Stream(path, "w") as out:
        for _ in out.steps(1):
            for name, a in (("dims", np.array([3, 3, 3], np.int64)),
                            ("origin", np.array([1.0, 2.0, 3.0])),
                            ("spacing", np.array([0.5, 0.5, 0.5])),
                            ("density", np.arange(27.0))):
                out.write(name, a, list(a.shape), [0], list(a.shape))
    schema = {"grid": {
        "data_sources": [{"name": "source", "filename_mode": "input"}],
        "geometry": {"space": H1, "values": {"kind": "uniform", "dims": "dims",
                                             "origin": "origin", "spacing": "spacing"}},
        "cells": [{"shape": "hexahedron", "structured": {"dims": "dims"}}],
        "fields": [{"name": "density", "space": H1, "values": "density"}]}}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString)
    reader.set_data_source_path("source", path)
    result = Result(reader.read())
    p = partitions(result).child(0)
    np.testing.assert_array_equal(p["cells"].child(0)["structured/dims"], [3, 3, 3])
    np.testing.assert_array_equal(p["geometry/values/origin"], [1.0, 2.0, 3.0])


def test_static_mesh_in_an_adios2_stream():
    """A BP file whose mesh is written in the first step only, read step by step:
    the static geometry and cells come from the first step on every later one."""
    try:
        import adios2
    except ImportError:
        print("skip: no adios2 Python module")
        return
    import os
    import tempfile
    d = two_blocks()
    path = os.path.join(tempfile.mkdtemp(), "static.bp")
    mesh = {"points": d.arrays["points"][0], "hexes/connectivity": d.arrays["hex_rows"][0],
            "wedges/connectivity": d.arrays["wedge_rows"][0]}
    with adios2.Stream(path, "w") as out:
        for step in out.steps(3):
            if step.current_step() == 0:
                for name, a in mesh.items():
                    a = np.ascontiguousarray(a)
                    out.write(name, a, list(a.shape), [0] * a.ndim, list(a.shape))
                for i, (name, shape) in enumerate([("hexes", "hexahedron"), ("wedges", "wedge")]):
                    out.write_attribute(f"fides/blocks/{i}/name", name)
                    out.write_attribute(f"fides/blocks/{i}/shape", shape)
            t = np.full(14, float(step.current_step()))
            out.write("t", t, [14], [0], [14])
    schema = {"run": {
        "data_sources": [{"name": "source", "filename_mode": "input"}],
        "step_information": {"data_source": "source"},
        "geometry": {"space": H1, "values": "points", "static": True},
        "cells": {"blocks": {"attribute": "fides/blocks"},
                  "each": {"connectivity": "{block}/connectivity"}, "static": True},
        "fields": [{"name": "t", "space": H1, "values": "t"}],
    }}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString, stream_steps=True)
    reader.set_data_source_path("source", path)
    for step in range(3):
        check(reader.prepare_next_step() == fides.StepStatus.OK, f"step {step}")
        r = Result(reader.read())
        np.testing.assert_array_equal(r.array("items/0/partitions/0/geometry/values"),
                                      d.arrays["points"][0])
        np.testing.assert_array_equal(r.array("items/0/partitions/0/cells/0/connectivity"),
                                      d.arrays["hex_rows"][0])
        np.testing.assert_array_equal(r.array("items/0/partitions/0/fields/0/values"),
                                      np.full(14, float(step)))


def test_named_bases_from_a_bases_file():
    """The solver ships its bases as a one-step BP file; the run streams three
    steps. The bases are read on the first step and kept, after their file has
    ended."""
    try:
        import adios2
    except ImportError:
        print("skip: no adios2 Python module")
        return
    import os
    import tempfile
    here = tempfile.mkdtemp()
    gl = np.random.default_rng(2).random((27, 3))
    with adios2.Stream(os.path.join(here, "bases.bp"), "w") as out:
        for _ in out.steps(1):
            out.write("bases/gl/hexahedron/2", gl, [27, 3], [0, 0], [27, 3])
            out.write_attribute("bases/0/name", "gl")
            out.write_attribute("bases/0/identity", "solver 1.0, Gauss-Legendre")
            out.write_attribute("bases/0/nodes/hexahedron/2", "bases/gl/hexahedron/2")
    d = two_blocks()
    with adios2.Stream(os.path.join(here, "run.bp"), "w") as out:
        for step in out.steps(3):
            for name, a in (("points", d.arrays["points"][0]),
                            ("hex_rows", d.arrays["hex_rows"][0])):
                out.write(name, a, list(a.shape), [0] * a.ndim, list(a.shape))
            u = np.full(2 * 27, float(step.current_step()))
            out.write("u", u, [54], [0], [54])
    schema = {"run": {
        "data_sources": [{"name": "source", "filename_mode": "input"},
                         {"name": "bases", "filename_mode": "input"}],
        "step_information": {"data_source": "source"},
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"name": "hexes", "shape": "hexahedron", "connectivity": "hex_rows"}],
        "bases": {"attribute": "bases", "data_source": "bases"},
        "fields": [{"name": "u", "values": "u",
                    "space": {"family": "L2", "order": 2, "basis": "nodal", "nodes": "gl"}}],
    }}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString, stream_steps=True)
    reader.set_data_source_path("source", os.path.join(here, "run.bp"))
    reader.set_data_source_path("bases", os.path.join(here, "bases.bp"))
    for step in range(3):
        check(reader.prepare_next_step() == fides.StepStatus.OK, f"step {step}")
        r = Result(reader.read())
        np.testing.assert_array_equal(
            r.array("items/0/partitions/0/fields/0/space/nodes/hexahedron/2"), gl)
        check(partitions(r).child(0)["fields"].child(0)["space/nodes_identity"]
              == "solver 1.0, Gauss-Legendre", "the identity, from the bases file")
        np.testing.assert_array_equal(
            r.array("items/0/partitions/0/fields/0/cell_blocks/0/values"), float(step))


def test_amr_in_an_adios2_file():
    """The hierarchy of amr_data as a BP file streamed step by step: each
    variable one local block a writing rank (written here as two blocks of one
    step), the boxes read whole for the hierarchy."""
    try:
        import adios2
    except ImportError:
        print("skip: no adios2 Python module")
        return
    import os
    import tempfile
    d = amr_data()
    path = os.path.join(tempfile.mkdtemp(), "amr.bp")
    with adios2.Stream(path, "w") as out:
        for _ in out.steps(2):
            for name, blocks in d.arrays.items():
                for a in blocks:
                    a = np.ascontiguousarray(a)
                    if len(blocks) == 1:                      # one block for all
                        out.write(name, a, list(a.shape), [0] * a.ndim, list(a.shape))
                    else:                                     # a local block a rank
                        out.write(name, a, [], [], list(a.shape))
    schema = {"amr": dict({"data_sources": [{"name": "source", "filename_mode": "input"}],
                           "step_information": {"data_source": "source"}}, **AMR)}
    reader = fides.Reader(json.dumps(schema), fides.InputType.JSONString, stream_steps=True)
    reader.set_data_source_path("source", path)
    for step in range(2):
        check(reader.prepare_next_step() == fides.StepStatus.OK, f"step {step}")
        r = Result(reader.read())
        np.testing.assert_array_equal(r.node["items"].child(0)["hierarchy/boxes/level"],
                                      [0, 1, 0])
        p1 = partitions(r).child(1)
        np.testing.assert_array_equal(
            r.array("items/0/partitions/1/fields/0/cell_blocks/0/values"), np.arange(32.0) + 1000)
        np.testing.assert_array_equal(field_named(p1, "phi")["offsets"], [0, 75])


# -- errors ----------------------------------------------------------------------------------


def test_errors():
    d = two_blocks()
    base = {
        "geometry": {"space": H1, "values": "points"},
        "cells": [{"shape": "hexahedron", "connectivity": "hex_rows"}],
        "fields": [],
    }

    def with_(**changes):
        body = json.loads(json.dumps(base))
        body.update(changes)
        return lambda: read(body, d)

    raises(with_(cells={"attribute": "fides/nothing"}), "no attribute 'fides/nothing'")
    raises(with_(fields=[{"name": "x", "space": H1, "values": "missing"}]),
           "variable 'missing' is not in data source 'source'")
    raises(with_(cells=[{"shape": "wedge", "connectivity": "hex_rows"}]), "6-tuples")
    raises(with_(fields=[{"name": "x", "space": {"family": "H2"}, "values": "points"}]),
           "is 'H2'")
    raises(with_(fields=[{"name": "x", "space": L2_0, "values": ["a", "b"]}]),
           "has 2 entries; the cells have 1")
    raises(with_(fields=[{"name": "x", "values": "points"}]), "needs a 'space'")
    d.variable("short", np.array([1.0, 2.0]))
    raises(with_(fields=[{"name": "x", "space": H1, "values": "short"}]),
           "has 2 tuples, expected 14")
    raises(lambda: read({"geometry": base["geometry"], "cells": base["cells"]}, d),
           "needs 'fields' too")


def main():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for test in tests:
        test()
        print(f"{test.__name__} passed")
    print("all tack layout tests passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
