//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// IR contract test: reads the standard fixtures through
// DataSetReader::ReadDataSet and asserts the node layout documented in
// docs/dev/ir.md and docs/dev/tack-layout.md. Backend-free; this is what
// external consumers (VTK's IO/Fides module) code against.
//
// Usage: test-ir-read <fides/tests source dir>

#include <fides/DataSetReader.h>
#include <fides/IRDecode.h>
#include <fides/Keys.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

using fides_test::Check;

namespace
{

const conduit::Node& Partition(const fides::OutputBuilder& ir, int item, int part)
{
  return ir.GetOutputNode()["items"][item]["partitions"][part];
}

int NumPartitions(const fides::OutputBuilder& ir, int item = 0)
{
  const conduit::Node& it = ir.GetOutputNode()["items"][item];
  return it.has_child("partitions") ? static_cast<int>(it["partitions"].number_of_children()) : 0;
}

// A data-set partition in the tack layout's IR (docs/dev/tack-layout.md):
// geometry (H1 of order 1) with values, a list of cell entries, and fields
// with a name and a space; point and whole-data-set fields hold values,
// cell fields one cell block with values per cell entry.
bool CheckRegularPartition(const fides::OutputBuilder& ir,
                           const conduit::Node& part,
                           const std::string& label)
{
  bool ok = true;
  ok &= Check(part.has_child("geometry"), label + ": has geometry");
  ok &= Check(part.has_child("cells"), label + ": has cells");
  ok &= Check(!part.has_child("cell_grid"), label + ": no cell_grid");
  ok &= Check(!part.has_child("coordinate_system") && !part.has_child("cell_set"),
              label + ": no coordinate_system or cell_set");
  if (!ok)
  {
    return ok;
  }
  ok &= Check(part.has_path("geometry/space/family") &&
                part["geometry/space/family"].as_string() == "H1",
              label + ": geometry/space/family is H1");
  ok &= Check(part["geometry"].has_child("values"), label + ": geometry/values");
  ok &= Check(part["cells"].dtype().is_list(), label + ": cells is a list");
  const conduit::index_t entries = part["cells"].number_of_children();
  if (part.has_child("fields"))
  {
    for (int k = 0; k < part["fields"].number_of_children(); ++k)
    {
      const conduit::Node& f = part["fields"][k];
      ok &= Check(f.has_child("name") && f.has_path("space/family"),
                  label + ": field has name + space/family");
      if (!f.has_child("name") || !f.has_path("space/family"))
      {
        continue;
      }
      ok &= Check(!f.has_child("association"), label + ": field has no association");
      const std::string name = f["name"].as_string();
      const std::string family = f["space/family"].as_string();
      if (family == "H1" || family == "whole_dataset")
      {
        ok &= Check(fides::BufferFromNode(ir, f, "values").IsValid(),
                    label + ": field '" + name + "' values bound");
      }
      else if (family == "L2")
      {
        ok &= Check(f.has_child("cell_blocks") && f["cell_blocks"].number_of_children() == entries,
                    label + ": field '" + name + "' has a cell block per cell entry");
        for (conduit::index_t b = 0;
             f.has_child("cell_blocks") && b < entries && b < f["cell_blocks"].number_of_children();
             ++b)
        {
          ok &= Check(fides::BufferFromNode(ir, f["cell_blocks"][b], "values").IsValid(),
                      label + ": field '" + name + "' cell block values bound");
        }
      }
      else
      {
        ok &= Check(false, label + ": unknown space family " + family);
      }
    }
  }
  return ok;
}

// The one cell entry of a partition with structured cells: its dims.
bool StructuredDims(const conduit::Node& part, const std::string& label, int64_t dims[3])
{
  bool ok = Check(part["cells"].number_of_children() == 1, label + ": one cell entry");
  ok = ok && Check(part["cells"][0].has_path("structured/dims"), label + ": structured cells");
  if (ok)
  {
    fides::ReadInt64Triple(part["cells"][0]["structured/dims"], dims);
  }
  return ok;
}

// structured.json: explicit point array + structured cells, 2 blocks.
bool TestArrayCoordsStructured(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/structured.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  ok &= Check(ir->GetOutputNode()["items"].number_of_children() == 1, "structured: one item");
  ok &= Check(!ir->GetOutputNode()["items"][0].has_child("name"), "structured: unnamed item");
  ok &= Check(NumPartitions(*ir) == 2, "structured: two partitions");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p0 = Partition(*ir, 0, 0);
  ok &= CheckRegularPartition(*ir, p0, "structured p0");
  if (!ok)
  {
    return ok;
  }
  ok &= Check(!fides::IsArrayDescriptor(p0["geometry"], "values"), "structured: array coords");
  fides::Buffer pts = fides::BufferFromNode(*ir, p0["geometry"], "values");
  ok &= Check(pts.IsValid() && pts.NumComponents == 3, "structured: Nx3 point buffer");
  int64_t dims[3] = { 0, 0, 0 };
  ok &= StructuredDims(p0, "structured", dims);
  ok &= Check(p0["cells"][0]["shape"].as_string() == "hexahedron", "structured: hexahedra");
  ok &= Check(dims[0] == 6 && dims[1] == 6 && dims[2] == 9, "structured: dims 6 6 9");
  ok &= Check(pts.NumValues == static_cast<size_t>(dims[0] * dims[1] * dims[2]),
              "structured: one point per grid node");
  ok &= Check(p0["fields"].number_of_children() == 1 &&
                p0["fields"][0]["name"].as_string() == "density" &&
                p0["fields"][0]["space/family"].as_string() == "H1" &&
                p0["fields"][0]["space/order"].to_int32() == 1,
              "structured: density point field");
  fides::Buffer density = fides::BufferFromNode(*ir, p0["fields"][0], "values");
  ok &= Check(density.NumValues == pts.NumValues && density.NumComponents == 1,
              "structured: density per point");
  return ok;
}

// rectilinear.json: cartesian-product axes + structured cells.
bool TestRectilinear(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/rectilinear.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  ok &= Check(NumPartitions(*ir) >= 1, "rectilinear: at least one partition");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p0 = Partition(*ir, 0, 0);
  ok &= CheckRegularPartition(*ir, p0, "rectilinear p0");
  if (!ok)
  {
    return ok;
  }
  ok &= Check(fides::IsArrayDescriptor(p0["geometry"], "values") &&
                p0["geometry/values/kind"].as_string() == "cartesian",
              "rectilinear: a cartesian descriptor");
  const conduit::Node& values = p0["geometry/values"];
  ok &= Check(values.has_child("axes") && values["axes"].number_of_children() == 3,
              "rectilinear: three axes");
  if (!ok)
  {
    return ok;
  }
  fides::Buffer x = fides::BufferFromNode(*ir, values["axes"][0], "values");
  fides::Buffer y = fides::BufferFromNode(*ir, values["axes"][1], "values");
  fides::Buffer z = fides::BufferFromNode(*ir, values["axes"][2], "values");
  ok &= Check(x.IsValid() && y.IsValid() && z.IsValid(), "rectilinear: three axis buffers");
  ok &= Check(values["num_components"].to_int64() == 3 &&
                values["num_tuples"].to_int64() ==
                  static_cast<int64_t>(x.NumValues * y.NumValues * z.NumValues),
              "rectilinear: one point per grid node");
  int64_t dims[3] = { 0, 0, 0 };
  ok &= StructuredDims(p0, "rectilinear", dims);
  ok &= Check(x.NumValues == static_cast<size_t>(dims[0]) &&
                y.NumValues == static_cast<size_t>(dims[1]) &&
                z.NumValues == static_cast<size_t>(dims[2]),
              "rectilinear: axis lengths match dims");
  return ok;
}

// cartesian.json: uniform coordinates + structured cells.
bool TestUniform(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/cartesian.json");
  auto ir = reader.ReadDataSet(fides::metadata::MetaData());
  const int n = NumPartitions(*ir);
  ok &= Check(n >= 1, "uniform: at least one partition");
  if (!ok)
  {
    return ok;
  }
  bool sawNonZeroStart = false;
  for (int i = 0; i < n; ++i)
  {
    const conduit::Node& p = Partition(*ir, 0, i);
    const std::string label = "uniform p" + std::to_string(i);
    ok &= CheckRegularPartition(*ir, p, label);
    if (!ok)
    {
      return ok;
    }
    ok &= Check(fides::IsArrayDescriptor(p["geometry"], "values") &&
                  p["geometry/values/kind"].as_string() == "uniform",
                label + ": a uniform descriptor");
    const conduit::Node& cs = p["geometry/values"];
    ok &= Check(cs.has_child("dims") && cs.has_child("origin") && cs.has_child("spacing"),
                label + ": dims/origin/spacing present");
    if (!ok)
    {
      return ok;
    }
    ok &= Check(cs["dims"].dtype().number_of_elements() == 3 &&
                  cs["origin"].dtype().number_of_elements() == 3 &&
                  cs["spacing"].dtype().number_of_elements() == 3,
                label + ": triples");
    ok &= Check(cs["dtype"].as_string() == "float64" && cs["num_components"].to_int64() == 3,
                label + ": float64 points of 3 components");
    const double* spacing = cs["spacing"].as_float64_ptr();
    ok &= Check(std::fabs(spacing[0] - 0.1) < 1e-12, label + ": spacing from schema");
    int64_t dims[3] = { 0, 0, 0 };
    ok &= StructuredDims(p, label, dims);
    int64_t descriptorDims[3];
    fides::ReadInt64Triple(cs["dims"], descriptorDims);
    ok &= Check(std::equal(dims, dims + 3, descriptorDims), label + ": dims of the cells");
    ok &= Check(cs["num_tuples"].to_int64() == dims[0] * dims[1] * dims[2],
                label + ": one point per grid node");
    const conduit::Node& st = p["cells"][0]["structured/start"];
    ok &= Check(st.dtype().is_int64() && st.dtype().number_of_elements() == 3,
                label + ": start is int64[3]");
    const conduit::int64* s = st.as_int64_ptr();
    sawNonZeroStart |= (s[0] != 0 || s[1] != 0 || s[2] != 0);
    // The origin is the partition's: the schema's global origin is (0,0,0)
    // for every block, moved by the block's start.
    const double* origin = cs["origin"].as_float64_ptr();
    for (int a = 0; a < 3; ++a)
    {
      ok &= Check(std::fabs(origin[a] - static_cast<double>(s[a]) * spacing[a]) < 1e-12,
                  label + ": origin is the global origin moved by start");
    }
  }
  if (n > 1)
  {
    ok &= Check(sawNonZeroStart,
                "uniform: multi-block file carries a non-zero cells/0/structured/start");
  }
  return ok;
}

// vtk-uns-grid-2.json + tris-blocks.bp: single_type triangles, input paths.
bool TestSingleType(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/vtk-uns-grid-2.json");
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = src + "/data/tris-blocks.bp";
  auto meta = reader.ReadMetaData(paths);
  const auto& nBlocks = meta.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  ok &= Check(NumPartitions(*ir) == static_cast<int>(nBlocks.NumberOfItems),
              "single_type: one partition per block");
  if (NumPartitions(*ir) < 1)
  {
    return false;
  }
  const conduit::Node& p0 = Partition(*ir, 0, 0);
  ok &= CheckRegularPartition(*ir, p0, "single_type p0");
  if (!ok)
  {
    return ok;
  }
  ok &= Check(p0["cells"].number_of_children() == 1, "single_type: one cell entry");
  const conduit::Node& entry = p0["cells"][0];
  ok &= Check(!entry.has_child("structured") && !entry.has_child("offsets"),
              "single_type: cells of one shape");
  ok &= Check(entry["shape"].as_string() == "triangle", "single_type: shape");
  fides::Buffer conn = fides::BufferFromNode(*ir, entry, "connectivity");
  ok &= Check(conn.IsValid() && conn.NumComponents == 3,
              "single_type: connectivity is rows of 3 corners");
  std::vector<std::string> names;
  for (int k = 0; k < p0["fields"].number_of_children(); ++k)
  {
    names.push_back(p0["fields"][k]["name"].as_string());
  }
  ok &= Check(std::find(names.begin(), names.end(), "dpot") != names.end() &&
                std::find(names.begin(), names.end(), "dpot2") != names.end(),
              "single_type: dpot and dpot2 present");
  return ok;
}

// test-cellgrid.json + dgHexahedra.bp: a cell_grid partition.
bool TestCellGrid(const std::string& src)
{
  bool ok = true;
  fides::io::DataSetReader reader(src + "/test-cellgrid.json");
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = src + "/data/dgHexahedra.bp";
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  ok &= Check(NumPartitions(*ir) == 1, "cellgrid: one partition");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p0 = Partition(*ir, 0, 0);
  ok &= Check(p0.has_child("cell_grid") && !p0.has_child("coordinate_system") &&
                !p0.has_child("cell_set") && !p0.has_child("geometry") && !p0.has_child("cells"),
              "cellgrid: cell_grid replaces geometry/cells");
  const conduit::Node& cg = p0["cell_grid"];
  ok &= Check(cg["cell_types"].number_of_children() == 1 &&
                cg["cell_types"][0]["cell_type_name"].as_string() == "vtkDGHex" &&
                cg["cell_types"][0]["shape_name"].as_string() == "hexahedron",
              "cellgrid: single vtkDGHex cell type");
  ok &= Check(cg["attributes"].number_of_children() == 8, "cellgrid: 8 attributes");
  const conduit::Node* shape = nullptr;
  const conduit::Node* scalar0 = nullptr;
  for (int j = 0; j < cg["attributes"].number_of_children(); ++j)
  {
    const conduit::Node& a = cg["attributes"][j];
    ok &= Check(a.has_child("name") && a.has_child("space") && a.has_child("components") &&
                  a.has_child("is_shape") && a.has_child("per_cell_type"),
                "cellgrid: attribute has the required children");
    if (a["name"].as_string() == "shape")
    {
      shape = &a;
    }
    if (a["name"].as_string() == "scalar0")
    {
      scalar0 = &a;
    }
  }
  ok &= Check(shape != nullptr && scalar0 != nullptr, "cellgrid: shape and scalar0 present");
  if (!shape || !scalar0)
  {
    return false;
  }
  ok &= Check((*shape)["is_shape"].to_uint8() == 1, "cellgrid: shape is_shape");
  ok &= Check((*scalar0)["is_shape"].to_uint8() == 0, "cellgrid: scalar0 not shape");
  const conduit::Node& pct = (*shape)["per_cell_type"][0];
  ok &= Check(pct["cell_type_name"].as_string() == "vtkDGHex", "cellgrid: shape per-type name");
  ok &= Check(pct.has_child("function_space") && pct.has_child("basis") && pct.has_child("order") &&
                pct.has_child("dof_sharing") && pct.has_child("offset") && pct.has_child("blanked"),
              "cellgrid: per-type metadata children");
  ok &= Check(pct.has_child("roles") && pct["roles"].has_child("values") &&
                pct["roles"].has_child("connectivity"),
              "cellgrid: shape has values + connectivity roles");
  const conduit::Node& conn = pct["roles/connectivity"];
  ok &= Check(conn.has_child("group") && conn.has_child("array_name"),
              "cellgrid: role carries group + array_name");
  fides::Buffer connBuf = fides::BufferFromNode(*ir, conn, "data");
  ok &= Check(connBuf.IsValid() && connBuf.NumValues * connBuf.NumComponents == 16,
              "cellgrid: 2 hexes x 8 corner ids");
  fides::Buffer s0 =
    fides::BufferFromNode(*ir, (*scalar0)["per_cell_type"][0]["roles/values"], "data");
  ok &= Check(s0.IsValid() && s0.NumValues * s0.NumComponents == 16,
              "cellgrid: scalar0 has 8 DOFs x 2 cells");
  return ok;
}

// pdc-collection.bp: datasets[] schema embedded in the file -> named items.
bool TestCollection(const std::string& src)
{
  bool ok = true;
  const std::string file = src + "/data/pdc-collection.bp";
  fides::io::DataSetReader reader(file, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", file } };
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());
  const conduit::Node& items = ir->GetOutputNode()["items"];
  ok &= Check(items.number_of_children() == 2, "collection: two items");
  std::vector<std::string> names;
  for (int i = 0; i < items.number_of_children(); ++i)
  {
    ok &= Check(items[i].has_child("name"), "collection: item is named");
    if (items[i].has_child("name"))
    {
      names.push_back(items[i]["name"].as_string());
    }
    if (items[i].has_child("partitions"))
    {
      for (int j = 0; j < items[i]["partitions"].number_of_children(); ++j)
      {
        ok &= CheckRegularPartition(
          *ir, items[i]["partitions"][j], "collection item " + std::to_string(i));
      }
    }
  }
  ok &= Check(std::find(names.begin(), names.end(), "fluid") != names.end() &&
                std::find(names.begin(), names.end(), "vapor") != names.end(),
              "collection: fluid + vapor");

  // The schema assembly is exposed before/independent of the read, and is
  // mirrored into the IR when present.
  const conduit::Node& schemaAssembly = reader.GetSchemaAssembly();
  const bool irHasAssembly = ir->GetOutputNode().has_child("assembly");
  ok &= Check((schemaAssembly.number_of_children() > 0) == irHasAssembly,
              "collection: schema assembly and IR assembly agree");
  if (irHasAssembly)
  {
    ok &=
      Check(ir->GetOutputNode()["assembly"].has_child("name"), "collection: assembly root name");
  }

  // DATASET_SELECTION narrows the items.
  fides::metadata::MetaData sel;
  fides::metadata::Vector<fides::metadata::String> wanted;
  wanted.Data.push_back(fides::metadata::String("vapor"));
  sel.Set(fides::keys::DATASET_SELECTION(), wanted);
  auto irSel = reader.ReadDataSet(paths, sel);
  const conduit::Node& itemsSel = irSel->GetOutputNode()["items"];
  ok &= Check(itemsSel.number_of_children() == 1 && itemsSel[0]["name"].as_string() == "vapor",
              "collection: DATASET_SELECTION keeps only vapor");
  return ok;
}

} // anonymous namespace

// A BP file whose data model lists its fields through attributes (wildcard
// fields). ReadDataSet without a preceding ReadMetaData used to
// dereference the unexpanded placeholder; it must read the same fields as
// the usual ReadMetaData + ReadDataSet sequence.
bool TestWildcardFieldsWithoutMetaData(const std::string& src)
{
  bool ok = true;
  const std::string file = src + "/data/tris-blocks-attr.bp";
  const std::unordered_map<std::string, std::string> paths{ { "source", file } };

  fides::io::DataSetReader reference(file, fides::io::DataSetReader::DataModelInput::BPFile);
  reference.ReadMetaData(paths);
  auto expected = reference.ReadDataSet(paths, fides::metadata::MetaData());

  fides::io::DataSetReader reader(file, fides::io::DataSetReader::DataModelInput::BPFile);
  auto ir = reader.ReadDataSet(paths, fides::metadata::MetaData());

  ok &= Check(NumPartitions(*ir) == NumPartitions(*expected) && NumPartitions(*ir) > 0,
              "wildcard: same partitions without ReadMetaData");
  if (!ok)
  {
    return ok;
  }
  const conduit::Node& p = Partition(*ir, 0, 0);
  const conduit::Node& e = Partition(*expected, 0, 0);
  ok &= CheckRegularPartition(*ir, p, "wildcard p0");
  ok &= Check(e.has_child("fields") && e["fields"].number_of_children() > 0,
              "wildcard: the fixture has fields");
  ok &= Check(p.has_child("fields") &&
                p["fields"].number_of_children() == e["fields"].number_of_children(),
              "wildcard: fields expanded without ReadMetaData");
  return ok;
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  int rc = 0;
  if (argc < 2)
  {
    std::cerr << "Usage: " << argv[0] << " <fides/tests source dir>" << std::endl;
    rc = 1;
  }
  else
  {
    const std::string src = argv[1];
    bool ok = true;
    try
    {
      ok &= TestArrayCoordsStructured(src);
      ok &= TestRectilinear(src);
      ok &= TestUniform(src);
      ok &= TestSingleType(src);
      ok &= TestCellGrid(src);
      ok &= TestCollection(src);
      ok &= TestWildcardFieldsWithoutMetaData(src);
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL: exception: " << e.what() << std::endl;
      ok = false;
    }
    if (ok)
    {
      std::cout << "test-ir-read passed" << std::endl;
    }
    else
    {
      std::cerr << "test-ir-read FAILED" << std::endl;
      rc = 1;
    }
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
