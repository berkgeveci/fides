//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Multi-dataset write of polydata partitions through the IR: two named
// items, each one triangle in polydata's cells (one "polygon" cell entry
// with offsets and connectivity), are written with fides::io::DataSetWriter,
// read back and compared.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using fides_test::Check;
using fides_test::RemoveBP;

namespace
{

// One triangle whose points start at x = base and whose density is
// base + point index.
void AddTriangleItem(fides::OutputBuilder& b, const std::string& name, double base)
{
  conduit::Node& item = b.AddItem();
  item["name"] = name;
  conduit::Node& part = b.AddPartition(item);

  std::vector<double> coords = { base + 0.0, 0.0, 0.0, base + 1.0, 0.0, 0.0, base + 0.0, 1.0, 0.0 };
  irtest::SetExplicitPoints(b, part, std::move(coords));

  irtest::SetPolyDataCells(
    b, part, { { static_cast<int>(fides::CellShape::Triangle), { 0, 1, 2 } } });

  std::vector<double> density = { base + 0.0, base + 1.0, base + 2.0 };
  irtest::AddField(b, part, "density", fides::FieldAssociation::Points, std::move(density));
}

template <typename T>
bool BufferEquals(const fides::Buffer& buf,
                  const std::vector<T>& expected,
                  const std::string& label)
{
  bool ok = Check(buf.IsValid(), label + ": buffer valid");
  ok &= Check(buf.NumValues * static_cast<size_t>(buf.NumComponents) == expected.size(),
              label + ": element count");
  ok &= Check(buf.Type == fides::GetDataType<T>(), label + ": data type");
  if (!ok)
  {
    return false;
  }
  for (size_t i = 0; i < expected.size(); ++i)
  {
    if (std::abs(static_cast<double>(buf.GetPointer<T>()[i]) - static_cast<double>(expected[i])) >
        1e-9)
    {
      return Check(false, label + ": value mismatch at " + std::to_string(i));
    }
  }
  return true;
}

bool Run()
{
  bool ok = true;
  const std::string fileName = "pdc-polydata-write.bp";
  RemoveBP(fileName);

  // 2-item collection: shape_a starts at x=0, density 0..2; shape_b starts
  // at x=100, density 100..102.
  fides::OutputBuilder b;
  AddTriangleItem(b, "shape_a", 0.0);
  AddTriangleItem(b, "shape_b", 100.0);

  {
    fides::io::DataSetWriter writer(fileName, "BPFile");
    writer.BeginStep();
    writer.Write(b);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);
  auto names = reader.GetDataSetNames();
  ok &= Check(names.size() == 2 && names[0] == "shape_a" && names[1] == "shape_b",
              "dataset names [shape_a, shape_b]");

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto back = reader.ReadDataSet(paths, selections);
  const conduit::Node& root = back->GetOutputNode();
  ok &=
    Check(root.has_child("items") && root["items"].number_of_children() == 2, "expected 2 items");
  if (!root.has_child("items") || root["items"].number_of_children() != 2)
  {
    RemoveBP(fileName);
    return false;
  }

  const char* expectedNames[2] = { "shape_a", "shape_b" };
  const double expectedBase[2] = { 0.0, 100.0 };
  for (int i = 0; i < 2; ++i)
  {
    const conduit::Node& item = root["items"][i];
    const std::string label = std::string("item ") + expectedNames[i];
    ok &= Check(item["name"].as_string() == expectedNames[i], label + ": name");
    ok &= Check(item.has_child("partitions") && item["partitions"].number_of_children() == 1,
                label + ": one partition");
    if (!item.has_child("partitions") || item["partitions"].number_of_children() != 1)
    {
      continue;
    }
    const conduit::Node& p = item["partitions"][0];
    const double base = expectedBase[i];

    ok &= Check(irtest::GeometryKind(p) == "array", label + ": array coords");
    ok &= BufferEquals(
      fides::BufferFromNode(*back, p["geometry"], "values"),
      std::vector<double>{ base + 0.0, 0.0, 0.0, base + 1.0, 0.0, 0.0, base + 0.0, 1.0, 0.0 },
      label + ": points");

    // Polydata cells: an entry of each kind with cells, here the polygons
    // only.
    const bool polysOnly = irtest::CellsKind(p) == "polygon";
    ok &= Check(polysOnly, label + ": only the polygon entry comes back");
    if (polysOnly)
    {
      const conduit::Node& polys = p["cells"][0];
      ok &= BufferEquals(fides::BufferFromNode(*back, polys, "offsets"),
                         std::vector<int64_t>{ 0, 3 },
                         label + ": polys offsets");
      ok &= BufferEquals(fides::BufferFromNode(*back, polys, "connectivity"),
                         std::vector<int64_t>{ 0, 1, 2 },
                         label + ": polys connectivity");
    }

    ok &= Check(p.has_child("fields") && p["fields"].number_of_children() == 1 &&
                  p["fields"][0]["name"].as_string() == "density" &&
                  irtest::AssociationOf(p["fields"][0]) == "points",
                label + ": one point field 'density'");
    if (p.has_child("fields") && p["fields"].number_of_children() == 1)
    {
      ok &= BufferEquals(fides::BufferFromNode(*back, p["fields"][0], "values"),
                         std::vector<double>{ base + 0.0, base + 1.0, base + 2.0 },
                         label + ": density");
    }
  }

  RemoveBP(fileName);
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  int rc = 0;
  try
  {
    rc = Run() ? 0 : 1;
  }
  catch (const std::exception& e)
  {
    std::cerr << "Exception: " << e.what() << std::endl;
    rc = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return rc;
}
