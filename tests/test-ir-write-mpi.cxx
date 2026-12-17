//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Parallel writer-engine tests driven from hand-built IRs in the tack layout
// (docs/dev/tack-layout.md). Run under
// mpiexec with 3 ranks (any number from 2 works). A rank that has no
// partition must still take part in the collective write without
// corrupting the block layout: rank 0 alone
// writes a uniform block (TestEmptyRankUniform) and a triangle block
// (TestEmptyRankUnstructured); then every rank writes its own block
// (TestAllRanksWithData). Rank 0 reads everything back on MPI_COMM_SELF.

#include <fides/DataSetReader.h>
#include <fides/DataSetWriter.h>
#include <fides/FidesTypes.h>
#include <fides/MetaData.h>
#include <fides/OutputBuilder.h>
#include <fides/fides_mpi.h>

#include "IRTestUtils.h"
#include "TestUtilities.h"

#include <conduit.hpp>

#include <cstdint>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>

using fides_test::Check;
using fides_test::RemoveBP;
using fides_test::WrapVec;

namespace
{

int Rank()
{
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}

int Size()
{
  int size = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

const conduit::Node& Part(const fides::OutputBuilder& ir, int j)
{
  return ir.GetOutputNode()["items"][0]["partitions"][j];
}

int NumPartitions(const fides::OutputBuilder& ir)
{
  const conduit::Node& root = ir.GetOutputNode();
  if (!root.has_child("items") || root["items"].number_of_children() < 1)
  {
    return 0;
  }
  const conduit::Node& it = root["items"][0];
  return it.has_child("partitions") ? static_cast<int>(it["partitions"].number_of_children()) : 0;
}

const conduit::Node* FindField(const conduit::Node& part, const std::string& name)
{
  if (!part.has_child("fields"))
  {
    return nullptr;
  }
  for (conduit::index_t k = 0; k < part["fields"].number_of_children(); ++k)
  {
    if (part["fields"][k]["name"].as_string() == name)
    {
      return &part["fields"][k];
    }
  }
  return nullptr;
}

std::vector<double> Ramp(size_t n, double base, double step)
{
  std::vector<double> v(n);
  for (size_t i = 0; i < n; ++i)
  {
    v[i] = base + step * static_cast<double>(i);
  }
  return v;
}

void AddField(fides::OutputBuilder& b,
              conduit::Node& part,
              const std::string& name,
              fides::FieldAssociation assoc,
              std::vector<double> values)
{
  // Point data H1, cell data L2 (add the cells first), whole_dataset.
  irtest::AddField(b, part, name, assoc, std::move(values));
}

/// A partition's one cell entry (an empty node when it has not one).
const conduit::Node& CellEntry(const conduit::Node& part)
{
  static const conduit::Node none;
  return part.has_child("cells") && part["cells"].number_of_children() == 1 ? part["cells"].child(0)
                                                                            : none;
}

/// A partition's cell entry of \c shape, or nullptr.
const conduit::Node* EntryOfShape(const conduit::Node& part, const std::string& shape)
{
  if (!part.has_child("cells"))
  {
    return nullptr;
  }
  for (conduit::index_t b = 0; b < part["cells"].number_of_children(); ++b)
  {
    if (irtest::EntryShape(part["cells"].child(b)) == shape)
    {
      return &part["cells"].child(b);
    }
  }
  return nullptr;
}

bool FieldEquals(const fides::OutputBuilder& ir,
                 const conduit::Node& part,
                 const std::string& name,
                 const std::vector<double>& expected,
                 const std::string& label)
{
  const conduit::Node* f = FindField(part, name);
  bool ok = Check(f != nullptr, label + ": missing field " + name);
  if (!f)
  {
    return false;
  }
  // Its own values, or its one cell entry's.
  fides::Buffer buf;
  if (!f->has_child("cell_blocks"))
  {
    buf = fides::BufferFromNode(ir, *f, "values");
  }
  else if ((*f)["cell_blocks"].number_of_children() == 1)
  {
    buf = fides::BufferFromNode(ir, (*f)["cell_blocks"].child(0), "values");
  }
  ok &= Check(buf.IsValid() && buf.Type == fides::DataType::Float64 &&
                buf.NumValues * buf.NumComponents == expected.size(),
              label + ": " + name + " size/type");
  if (!ok)
  {
    return false;
  }
  const double* p = buf.GetPointer<double>();
  for (size_t i = 0; i < expected.size(); ++i)
  {
    if (p[i] != expected[i])
    {
      return Check(false, label + ": " + name + " mismatch at " + std::to_string(i));
    }
  }
  return true;
}

/// 4x3x2 uniform block at origin (1,2,3) shifted by xShift, with a point
/// field "temperature" (base + 1.5 i) and a cell field "pressure" (base + 2.5 i).
void AddUniformBlock(fides::OutputBuilder& b, conduit::Node& item, double xShift, double base)
{
  conduit::Node& part = b.AddPartition(item);
  irtest::SetUniform(b, part, { 4, 3, 2 }, { 1.0 + xShift, 2.0, 3.0 }, { 0.5, 0.75, 1.0 });
  AddField(b, part, "temperature", fides::FieldAssociation::Points, Ramp(24, base, 1.5));
  AddField(b, part, "pressure", fides::FieldAssociation::Cells, Ramp(6, base, 2.5));
}

/// Two triangles on four points with a point field "velocity". Returns the
/// partition.
conduit::Node& AddTriangleBlock(fides::OutputBuilder& b, conduit::Node& item, double base)
{
  conduit::Node& part = b.AddPartition(item);
  std::vector<float> coords = { 0.f, 0.f, 0.f, 1.f, 0.f, 0.f, 1.f, 1.f, 0.f, 0.f, 1.f, 0.f };
  std::vector<int64_t> conn = { 0, 1, 2, 0, 2, 3 };
  irtest::SetExplicitPoints(b, part, std::move(coords));
  irtest::SetSingleTypeCells(b, part, "triangle", std::move(conn));
  AddField(b, part, "velocity", fides::FieldAssociation::Points, Ramp(4, base, 10.0));
  return part;
}

void PrepareFile(const std::string& fname)
{
  if (Rank() == 0)
  {
    RemoveBP(fname);
  }
  MPI_Barrier(MPI_COMM_WORLD);
}

/// Every rank calls Write with its own (possibly empty) IR.
void CollectiveWrite(const std::string& fname, const fides::OutputBuilder& ir)
{
  fides::io::DataSetWriter writer(fname, MPI_COMM_WORLD);
  writer.BeginStep();
  writer.Write(ir);
  writer.EndStep();
  writer.Close();
  MPI_Barrier(MPI_COMM_WORLD);
}

std::shared_ptr<fides::OutputBuilder> ReadOnRankZero(const std::string& fname)
{
  fides::io::DataSetReader reader(
    fname, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
  std::unordered_map<std::string, std::string> paths{ { "source", fname } };
  reader.ReadMetaData(paths);
  return reader.ReadDataSet(paths, fides::metadata::MetaData());
}

/// Agree on the outcome across ranks so every rank returns the same value.
bool Agree(bool local)
{
  int ok = local ? 1 : 0;
  MPI_Bcast(&ok, 1, MPI_INT, 0, MPI_COMM_WORLD);
  return ok != 0;
}

bool TestEmptyRankUniform()
{
  const std::string fname = "ir-write-mpi-empty-rank-uniform.bp";
  PrepareFile(fname);
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  if (Rank() == 0)
  {
    AddUniformBlock(b, item, 0.0, 0.0);
  }
  CollectiveWrite(fname, b);

  bool ok = true;
  if (Rank() == 0)
  {
    auto ir = ReadOnRankZero(fname);
    ok &=
      Check(NumPartitions(*ir) == 1,
            "empty-rank-uniform: expected 1 partition, got " + std::to_string(NumPartitions(*ir)));
    if (NumPartitions(*ir) == 1)
    {
      const conduit::Node& p = Part(*ir, 0);
      ok &= Check(irtest::GeometryKind(p) == "uniform", "empty-rank-uniform: uniform");
      if (ok)
      {
        const conduit::int64* d = p["geometry/values/dims"].as_int64_ptr();
        ok &= Check(d[0] == 4 && d[1] == 3 && d[2] == 2, "empty-rank-uniform: dims");
      }
      ok &= FieldEquals(*ir, p, "temperature", Ramp(24, 0.0, 1.5), "empty-rank-uniform");
      ok &= FieldEquals(*ir, p, "pressure", Ramp(6, 0.0, 2.5), "empty-rank-uniform");
    }
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestEmptyRankUniform passed" << std::endl;
  }
  return ok;
}

bool TestEmptyRankUnstructured()
{
  const std::string fname = "ir-write-mpi-empty-rank-unstructured.bp";
  PrepareFile(fname);
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  if (Rank() == 0)
  {
    AddTriangleBlock(b, item, 0.0);
  }
  CollectiveWrite(fname, b);

  bool ok = true;
  if (Rank() == 0)
  {
    auto ir = ReadOnRankZero(fname);
    ok &= Check(NumPartitions(*ir) == 1,
                "empty-rank-uns: expected 1 partition, got " + std::to_string(NumPartitions(*ir)));
    if (NumPartitions(*ir) == 1)
    {
      const conduit::Node& p = Part(*ir, 0);
      fides::Buffer pts = fides::BufferFromNode(*ir, p["geometry"], "values");
      ok &= Check(pts.IsValid() && pts.NumValues == 4, "empty-rank-uns: 4 points");
      ok &= Check(irtest::CellsKind(p) == "triangle", "empty-rank-uns: triangle single_type");
      fides::Buffer conn = fides::BufferFromNode(*ir, CellEntry(p), "connectivity");
      ok &= Check(conn.IsValid() && conn.NumValues * conn.NumComponents == 6,
                  "empty-rank-uns: 2 triangles");
      ok &= FieldEquals(*ir, p, "velocity", Ramp(4, 0.0, 10.0), "empty-rank-uns");
    }
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestEmptyRankUnstructured passed" << std::endl;
  }
  return ok;
}

bool TestAllRanksWithData()
{
  const std::string fname = "ir-write-mpi-all-ranks.bp";
  PrepareFile(fname);
  fides::OutputBuilder b;
  AddUniformBlock(b, b.AddItem(), 10.0 * Rank(), 100.0 * Rank());
  CollectiveWrite(fname, b);

  bool ok = true;
  if (Rank() == 0)
  {
    auto ir = ReadOnRankZero(fname);
    const int size = Size();
    ok &= Check(NumPartitions(*ir) == size,
                "all-ranks: expected " + std::to_string(size) + " partitions, got " +
                  std::to_string(NumPartitions(*ir)));
    if (NumPartitions(*ir) == size)
    {
      // Blocks are laid out in rank order; each carries its rank's values.
      for (int r = 0; r < size; ++r)
      {
        const conduit::Node& p = Part(*ir, r);
        const std::string label = "all-ranks block " + std::to_string(r);
        // The partition's origin (start is 0).
        ok &= Check(irtest::GeometryKind(p) == "uniform", label + ": uniform");
        if (!ok)
        {
          break;
        }
        const double* o = p["geometry/values/origin"].as_float64_ptr();
        ok &= Check(o[0] == 1.0 + 10.0 * r, label + ": origin");
        ok &= FieldEquals(*ir, p, "temperature", Ramp(24, 100.0 * r, 1.5), label);
        ok &= FieldEquals(*ir, p, "pressure", Ramp(6, 100.0 * r, 2.5), label);
      }
    }
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestAllRanksWithData passed" << std::endl;
  }
  return ok;
}

/// True when \c local holds on every rank.
bool OnEveryRank(bool local)
{
  int mine = local ? 1 : 0;
  int all = 0;
  MPI_Allreduce(&mine, &all, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  return all != 0;
}

/// A one-hexahedron cell grid partition.
void AddCellGridBlock(fides::OutputBuilder& b, conduit::Node& item)
{
  conduit::Node& cg = b.AddPartition(item)["cell_grid"];
  conduit::Node& ct = cg["cell_types"].append();
  ct["cell_type_name"] = "vtkDGHex";
  ct["shape_name"] = "hexahedron";
  conduit::Node& attr = cg["attributes"].append();
  attr["name"] = "shape";
  attr["space"] = "R3";
  attr["components"] = static_cast<conduit::int32>(3);
  attr["is_shape"] = static_cast<conduit::uint8>(1);
  conduit::Node& perType = attr["per_cell_type"].append();
  perType["cell_type_name"] = "vtkDGHex";
  perType["function_space"] = "HGRAD";
  perType["basis"] = "C";
  perType["order"] = static_cast<conduit::int32>(1);
  perType["dof_sharing"] = "coordinates";
  conduit::Node& values = perType["roles/values"];
  values["group"] = "coordinates";
  values["array_name"] = "points";
  b.BindBuffer(values, "data", WrapVec(std::vector<double>(24, 1.0), 3));
  conduit::Node& conn = perType["roles/connectivity"];
  conn["group"] = "vtkDGHex";
  conn["array_name"] = "conn";
  b.BindBuffer(conn, "data", WrapVec(std::vector<int64_t>{ 0, 1, 2, 3, 4, 5, 6, 7 }, 8));
}

// One rank writes a cell grid, the others have no partition. A rank without
// partitions cannot tell cell grids from data sets by itself; it used to
// take the data-set path, whose collective calls nobody answered (the
// write hung). Whichever rank holds the data, the file must come out the
// same.
bool TestEmptyRankCellGrid(int writingRank)
{
  const std::string fname = "ir-write-mpi-cellgrid-rank" + std::to_string(writingRank) + ".bp";
  PrepareFile(fname);
  fides::OutputBuilder b;
  conduit::Node& item = b.AddItem();
  if (Rank() == writingRank)
  {
    AddCellGridBlock(b, item);
  }
  CollectiveWrite(fname, b);

  bool ok = true;
  if (Rank() == 0)
  {
    auto ir = ReadOnRankZero(fname);
    const std::string label = "cell grid on rank " + std::to_string(writingRank);
    ok &= Check(NumPartitions(*ir) == 1, label + ": one partition");
    if (NumPartitions(*ir) == 1)
    {
      ok &= Check(Part(*ir, 0).has_child("cell_grid"), label + ": it is a cell grid");
    }
    RemoveBP(fname);
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestEmptyRankCellGrid(" << writingRank << ") passed" << std::endl;
  }
  return ok;
}

// Ranks with different polydata cell kinds: rank 0 has a line, the other
// ranks a line and a triangle (int32, unlike the lines). The kinds are not
// part of the agreement check; their element types are agreed per kind,
// and a rank without triangles writes an empty block of the agreed type.
// This used to be rejected on every rank.
bool TestPolyDataRolesDifferAcrossRanks()
{
  const std::string fname = "ir-write-mpi-polydata-roles.bp";
  PrepareFile(fname);
  fides::OutputBuilder b;
  conduit::Node& part = b.AddPartition(b.AddItem());
  irtest::SetExplicitPoints(b, part, std::vector<double>{ 0, 0, 0, 1, 0, 0, 0, 1, 0 });
  conduit::Node& cells = part["cells"];
  cells.set(conduit::DataType::list());
  conduit::Node& lines = cells.append();
  lines["shape"] = "polyline";
  b.BindBuffer(lines, "offsets", WrapVec(std::vector<int64_t>{ 0, 2 }));
  b.BindBuffer(lines, "connectivity", WrapVec(std::vector<int64_t>{ Rank(), 1 }));
  if (Rank() != 0)
  {
    conduit::Node& polys = cells.append();
    polys["shape"] = "polygon";
    b.BindBuffer(polys, "offsets", WrapVec(std::vector<int32_t>{ 0, 3 }));
    b.BindBuffer(polys, "connectivity", WrapVec(std::vector<int32_t>{ 0, 1, 2 }));
  }
  CollectiveWrite(fname, b);

  bool ok = true;
  if (Rank() == 0)
  {
    auto ir = ReadOnRankZero(fname);
    ok &= Check(NumPartitions(*ir) == Size(), "polydata ranks: one partition per rank");
    for (int r = 0; ok && r < Size(); ++r)
    {
      const conduit::Node& p = Part(*ir, r);
      const std::string label = "polydata ranks: partition " + std::to_string(r);
      const conduit::Node* lines = EntryOfShape(p, "polyline");
      ok &= Check(lines != nullptr, label + ": line");
      ok &= Check((EntryOfShape(p, "polygon") != nullptr) == (r != 0),
                  label + ": triangle where written");
      if (lines)
      {
        fides::Buffer conn = fides::BufferFromNode(*ir, *lines, "connectivity");
        ok &= Check(conn.IsValid() && conn.GetValue<int64_t>(0) == r, label + ": its own line");
      }
    }
    RemoveBP(fname);
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestPolyDataRolesDifferAcrossRanks passed" << std::endl;
  }
  return ok;
}

// Ranks that disagree on what they write define different ADIOS variables
// under one name, which used to produce an unreadable file (or, for
// different kinds of data, a hang). Every rank must get an exception.
bool TestRanksMustAgree()
{
  auto throwsOnEveryRank =
    [](const std::string& fname, const fides::OutputBuilder& b, const std::string& engine = "BP5") {
      PrepareFile(fname);
      bool threw = false;
      try
      {
        fides::io::DataSetWriter writer(fname, MPI_COMM_WORLD, engine);
        writer.BeginStep();
        writer.Write(b);
        writer.EndStep();
        writer.Close();
      }
      catch (const std::runtime_error&)
      {
        threw = true;
      }
      MPI_Barrier(MPI_COMM_WORLD);
      const bool all = OnEveryRank(threw);
      if (Rank() == 0)
      {
        RemoveBP(fname);
      }
      return all;
    };

  bool ok = true;
  {
    // Rank 0 carries a field the others do not have. The fields of a data
    // set are those of all its partitions on all ranks (rule 7 of the write
    // rules): the other ranks put an empty block of it, which only BP5 and
    // SST read back. With BP4 the write is refused on every rank; with BP5
    // it is written, and only rank 0's partition reads back with the field.
    fides::OutputBuilder b;
    conduit::Node& part = AddTriangleBlock(b, b.AddItem(), 100.0 * Rank());
    if (Rank() == 0)
    {
      AddField(b, part, "only_rank0", fides::FieldAssociation::Points, Ramp(4, 0.0, 1.0));
    }
    const std::string fname = "ir-write-mpi-disagree-fields.bp";
    ok &= Check(throwsOnEveryRank(fname, b, "BP4"),
                "agree: different field lists rejected on every rank (BP4)");
    PrepareFile(fname);
    std::string error;
    try
    {
      CollectiveWrite(fname, b);
    }
    catch (const std::runtime_error& e)
    {
      error = e.what();
    }
    ok &= Check(OnEveryRank(error.empty()),
                "agree: different field lists written on every rank (BP5): " + error);
    bool readOk = true;
    if (Rank() == 0 && error.empty())
    {
      auto ir = ReadOnRankZero(fname);
      const conduit::Node& parts = ir->GetOutputNode()["items"][0]["partitions"];
      readOk &= Check(parts.number_of_children() == Size(),
                      "agree: different field lists: one partition per rank");
      for (conduit::index_t r = 0; readOk && r < parts.number_of_children(); ++r)
      {
        const std::string label = "agree: different field lists: partition " + std::to_string(r);
        if (r == 0)
        {
          readOk &= FieldEquals(*ir, parts[r], "only_rank0", Ramp(4, 0.0, 1.0), label);
        }
        else
        {
          readOk &= Check(FindField(parts[r], "only_rank0") == nullptr,
                          label + ": reads back without the field");
        }
        readOk &= FieldEquals(
          *ir, parts[r], "velocity", Ramp(4, 100.0 * static_cast<double>(r), 10.0), label);
      }
      RemoveBP(fname);
    }
    ok &= Check(Agree(readOk), "agree: different field lists read back as the rules say");
  }
  {
    // The same field, float64 on rank 0 and float32 elsewhere.
    fides::OutputBuilder b;
    conduit::Node& part = b.AddPartition(b.AddItem());
    std::vector<float> coords = { 0.f, 0.f, 0.f, 1.f, 0.f, 0.f, 1.f, 1.f, 0.f };
    irtest::SetExplicitPoints(b, part, std::move(coords));
    irtest::SetSingleTypeCells(b, part, "triangle", { 0, 1, 2 });
    conduit::Node& field = part["fields"].append();
    field["name"] = "mixed";
    field["space/family"] = "H1";
    field["space/order"] = static_cast<conduit::int32>(1);
    if (Rank() == 0)
    {
      b.BindBuffer(field, "values", WrapVec(std::vector<double>{ 1.0, 2.0, 3.0 }));
    }
    else
    {
      b.BindBuffer(field, "values", WrapVec(std::vector<float>{ 1.f, 2.f, 3.f }));
    }
    ok &= Check(throwsOnEveryRank("ir-write-mpi-disagree-types.bp", b),
                "agree: different field types rejected on every rank");
  }
  {
    // A data set on rank 0, a cell grid elsewhere.
    fides::OutputBuilder b;
    conduit::Node& item = b.AddItem();
    if (Rank() == 0)
    {
      AddTriangleBlock(b, item, 0.0);
    }
    else
    {
      AddCellGridBlock(b, item);
    }
    ok &= Check(throwsOnEveryRank("ir-write-mpi-disagree-kinds.bp", b),
                "agree: different kinds of data rejected on every rank");
  }
  {
    // Connectivity that is not a whole number of cells on rank 1 only.
    fides::OutputBuilder b;
    conduit::Node& part = AddTriangleBlock(b, b.AddItem(), 0.0);
    if (Rank() == 1)
    {
      // Flat, as rows of 3 would drop the last two ids.
      b.BindBuffer(
        part["cells"].child(0), "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 2, 0, 2 }));
    }
    ok &= Check(throwsOnEveryRank("ir-write-mpi-ragged-connectivity.bp", b),
                "sizes: ragged connectivity on one rank rejected on every rank");
  }
  ok = OnEveryRank(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestRanksMustAgree passed" << std::endl;
  }
  return ok;
}

/// A rectilinear block of 3x2x2 points starting at x = 2 * rank, with
/// structured/start { 2 * rank, step, -1 } and a point field "temperature".
void AddRectilinearBlock(fides::OutputBuilder& b, conduit::Node& item, int step)
{
  conduit::Node& part = b.AddPartition(item);
  const double x0 = 2.0 * Rank();
  irtest::SetRectilinear(b,
                         part,
                         std::vector<double>{ x0, x0 + 1, x0 + 2 },
                         std::vector<double>{ 0, 1 },
                         std::vector<double>{ 0, 1 },
                         { 2 * Rank(), step, -1 });
  AddField(
    b, part, "temperature", fides::FieldAssociation::Points, Ramp(12, 100.0 * step + Rank(), 1.0));
}

// The block start of structured cells over rectilinear points is written
// by every rank. The last rank has no data in the first step: it defines
// "start" with the others then, and writes its block in the second step.
bool TestStructuredStartAcrossRanks()
{
  const std::string fname = "ir-write-mpi-structured-start.bp";
  PrepareFile(fname);
  const int last = Size() - 1;
  {
    fides::io::DataSetWriter writer(fname, MPI_COMM_WORLD);
    for (int step = 0; step < 2; ++step)
    {
      fides::OutputBuilder b;
      conduit::Node& item = b.AddItem();
      if (step > 0 || Rank() != last)
      {
        AddRectilinearBlock(b, item, step);
      }
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    }
    writer.Close();
  }
  MPI_Barrier(MPI_COMM_WORLD);

  bool ok = true;
  if (Rank() == 0)
  {
    for (int step = 0; step < 2; ++step)
    {
      fides::io::DataSetReader reader(
        fname, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
      std::unordered_map<std::string, std::string> paths{ { "source", fname } };
      reader.ReadMetaData(paths);
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(),
                     fides::metadata::Index(static_cast<size_t>(step)));
      auto ir = reader.ReadDataSet(paths, selections);
      const int expected = step == 0 ? Size() - 1 : Size();
      const std::string label = "structured start, step " + std::to_string(step);
      ok &= Check(NumPartitions(*ir) == expected, label + ": one partition per rank with data");
      for (int r = 0; ok && r < expected; ++r)
      {
        const conduit::Node& p = Part(*ir, r);
        const std::string blockLabel = label + ", block " + std::to_string(r);
        const conduit::Node& entry = CellEntry(p);
        ok &= Check(entry.has_path("structured/start"), blockLabel + ": start present");
        if (entry.has_path("structured/start"))
        {
          const conduit::int64* s = entry["structured/start"].as_int64_ptr();
          ok &= Check(s[0] == 2 * r && s[1] == step && s[2] == -1, blockLabel + ": start values");
        }
        ok &= FieldEquals(*ir, p, "temperature", Ramp(12, 100.0 * step + r, 1.0), blockLabel);
      }
    }
    RemoveBP(fname);
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestStructuredStartAcrossRanks passed" << std::endl;
  }
  return ok;
}

/// The whole-dataset field "summary" of \c rank in \c step: rank + 1 values.
std::vector<double> SummaryOf(int rank, int step)
{
  return Ramp(static_cast<size_t>(rank + 1), 1000.0 * step + 10.0 * rank, 1.0);
}

/// Whether \c rank has "summary" in \c step (when it has data): in the
/// first step every rank but rank 1, later rank 0 and the last rank.
bool HasSummary(int rank, int step)
{
  return step == 0 ? rank != 1 : (rank == 0 || rank == Size() - 1);
}

// Whole-dataset fields take part in the field agreement like point and
// cell fields: the last rank has no data in the first step and writes the
// field later; a rank with data without the field puts an empty block of
// it, and reads back without it.
bool TestWholeDataSetFieldAcrossRanks()
{
  const std::string fname = "ir-write-mpi-whole-dataset.bp";
  PrepareFile(fname);
  const int last = Size() - 1;
  {
    fides::io::DataSetWriter writer(fname, MPI_COMM_WORLD);
    for (int step = 0; step < 2; ++step)
    {
      fides::OutputBuilder b;
      conduit::Node& item = b.AddItem();
      if (step > 0 || Rank() != last)
      {
        conduit::Node& part = AddTriangleBlock(b, item, 100.0 * step + Rank());
        if (HasSummary(Rank(), step))
        {
          AddField(
            b, part, "summary", fides::FieldAssociation::WholeDataSet, SummaryOf(Rank(), step));
        }
      }
      writer.BeginStep();
      writer.Write(b);
      writer.EndStep();
    }
    writer.Close();
  }
  MPI_Barrier(MPI_COMM_WORLD);

  bool ok = true;
  if (Rank() == 0)
  {
    for (int step = 0; step < 2; ++step)
    {
      fides::io::DataSetReader reader(
        fname, fides::io::DataSetReader::DataModelInput::BPFile, false, MPI_COMM_SELF);
      std::unordered_map<std::string, std::string> paths{ { "source", fname } };
      reader.ReadMetaData(paths);
      fides::metadata::MetaData selections;
      selections.Set(fides::keys::STEP_SELECTION(),
                     fides::metadata::Index(static_cast<size_t>(step)));
      auto ir = reader.ReadDataSet(paths, selections);
      const int expected = step == 0 ? Size() - 1 : Size();
      const std::string label = "whole-dataset ranks, step " + std::to_string(step);
      ok &= Check(NumPartitions(*ir) == expected, label + ": one partition per rank with data");
      for (int r = 0; ok && r < expected; ++r)
      {
        const conduit::Node& p = Part(*ir, r);
        const std::string blockLabel = label + ", block " + std::to_string(r);
        ok &= FieldEquals(*ir, p, "velocity", Ramp(4, 100.0 * step + r, 10.0), blockLabel);
        if (HasSummary(r, step))
        {
          ok &= FieldEquals(*ir, p, "summary", SummaryOf(r, step), blockLabel);
        }
        else
        {
          ok &= Check(FindField(p, "summary") == nullptr, blockLabel + ": no summary");
        }
      }
    }
    RemoveBP(fname);
  }
  ok = Agree(ok);
  if (ok && Rank() == 0)
  {
    std::cout << "TestWholeDataSetFieldAcrossRanks passed" << std::endl;
  }
  return ok;
}

} // anonymous namespace

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  bool ok = true;
  if (Size() < 2)
  {
    if (Rank() == 0)
    {
      std::cerr << "test-ir-write-mpi requires at least 2 MPI ranks" << std::endl;
    }
    ok = false;
  }
  else
  {
    try
    {
      ok &= TestEmptyRankUniform();
      ok &= TestEmptyRankUnstructured();
      ok &= TestAllRanksWithData();
      ok &= TestEmptyRankCellGrid(0);
      ok &= TestEmptyRankCellGrid(1);
      ok &= TestRanksMustAgree();
      ok &= TestPolyDataRolesDifferAcrossRanks();
      ok &= TestStructuredStartAcrossRanks();
      ok &= TestWholeDataSetFieldAcrossRanks();
    }
    catch (const std::exception& e)
    {
      std::cerr << "rank " << Rank() << ": unexpected exception: " << e.what() << std::endl;
      ok = false;
    }
    ok = Agree(ok);
  }
  if (Rank() == 0)
  {
    std::cout << (ok ? "test-ir-write-mpi passed" : "test-ir-write-mpi FAILED") << std::endl;
  }
  MPI_Finalize();
  return ok ? 0 : 1;
}
