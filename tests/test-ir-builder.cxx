//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Exercises the public IR container (fides::OutputBuilder) in isolation:
// hand-built IR, zero-copy buffer binding, Buffer round trips through
// BufferFromNode, buffer lifetime, and the small free helpers. No ADIOS2
// or backend is involved.

#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <cstdint>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using fides_test::Check;
using fides_test::WrapVec;

namespace
{

bool TestShapeAndBufferRoundTrip()
{
  bool ok = true;
  fides::OutputBuilder builder;

  conduit::Node& item = builder.AddItem();
  item["name"] = "block0";
  conduit::Node& partition = builder.AddPartition(item);

  conduit::Node& cs = partition["coordinate_system"];
  cs["type"] = "uniform";
  const int64_t dims[3] = { 3, 2, 2 };
  const double origin[3] = { 0.0, 1.0, 2.0 };
  const double spacing[3] = { 0.5, 0.5, 0.5 };
  cs["dims"].set(dims, 3);
  cs["origin"].set(origin, 3);
  cs["spacing"].set(spacing, 3);

  conduit::Node& cells = partition["cell_set"];
  cells["type"] = "structured";
  cells["dims"].set(dims, 3);
  const int64_t start[3] = { 4, 0, 0 };
  cells["start"].set(start, 3);

  // Scalar field: no _num_components sibling.
  std::vector<float> scalar = { 0.f, 1.f, 2.f, 3.f, 4.f, 5.f, 6.f, 7.f, 8.f, 9.f, 10.f, 11.f };
  conduit::Node& f0 = partition["fields"].append();
  f0["name"] = "temperature";
  f0["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Points);
  builder.BindBuffer(f0, "values", WrapVec(scalar));

  // Vector field: 4 tuples x 3 components, Int32.
  std::vector<int32_t> vec = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 };
  conduit::Node& f1 = partition["fields"].append();
  f1["name"] = "velocity";
  f1["association"] = fides::FieldAssociationToString(fides::FieldAssociation::Cells);
  builder.BindBuffer(f1, "values", WrapVec(vec, 3));

  const conduit::Node& ir = builder.GetOutputNode();
  ok &= Check(ir.has_child("items"), "IR has /items");
  ok &= Check(ir["items"].number_of_children() == 1, "one item");
  const conduit::Node& itemRO = ir["items"][0];
  ok &= Check(itemRO["name"].as_string() == "block0", "item name preserved");
  ok &= Check(itemRO["partitions"].number_of_children() == 1, "one partition");
  const conduit::Node& partRO = itemRO["partitions"][0];
  ok &= Check(partRO["coordinate_system/type"].as_string() == "uniform", "coord type");
  ok &= Check(partRO["cell_set/start"].as_int64_ptr()[0] == 4, "cell_set/start preserved");
  ok &= Check(partRO["fields"].number_of_children() == 2, "two fields");

  // Scalar round trip.
  const conduit::Node& f0RO = partRO["fields"][0];
  ok &=
    Check(!f0RO.has_child("values_num_components"), "scalar field has no _num_components sibling");
  fides::Buffer b0 = fides::BufferFromNode(builder, f0RO, "values");
  ok &= Check(b0.IsValid(), "scalar buffer valid");
  ok &= Check(b0.Type == fides::DataType::Float32, "scalar dtype");
  ok &= Check(b0.NumValues == 12 && b0.NumComponents == 1, "scalar counts");
  ok &= Check(b0.Space == fides::MemorySpace::Host, "host memory space");
  ok &= Check(b0.GetValue<float>(11) == 11.f, "scalar value");
  ok &= Check(b0.Data != nullptr, "scalar buffer carries a lifetime handle");
  ok &=
    Check(b0.GetPointer<float>() == f0RO["values"].as_float32_ptr(), "scalar buffer is zero-copy");

  // Vector round trip.
  const conduit::Node& f1RO = partRO["fields"][1];
  ok &=
    Check(f1RO.has_child("values_num_components") && f1RO["values_num_components"].to_int32() == 3,
          "vector field has _num_components == 3");
  fides::Buffer b1 = fides::BufferFromNode(builder, f1RO, "values");
  ok &= Check(b1.Type == fides::DataType::Int32, "vector dtype");
  ok &= Check(b1.NumValues == 4 && b1.NumComponents == 3, "vector counts");
  ok &= Check(b1.GetValue<int32_t>(11) == 12, "vector value");

  // Association strings.
  ok &= Check(fides::FieldAssociationFromString(f0RO["association"].as_string()) ==
                fides::FieldAssociation::Points,
              "points association round trip");
  ok &= Check(fides::FieldAssociationFromString(f1RO["association"].as_string()) ==
                fides::FieldAssociation::Cells,
              "cells association round trip");
  ok &= Check(fides::FieldAssociationFromString("cell_set") == fides::FieldAssociation::Cells,
              "schema spelling cell_set accepted");
  ok &=
    Check(fides::FieldAssociationToString(fides::FieldAssociation::WholeDataSet) == "whole_dataset",
          "whole_dataset spelling");
  ok &= Check(fides::FieldAssociationToString(fides::FieldAssociation::CellGrid) == "cellgrid",
              "cellgrid spelling");
  bool threw = false;
  try
  {
    fides::FieldAssociationFromString("bogus");
  }
  catch (const std::exception&)
  {
    threw = true;
  }
  ok &= Check(threw, "unknown association throws");

  // Missing key yields an invalid Buffer rather than throwing.
  fides::Buffer missing = fides::BufferFromNode(builder, f0RO, "not_there");
  ok &= Check(!missing.IsValid(), "missing key -> invalid buffer");

  // Binding an invalid Buffer is a no-op.
  conduit::Node scratch;
  builder.BindBuffer(scratch, "nothing", fides::Buffer{});
  ok &= Check(!scratch.has_child("nothing"), "invalid buffer is not bound");

  ok &= Check(!builder.DumpAsYaml().empty(), "DumpAsYaml produces output");
  return ok;
}

bool TestLifetime()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& item = builder.AddItem();
  conduit::Node& partition = builder.AddPartition(item);

  std::weak_ptr<void> watcher;
  {
    fides::Buffer buf = WrapVec(std::vector<double>{ 1.0, 2.0, 3.0 });
    watcher = buf.Data;
    builder.BindBuffer(partition, "values", buf);
    // buf goes out of scope here; the builder must keep the data alive.
  }
  ok &= Check(!watcher.expired(), "builder keeps bound buffer alive");

  fides::Buffer back = fides::BufferFromNode(builder, partition, "values");
  ok &= Check(back.IsValid() && back.GetValue<double>(2) == 3.0, "data intact after owner dropped");
  ok &= Check(builder.LookupBufferLifetime(const_cast<void*>(back.Data.get())) == back.Data,
              "LookupBufferLifetime returns the shared handle");
  ok &= Check(builder.LookupBufferLifetime(nullptr) == nullptr, "unknown pointer -> null");
  // Drop our own recovered handle so only the builder holds the data.
  back = fides::Buffer{};
  ok &= Check(!watcher.expired(), "builder alone keeps bound buffer alive");

  // Two Buffers viewing one allocation through the aliasing constructor
  // share a control block; both bind, both are recoverable, and the
  // allocation survives until every holder is gone.
  auto owner = std::make_shared<std::vector<int64_t>>(std::vector<int64_t>{ 0, 1, 2, 3, 4, 5 });
  std::weak_ptr<void> ownerWatcher = owner;
  fides::Buffer head(std::shared_ptr<void>(owner, owner->data()), 3, 1, fides::DataType::Int64);
  fides::Buffer tail(std::shared_ptr<void>(owner, owner->data() + 3), 3, 1, fides::DataType::Int64);
  owner.reset();
  builder.BindBuffer(partition, "head", head);
  builder.BindBuffer(partition, "tail", tail);
  head = fides::Buffer{};
  tail = fides::Buffer{};
  ok &= Check(!ownerWatcher.expired(), "aliased allocation kept alive by both bindings");
  fides::Buffer headBack = fides::BufferFromNode(builder, partition, "head");
  fides::Buffer tailBack = fides::BufferFromNode(builder, partition, "tail");
  ok &= Check(headBack.GetValue<int64_t>(0) == 0 && tailBack.GetValue<int64_t>(0) == 3,
              "aliased sub-buffers recovered independently");
  headBack = fides::Buffer{};
  tailBack = fides::Buffer{};

  // Reset drops everything the builder held.
  builder.Reset();
  ok &= Check(builder.GetOutputNode().number_of_children() == 0, "Reset clears the IR");
  ok &= Check(watcher.expired(), "Reset releases the builder's reference");
  ok &= Check(ownerWatcher.expired(), "Reset releases aliased references too");

  // Reuse after Reset.
  builder.AddItem();
  ok &=
    Check(builder.GetOutputNode()["items"].number_of_children() == 1, "builder usable after Reset");
  return ok;
}

// Leaves that did not come through BindBuffer: data the node owns, trees
// adopted with SetExternal whose leaves carry a dtype offset (compacted
// trees) or a stride. BufferFromNode must hand back the right values for
// all of them.
bool TestForeignLeaves()
{
  bool ok = true;

  // Node-owned data set directly on a partition.
  {
    fides::OutputBuilder builder;
    conduit::Node& partition = builder.AddPartition(builder.AddItem());
    partition["owned"].set(std::vector<double>{ 1.5, 2.5, 3.5, 4.5, 5.5, 6.5 });
    partition["owned_num_components"] = 3;
    fides::Buffer buf = fides::BufferFromNode(builder, partition, "owned");
    ok &= Check(buf.IsValid(), "node-owned leaf yields a valid buffer");
    ok &= Check(buf.NumValues == 2 && buf.NumComponents == 3, "node-owned leaf: tuple shape");
    ok &= Check(buf.IsValid() && buf.GetPointer<double>() == partition["owned"].as_float64_ptr(),
                "node-owned leaf is a zero-copy view");
    ok &= Check(buf.IsValid() && buf.GetValue<double>(5) == 6.5, "node-owned leaf: values");

    partition["bad"].set(std::vector<double>{ 1.0, 2.0, 3.0 });
    partition["bad_num_components"] = 0;
    bool threw = false;
    try
    {
      fides::BufferFromNode(builder, partition, "bad");
    }
    catch (const std::runtime_error&)
    {
      threw = true;
    }
    ok &= Check(threw, "zero num_components is rejected");
    partition["bad_num_components"] = 2;
    threw = false;
    try
    {
      fides::BufferFromNode(builder, partition, "bad");
    }
    catch (const std::runtime_error&)
    {
      threw = true;
    }
    ok &= Check(threw, "element count that is not a multiple of num_components is rejected");
  }

  // Leaves bound with set_external directly on a partition: one that
  // starts at a dtype offset into a larger allocation (as the leaves of a
  // compacted tree do), and a strided one, every other element of a wider
  // array. A Buffer cannot describe the stride, so BufferFromNode returns
  // a compacted copy.
  {
    fides::OutputBuilder builder;
    conduit::Node& partition = builder.AddPartition(builder.AddItem());
    std::vector<int32_t> block = { -1, -1, 0, 1, 2 };
    partition["offset"].set_external(conduit::DataType::int32(3, 2 * sizeof(int32_t)),
                                     static_cast<void*>(block.data()));
    fides::Buffer offset = fides::BufferFromNode(builder, partition, "offset");
    ok &= Check(offset.IsValid() && offset.NumValues == 3 && offset.GetValue<int32_t>(0) == 0 &&
                  offset.GetValue<int32_t>(2) == 2,
                "offset leaf: values start at the offset");
    ok &= Check(offset.IsValid() && offset.GetPointer<int32_t>() == block.data() + 2,
                "offset leaf is a zero-copy view");

    std::vector<float> wide = { 10.f, -1.f, 20.f, -1.f, 30.f, -1.f };
    partition["strided"].set_external(conduit::DataType::float32(3, 0, 2 * sizeof(float)),
                                      static_cast<void*>(wide.data()));
    fides::Buffer strided = fides::BufferFromNode(builder, partition, "strided");
    ok &= Check(strided.IsValid() && strided.NumValues == 3 && strided.GetValue<float>(0) == 10.f &&
                  strided.GetValue<float>(1) == 20.f && strided.GetValue<float>(2) == 30.f,
                "strided leaf: values follow the stride");
  }

  conduit::Node tree;
  conduit::Node& part = tree["items"].append()["partitions"].append();
  part["coordinate_system/type"] = "array";
  part["coordinate_system/values"].set(std::vector<double>{ 0, 0, 0, 1, 0, 0, 0, 1, 0 });
  part["coordinate_system/values_num_components"] = 3;
  part["cell_set/type"] = "single_type";
  part["cell_set/connectivity"].set(std::vector<int32_t>{ 0, 1, 2 });
  conduit::Node& field = part["fields"].append();
  field["name"] = "v";
  field["values"].set(std::vector<float>{ 10.f, 20.f, 30.f });

  // Compacted tree: every leaf shares one allocation and is located by its
  // dtype offset.
  {
    conduit::Node compact;
    tree.compact_to(compact);
    fides::OutputBuilder builder;
    builder.SetExternal(compact);
    const conduit::Node& p = builder.GetOutputNode()["items"][0]["partitions"][0];
    ok &= Check(p["cell_set/connectivity"].dtype().offset() != 0,
                "compacted leaf carries a dtype offset");
    fides::Buffer pts = fides::BufferFromNode(builder, p["coordinate_system"], "values");
    fides::Buffer conn = fides::BufferFromNode(builder, p["cell_set"], "connectivity");
    fides::Buffer vals = fides::BufferFromNode(builder, p["fields"][0], "values");
    ok &= Check(pts.IsValid() && conn.IsValid() && vals.IsValid(), "compacted leaves valid");
    ok &= Check(pts.IsValid() && pts.NumValues == 3 && pts.GetValue<double>(3) == 1.0 &&
                  pts.GetValue<double>(7) == 1.0,
                "compacted leaf: coordinates");
    ok &= Check(conn.IsValid() && conn.GetValue<int32_t>(0) == 0 &&
                  conn.GetValue<int32_t>(1) == 1 && conn.GetValue<int32_t>(2) == 2,
                "compacted leaf: connectivity");
    ok &=
      Check(vals.IsValid() && vals.GetValue<float>(0) == 10.f && vals.GetValue<float>(2) == 30.f,
            "compacted leaf: field values");
    ok &= Check(conn.IsValid() &&
                  conn.GetPointer<int32_t>() == p["cell_set/connectivity"].as_int32_ptr(),
                "compacted leaf is a zero-copy view");
  }

  // SetExternal with an owner: recovered buffers keep the owner alive.
  {
    auto owner = std::make_shared<conduit::Node>(tree);
    std::weak_ptr<conduit::Node> watcher = owner;
    fides::Buffer vals;
    {
      fides::OutputBuilder builder;
      builder.SetExternal(*owner, owner);
      owner.reset();
      const conduit::Node& p = builder.GetOutputNode()["items"][0]["partitions"][0];
      vals = fides::BufferFromNode(builder, p["fields"][0], "values");
    }
    ok &= Check(!watcher.expired(), "buffer from SetExternal keeps the tree's owner alive");
    ok &= Check(vals.IsValid() && vals.GetValue<float>(1) == 20.f, "owned external leaf: values");
    vals = fides::Buffer{};
    ok &= Check(watcher.expired(), "owner released with the last buffer");
  }

  // Strided leaf: every other element of a wider array. A Buffer cannot
  // describe that, so BufferFromNode returns a compacted copy.
  {
    std::vector<float> wide = { 10.f, -1.f, 20.f, -1.f, 30.f, -1.f };
    conduit::Node strided;
    strided.set(tree);
    conduit::Node& f = strided["items"][0]["partitions"][0]["fields"][0];
    f["values"].set_external(conduit::DataType::float32(3, 0, 2 * sizeof(float)),
                             static_cast<void*>(wide.data()));
    fides::OutputBuilder builder;
    builder.SetExternal(strided);
    const conduit::Node& p = builder.GetOutputNode()["items"][0]["partitions"][0];
    fides::Buffer vals = fides::BufferFromNode(builder, p["fields"][0], "values");
    ok &= Check(vals.IsValid() && vals.NumValues == 3, "strided leaf: valid, three values");
    ok &= Check(vals.IsValid() && vals.GetValue<float>(0) == 10.f &&
                  vals.GetValue<float>(1) == 20.f && vals.GetValue<float>(2) == 30.f,
                "strided leaf: values follow the stride");

    // A strided leaf with a non-zero offset (the odd elements).
    wide = { -1.f, 1.f, -1.f, 2.f, -1.f, 3.f };
    f["values"].set_external(conduit::DataType::float32(3, sizeof(float), 2 * sizeof(float)),
                             static_cast<void*>(wide.data()));
    builder.SetExternal(strided);
    const conduit::Node& p2 = builder.GetOutputNode()["items"][0]["partitions"][0];
    vals = fides::BufferFromNode(builder, p2["fields"][0], "values");
    ok &= Check(vals.IsValid() && vals.GetValue<float>(0) == 1.f &&
                  vals.GetValue<float>(1) == 2.f && vals.GetValue<float>(2) == 3.f,
                "strided leaf with offset: values");
  }
  return ok;
}

bool TestAssembly()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& a = builder.AddItem();
  a["name"] = "a";
  conduit::Node& b = builder.AddItem();
  b["name"] = "b";

  conduit::Node tree;
  tree["name"] = "root";
  conduit::Node& child = tree["children"].append();
  child["name"] = "solids";
  child["datasets"].append() = "a";
  child["datasets"].append() = "b";
  builder.SetAssembly(tree);

  const conduit::Node& ir = builder.GetOutputNode();
  ok &= Check(ir.has_child("assembly"), "assembly present");
  ok &= Check(ir["assembly/name"].as_string() == "root", "assembly root name");
  ok &= Check(ir["assembly/children"][0]["datasets"].number_of_children() == 2,
              "assembly leaf datasets copied");
  ok &= Check(ir["items"].number_of_children() == 2, "items untouched by SetAssembly");

  // SetAssembly replaces a previous tree.
  conduit::Node other;
  other["name"] = "other";
  builder.SetAssembly(other);
  ok &= Check(ir["assembly/name"].as_string() == "other" && !ir["assembly"].has_child("children"),
              "SetAssembly replaces prior tree");
  return ok;
}

} // anonymous namespace

// Rebinding a leaf replaces its component count too: a vector rebound as
// a scalar must not keep the vector's _num_components.
bool TestRebindComponents()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& field = builder.AddPartition(builder.AddItem())["fields"].append();
  builder.BindBuffer(field, "values", WrapVec(std::vector<double>(12, 1.0), 3));
  ok &=
    Check(field.has_child("values_num_components") && field["values_num_components"].to_int() == 3,
          "a vector binding writes values_num_components");
  builder.BindBuffer(field, "values", WrapVec(std::vector<double>(4, 2.0)));
  ok &= Check(!field.has_child("values_num_components"),
              "a scalar rebinding removes values_num_components");
  fides::Buffer scalar = fides::BufferFromNode(builder, field, "values");
  ok &=
    Check(scalar.NumValues == 4 && scalar.NumComponents == 1 && scalar.GetValue<double>(0) == 2.0,
          "the scalar rebinding reads back as 4 scalars");

  // 6 values bound as 3 pairs, then rebound as 6 scalars: with a stale
  // count of 2 they would read back as 3 tuples.
  builder.BindBuffer(field, "values", WrapVec(std::vector<float>(6, 1.0f), 2));
  builder.BindBuffer(field, "values", WrapVec(std::vector<float>(6, 3.0f)));
  fides::Buffer six = fides::BufferFromNode(builder, field, "values");
  ok &= Check(six.NumValues == 6 && six.NumComponents == 1, "6 scalars, not 3 pairs");
  return ok;
}

// Typed zero-length leaves: a Buffer with an element type and no values is
// bound as an empty array of that dtype (with its component count), and
// reads back as a typed empty Buffer, told apart from an absent leaf.
bool TestTypedEmptyLeaves()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& part = builder.AddPartition(builder.AddItem());

  ok &= Check(!fides::Buffer{}.HasType() && !fides::Buffer{}.IsTypedEmpty(),
              "a default Buffer has no type");
  const fides::Buffer typedEmpty(nullptr, 0, 3, fides::DataType::Float64);
  ok &= Check(typedEmpty.HasType() && typedEmpty.IsTypedEmpty() && !typedEmpty.IsValid(),
              "a Buffer built with a type and no values is typed empty, not valid");

  struct Case
  {
    const char* Key;
    conduit::index_t DtypeId;
    fides::DataType Type;
    int Components;
  };
  const Case cases[] = {
    { "f32", conduit::DataType::FLOAT32_ID, fides::DataType::Float32, 1 },
    { "f64", conduit::DataType::FLOAT64_ID, fides::DataType::Float64, 3 },
    { "i8", conduit::DataType::INT8_ID, fides::DataType::Int8, 1 },
    { "i32", conduit::DataType::INT32_ID, fides::DataType::Int32, 2 },
    { "i64", conduit::DataType::INT64_ID, fides::DataType::Int64, 1 },
    { "u8", conduit::DataType::UINT8_ID, fides::DataType::UInt8, 1 },
    { "u16", conduit::DataType::UINT16_ID, fides::DataType::UInt16, 4 },
    { "u64", conduit::DataType::UINT64_ID, fides::DataType::UInt64, 9 },
  };
  for (const auto& c : cases)
  {
    const std::string label = std::string("empty ") + c.Key + ": ";
    builder.BindBuffer(part, c.Key, fides::Buffer(nullptr, 0, c.Components, c.Type));
    ok &= Check(part.has_child(c.Key), label + "the leaf exists");
    ok &=
      Check(part[c.Key].dtype().id() == c.DtypeId && part[c.Key].dtype().number_of_elements() == 0,
            label + "zero elements of the buffer's dtype");
    const std::string compsKey = std::string(c.Key) + "_num_components";
    ok &= Check(c.Components == 1
                  ? !part.has_child(compsKey)
                  : part.has_child(compsKey) && part[compsKey].to_int32() == c.Components,
                label + "_num_components only when != 1");
    const fides::Buffer back = fides::BufferFromNode(builder, part, c.Key);
    ok &= Check(back.IsTypedEmpty() && !back.IsValid() && back.Data == nullptr &&
                  back.NumValues == 0 && back.Type == c.Type && back.NumComponents == c.Components,
                label + "reads back typed empty, with its type and components");
  }

  // An allocation of zero elements has a pointer; it is not kept.
  {
    fides::Buffer zero = fides::AllocateBuffer<int16_t>(0, 2);
    std::weak_ptr<void> watcher = zero.Data;
    builder.BindBuffer(part, "alloc", zero);
    zero = fides::Buffer{};
    ok &= Check(watcher.expired(), "an empty buffer's allocation is not kept by the builder");
    const fides::Buffer back = fides::BufferFromNode(builder, part, "alloc");
    ok &= Check(back.IsTypedEmpty() && back.Data == nullptr &&
                  back.Type == fides::DataType::Int16 && back.NumComponents == 2,
                "an empty allocation reads back typed empty");
  }

  // Absent stays absent: no type, no leaf; a node without a value too.
  builder.BindBuffer(part, "absent", fides::Buffer{});
  ok &= Check(!part.has_child("absent"), "an absent buffer is not bound");
  const fides::Buffer absent = fides::BufferFromNode(builder, part, "absent");
  ok &= Check(!absent.HasType() && !absent.IsTypedEmpty(), "an absent leaf reads back absent");
  part["novalue"];
  ok &= Check(!fides::BufferFromNode(builder, part, "novalue").HasType(),
              "a node without a value reads back absent");
  // Values without data are not an array either.
  builder.BindBuffer(part, "nodata", fides::Buffer(nullptr, 4, 1, fides::DataType::Float32));
  ok &= Check(!part.has_child("nodata"), "a buffer with values but no data is not bound");

  // Rebinding a key from values to empty and back.
  builder.BindBuffer(part, "rebind", WrapVec(std::vector<double>(6, 1.0), 3));
  builder.BindBuffer(part, "rebind", fides::Buffer(nullptr, 0, 1, fides::DataType::Int32));
  {
    const fides::Buffer b = fides::BufferFromNode(builder, part, "rebind");
    ok &= Check(b.IsTypedEmpty() && b.Type == fides::DataType::Int32 && b.NumComponents == 1 &&
                  !part.has_child("rebind_num_components"),
                "values rebound as empty: empty int32 scalars, no stale component count");
  }
  builder.BindBuffer(part, "rebind", fides::Buffer(nullptr, 0, 2, fides::DataType::Float32));
  {
    const fides::Buffer b = fides::BufferFromNode(builder, part, "rebind");
    ok &= Check(b.IsTypedEmpty() && b.Type == fides::DataType::Float32 && b.NumComponents == 2,
                "empty rebound as empty of another type and component count");
  }
  builder.BindBuffer(part, "rebind", WrapVec(std::vector<int64_t>{ 7, 8, 9 }));
  {
    const fides::Buffer b = fides::BufferFromNode(builder, part, "rebind");
    ok &= Check(b.IsValid() && b.Type == fides::DataType::Int64 && b.NumValues == 3 &&
                  b.NumComponents == 1 && b.GetValue<int64_t>(2) == 9 &&
                  !part.has_child("rebind_num_components"),
                "empty rebound as values: the values, no stale component count");
  }

  // The lifetime table: empty leaves take no entry, so two of them cannot
  // collide on a null (or any) address, and they do not disturb the owners
  // of the leaves with values.
  {
    fides::OutputBuilder b2;
    conduit::Node& p = b2.AddPartition(b2.AddItem());
    std::weak_ptr<void> watcher;
    {
      fides::Buffer values = WrapVec(std::vector<float>{ 1.f, 2.f });
      watcher = values.Data;
      b2.BindBuffer(p, "values", values);
    }
    b2.BindBuffer(p, "e1", fides::Buffer(nullptr, 0, 1, fides::DataType::Float64));
    b2.BindBuffer(p, "e2", fides::Buffer(nullptr, 0, 3, fides::DataType::Int32));
    ok &= Check(b2.LookupBufferLifetime(nullptr) == nullptr, "no owner is parked at null");
    const fides::Buffer e1 = fides::BufferFromNode(b2, p, "e1");
    const fides::Buffer e2 = fides::BufferFromNode(b2, p, "e2");
    ok &= Check(e1.IsTypedEmpty() && e1.Type == fides::DataType::Float64 && e1.NumComponents == 1 &&
                  e2.IsTypedEmpty() && e2.Type == fides::DataType::Int32 && e2.NumComponents == 3,
                "two empty leaves keep their own types");
    ok &= Check(!watcher.expired(), "the leaf with values keeps its owner");
    const fides::Buffer v = fides::BufferFromNode(b2, p, "values");
    ok &= Check(v.IsValid() && b2.LookupBufferLifetime(v.Data.get()) == v.Data &&
                  v.GetValue<float>(1) == 2.f,
                "the leaf with values is still recovered with its owner");
  }
  return ok;
}

int main(int, char**)
{
  bool ok = true;
  ok &= TestShapeAndBufferRoundTrip();
  ok &= TestLifetime();
  ok &= TestForeignLeaves();
  ok &= TestAssembly();
  ok &= TestRebindComponents();
  ok &= TestTypedEmptyLeaves();
  if (!ok)
  {
    std::cerr << "test-ir-builder FAILED" << std::endl;
    return 1;
  }
  std::cout << "test-ir-builder passed" << std::endl;
  return 0;
}
