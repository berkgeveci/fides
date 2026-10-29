//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// The IR decoding helpers of fides/IRDecode.h, which every consumer of the
// IR (writer, Viskores adapter, VTK's IO/Fides) uses to read its leaves:
// layouts (strided, offset, byte-swapped), element type checks, and error
// messages that name the Conduit path of the offending node.

#include <fides/IRDecode.h>
#include <fides/OutputBuilder.h>

#include "TestUtilities.h"

#include <conduit.hpp>

#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using fides_test::Check;
using fides_test::WrapVec;

namespace
{

/// The message of the std::runtime_error \c f throws, or "" when it throws
/// nothing.
template <typename F>
std::string ErrorOf(F&& f)
{
  try
  {
    f();
  }
  catch (const std::runtime_error& e)
  {
    return e.what();
  }
  return std::string();
}

bool Contains(const std::string& s, const std::string& part)
{
  return s.find(part) != std::string::npos;
}

bool TestTriples()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& cs = builder.AddPartition(builder.AddItem())["coordinate_system"];

  std::vector<int64_t> dims = { 3, -1, 2, -1, 2, -1 };
  cs["dims"].set_external(conduit::DataType::int64(3, 0, 2 * sizeof(int64_t)),
                          static_cast<void*>(dims.data()));
  int64_t d[3];
  fides::ReadInt64Triple(cs["dims"], d);
  ok &= Check(d[0] == 3 && d[1] == 2 && d[2] == 2, "strided int64 triple");

  std::vector<double> origin = { -9.0, 10.0, -9.0, 20.0, -9.0, 30.0 };
  cs["origin"].set_external(conduit::DataType::float64(3, sizeof(double), 2 * sizeof(double)),
                            static_cast<void*>(origin.data()));
  double o[3];
  fides::ReadFloat64Triple(cs["origin"], o);
  ok &= Check(o[0] == 10.0 && o[1] == 20.0 && o[2] == 30.0, "strided float64 triple with offset");

  cs["spacing"].set(std::vector<double>{ 0.5, 1.0, 2.0 });
  if (conduit::Endianness::machine_is_little_endian())
  {
    cs["spacing"].endian_swap_to_big();
  }
  else
  {
    cs["spacing"].endian_swap_to_little();
  }
  double s[3];
  fides::ReadFloat64Triple(cs["spacing"], s);
  ok &= Check(s[0] == 0.5 && s[1] == 1.0 && s[2] == 2.0, "byte-swapped float64 triple");

  // Wrong element type and too few elements, with the node's path.
  cs["dims32"].set(std::vector<int32_t>{ 3, 2, 2 });
  const std::string wrongType = ErrorOf([&] { fides::ReadInt64Triple(cs["dims32"], d); });
  ok &= Check(Contains(wrongType, "items/[0]/partitions/[0]/coordinate_system/dims32") &&
                Contains(wrongType, "int64 triple") && Contains(wrongType, "int32"),
              "wrong element type names the path and the type: " + wrongType);
  cs["short"].set(std::vector<double>{ 1.0, 2.0 });
  const std::string tooShort = ErrorOf([&] { fides::ReadFloat64Triple(cs["short"], o); });
  ok &= Check(Contains(tooShort, "coordinate_system/short") && Contains(tooShort, "[2]"),
              "too few elements names the path and the count: " + tooShort);
  return ok;
}

bool TestChildrenAndBuffers()
{
  bool ok = true;
  fides::OutputBuilder builder;
  conduit::Node& part = builder.AddPartition(builder.AddItem());
  conduit::Node& cells = part["cell_set"];
  cells["type"] = "single_type";

  const std::string missing = ErrorOf([&] { fides::RequireChild(cells, "shape"); });
  ok &=
    Check(Contains(missing, "items/[0]/partitions/[0]/cell_set") && Contains(missing, "'shape'"),
          "missing child names the parent's path and the key: " + missing);
  ok &= Check(fides::RequireChild(cells, "type").as_string() == "single_type",
              "present child is returned");

  int64_t start[3] = { -1, -1, -1 };
  fides::ReadCellSetStart(cells, start);
  ok &= Check(start[0] == 0 && start[1] == 0 && start[2] == 0, "absent start is 0 0 0");
  const int64_t s[3] = { 4, 5, 6 };
  cells["start"].set(s, 3);
  fides::ReadCellSetStart(cells, start);
  ok &= Check(start[0] == 4 && start[1] == 5 && start[2] == 6, "start is read");

  // Connectivity as [cells, vertices per cell] tuples comes back flat.
  builder.BindBuffer(cells, "connectivity", WrapVec(std::vector<int64_t>{ 0, 1, 2, 1, 3, 2 }, 3));
  fides::Buffer tuples = fides::BufferFromNode(builder, cells, "connectivity");
  ok &= Check(tuples.NumValues == 2 && tuples.NumComponents == 3, "tuple-shaped connectivity");
  fides::Buffer flat = fides::FlatBufferFromNode(builder, cells, "connectivity");
  ok &= Check(flat.NumValues == 6 && flat.NumComponents == 1 &&
                flat.GetPointer<int64_t>() == tuples.GetPointer<int64_t>(),
              "FlatBufferFromNode flattens without copying");
  ok &= Check(!fides::FlatBufferFromNode(builder, cells, "absent").IsValid(),
              "FlatBufferFromNode of an absent leaf is invalid");

  ok &= Check(fides::RequireBuffer(builder, cells, "connectivity").IsValid(),
              "RequireBuffer of a bound leaf");
  const std::string absent = ErrorOf([&] { fides::RequireBuffer(builder, cells, "offsets"); });
  ok &= Check(Contains(absent, "cell_set") && Contains(absent, "'offsets'"),
              "RequireBuffer of an absent leaf: " + absent);
  // A typed zero-length leaf is present: RequireBuffer returns it as a
  // typed empty Buffer, whether the node owns it or BindBuffer made it.
  cells["empty"].set(std::vector<double>{});
  fides::Buffer empty;
  const std::string emptyError =
    ErrorOf([&] { empty = fides::RequireBuffer(builder, cells, "empty"); });
  ok &= Check(emptyError.empty() && empty.IsTypedEmpty() && !empty.IsValid() &&
                empty.Type == fides::DataType::Float64 && empty.NumComponents == 1,
              "RequireBuffer of a node-owned empty leaf is typed empty: " + emptyError);
  builder.BindBuffer(cells, "empty_tuples", fides::Buffer(nullptr, 0, 4, fides::DataType::Int32));
  fides::Buffer emptyTuples = fides::RequireBuffer(builder, cells, "empty_tuples");
  ok &= Check(emptyTuples.IsTypedEmpty() && emptyTuples.Type == fides::DataType::Int32 &&
                emptyTuples.NumComponents == 4 && emptyTuples.Data == nullptr,
              "RequireBuffer of a bound empty leaf keeps its type and components");
  fides::Buffer flatEmpty = fides::FlatBufferFromNode(builder, cells, "empty_tuples");
  ok &= Check(flatEmpty.IsTypedEmpty() && flatEmpty.Type == fides::DataType::Int32 &&
                flatEmpty.NumComponents == 1 && flatEmpty.NumValues == 0,
              "FlatBufferFromNode of an empty leaf is a typed empty stream");
  ok &= Check(!fides::FlatBufferFromNode(builder, cells, "absent").HasType(),
              "FlatBufferFromNode of an absent leaf has no type");
  cells["novalue"];
  const std::string noValue = ErrorOf([&] { fides::RequireBuffer(builder, cells, "novalue"); });
  ok &= Check(Contains(noValue, "cell_set/novalue") && Contains(noValue, "numeric array"),
              "RequireBuffer of a node without a value: " + noValue);

  ok &= Check(fides::IsCustomType("fides/xgc") && fides::IsCustomType("acme/thing") &&
                !fides::IsCustomType("uniform") && !fides::IsCustomType("explicit"),
              "IsCustomType");
  return ok;
}

} // anonymous namespace

int main(int, char**)
{
  bool ok = true;
  ok &= TestTriples();
  ok &= TestChildrenAndBuffers();
  std::cout << (ok ? "test-ir-decode passed" : "test-ir-decode FAILED") << std::endl;
  return ok ? 0 : 1;
}
