//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Exercises the per-cell-type source-spec entries a shape attribute
// carries beyond values / connectivity: the "ghost-node" role, offset and
// blanked. A self-contained minimal single-hexahedron cell_grid fixture is
// written with ADIOS2, read back through Fides, and the cell_grid IR
// (docs/dev/ir.md) is inspected.

#include <fides/DataSetReader.h>
#include <fides/OutputBuilder.h>

#include <adios2.h>

#include <conduit.hpp>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{
int retVal = 0;

// FAIL takes a streaming-insertion expression (e.g. FAIL("got " << x)), so
// the argument cannot be parenthesized; suppress the resulting clang-tidy
// bugprone-macro-parentheses warning around the whole definition.
// NOLINTBEGIN(bugprone-macro-parentheses)
#define FAIL(msg)                                                 \
  do                                                              \
  {                                                               \
    std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
    retVal = 1;                                                   \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

// Per-point ghost marks for the eight hex corners: four real, four ghost.
const std::vector<std::uint8_t> kGhostMarks{ 0, 0, 0, 0, 1, 1, 1, 1 };
constexpr std::int32_t kOffset = 5;

// Writes a minimal one-hexahedron cell_grid whose shape attribute carries
// connectivity, a ghost-node array, and offset/blanked source scalars.
// The layout mirrors what the Python cell-grid generators emit.
void WriteGhostSpecFixture(const std::string& fileName, bool extraPointsBlock = false)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_WORLD);
#else
  adios2::ADIOS adios;
#endif
  auto io = adios.DeclareIO("cellgrid-ghostspec-write");
  io.SetEngine("BPFile");

  // Structural metadata (attributes).
  std::vector<std::string> cellTypes{ "vtkDGHex" };
  io.DefineAttribute<std::string>("cell_types", cellTypes.data(), cellTypes.size());
  io.DefineAttribute<std::string>("vtkDGHex/shape", "hexahedron");

  io.DefineAttribute<std::string>("shape/space", "R3");
  io.DefineAttribute<std::int32_t>("shape/components", 3);
  io.DefineAttribute<std::int32_t>("shape/is_shape", 1);

  const std::string p = "shape/vtkDGHex";
  io.DefineAttribute<std::string>(p + "/function_space", "HGRAD");
  io.DefineAttribute<std::string>(p + "/basis", "C");
  io.DefineAttribute<std::int32_t>(p + "/order", 1);
  io.DefineAttribute<std::string>(p + "/values", "coordinates/points");
  io.DefineAttribute<std::string>(p + "/connectivity", "vtkDGHex/conn");
  io.DefineAttribute<std::string>(p + "/ghost-node", "vtkDGHex/ghostnodes");
  io.DefineAttribute<std::int32_t>(p + "/offset", kOffset);
  io.DefineAttribute<std::int32_t>(p + "/blanked", 0);

  // Heavy data (local arrays, one block).
  auto points = io.DefineVariable<double>("coordinates/points", {}, {}, { 8, 3 });
  auto conn = io.DefineVariable<std::int64_t>("vtkDGHex/conn", {}, {}, { 1, 8 });
  auto ghost = io.DefineVariable<std::uint8_t>("vtkDGHex/ghostnodes", {}, {}, { 8 });

  std::vector<double> ptData{
    0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1
  };
  std::vector<std::int64_t> connData{ 0, 1, 2, 3, 4, 5, 6, 7 };

  auto writer = io.Open(fileName, adios2::Mode::Write);
  writer.BeginStep();
  writer.Put(points, ptData.data());
  if (extraPointsBlock)
  {
    // A second points block without matching connectivity / ghost blocks.
    writer.Put(points, ptData.data());
  }
  writer.Put(conn, connData.data());
  writer.Put(ghost, kGhostMarks.data());
  writer.EndStep();
  writer.Close();
}
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-cellgrid-ghostspec.json\n";
    return 1;
  }

  const std::string fileName = "cellgrid-ghostspec.bp";
  WriteGhostSpecFixture(fileName);

  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;

  auto ir = reader.ReadDataSet(paths, selections);
  const conduit::Node& root = ir->GetOutputNode();
  const conduit::Node* cg = nullptr;
  if (!root.has_child("items") || root["items"].number_of_children() != 1 ||
      !root["items"][0].has_child("partitions") ||
      root["items"][0]["partitions"].number_of_children() != 1)
  {
    FAIL("expected 1 partition");
  }
  else if (!root["items"][0]["partitions"][0].has_child("cell_grid"))
  {
    FAIL("partition 0 carries no cell_grid");
  }
  else
  {
    cg = &root["items"][0]["partitions"][0]["cell_grid"];
  }

  if (cg)
  {
    if (!cg->has_child("cell_types") || (*cg)["cell_types"].number_of_children() != 1 ||
        (*cg)["cell_types"][0]["cell_type_name"].as_string() != "vtkDGHex")
    {
      FAIL("expected the single cell type vtkDGHex");
    }

    // The shape attribute's vtkDGHex entry carries the source-spec
    // scalars and the ghost-node role next to values / connectivity.
    const conduit::Node* pct = nullptr;
    if (cg->has_child("attributes"))
    {
      const conduit::Node& attrs = (*cg)["attributes"];
      for (conduit::index_t j = 0; j < attrs.number_of_children(); ++j)
      {
        if (attrs[j]["is_shape"].to_uint8() == 1 && attrs[j].has_child("per_cell_type"))
        {
          const conduit::Node& types = attrs[j]["per_cell_type"];
          for (conduit::index_t k = 0; k < types.number_of_children(); ++k)
          {
            if (types[k]["cell_type_name"].as_string() == "vtkDGHex")
            {
              pct = &types[k];
            }
          }
        }
      }
    }
    if (!pct)
    {
      FAIL("shape attribute has no vtkDGHex per_cell_type entry");
    }
    else
    {
      // offset and blanked must come through from the source scalars.
      if (!pct->has_child("offset") || (*pct)["offset"].to_int64() != kOffset)
      {
        FAIL("per_cell_type/offset expected "
             << kOffset << ", got "
             << (pct->has_child("offset") ? (*pct)["offset"].to_int64() : -1));
      }
      if (!pct->has_child("blanked") || (*pct)["blanked"].to_uint8() != 0)
      {
        FAIL("per_cell_type/blanked expected 0");
      }

      if (!pct->has_child("roles"))
      {
        FAIL("shape/vtkDGHex carries no roles");
      }
      else
      {
        const conduit::Node& roles = (*pct)["roles"];
        if (!roles.has_child("values") || !roles.has_child("connectivity"))
        {
          FAIL("shape/vtkDGHex must carry the values and connectivity roles");
        }
        // ghost-node is an ordinary role in the IR; its buffer is the marks
        // array written above.
        if (!roles.has_child("ghost-node"))
        {
          FAIL("shape/vtkDGHex is missing the ghost-node role");
        }
        else
        {
          const conduit::Node& ghost = roles["ghost-node"];
          if (!ghost.has_child("group") || ghost["group"].as_string() != "vtkDGHex" ||
              !ghost.has_child("array_name") || ghost["array_name"].as_string() != "ghostnodes")
          {
            FAIL("ghost-node role must name its source group / array");
          }
          fides::Buffer marks = fides::BufferFromNode(*ir, ghost, "data");
          if (!marks.IsValid())
          {
            FAIL("ghost-node role has no data buffer");
          }
          else if (marks.Type != fides::DataType::UInt8)
          {
            FAIL("ghost-node data expected uint8, got "
                 << fides::ConvertDataTypeToString(marks.Type));
          }
          else if (marks.NumValues * static_cast<std::size_t>(marks.NumComponents) !=
                   kGhostMarks.size())
          {
            FAIL("ghost-node data expected " << kGhostMarks.size() << " values, got "
                                             << marks.NumValues * marks.NumComponents);
          }
          else
          {
            const std::uint8_t* got = marks.GetPointer<std::uint8_t>();
            for (std::size_t i = 0; i < kGhostMarks.size(); ++i)
            {
              if (got[i] != kGhostMarks[i])
              {
                FAIL("ghost-node[" << i << "] expected " << static_cast<int>(kGhostMarks[i])
                                   << ", got " << static_cast<int>(got[i]));
              }
            }
          }
        }
      }
    }
  }

  // Blocks are paired with partitions by position: a variable with more
  // blocks than the others must be rejected, not read misaligned.
  const std::string mismatchedName = "cellgrid-mismatched-blocks.bp";
  WriteGhostSpecFixture(mismatchedName, /*extraPointsBlock=*/true);
  try
  {
    fides::io::DataSetReader mismatchedReader(argv[1]);
    std::unordered_map<std::string, std::string> mismatchedPaths{ { "source", mismatchedName } };
    mismatchedReader.ReadDataSet(mismatchedPaths, selections);
    FAIL("mismatched block counts were not rejected");
  }
  catch (const std::exception& e)
  {
    if (std::string(e.what()).find("one block per partition") == std::string::npos)
    {
      FAIL("unexpected error for mismatched block counts: " << e.what());
    }
  }

  // BP files are directories; remove the whole tree. The error_code
  // overload keeps a failed cleanup non-fatal (and non-throwing).
  std::error_code ec;
  std::filesystem::remove_all(mismatchedName, ec);
  std::filesystem::remove_all(fileName, ec);
  if (ec)
  {
    std::cerr << "warning: failed to remove " << fileName << ": " << ec.message() << std::endl;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
