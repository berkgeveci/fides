//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Exercises the vtkDGCell source-spec fields that the shape attribute
// drives beyond connectivity: NodalGhostMarks (the "ghost-node" role),
// Offset, and Blanked. A self-contained minimal single-hexahedron
// cell_grid fixture is written with ADIOS2, read back through Fides, and
// the resulting vtkDGCell::GetCellSpec() is inspected.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <adios2.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDGCell.h>
#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkStringToken.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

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
    std::cerr << "Usage: " << argv[0] << " /path/to/test-vtk-cellgrid-ghostspec.json\n";
    return 1;
  }

  const std::string fileName = "cellgrid-ghostspec.bp";
  WriteGhostSpecFixture(fileName);

  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;

  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);
  if (!output || output->GetNumberOfPartitions() != 1)
  {
    FAIL("expected 1 partition");
  }
  else if (auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0)))
  {
    auto* dgCell = vtkDGCell::SafeDownCast(cg->GetCellType(vtkStringToken("vtkDGHex")));
    if (!dgCell)
    {
      FAIL("vtkDGHex metadata missing or not a vtkDGCell");
    }
    else
    {
      const auto& spec = dgCell->GetCellSpec();

      // Offset and Blanked must round-trip from the shape attribute's
      // source scalars.
      if (spec.Offset != kOffset)
      {
        FAIL("CellSpec.Offset expected " << kOffset << ", got " << spec.Offset);
      }
      if (spec.Blanked)
      {
        FAIL("CellSpec.Blanked expected false");
      }

      // NodalGhostMarks must be populated from the "ghost-node" role.
      auto* ghostArr = spec.NodalGhostMarks;
      if (!ghostArr)
      {
        FAIL("CellSpec.NodalGhostMarks was not set from the ghost-node role");
      }
      else if (static_cast<std::size_t>(ghostArr->GetNumberOfTuples()) != kGhostMarks.size())
      {
        FAIL("NodalGhostMarks expected " << kGhostMarks.size() << " tuples, got "
                                         << ghostArr->GetNumberOfTuples());
      }
      else
      {
        for (std::size_t i = 0; i < kGhostMarks.size(); ++i)
        {
          auto got =
            static_cast<std::uint8_t>(ghostArr->GetComponent(static_cast<vtkIdType>(i), 0));
          if (got != kGhostMarks[i])
          {
            FAIL("NodalGhostMarks[" << i << "] expected " << static_cast<int>(kGhostMarks[i])
                                    << ", got " << static_cast<int>(got));
          }
        }
      }

      // The ghost-node array is a source field, not a canonical attribute
      // role, so it must NOT appear in the shape attribute's ArraysByRole.
      auto* shapeAttr = cg->GetShapeAttribute();
      if (shapeAttr)
      {
        auto info = shapeAttr->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
        if (info.ArraysByRole.find(vtkStringToken("ghost-node")) != info.ArraysByRole.end())
        {
          FAIL("ghost-node leaked into the shape attribute's ArraysByRole");
        }
      }
    }
  }
  else
  {
    FAIL("partition 0 is not a vtkCellGrid");
  }

  // Blocks are paired with partitions by position: a variable with more
  // blocks than the others must be rejected, not read misaligned.
  const std::string mismatchedName = "cellgrid-mismatched-blocks.bp";
  WriteGhostSpecFixture(mismatchedName, /*extraPointsBlock=*/true);
  try
  {
    fides::io::DataSetReader mismatchedReader(argv[1]);
    std::unordered_map<std::string, std::string> mismatchedPaths{ { "source", mismatchedName } };
    mismatchedReader.ReadDataSet(mismatchedPaths, selections, fides::DataSetType::VTK);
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
