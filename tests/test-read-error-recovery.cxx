//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

// Checks that a DataSetReader stays usable after a read throws part way
// through, i.e. after some deferred ADIOS2 Get()s were already queued.
//
// The file has two blocks for the mesh variables but only one block for the
// point field, so selecting blocks {0, 1} queues deferred Gets for the mesh
// and then throws when the field's block selection is validated (before any
// Get for the field is queued). The pending mesh Gets must not outlive their
// destination buffers: the next PerformGets (here: the follow-up valid read
// of block 1) would otherwise write into freed memory. Block 0 is made large
// so its buffers are returned to the OS when freed, which turns such a stale
// write into a crash even without a memory checker.
//
// The same is checked in streaming mode, where a failed read additionally
// leaves the step open: the caller can either retry the read on that step or
// move on with PrepareNextStep().

#include <fides/DataSetReader.h>
#include <fides/OutputBuilder.h>

#include "IRTestUtils.h"

#include <adios2.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cstdint>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace
{

// Large enough (several MB per array) that the allocator hands these buffers
// straight back to the OS on free.
constexpr size_t NumPointsBlock0 = 1 << 20;
constexpr size_t NumPointsBlock1 = 3;

const std::string DataModel = R"(
{
  "read_error": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "coordinate_system": {
      "array": {
        "array_type": "basic",
        "data_source": "source",
        "variable": "points",
        "is_vector": "true"
      }
    },
    "cell_set": {
      "cell_set_type": "single_type",
      "cell_type": "triangle",
      "data_source": "source",
      "variable": "connectivity"
    },
    "fields": [
      {
        "name": "point_value",
        "association": "points",
        "array": {
          "array_type": "basic",
          "data_source": "source",
          "variable": "point_value"
        }
      }
    ]
  }
})";

// Coordinates of step s are those of step 0 shifted by s * StepOffset, so a
// read can tell which step it was served from.
constexpr double StepOffset = 100.0;

void WriteFile(const std::string& fileName, size_t numSteps)
{
#if FIDES_USE_MPI
  adios2::ADIOS adios(MPI_COMM_SELF);
#else
  adios2::ADIOS adios;
#endif
  adios2::IO io = adios.DeclareIO("writer");
  io.SetEngine("BP5");

  auto varPoints = io.DefineVariable<double>("points", {}, {}, { 1, 3 });
  auto varConn = io.DefineVariable<std::int64_t>("connectivity", {}, {}, { 3 });
  auto varField = io.DefineVariable<double>("point_value", {}, {}, { 1 });

  adios2::Engine engine = io.Open(fileName, adios2::Mode::Write);

  const std::vector<std::int64_t> conn = { 0, 1, 2 };
  for (size_t step = 0; step < numSteps; ++step)
  {
    engine.BeginStep();
    for (size_t nPts : { NumPointsBlock0, NumPointsBlock1 })
    {
      std::vector<double> points(nPts * 3);
      for (size_t i = 0; i < points.size(); ++i)
      {
        points[i] = static_cast<double>(i) + static_cast<double>(step) * StepOffset;
      }
      varPoints.SetSelection({ {}, { nPts, 3 } });
      varConn.SetSelection({ {}, { 3 } });
      engine.Put(varPoints, points.data(), adios2::Mode::Sync);
      engine.Put(varConn, conn.data(), adios2::Mode::Sync);

      // Only the first block has the point field.
      if (nPts == NumPointsBlock0)
      {
        std::vector<double> field(nPts, 1.0);
        varField.SetSelection({ {}, { nPts } });
        engine.Put(varField, field.data(), adios2::Mode::Sync);
      }
    }
    engine.EndStep();
  }

  engine.Close();
}

fides::metadata::MetaData BlockSelection(const std::vector<size_t>& blocks, bool withField)
{
  fides::metadata::MetaData selections;
  fides::metadata::Vector<size_t> blockSelection;
  blockSelection.Data = blocks;
  selections.Set(fides::keys::BLOCK_SELECTION(), blockSelection);

  fides::metadata::Vector<fides::metadata::FieldInformation> fieldSelection;
  if (withField)
  {
    fieldSelection.Data.push_back(
      fides::metadata::FieldInformation("point_value", fides::FieldAssociation::Points));
  }
  selections.Set(fides::keys::FIELDS(), fieldSelection);
  return selections;
}

// A read that fails after deferred Gets were queued.
bool FailingRead(fides::io::DataSetReader& reader,
                 const std::unordered_map<std::string, std::string>& paths)
{
  try
  {
    reader.ReadDataSet(paths, BlockSelection({ 0, 1 }, true));
  }
  catch (const std::exception&)
  {
    return true;
  }
  std::cerr << "Error: expected reading block 1 of point_value to throw" << std::endl;
  return false;
}

// The one partition of a read of one block, or nullptr when the read did not
// give exactly one.
const conduit::Node* OnlyPartition(const fides::OutputBuilder& ir)
{
  const conduit::Node& items = irtest::Items(ir);
  if (items.number_of_children() != 1 || irtest::NumberOfPartitions(items[0]) != 1)
  {
    return nullptr;
  }
  return &irtest::Partitions(items[0])[0];
}

// A valid read of the small block only, so none of the large buffers
// released by a failed read get reused. Checks the data is that of \c step.
bool ReadSmallBlock(fides::io::DataSetReader& reader,
                    const std::unordered_map<std::string, std::string>& paths,
                    size_t step)
{
  auto ir = reader.ReadDataSet(paths, BlockSelection({ 1 }, false));
  const conduit::Node* grid = ir ? OnlyPartition(*ir) : nullptr;
  if (!grid || irtest::NumberOfPoints(*ir, *grid) != NumPointsBlock1 ||
      irtest::NumberOfCells(*ir, *grid) != 1)
  {
    std::cerr << "Error: unexpected output for block 1" << std::endl;
    return false;
  }
  const std::vector<double> points = irtest::Points(*ir, *grid);
  if (points.size() != NumPointsBlock1 * 3)
  {
    std::cerr << "Error: unexpected number of coordinates for block 1" << std::endl;
    return false;
  }
  const double offset = static_cast<double>(step) * StepOffset;
  const double pt[3] = { points[6], points[7], points[8] };
  if (pt[0] != 6.0 + offset || pt[1] != 7.0 + offset || pt[2] != 8.0 + offset)
  {
    std::cerr << "Error: unexpected coordinates for block 1 of step " << step << ": " << pt[0]
              << " " << pt[1] << " " << pt[2] << std::endl;
    return false;
  }
  return true;
}

// One failed read followed by valid reads, all on the same reader.
bool FailAndRecover(fides::io::DataSetReader& reader,
                    const std::unordered_map<std::string, std::string>& paths)
{
  // 1. A read that fails after deferred Gets were queued.
  if (!FailingRead(reader, paths))
  {
    return false;
  }

  // 2. A valid read afterwards must work.
  if (!ReadSmallBlock(reader, paths, 0))
  {
    return false;
  }

  // 3. A valid read with the field (block 0 only) also works.
  auto ir = reader.ReadDataSet(paths, BlockSelection({ 0 }, true));
  const conduit::Node* grid = ir ? OnlyPartition(*ir) : nullptr;
  const conduit::Node* field = grid ? irtest::FindField(*grid, "point_value", "points") : nullptr;
  const fides::Buffer values =
    field ? fides::BufferFromNode(*ir, *field, "values") : fides::Buffer();
  if (!values.IsValid() || values.NumValues != NumPointsBlock0 || values.NumComponents != 1 ||
      values.Type != fides::DataType::Float64 ||
      values.GetValue<double>(NumPointsBlock0 - 1) != 1.0)
  {
    std::cerr << "Error: unexpected point_value for block 0" << std::endl;
    return false;
  }
  return true;
}

bool ExpectStep(fides::io::DataSetReader& reader,
                const std::unordered_map<std::string, std::string>& paths,
                fides::StepStatus expected)
{
  if (reader.PrepareNextStep(paths) != expected)
  {
    std::cerr << "Error: unexpected status from PrepareNextStep" << std::endl;
    return false;
  }
  return true;
}

// In streaming mode a failed read leaves the step open. The caller can retry
// the read on the same step, or give up on the step and move to the next one.
bool RunStreaming(const std::string& fileName)
{
  fides::io::DataSetReader reader(
    DataModel, fides::io::DataSetReader::DataModelInput::JSONString, true);
  const std::unordered_map<std::string, std::string> paths{ { "source", fileName } };

  // Step 0: fail, then retry successfully on the same step.
  if (!ExpectStep(reader, paths, fides::StepStatus::OK))
  {
    return false;
  }
  reader.ReadMetaData(paths);
  if (!FailingRead(reader, paths) || !ReadSmallBlock(reader, paths, 0))
  {
    return false;
  }

  // Step 1: fail (twice, the step stays open in between) and move on without
  // a successful read.
  if (!ExpectStep(reader, paths, fides::StepStatus::OK) || !FailingRead(reader, paths) ||
      !FailingRead(reader, paths))
  {
    return false;
  }

  // Step 2: the abandoned step was ended, so this is the next one.
  if (!ExpectStep(reader, paths, fides::StepStatus::OK) || !ReadSmallBlock(reader, paths, 2))
  {
    return false;
  }

  // A failed read on the last step does not get in the way of reaching the
  // end of the stream either.
  return ExpectStep(reader, paths, fides::StepStatus::OK) && FailingRead(reader, paths) &&
    ExpectStep(reader, paths, fides::StepStatus::EndOfStream);
}

int Run(const std::string& fileName, const std::string& streamingFileName)
{
  std::filesystem::remove_all(fileName);
  WriteFile(fileName, 1);
  std::filesystem::remove_all(streamingFileName);
  WriteFile(streamingFileName, 4);

  if (!RunStreaming(streamingFileName))
  {
    return 1;
  }

  fides::io::DataSetReader reader(DataModel, fides::io::DataSetReader::DataModelInput::JSONString);
  const std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  reader.ReadMetaData(paths);

  // Whether a write into freed memory crashes depends on what the allocator
  // did with it, so repeat the cycle to make a regression fail reliably.
  for (int i = 0; i < 10; ++i)
  {
    if (!FailAndRecover(reader, paths))
    {
      return 1;
    }
  }
  // The reader (and its ADIOS2 engine) is destroyed on return; this must not
  // touch memory released by the failed reads either.
  return 0;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  const std::string fileName = "read-error-recovery.bp";
  const std::string streamingFileName = "read-error-recovery-streaming.bp";
  int retVal = 1;
  try
  {
    retVal = Run(fileName, streamingFileName);
  }
  catch (const std::exception& e)
  {
    std::cerr << "Unexpected exception: " << e.what() << std::endl;
    retVal = 1;
  }
  // The readers are gone by now; don't leave the generated files behind.
  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);
  std::filesystem::remove_all(streamingFileName, ec);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  if (retVal == 0)
  {
    std::cout << "Test passed" << std::endl;
  }
  return retVal;
}
