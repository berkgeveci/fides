//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

// Test that MPI type validation in FidesWriter correctly detects when
// non-empty ranks disagree on CoordType/CellType, even when empty ranks
// are present. Requires 3 MPI ranks.

#include <fides/internal/FidesWriter.h>
#include <fides/internal/PartitionInfo.h>

#include <mpi.h>

#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{

fides::PartitionInfo MakeUniformPartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Uniform;
  p.Cells = fides::PartitionInfo::CellType::Structured;
  p.Dims[0] = 3;
  p.Dims[1] = 2;
  p.Dims[2] = 2;
  p.Origin[0] = 0.0;
  p.Origin[1] = 0.0;
  p.Origin[2] = 0.0;
  p.Spacing[0] = 1.0;
  p.Spacing[1] = 1.0;
  p.Spacing[2] = 1.0;
  return p;
}

fides::PartitionInfo MakeUnstructuredSinglePartition()
{
  fides::PartitionInfo p;
  p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
  p.Cells = fides::PartitionInfo::CellType::SingleType;

  const size_t nPts = 4;
  auto coords = fides::AllocateRawArray<float>(nPts, 3);
  float* c = coords.GetWritePointer<float>();
  c[0] = 0.f;
  c[1] = 0.f;
  c[2] = 0.f;
  c[3] = 1.f;
  c[4] = 0.f;
  c[5] = 0.f;
  c[6] = 0.f;
  c[7] = 1.f;
  c[8] = 0.f;
  c[9] = 1.f;
  c[10] = 1.f;
  c[11] = 0.f;
  p.ExplicitCoords = coords;

  p.SingleCellShape = fides::CellShape::Triangle;
  p.VertsPerCell = 3;

  auto conn = fides::AllocateRawArray<int64_t>(6);
  int64_t* cp = conn.GetWritePointer<int64_t>();
  cp[0] = 0;
  cp[1] = 1;
  cp[2] = 2;
  cp[3] = 1;
  cp[4] = 3;
  cp[5] = 2;
  p.SingleTypeConnectivity = conn;

  return p;
}

// ---------------------------------------------------------------------------
// Test: 3 ranks — rank 0 writes uniform, rank 1 writes unstructured
// (different CoordType), rank 2 is empty. The writer must detect the
// coord/cell type mismatch and throw, even though the empty rank's
// sentinel could mask the disagreement.
// ---------------------------------------------------------------------------
bool TestMismatchedTypesWithEmptyRank()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size < 3)
  {
    if (rank == 0)
    {
      std::cerr << "TestMismatchedTypesWithEmptyRank requires at least 3 MPI ranks" << std::endl;
    }
    return false;
  }

  std::string filename = "test-mpi-type-validation-mismatch.bp";
  if (rank == 0)
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  // Use a unique_ptr so we can intentionally leak the writer on failure.
  // When the bug is present, Write() leaves ADIOS in an inconsistent state
  // across ranks (different variables defined). The destructor would call
  // EndStep()/Close() which are MPI collectives and deadlock. Leaking the
  // writer avoids that hang.
  auto writer = std::make_unique<fides::FidesWriter>(filename, MPI_COMM_WORLD);

  std::vector<fides::PartitionInfo> partitions;
  if (rank == 0)
  {
    // Uniform/Structured
    partitions.push_back(MakeUniformPartition());
  }
  else if (rank == 1)
  {
    // Explicit/SingleType — different CoordType and CellType than rank 0
    partitions.push_back(MakeUnstructuredSinglePartition());
  }
  // rank >= 2: empty partition vector

  writer->BeginStep();

  bool threwException = false;
  try
  {
    writer->Write(partitions);
  }
  catch (const std::runtime_error& e)
  {
    threwException = true;
    if (rank == 0)
    {
      std::cout << "  Caught expected exception: " << e.what() << std::endl;
    }
  }

  if (!threwException)
  {
    // Leak the writer to prevent its destructor from calling EndStep/Close,
    // which would deadlock due to inconsistent ADIOS state across ranks.
    // Discarding release()'s return value is the whole point here.
    // NOLINTNEXTLINE(bugprone-unused-return-value)
    (void)writer.release();

    if (rank == 0)
    {
      std::cerr << "FAIL: Write() should have thrown because rank 0 (uniform) "
                   "and rank 1 (unstructured) have different CoordType/CellType, "
                   "but no exception was raised."
                << std::endl;
    }
    return false;
  }

  if (rank == 0)
  {
    std::cout << "TestMismatchedTypesWithEmptyRank passed" << std::endl;
  }
  return true;
}

// ---------------------------------------------------------------------------
// Sanity check: 3 ranks where 2 non-empty ranks agree and 1 is empty.
// This must NOT throw — verifies the fix doesn't break the valid case.
// ---------------------------------------------------------------------------
bool TestMatchingTypesWithEmptyRank()
{
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (size < 3)
  {
    if (rank == 0)
    {
      std::cerr << "TestMatchingTypesWithEmptyRank requires at least 3 MPI ranks" << std::endl;
    }
    return false;
  }

  std::string filename = "test-mpi-type-validation-matching.bp";
  if (rank == 0)
  {
    std::error_code ec;
    std::filesystem::remove_all(filename, ec);
  }
  MPI_Barrier(MPI_COMM_WORLD);

  fides::FidesWriter writer(filename, MPI_COMM_WORLD);

  std::vector<fides::PartitionInfo> partitions;
  if (rank == 0 || rank == 1)
  {
    // Both non-empty ranks use the same type
    partitions.push_back(MakeUniformPartition());
  }
  // rank >= 2: empty

  writer.BeginStep();

  bool threwException = false;
  try
  {
    writer.Write(partitions);
  }
  catch (const std::runtime_error& e)
  {
    threwException = true;
    if (rank == 0)
    {
      std::cerr << "FAIL: Unexpected exception: " << e.what() << std::endl;
    }
  }

  if (threwException)
  {
    if (rank == 0)
    {
      std::cerr << "FAIL: Write() should NOT have thrown — all non-empty ranks "
                   "have the same CoordType/CellType."
                << std::endl;
    }
    return false;
  }

  writer.EndStep();
  writer.Close();

  if (rank == 0)
  {
    std::cout << "TestMatchingTypesWithEmptyRank passed" << std::endl;
  }
  return true;
}

} // namespace

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);

  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  bool result = TestMismatchedTypesWithEmptyRank();
  MPI_Barrier(MPI_COMM_WORLD);
  result = TestMatchingTypesWithEmptyRank() && result;

  if (rank == 0)
  {
    if (result)
    {
      std::cout << "All MPI type validation tests passed." << std::endl;
    }
    else
    {
      std::cerr << "Some MPI type validation tests FAILED." << std::endl;
    }
  }

  MPI_Finalize();
  return result ? 0 : 1;
}
