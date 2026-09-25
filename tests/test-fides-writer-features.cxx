//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//============================================================================

// Tests for FidesWriter features: SetEngineParameters, SetAdiosConfigFile,
// SetCurrentTime, and mixed partition type validation.

#include <fides/internal/FidesWriter.h>
#include <fides/internal/PartitionInfo.h>

#include <adios2.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

namespace
{

// ---------------------------------------------------------------------------
// Partition builders (reused across tests)
// ---------------------------------------------------------------------------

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

  const size_t nPts = 3 * 2 * 2;
  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  for (size_t i = 0; i < nPts; i++)
  {
    fd[i] = static_cast<float>(i);
  }
  fides::FieldInfo fi;
  fi.Name = "temperature";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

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

  auto fieldData = fides::AllocateRawArray<float>(nPts);
  float* fd = fieldData.GetWritePointer<float>();
  fd[0] = 10.f;
  fd[1] = 20.f;
  fd[2] = 30.f;
  fd[3] = 40.f;
  fides::FieldInfo fi;
  fi.Name = "pressure";
  fi.Association = fides::FieldAssociation::Points;
  fi.Data = fieldData;
  p.Fields.push_back(fi);

  return p;
}

// ---------------------------------------------------------------------------
// 2d.4 — SetEngineParameters and SetAdiosConfigFile
// ---------------------------------------------------------------------------

int TestSetEngineParameters()
{
  const std::string fname = "test-fw-engine-params.bp";

  // Write with engine parameters set
  {
    fides::FidesWriter writer(fname);
    std::map<std::string, std::string> params;
    params["NumAggregators"] = "1";
    writer.SetEngineParameters(params);

    auto p = MakeUniformPartition();
    writer.BeginStep();
    writer.Write({ p });
    writer.EndStep();
    writer.Close();
  }

  // Read back and verify the file was written successfully
  {
#if FIDES_USE_MPI
    adios2::ADIOS adios(MPI_COMM_WORLD);
#else
    adios2::ADIOS adios;
#endif
    auto io = adios.DeclareIO("read-engine-params");
    auto engine = io.Open(fname, adios2::Mode::Read);
    engine.BeginStep();

    auto modelAttr = io.InquireAttribute<std::string>("Fides_Data_Model");
    if (!modelAttr)
    {
      std::cerr << "FAIL TestSetEngineParameters: Fides_Data_Model attribute not found\n";
      engine.EndStep();
      engine.Close();
      return 1;
    }

    engine.EndStep();
    engine.Close();
  }

  // Verify SetEngineParameters throws after engine is open
  {
    fides::FidesWriter writer("test-fw-engine-params-late.bp");
    auto p = MakeUniformPartition();
    writer.BeginStep();
    try
    {
      std::map<std::string, std::string> params;
      params["NumAggregators"] = "1";
      writer.SetEngineParameters(params);
      std::cerr << "FAIL TestSetEngineParameters: expected logic_error for late call\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::logic_error&)
    {
      // expected
    }
  }

  // Verify SetAdiosConfigFile throws after engine is open
  {
    fides::FidesWriter writer("test-fw-config-file-late.bp");
    auto p = MakeUniformPartition();
    writer.BeginStep();
    try
    {
      writer.SetAdiosConfigFile("nonexistent.xml");
      std::cerr
        << "FAIL TestSetEngineParameters: expected logic_error for late SetAdiosConfigFile\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::logic_error&)
    {
      // expected
    }
  }

  // Verify that calling both SetAdiosConfigFile and SetEngineParameters does
  // not throw — they are additive, not mutually exclusive.
  // (We don't actually open the engine with a config file here since we'd
  // need a valid XML file; we just verify both setters can be called.)
  {
    fides::FidesWriter writer("test-fw-both-config.bp");
    std::map<std::string, std::string> params;
    params["NumAggregators"] = "1";
    writer.SetEngineParameters(params);
    writer.SetAdiosConfigFile("some-config.xml");
    // No throw means success — both can be set before the engine opens.
  }

  std::cout << "PASS TestSetEngineParameters\n";
  return 0;
}

// ---------------------------------------------------------------------------
// 2e.4 — SetCurrentTime: write 3 steps with times 0.0, 0.5, 1.0; read back
// ---------------------------------------------------------------------------

int TestSetCurrentTime()
{
  const std::string fname = "test-fw-time.bp";
  const double times[3] = { 0.0, 0.5, 1.0 };

  // Write 3 steps with different time values
  {
    fides::FidesWriter writer(fname);

    for (int step = 0; step < 3; ++step)
    {
      auto p = MakeUniformPartition();
      // Scale field data by step so each step is distinguishable
      float* fd = p.Fields[0].Data.GetWritePointer<float>();
      for (size_t i = 0; i < p.NumberOfPoints(); ++i)
      {
        fd[i] = static_cast<float>(i) * (step + 1);
      }

      writer.SetCurrentTime(times[step]);
      writer.BeginStep();
      writer.Write({ p });
      writer.EndStep();
    }
    writer.Close();
  }

  // Read back and verify time values
  {
#if FIDES_USE_MPI
    adios2::ADIOS adios(MPI_COMM_WORLD);
#else
    adios2::ADIOS adios;
#endif
    auto io = adios.DeclareIO("read-time");
    auto engine = io.Open(fname, adios2::Mode::Read);

    for (int step = 0; step < 3; ++step)
    {
      auto status = engine.BeginStep();
      if (status != adios2::StepStatus::OK)
      {
        std::cerr << "FAIL TestSetCurrentTime: could not read step " << step << "\n";
        engine.Close();
        return 1;
      }

      auto timeVar = io.InquireVariable<double>("time");
      if (!timeVar)
      {
        std::cerr << "FAIL TestSetCurrentTime: 'time' variable not found at step " << step << "\n";
        engine.EndStep();
        engine.Close();
        return 1;
      }

      double readTime = 0.0;
      engine.Get(timeVar, readTime);
      engine.PerformGets();

      if (std::fabs(readTime - times[step]) > 1e-12)
      {
        std::cerr << "FAIL TestSetCurrentTime: step " << step << " expected time " << times[step]
                  << ", got " << readTime << "\n";
        engine.EndStep();
        engine.Close();
        return 1;
      }

      engine.EndStep();
    }

    engine.Close();
  }

  // Verify the schema contains step_variable pointing to "time"
  {
    auto p = MakeUniformPartition();
    // Simulate the schema generation path by writing with time set.
    // The schema is embedded in the BP file; read it from the file we already wrote.
#if FIDES_USE_MPI
    adios2::ADIOS adios(MPI_COMM_WORLD);
#else
    adios2::ADIOS adios;
#endif
    auto io = adios.DeclareIO("read-schema-time");
    auto engine = io.Open(fname, adios2::Mode::Read);
    engine.BeginStep();

    auto schemaAttr = io.InquireAttribute<std::string>("fides/schema");
    if (!schemaAttr)
    {
      std::cerr << "FAIL TestSetCurrentTime: fides/schema attribute not found\n";
      engine.EndStep();
      engine.Close();
      return 1;
    }

    std::string schema = schemaAttr.Data()[0];
    if (schema.find("step_variable") == std::string::npos)
    {
      std::cerr << "FAIL TestSetCurrentTime: schema missing 'step_variable'\n";
      std::cerr << "Schema:\n" << schema << "\n";
      engine.EndStep();
      engine.Close();
      return 1;
    }
    if (schema.find("\"time\"") == std::string::npos)
    {
      std::cerr << "FAIL TestSetCurrentTime: schema missing '\"time\"' variable reference\n";
      std::cerr << "Schema:\n" << schema << "\n";
      engine.EndStep();
      engine.Close();
      return 1;
    }

    engine.EndStep();
    engine.Close();
  }

  std::cout << "PASS TestSetCurrentTime\n";
  return 0;
}

// ---------------------------------------------------------------------------
// 2f.3 — Mixed partition type validation
// ---------------------------------------------------------------------------

int TestMixedPartitionTypeError()
{
  // Attempt to write two partitions with different CoordType/CellType
  const std::string fname = "test-fw-mixed-types.bp";
  auto uniform = MakeUniformPartition();
  auto unstructured = MakeUnstructuredSinglePartition();

  try
  {
    fides::FidesWriter writer(fname);
    writer.BeginStep();
    writer.Write({ uniform, unstructured });
    writer.EndStep();
    writer.Close();
    std::cerr << "FAIL TestMixedPartitionTypeError: expected runtime_error, got none\n";
    return 1;
  }
  catch (const std::runtime_error& e)
  {
    std::string msg = e.what();
    if (msg.find("same CoordType and CellType") == std::string::npos)
    {
      std::cerr << "FAIL TestMixedPartitionTypeError: unexpected error message: " << msg << "\n";
      return 1;
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "FAIL TestMixedPartitionTypeError: expected runtime_error, got: " << e.what()
              << "\n";
    return 1;
  }

  // Verify that two partitions of the same type succeed
  {
    auto p1 = MakeUniformPartition();
    auto p2 = MakeUniformPartition();
    try
    {
      fides::FidesWriter writer("test-fw-same-types.bp");
      writer.BeginStep();
      writer.Write({ p1, p2 });
      writer.EndStep();
      writer.Close();
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL TestMixedPartitionTypeError(same-types): unexpected exception: "
                << e.what() << "\n";
      return 1;
    }
  }

  std::cout << "PASS TestMixedPartitionTypeError\n";
  return 0;
}

// ---------------------------------------------------------------------------
// 2g.3 — Malformed PartitionInfo validation before ADIOS operations
// ---------------------------------------------------------------------------

int TestMalformedPartitionInfo()
{
  // Uniform with zero dims — should throw before any ADIOS write
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Uniform;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    // Dims are all 0 by default

    try
    {
      fides::FidesWriter writer("test-fw-malformed-uniform.bp");
      writer.BeginStep();
      writer.Write({ p });
      std::cerr << "FAIL TestMalformedPartitionInfo(uniform-zero-dims): expected exception\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::runtime_error&)
    {
      // expected — validation caught it before ADIOS ops
    }
  }

  // SingleType with coords but VertsPerCell == 0
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::SingleType;
    auto coords = fides::AllocateRawArray<float>(4, 3);
    p.ExplicitCoords = coords;
    auto conn = fides::AllocateRawArray<int64_t>(6);
    p.SingleTypeConnectivity = conn;
    p.VertsPerCell = 0;

    try
    {
      fides::FidesWriter writer("test-fw-malformed-single.bp");
      writer.BeginStep();
      writer.Write({ p });
      std::cerr << "FAIL TestMalformedPartitionInfo(single-zero-vpc): expected exception\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::runtime_error&)
    {
      // expected
    }
  }

  // Explicit cells with missing connectivity
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Explicit;
    p.Cells = fides::PartitionInfo::CellType::Explicit;
    auto coords = fides::AllocateRawArray<float>(5, 3);
    p.ExplicitCoords = coords;
    auto cellTypes = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitCellTypes = cellTypes;
    auto numVerts = fides::AllocateRawArray<int32_t>(2);
    p.ExplicitNumVerts = numVerts;
    // ExplicitConnectivity is empty

    try
    {
      fides::FidesWriter writer("test-fw-malformed-explicit.bp");
      writer.BeginStep();
      writer.Write({ p });
      std::cerr << "FAIL TestMalformedPartitionInfo(explicit-no-conn): expected exception\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::runtime_error&)
    {
      // expected
    }
  }

  // Rectilinear with missing Y coords
  {
    fides::PartitionInfo p;
    p.Coordinates = fides::PartitionInfo::CoordType::Rectilinear;
    p.Cells = fides::PartitionInfo::CellType::Structured;
    auto xc = fides::AllocateRawArray<float>(3);
    p.XCoords = xc;
    // YCoords and ZCoords are empty

    try
    {
      fides::FidesWriter writer("test-fw-malformed-rect.bp");
      writer.BeginStep();
      writer.Write({ p });
      std::cerr << "FAIL TestMalformedPartitionInfo(rect-missing-coords): expected exception\n";
      return 1;
    }
    // Empty body is intentional — catching the expected exception is the
    // success path for this test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::runtime_error&)
    {
      // expected
    }
  }

  std::cout << "PASS TestMalformedPartitionInfo\n";
  return 0;
}

// ---------------------------------------------------------------------------
// Step lifecycle error cases
// ---------------------------------------------------------------------------

int TestStepLifecycleErrors()
{
  const std::string fname = "test-fw-lifecycle-errors.bp";
  std::vector<fides::PartitionInfo> partitions;
  partitions.push_back(MakeUniformPartition());

  // Case 1: Write() before BeginStep() must throw std::logic_error.
  {
    fides::FidesWriter writer(fname);
    try
    {
      writer.Write(partitions);
      std::cerr << "FAIL TestStepLifecycleErrors(write-before-begin): expected logic_error\n";
      return 1;
    }
    // Empty body is intentional — this is the success path; without this catch,
    // the logic_error would fall through to the std::exception handler below
    // and incorrectly fail the test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::logic_error&)
    {
      // expected
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL TestStepLifecycleErrors(write-before-begin): unexpected exception: "
                << e.what() << "\n";
      return 1;
    }
  }
  std::remove(fname.c_str());

  // Case 2: Close() with a step still open must throw std::logic_error.
  {
    fides::FidesWriter writer(fname);
    writer.BeginStep();
    writer.Write(partitions);
    try
    {
      writer.Close();
      std::cerr << "FAIL TestStepLifecycleErrors(close-with-step-open): expected logic_error\n";
      return 1;
    }
    // Empty body is intentional — this is the success path; without this catch,
    // the logic_error would fall through to the std::exception handler below
    // and incorrectly fail the test.
    // NOLINTNEXTLINE(bugprone-empty-catch)
    catch (const std::logic_error&)
    {
      // expected
    }
    catch (const std::exception& e)
    {
      std::cerr << "FAIL TestStepLifecycleErrors(close-with-step-open): unexpected exception: "
                << e.what() << "\n";
      return 1;
    }
    // Destructor should silently end the step and close.
  }
  std::remove(fname.c_str());

  std::cout << "PASS TestStepLifecycleErrors\n";
  return 0;
}

} // anonymous namespace

int main(int argc, char** argv)
{
  (void)argc;
  (void)argv;

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  int ret = 0;
  ret += TestSetEngineParameters();
  ret += TestSetCurrentTime();
  ret += TestMixedPartitionTypeError();
  ret += TestMalformedPartitionInfo();
  ret += TestStepLifecycleErrors();

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ret;
}
