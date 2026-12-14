//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Streaming smoke test for the traditional DataSetModel path against a BP5
// multi-step fixture. test-legacy-bp4 covers the same flow against a BP4
// fixture; this companion test is BP5-specific because BP4 is permissive
// enough to mask the StreamingMode propagation bug fixed in commit f2cb6b2.

#include <fides/DataSetReader.h>
#include <fides/viskores/Adapter.h>

#include <viskores/cont/ArrayHandle.h>
#include <viskores/cont/PartitionedDataSet.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <iostream>
#include <string>
#include <unordered_map>

// FAIL accepts a streaming-insertion expression (e.g. `FAIL("got " << x)`),
// so wrapping the argument in parentheses would break the chain — the
// inner expression has a string literal as its leftmost operand and no
// matching operator<< for `const char*`. The suppression below has to
// wrap the whole macro definition (not just precede it) because
// clang-tidy 18 reports the warning at the body line of the
// multi-line macro, not the #define line.
// NOLINTBEGIN(bugprone-macro-parentheses)
#define FAIL(msg)                                                 \
  do                                                              \
  {                                                               \
    std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
    retVal = 1;                                                   \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to.json /path/to/dataroot\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/streaming-dataset-bp5.bp";

  const int expectedSteps = 3;
  const float scalePerStep = 1.1f;
  // Base dpot values from make_streaming_dataset_bp5.py.
  const float baseDpot[3] = { 0.5f, 1.0f, 1.5f };

  fides::metadata::MetaData selections;

  for (int step = 0; step < expectedSteps; ++step)
  {
    auto status = reader.PrepareNextStep(paths);
    if (status != fides::StepStatus::OK)
    {
      FAIL("step " << step << ": expected OK from PrepareNextStep, got "
                   << static_cast<int>(status));
      break;
    }

    auto ir = reader.ReadDataSet(paths, selections);
    viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, selections);
    if (output.GetNumberOfPartitions() != 1)
    {
      FAIL("step " << step << ": expected 1 partition, got " << output.GetNumberOfPartitions());
      continue;
    }

    auto ds = output.GetPartition(0);
    if (!ds.HasField("dpot", viskores::cont::Field::Association::Points))
    {
      FAIL("step " << step << ": dpot field missing");
      continue;
    }

    auto handle = ds.GetField("dpot").GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
    auto portal = handle.ReadPortal();
    if (portal.GetNumberOfValues() != 3)
    {
      FAIL("step " << step << ": dpot has " << portal.GetNumberOfValues() << " values, expected 3");
      continue;
    }
    float scale = std::pow(scalePerStep, step);
    for (viskores::Id i = 0; i < 3; ++i)
    {
      float expected = baseDpot[i] * scale;
      float got = portal.Get(i);
      if (std::abs(got - expected) > 1e-5f)
      {
        FAIL("step " << step << " dpot[" << i << "]: expected " << expected << ", got " << got);
      }
    }
  }

  auto endStatus = reader.PrepareNextStep(paths);
  if (endStatus != fides::StepStatus::EndOfStream)
  {
    FAIL("expected EndOfStream after last step, got " << static_cast<int>(endStatus));
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
