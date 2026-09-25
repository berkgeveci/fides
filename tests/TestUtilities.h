//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Small helpers shared across Fides test executables. Tests that build
// IR by hand use this for the WrapVec / RemoveBP / Check trio; per-test
// dataset-shape builders stay in their own files because each test
// exercises slightly different shape combinations.

#ifndef fides_tests_TestUtilities_H_
#define fides_tests_TestUtilities_H_

#include <fides/FidesTypes.h>

#include <cstddef>
#include <filesystem>
#include <iostream>
#include <memory>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace fides_test
{

/// Wrap a std::vector as a fides::Buffer with shared lifetime so it can
/// be bound into an OutputBuilder. \c numComponents > 1 encodes
/// interleaved tuples (e.g. Nx3 coords).
template <typename T>
fides::Buffer WrapVec(std::vector<T> data, int numComponents = 1)
{
  auto owner = std::make_shared<std::vector<T>>(std::move(data));
  std::shared_ptr<void> ptr(owner, owner->data());
  const std::size_t numValues = owner->size() / static_cast<std::size_t>(numComponents);
  return fides::Buffer(
    ptr, numValues, numComponents, fides::GetDataType<T>(), fides::MemorySpace::Host);
}

/// Remove a .bp file (which is actually a directory) recursively. Use
/// before opening a writer to ensure a fresh on-disk state.
inline void RemoveBP(const std::string& filename)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
}

/// Tiny assertion helper. Logs the message to stderr if \c condition
/// is false, and returns \c condition so callers can chain via &&.
inline bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

} // namespace fides_test

#endif // fides_tests_TestUtilities_H_
