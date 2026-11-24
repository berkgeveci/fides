//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_internal_AssemblyNodeName_h
#define fides_internal_AssemblyNodeName_h

#include <string>

namespace fides
{

// This applies to assembly node names only: the reader refuses a schema
// assembly node name that fails this check, and the writer refuses such an
// assembly, so that it does not write a file the reader cannot read.
// Dataset (collection item) names are plain labels, any non-empty string;
// the VTK builder makes a node name for each itself.

/// True iff \c name would be accepted by vtkDataAssembly::IsNodeNameValid.
///
/// Mirrors VTK's rules here (rather than calling into VTK directly,
/// which fides_core does not link against): first char must be a
/// letter or '_'; subsequent chars must be letters, digits, '_', '-',
/// or '.'; the name must not be empty; and names that start with "da"
/// and are longer than 2 characters are reserved by VTK for internal
/// <dataset> tags (e.g. "data", "database", "dataset"). Validating
/// schema-supplied names at parse time means users hit a clean error
/// at the source of the problem rather than seeing their identifiers
/// silently mangled into the materialized vtkDataAssembly.
inline bool IsValidAssemblyNodeName(const std::string& name)
{
  if (name.empty())
  {
    return false;
  }
  if (name.size() > 2 && name[0] == 'd' && name[1] == 'a')
  {
    return false; // reserved (matches vtkDataAssembly::IsNodeNameReserved)
  }
  const char c0 = name[0];
  if (!((c0 >= 'a' && c0 <= 'z') || (c0 >= 'A' && c0 <= 'Z') || c0 == '_'))
  {
    return false;
  }
  for (size_t i = 1; i < name.size(); ++i)
  {
    const char c = name[i];
    const bool ok = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
      c == '_' || c == '-' || c == '.';
    if (!ok)
    {
      return false;
    }
  }
  return true;
}

} // namespace fides

#endif // fides_internal_AssemblyNodeName_h
