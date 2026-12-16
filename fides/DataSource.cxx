//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSource.h>

#include <conduit.hpp>

namespace fides
{
namespace io
{

bool DataSource::ReadAttributeTree(const std::string& path, conduit::Node& out)
{
  const auto names = this->GetAttributeNames(path);
  if (names.empty())
  {
    const auto strings = this->ReadAttribute<std::string>(path);
    if (strings.size() == 1)
    {
      out.set(strings.front());
      return true;
    }
    if (!strings.empty())
    {
      out.reset();
      for (const auto& value : strings)
      {
        out.append().set(value);
      }
      return true;
    }
    const auto numbers = this->ReadAttribute<double>(path);
    if (numbers.size() == 1)
    {
      out.set(numbers.front());
      return true;
    }
    if (!numbers.empty())
    {
      out.set(numbers);
      return true;
    }
    return false;
  }
  conduit::Node tree;
  for (const auto& name : names)
  {
    if (!this->ReadAttributeTree(path.empty() ? name : path + "/" + name, tree[name]))
    {
      tree.remove(name);
    }
  }
  if (tree.number_of_children() == 0)
  {
    return false;
  }
  out.set(tree);
  return true;
}

}
}
