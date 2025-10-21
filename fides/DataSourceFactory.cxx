//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include "fides/DataSourceFactory.h"
#include "fides/ADIOSDataSource.h"

namespace fides
{
namespace io
{
DataSource* MakeDataSource(const std::string& dsType);
{
  if (dsType.compare("adios") == 0 || dsType.compare("") == 0)
  {
    return new ADIOSDataSource();
  }
#ifdef FIDES_USE_CONDUIT
  else if (dsType.compare("conduit") == 0)
  {
    // TODO: Create ConduitDataSource and return it
    return nullptr;
  }
#endif
  else
  {
    throw std::runtime_error("Unrecognized data source type: ");
  }
}
}
}
