//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DataSourceFactory_H_
#define fides_datamodel_DataSourceFactory_H_

#include "fides/DataSource.h"

#include <memory>
#include <string>

namespace fides
{
namespace io
{
static DataSource* MakeDataSource(const std::string& dsType = std::string(""));
}
}

#endif
