//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_keys_Keys_H_
#define adis_keys_Keys_H_

#include <cstdint>

namespace adis
{
namespace keys
{

using KeyType = std::uintptr_t;

KeyType NUMBER_OF_BLOCKS();
KeyType BLOCK_SELECTION();
KeyType FIELDS();
KeyType STEP_SELECTION();

}
}

#endif