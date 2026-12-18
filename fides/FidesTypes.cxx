//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/FidesTypes.h>

namespace fides
{

std::string ConvertDataTypeToString(DataType type)
{
  switch (type)
  {
    case DataType::Float32:
      return "float";
    case DataType::Float64:
      return "double";
    case DataType::Int8:
      return "int8_t";
    case DataType::Int16:
      return "int16_t";
    case DataType::Int32:
      return "int32_t";
    case DataType::Int64:
      return "int64_t";
    case DataType::UInt8:
      return "uint8_t";
    case DataType::UInt16:
      return "uint16_t";
    case DataType::UInt32:
      return "uint32_t";
    case DataType::UInt64:
      return "uint64_t";
    default:
      throw std::runtime_error("Unknown DataType for string conversion");
  }
}
}
