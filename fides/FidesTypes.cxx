//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataContainer.h>
#include <fides/FidesTypes.h>

#if FIDES_USE_VISKORES
#include <viskores/cont/PartitionedDataSet.h>
#endif

#if FIDES_USE_VTK
#include <vtkPartitionedDataSet.h>
#include <vtkSmartPointer.h>
#endif


namespace fides
{

CellShape ConvertStringToCellShape(const std::string& cellShapeName)
{
  if (cellShapeName == "vertex")
  {
    return CellShape::Vertex;
  }
  else if (cellShapeName == "line")
  {
    return CellShape::Line;
  }
  else if (cellShapeName == "triangle")
  {
    return CellShape::Triangle;
  }
  else if (cellShapeName == "quad")
  {
    return CellShape::Quad;
  }
  else if (cellShapeName == "tetrahedron")
  {
    return CellShape::Tetra;
  }
  else if (cellShapeName == "hexahedron")
  {
    return CellShape::Hexahedron;
  }
  else if (cellShapeName == "wedge")
  {
    return CellShape::Wedge;
  }
  else if (cellShapeName == "pyramid")
  {
    return CellShape::Pyramid;
  }
  else
  {
    throw std::runtime_error("Unsupported cell shape: " + cellShapeName);
  }
}

std::string ConvertCellShapeToString(CellShape shape)
{
  switch (shape)
  {
    case CellShape::Vertex:
      return "vertex";
    case CellShape::Line:
      return "line";
    case CellShape::Triangle:
      return "triangle";
    case CellShape::Quad:
      return "quad";
    case CellShape::Tetra:
      return "tetrahedron";
    case CellShape::Hexahedron:
      return "hexahedron";
    case CellShape::Wedge:
      return "wedge";
    case CellShape::Pyramid:
      return "pyramid";
    default:
      throw std::runtime_error("Unknown CellShape for string conversion");
  }
}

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

int GetCellShapeNumberOfPoints(CellShape shape)
{
  switch (shape)
  {
    case CellShape::Vertex:
      return 1;
    case CellShape::Line:
      return 2;
    case CellShape::Triangle:
      return 3;
    case CellShape::Quad:
      return 4;
    case CellShape::Tetra:
      return 4;
    case CellShape::Hexahedron:
      return 8;
    case CellShape::Wedge:
      return 6;
    case CellShape::Pyramid:
      return 5;
    default:
      throw std::runtime_error("Unknown CellShape");
  }
}

// User facing unwrapper helper
fides::ViskoresCollection GetAsViskoresPDS(fides::DataContainer& container)
{
#if FIDES_USE_VISKORES
  if (auto* vec = GetDataAs<std::vector<viskores::cont::DataSet>>(container))
  {
    return viskores::cont::PartitionedDataSet(*vec);
  }
#endif
  return fides::ViskoresCollection();
}

fides::VTKCollection GetAsVTKPDS(fides::DataContainer& container)
{
#if FIDES_USE_VTK
  if (auto* vec = GetDataAs<vtkSmartPointer<vtkPartitionedDataSet>>(container))
  {
    return *vec;
  }
  return nullptr;
#endif
  return fides::VTKCollection();
}

// Runtime backend support detection methods

bool HasVTKSupport()
{
#if FIDES_USE_VTK
  return true;
#else
  return false;
#endif
}

bool HasViskoresSupport()
{
#if FIDES_USE_VISKORES
  return true;
#else
  return false;
#endif
}

}
