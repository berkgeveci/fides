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

#if FIDES_HAS_VISKORES
#include <viskores/cont/PartitionedDataSet.h>
#endif

#if FIDES_HAS_VTK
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
#if FIDES_HAS_VISKORES
  if (auto* vec = GetDataAs<std::vector<viskores::cont::DataSet>>(container))
  {
    return viskores::cont::PartitionedDataSet(*vec);
  }
#endif
  return fides::ViskoresCollection();
}

fides::VTKCollection GetAsVTKPDS(fides::DataContainer& container)
{
#if FIDES_HAS_VTK
  if (auto* vec = GetDataAs<vtkSmartPointer<vtkPartitionedDataSet>>(container))
  {
    return *vec;
  }
  return nullptr;
#endif
  return fides::VTKCollection();
}

#if FIDES_HAS_VISKORES

viskores::cont::Field::Association ConvertToViskoresFieldAssociation(fides::FieldAssociation assoc)
{
  switch (assoc)
  {
    case fides::FieldAssociation::Points:
      return viskores::cont::Field::Association::Points;
    case fides::FieldAssociation::Cells:
      return viskores::cont::Field::Association::Cells;
    case fides::FieldAssociation::WholeDataSet:
      return viskores::cont::Field::Association::WholeDataSet;
    default:
      throw std::runtime_error("Unknown FieldAssociation");
  }
}

fides::FieldAssociation ConvertFromViskoresFieldAssociation(
  viskores::cont::Field::Association assoc)
{
  switch (assoc)
  {
    case viskores::cont::Field::Association::Points:
      return fides::FieldAssociation::Points;
    case viskores::cont::Field::Association::Cells:
      return fides::FieldAssociation::Cells;
    case viskores::cont::Field::Association::WholeDataSet:
      return fides::FieldAssociation::WholeDataSet;
    default:
      throw std::runtime_error("Unknown viskores Field::Association");
  }
}

viskores::UInt8 ConvertCellShapeToViskores(fides::CellShape shape)
{
  switch (shape)
  {
    case fides::CellShape::Vertex:
      return viskores::CELL_SHAPE_VERTEX;
    case fides::CellShape::Line:
      return viskores::CELL_SHAPE_LINE;
    case fides::CellShape::Triangle:
      return viskores::CELL_SHAPE_TRIANGLE;
    case fides::CellShape::Quad:
      return viskores::CELL_SHAPE_QUAD;
    case fides::CellShape::Tetra:
      return viskores::CELL_SHAPE_TETRA;
    case fides::CellShape::Hexahedron:
      return viskores::CELL_SHAPE_HEXAHEDRON;
    case fides::CellShape::Wedge:
      return viskores::CELL_SHAPE_WEDGE;
    case fides::CellShape::Pyramid:
      return viskores::CELL_SHAPE_PYRAMID;
    default:
      throw std::runtime_error("Unknown CellShape for Viskores conversion");
  }
}

fides::CellShape ConvertCellShapeFromViskores(viskores::UInt8 cellShapeType)
{
  if (cellShapeType == viskores::CELL_SHAPE_VERTEX)
  {
    return fides::CellShape::Vertex;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_LINE)
  {
    return fides::CellShape::Line;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_TRIANGLE)
  {
    return fides::CellShape::Triangle;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_QUAD)
  {
    return fides::CellShape::Quad;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_TETRA)
  {
    return fides::CellShape::Tetra;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_HEXAHEDRON)
  {
    return fides::CellShape::Hexahedron;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_WEDGE)
  {
    return fides::CellShape::Wedge;
  }
  else if (cellShapeType == viskores::CELL_SHAPE_PYRAMID)
  {
    return fides::CellShape::Pyramid;
  }
  else
  {
    throw std::runtime_error("Unsupported Viskores cell shape type");
  }
}

std::string ConvertViskoresCellTypeToFides(viskores::UInt8 cellShapeType)
{
  std::string cellName;

  if (cellShapeType == viskores::CELL_SHAPE_VERTEX)
  {
    cellName = "vertex";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_LINE)
  {
    cellName = "line";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_TRIANGLE)
  {
    cellName = "triangle";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_QUAD)
  {
    cellName = "quad";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_TETRA)
  {
    cellName = "tetrahedron";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_HEXAHEDRON)
  {
    cellName = "hexahedron";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_WEDGE)
  {
    cellName = "wedge";
  }
  else if (cellShapeType == viskores::CELL_SHAPE_PYRAMID)
  {
    cellName = "pyramid";
  }

  return cellName;
}

viskores::UInt8 ConvertFidesCellTypeToViskores(const std::string& cellShapeName)
{
  viskores::UInt8 cellType = viskores::CELL_SHAPE_EMPTY;

  if (cellShapeName == "vertex")
  {
    cellType = viskores::CELL_SHAPE_VERTEX;
  }
  else if (cellShapeName == "line")
  {
    cellType = viskores::CELL_SHAPE_LINE;
  }
  else if (cellShapeName == "triangle")
  {
    cellType = viskores::CELL_SHAPE_TRIANGLE;
  }
  else if (cellShapeName == "quad")
  {
    cellType = viskores::CELL_SHAPE_QUAD;
  }
  else if (cellShapeName == "tetrahedron")
  {
    cellType = viskores::CELL_SHAPE_TETRA;
  }
  else if (cellShapeName == "hexahedron")
  {
    cellType = viskores::CELL_SHAPE_HEXAHEDRON;
  }
  else if (cellShapeName == "wedge")
  {
    cellType = viskores::CELL_SHAPE_WEDGE;
  }
  else if (cellShapeName == "pyramid")
  {
    cellType = viskores::CELL_SHAPE_PYRAMID;
  }
  else
  {
    throw std::runtime_error("Unsupported fides cell type: " + cellShapeName);
  }

  return cellType;
}

#endif // FIDES_HAS_VISKORES

}
