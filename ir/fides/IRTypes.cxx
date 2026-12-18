//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/IRTypes.h>

namespace fides
{

const char* const kAutoNamesAssemblySubtree = "__fides_auto_names";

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

std::string FieldAssociationToString(FieldAssociation a)
{
  switch (a)
  {
    case FieldAssociation::Points:
      return "points";
    case FieldAssociation::Cells:
      return "cells";
    case FieldAssociation::WholeDataSet:
      return "whole_dataset";
    case FieldAssociation::CellGrid:
      return "cellgrid";
  }
  return "";
}

FieldAssociation FieldAssociationFromString(const std::string& s)
{
  if (s == "points")
  {
    return FieldAssociation::Points;
  }
  // The IR layer canonically uses "cells", but the schema layer has
  // historically used "cell_set" for the same association. Accept both
  // so code crossing the two layers (e.g. reading an association out of
  // the schema JSON and feeding it to the IR) works without a separate
  // translator. FieldAssociationToString emits only "cells".
  if (s == "cells" || s == "cell_set")
  {
    return FieldAssociation::Cells;
  }
  if (s == "whole_dataset")
  {
    return FieldAssociation::WholeDataSet;
  }
  if (s == "cellgrid")
  {
    return FieldAssociation::CellGrid;
  }
  throw std::runtime_error("FieldAssociationFromString: unknown association: " + s);
}

} // namespace fides
