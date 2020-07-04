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

vtkm::cont::Field::Association ConvertToVTKmAssociation(Association assoc)
{
  switch (assoc)
  {
    case Association::POINTS:
      return vtkm::cont::Field::Association::POINTS;
    case Association::CELL_SET:
      return vtkm::cont::Field::Association::CELL_SET;
    case Association::FIELD_DATA:
      throw std::runtime_error("FIELD_DATA association is not valid in VTK-m");
    default:
      throw std::runtime_error("unknown association provided");
  }
}

Association ConvertVTKmAssociationToFides(vtkm::cont::Field::Association assoc)
{
  switch (assoc)
  {
    case vtkm::cont::Field::Association::POINTS:
      return Association::POINTS;
    case vtkm::cont::Field::Association::CELL_SET:
      return Association::CELL_SET;
    default:
      throw std::runtime_error("Can only convert POINTS and CELL_SET to an Fides::Association");
  }
}

}
