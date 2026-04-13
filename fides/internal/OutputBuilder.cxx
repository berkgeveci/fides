//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/OutputBuilder.h>

namespace fides
{

size_t OutputBuilder::CreateArray(const RawArray& raw)
{
  if (!raw.IsValid())
  {
    return InvalidToken;
  }

  size_t token = this->AllocToken();
  this->StoredArrays[token] = raw;
  return token;
}

size_t OutputBuilder::CreateUniformCoordinates(const int64_t dims[3],
                                               const double origin[3],
                                               const double spacing[3])
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Uniform;
  for (int i = 0; i < 3; i++)
  {
    entry.Dims[i] = dims[i];
    entry.Origin[i] = origin[i];
    entry.Spacing[i] = spacing[i];
  }
  this->StoredCoords[token] = entry;
  return token;
}

size_t OutputBuilder::CreateRectilinearCoordinates(size_t xToken, size_t yToken, size_t zToken)
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Rectilinear;
  entry.XToken = xToken;
  entry.YToken = yToken;
  entry.ZToken = zToken;
  this->StoredCoords[token] = entry;
  return token;
}

size_t OutputBuilder::CreateCompositeCoordinates(size_t xToken, size_t yToken, size_t zToken)
{
  size_t token = this->AllocToken();
  CoordEntry entry;
  entry.EntryType = CoordEntry::Type::Composite;
  entry.XToken = xToken;
  entry.YToken = yToken;
  entry.ZToken = zToken;
  this->StoredCoords[token] = entry;
  return token;
}

size_t OutputBuilder::CreateStructuredCellSet(const int64_t dims[3])
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::Structured;
  for (int i = 0; i < 3; i++)
  {
    entry.Dims[i] = dims[i];
  }
  this->StoredCellSets[token] = entry;
  return token;
}

size_t OutputBuilder::CreateSingleTypeCellSet(CellShape shape, int vertsPerCell, size_t connToken)
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::SingleType;
  entry.Shape = shape;
  entry.VertsPerCell = vertsPerCell;
  entry.ConnToken = connToken;
  this->StoredCellSets[token] = entry;
  return token;
}

size_t OutputBuilder::CreateExplicitCellSet(size_t typesToken, size_t nVertsToken, size_t connToken)
{
  size_t token = this->AllocToken();
  CellSetEntry entry;
  entry.EntryType = CellSetEntry::Type::Explicit;
  entry.TypesToken = typesToken;
  entry.NVertsToken = nVertsToken;
  entry.ConnTokenExplicit = connToken;
  this->StoredCellSets[token] = entry;
  return token;
}

size_t OutputBuilder::CreateDataSet()
{
  size_t token = this->AllocToken();
  this->DataSetTokens.push_back(token);
  return token;
}

void OutputBuilder::SetCoordinateSystem(size_t dsToken, size_t coordToken)
{
  if (coordToken == InvalidToken)
  {
    return;
  }
  this->DeferredCoordSystems.push_back({ dsToken, coordToken });
}

void OutputBuilder::SetCellSet(size_t dsToken, size_t cellSetToken)
{
  if (cellSetToken == InvalidToken)
  {
    return;
  }
  this->DeferredCellSets.push_back({ dsToken, cellSetToken });
}

void OutputBuilder::AddField(size_t dsToken,
                             const std::string& name,
                             FieldAssociation assoc,
                             size_t arrayToken)
{
  if (arrayToken == InvalidToken)
  {
    return;
  }
  this->DeferredFields.push_back({ dsToken, name, assoc, arrayToken });
}

void OutputBuilder::AddPartition(size_t dsToken)
{
  this->PartitionTokens.push_back(dsToken);
}

size_t OutputBuilder::GetArrayNumberOfValues(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumValues;
}

int OutputBuilder::GetArrayNumberOfComponents(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumComponents;
}

void OutputBuilder::Reset()
{
  this->NextToken = 1;
  this->StoredArrays.clear();
  this->StoredCoords.clear();
  this->StoredCellSets.clear();
  this->DeferredCoordSystems.clear();
  this->DeferredCellSets.clear();
  this->DeferredFields.clear();
  this->DataSetTokens.clear();
  this->DataSetTokenMap.clear();
  this->PartitionTokens.clear();
}
} // end namespace fides
