//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/internal/DataWrapHelper.h>
#include <fides/viskores/ViskoresBuilder.h>

#include <viskores/CellShape.h>
#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandleCartesianProduct.h>
#include <viskores/cont/ArrayHandleCast.h>
#include <viskores/cont/ArrayHandleRuntimeVec.h>
#include <viskores/cont/ArrayHandleSOA.h>
#include <viskores/cont/ArrayHandleUniformPointCoordinates.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/CellSetStructured.h>
#include <viskores/cont/CoordinateSystem.h>

#include <stdexcept>

namespace fides
{

template <typename T>
viskores::cont::UnknownArrayHandle ViskoresBuilder::MakeViskoresArrayHandle(const RawArray& raw)
{
  size_t totalElements = raw.NumValues * static_cast<size_t>(raw.NumComponents);
  auto flatAH = viskores::cont::make_ArrayHandle(
    raw.GetPointer<T>(), static_cast<viskores::Id>(totalElements), viskores::CopyFlag::On);

  if (raw.NumComponents > 1)
  {
    return viskores::cont::make_ArrayHandleRuntimeVec(raw.NumComponents, flatAH);
  }
  return flatAH;
}

viskores::cont::UnknownArrayHandle ViskoresBuilder::MakeHandle(const RawArray& raw)
{
  switch (raw.Type)
  {
    case DataType::Float32:
      return this->MakeViskoresArrayHandle<float>(raw);
    case DataType::Float64:
      return this->MakeViskoresArrayHandle<double>(raw);
    case DataType::Int8:
      return this->MakeViskoresArrayHandle<int8_t>(raw);
    case DataType::Int16:
      return this->MakeViskoresArrayHandle<int16_t>(raw);
    case DataType::Int32:
      return this->MakeViskoresArrayHandle<int32_t>(raw);
    case DataType::Int64:
      return this->MakeViskoresArrayHandle<int64_t>(raw);
    case DataType::UInt8:
      return this->MakeViskoresArrayHandle<uint8_t>(raw);
    case DataType::UInt16:
      return this->MakeViskoresArrayHandle<uint16_t>(raw);
    case DataType::UInt32:
      return this->MakeViskoresArrayHandle<uint32_t>(raw);
    case DataType::UInt64:
      return this->MakeViskoresArrayHandle<uint64_t>(raw);
    default:
      throw std::runtime_error("ViskoresBuilder::MakeHandle: unknown DataType");
  }
}

// --- Pre-Finalize: just record data and operations ---

size_t ViskoresBuilder::CreateArray(const RawArray& raw)
{
  if (!raw.IsValid())
  {
    return InvalidToken;
  }

  size_t token = this->AllocToken();
  this->StoredArrays[token] = raw;
  return token;
}

size_t ViskoresBuilder::CreateUniformCoordinates(const int dims[3],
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

size_t ViskoresBuilder::CreateRectilinearCoordinates(size_t xToken, size_t yToken, size_t zToken)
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

size_t ViskoresBuilder::CreateCompositeCoordinates(size_t xToken, size_t yToken, size_t zToken)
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

size_t ViskoresBuilder::CreateStructuredCellSet(const int dims[3])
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

size_t ViskoresBuilder::CreateSingleTypeCellSet(CellShape shape, int vertsPerCell, size_t connToken)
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

size_t ViskoresBuilder::CreateExplicitCellSet(size_t typesToken,
                                              size_t nVertsToken,
                                              size_t connToken)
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

size_t ViskoresBuilder::CreateDataSet()
{
  size_t token = this->AllocToken();
  this->DataSetTokens.push_back(token);
  return token;
}

void ViskoresBuilder::SetCoordinateSystem(size_t dsToken, size_t coordToken)
{
  if (coordToken == InvalidToken)
  {
    return;
  }
  this->DeferredCoordSystems.push_back({ dsToken, coordToken });
}

void ViskoresBuilder::SetCellSet(size_t dsToken, size_t cellSetToken)
{
  if (cellSetToken == InvalidToken)
  {
    return;
  }
  this->DeferredCellSets.push_back({ dsToken, cellSetToken });
}

void ViskoresBuilder::AddField(size_t dsToken,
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

void ViskoresBuilder::AddPartition(size_t dsToken)
{
  this->PartitionTokens.push_back(dsToken);
}

size_t ViskoresBuilder::GetArrayNumberOfValues(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumValues;
}

int ViskoresBuilder::GetArrayNumberOfComponents(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumComponents;
}

void ViskoresBuilder::Reset()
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
  this->DataSetsVec.clear();
  this->PartitionTokens.clear();
}

// --- Finalize: build all Viskores objects from populated data ---

void ViskoresBuilder::Finalize()
{
  // Step 1: Create DataSets
  this->DataSetsVec.clear();
  this->DataSetTokenMap.clear();
  for (auto token : this->DataSetTokens)
  {
    size_t index = this->DataSetsVec.size();
    this->DataSetsVec.emplace_back();
    this->DataSetTokenMap[token] = index;
  }

  // Step 2: Apply coordinate systems
  for (auto& dc : this->DeferredCoordSystems)
  {
    auto dsIt = this->DataSetTokenMap.find(dc.DataSetToken);
    if (dsIt == this->DataSetTokenMap.end())
    {
      continue;
    }
    auto& ds = this->DataSetsVec[dsIt->second];

    auto coordIt = this->StoredCoords.find(dc.CoordToken);
    if (coordIt != this->StoredCoords.end())
    {
      auto& coord = coordIt->second;
      if (coord.EntryType == CoordEntry::Type::Uniform)
      {
        auto ah = viskores::cont::ArrayHandleUniformPointCoordinates(
          viskores::Id3(coord.Dims[0], coord.Dims[1], coord.Dims[2]),
          viskores::Vec3f(static_cast<viskores::FloatDefault>(coord.Origin[0]),
                          static_cast<viskores::FloatDefault>(coord.Origin[1]),
                          static_cast<viskores::FloatDefault>(coord.Origin[2])),
          viskores::Vec3f(static_cast<viskores::FloatDefault>(coord.Spacing[0]),
                          static_cast<viskores::FloatDefault>(coord.Spacing[1]),
                          static_cast<viskores::FloatDefault>(coord.Spacing[2])));
        ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", ah));
      }
      else if (coord.EntryType == CoordEntry::Type::Rectilinear)
      {
        auto xIt = this->StoredArrays.find(coord.XToken);
        auto yIt = this->StoredArrays.find(coord.YToken);
        auto zIt = this->StoredArrays.find(coord.ZToken);
        if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
            zIt == this->StoredArrays.end())
        {
          throw std::runtime_error("ViskoresBuilder::Finalize: invalid rectilinear coord tokens");
        }
        viskores::cont::UnknownArrayHandle result;
        if (xIt->second.Type == DataType::Float32)
        {
          auto xAH =
            this->MakeHandle(xIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          auto yAH =
            this->MakeHandle(yIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          auto zAH =
            this->MakeHandle(zIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          result = viskores::cont::make_ArrayHandleCartesianProduct(xAH, yAH, zAH);
        }
        else
        {
          auto xAH =
            this->MakeHandle(xIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          auto yAH =
            this->MakeHandle(yIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          auto zAH =
            this->MakeHandle(zIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          result = viskores::cont::make_ArrayHandleCartesianProduct(xAH, yAH, zAH);
        }
        ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
      }
      else if (coord.EntryType == CoordEntry::Type::Composite)
      {
        auto xIt = this->StoredArrays.find(coord.XToken);
        auto yIt = this->StoredArrays.find(coord.YToken);
        auto zIt = this->StoredArrays.find(coord.ZToken);
        if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
            zIt == this->StoredArrays.end())
        {
          throw std::runtime_error("ViskoresBuilder::Finalize: invalid composite coord tokens");
        }
        viskores::cont::UnknownArrayHandle result;
        if (xIt->second.Type == DataType::Float32)
        {
          auto xAH =
            this->MakeHandle(xIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          auto yAH =
            this->MakeHandle(yIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          auto zAH =
            this->MakeHandle(zIt->second).AsArrayHandle<viskores::cont::ArrayHandle<float>>();
          result = viskores::cont::ArrayHandleSOA<viskores::Vec3f_32>{ xAH, yAH, zAH };
        }
        else
        {
          auto xAH =
            this->MakeHandle(xIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          auto yAH =
            this->MakeHandle(yIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          auto zAH =
            this->MakeHandle(zIt->second).AsArrayHandle<viskores::cont::ArrayHandle<double>>();
          result = viskores::cont::ArrayHandleSOA<viskores::Vec3f_64>{ xAH, yAH, zAH };
        }
        ds.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords", result));
      }
      continue;
    }

    // Plain array token as coordinate
    auto arrIt = this->StoredArrays.find(dc.CoordToken);
    if (arrIt != this->StoredArrays.end())
    {
      ds.AddCoordinateSystem(
        viskores::cont::CoordinateSystem("coords", this->MakeHandle(arrIt->second)));
    }
  }

  // Step 3: Cell sets are created in PostRead where the data model objects
  // (CellSetSingleType, CellSetExplicit, CellSetStructured, CellSetXGC, etc.)
  // have full context (nPoints, connectivity data) to build them correctly.

  // Step 4: Apply fields
  for (auto& df : this->DeferredFields)
  {
    auto dsIt = this->DataSetTokenMap.find(df.DataSetToken);
    if (dsIt == this->DataSetTokenMap.end())
    {
      continue;
    }

    auto arrIt = this->StoredArrays.find(df.ArrayToken);
    if (arrIt == this->StoredArrays.end())
    {
      continue;
    }

    auto viskoresAssoc = fides::internal::ConvertToViskoresFieldAssociation(df.Assoc);
    auto handle = this->MakeHandle(arrIt->second);
    this->DataSetsVec[dsIt->second].AddField(viskores::cont::Field(df.Name, viskoresAssoc, handle));
  }
}

std::vector<viskores::cont::DataSet>& ViskoresBuilder::GetDataSets()
{
  return this->DataSetsVec;
}

viskores::cont::PartitionedDataSet ViskoresBuilder::GetResult()
{
  std::vector<viskores::cont::DataSet> partitions;
  for (auto token : this->PartitionTokens)
  {
    auto it = this->DataSetTokenMap.find(token);
    if (it != this->DataSetTokenMap.end())
    {
      partitions.push_back(this->DataSetsVec[it->second]);
    }
  }
  return viskores::cont::PartitionedDataSet(partitions);
}

} // namespace fides
