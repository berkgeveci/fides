//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/vtk/VTKBuilder.h>

#include <vtkCellArray.h>
#include <vtkCellData.h>
#include <vtkCellType.h>
#include <vtkImageData.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkRectilinearGrid.h>
#include <vtkStructuredGrid.h>
#include <vtkUnsignedCharArray.h>
#include <vtkUnstructuredGrid.h>

#include <vtkSOADataArrayTemplate.h>

#include <mutex>
#include <stdexcept>
#include <unordered_map>

namespace fides
{

namespace
{

// --- Lifetime management for zero-copy VTK arrays ---
// VTK's SetArrayFreeFunction takes a plain void(*)(void*) callback.
// We use a global map to tie the RawArray's shared_ptr lifetime to
// the VTK array buffer pointer so the data stays alive until VTK
// releases it.
std::mutex g_rawArrayRefsMutex;
std::unordered_map<void*, std::shared_ptr<void>> g_rawArrayRefs;

void KeepRawArrayAlive(void* ptr, std::shared_ptr<void> ref)
{
  std::lock_guard<std::mutex> lock(g_rawArrayRefsMutex);
  g_rawArrayRefs[ptr] = std::move(ref);
}

void ReleaseRawArrayRef(void* ptr)
{
  std::lock_guard<std::mutex> lock(g_rawArrayRefsMutex);
  g_rawArrayRefs.erase(ptr);
}

// --- Zero-copy AOS array from RawArray ---
template <typename T>
vtkSmartPointer<vtkAOSDataArrayTemplate<T>> MakeZeroCopyVTKArrayImpl(const RawArray& raw)
{
  auto arr = vtkSmartPointer<vtkAOSDataArrayTemplate<T>>::New();
  size_t totalElements = raw.NumValues * static_cast<size_t>(raw.NumComponents);
  T* ptr = const_cast<T*>(raw.GetPointer<T>());
  KeepRawArrayAlive(ptr, raw.Data);
  arr->SetArray(
    ptr, static_cast<vtkIdType>(totalElements), 0, vtkAbstractArray::VTK_DATA_ARRAY_USER_DEFINED);
  arr->SetArrayFreeFunction(ReleaseRawArrayRef);
  arr->SetNumberOfComponents(raw.NumComponents);
  return arr;
}

// --- Zero-copy SOA points array from three separate component RawArrays ---
template <typename T>
vtkSmartPointer<vtkSOADataArrayTemplate<T>> MakeSOAPointsArray(const RawArray& xRaw,
                                                               const RawArray& yRaw,
                                                               const RawArray& zRaw)
{
  auto arr = vtkSmartPointer<vtkSOADataArrayTemplate<T>>::New();
  vtkIdType nPts = static_cast<vtkIdType>(xRaw.NumValues);
  arr->SetNumberOfComponents(3);

  T* xPtr = const_cast<T*>(xRaw.GetPointer<T>());
  T* yPtr = const_cast<T*>(yRaw.GetPointer<T>());
  T* zPtr = const_cast<T*>(zRaw.GetPointer<T>());

  KeepRawArrayAlive(xPtr, xRaw.Data);
  KeepRawArrayAlive(yPtr, yRaw.Data);
  KeepRawArrayAlive(zPtr, zRaw.Data);

  arr->SetArray(0, xPtr, nPts, false, false, vtkAbstractArray::VTK_DATA_ARRAY_USER_DEFINED);
  arr->SetArrayFreeFunction(0, ReleaseRawArrayRef);
  arr->SetArray(1, yPtr, nPts, false, false, vtkAbstractArray::VTK_DATA_ARRAY_USER_DEFINED);
  arr->SetArrayFreeFunction(1, ReleaseRawArrayRef);
  arr->SetArray(2, zPtr, nPts, true, false, vtkAbstractArray::VTK_DATA_ARRAY_USER_DEFINED);
  arr->SetArrayFreeFunction(2, ReleaseRawArrayRef);

  return arr;
}

// --- Zero-copy connectivity array for vtkCellArray ---
// vtkCellArray natively handles int32 and int64 storage.
// For unsigned types, we bulk-convert to the matching signed type.
vtkSmartPointer<vtkDataArray> MakeConnectivityArray(const RawArray& connRaw)
{
  switch (connRaw.Type)
  {
    case DataType::Int32:
      return MakeZeroCopyVTKArrayImpl<int32_t>(connRaw);
    case DataType::Int64:
      return MakeZeroCopyVTKArrayImpl<int64_t>(connRaw);
    case DataType::UInt32:
    {
      // Bulk-convert uint32 -> int32
      size_t n = connRaw.NumValues;
      auto arr = vtkSmartPointer<vtkAOSDataArrayTemplate<int32_t>>::New();
      arr->SetNumberOfTuples(static_cast<vtkIdType>(n));
      const uint32_t* src = connRaw.GetPointer<uint32_t>();
      int32_t* dst = arr->GetPointer(0);
      for (size_t i = 0; i < n; i++)
      {
        dst[i] = static_cast<int32_t>(src[i]);
      }
      return arr;
    }
    case DataType::UInt64:
    {
      // Bulk-convert uint64 -> int64
      size_t n = connRaw.NumValues;
      auto arr = vtkSmartPointer<vtkAOSDataArrayTemplate<int64_t>>::New();
      arr->SetNumberOfTuples(static_cast<vtkIdType>(n));
      const uint64_t* src = connRaw.GetPointer<uint64_t>();
      int64_t* dst = arr->GetPointer(0);
      for (size_t i = 0; i < n; i++)
      {
        dst[i] = static_cast<int64_t>(src[i]);
      }
      return arr;
    }
    default:
      throw std::runtime_error("MakeConnectivityArray: unsupported DataType for connectivity");
  }
}

// --- Type-dispatched single-value read from RawArray ---
template <typename OutT>
OutT ReadRawValue(const RawArray& raw, size_t index)
{
  switch (raw.Type)
  {
    case DataType::UInt8:
      return static_cast<OutT>(raw.GetPointer<uint8_t>()[index]);
    case DataType::Int32:
      return static_cast<OutT>(raw.GetPointer<int32_t>()[index]);
    case DataType::Int64:
      return static_cast<OutT>(raw.GetPointer<int64_t>()[index]);
    case DataType::UInt32:
      return static_cast<OutT>(raw.GetPointer<uint32_t>()[index]);
    case DataType::UInt64:
      return static_cast<OutT>(raw.GetPointer<uint64_t>()[index]);
    default:
      return static_cast<OutT>(raw.GetPointer<int32_t>()[index]);
  }
}

int ConvertCellShapeToVTK(CellShape shape)
{
  switch (shape)
  {
    case CellShape::Vertex:
      return VTK_VERTEX;
    case CellShape::Line:
      return VTK_LINE;
    case CellShape::Triangle:
      return VTK_TRIANGLE;
    case CellShape::Quad:
      return VTK_QUAD;
    case CellShape::Tetra:
      return VTK_TETRA;
    case CellShape::Hexahedron:
      return VTK_HEXAHEDRON;
    case CellShape::Wedge:
      return VTK_WEDGE;
    case CellShape::Pyramid:
      return VTK_PYRAMID;
    default:
      throw std::runtime_error("ConvertCellShapeToVTK: unsupported cell shape");
  }
}

} // end anon namespace

vtkSmartPointer<vtkDataArray> VTKBuilder::MakeVTKArray(const RawArray& raw)
{
  switch (raw.Type)
  {
    case DataType::Float32:
      return MakeZeroCopyVTKArrayImpl<float>(raw);
    case DataType::Float64:
      return MakeZeroCopyVTKArrayImpl<double>(raw);
    case DataType::Int8:
      return MakeZeroCopyVTKArrayImpl<int8_t>(raw);
    case DataType::Int16:
      return MakeZeroCopyVTKArrayImpl<int16_t>(raw);
    case DataType::Int32:
      return MakeZeroCopyVTKArrayImpl<int32_t>(raw);
    case DataType::Int64:
      return MakeZeroCopyVTKArrayImpl<int64_t>(raw);
    case DataType::UInt8:
      return MakeZeroCopyVTKArrayImpl<uint8_t>(raw);
    case DataType::UInt16:
      return MakeZeroCopyVTKArrayImpl<uint16_t>(raw);
    case DataType::UInt32:
      return MakeZeroCopyVTKArrayImpl<uint32_t>(raw);
    case DataType::UInt64:
      return MakeZeroCopyVTKArrayImpl<uint64_t>(raw);
    default:
      throw std::runtime_error("VTKBuilder::MakeVTKArray: unknown DataType");
  }
}

// --- Pre-Finalize: just record data and operations ---

size_t VTKBuilder::CreateArray(const RawArray& raw)
{
  if (!raw.IsValid())
  {
    return InvalidToken;
  }

  size_t token = this->AllocToken();
  this->StoredArrays[token] = raw;
  return token;
}

size_t VTKBuilder::CreateUniformCoordinates(const int dims[3],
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

size_t VTKBuilder::CreateRectilinearCoordinates(size_t xToken, size_t yToken, size_t zToken)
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

size_t VTKBuilder::CreateCompositeCoordinates(size_t xToken, size_t yToken, size_t zToken)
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

size_t VTKBuilder::CreateStructuredCellSet(const int dims[3])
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

size_t VTKBuilder::CreateSingleTypeCellSet(CellShape shape, int vertsPerCell, size_t connToken)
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

size_t VTKBuilder::CreateExplicitCellSet(size_t typesToken, size_t nVertsToken, size_t connToken)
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

size_t VTKBuilder::CreateDataSet()
{
  size_t token = this->AllocToken();
  this->DataSetTokens.push_back(token);
  return token;
}

void VTKBuilder::SetCoordinateSystem(size_t dsToken, size_t coordToken)
{
  if (coordToken == InvalidToken)
  {
    return;
  }
  this->DeferredCoordSystems.push_back({ dsToken, coordToken });
}

void VTKBuilder::SetCellSet(size_t dsToken, size_t cellSetToken)
{
  if (cellSetToken == InvalidToken)
  {
    return;
  }
  this->DeferredCellSets.push_back({ dsToken, cellSetToken });
}

void VTKBuilder::AddField(size_t dsToken,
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

void VTKBuilder::AddPartition(size_t dsToken)
{
  this->PartitionTokens.push_back(dsToken);
}

size_t VTKBuilder::GetArrayNumberOfValues(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumValues;
}

int VTKBuilder::GetArrayNumberOfComponents(size_t arrayToken) const
{
  auto it = this->StoredArrays.find(arrayToken);
  if (it == this->StoredArrays.end())
  {
    return 0;
  }
  return it->second.NumComponents;
}

void VTKBuilder::Reset()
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

// --- Finalize: build all VTK objects from populated data ---

void VTKBuilder::Finalize()
{
  this->DataSetsVec.clear();
  this->DataSetTokenMap.clear();

  // Build per-dataset lookup: dsToken -> coordToken, dsToken -> cellSetToken
  std::unordered_map<size_t, size_t> dsToCoord;
  std::unordered_map<size_t, size_t> dsToCellSet;

  for (auto& dc : this->DeferredCoordSystems)
  {
    dsToCoord[dc.DataSetToken] = dc.CoordToken;
  }
  for (auto& dcs : this->DeferredCellSets)
  {
    dsToCellSet[dcs.DataSetToken] = dcs.CellSetToken;
  }

  // For each dataset token, determine the VTK type and create it
  for (auto dsToken : this->DataSetTokens)
  {
    size_t index = this->DataSetsVec.size();
    this->DataSetTokenMap[dsToken] = index;

    // Look up coord and cell set entries
    CoordEntry::Type coordType = CoordEntry::Type::Array;
    CoordEntry* coordEntry = nullptr;
    auto coordIt = dsToCoord.find(dsToken);
    if (coordIt != dsToCoord.end())
    {
      auto ceIt = this->StoredCoords.find(coordIt->second);
      if (ceIt != this->StoredCoords.end())
      {
        coordEntry = &ceIt->second;
        coordType = ceIt->second.EntryType;
      }
      else
      {
        // Plain array token as coordinate - treat as Array type
        coordType = CoordEntry::Type::Array;
      }
    }

    CellSetEntry::Type cellSetType = CellSetEntry::Type::Structured;
    CellSetEntry* cellSetEntry = nullptr;
    auto csIt = dsToCellSet.find(dsToken);
    if (csIt != dsToCellSet.end())
    {
      auto seIt = this->StoredCellSets.find(csIt->second);
      if (seIt != this->StoredCellSets.end())
      {
        cellSetEntry = &seIt->second;
        cellSetType = seIt->second.EntryType;
      }
    }

    // Determine VTK dataset type
    if (cellSetType == CellSetEntry::Type::Structured)
    {
      if (coordType == CoordEntry::Type::Uniform && coordEntry)
      {
        // vtkImageData
        auto imageData = vtkSmartPointer<vtkImageData>::New();
        imageData->SetDimensions(coordEntry->Dims[0], coordEntry->Dims[1], coordEntry->Dims[2]);
        imageData->SetOrigin(coordEntry->Origin[0], coordEntry->Origin[1], coordEntry->Origin[2]);
        imageData->SetSpacing(
          coordEntry->Spacing[0], coordEntry->Spacing[1], coordEntry->Spacing[2]);
        this->DataSetsVec.push_back(imageData);
      }
      else if (coordType == CoordEntry::Type::Rectilinear && coordEntry)
      {
        // vtkRectilinearGrid
        auto rectGrid = vtkSmartPointer<vtkRectilinearGrid>::New();
        auto xIt = this->StoredArrays.find(coordEntry->XToken);
        auto yIt = this->StoredArrays.find(coordEntry->YToken);
        auto zIt = this->StoredArrays.find(coordEntry->ZToken);
        if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
            zIt == this->StoredArrays.end())
        {
          throw std::runtime_error("VTKBuilder::Finalize: invalid rectilinear coord tokens");
        }
        auto xArr = this->MakeVTKArray(xIt->second);
        auto yArr = this->MakeVTKArray(yIt->second);
        auto zArr = this->MakeVTKArray(zIt->second);
        rectGrid->SetDimensions(static_cast<int>(xIt->second.NumValues),
                                static_cast<int>(yIt->second.NumValues),
                                static_cast<int>(zIt->second.NumValues));
        rectGrid->SetXCoordinates(xArr);
        rectGrid->SetYCoordinates(yArr);
        rectGrid->SetZCoordinates(zArr);
        this->DataSetsVec.push_back(rectGrid);
      }
      else
      {
        // vtkStructuredGrid (Composite/Array coords + structured cell set)
        auto structGrid = vtkSmartPointer<vtkStructuredGrid>::New();

        // Set dimensions from cell set entry
        if (cellSetEntry)
        {
          structGrid->SetDimensions(
            cellSetEntry->Dims[0], cellSetEntry->Dims[1], cellSetEntry->Dims[2]);
        }

        // Build vtkPoints from coordinate data
        auto points = vtkSmartPointer<vtkPoints>::New();
        if (coordEntry && coordType == CoordEntry::Type::Composite)
        {
          // Three separate component arrays that need interleaving
          auto xIt = this->StoredArrays.find(coordEntry->XToken);
          auto yIt = this->StoredArrays.find(coordEntry->YToken);
          auto zIt = this->StoredArrays.find(coordEntry->ZToken);
          if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
              zIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid composite coord tokens");
          }
          if (xIt->second.Type == DataType::Float32)
          {
            auto soaArr = MakeSOAPointsArray<float>(xIt->second, yIt->second, zIt->second);
            points->SetData(soaArr);
          }
          else
          {
            auto soaArr = MakeSOAPointsArray<double>(xIt->second, yIt->second, zIt->second);
            points->SetData(soaArr);
          }
        }
        else if (coordIt != dsToCoord.end())
        {
          // Plain array token for coordinates (interleaved xyz)
          auto arrIt = this->StoredArrays.find(coordIt->second);
          if (arrIt != this->StoredArrays.end())
          {
            auto vtkArr = this->MakeVTKArray(arrIt->second);
            vtkArr->SetNumberOfComponents(3);
            points->SetData(vtkArr);
          }
        }
        structGrid->SetPoints(points);
        this->DataSetsVec.push_back(structGrid);
      }
    }
    else
    {
      // SingleType or Explicit -> vtkUnstructuredGrid
      auto ugrid = vtkSmartPointer<vtkUnstructuredGrid>::New();

      // Build points from coordinate data
      auto points = vtkSmartPointer<vtkPoints>::New();
      if (coordEntry)
      {
        if (coordType == CoordEntry::Type::Composite)
        {
          auto xIt = this->StoredArrays.find(coordEntry->XToken);
          auto yIt = this->StoredArrays.find(coordEntry->YToken);
          auto zIt = this->StoredArrays.find(coordEntry->ZToken);
          if (xIt == this->StoredArrays.end() || yIt == this->StoredArrays.end() ||
              zIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid composite coord tokens");
          }
          if (xIt->second.Type == DataType::Float32)
          {
            auto soaArr = MakeSOAPointsArray<float>(xIt->second, yIt->second, zIt->second);
            points->SetData(soaArr);
          }
          else
          {
            auto soaArr = MakeSOAPointsArray<double>(xIt->second, yIt->second, zIt->second);
            points->SetData(soaArr);
          }
        }
        else if (coordType == CoordEntry::Type::Rectilinear)
        {
          throw std::runtime_error("VTKBuilder::Finalize: rectilinear coords with "
                                   "unstructured cell set is not supported");
        }
        else if (coordType == CoordEntry::Type::Uniform)
        {
          throw std::runtime_error("VTKBuilder::Finalize: uniform coords with "
                                   "unstructured cell set is not supported");
        }
      }
      else if (coordIt != dsToCoord.end())
      {
        // Plain array token for coordinates
        auto arrIt = this->StoredArrays.find(coordIt->second);
        if (arrIt != this->StoredArrays.end())
        {
          auto vtkArr = this->MakeVTKArray(arrIt->second);
          vtkArr->SetNumberOfComponents(3);
          points->SetData(vtkArr);
        }
      }
      ugrid->SetPoints(points);

      // Build cell array from connectivity
      if (cellSetEntry)
      {
        if (cellSetType == CellSetEntry::Type::SingleType)
        {
          auto connIt = this->StoredArrays.find(cellSetEntry->ConnToken);
          if (connIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid connectivity token");
          }
          const auto& connRaw = connIt->second;
          int vtkCellType = ConvertCellShapeToVTK(cellSetEntry->Shape);
          int vpc = cellSetEntry->VertsPerCell;

          auto connArr = MakeConnectivityArray(connRaw);
          auto cellArray = vtkSmartPointer<vtkCellArray>::New();
          cellArray->SetData(static_cast<vtkIdType>(vpc), connArr);
          ugrid->SetCells(vtkCellType, cellArray);
        }
        else if (cellSetType == CellSetEntry::Type::Explicit)
        {
          auto typesIt = this->StoredArrays.find(cellSetEntry->TypesToken);
          auto nVertsIt = this->StoredArrays.find(cellSetEntry->NVertsToken);
          auto connIt = this->StoredArrays.find(cellSetEntry->ConnTokenExplicit);
          if (typesIt == this->StoredArrays.end() || nVertsIt == this->StoredArrays.end() ||
              connIt == this->StoredArrays.end())
          {
            throw std::runtime_error("VTKBuilder::Finalize: invalid explicit cell set tokens");
          }

          const auto& typesRaw = typesIt->second;
          const auto& nVertsRaw = nVertsIt->second;
          const auto& connRaw = connIt->second;

          vtkIdType nCells = static_cast<vtkIdType>(typesRaw.NumValues);

          // Pass 1: Build cell types array
          auto cellTypes = vtkSmartPointer<vtkUnsignedCharArray>::New();
          cellTypes->SetNumberOfValues(nCells);
          for (vtkIdType c = 0; c < nCells; c++)
          {
            uint8_t fidesType = ReadRawValue<uint8_t>(typesRaw, static_cast<size_t>(c));
            int vtkCT = ConvertCellShapeToVTK(static_cast<CellShape>(fidesType));
            cellTypes->SetValue(c, static_cast<unsigned char>(vtkCT));
          }

          // Pass 2: Build offsets array via prefix sum over nVerts.
          // Use the same integer width as connectivity for typed storage.
          bool use64 = (connRaw.Type == DataType::Int64 || connRaw.Type == DataType::UInt64);
          vtkSmartPointer<vtkDataArray> offsets;
          if (use64)
          {
            auto oArr = vtkSmartPointer<vtkAOSDataArrayTemplate<int64_t>>::New();
            oArr->SetNumberOfTuples(nCells + 1);
            int64_t* oPtr = oArr->GetPointer(0);
            oPtr[0] = 0;
            for (vtkIdType c = 0; c < nCells; c++)
            {
              int64_t nv = ReadRawValue<int64_t>(nVertsRaw, static_cast<size_t>(c));
              oPtr[c + 1] = oPtr[c] + nv;
            }
            offsets = oArr;
          }
          else
          {
            auto oArr = vtkSmartPointer<vtkAOSDataArrayTemplate<int32_t>>::New();
            oArr->SetNumberOfTuples(nCells + 1);
            int32_t* oPtr = oArr->GetPointer(0);
            oPtr[0] = 0;
            for (vtkIdType c = 0; c < nCells; c++)
            {
              int32_t nv = ReadRawValue<int32_t>(nVertsRaw, static_cast<size_t>(c));
              oPtr[c + 1] = oPtr[c] + nv;
            }
            offsets = oArr;
          }

          // Pass 3: Connectivity (bulk, zero-copy when possible)
          auto connArr = MakeConnectivityArray(connRaw);

          auto cellArray = vtkSmartPointer<vtkCellArray>::New();
          cellArray->SetData(offsets, connArr);
          ugrid->SetCells(cellTypes, cellArray);
        }
      }

      this->DataSetsVec.push_back(ugrid);
    }
  }

  // Apply fields to all datasets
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

    auto vtkArr = this->MakeVTKArray(arrIt->second);
    vtkArr->SetName(df.Name.c_str());

    auto& ds = this->DataSetsVec[dsIt->second];
    switch (df.Assoc)
    {
      case FieldAssociation::Points:
        ds->GetPointData()->AddArray(vtkArr);
        break;
      case FieldAssociation::Cells:
        ds->GetCellData()->AddArray(vtkArr);
        break;
      case FieldAssociation::WholeDataSet:
        ds->GetFieldData()->AddArray(vtkArr);
        break;
    }
  }
}

vtkSmartPointer<vtkPartitionedDataSet> VTKBuilder::GetResult()
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  unsigned int idx = 0;
  for (auto token : this->PartitionTokens)
  {
    auto it = this->DataSetTokenMap.find(token);
    if (it != this->DataSetTokenMap.end())
    {
      pds->SetPartition(idx++, this->DataSetsVec[it->second]);
    }
  }
  return pds;
}

} // namespace fides
