//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Only compiled when FIDES_USE_VTK is enabled (guarded by CMakeLists.txt).

#include <fides/vtk/FidesDataSetWriterVTK.h>

#include <vtkArrayDispatch.h>
#include <vtkCellArray.h>
#include <vtkCellAttribute.h>
#include <vtkCellData.h>
#include <vtkCellGrid.h>
#include <vtkCellType.h>
#include <vtkCellTypes.h>
#include <vtkDGCell.h>
#include <vtkDataArray.h>
#include <vtkDataArrayRange.h>
#include <vtkDataSet.h>
#include <vtkDataSetAttributes.h>
#include <vtkImageData.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkRectilinearGrid.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkStructuredGrid.h>
#include <vtkUnsignedCharArray.h>
#include <vtkUnstructuredGrid.h>

#include <algorithm>
#include <cstring>
#include <stdexcept>

namespace fides
{

namespace
{

/// One- or two-pair vertex-index swap applied per cell when remapping
/// VTK_VOXEL / VTK_PIXEL connectivity to VTK_HEXAHEDRON / VTK_QUAD.
struct CellVertexRemap
{
  int FirstPairA;
  int FirstPairB;
  int SecondPairA; // -1 if no second pair (e.g. pixel)
  int SecondPairB;
};
// VTK_VOXEL ordering walks ijk monotonically; VTK_HEXAHEDRON walks the
// bottom face CCW then the top face CCW. The two layouts differ by
// swapping vertices 2<->3 on the bottom face and 6<->7 on the top.
constexpr CellVertexRemap RemapVoxelToHex = { 2, 3, 6, 7 };
// VTK_PIXEL -> VTK_QUAD differs by a single swap on the one face.
constexpr CellVertexRemap RemapPixelToQuad = { 2, 3, -1, -1 };

/// The remap that turns a cell of \c vtkType into a hex or quad, or null.
const CellVertexRemap* GetVoxelPixelRemap(unsigned char vtkType)
{
  switch (vtkType)
  {
    case VTK_VOXEL:
      return &RemapVoxelToHex;
    case VTK_PIXEL:
      return &RemapPixelToQuad;
    default:
      return nullptr;
  }
}

/// Wrap a VTK data array into a RawArray (zero-copy; keeps the vtkDataArray alive).
RawArray WrapVTKArray(vtkDataArray* arr)
{
  if (!arr)
  {
    return RawArray();
  }

  int numComp = arr->GetNumberOfComponents();
  vtkIdType numTuples = arr->GetNumberOfTuples();

  DataType dtype;
  int vtkElemType = arr->GetDataType();

  switch (vtkElemType)
  {
    case VTK_FLOAT:
      dtype = DataType::Float32;
      break;
    case VTK_DOUBLE:
      dtype = DataType::Float64;
      break;
    case VTK_INT:
      dtype = DataType::Int32;
      break;
    case VTK_LONG_LONG:
      dtype = DataType::Int64;
      break;
    case VTK_SHORT:
      dtype = DataType::Int16;
      break;
    case VTK_SIGNED_CHAR:
    case VTK_CHAR:
      dtype = DataType::Int8;
      break;
    case VTK_UNSIGNED_CHAR:
      dtype = DataType::UInt8;
      break;
    case VTK_UNSIGNED_SHORT:
      dtype = DataType::UInt16;
      break;
    case VTK_UNSIGNED_INT:
      dtype = DataType::UInt32;
      break;
    case VTK_LONG:
      dtype = (sizeof(long) == 8) ? DataType::Int64 : DataType::Int32;
      break;
    case VTK_UNSIGNED_LONG:
      dtype = (sizeof(long) == 8) ? DataType::UInt64 : DataType::UInt32;
      break;
    case VTK_UNSIGNED_LONG_LONG:
      dtype = DataType::UInt64;
      break;
    case VTK_ID_TYPE:
      // vtkIdType is a platform-dependent signed integer (typically int64_t
      // on 64-bit builds, int32_t when VTK_USE_64BIT_IDS is off). Map to
      // whichever underlying integer it is, since the byte layout is what
      // ADIOS2 actually sees.
      dtype = (sizeof(vtkIdType) == 8) ? DataType::Int64 : DataType::Int32;
      break;
    default:
      throw std::runtime_error("WrapVTKArray: unsupported VTK data type " +
                               std::to_string(vtkElemType));
  }

  // Zero-copy: the shared_ptr custom deleter holds a vtkSmartPointer to keep
  // the VTK array alive as long as the RawArray exists.
  vtkSmartPointer<vtkDataArray> ref = arr;
  std::shared_ptr<void> buf(arr->GetVoidPointer(0), [ref](void*) {});

  return RawArray(std::move(buf), static_cast<size_t>(numTuples), numComp, dtype);
}

/// Extract coordinates from a VTK points array as an explicit RawArray (Nx3 interleaved).
/// Zero-copy: delegates to WrapVTKArray which keeps the underlying vtkDataArray alive.
RawArray ExtractPoints(vtkPoints* points)
{
  if (!points || points->GetNumberOfPoints() == 0)
  {
    return RawArray();
  }

  return WrapVTKArray(points->GetData());
}

/// Swap the vertices of each VTK_VOXEL / VTK_PIXEL cell in \c conn (cell
/// \c c has \c numVerts[c] vertices) into hex / quad order.
template <typename ValueT>
void RemapVoxelPixelVertices(ValueT* conn,
                             const unsigned char* types,
                             const int32_t* numVerts,
                             vtkIdType nCells)
{
  size_t base = 0;
  for (vtkIdType c = 0; c < nCells; c++)
  {
    if (const CellVertexRemap* remap = GetVoxelPixelRemap(types[c]))
    {
      auto at = [&](int v) -> ValueT& { return conn[base + static_cast<size_t>(v)]; };
      std::swap(at(remap->FirstPairA), at(remap->FirstPairB));
      if (remap->SecondPairA >= 0)
      {
        std::swap(at(remap->SecondPairA), at(remap->SecondPairB));
      }
    }
    base += static_cast<size_t>(numVerts[c]);
  }
}

/// Fill the explicit cell arrays of \c pi from \c ugrid. VTK_VOXEL and
/// VTK_PIXEL cells are written as VTK_HEXAHEDRON and VTK_QUAD: the same
/// topology, but VTK's ijk vertex order instead of the CCW order that fides
/// and Viskores use. Zero-copy unless the grid has such cells, or its cell
/// types are not stored as a plain byte array.
void ExtractUnstructuredCells(vtkUnstructuredGrid* ugrid, PartitionInfo& pi)
{
  const vtkIdType nCells = ugrid->GetNumberOfCells();
  vtkCellArray* cells = ugrid->GetCells();
  vtkDataArray* typesArr = ugrid->GetCellTypes();
  if (nCells == 0 || !cells || !typesArr)
  {
    // Points but no cells: the arrays stay empty, and the writer puts
    // empty blocks with the element types of the other partitions.
    return;
  }

  // SetCells(type, cells) stores the types as a vtkConstantArray, which has
  // no buffer to share.
  auto* byteTypes = vtkUnsignedCharArray::SafeDownCast(typesArr);
  RawArray types;
  const unsigned char* typePtr = nullptr;
  if (byteTypes)
  {
    types = WrapVTKArray(byteTypes);
    typePtr = byteTypes->GetPointer(0);
  }
  else
  {
    types = AllocateRawArray<uint8_t>(static_cast<size_t>(nCells), 1);
    uint8_t* dst = types.GetWritePointer<uint8_t>();
    for (vtkIdType c = 0; c < nCells; c++)
    {
      dst[c] = static_cast<uint8_t>(typesArr->GetComponent(c, 0));
    }
    typePtr = dst;
  }

  // Num verts: derived from VTK's offsets array (offsets[c+1] - offsets[c]).
  // TODO: The fides schema currently stores per-cell vertex counts, but
  // both VTK and Viskores natively store offsets (cumulative indices into
  // the connectivity array). This forces a conversion here on write, and
  // the inverse conversion on read for both backends (VTKBuilder does a
  // prefix sum, and the Viskores reader calls ScanExtended). If the schema
  // were extended to also support an "offsets" array, this loop and the
  // corresponding ones on the read side could be eliminated, allowing a
  // zero-copy of cells->GetOffsetsArray() instead.
  vtkDataArray* offsetsArr = cells->GetOffsetsArray();
  auto nVertsRaw = AllocateRawArray<int32_t>(static_cast<size_t>(nCells), 1);
  int32_t* nVertsBuf = nVertsRaw.GetWritePointer<int32_t>();

  auto computeNumVerts = [&](auto* typedOffsets) {
    auto offsets = vtk::DataArrayValueRange<1>(typedOffsets);
    for (vtkIdType c = 0; c < nCells; c++)
    {
      nVertsBuf[c] = static_cast<int32_t>(offsets[c + 1] - offsets[c]);
    }
  };

  using Dispatcher = vtkArrayDispatch::DispatchByValueType<vtkArrayDispatch::Integrals>;
  if (!Dispatcher::Execute(offsetsArr, computeNumVerts))
  {
    // Fallback for unexpected types
    for (vtkIdType c = 0; c < nCells; c++)
    {
      nVertsBuf[c] =
        static_cast<int32_t>(offsetsArr->GetComponent(c + 1, 0) - offsetsArr->GetComponent(c, 0));
    }
  }
  pi.ExplicitNumVerts = nVertsRaw;

  vtkDataArray* connArr = cells->GetConnectivityArray();
  const bool hasVoxelOrPixel =
    std::any_of(typePtr, typePtr + nCells, [](unsigned char t) { return GetVoxelPixelRemap(t); });
  if (!hasVoxelOrPixel)
  {
    // CellShape values match VTK cell type constants, so the bytes are
    // written as they are.
    pi.ExplicitCellTypes = types;
    pi.ExplicitConnectivity = WrapVTKArray(connArr);
    return;
  }

  auto newTypes = AllocateRawArray<uint8_t>(static_cast<size_t>(nCells), 1);
  uint8_t* newTypePtr = newTypes.GetWritePointer<uint8_t>();
  for (vtkIdType c = 0; c < nCells; c++)
  {
    unsigned char t = typePtr[c];
    if (t == VTK_VOXEL)
    {
      t = VTK_HEXAHEDRON;
    }
    else if (t == VTK_PIXEL)
    {
      t = VTK_QUAD;
    }
    newTypePtr[c] = t;
  }

  RawArray newConn;
  const size_t nConn = static_cast<size_t>(connArr->GetNumberOfValues());
  auto remapTyped = [&](auto* typedConn) {
    using ValueT = typename std::remove_pointer<decltype(typedConn)>::type::ValueType;
    newConn = AllocateRawArray<ValueT>(nConn, 1);
    ValueT* dst = newConn.GetWritePointer<ValueT>();
    auto src = vtk::DataArrayValueRange<1>(typedConn);
    std::copy(src.begin(), src.end(), dst);
    RemapVoxelPixelVertices(dst, typePtr, nVertsBuf, nCells);
  };
  if (!Dispatcher::Execute(connArr, remapTyped))
  {
    newConn = AllocateRawArray<int64_t>(nConn, 1);
    int64_t* dst = newConn.GetWritePointer<int64_t>();
    for (size_t i = 0; i < nConn; i++)
    {
      dst[i] = static_cast<int64_t>(connArr->GetComponent(static_cast<vtkIdType>(i), 0));
    }
    RemapVoxelPixelVertices(dst, typePtr, nVertsBuf, nCells);
  }
  pi.ExplicitCellTypes = newTypes;
  pi.ExplicitConnectivity = newConn;
}

/// Returns true if the array name is a VTK ghost array that should be skipped.
/// Full ghost support is deferred to a future release.
bool IsGhostArray(const char* name)
{
  if (!name)
  {
    return false;
  }
  return (std::strcmp(name, "vtkGhostType") == 0 || std::strcmp(name, "vtkGhostCell") == 0);
}

/// Extract fields from VTK point/cell data.
void ExtractFields(vtkDataSet* ds,
                   std::vector<FieldInfo>& fields,
                   const std::set<std::string>& fieldsToWrite)
{
  bool filterFields = !fieldsToWrite.empty();

  // Point data
  vtkPointData* pd = ds->GetPointData();
  if (pd)
  {
    for (int i = 0; i < pd->GetNumberOfArrays(); i++)
    {
      vtkDataArray* arr = pd->GetArray(i);
      if (!arr || !arr->GetName())
      {
        continue;
      }
      if (IsGhostArray(arr->GetName()))
      {
        continue;
      }
      std::string name = arr->GetName();
      if (filterFields && fieldsToWrite.find(name) == fieldsToWrite.end())
      {
        continue;
      }
      FieldInfo fi;
      fi.Name = name;
      fi.Association = FieldAssociation::Points;
      fi.Data = WrapVTKArray(arr);
      fields.push_back(std::move(fi));
    }
  }

  // Cell data
  vtkCellData* cd = ds->GetCellData();
  if (cd)
  {
    for (int i = 0; i < cd->GetNumberOfArrays(); i++)
    {
      vtkDataArray* arr = cd->GetArray(i);
      if (!arr || !arr->GetName())
      {
        continue;
      }
      if (IsGhostArray(arr->GetName()))
      {
        continue;
      }
      std::string name = arr->GetName();
      if (filterFields && fieldsToWrite.find(name) == fieldsToWrite.end())
      {
        continue;
      }
      FieldInfo fi;
      fi.Name = name;
      fi.Association = FieldAssociation::Cells;
      fi.Data = WrapVTKArray(arr);
      fields.push_back(std::move(fi));
    }
  }
}

} // end anon namespace

/// Build a CellGridPartitionInfo::RoleArray for one (role, array) entry
/// of cell type \c cellType. The group is the vtkCellGrid array-group the
/// array belongs to (looked up via the precomputed \c arrayLocations map),
/// except that an array in the group of another cell type is named under
/// \c cellType. The name is the vtkDataArray's own name. Zero-copy via
/// WrapVTKArray. Returns false (leaving \c out untouched) when the entry is
/// not a vtkDataArray.
///
/// The group becomes part of the ADIOS2 variable name, and the ADIOS2
/// attributes that hold the variable names are shared by the cell-grid
/// items of a collection. vtkUnstructuredGridToCellGrid gives the cell
/// types of a grid one shared array per cell- or point-data array, which
/// \c arrayLocations (vtkCellGrid::MapArrayLocations) places in the group of
/// just one of them (which one depends on hash order), while a grid with
/// only one of those cell types has it in that type's group. Naming the
/// array after the role's own cell type makes the name independent of hash
/// order and of the other cell types of the grid. The cost: a shared array
/// is written, and read back, once per cell type that uses it.
///
/// The array keeps its own group when the new name would be taken by
/// another array: one of that name in the cell type's own group (the same
/// array there is fine; the converter adds a shared array to the group of
/// every cell type using it), or one already renamed to it in this
/// partition (\c renamed, which maps the new variable names to their
/// arrays). One variable must hold one array: the writer puts each
/// variable name once per partition.
bool BuildRoleArray(vtkCellGrid* cg,
                    vtkStringToken cellType,
                    vtkAbstractArray* array,
                    const std::unordered_map<vtkAbstractArray*, vtkStringToken>& arrayLocations,
                    std::unordered_map<std::string, vtkAbstractArray*>& renamed,
                    CellGridPartitionInfo::RoleArray& out)
{
  auto* arr = vtkDataArray::SafeDownCast(array);
  if (!arr)
  {
    return false;
  }
  if (arr->GetName())
  {
    out.ArrayName = arr->GetName();
  }
  auto locIt = arrayLocations.find(arr);
  if (locIt != arrayLocations.end())
  {
    out.Group = locIt->second.Data();
    if (arr->GetName() && locIt->second != cellType && cg->GetCellType(locIt->second) != nullptr)
    {
      auto* typeGroup = cg->FindAttributes(cellType);
      auto* sameName = typeGroup ? typeGroup->GetAbstractArray(arr->GetName()) : nullptr;
      const std::string varName = std::string(cellType.Data()) + "/" + arr->GetName();
      auto taken = renamed.find(varName);
      if ((sameName == nullptr || sameName == arr) &&
          (taken == renamed.end() || taken->second == arr))
      {
        out.Group = cellType.Data();
        renamed[varName] = arr;
      }
    }
  }
  out.Data = WrapVTKArray(arr);
  return true;
}

/// Extract structural metadata (cell types + per-attribute /
/// per-(attr,ct) DOF info), every attribute array role, and the
/// shape attribute's vtkDGCell source spec from a vtkCellGrid into a
/// CellGridPartitionInfo.
CellGridPartitionInfo ExtractCellGridPartition(vtkCellGrid* cg)
{
  CellGridPartitionInfo info;

  // Cell types and their shape names.
  const auto cellTypeNames = cg->GetCellTypes();
  info.CellTypes.reserve(cellTypeNames.size());
  for (const auto& ctName : cellTypeNames)
  {
    CellGridPartitionInfo::CellTypeEntry entry;
    entry.CellTypeName = ctName;
    vtkStringToken ctToken(ctName);
    if (auto* dgCell = vtkDGCell::SafeDownCast(cg->GetCellType(ctToken)))
    {
      entry.ShapeName = vtkDGCell::GetShapeName(dgCell->GetShape()).Data();
    }
    info.CellTypes.push_back(std::move(entry));
  }

  // Precompute array -> group lookup once; every role on every
  // (attribute, cell-type) pair queries it.
  std::unordered_map<vtkAbstractArray*, vtkStringToken> arrayLocations;
  cg->MapArrayLocations(arrayLocations);
  // Variable names given to arrays named after another cell type than the
  // one whose group holds them (see BuildRoleArray).
  std::unordered_map<std::string, vtkAbstractArray*> renamed;

  auto attrs = cg->GetCellAttributeList();
  vtkCellAttribute* shapeAttr = cg->GetShapeAttribute();
  info.Attributes.reserve(attrs.size());
  for (const auto& attr : attrs)
  {
    CellGridPartitionInfo::Attribute attrInfo;
    attrInfo.Name = attr->GetName().Data();
    attrInfo.Space = attr->GetSpace().Data();
    attrInfo.Components = attr->GetNumberOfComponents();
    attrInfo.IsShape = (attr.GetPointer() == shapeAttr);

    for (const auto& ctEntry : info.CellTypes)
    {
      vtkStringToken ctToken(ctEntry.CellTypeName);
      auto cellTypeInfo = attr->GetCellTypeInfo(ctToken);
      // Skip cell types this attribute isn't defined on. We use an empty
      // FunctionSpace token as the signal — matches the reader, which
      // gates per-(attr,ct) reads on a non-empty function_space ADIOS2
      // attribute.
      if (!cellTypeInfo.FunctionSpace.IsValid() || cellTypeInfo.FunctionSpace.Data().empty())
      {
        continue;
      }

      CellGridPartitionInfo::AttributePerType perType;
      perType.CellTypeName = ctEntry.CellTypeName;
      perType.FunctionSpace = cellTypeInfo.FunctionSpace.Data();
      perType.Basis = cellTypeInfo.Basis.IsValid() ? cellTypeInfo.Basis.Data() : std::string();
      perType.Order = cellTypeInfo.Order;
      if (cellTypeInfo.DOFSharing.IsValid())
      {
        perType.DOFSharing = cellTypeInfo.DOFSharing.Data();
      }

      // Every attribute array role (values, connectivity, ...). Role
      // tokens always carry their string data here since they were
      // created from role-name strings.
      for (const auto& rolePair : cellTypeInfo.ArraysByRole)
      {
        if (!rolePair.first.HasData())
        {
          continue;
        }
        CellGridPartitionInfo::RoleArray roleArray;
        if (BuildRoleArray(cg, ctToken, rolePair.second, arrayLocations, renamed, roleArray))
        {
          perType.Roles[rolePair.first.Data()] = std::move(roleArray);
        }
      }

      // The shape attribute also owns the vtkDGCell source spec, which
      // lives outside ArraysByRole: NodalGhostMarks (emitted as the
      // "ghost-node" role), Offset, and Blanked.
      if (attrInfo.IsShape)
      {
        if (auto* dgCell = vtkDGCell::SafeDownCast(cg->GetCellType(ctToken)))
        {
          const auto& spec = dgCell->GetCellSpec();
          perType.Offset = static_cast<int64_t>(spec.Offset);
          perType.Blanked = spec.Blanked;
          if (spec.NodalGhostMarks)
          {
            CellGridPartitionInfo::RoleArray ghost;
            if (BuildRoleArray(cg, ctToken, spec.NodalGhostMarks, arrayLocations, renamed, ghost))
            {
              if (ghost.ArrayName.empty())
              {
                ghost.ArrayName = "ghost-node";
              }
              perType.Roles["ghost-node"] = std::move(ghost);
            }
          }
        }
      }

      attrInfo.PerCellType.push_back(std::move(perType));
    }
    info.Attributes.push_back(std::move(attrInfo));
  }

  return info;
}

VTKExtraction ExtractVTKPartitions(vtkPartitionedDataSet* dataSets,
                                   const std::set<std::string>& fieldsToWrite)
{
  VTKExtraction result;
  if (!dataSets)
  {
    return result;
  }

  unsigned int nParts = dataSets->GetNumberOfPartitions();
  for (unsigned int i = 0; i < nParts; i++)
  {
    vtkDataObject* obj = dataSets->GetPartitionAsDataObject(i);
    if (!obj)
    {
      continue;
    }

    if (auto* cg = vtkCellGrid::SafeDownCast(obj))
    {
      result.CellGrids.push_back(ExtractCellGridPartition(cg));
      continue;
    }

    auto* ds = vtkDataSet::SafeDownCast(obj);
    if (!ds || ds->GetNumberOfPoints() == 0)
    {
      continue;
    }

    PartitionInfo pi;

    if (auto* imageData = vtkImageData::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Uniform;
      pi.Cells = PartitionInfo::CellType::Structured;

      int dims[3];
      imageData->GetDimensions(dims);
      double origin[3];
      imageData->GetOrigin(origin);
      double spacing[3];
      imageData->GetSpacing(spacing);
      int extent[6];
      imageData->GetExtent(extent);

      for (int j = 0; j < 3; j++)
      {
        pi.Dims[j] = static_cast<size_t>(dims[j]);
        pi.Origin[j] = origin[j];
        pi.Spacing[j] = spacing[j];
        // The lower corner of the extent is at indices 0, 2 and 4
        pi.Start[j] = extent[2 * j];
      }
    }
    else if (auto* rectGrid = vtkRectilinearGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Rectilinear;
      pi.Cells = PartitionInfo::CellType::Structured;

      pi.XCoords = WrapVTKArray(rectGrid->GetXCoordinates());
      pi.YCoords = WrapVTKArray(rectGrid->GetYCoordinates());
      pi.ZCoords = WrapVTKArray(rectGrid->GetZCoordinates());
    }
    else if (auto* structGrid = vtkStructuredGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Explicit;
      pi.Cells = PartitionInfo::CellType::Structured;

      int dims[3];
      structGrid->GetDimensions(dims);
      for (int j = 0; j < 3; j++)
      {
        pi.Dims[j] = static_cast<size_t>(dims[j]);
      }

      pi.ExplicitCoords = ExtractPoints(structGrid->GetPoints());
    }
    else if (auto* ugrid = vtkUnstructuredGrid::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Explicit;
      pi.ExplicitCoords = ExtractPoints(ugrid->GetPoints());
      // Always the explicit (mixed) layout, even when every cell has one
      // shape. VTK has only vtkUnstructuredGrid for both, so a single-type
      // layout would be a guess from the cells a partition happens to have,
      // and partitions or steps would then disagree (e.g. one partition all
      // tets, another tets and hexes). The schema is written once, so the
      // layout must not depend on the cells.
      pi.Cells = PartitionInfo::CellType::Explicit;
      ExtractUnstructuredCells(ugrid, pi);
    }
    else if (auto* pd = vtkPolyData::SafeDownCast(ds))
    {
      pi.Coordinates = PartitionInfo::CoordType::Explicit;
      pi.ExplicitCoords = ExtractPoints(pd->GetPoints());
      pi.Cells = PartitionInfo::CellType::PolyData;

      // Mirror vtkPolyData's four cell arrays directly onto the
      // PartitionInfo (offsets, connectivity) pairs. Any role with no
      // cells stays as a default-constructed (empty) RawArray pair; the
      // writer and reader skip it. Zero-copy throughout: no merging, no
      // strip expansion, no synthetic per-cell type bytes -- the cell
      // type semantics are implicit per role + per-cell vertex count,
      // exactly how vtkCellArray already stores them.
      auto wrapRole = [](vtkCellArray* ca, RawArray& offsetsOut, RawArray& connOut) {
        if (!ca || ca->GetNumberOfCells() == 0)
        {
          return;
        }
        offsetsOut = WrapVTKArray(ca->GetOffsetsArray());
        connOut = WrapVTKArray(ca->GetConnectivityArray());
      };
      wrapRole(pd->GetVerts(), pi.PolyDataVertsOffsets, pi.PolyDataVertsConnectivity);
      wrapRole(pd->GetLines(), pi.PolyDataLinesOffsets, pi.PolyDataLinesConnectivity);
      wrapRole(pd->GetPolys(), pi.PolyDataPolysOffsets, pi.PolyDataPolysConnectivity);
      wrapRole(pd->GetStrips(), pi.PolyDataStripsOffsets, pi.PolyDataStripsConnectivity);
    }
    else
    {
      throw std::runtime_error("FidesDataSetWriter: unsupported VTK dataset type");
    }

    // Extract fields
    ExtractFields(ds, pi.Fields, fieldsToWrite);
    result.DataSets.push_back(std::move(pi));
  }

  // Mixed-kind input is rejected: the writer's bookkeeping (schema,
  // partition offsets, ADIOS2 variable layout) is per-kind, and the
  // upstream pipeline doesn't currently emit a mixed step. If support
  // is needed later, this is the place to lift the restriction.
  if (!result.DataSets.empty() && !result.CellGrids.empty())
  {
    throw std::runtime_error("FidesDataSetWriter: input vtkPartitionedDataSet mixes vtkDataSet and "
                             "vtkCellGrid partitions; this is not supported.");
  }

  return result;
}

} // namespace fides
