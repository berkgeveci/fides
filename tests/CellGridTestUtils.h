//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Shared helpers for the vtkCellGrid write tests: build small DG cell
// grids whose values encode where they came from (cell type, cell, offset),
// and check a grid read back against the options it was built from; build
// grids with vtkUnstructuredGridToCellGrid, and check a grid read back
// against the grid written.

#ifndef tests_CellGridTestUtils_H
#define tests_CellGridTestUtils_H

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <vtkCellAttribute.h>
#include <vtkCellData.h>
#include <vtkCellGrid.h>
#include <vtkCellMetadata.h>
#include <vtkCellType.h>
#include <vtkDataArray.h>
#include <vtkDataSetAttributes.h>
#include <vtkDoubleArray.h>
#include <vtkFiltersCellGrid.h>
#include <vtkFloatArray.h>
#include <vtkIOCellGrid.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkTypeInt32Array.h>
#include <vtkUnstructuredGrid.h>
#include <vtkUnstructuredGridToCellGrid.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <mutex>
#include <optional>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

namespace cgtest
{

inline bool Check(bool condition, const std::string& msg)
{
  if (!condition)
  {
    std::cerr << "FAIL: " << msg << std::endl;
  }
  return condition;
}

/// BP5 outputs are directories; remove_all clears them between runs.
inline void RemoveBP(const std::string& filename)
{
  std::error_code ec;
  std::filesystem::remove_all(filename, ec);
}

/// vtkCellMetadata::NewInstance returns nullptr unless the cellgrid
/// cell-type / responder registries have been populated.
inline void EnsureCellGridRegistration()
{
  static std::once_flag once;
  std::call_once(once, []() {
    vtkFiltersCellGrid::RegisterCellsAndResponders();
    vtkIOCellGrid::RegisterCellsAndResponders();
  });
}

/// Run \c fn and report whether it threw a std::exception whose message
/// contains \c expected.
inline bool Throws(const std::function<void()>& fn,
                   const std::string& expected,
                   const std::string& label)
{
  try
  {
    fn();
  }
  catch (const std::exception& e)
  {
    const std::string what = e.what();
    return Check(what.find(expected) != std::string::npos,
                 label + ": error does not mention '" + expected + "': " + what);
  }
  return Check(false, label + ": expected an exception mentioning '" + expected + "'");
}

inline int NodesPerCell(const std::string& cellType)
{
  return cellType == "vtkDGTet" ? 4 : 8;
}

/// What BuildCellGrid makes. Every cell has its own corner points (no
/// sharing between cells), translated along x by 2 * cell index + Offset.
/// Each scalar is a discontinuous attribute with one value per corner,
/// stored as one tuple of NodesPerCell components per cell.
struct CellGridOptions
{
  std::vector<std::string> CellTypes{ "vtkDGHex" };
  int CellsPerType = 2;
  double Offset = 0.0;
  int ShapeOrder = 1;
  std::vector<std::string> Scalars{ "scalar0" };
  bool FloatScalars = false;
  /// Per cell type cell counts overriding CellsPerType, when not empty.
  std::vector<int> CellCounts;
};

inline int CellsOf(const CellGridOptions& o, size_t ct)
{
  return o.CellCounts.empty() ? o.CellsPerType : o.CellCounts[ct];
}

/// Value of corner \c k of cell \c cell of cell type number \c ct for
/// scalar number \c s.
inline double ScalarValue(const CellGridOptions& o, size_t s, size_t ct, int cell, int k)
{
  return o.Offset + 1000.0 * static_cast<double>(s) + 100.0 * static_cast<double>(ct) +
    cell * NodesPerCell(o.CellTypes[ct]) + k;
}

inline void CornerOf(const std::string& cellType, int k, double xyz[3])
{
  if (cellType == "vtkDGTet")
  {
    xyz[0] = k == 1 ? 1.0 : 0.0;
    xyz[1] = k == 2 ? 1.0 : 0.0;
    xyz[2] = k == 3 ? 1.0 : 0.0;
    return;
  }
  xyz[0] = (k & 1) ? 1.0 : 0.0;
  xyz[1] = (k & 2) ? 1.0 : 0.0;
  xyz[2] = (k & 4) ? 1.0 : 0.0;
}

inline vtkSmartPointer<vtkCellGrid> BuildCellGrid(const CellGridOptions& o)
{
  EnsureCellGridRegistration();
  auto cg = vtkSmartPointer<vtkCellGrid>::New();
  cg->Initialize();

  int totalPoints = 0;
  for (const auto& ct : o.CellTypes)
  {
    vtkCellMetadata::NewInstance(vtkStringToken(ct), cg);
  }
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    totalPoints += CellsOf(o, t) * NodesPerCell(o.CellTypes[t]);
  }

  // All cell types share one points array (DOF sharing on "coordinates").
  auto points = vtkSmartPointer<vtkDoubleArray>::New();
  points->SetName("dg points");
  points->SetNumberOfComponents(3);
  points->SetNumberOfTuples(totalPoints);
  cg->GetAttributes(vtkStringToken("coordinates"))->AddArray(points);

  auto shapeAttr = vtkSmartPointer<vtkCellAttribute>::New();
  shapeAttr->Initialize(vtkStringToken("shape"), vtkStringToken("ℝ³"), 3);
  cg->AddCellAttribute(shapeAttr);
  cg->SetShapeAttribute(shapeAttr);

  std::vector<vtkSmartPointer<vtkCellAttribute>> scalarAttrs;
  for (const auto& s : o.Scalars)
  {
    auto attr = vtkSmartPointer<vtkCellAttribute>::New();
    attr->Initialize(vtkStringToken(s), vtkStringToken("ℝ¹"), 1);
    cg->AddCellAttribute(attr);
    scalarAttrs.push_back(attr);
  }

  int pointBase = 0;
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    const std::string& ct = o.CellTypes[t];
    const int npc = NodesPerCell(ct);
    const int cells = CellsOf(o, t);

    auto conn = vtkSmartPointer<vtkTypeInt32Array>::New();
    conn->SetName("conn");
    conn->SetNumberOfComponents(npc);
    conn->SetNumberOfTuples(cells);
    for (int c = 0; c < cells; ++c)
    {
      for (int k = 0; k < npc; ++k)
      {
        const int p = pointBase + c * npc + k;
        double xyz[3];
        CornerOf(ct, k, xyz);
        points->SetTuple3(p, xyz[0] + 2.0 * c + o.Offset, xyz[1], xyz[2]);
        conn->SetTypedComponent(c, k, p);
      }
    }
    cg->GetAttributes(vtkStringToken(ct))->AddArray(conn);
    pointBase += cells * npc;

    vtkCellAttribute::CellTypeInfo shapeInfo;
    shapeInfo.FunctionSpace = vtkStringToken("HGRAD");
    shapeInfo.Basis = vtkStringToken("C");
    shapeInfo.Order = o.ShapeOrder;
    shapeInfo.DOFSharing = vtkStringToken("coordinates");
    shapeInfo.ArraysByRole[vtkStringToken("values")] = points;
    shapeInfo.ArraysByRole[vtkStringToken("connectivity")] = conn;
    shapeAttr->SetCellTypeInfo(vtkStringToken(ct), shapeInfo);

    for (size_t s = 0; s < o.Scalars.size(); ++s)
    {
      vtkSmartPointer<vtkDataArray> values;
      if (o.FloatScalars)
      {
        values = vtkSmartPointer<vtkFloatArray>::New();
      }
      else
      {
        values = vtkSmartPointer<vtkDoubleArray>::New();
      }
      values->SetName(ct.c_str());
      values->SetNumberOfComponents(npc);
      values->SetNumberOfTuples(cells);
      for (int c = 0; c < cells; ++c)
      {
        for (int k = 0; k < npc; ++k)
        {
          values->SetComponent(c, k, ScalarValue(o, s, t, c, k));
        }
      }
      cg->GetAttributes(vtkStringToken(o.Scalars[s]))->AddArray(values);

      vtkCellAttribute::CellTypeInfo info;
      info.FunctionSpace = vtkStringToken("HGRAD");
      info.Basis = vtkStringToken("C");
      info.Order = 1;
      info.ArraysByRole[vtkStringToken("values")] = values;
      scalarAttrs[s]->SetCellTypeInfo(vtkStringToken(ct), info);
    }
  }
  return cg;
}

inline vtkSmartPointer<vtkPartitionedDataSet> MakePDS(
  const std::vector<vtkSmartPointer<vtkCellGrid>>& grids)
{
  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetNumberOfPartitions(static_cast<unsigned int>(grids.size()));
  for (unsigned int i = 0; i < grids.size(); ++i)
  {
    pds->SetPartition(i, grids[i]);
  }
  return pds;
}

/// Check one vtkCellGrid partition read back against \c o. The points
/// are checked against \c pointOffset when given (a static shape read
/// in a later step keeps the points of the first), against o.Offset
/// otherwise. A cell type with no cells in \c o must be missing: the
/// reader leaves out cell types a partition has no cells of.
inline bool CheckCellGrid(vtkDataObject* obj,
                          const CellGridOptions& o,
                          const std::string& label,
                          std::optional<double> pointOffset = std::nullopt)
{
  const double xOffset = pointOffset ? *pointOffset : o.Offset;
  auto* cg = vtkCellGrid::SafeDownCast(obj);
  if (!Check(cg != nullptr, label + ": partition is not a vtkCellGrid"))
  {
    return false;
  }
  size_t typesWithCells = 0;
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    typesWithCells += CellsOf(o, t) > 0 ? 1 : 0;
  }
  bool ok = Check(cg->GetCellTypes().size() == typesWithCells,
                  label + ": expected " + std::to_string(typesWithCells) + " cell types, got " +
                    std::to_string(cg->GetCellTypes().size()));
  ok = Check(cg->GetCellAttributeIds().size() == o.Scalars.size() + 1,
             label + ": expected " + std::to_string(o.Scalars.size() + 1) +
               " cell attributes, got " + std::to_string(cg->GetCellAttributeIds().size())) &&
    ok;

  auto* shape = cg->GetShapeAttribute();
  if (!Check(shape != nullptr, label + ": missing shape attribute"))
  {
    return false;
  }
  for (size_t t = 0; t < o.CellTypes.size(); ++t)
  {
    const std::string& ct = o.CellTypes[t];
    const int npc = NodesPerCell(ct);
    const int cells = CellsOf(o, t);
    const std::string where = label + " " + ct;
    if (cells == 0)
    {
      ok = Check(cg->GetCellType(vtkStringToken(ct)) == nullptr,
                 where + ": cell type without cells was read back") &&
        ok;
      for (const auto& name : o.Scalars)
      {
        auto* attr = cg->GetCellAttributeByName(name);
        const auto space =
          attr ? attr->GetCellTypeInfo(vtkStringToken(ct)).FunctionSpace : vtkStringToken();
        ok = Check(!space.IsValid() || space.Data().empty(),
                   where + ": " + name + " defined on a cell type without cells") &&
          ok;
      }
      continue;
    }
    auto info = shape->GetCellTypeInfo(vtkStringToken(ct));
    ok = Check(info.Order == o.ShapeOrder, where + ": shape order mismatch") && ok;
    auto* conn = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("connectivity"));
    auto* points = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!Check(conn && points, where + ": shape connectivity or values missing"))
    {
      ok = false;
      continue;
    }
    ok = Check(conn->GetNumberOfTuples() == cells && conn->GetNumberOfComponents() == npc,
               where + ": connectivity has " + std::to_string(conn->GetNumberOfTuples()) + "x" +
                 std::to_string(conn->GetNumberOfComponents()) + " entries") &&
      ok;
    // The first corner of the last cell sits at x = 2 * (cells - 1) + offset.
    const int c = cells - 1;
    const auto p = static_cast<vtkIdType>(conn->GetComponent(c, 0));
    if (Check(p >= 0 && p < points->GetNumberOfTuples(), where + ": connectivity out of range"))
    {
      ok = Check(std::abs(points->GetComponent(p, 0) - (2.0 * c + xOffset)) < 1e-12,
                 where + ": point x is " + std::to_string(points->GetComponent(p, 0)) +
                   ", expected " + std::to_string(2.0 * c + xOffset)) &&
        ok;
    }
    else
    {
      ok = false;
    }

    for (size_t s = 0; s < o.Scalars.size(); ++s)
    {
      auto* attr = cg->GetCellAttributeByName(o.Scalars[s]);
      if (!Check(attr != nullptr, where + ": missing attribute " + o.Scalars[s]))
      {
        ok = false;
        continue;
      }
      auto* values = attr->GetCellTypeInfo(vtkStringToken(ct))
                       .GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
      if (!Check(values && values->GetNumberOfTuples() == cells &&
                   values->GetNumberOfComponents() == npc,
                 where + ": " + o.Scalars[s] + " values have the wrong shape"))
      {
        ok = false;
        continue;
      }
      bool match = true;
      for (int cell = 0; cell < cells && match; ++cell)
      {
        for (int k = 0; k < npc && match; ++k)
        {
          match = std::abs(values->GetComponent(cell, k) - ScalarValue(o, s, t, cell, k)) < 1e-6;
        }
      }
      ok = Check(match, where + ": " + o.Scalars[s] + " values mismatch") && ok;
    }
  }
  return ok;
}

inline std::unordered_map<std::string, std::string> Paths(const std::string& filename)
{
  return { { "source", filename } };
}

/// Read a whole file (BPFile schema) as VTK, optionally restricted to
/// some collection items.
inline std::unique_ptr<fides::DataContainer> ReadVTK(const std::string& filename,
                                                     const std::vector<std::string>& items = {})
{
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  fides::metadata::MetaData selections;
  if (!items.empty())
  {
    std::vector<fides::metadata::String> names(items.begin(), items.end());
    selections.Set(fides::keys::DATASET_SELECTION(),
                   fides::metadata::Vector<fides::metadata::String>(names));
  }
  return reader.ReadDataSet(Paths(filename), selections, fides::DataSetType::VTK);
}

/// NUMBER_OF_BLOCKS reported by ReadMetaData for \c item ("" for a
/// single dataset).
inline size_t NumberOfBlocks(const std::string& filename, const std::string& item = "")
{
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  auto md = reader.ReadMetaData(Paths(filename), item);
  if (!md.Has(fides::keys::NUMBER_OF_BLOCKS()))
  {
    return 0;
  }
  return md.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS()).NumberOfItems;
}

/// A vtkCellGrid as vtkUnstructuredGridToCellGrid makes one, which is what
/// ParaView's "Convert To Cell Grid" gives the writer: one cube per
/// character of \c kinds, along x from \c x0, as a hexahedron ('h') or as
/// six tetrahedra ('t'), with a point array "pointwave" and a cell array
/// "cellvalue". Unlike the grids of BuildCellGrid, a grid with both cell
/// types keeps one array of each field for all its cells, shared by its
/// cell types.
inline vtkSmartPointer<vtkCellGrid> ConvertedGrid(const std::string& kinds, double x0)
{
  static const double corners[8][3] = { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 1, 0 }, { 0, 1, 0 },
                                        { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
  static const vtkIdType tets[6][4] = { { 0, 1, 2, 6 }, { 0, 2, 3, 6 }, { 0, 3, 7, 6 },
                                        { 0, 7, 4, 6 }, { 0, 4, 5, 6 }, { 0, 5, 1, 6 } };
  vtkNew<vtkPoints> points;
  vtkNew<vtkUnstructuredGrid> grid;
  vtkNew<vtkDoubleArray> pointwave;
  pointwave->SetName("pointwave");
  vtkNew<vtkDoubleArray> cellvalue;
  cellvalue->SetName("cellvalue");
  for (size_t c = 0; c < kinds.size(); ++c)
  {
    vtkIdType ids[8];
    for (int k = 0; k < 8; ++k)
    {
      const double x = x0 + 2.0 * static_cast<double>(c) + corners[k][0];
      ids[k] = points->InsertNextPoint(x, corners[k][1], corners[k][2]);
      pointwave->InsertNextValue(x + 0.1 * corners[k][1] + 0.01 * corners[k][2]);
    }
    if (kinds[c] == 'h')
    {
      grid->InsertNextCell(VTK_HEXAHEDRON, 8, ids);
      cellvalue->InsertNextValue(x0 + static_cast<double>(cellvalue->GetNumberOfTuples()));
      continue;
    }
    for (const auto& tet : tets)
    {
      const vtkIdType tetIds[4] = { ids[tet[0]], ids[tet[1]], ids[tet[2]], ids[tet[3]] };
      grid->InsertNextCell(VTK_TETRA, 4, tetIds);
      cellvalue->InsertNextValue(x0 + static_cast<double>(cellvalue->GetNumberOfTuples()));
    }
  }
  grid->SetPoints(points);
  grid->GetPointData()->AddArray(pointwave);
  grid->GetCellData()->AddArray(cellvalue);

  vtkNew<vtkUnstructuredGridToCellGrid> convert;
  convert->SetInputDataObject(0, grid);
  convert->Update();
  auto* pdc = vtkPartitionedDataSetCollection::SafeDownCast(convert->GetOutputDataObject(0));
  auto* pds =
    pdc && pdc->GetNumberOfPartitionedDataSets() > 0 ? pdc->GetPartitionedDataSet(0) : nullptr;
  return vtkCellGrid::SafeDownCast(pds ? pds->GetPartitionAsDataObject(0) : nullptr);
}

/// Check that \c readObject is the cell grid \c written: the same cell types
/// and cell counts, the same cell attributes with the same ranges, and for
/// each cell attribute and cell type the same roles, each with an array of
/// the values of the array the written attribute uses there. Arrays are
/// compared through the attributes, not through the array groups: the
/// writer names an array a vtkCellGrid shares between cell types after each
/// cell type using it, so the grid read back holds a copy of it in the group
/// of each of those cell types, whichever groups the written grid held it in.
inline bool SameCellGrid(vtkCellGrid* written, vtkDataObject* readObject, const std::string& where)
{
  auto* read = vtkCellGrid::SafeDownCast(readObject);
  if (!Check(read != nullptr, where + ": not a vtkCellGrid"))
  {
    return false;
  }
  bool ok = true;
  auto types = written->GetCellTypes();
  auto readTypes = read->GetCellTypes();
  std::sort(types.begin(), types.end());
  std::sort(readTypes.begin(), readTypes.end());
  if (!Check(types == readTypes, where + ": cell types differ from those written"))
  {
    return false;
  }
  for (const auto& type : types)
  {
    const auto cells = written->GetCellType(vtkStringToken(type))->GetNumberOfCells();
    const auto readCells = read->GetCellType(vtkStringToken(type))->GetNumberOfCells();
    ok = Check(cells == readCells,
               where + ": wrote " + std::to_string(cells) + " cells of " + type + ", read " +
                 std::to_string(readCells)) &&
      ok;
  }
  const auto attributes = written->GetCellAttributeList();
  ok = Check(attributes.size() == read->GetCellAttributeList().size(),
             where + ": wrote " + std::to_string(attributes.size()) + " cell attributes, read " +
               std::to_string(read->GetCellAttributeList().size())) &&
    ok;
  size_t compared = 0;
  for (const auto& attribute : attributes)
  {
    const std::string name = attribute->GetName().Data();
    auto* readAttribute = read->GetCellAttributeByName(name);
    if (!Check(readAttribute != nullptr, where + ": cell attribute '" + name + "' was not read"))
    {
      ok = false;
      continue;
    }
    double range[2] = { 0.0, 0.0 };
    double readRange[2] = { 1.0, -1.0 };
    written->GetCellAttributeRange(attribute, 0, range, true);
    read->GetCellAttributeRange(readAttribute, 0, readRange, true);
    ok =
      Check(std::abs(range[0] - readRange[0]) < 1e-12 && std::abs(range[1] - readRange[1]) < 1e-12,
            where + ": cell attribute '" + name + "' has range [" + std::to_string(readRange[0]) +
              ", " + std::to_string(readRange[1]) + "], wrote [" + std::to_string(range[0]) + ", " +
              std::to_string(range[1]) + "]") &&
      ok;
    for (const auto& type : types)
    {
      const auto info = attribute->GetCellTypeInfo(vtkStringToken(type));
      const auto readInfo = readAttribute->GetCellTypeInfo(vtkStringToken(type));
      ok = Check(info.ArraysByRole.size() == readInfo.ArraysByRole.size(),
                 where + ": cell attribute '" + name + "' on " + type + " has " +
                   std::to_string(readInfo.ArraysByRole.size()) + " roles, wrote " +
                   std::to_string(info.ArraysByRole.size())) &&
        ok;
      for (const auto& [role, array] : info.ArraysByRole)
      {
        const std::string what =
          where + ": role '" + role.Data() + "' of '" + name + "' on " + type;
        auto* writtenArray = vtkDataArray::SafeDownCast(array);
        auto it = readInfo.ArraysByRole.find(role);
        auto* readArray =
          it == readInfo.ArraysByRole.end() ? nullptr : vtkDataArray::SafeDownCast(it->second);
        if (!Check(writtenArray && readArray &&
                     readArray->GetNumberOfTuples() == writtenArray->GetNumberOfTuples() &&
                     readArray->GetNumberOfComponents() == writtenArray->GetNumberOfComponents(),
                   what + " was not read with the size written"))
        {
          ok = false;
          continue;
        }
        bool same = true;
        for (vtkIdType t = 0; t < readArray->GetNumberOfTuples(); ++t)
        {
          for (int c = 0; c < readArray->GetNumberOfComponents(); ++c)
          {
            same = same && readArray->GetComponent(t, c) == writtenArray->GetComponent(t, c);
          }
        }
        ok = Check(same, what + " does not have the values written") && ok;
        ++compared;
      }
    }
  }
  // At least the points, a connectivity and the two fields.
  ok =
    Check(compared >= 4, where + ": only " + std::to_string(compared) + " arrays were compared") &&
    ok;
  return ok;
}

} // namespace cgtest

#endif // tests_CellGridTestUtils_H
