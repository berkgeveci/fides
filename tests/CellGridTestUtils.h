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
// and check a grid read back against the options it was built from.

#ifndef tests_CellGridTestUtils_H
#define tests_CellGridTestUtils_H

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkCellMetadata.h>
#include <vtkDataArray.h>
#include <vtkDataSetAttributes.h>
#include <vtkDoubleArray.h>
#include <vtkFiltersCellGrid.h>
#include <vtkFloatArray.h>
#include <vtkIOCellGrid.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>
#include <vtkTypeInt32Array.h>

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
/// otherwise.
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
  bool ok = Check(cg->GetCellTypes().size() == o.CellTypes.size(),
                  label + ": expected " + std::to_string(o.CellTypes.size()) + " cell types, got " +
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
    const std::string where = label + " " + ct;
    auto info = shape->GetCellTypeInfo(vtkStringToken(ct));
    ok = Check(info.Order == o.ShapeOrder, where + ": shape order mismatch") && ok;
    auto* conn = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("connectivity"));
    auto* points = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!Check(conn && points, where + ": shape connectivity or values missing"))
    {
      ok = false;
      continue;
    }
    ok = Check(conn->GetNumberOfTuples() == o.CellsPerType && conn->GetNumberOfComponents() == npc,
               where + ": connectivity has " + std::to_string(conn->GetNumberOfTuples()) + "x" +
                 std::to_string(conn->GetNumberOfComponents()) + " entries") &&
      ok;
    // The first corner of the last cell sits at x = 2 * (cells - 1) + offset.
    const int c = o.CellsPerType - 1;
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
      if (!Check(values && values->GetNumberOfTuples() == o.CellsPerType &&
                   values->GetNumberOfComponents() == npc,
                 where + ": " + o.Scalars[s] + " values have the wrong shape"))
      {
        ok = false;
        continue;
      }
      bool match = true;
      for (int cell = 0; cell < o.CellsPerType && match; ++cell)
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

} // namespace cgtest

#endif // tests_CellGridTestUtils_H
