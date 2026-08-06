//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Tests the per-entry "cell_types" filter for cell_grid schemas. Builds one
// in-memory Conduit node holding two cell types (a hex and a tet), then reads
// it as a multiple datasets schema whose two items are each filtered to a
// contain a single cell type. The expected output of ReadDataSet() is a
// vtkPartitionedDataSetCollection with one single-type cell grid per item.

#include <fides/FidesOptions.h>

#if !FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_USE_CONDUIT=ON
#endif

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesTypes.h>

#include <vtkCellGrid.h>
#include <vtkFiltersCellGrid.h>
#include <vtkIOCellGrid.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>

#include "conduit.hpp"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cstdint>
#include <iostream>
#include <mutex>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace
{

bool Check(bool ok, const std::string& msg)
{
  if (!ok)
  {
    std::cerr << "FAILED: " << msg << "\n";
  }
  return ok;
}

void EnsureCellGridRegistration()
{
  static std::once_flag once;
  std::call_once(once, []() {
    vtkFiltersCellGrid::RegisterCellsAndResponders();
    vtkIOCellGrid::RegisterCellsAndResponders();
  });
}

// Append a single order-1 cell of the given type to the Conduit node. The cell
// has geometry (shape) and a discontinuous field (scalar0).
void AddCellType(conduit::Node& node,
                 const std::string& type,
                 const std::string& shape,
                 int nCorners,
                 const std::vector<double>& pts)
{
  node["cell_types"].append().set(type);
  node[type + "/shape"] = shape;

  node["shape/" + type + "/function_space"] = std::string("HGRAD");
  node["shape/" + type + "/basis"] = std::string("C");
  node["shape/" + type + "/order"] = static_cast<std::int32_t>(1);
  node["shape/" + type + "/dof_sharing"] = std::string("coordinates");
  node["shape/" + type + "/values"] = "coordinates/" + type;
  node["shape/" + type + "/connectivity"] = type + "/conn";

  node["scalar0/" + type + "/function_space"] = std::string("HGRAD");
  node["scalar0/" + type + "/basis"] = std::string("C");
  node["scalar0/" + type + "/order"] = static_cast<std::int32_t>(1);
  node["scalar0/" + type + "/dof_sharing"] = std::string("");
  node["scalar0/" + type + "/values"] = "scalar0/" + type;
  node["scalar0/" + type + "/connectivity"] = type + "/conn";

  node["variables/coordinates/" + type + "/data"].set(pts);
  node["variables/coordinates/" + type + "/shape"].set(std::vector<std::int64_t>{ nCorners, 3 });
  node["variables/coordinates/" + type + "/dtype"] = std::string("double");

  std::vector<std::int64_t> conn(nCorners);
  for (int i = 0; i < nCorners; ++i)
  {
    conn[i] = i;
  }
  node["variables/" + type + "/conn/data"].set(conn);
  node["variables/" + type + "/conn/shape"].set(std::vector<std::int64_t>{ 1, nCorners });
  node["variables/" + type + "/conn/dtype"] = std::string("int64");

  std::vector<double> scalar0(nCorners);
  for (int i = 0; i < nCorners; ++i)
  {
    scalar0[i] = 1.0 + i;
  }
  node["variables/scalar0/" + type + "/data"].set(scalar0);
  node["variables/scalar0/" + type + "/shape"].set(std::vector<std::int64_t>{ nCorners });
  node["variables/scalar0/" + type + "/dtype"] = std::string("double");
}

bool TestPerTypePDC(const std::string& schemaPath)
{
  EnsureCellGridRegistration();

  conduit::Node node;

  // Set attributes needed by both cells, regardless of type
  node["shape/space"] = std::string("ℝ³");
  node["shape/components"] = static_cast<std::int32_t>(3);
  node["shape/is_shape"] = static_cast<std::int32_t>(1);

  node["scalar0/space"] = std::string("ℝ");
  node["scalar0/components"] = static_cast<std::int32_t>(1);

  // Create the 8 corners of a hexahedron and add the cell
  std::vector<double> hexPts{
    0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1
  };
  AddCellType(node, "vtkDGHex", "hexahedron", 8, hexPts);

  // Create the 4 corners of a tetrahedron and add the cell
  std::vector<double> tetPts{ 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1 };
  AddCellType(node, "vtkDGTet", "tetrahedron", 4, tetPts);

  auto wrapped = fides::WrapExternal(&node);
  std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrapped);

  fides::io::DataSetReader reader(schemaPath);
  const std::unordered_map<std::string, std::string> paths{ { "source", token } };
  fides::metadata::MetaData selections;

  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto pdc = fides::GetAsVTKPDC(*container);

  bool ok = Check(pdc != nullptr, "expected a vtkPartitionedDataSetCollection");
  if (!ok)
  {
    return ok;
  }
  ok = ok &&
    Check(pdc->GetNumberOfPartitionedDataSets() == 2,
          "expected 2 PDC items (one per datasets[] entry), got " +
            std::to_string(pdc->GetNumberOfPartitionedDataSets()));

  // Each item must be a single-type cell grid
  std::map<std::string, int> itemsPerType;
  for (unsigned int i = 0; i < pdc->GetNumberOfPartitionedDataSets(); ++i)
  {
    auto* pds = pdc->GetPartitionedDataSet(i);
    ok = ok && Check(pds && pds->GetNumberOfPartitions() >= 1, "item has no partition");
    if (!pds || pds->GetNumberOfPartitions() < 1)
    {
      continue;
    }
    auto* cg = vtkCellGrid::SafeDownCast(pds->GetPartitionAsDataObject(0));
    ok = ok && Check(cg != nullptr, "partition is not a vtkCellGrid");
    if (!cg)
    {
      continue;
    }
    auto types = cg->GetCellTypes();
    ok = ok &&
      Check(types.size() == 1,
            "item is not single-type (the cell_types filter did not restrict it)");
    for (const auto& t : types)
    {
      itemsPerType[t]++;
    }
  }
  ok = ok &&
    Check(itemsPerType.size() == 2 && itemsPerType["vtkDGHex"] == 1 &&
            itemsPerType["vtkDGTet"] == 1,
          "expected exactly one hex item and one tet item");

  if (ok)
  {
    std::cout << "TestPerTypePDC passed (2 single-type PDC items: hex, tet)\n";
  }
  return ok;
}

} // namespace

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 2)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-conduit-cellgrid-pdc.json\n";
    return 1;
  }

  bool ok = TestPerTypePDC(argv[1]);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return ok ? 0 : 1;
}
