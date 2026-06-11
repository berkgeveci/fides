//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Regression test: build a 2-item vtkPartitionedDataSetCollection where
// each item is a vtkPolyData (single triangle, distinct point coords),
// write it via FidesDataSetWriter::WriteCollection, read it back, and
// verify both items round-trip. Exercises the PDC * polydata
// intersection: every polydata variable (coordinates, polys_offsets,
// polys_connectivity, fields) must be group-prefixed per item or the
// two items collide on shared bare names.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>

#include <vtkCellArray.h>
#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkDoubleArray.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>

namespace
{
int retVal = 0;

// NOLINTBEGIN(bugprone-macro-parentheses)
#define CHECK(cond, msg)                                            \
  do                                                                \
  {                                                                 \
    if (!(cond))                                                    \
    {                                                               \
      std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
      retVal = 1;                                                   \
    }                                                               \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

// One vtkPolyData partition: a single triangle, three points, one
// per-point density field. \c base offsets the point coords and the
// field values so the two items in the collection are distinguishable.
vtkSmartPointer<vtkPartitionedDataSet> MakeTrianglePDS(double base)
{
  vtkNew<vtkPoints> pts;
  pts->SetNumberOfPoints(3);
  pts->SetPoint(0, base + 0.0, 0.0, 0.0);
  pts->SetPoint(1, base + 1.0, 0.0, 0.0);
  pts->SetPoint(2, base + 0.0, 1.0, 0.0);

  vtkNew<vtkCellArray> polys;
  polys->InsertNextCell({ 0, 1, 2 });

  vtkNew<vtkDoubleArray> dens;
  dens->SetName("density");
  dens->SetNumberOfTuples(3);
  for (vtkIdType i = 0; i < 3; ++i)
  {
    dens->SetValue(i, base + i);
  }

  vtkNew<vtkPolyData> pd;
  pd->SetPoints(pts);
  pd->SetPolys(polys);
  pd->GetPointData()->AddArray(dens);

  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetNumberOfPartitions(1);
  pds->SetPartition(0, pd);
  return pds;
}
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  const std::string fileName = "pdc-polydata-write.bp";
  {
    std::error_code ec;
    std::filesystem::remove_all(fileName, ec);
  }

  // 2-item PDC: shape_a starts at x=0, density 0..2; shape_b starts at
  // x=100, density 100..102.
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  pdc->SetPartitionedDataSet(0, MakeTrianglePDS(0.0));
  pdc->SetPartitionedDataSet(1, MakeTrianglePDS(100.0));
  pdc->GetMetaData(0u)->Set(vtkCompositeDataSet::NAME(), "shape_a");
  pdc->GetMetaData(1u)->Set(vtkCompositeDataSet::NAME(), "shape_b");

  {
    fides::io::FidesDataSetWriter writer(fileName, "BPFile");
    writer.BeginStep();
    writer.WriteCollection(pdc);
    writer.EndStep();
    writer.Close();
  }

  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);
  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto out = fides::GetAsVTKPDC(*container);

  CHECK(out != nullptr, "expected a vtkPartitionedDataSetCollection");
  if (out)
  {
    CHECK(out->GetNumberOfPartitionedDataSets() == 2,
          "expected 2 datasets, got " << out->GetNumberOfPartitionedDataSets());
    const double expectedX0[2] = { 0.0, 100.0 };
    const double expectedFirstDens[2] = { 0.0, 100.0 };
    for (unsigned int i = 0; i < out->GetNumberOfPartitionedDataSets() && i < 2; ++i)
    {
      auto* pds = out->GetPartitionedDataSet(i);
      auto* pd = pds && pds->GetNumberOfPartitions() == 1
        ? vtkPolyData::SafeDownCast(pds->GetPartition(0))
        : nullptr;
      CHECK(pd != nullptr, "dataset " << i << " is not a 1-partition vtkPolyData");
      if (!pd)
      {
        continue;
      }
      CHECK(pd->GetNumberOfPoints() == 3, "dataset " << i << ": expected 3 points");
      CHECK(pd->GetNumberOfPolys() == 1, "dataset " << i << ": expected 1 poly");
      if (pd->GetNumberOfPoints() == 3)
      {
        double p[3];
        pd->GetPoint(0, p);
        CHECK(std::abs(p[0] - expectedX0[i]) < 1e-9,
              "dataset " << i << " point[0].x = " << p[0] << ", expected " << expectedX0[i]);
      }
      auto* d = pd->GetPointData()->GetArray("density");
      CHECK(d && std::abs(d->GetComponent(0, 0) - expectedFirstDens[i]) < 1e-9,
            "dataset " << i << " density[0] = " << (d ? d->GetComponent(0, 0) : 0.0)
                       << ", expected " << expectedFirstDens[i]);
    }
  }

  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
