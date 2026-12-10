//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Exercises the VTK-side PDC write convenience: build a
// vtkPartitionedDataSetCollection (named items + a vtkDataAssembly) in
// memory, write it via FidesDataSetWriter::WriteCollection (which extracts
// per-item PartitionInfo + names + assembly), read it back, and verify
// the round-trip including the schema-declared assembly subtree.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesDataSetWriter.h>
#include <fides/FidesTypes.h>

#include <vtkDataArray.h>
#include <vtkDataAssembly.h>
#include <vtkDoubleArray.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkNew.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <string>
#include <system_error>
#include <unordered_map>
#include <vector>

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

vtkSmartPointer<vtkPartitionedDataSet> MakeUniformPDS(double base)
{
  vtkNew<vtkImageData> img;
  img->SetDimensions(3, 3, 3);
  img->SetSpacing(0.1, 0.1, 0.1);
  vtkNew<vtkDoubleArray> dens;
  dens->SetName("density");
  dens->SetNumberOfTuples(27);
  for (vtkIdType i = 0; i < 27; ++i)
  {
    dens->SetValue(i, base + i);
  }
  img->GetPointData()->AddArray(dens);

  auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
  pds->SetNumberOfPartitions(1);
  pds->SetPartition(0, img);
  return pds;
}

vtkSmartPointer<vtkImageData> MakeImage(int nx, int ny, int nz)
{
  auto img = vtkSmartPointer<vtkImageData>::New();
  img->SetDimensions(nx, ny, nz);
  img->SetOrigin(nx, ny, nz);
  img->SetSpacing(0.5 * nx, 0.5 * ny, 0.5 * nz);
  return img;
}

/// Items of uniform grids whose dimensions, and whose numbers of
/// partitions, differ: each item must come back with its own. The writer
/// puts the dimensions, origins and spacings of every item from one set of
/// buffers; with an engine that defers the puts to the end of the step
/// (BP4) the earlier items used to get what the last item left there.
void TestItemsWithDifferentDims(const std::string& engine)
{
  const std::string fileName = "pdc-vtk-write-dims-" + engine + ".bp";
  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

  const std::vector<std::vector<std::array<int, 3>>> dims = {
    { { 3, 2, 2 } },
    { { 7, 5, 4 }, { 9, 6, 3 } },
    { { 4, 8, 2 } },
  };
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  for (size_t i = 0; i < dims.size(); ++i)
  {
    auto pds = vtkSmartPointer<vtkPartitionedDataSet>::New();
    for (size_t p = 0; p < dims[i].size(); ++p)
    {
      const auto& d = dims[i][p];
      pds->SetPartition(static_cast<unsigned int>(p), MakeImage(d[0], d[1], d[2]));
    }
    pdc->SetPartitionedDataSet(static_cast<unsigned int>(i), pds);
    pdc->GetMetaData(static_cast<unsigned int>(i))
      ->Set(vtkCompositeDataSet::NAME(), ("item" + std::to_string(i)).c_str());
  }
  {
    fides::io::FidesDataSetWriter writer(fileName, engine);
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
  CHECK(out && out->GetNumberOfPartitionedDataSets() == dims.size(),
        engine << ": expected " << dims.size() << " datasets");
  for (size_t i = 0; out && i < dims.size() && i < out->GetNumberOfPartitionedDataSets(); ++i)
  {
    auto* pds = out->GetPartitionedDataSet(static_cast<unsigned int>(i));
    CHECK(pds && pds->GetNumberOfPartitions() == dims[i].size(),
          engine << ": dataset " << i << " has the wrong number of partitions");
    for (size_t p = 0; pds && p < dims[i].size() && p < pds->GetNumberOfPartitions(); ++p)
    {
      const auto& d = dims[i][p];
      auto* img = vtkImageData::SafeDownCast(pds->GetPartition(static_cast<unsigned int>(p)));
      CHECK(img != nullptr, engine << ": dataset " << i << " partition " << p << " is no image");
      if (!img)
      {
        continue;
      }
      int got[3];
      img->GetDimensions(got);
      CHECK(got[0] == d[0] && got[1] == d[1] && got[2] == d[2],
            engine << ": dataset " << i << " partition " << p << " has dimensions " << got[0] << " "
                   << got[1] << " " << got[2]);
      double origin[3];
      double spacing[3];
      img->GetOrigin(origin);
      img->GetSpacing(spacing);
      for (int c = 0; c < 3; ++c)
      {
        CHECK(std::abs(origin[c] - d[c]) < 1e-12 && std::abs(spacing[c] - 0.5 * d[c]) < 1e-12,
              engine << ": dataset " << i << " partition " << p << " has the wrong origin or"
                     << " spacing");
      }
    }
  }
  std::filesystem::remove_all(fileName, ec);
}

bool HasChildNamed(vtkDataAssembly* a, int parent, const std::string& name)
{
  const auto children = a->GetChildNodes(parent, /*traverse_subtree=*/false);
  return std::any_of(
    children.begin(), children.end(), [&](int c) { return name == a->GetNodeName(c); });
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

  const std::string fileName = "pdc-vtk-write.bp";
  {
    std::error_code ec;
    std::filesystem::remove_all(fileName, ec);
  }

  // Build a PDC: two named partitioned datasets + a by_role assembly.
  auto pdc = vtkSmartPointer<vtkPartitionedDataSetCollection>::New();
  pdc->SetPartitionedDataSet(0, MakeUniformPDS(0.0));
  pdc->SetPartitionedDataSet(1, MakeUniformPDS(100.0));
  pdc->GetMetaData(0u)->Set(vtkCompositeDataSet::NAME(), "fluid");
  pdc->GetMetaData(1u)->Set(vtkCompositeDataSet::NAME(), "vapor");

  auto assembly = vtkSmartPointer<vtkDataAssembly>::New();
  assembly->Initialize();
  assembly->SetRootNodeName("root");
  int byRole = assembly->AddNode("by_role");
  int carrier = assembly->AddNode("carrier", byRole);
  assembly->AddDataSetIndex(carrier, 0);
  int tracer = assembly->AddNode("tracer", byRole);
  assembly->AddDataSetIndex(tracer, 1);
  pdc->SetDataAssembly(assembly);

  // Write via the convenience API.
  {
    fides::io::FidesDataSetWriter writer(fileName, "BPFile");
    writer.BeginStep();
    writer.WriteCollection(pdc);
    writer.EndStep();
    writer.Close();
  }

  // Read back.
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
    const double expectedFirst[2] = { 0.0, 100.0 };
    for (unsigned int i = 0; i < out->GetNumberOfPartitionedDataSets() && i < 2; ++i)
    {
      auto* pds = out->GetPartitionedDataSet(i);
      auto* img = pds && pds->GetNumberOfPartitions() == 1
        ? vtkImageData::SafeDownCast(pds->GetPartition(0))
        : nullptr;
      CHECK(img != nullptr, "dataset " << i << " is not a 1-partition vtkImageData");
      if (img)
      {
        auto* d = img->GetPointData()->GetArray("density");
        CHECK(d && std::abs(d->GetComponent(0, 0) - expectedFirst[i]) < 1e-9,
              "dataset " << i << " density[0] wrong");
      }
    }
    auto* a = out->GetDataAssembly();
    CHECK(a != nullptr, "expected a vtkDataAssembly");
    if (a)
    {
      int root = vtkDataAssembly::GetRootNode();
      CHECK(HasChildNamed(a, root, fides::kAutoNamesAssemblySubtree), "missing auto-names subtree");
      CHECK(HasChildNamed(a, root, "by_role"), "missing round-tripped 'by_role' subtree");
    }
  }

  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

  TestItemsWithDifferentDims("BP4");
  TestItemsWithDifferentDims("BP5");

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
