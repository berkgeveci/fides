//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// PDC write round-trip: build a 2-item collection (fluid + vapor uniform
// grids) plus an assembly, write it via FidesWriter::WriteCollection,
// then read it back through the multi-dataset reader and verify the
// datasets[] schema, per-dataset values, and assembly survived.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>
#include <fides/FidesWriter.h>
#include <fides/PartitionInfo.h>

#include <vtkDataArray.h>
#include <vtkDataAssembly.h>
#include <vtkImageData.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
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

// A 3x3x3 uniform grid with a point field "density" = base + index.
fides::PartitionInfo MakeUniform(double base)
{
  fides::PartitionInfo pi;
  pi.Coordinates = fides::PartitionInfo::CoordType::Uniform;
  pi.Cells = fides::PartitionInfo::CellType::Structured;
  pi.Dims[0] = pi.Dims[1] = pi.Dims[2] = 3;
  pi.Spacing[0] = pi.Spacing[1] = pi.Spacing[2] = 0.1;

  fides::FieldInfo f;
  f.Name = "density";
  f.Association = fides::FieldAssociation::Points;
  f.Data = fides::AllocateRawArray<double>(27, 1);
  double* ptr = f.Data.GetWritePointer<double>();
  for (int i = 0; i < 27; ++i)
  {
    ptr[i] = base + i;
  }
  pi.Fields.push_back(std::move(f));
  return pi;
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

  const std::string fileName = "pdc-write-roundtrip.bp";
  {
    std::error_code ec;
    std::filesystem::remove_all(fileName, ec);
  }

  // Build a 2-item collection + a two-level assembly.
  std::vector<fides::CollectionItem> items;
  items.push_back({ "fluid", { MakeUniform(0.0) } });
  items.push_back({ "vapor", { MakeUniform(100.0) } });

  fides::AssemblyNode assembly;
  assembly.Name = "root";
  fides::AssemblyNode byRole;
  byRole.Name = "by_role";
  fides::AssemblyNode carrier;
  carrier.Name = "carrier";
  carrier.Datasets = { "fluid" };
  fides::AssemblyNode tracer;
  tracer.Name = "tracer";
  tracer.Datasets = { "vapor" };
  byRole.Children = { carrier, tracer };
  assembly.Children = { byRole };

  // Write.
  {
    fides::FidesWriter writer(fileName, "BPFile");
    writer.BeginStep();
    writer.WriteCollection(items, &assembly);
    writer.EndStep();
    writer.Close();
  }

  // Read back — the datasets[] schema is embedded, so use BPFile mode.
  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);
  auto names = reader.GetDataSetNames();
  CHECK(names.size() == 2, "expected 2 dataset names, got " << names.size());

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto pdc = fides::GetAsVTKPDC(*container);

  CHECK(pdc != nullptr, "expected a vtkPartitionedDataSetCollection");
  if (pdc)
  {
    CHECK(pdc->GetNumberOfPartitionedDataSets() == 2,
          "expected 2 datasets, got " << pdc->GetNumberOfPartitionedDataSets());
    const double expectedFirst[2] = { 0.0, 100.0 };
    for (unsigned int i = 0; i < pdc->GetNumberOfPartitionedDataSets() && i < 2; ++i)
    {
      auto* pds = pdc->GetPartitionedDataSet(i);
      if (pds && pds->GetNumberOfPartitions() == 1)
      {
        auto* img = vtkImageData::SafeDownCast(pds->GetPartition(0));
        CHECK(img != nullptr, "dataset " << i << " is not vtkImageData");
        if (img)
        {
          auto* dens = img->GetPointData()->GetArray("density");
          CHECK(dens != nullptr, "dataset " << i << " missing density");
          if (dens)
          {
            CHECK(std::abs(dens->GetComponent(0, 0) - expectedFirst[i]) < 1e-9,
                  "dataset " << i << " density[0] expected " << expectedFirst[i] << ", got "
                             << dens->GetComponent(0, 0));
          }
        }
      }
      else
      {
        CHECK(false, "dataset " << i << ": expected 1 partition");
      }
    }

    auto* asm_ = pdc->GetDataAssembly();
    CHECK(asm_ != nullptr, "expected a vtkDataAssembly");
    if (asm_)
    {
      int root = vtkDataAssembly::GetRootNode();
      CHECK(HasChildNamed(asm_, root, fides::kAutoNamesAssemblySubtree),
            "assembly missing auto-names subtree");
      CHECK(HasChildNamed(asm_, root, "by_role"), "assembly missing schema 'by_role' subtree");
    }
  }

  std::error_code ec;
  std::filesystem::remove_all(fileName, ec);

  // Two items with the same name share an ADIOS variable group prefix
  // and would silently overwrite each other; the writer must throw.
  {
    const std::string dupFile = "pdc-write-roundtrip-dup.bp";
    std::filesystem::remove_all(dupFile, ec);
    std::vector<fides::CollectionItem> dupItems;
    dupItems.push_back({ "fluid", { MakeUniform(0.0) } });
    dupItems.push_back({ "fluid", { MakeUniform(50.0) } });
    fides::FidesWriter dupWriter(dupFile, "BPFile");
    dupWriter.BeginStep();
    bool threw = false;
    try
    {
      dupWriter.WriteCollection(dupItems, nullptr);
    }
    catch (const std::exception&)
    {
      threw = true;
    }
    CHECK(threw, "WriteCollection should reject duplicate item names");
    dupWriter.EndStep();
    dupWriter.Close();
    std::filesystem::remove_all(dupFile, ec);
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
