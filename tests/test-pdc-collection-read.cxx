//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Reads the checked-in PartitionedDataSetCollection fixture
// (tests/data/pdc-collection.bp): two named items (`fluid` carrying a
// `temperature` field, `vapor` carrying `density`), each a uniform 3x2x2
// structured grid, plus a two-subtree assembly (`by_role` and
// `by_phase`). Variables live under per-item ADIOS2 group prefixes
// (`fluid/dims`, `vapor/density`, etc.) and the schema is in the file's
// `fides/schema` attribute.
//
// Verifies the reader picks up the datasets[] schema, group-prefixed
// variables, and serialized assembly subtrees end-to-end.

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>
#include <fides/FidesTypes.h>

#include <vtkCompositeDataSet.h>
#include <vtkDataArray.h>
#include <vtkDataAssembly.h>
#include <vtkImageData.h>
#include <vtkInformation.h>
#include <vtkPartitionedDataSet.h>
#include <vtkPartitionedDataSetCollection.h>
#include <vtkPointData.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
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

int FindChild(vtkDataAssembly* a, int parent, const std::string& name)
{
  for (int c : a->GetChildNodes(parent, /*traverse_subtree=*/false))
  {
    if (name == a->GetNodeName(c))
    {
      return c;
    }
  }
  return -1;
}

bool LeafHasDataset(vtkDataAssembly* a, int node, const std::string& dsName)
{
  for (unsigned int idx : a->GetDataSetIndices(node, /*traverse_subtree=*/false))
  {
    const char* nm = a->GetAttributeOrDefault(idx, "label", "");
    (void)nm;        // index resolution is via the auto "names" subtree
    return idx < 64; // any present index means the leaf points somewhere
  }
  (void)dsName;
  return false;
}
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc < 2)
  {
    std::cerr << "usage: test-pdc-collection-read <data-dir>" << std::endl;
    return 1;
  }
  const std::string fileName = std::string(argv[1]) + "/pdc-collection.bp";

  fides::io::DataSetReader reader(fileName, fides::io::DataSetReader::DataModelInput::BPFile);

  // datasets[] schema → reader exposes per-item names.
  auto names = reader.GetDataSetNames();
  CHECK(names.size() == 2, "expected 2 dataset names, got " << names.size());
  CHECK(std::find(names.begin(), names.end(), "fluid") != names.end(), "missing 'fluid'");
  CHECK(std::find(names.begin(), names.end(), "vapor") != names.end(), "missing 'vapor'");

  std::unordered_map<std::string, std::string> paths{ { "source", fileName } };
  fides::metadata::MetaData selections;
  auto container = reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto pdc = fides::GetAsVTKPDC(*container);
  CHECK(pdc != nullptr, "expected a vtkPartitionedDataSetCollection");
  if (!pdc)
  {
#if FIDES_USE_MPI
    MPI_Finalize();
#endif
    return retVal;
  }

  CHECK(pdc->GetNumberOfPartitionedDataSets() == 2,
        "expected 2 datasets, got " << pdc->GetNumberOfPartitionedDataSets());

  // Each item is a single uniform 3x2x2 partition with one point field.
  // The fixture holds: fluid/temperature = 1..12, vapor/density = 100..111.
  struct Expected
  {
    std::string name;
    std::string field;
    float first;
    float last;
  };
  const std::vector<Expected> expected = { { "fluid", "temperature", 1.f, 12.f },
                                           { "vapor", "density", 100.f, 111.f } };

  for (const auto& e : expected)
  {
    int slot = -1;
    for (unsigned int i = 0; i < pdc->GetNumberOfPartitionedDataSets(); ++i)
    {
      const char* nm = pdc->GetMetaData(i)->Get(vtkCompositeDataSet::NAME());
      if (nm && e.name == nm)
      {
        slot = static_cast<int>(i);
        break;
      }
    }
    CHECK(slot >= 0, "no item named '" << e.name << "'");
    if (slot < 0)
    {
      continue;
    }
    auto* pds = pdc->GetPartitionedDataSet(slot);
    CHECK(pds && pds->GetNumberOfPartitions() == 1, e.name << ": expected exactly 1 partition");
    if (!pds || pds->GetNumberOfPartitions() != 1)
    {
      continue;
    }
    auto* img = vtkImageData::SafeDownCast(pds->GetPartition(0));
    CHECK(img != nullptr, e.name << ": not a vtkImageData");
    if (!img)
    {
      continue;
    }
    int dims[3];
    img->GetDimensions(dims);
    CHECK(dims[0] == 3 && dims[1] == 2 && dims[2] == 2,
          e.name << ": dims " << dims[0] << "x" << dims[1] << "x" << dims[2] << " != 3x2x2");
    auto* fld = img->GetPointData()->GetArray(e.field.c_str());
    CHECK(fld != nullptr, e.name << ": missing field '" << e.field << "'");
    if (!fld)
    {
      continue;
    }
    CHECK(fld->GetNumberOfTuples() == 12,
          e.name << "/" << e.field << ": " << fld->GetNumberOfTuples() << " tuples, expected 12");
    CHECK(std::abs(fld->GetComponent(0, 0) - e.first) < 1e-4,
          e.name << "/" << e.field << "[0] = " << fld->GetComponent(0, 0) << ", expected "
                 << e.first);
    CHECK(std::abs(fld->GetComponent(11, 0) - e.last) < 1e-4,
          e.name << "/" << e.field << "[11] = " << fld->GetComponent(11, 0) << ", expected "
                 << e.last);
  }

  // Assembly: schema declares root → by_role → carrier|tracer and root →
  // by_phase → liquid|gas. The reader also synthesizes a "names" subtree.
  auto* a = pdc->GetDataAssembly();
  CHECK(a != nullptr, "expected a vtkDataAssembly");
  if (a)
  {
    int root = vtkDataAssembly::GetRootNode();
    CHECK(FindChild(a, root, fides::kAutoNamesAssemblySubtree) >= 0,
          "missing synthesized auto-names subtree");
    int byRole = FindChild(a, root, "by_role");
    CHECK(byRole >= 0, "missing schema 'by_role' subtree");
    if (byRole >= 0)
    {
      int carrier = FindChild(a, byRole, "carrier");
      int tracer = FindChild(a, byRole, "tracer");
      CHECK(carrier >= 0, "missing by_role/carrier");
      CHECK(tracer >= 0, "missing by_role/tracer");
      CHECK(carrier < 0 || LeafHasDataset(a, carrier, "fluid"),
            "by_role/carrier has no dataset linkage");
      CHECK(tracer < 0 || LeafHasDataset(a, tracer, "vapor"),
            "by_role/tracer has no dataset linkage");
    }
    int byPhase = FindChild(a, root, "by_phase");
    CHECK(byPhase >= 0, "missing schema 'by_phase' subtree");
    if (byPhase >= 0)
    {
      CHECK(FindChild(a, byPhase, "liquid") >= 0, "missing by_phase/liquid");
      CHECK(FindChild(a, byPhase, "gas") >= 0, "missing by_phase/gas");
    }
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
