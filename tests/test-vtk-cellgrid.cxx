//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataContainer.h>
#include <fides/DataSetReader.h>

#include <vtkCellAttribute.h>
#include <vtkCellGrid.h>
#include <vtkDGCell.h>
#include <vtkDataArray.h>
#include <vtkPartitionedDataSet.h>
#include <vtkSmartPointer.h>
#include <vtkStringToken.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>

#define FAIL(msg)                                                 \
  do                                                              \
  {                                                               \
    std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
    retVal = 1;                                                   \
  } while (0)

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << " /path/to/test-vtk-cellgrid.json /path/to/dataroot\n";
    return 1;
  }

  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/dgHexahedra.bp";

  fides::metadata::MetaData selections;
  std::unique_ptr<fides::DataContainer> container =
    reader.ReadDataSet(paths, selections, fides::DataSetType::VTK);
  auto output = fides::GetAsVTKPDS(*container);

  if (output->GetNumberOfPartitions() != 1)
  {
    FAIL("expected 1 partition, got " << output->GetNumberOfPartitions());
  }

  auto* cg = vtkCellGrid::SafeDownCast(output->GetPartitionAsDataObject(0));
  if (!cg)
  {
    FAIL("expected vtkCellGrid partition; got "
         << (output->GetPartitionAsDataObject(0)
               ? output->GetPartitionAsDataObject(0)->GetClassName()
               : "null"));
    return retVal;
  }

  // Eight cell attributes were declared in the schema (shape + 7 fields).
  if (cg->GetCellAttributeIds().size() != 8)
  {
    FAIL("expected 8 cell attributes, got " << cg->GetCellAttributeIds().size());
  }

  auto* shapeAttr = cg->GetShapeAttribute();
  if (!shapeAttr)
  {
    FAIL("shape attribute is not set");
  }
  else if (shapeAttr->GetName() != vtkStringToken("shape"))
  {
    FAIL("shape attribute has unexpected name: " << shapeAttr->GetName().Data());
  }

  // dgHexahedra has a single cell type, vtkDGHex, with two hex cells.
  auto* meta = cg->GetCellType(vtkStringToken("vtkDGHex"));
  if (!meta)
  {
    FAIL("vtkDGHex cell metadata not registered on grid");
  }
  else
  {
    auto* dgCell = vtkDGCell::SafeDownCast(meta);
    if (!dgCell)
    {
      FAIL("vtkDGHex cell metadata is not a vtkDGCell");
    }
    else if (dgCell->GetCellSpec().SourceShape != vtkDGCell::Hexahedron)
    {
      FAIL("vtkDGHex CellSpec.SourceShape is not Hexahedron");
    }
  }

  // The discontinuous scalar0 field has 8 DOFs per cell × 2 cells = 16 values
  // with the first 8 == 0 and the next 8 == 1 (per dgHexahedra_conduit.yaml).
  auto* scalar0 = cg->GetCellAttributeByName("scalar0");
  if (!scalar0)
  {
    FAIL("scalar0 cell attribute missing");
  }
  else
  {
    auto info = scalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
    if (!values)
    {
      FAIL("scalar0/vtkDGHex values array missing");
    }
    else if (values->GetNumberOfTuples() != 2 || values->GetNumberOfComponents() != 8)
    {
      FAIL("scalar0 expected 2 tuples x 8 components, got " << values->GetNumberOfTuples() << " x "
                                                            << values->GetNumberOfComponents());
    }
    else
    {
      // First cell: all eight DOFs == 0; second cell: all eight DOFs == 1
      // (per dgHexahedra_conduit.yaml).
      double tuple0[8];
      double tuple1[8];
      values->GetTuple(0, tuple0);
      values->GetTuple(1, tuple1);
      for (int c = 0; c < 8; ++c)
      {
        if (tuple0[c] != 0.0)
        {
          FAIL("scalar0 cell0 component " << c << " expected 0, got " << tuple0[c]);
        }
        if (tuple1[c] != 1.0)
        {
          FAIL("scalar0 cell1 component " << c << " expected 1, got " << tuple1[c]);
        }
      }
    }
  }

  // Continuous scalar3 shares its DOFs with the "point-data" group.
  auto* scalar3 = cg->GetCellAttributeByName("scalar3");
  if (!scalar3)
  {
    FAIL("scalar3 cell attribute missing");
  }
  else
  {
    auto info = scalar3->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
    if (info.DOFSharing != vtkStringToken("point-data"))
    {
      FAIL("scalar3 DOFSharing not set to 'point-data'");
    }
  }

  // Asking for a Viskores dataset against a cell_grid model must fail with a
  // clear error rather than silently producing an empty output.
  bool threw = false;
  try
  {
    fides::io::DataSetReader reader2(argv[1]);
    auto bad = reader2.ReadDataSet(paths, selections, fides::DataSetType::Viskores);
    (void)bad;
  }
  catch (const std::runtime_error&)
  {
    threw = true;
  }
  if (!threw)
  {
    FAIL("reading a cell_grid into Viskores should have thrown");
  }

  // Multi-block fixture: same schema, BP file with two ADIOS2 blocks per
  // variable. Should produce two cellgrid partitions with identical content.
  fides::io::DataSetReader mbReader(argv[1]);
  std::unordered_map<std::string, std::string> mbPaths;
  mbPaths["source"] = std::string(argv[2]) + "/dgHexahedra-2blocks.bp";

  auto mbMeta = mbReader.ReadMetaData(mbPaths);
  const auto& mbBlocks = mbMeta.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_BLOCKS());
  if (mbBlocks.NumberOfItems != 2)
  {
    FAIL("multi-block fixture: expected 2 blocks from ReadMetaData, got "
         << mbBlocks.NumberOfItems);
  }

  auto mbContainer = mbReader.ReadDataSet(mbPaths, selections, fides::DataSetType::VTK);
  auto mbOutput = fides::GetAsVTKPDS(*mbContainer);

  if (mbOutput->GetNumberOfPartitions() != 2)
  {
    FAIL("multi-block fixture: expected 2 partitions, got " << mbOutput->GetNumberOfPartitions());
  }
  for (unsigned int p = 0; p < mbOutput->GetNumberOfPartitions(); ++p)
  {
    auto* mbCg = vtkCellGrid::SafeDownCast(mbOutput->GetPartitionAsDataObject(p));
    if (!mbCg)
    {
      FAIL("multi-block partition " << p << " is not a vtkCellGrid");
      continue;
    }
    if (mbCg->GetCellAttributeIds().size() != 8)
    {
      FAIL("multi-block partition " << p << " expected 8 cell attributes, got "
                                    << mbCg->GetCellAttributeIds().size());
    }
    if (!mbCg->GetShapeAttribute())
    {
      FAIL("multi-block partition " << p << " has no shape attribute");
    }
    auto* mbScalar0 = mbCg->GetCellAttributeByName("scalar0");
    if (mbScalar0)
    {
      auto info = mbScalar0->GetCellTypeInfo(vtkStringToken("vtkDGHex"));
      auto* values = info.GetArrayForRoleAs<vtkDataArray>(vtkStringToken("values"));
      if (!values || values->GetNumberOfTuples() != 2 || values->GetNumberOfComponents() != 8)
      {
        FAIL("multi-block partition " << p << " scalar0 values has unexpected shape");
      }
    }
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif

  return retVal;
}
