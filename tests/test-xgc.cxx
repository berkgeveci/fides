//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetReader.h>

#include <vtkm/cont/ArrayHandleXGCCoordinates.h>
#include <vtkm/cont/ArrayRangeComputeTemplate.h>
#include <vtkm/cont/CellSetExtrude.h>

#include <vtkm/io/VTKDataSetWriter.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <string>
#include <unordered_map>

int main(int argc, char** argv)
{
  if (argc < 3)
  {
    std::cerr
      << "./xgc <name of the json file> <path of data source folder> <optional write data>\n";
    return 0;
  }

  bool writeVTK = false;
  if (argc >= 4)
    writeVTK = std::atoi(argv[3]) == 1;

#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  for (int addPlanes = 0; addPlanes < 3; addPlanes++)
  {
    std::string dataModelFile = std::string(argv[1]);
    fides::io::DataSetReader reader(dataModelFile);

    std::unordered_map<std::string, std::string> paths;
    paths["mesh"] = std::string(argv[2]) + "/";
    paths["3d"] = std::string(argv[2]) + "/";
    paths["diag"] = std::string(argv[2]) + "/";
    paths["units"] = std::string(argv[2]) + "/";

    auto metaData = reader.ReadMetaData(paths);

    fides::metadata::MetaData selections;
    if (addPlanes > 0)
    {
      fides::metadata::Size numAddPlanes(addPlanes);
      selections.Set(fides::keys::fusion::PLANE_INSERTION(), numAddPlanes);
    }

    fides::metadata::Index idx(2);
    selections.Set(fides::keys::STEP_SELECTION(), idx);
    bool val = false;
    fides::metadata::Bool addR(val), addPhi(val), addPsi(val);
    selections.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
    selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);
    selections.Set(fides::keys::fusion::ADD_PSI_FIELD(), addPsi);

    using FieldInfoType = fides::metadata::Vector<fides::metadata::FieldInformation>;
    FieldInfoType fieldSelection;
    fieldSelection.Data.push_back(
      fides::metadata::FieldInformation("pot0", fides::Association::FIELD_DATA));
    fieldSelection.Data.push_back(
      fides::metadata::FieldInformation("dpot", fides::Association::POINTS));

    if (addPsi.Value)
    {
      fieldSelection.Data.push_back(
        fides::metadata::FieldInformation("psi", fides::Association::FIELD_DATA));
      fieldSelection.Data.push_back(
        fides::metadata::FieldInformation("PSI", fides::Association::FIELD_DATA));
      fieldSelection.Data.push_back(
        fides::metadata::FieldInformation("psi_x", fides::Association::FIELD_DATA));
    }
    selections.Set(fides::keys::FIELDS(), fieldSelection);

    int stepCount = 0;
    while (1)
    {
      std::cout << "Step= " << stepCount << std::endl;
      if (stepCount > 10)
      {
        throw std::runtime_error("Should only be 10 steps in XGC file.");
      }

      fides::StepStatus status = reader.PrepareNextStep(paths);
      if (status == fides::StepStatus::EndOfStream)
      {
        break;
      }

      auto output = reader.ReadStep(paths, selections);
      if (output.GetNumberOfPartitions() == 0)
      {
        throw std::runtime_error("No output from XGC reader");
      }

      vtkm::cont::DataSet ds = output.GetPartition(0);

      // CellSet checks
      auto& cellSet = ds.GetCellSet();
      if (!cellSet.IsType<vtkm::cont::CellSetExtrude>())
      {
        throw std::runtime_error("CellSet for XGC should be type CellSetExtrude");
      }
      auto& csXGC = cellSet.Cast<vtkm::cont::CellSetExtrude>();
      if (!csXGC.GetIsPeriodic())
      {
        throw std::runtime_error("The json file specifies that this dataset should be periodic.");
      }

      vtkm::Id numExpectedPlanes = 4 * (1 + addPlanes);
      auto numPlanes = csXGC.GetNumberOfPlanes();
      if (numPlanes != numExpectedPlanes)
      {
        throw std::runtime_error("Wrong number of planes for XGC data.");
      }

      auto numPointsPerPlane = csXGC.GetNumberOfPointsPerPlane();
      if (numPointsPerPlane != 20694)
      {
        throw std::runtime_error("There should be 20,694 points per plane in this dataset.");
      }
      if (numPointsPerPlane * numPlanes != cellSet.GetNumberOfPoints())
      {
        throw std::runtime_error("The total number of points in the cell set is incorrect");
      }

      // CoordinateSystem checks
      vtkm::cont::CoordinateSystem coordSys = ds.GetCoordinateSystem(0);
      if (ds.GetNumberOfCoordinateSystems() < 1)
      {
        throw std::runtime_error("XGC should have a coordinate system");
      }
      if (numPointsPerPlane * numPlanes != coordSys.GetNumberOfPoints())
      {
        throw std::runtime_error(
          "The total number of points in the coordinate system is incorrect");
      }
      auto coords =
        coordSys.GetData().AsArrayHandle<vtkm::cont::ArrayHandleXGCCoordinates<double>>();
      auto coordsPortal = coords.ReadPortal();
      for (vtkm::Id i = 0; i < coordsPortal.GetNumberOfValues(); ++i)
      {
        auto v = coordsPortal.Get(i);

        if (v[2] < -0.63904 || v[2] > 2.33904)
        {
          throw std::runtime_error(
            "z-coordinate out of bounds specified by the rz field in xgc.mesh.bp");
        }
        for (vtkm::Id j = 0; j < 2; ++j)
        {
          if (!std::isfinite(v[j]))
          {
            throw std::runtime_error(
              "XGC coordinates should not be nan or inf. "
              "Check that make_ArrayHandleXGCCoordinates is being passed correct values.");
          }
        }
      }

      const auto& pot0AH =
        ds.GetField("pot0").GetData().AsArrayHandle<vtkm::cont::ArrayHandle<double>>();
      auto rangeArray = vtkm::cont::ArrayRangeCompute(pot0AH);
      auto rangePortal = rangeArray.ReadPortal();
      if (rangePortal.Get(0).Min < 1.67863 || rangePortal.Get(0).Min > 1.67865)
      {
        throw std::runtime_error("pot0 min is incorrect");
      }
      if (rangePortal.Get(0).Max < 90.7623 || rangePortal.Get(0).Max > 90.7625)
      {
        throw std::runtime_error("pot0 max is incorrect");
      }

      const auto& dpotAH = ds.GetField("dpot").GetData();
      if (dpotAH.IsType<vtkm::cont::ArrayHandleStride<double>>())
      {
        auto tmp = dpotAH.AsArrayHandle<vtkm::cont::ArrayHandleStride<double>>();
        rangeArray = vtkm::cont::ArrayRangeCompute(tmp, vtkm::cont::DeviceAdapterTagAny());
      }
      else if (dpotAH.IsType<vtkm::cont::ArrayHandle<double>>())
      {
        auto tmp = dpotAH.AsArrayHandle<vtkm::cont::ArrayHandle<double>>();
        rangeArray = vtkm::cont::ArrayRangeCompute(tmp, vtkm::cont::DeviceAdapterTagAny());
      }
      else
      {
        throw std::runtime_error("Unexpected type for dpot.");
      }

      rangePortal = rangeArray.ReadPortal();
      if (rangePortal.Get(0).Min < -15.1787 || rangePortal.Get(0).Min > -15.1785)
      {
        throw std::runtime_error("dpot min is incorrect");
      }
      if (rangePortal.Get(0).Max < 15.5977 || rangePortal.Get(0).Max > 15.5979)
      {
        throw std::runtime_error("dpot max is incorrect");
      }

      if (writeVTK)
      {
        std::string fname = "xgc-output.vtk";
        if (addPlanes > 0)
          fname = "xgc-output-" + std::to_string(addPlanes) + ".step" + std::to_string(stepCount) +
            ".vtk";

        std::cout << "writing output in vtk format to " << fname << std::endl;
        vtkm::io::VTKDataSetWriter writer(fname);
        writer.WriteDataSet(ds);
      }

      stepCount++;
    }

    if (stepCount != 10)
    {
      throw std::runtime_error("Should be 10 steps in XGC file.");
    }
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
