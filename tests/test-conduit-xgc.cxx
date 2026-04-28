//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#if !FIDES_USE_CONDUIT
#error ConfigError: Please, reconfigure with -DFIDES_USE_CONDUIT=ON (and possibly -DConduit_ROOT=<path/to/conduit>)
#endif

#include <fides/DataSetReader.h>
#include <fides/ExternalDataRegistry.h>
#include <fides/FidesTypes.h>

#include "conduit.hpp"

#include <viskores/cont/ArrayHandleXGCCoordinates.h>
#include <viskores/cont/CellSetExtrude.h>

#include <viskores/io/VTKDataSetWriter.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

static void CheckDataSet(const viskores::cont::DataSet& ds, int addPlanes = 0)
{
  const auto& cellSet = ds.GetCellSet();
  if (!cellSet.IsType<viskores::cont::CellSetExtrude>())
  {
    throw std::runtime_error("CellSet for XGC should be type CellSetExtrude");
  }
  auto csXGC = cellSet.AsCellSet<viskores::cont::CellSetExtrude>();
  if (!csXGC.GetIsPeriodic())
  {
    throw std::runtime_error("The json file specifies that this dataset should be periodic.");
  }

  viskores::Id numExpectedPlanes = 4 * (1 + addPlanes);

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
  const auto& coordSys = ds.GetCoordinateSystem(0);
  if (ds.GetNumberOfCoordinateSystems() < 1)
  {
    throw std::runtime_error("XGC should have a coordinate system");
  }
  if (numPointsPerPlane * numPlanes != coordSys.GetNumberOfPoints())
  {
    throw std::runtime_error("The total number of points in the coordinate system is incorrect");
  }
  const auto& coords =
    coordSys.GetData().AsArrayHandle<viskores::cont::ArrayHandleXGCCoordinates<double>>();
  const auto coordsPortal = coords.ReadPortal();
  for (viskores::Id i = 0; i < coordsPortal.GetNumberOfValues(); ++i)
  {
    auto v = coordsPortal.Get(i);

    if (v[2] < -0.63904 || v[2] > 2.33904)
    {
      throw std::runtime_error(
        "z-coordinate out of bounds specified by the rz field in xgc.mesh.bp");
    }
    for (viskores::Id j = 0; j < 2; ++j)
    {
      if (!std::isfinite(v[j]))
      {
        throw std::runtime_error(
          "XGC coordinates should not be nan or inf. "
          "Check that make_ArrayHandleXGCCoordinates is being passed correct values.");
      }
    }
  }
}

template <typename T>
static void CheckField(const viskores::cont::DataSet& ds,
                       const std::string& vname,
                       const viskores::Range& minRange,
                       const viskores::Range& maxRange)
{
  if (!ds.HasField(vname))
  {
    throw std::runtime_error("Field not found: " + vname);
  }

  viskores::cont::ArrayHandle<viskores::Range> rangeArray = ds.GetField(vname).GetRange();
  auto vRange = rangeArray.ReadPortal().Get(0);
  if (!minRange.Contains(vRange.Min) || !maxRange.Contains(vRange.Max))
  {
    throw std::runtime_error("Range for " + vname + " is incorrect");
  }
}

template <typename T>
static void CheckField(const viskores::cont::DataSet& ds, const std::string& vname)
{
  viskores::Range r(-1e20, 1e20);
  CheckField<T>(ds, vname, r, r);
}


int main(int argc, char** argv)
{
#ifdef FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc < 6)
  {
    std::cerr << "Error: expected 5 arguments.\nUsage:\n  " << argv[0]
              << " <path to yaml files...> <path to fides data model>" << std::endl;
    return 1;
  }


  // read a node per source
  // register each, get a token for each
  // use the tokens in ReadMetaData/ReadDataSet

  conduit::Node meshNode;
  conduit::Node threeDNode;
  conduit::Node diagNode;
  conduit::Node unitsNode;

  std::vector<conduit::Node*> nodes = { &meshNode, &threeDNode, &diagNode, &unitsNode };

  std::string yamlContents;
  for (int i = 1; i < 5; ++i)
  {
    std::ostringstream sstr;
    std::cout << "Parsing yaml file: " << argv[i] << std::endl;
    const std::string yamlPath = argv[i];
    std::ifstream in(yamlPath);
    sstr << in.rdbuf();
    yamlContents = sstr.str();
    nodes[i - 1]->parse(yamlContents);
    nodes[i - 1]->print();
  }

  std::vector<std::string> tokens;
  for (auto nodePtr : nodes)
  {
    auto wrappedNode = fides::WrapExternal(nodePtr);
    std::string token = fides::io::ExternalDataRegistry::Instance().Register(wrappedNode);
    std::cout << "Got a token: " << token << std::endl;
    tokens.push_back(token);
  }

  const std::unordered_map<std::string, std::string> tokenMap{
    { "mesh", tokens[0] }, { "3d", tokens[1] }, { "diag", tokens[2] }, { "units", tokens[3] }
  };

  fides::io::DataSetReader reader(argv[5]);
  auto metaData = reader.ReadMetaData(tokenMap);

  viskores::cont::PartitionedDataSet output = reader.ReadDataSet(tokenMap, metaData);

  return 0;

  bool writeVTK = false;
  // if (argc >= 3)
  //   writeVTK = std::atoi(argv[2]) == 1;

  std::vector<bool> boolVals = { true, false };
  for (const auto& isPeriodic : boolVals)
  {
    for (int addPlanes = 0; addPlanes < 3; addPlanes++)
    {
      std::string dataModelFile = std::string(argv[1]);
      fides::io::DataSetReader reader(dataModelFile);

      metaData = reader.ReadMetaData();

      fides::metadata::MetaData selections;
      fides::metadata::Bool periodic(isPeriodic);
      selections.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), periodic);
      if (addPlanes > 0)
      {
        fides::metadata::Size numAddPlanes(addPlanes);
        selections.Set(fides::keys::fusion::PLANE_INSERTION(), numAddPlanes);
      }

      fides::metadata::Index idx(2);
      selections.Set(fides::keys::STEP_SELECTION(), idx);

      fides::metadata::Bool addR(true), addPhi(true), addPsi(true);
      selections.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
      selections.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);
      selections.Set(fides::keys::fusion::ADD_PSI_FIELD(), addPsi);

      viskores::cont::PartitionedDataSet output = reader.ReadDataSet(selections);
      if (output.GetNumberOfPartitions() == 0)
      {
        throw std::runtime_error("No output from XGC reader");
      }

      const auto& ds = output.GetPartition(0);

      CheckDataSet(ds, addPlanes);

      CheckField<viskores::Float64>(
        ds, "pot0", viskores::Range(1.67863, 1.67865), viskores::Range(90.7623, 90.7625));
      CheckField<viskores::Float64>(
        ds, "dpot", viskores::Range(-15.1787, -15.1785), viskores::Range(15.5977, 15.5979));

      CheckField<viskores::Float64>(
        ds, "R", viskores::Range(1.060, 1.061), viskores::Range(2.339, 2.34));
      CheckField<viskores::Float64>(
        ds, "Psi", viskores::Range(-.001, 0.001), viskores::Range(0.02463, 0.02464));

      viskores::Float64 N = static_cast<viskores::Float64>((4 * (1 + addPlanes)));
      viskores::Float64 phiMax = viskores::TwoPi() * (N - 1) / N;
      CheckField<viskores::Float64>(
        ds, "Phi", viskores::Range(-.001, 0.001), viskores::Range(phiMax - 0.01, phiMax + 0.01));

      if (writeVTK)
      {
        std::string fname = "xgc-output.vtk";
        if (addPlanes > 0)
          fname = "xgc-output-" + std::to_string(addPlanes) + ".vtk";
        std::cout << "writing output in vtk format to " << fname << std::endl;
        viskores::io::VTKDataSetWriter writer(fname);
        writer.WriteDataSet(ds);
      }
    }
  }

  //Do a time varying test.
  std::string dataModelFile = std::string(argv[1]);
  // fides::io::DataSetReader reader(dataModelFile);

  metaData = reader.ReadMetaData();

  bool val = true;
  fides::metadata::Bool addR(val), addPhi(val), addPsi(val);
  metaData.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
  metaData.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);
  metaData.Set(fides::keys::fusion::ADD_PSI_FIELD(), addPsi);

  int stepCount = 0;
  while (true)
  {
    std::cout << "Step= " << stepCount << std::endl;
    fides::StepStatus status = reader.PrepareNextStep();
    if (status == fides::StepStatus::EndOfStream)
    {
      break;
    }

    auto output = reader.ReadDataSet(metaData);
    if (output.GetNumberOfPartitions() != 1)
    {
      std::cerr << "Error: expected 1 output block, got " << output.GetNumberOfPartitions()
                << std::endl;
    }
    const auto& ds = output.GetPartition(0);
    CheckDataSet(ds);

    CheckField<viskores::Float64>(ds, "pot0");
    CheckField<viskores::Float64>(ds, "dpot");

    CheckField<viskores::Float64>(
      ds, "R", viskores::Range(1.060, 1.061), viskores::Range(2.339, 2.34));
    CheckField<viskores::Float64>(
      ds, "Psi", viskores::Range(-.001, 0.001), viskores::Range(0.02463, 0.02464));

    viskores::Float64 phiMax = viskores::TwoPi() * 0.75;
    CheckField<viskores::Float64>(
      ds, "Phi", viskores::Range(-.001, 0.001), viskores::Range(phiMax - 0.01, phiMax + 0.01));

    stepCount++;
  }

  for (auto token : tokens)
  {
    fides::io::ExternalDataRegistry::Instance().Unregister(token);
  }

#ifdef FIDES_USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
