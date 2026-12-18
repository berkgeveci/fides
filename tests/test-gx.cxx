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
#include <fides/viskores/Adapter.h>
#if FIDES_USE_MPI
#include <mpi.h>
#endif
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayHandleBasic.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/io/VTKDataSetWriter.h>

template <typename T>
static bool CheckField(const viskores::cont::DataSet& ds,
                       const std::string& vname,
                       const viskores::Range& range,
                       const viskores::Float64& tolerance)
{
  if (!ds.HasField(vname))
  {
    std::cerr << "Error: Field not found: " << vname << std::endl;
    return false;
  }
  viskores::Range rangeWithTol(range.Min - tolerance, range.Max + tolerance);

  viskores::cont::ArrayHandle<viskores::Range> rangeArray = ds.GetField(vname).GetRange();
  auto vRange = rangeArray.ReadPortal().Get(0);

  if (!rangeWithTol.Contains(vRange.Min) || !rangeWithTol.Contains(vRange.Max))
  {
    std::cerr << "Range for is incorrect for : " << vname << std::endl;
    return false;
  }

  return true;
}

namespace
{

/// The GX mesh of test-gx.json with \c extraValues added to its custom
/// coordinate system values.
viskores::cont::DataSet ReadGX(const std::string& jsonFile,
                               const std::string& dataDir,
                               const std::string& extraValues)
{
  std::ifstream stream(jsonFile);
  std::stringstream text;
  text << stream.rdbuf();
  std::string model = text.str();
  const std::string anchor = R"("surface_min_index": 190)";
  const auto at = model.find(anchor);
  if (at == std::string::npos)
  {
    throw std::runtime_error(jsonFile + " no longer has surface_min_index 190");
  }
  model.insert(at + anchor.size(), extraValues);
  fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
  const std::unordered_map<std::string, std::string> paths{ { "source", dataDir + "/test-gx.bp" } };
  reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(0));
  auto ir = reader.ReadDataSet(paths, selections);
  return fides::ToViskores(*ir).GetPartition(0);
}

} // anonymous namespace

int main(int argc, char** argv)
{
  if (argc < 3)
  {
    std::cerr << "Usage ./test-gx <name of the json file> <path of data source folder>"
                 "<optional write data>\n";
    std::cerr << "Example: ./test-gx ~/fides/tests/test-gx.json ~/fides/tests/data 1\n"
                 "\tThis outputs the data in .vtk format.\n";
    return 0;
  }

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif
  bool writeVTK = false;
  if (argc == 4)
  {
    writeVTK = std::atoi(argv[3]) == 1;
  }

  std::cerr << " Reading: " << argv[1] << std::endl;
  int retVal = 0;
  fides::io::DataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["source"] = std::string(argv[2]) + "/test-gx.bp";

  auto metaData = reader.ReadMetaData(paths);
  fides::metadata::Bool flag(false);
  metaData.Set(fides::keys::READ_AS_MULTIBLOCK(), flag);
  fides::metadata::Index step(0); // we want to read step 2
  metaData.Set(fides::keys::STEP_SELECTION(), step);

  auto ir = reader.ReadDataSet(paths, metaData);
  viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, metaData);
  if (output.GetNumberOfPartitions() != 1)
  {
    std::cerr << "Error: expected 1 output block, got " << output.GetNumberOfPartitions()
              << std::endl;
    retVal = 1;
  }
  const viskores::cont::DataSet& ds = output.GetPartition(0);

  if (ds.GetNumberOfCells() != 46109)
  {
    std::cerr << "Error: Expected 46109 cells, got: " << ds.GetNumberOfCells() << std::endl;
    retVal = 1;
  }
  if (ds.GetNumberOfPoints() != 46550)
  {
    std::cerr << "Error: Expected 46550 points, got: " << ds.GetNumberOfPoints() << std::endl;
    retVal = 1;
  }
  if (ds.GetNumberOfFields() != 8)
  {
    std::cerr << "Error: Expected 8 fields, got: " << ds.GetNumberOfFields() << std::endl;
    retVal = 1;
  }
  retVal =
    (CheckField<viskores::Float64>(ds, "Lambda", { -0.321798, 0.321798 }, 1e-5) ? retVal : 1);
  retVal = (CheckField<viskores::Float64>(ds, "nfp", { 5, 5 }, 1e-5) ? retVal : 1);
  retVal = (CheckField<viskores::Float64>(ds, "num_surfaces", { 10, 10 }, 1e-5) ? retVal : 1);
  retVal = (CheckField<viskores::Float64>(ds, "num_theta", { 50, 50 }, 1e-5) ? retVal : 1);
  retVal = (CheckField<viskores::Float64>(ds, "num_zeta", { 20, 20 }, 1e-5) ? retVal : 1);
  retVal = (CheckField<viskores::Float64>(ds, "SurfaceIndex", { 190, 199 }, 1e-5) ? retVal : 1);
  retVal =
    (CheckField<viskores::Float64>(ds, "surface_min_index", { 190, 190 }, 1e-5) ? retVal : 1);
  // A few synthesized points and Lambda values (computed once with this
  // importer; the coordinates are float32 in the file).
  {
    viskores::cont::ArrayHandle<viskores::Vec3f_64> points;
    viskores::cont::ArrayCopy(ds.GetCoordinateSystem().GetData(), points);
    viskores::cont::ArrayHandle<viskores::Float64> lambda;
    viskores::cont::ArrayCopy(ds.GetField("Lambda").GetData(), lambda);
    struct Known
    {
      viskores::Id Index;
      viskores::Vec3f_64 Point;
      double Lambda;
    };
    for (const Known& known :
         { Known{ 1000,
                  { 1.4968830347061157, 5.9110574722290039, -0.36286419630050659 },
                  0.11038552055663647 },
           Known{ 23456,
                  { 5.126197338104248, 1.3887126445770264, 0.86302155256271362 },
                  -0.30522416644055894 } })
    {
      const auto point = points.ReadPortal().Get(known.Index);
      if (viskores::Magnitude(point - known.Point) > 1e-5 ||
          std::abs(lambda.ReadPortal().Get(known.Index) - known.Lambda) > 1e-8)
      {
        std::cerr << "Error: GX point " << known.Index << " is " << point << ", Lambda "
                  << lambda.ReadPortal().Get(known.Index) << std::endl;
        retVal = 1;
      }
    }
  }

  // The coordinate system options: the full-torus case only, and the
  // theta / zeta sampling options, which give another mesh.
  try
  {
    ReadGX(argv[1], argv[2], R"(, "full_torus": false)");
    std::cerr << "Error: GX full_torus false should be refused" << std::endl;
    retVal = 1;
  }
  catch (const std::exception& e)
  {
    if (std::string(e.what()).find("full-torus") == std::string::npos)
    {
      std::cerr << "Error: GX full_torus false: unexpected error: " << e.what() << std::endl;
      retVal = 1;
    }
  }
  for (const std::string option : { "theta_zero_mid", "zeta_zero_mid" })
  {
    const viskores::cont::DataSet shifted = ReadGX(argv[1], argv[2], ", \"" + option + "\": true");
    viskores::cont::ArrayHandle<viskores::Vec3f_64> a, b;
    viskores::cont::ArrayCopy(ds.GetCoordinateSystem().GetData(), a);
    viskores::cont::ArrayCopy(shifted.GetCoordinateSystem().GetData(), b);
    if (shifted.GetNumberOfCells() == 0 ||
        (a.GetNumberOfValues() == b.GetNumberOfValues() &&
         viskores::Magnitude(a.ReadPortal().Get(1000) - b.ReadPortal().Get(1000)) < 1e-9))
    {
      std::cerr << "Error: GX " << option << " did not change the mesh" << std::endl;
      retVal = 1;
    }
  }

  if (writeVTK)
  {
    const auto& outputData = output.GetPartition(0);
    outputData.PrintSummary(std::cout);
    viskores::io::VTKDataSetWriter writer("gx-output.vtk");
    writer.WriteDataSet(outputData);
  }
#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
