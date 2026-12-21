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
#include <adios2.h>

#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <viskores/Math.h>
#include <viskores/VectorAnalysis.h>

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

/// The Fourier amplitudes of the GX file, read with ADIOS alone: the test
/// calculates points from them without the reader or the importer.
struct GXPoint
{
  viskores::Vec3f_64 Point;
  double Lambda;
};

struct GXAmplitudes
{
  std::vector<double> Xm, Xn, Rmnc, Zmns, Lmns;
  int NFP = 0;

  /// The point of a surface at the angles \c theta and \c zeta of a field
  /// period: R and Lambda are sums over the modes (m, n) of rmnc cos(m theta
  /// - n zeta) and lmns sin(m theta - n zeta), Z likewise with zmns, and
  /// the toroidal angle is zeta plus the field period's offset.
  GXPoint At(size_t surface, int period, double theta, double zeta) const
  {
    const size_t numAmplitudes = this->Xm.size();
    double r = 0, z = 0, lambda = 0;
    for (size_t i = 0; i < numAmplitudes; ++i)
    {
      const double angle = this->Xm[i] * theta - this->Xn[i] * zeta;
      r += this->Rmnc[surface * numAmplitudes + i] * std::cos(angle);
      z += this->Zmns[surface * numAmplitudes + i] * std::sin(angle);
      lambda += this->Lmns[surface * numAmplitudes + i] * std::sin(angle);
    }
    const double phi = zeta + viskores::TwoPi() * period / this->NFP;
    return GXPoint{ { r * std::cos(phi), r * std::sin(phi), z }, lambda };
  }
};

GXAmplitudes ReadGXAmplitudes(const std::string& file)
{
  adios2::ADIOS adios;
  adios2::IO io = adios.DeclareIO("gx-amplitudes");
  adios2::Engine engine = io.Open(file, adios2::Mode::ReadRandomAccess);
  GXAmplitudes amplitudes;
  auto read = [&](const char* name, std::vector<double>& values) {
    auto variable = io.InquireVariable<double>(name);
    if (!variable)
    {
      throw std::runtime_error(file + " has no double variable " + name);
    }
    variable.SetStepSelection({ 0, 1 });
    engine.Get(variable, values, adios2::Mode::Sync);
  };
  read("xm", amplitudes.Xm);
  read("xn", amplitudes.Xn);
  read("rmnc", amplitudes.Rmnc);
  read("zmns", amplitudes.Zmns);
  read("lmns", amplitudes.Lmns);
  auto nfp = io.InquireVariable<int32_t>("nfp");
  if (!nfp)
  {
    throw std::runtime_error(file + " has no int32 variable nfp");
  }
  nfp.SetStepSelection({ 0, 1 });
  int32_t value = 0;
  engine.Get(nfp, value, adios2::Mode::Sync);
  amplitudes.NFP = value;
  engine.Close();
  if (amplitudes.Xm.empty() || amplitudes.Xn.size() != amplitudes.Xm.size() ||
      amplitudes.Rmnc.size() < 200 * amplitudes.Xm.size() ||
      amplitudes.Zmns.size() != amplitudes.Rmnc.size() ||
      amplitudes.Lmns.size() != amplitudes.Rmnc.size() || amplitudes.NFP < 1)
  {
    throw std::runtime_error(file + " does not have the amplitudes of 200 surfaces");
  }
  return amplitudes;
}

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
  // A few points and their Lambda values, calculated here from the
  // amplitudes read with ADIOS alone, at known surfaces and angles. Each one
  // is looked for by its position: CleanGrid merges the points of the seams
  // and numbers the rest in an order that differs between platforms, so a
  // point index means nothing.
  try
  {
    const GXAmplitudes amplitudes = ReadGXAmplitudes(paths["source"]);
    const viskores::Id numTheta = 50;
    const viskores::Id numZeta = 20;
    viskores::cont::ArrayHandle<viskores::Vec3f_64> points;
    viskores::cont::ArrayCopy(ds.GetCoordinateSystem().GetData(), points);
    viskores::cont::ArrayHandle<viskores::Float64> lambda;
    viskores::cont::ArrayCopy(ds.GetField("Lambda").GetData(), lambda);
    const auto pointsPortal = points.ReadPortal();
    const auto lambdaPortal = lambda.ReadPortal();
    if (amplitudes.NFP != 5 || lambdaPortal.GetNumberOfValues() != pointsPortal.GetNumberOfValues())
    {
      std::cerr << "Error: GX nfp is " << amplitudes.NFP << " and Lambda has "
                << lambdaPortal.GetNumberOfValues() << " values for "
                << pointsPortal.GetNumberOfValues() << " points" << std::endl;
      retVal = 1;
    }
    // The first, a middle and the last of each index: the last theta and
    // the last zeta are the seams, merged with the first ones.
    for (const size_t surface : { 190, 194, 199 })
    {
      for (const int period : { 0, 3, 4 })
      {
        for (const viskores::Id zi : { 0, 7, 19 })
        {
          for (const viskores::Id ti : { 0, 13, 49 })
          {
            const double theta = viskores::TwoPi() * static_cast<double>(ti) / (numTheta - 1);
            const double zeta =
              (viskores::TwoPi() / amplitudes.NFP) * static_cast<double>(zi) / (numZeta - 1);
            const GXPoint expected = amplitudes.At(surface, period, theta, zeta);
            viskores::Id nearest = -1;
            double nearestDistance = std::numeric_limits<double>::max();
            for (viskores::Id i = 0; i < pointsPortal.GetNumberOfValues(); ++i)
            {
              const double distance = viskores::Magnitude(pointsPortal.Get(i) - expected.Point);
              if (distance < nearestDistance)
              {
                nearestDistance = distance;
                nearest = i;
              }
            }
            if (nearest < 0 || nearestDistance > 1e-5 ||
                std::abs(lambdaPortal.Get(nearest) - expected.Lambda) > 1e-8)
            {
              std::cerr << "Error: GX surface " << surface << ", field period " << period
                        << ", zeta " << zeta << ", theta " << theta << " should be at "
                        << expected.Point << " with Lambda " << expected.Lambda;
              if (nearest >= 0)
              {
                std::cerr << "; the nearest point is " << pointsPortal.Get(nearest)
                          << " with Lambda " << lambdaPortal.Get(nearest);
              }
              std::cerr << std::endl;
              retVal = 1;
            }
          }
        }
      }
    }
  }
  catch (const std::exception& e)
  {
    std::cerr << "Error: GX points could not be checked: " << e.what() << std::endl;
    retVal = 1;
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
