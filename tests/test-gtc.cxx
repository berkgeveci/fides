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
#include <fides/OutputBuilder.h>
#include <fides/viskores/Adapter.h>
#if FIDES_USE_MPI
#include <mpi.h>
#endif
#include <filesystem>
#include <fstream>
#include <regex>
#include <sstream>
#include <string>
#include <unordered_map>

#include <adios2.h>

#include <conduit.hpp>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/ArrayRangeCompute.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/PartitionedDataSet.h>
#include <viskores/io/VTKDataSetWriter.h>

namespace
{

/// Copies the variables of \c source to \c target step by step, writing
/// every array as 3 ADIOS blocks split along its first dimension (the
/// planes of a mesh array, a third of igrid / index-shift), and scalars as
/// they are.
template <typename T>
void CopyAsBlocks(adios2::IO& in,
                  adios2::Engine& reader,
                  adios2::IO& out,
                  adios2::Engine& writer,
                  const std::string& name)
{
  auto variable = in.InquireVariable<T>(name);
  std::vector<T> data;
  reader.Get(variable, data, adios2::Mode::Sync);
  const adios2::Dims shape = variable.Shape();
  auto target = out.InquireVariable<T>(name);
  if (!target)
  {
    target = out.DefineVariable<T>(name, shape, adios2::Dims(shape.size(), 0), shape);
  }
  if (shape.empty())
  {
    writer.Put(target, data.data(), adios2::Mode::Sync);
    return;
  }
  const size_t stride = data.size() / shape[0];
  size_t start = 0;
  for (size_t block = 0; block < 3; ++block)
  {
    const size_t rows = shape[0] / 3 + (block < shape[0] % 3 ? 1 : 0);
    adios2::Dims blockStart(shape.size(), 0);
    adios2::Dims blockCount = shape;
    blockStart[0] = start;
    blockCount[0] = rows;
    target.SetSelection({ blockStart, blockCount });
    writer.Put(target, data.data() + start * stride, adios2::Mode::Sync);
    start += rows;
  }
}

void WriteThreeBlocks(const std::string& source, const std::string& target)
{
  std::error_code ec;
  std::filesystem::remove_all(target, ec);
  adios2::ADIOS adios;
  adios2::IO in = adios.DeclareIO("gtc-in");
  adios2::IO out = adios.DeclareIO("gtc-out");
  out.SetEngine("BP5");
  adios2::Engine reader = in.Open(source, adios2::Mode::Read);
  adios2::Engine writer = out.Open(target, adios2::Mode::Write);
  while (reader.BeginStep() == adios2::StepStatus::OK)
  {
    writer.BeginStep();
    for (const auto& variable : in.AvailableVariables())
    {
      const std::string type = variable.second.at("Type");
      if (type == "float")
      {
        CopyAsBlocks<float>(in, reader, out, writer, variable.first);
      }
      else if (type == "int32_t")
      {
        CopyAsBlocks<int32_t>(in, reader, out, writer, variable.first);
      }
      else
      {
        throw std::runtime_error("Unexpected GTC variable type " + type);
      }
    }
    reader.EndStep();
    writer.EndStep();
  }
  reader.Close();
  writer.Close();
}

std::vector<double> ValuesOf(const viskores::cont::UnknownArrayHandle& array)
{
  viskores::cont::ArrayHandle<viskores::Float64> copy;
  viskores::cont::ArrayCopy(array, copy);
  auto portal = copy.ReadPortal();
  std::vector<double> values(static_cast<size_t>(portal.GetNumberOfValues()));
  for (viskores::Id i = 0; i < portal.GetNumberOfValues(); ++i)
  {
    values[static_cast<size_t>(i)] = portal.Get(i);
  }
  return values;
}

/// Whether two GTC data sets have the same points, cells and fields.
bool SameDataSet(const viskores::cont::DataSet& a, const viskores::cont::DataSet& b)
{
  viskores::cont::ArrayHandle<viskores::Vec3f_64> pa, pb;
  viskores::cont::ArrayCopy(a.GetCoordinateSystem().GetData(), pa);
  viskores::cont::ArrayCopy(b.GetCoordinateSystem().GetData(), pb);
  if (pa.GetNumberOfValues() != pb.GetNumberOfValues() ||
      a.GetNumberOfCells() != b.GetNumberOfCells() ||
      a.GetNumberOfFields() != b.GetNumberOfFields())
  {
    return false;
  }
  for (viskores::Id i = 0; i < pa.GetNumberOfValues(); ++i)
  {
    if (pa.ReadPortal().Get(i) != pb.ReadPortal().Get(i))
    {
      return false;
    }
  }
  using Cells = viskores::cont::CellSetSingleType<>;
  const auto ca = a.GetCellSet().AsCellSet<Cells>().GetConnectivityArray(
    viskores::TopologyElementTagCell{}, viskores::TopologyElementTagPoint{});
  const auto cb = b.GetCellSet().AsCellSet<Cells>().GetConnectivityArray(
    viskores::TopologyElementTagCell{}, viskores::TopologyElementTagPoint{});
  if (ValuesOf(ca) != ValuesOf(cb))
  {
    return false;
  }
  for (viskores::IdComponent f = 0; f < a.GetNumberOfFields(); ++f)
  {
    const auto& field = a.GetField(f);
    if (!b.HasField(field.GetName(), field.GetAssociation()) ||
        ValuesOf(field.GetData()) !=
          ValuesOf(b.GetField(field.GetName(), field.GetAssociation()).GetData()))
    {
      return false;
    }
  }
  return true;
}

/// The data model of \c jsonFile with its data source given at read time.
std::string InputModel(const std::string& jsonFile)
{
  std::ifstream stream(jsonFile);
  std::stringstream text;
  text << stream.rdbuf();
  std::string model = text.str();
  const std::regex relative(R"("filename_mode":\s*"relative",\s*"filename":\s*"data/gtc.bp")");
  return std::regex_replace(model, relative, R"("filename_mode": "input")");
}

/// GTC data written as several ADIOS blocks reads as one mesh, the same as
/// written as one block: test-gtc.json groups every block into one
/// partition. A BLOCK_SELECTION of 0 selects that partition; other ids are
/// refused.
int CheckThreeBlocks(const std::string& jsonFile)
{
  int retVal = 0;
  const std::string dataDir = std::filesystem::path(jsonFile).parent_path().string() + "/data";
  const std::string threeBlocks = "gtc-3-blocks.bp";
  WriteThreeBlocks(dataDir + "/gtc.bp", threeBlocks);
  const std::string model = InputModel(jsonFile);

  auto read = [&model](const std::string& file, size_t step, fides::metadata::MetaData selections) {
    fides::io::DataSetReader reader(model, fides::io::DataSetReader::DataModelInput::JSONString);
    const std::unordered_map<std::string, std::string> paths{ { "source", file } };
    reader.ReadMetaData(paths);
    selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(step));
    return reader.ReadDataSet(paths, selections);
  };
  for (size_t step = 0; step < 2; ++step)
  {
    for (const bool isPeriodic : { true, false })
    {
      fides::metadata::MetaData options;
      options.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(),
                  fides::metadata::Bool(isPeriodic));
      options.Set(fides::keys::fusion::ADD_R_FIELD(), fides::metadata::Bool(true));
      options.Set(fides::keys::fusion::ADD_PHI_FIELD(), fides::metadata::Bool(true));
      auto oneIR = read(dataDir + "/gtc.bp", step, {});
      auto threeIR = read(threeBlocks, step, {});
      const conduit::Node& parts = threeIR->GetOutputNode()["items"][0]["partitions"];
      if (parts.number_of_children() != 1 || parts[0]["units/count"].to_int64() != 3)
      {
        std::cerr << "GTC in 3 blocks: expected one partition of 3 units" << std::endl;
        retVal = 1;
        continue;
      }
      auto one = fides::ToViskores(*oneIR, options);
      auto three = fides::ToViskores(*threeIR, options);
      if (one.GetNumberOfPartitions() != 1 || three.GetNumberOfPartitions() != 1 ||
          three.GetPartition(0).GetNumberOfCells() == 0 ||
          !SameDataSet(one.GetPartition(0), three.GetPartition(0)))
      {
        std::cerr << "GTC in 3 blocks differs from GTC in one block (step " << step << ", periodic "
                  << isPeriodic << ")" << std::endl;
        retVal = 1;
      }
    }
  }

  fides::metadata::MetaData first;
  first.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 0 }));
  if (fides::ToViskores(*read(threeBlocks, 0, first)).GetNumberOfPartitions() != 1)
  {
    std::cerr << "GTC: BLOCK_SELECTION 0 should select the whole mesh" << std::endl;
    retVal = 1;
  }
  fides::metadata::MetaData second;
  second.Set(fides::keys::BLOCK_SELECTION(), fides::metadata::Vector<size_t>({ 1 }));
  bool refused = false;
  try
  {
    read(threeBlocks, 0, second);
  }
  catch (const std::exception&)
  {
    refused = true;
  }
  if (!refused)
  {
    std::cerr << "GTC: BLOCK_SELECTION 1 should be refused" << std::endl;
    retVal = 1;
  }
  return retVal;
}

} // anonymous namespace

int main(int argc, char** argv)
{
  if (argc < 2)
  {
    std::cerr << "Usage ./test-gtc <name of the json file> <optional write data>\n";
    std::cerr << "Example: ./test-gtc ~/fides/tests/test-gtc.json 1\n"
                 "\tThis outputs the data in .vtk format.\n";
    return 1;
  }

#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  bool writeVTK = false;
  if (argc >= 3)
    writeVTK = std::atoi(argv[2]) == 1;

  int retVal = 0;
  std::vector<bool> boolVals = { true, false };
  for (const auto& isPeriodic : boolVals)
  {
    for (int addPlanes = 0; addPlanes < 3; addPlanes++)
    {
      fides::io::DataSetReader reader(argv[1]);

      std::cout << "Reading: " << argv[1] << std::endl;
      std::cout << "ap= " << addPlanes << " per= " << isPeriodic << std::endl;
      auto metaData = reader.ReadMetaData();

      fides::metadata::Bool periodic(isPeriodic);
      metaData.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(), periodic);

      if (addPlanes > 0)
      {
        fides::metadata::Size numAddPlanes(addPlanes);
        metaData.Set(fides::keys::fusion::PLANE_INSERTION(), numAddPlanes);
      }

      fides::metadata::Bool addR(true), addPhi(true);
      metaData.Set(fides::keys::fusion::ADD_R_FIELD(), addR);
      metaData.Set(fides::keys::fusion::ADD_PHI_FIELD(), addPhi);

      int stepCount = 0;
      while (true)
      {
        std::cout << "Step= " << stepCount << std::endl;

        if (stepCount > 2)
        {
          std::cerr << "Should only be 2 steps in GTC file." << std::endl;
          retVal = 1;
          break;
        }

        fides::StepStatus status = reader.PrepareNextStep();
        if (status == fides::StepStatus::EndOfStream)
        {
          break;
        }

        auto ir = reader.ReadDataSet(metaData);
        viskores::cont::PartitionedDataSet output = fides::ToViskores(*ir, metaData);
        if (output.GetNumberOfPartitions() != 1)
        {
          std::cerr << "Error: expected 1 output block, got " << output.GetNumberOfPartitions()
                    << std::endl;
          retVal = 1;
        }
        viskores::cont::DataSet ds = output.GetPartition(0);
        viskores::cont::UnknownCellSet cellSet = ds.GetCellSet();

        if (!cellSet.IsType<viskores::cont::CellSetSingleType<>>())
        {
          std::cerr << "Wrong cell type. Expected CellSetSingleType." << std::endl;
          retVal = 1;
        }

        viskores::cont::CellSetSingleType<> css =
          cellSet.AsCellSet<viskores::cont::CellSetSingleType<>>();
        static constexpr viskores::Id numTrisPerPlane = 3868;
        static constexpr viskores::Id numPlanes = 8;
        viskores::Id totNumPlanes = numPlanes * (1 + addPlanes);
        //If *not* periodic, we don't add an extra set of cells.
        if (!isPeriodic)
          totNumPlanes--;
        viskores::Id numExpectedCells = numTrisPerPlane * totNumPlanes;

        if (css.GetNumberOfCells() != numExpectedCells)
        {
          std::cerr << "expected= " << numExpectedCells << std::endl;
          std::cerr << "Wrong number of cells: " << css.GetNumberOfCells() << std::endl;
          std::cerr << numExpectedCells << std::endl;
          retVal = 1;
        }
        if (css.GetCellShapeAsId() != viskores::CellShapeTagWedge::Id)
        {
          std::cerr << "Wrong cell type." << std::endl;
          retVal = 1;
        }

        viskores::Id nPts = ds.GetNumberOfPoints();
        viskores::Id numExpectedPoints = 17160 * (1 + addPlanes);
        if (nPts != numExpectedPoints)
        {
          std::cerr << "Wrong number of points: " << nPts << " expected: " << numExpectedPoints
                    << std::endl;
          retVal = 1;
        }

        //Make sure we got what we asked for.
        std::vector<std::string> reqFields = { "phi", "b", "R", "Phi" };
        for (const auto& f : reqFields)
        {
          if (!ds.HasPointField(f))
          {
            std::cerr << "Missing field: " << f << std::endl;
            retVal = 1;
          }
        }

        //Check that all fields are the right size.
        for (viskores::Id i = 0; i < ds.GetNumberOfFields(); i++)
        {
          const auto& field = ds.GetField(i);
          if (field.IsPointField())
          {
            if (field.GetNumberOfValues() != numExpectedPoints)
            {
              std::cerr << "Wrong number of values in " << field.GetName() << std::endl;
              retVal = 1;
            }
          }
          else if (field.IsCellField())
          {
            if (field.GetNumberOfValues() != numExpectedCells)
            {
              std::cerr << "Wrong number of values in " << field.GetName() << std::endl;
              retVal = 1;
            }
          }

          if (field.GetName() == "phi")
          {
            const auto& phiHandle =
              field.GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
            auto rangeArray = viskores::cont::ArrayRangeCompute(phiHandle);
            auto rangePortal = rangeArray.ReadPortal();

            if (!(rangePortal.Get(0).Min > -2.0e-11 || rangePortal.Get(0).Max < 1.59e-11))
            {
              std::cerr << "Wrong range for phi variable." << std::endl;
              retVal = 1;
            }
          }
          else if (field.GetName() == "b")
          {
            const auto& bHandle =
              field.GetData().AsArrayHandle<viskores::cont::ArrayHandle<float>>();
            auto rangeArray = viskores::cont::ArrayRangeCompute(bHandle);
            auto rangePortal = rangeArray.ReadPortal();

            if (!(rangePortal.Get(0).Min > 0.762 || rangePortal.Get(0).Max < 1.485))
            {
              std::cerr << "Wrong range for b variable." << std::endl;
              retVal = 1;
            }
          }
        }

        if (writeVTK)
        {
          std::string fname = "gtc-output.vtk";
          if (addPlanes > 0)
            fname = "gtc-output-" + std::to_string(addPlanes) + ".step" +
              std::to_string(stepCount) + ".vtk";

          std::cout << "writing output in vtk format to " << fname << std::endl;
          viskores::io::VTKDataSetWriter writer(fname);
          writer.WriteDataSet(ds);
        }
        stepCount++;
      }

      if (stepCount != 2)
      {
        std::cerr << "Should be 2 steps in GTC file." << std::endl;
        retVal = 1;
        break;
      }
    }
  }

  // The fusion options belong to the Viskores importer: one IR, read
  // without them, gives every combination.
  {
    fides::io::DataSetReader reader(argv[1]);
    reader.ReadMetaData();
    reader.PrepareNextStep();
    auto ir = reader.ReadDataSet(fides::metadata::MetaData());
    for (const bool isPeriodic : { true, false })
    {
      for (size_t addPlanes = 0; addPlanes < 2; ++addPlanes)
      {
        fides::metadata::MetaData options;
        options.Set(fides::keys::fusion::FUSION_PERIODIC_CELLSET(),
                    fides::metadata::Bool(isPeriodic));
        options.Set(fides::keys::fusion::PLANE_INSERTION(), fides::metadata::Size(addPlanes));
        viskores::cont::DataSet ds = fides::ToViskores(*ir, options).GetPartition(0);
        const viskores::Id planes =
          8 * static_cast<viskores::Id>(1 + addPlanes) - (isPeriodic ? 0 : 1);
        if (ds.GetNumberOfCells() != 3868 * planes ||
            ds.GetNumberOfPoints() != 17160 * static_cast<viskores::Id>(1 + addPlanes))
        {
          std::cerr << "One GTC IR imported with periodic=" << isPeriodic
                    << " plane_insertion=" << addPlanes << ": " << ds.GetNumberOfCells()
                    << " cells, " << ds.GetNumberOfPoints() << " points" << std::endl;
          retVal = 1;
        }
      }
    }
  }

  if (CheckThreeBlocks(argv[1]) != 0)
  {
    retVal = 1;
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
