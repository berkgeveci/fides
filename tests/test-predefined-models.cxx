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
#include <fides/internal/predefined/DataModelFactory.h>
#include <fides/internal/predefined/InternalMetadataSource.h>
#include <fides/internal/predefined/SupportedDataModels.h>
#include <fides/viskores/Adapter.h>

#include <fides/OutputBuilder.h>

#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/CellSetExtrude.h>
#include <viskores/cont/PartitionedDataSet.h>

#include <conduit.hpp>

#include <cmath>
#include <set>

#include <fides_rapidjson.h>
// clang-format off
#include FIDES_RAPIDJSON(rapidjson/error/en.h)
#include FIDES_RAPIDJSON(rapidjson/filereadstream.h)
#include FIDES_RAPIDJSON(rapidjson/prettywriter.h)
#include FIDES_RAPIDJSON(rapidjson/schema.h)
#include FIDES_RAPIDJSON(rapidjson/stringbuffer.h)
// clang-format on

#include "SchemaValidator.h"

#if FIDES_USE_MPI
#include <mpi.h>
#endif

// matches order of DataModelTypes
std::vector<std::string> bpFiles = { "cartesian-attr.bp",
                                     "rectilinear-attr.bp",
                                     "tris-explicit-attr.bp",
                                     "tris-blocks-time-attr.bp",
                                     "xgc-attr.bp" };

void testReader(const std::string& dir, const std::string& dataModelStr)
{
  auto dataModel = fides::predefined::ConvertDataModelToEnum(dataModelStr);
  std::string filename = dir + "/" + bpFiles[static_cast<size_t>(dataModel)];
  auto rc = fides::io::DataSetReader::CheckForDataModelAttribute(filename);
  if (dataModel != fides::predefined::DataModelTypes::UNSUPPORTED && !rc)
  {
    throw std::runtime_error("Data model " + dataModelStr +
                             " does not appear to be a supported "
                             "predefined data model");
  }

  std::unordered_map<std::string, std::string> paths;
  if (dataModel == fides::predefined::DataModelTypes::XGC)
  {
    paths["3d"] = dir + "/";
    paths["mesh"] = dir + "/";
    paths["diag"] = dir + "/";
  }
  else
  {
    paths["source"] = filename;
  }
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  auto metadata = reader.ReadMetaData(paths);

  reader.PrepareNextStep(paths);
  fides::metadata::MetaData selections;
  auto output = reader.ReadDataSet(paths, selections);

  // The predefined XGC model has no psi_values or psi_x, which the Psi
  // field needs: ADD_PSI_FIELD is refused, naming them.
  if (dataModel == fides::predefined::DataModelTypes::XGC)
  {
    fides::metadata::MetaData psi;
    psi.Set(fides::keys::fusion::ADD_PSI_FIELD(), fides::metadata::Bool(true));
    std::string error;
    try
    {
      fides::ToViskores(*output, psi);
    }
    catch (const std::exception& e)
    {
      error = e.what();
    }
    if (error.find("ADD_PSI_FIELD needs the array psi_values") == std::string::npos ||
        error.find("and the value psi_x") == std::string::npos)
    {
      throw std::runtime_error("xgc: ADD_PSI_FIELD should be refused for want of psi_values and "
                               "psi_x: " +
                               error);
    }
  }

  // A mesh written only in the first step must still be read in a later
  // one: the predefined model marks it static.
  const auto& nSteps = metadata.Get<fides::metadata::Size>(fides::keys::NUMBER_OF_STEPS());
  if (dataModel != fides::predefined::DataModelTypes::XGC && nSteps.NumberOfItems > 1)
  {
    fides::io::DataSetReader randomAccess(filename,
                                          fides::io::DataSetReader::DataModelInput::BPFile);
    randomAccess.ReadMetaData(paths);
    fides::metadata::MetaData last;
    last.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(nSteps.NumberOfItems - 1));
    auto ir = randomAccess.ReadDataSet(paths, last);
    auto pds = fides::ToViskores(*ir, last);
    if (pds.GetNumberOfPartitions() == 0)
    {
      throw std::runtime_error(dataModelStr + ": no partitions in the last step");
    }
    for (viskores::Id i = 0; i < pds.GetNumberOfPartitions(); ++i)
    {
      const auto& ds = pds.GetPartition(i);
      if (ds.GetNumberOfPoints() == 0 || ds.GetNumberOfCells() == 0)
      {
        throw std::runtime_error(dataModelStr + ": partition " + std::to_string(i) +
                                 " of the last step has no points or cells");
      }
    }
  }
}

namespace
{

void Require(bool condition, const std::string& message)
{
  if (!condition)
  {
    throw std::runtime_error("xgc: " + message);
  }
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

std::vector<viskores::Vec3f_64> PointsOf(const viskores::cont::DataSet& ds)
{
  viskores::cont::ArrayHandle<viskores::Vec3f_64> copy;
  viskores::cont::ArrayCopy(ds.GetCoordinateSystem().GetData(), copy);
  auto portal = copy.ReadPortal();
  std::vector<viskores::Vec3f_64> points(static_cast<size_t>(portal.GetNumberOfValues()));
  for (viskores::Id i = 0; i < portal.GetNumberOfValues(); ++i)
  {
    points[static_cast<size_t>(i)] = portal.Get(i);
  }
  return points;
}

const conduit::Node* FieldNamed(const conduit::Node& partition, const std::string& name)
{
  const conduit::Node& fields = partition["fields"];
  for (conduit::index_t k = 0; k < fields.number_of_children(); ++k)
  {
    if (fields[k]["name"].as_string() == name)
    {
      return &fields[k];
    }
  }
  return nullptr;
}

/// The predefined XGC model of xgc-attr.bp end to end: the IR it reads
/// (units, custom types, dpot's units and field-following tables), and a
/// ToViskores output with the same points, cells and dpot as the
/// hand-written tests/test-xgc.json over the same files.
void TestPredefinedXGC(const std::string& dir)
{
  const std::string filename = dir + "/xgc-attr.bp";
  const std::unordered_map<std::string, std::string> paths{ { "3d", dir + "/" },
                                                            { "mesh", dir + "/" },
                                                            { "diag", dir + "/" } };
  fides::io::DataSetReader reader(filename, fides::io::DataSetReader::DataModelInput::BPFile);
  reader.ReadMetaData(paths);
  fides::metadata::MetaData selections;
  selections.Set(fides::keys::STEP_SELECTION(), fides::metadata::Index(2));
  auto ir = reader.ReadDataSet(paths, selections);

  const conduit::Node& item = ir->GetOutputNode()["items"][0];
  std::set<std::string> types;
  for (conduit::index_t t = 0; t < item["custom_types"].number_of_children(); ++t)
  {
    types.insert(item["custom_types"][t].as_string());
  }
  Require(types == std::set<std::string>{ "fides/xgc", "fides/xgc_field_following" },
          "custom_types lists fides/xgc and fides/xgc_field_following");
  const conduit::Node& parts = item["partitions"];
  Require(parts.number_of_children() == 1, "4 planes in groups of 8: one partition");
  const conduit::Node& part = parts[0];
  const conduit::Node& units = part["units"];
  Require(units["start"].to_int64() == 0 && units["count"].to_int64() == 4 &&
            units["total"].to_int64() == 4 && units["partitions"].to_int64() == 1 &&
            units["overlap"].to_int64() == 0 && units["wrap"].to_int64() == 1,
          "units of the single group: " + units.to_yaml());
  Require(part["coordinate_system/type"].as_string() == "fides/xgc" &&
            part["cell_set/type"].as_string() == "fides/xgc" &&
            part["cell_set/periodic"].to_int64() == 1,
          "fides/xgc coordinate system and cell set");
  const conduit::Node* dpot = FieldNamed(part, "dpot");
  Require(dpot != nullptr, "dpot is read");
  const conduit::index_t pointsPerPlane = 20694;
  Require((*dpot)["values_units/start"].to_int64() == 0 &&
            (*dpot)["values_units/count"].to_int64() == 5 &&
            (*dpot)["values"].dtype().number_of_elements() == 5 * pointsPerPlane &&
            !dpot->has_child("values_num_components"),
          "dpot: the 4 planes and plane 0 again (extra_units 1), as scalars");
  const conduit::Node& custom = (*dpot)["custom"];
  Require(custom["type"].as_string() == "fides/xgc_field_following",
          "dpot's custom block is fides/xgc_field_following");
  const auto tableSize = custom["forward_indices"].dtype().number_of_elements();
  Require(tableSize > 0 && tableSize % pointsPerPlane == 0 &&
            custom["forward_indices"].dtype().is_int32() &&
            custom["reverse_indices"].dtype().is_int32() &&
            custom["forward_weights"].dtype().is_float64() &&
            custom["reverse_weights"].dtype().is_float64() &&
            custom["reverse_indices"].dtype().number_of_elements() == tableSize &&
            custom["forward_weights"].dtype().number_of_elements() == tableSize &&
            custom["reverse_weights"].dtype().number_of_elements() == tableSize,
          "dpot's mapping tables: " + custom.schema().to_yaml());

  // The same mesh and dpot as the hand-written data model.
  fides::io::DataSetReader handWritten(dir + "/../test-xgc.json");
  handWritten.ReadMetaData();
  auto handIR = handWritten.ReadDataSet(selections);
  const auto predefined = fides::ToViskores(*ir);
  const auto reference = fides::ToViskores(*handIR);
  Require(predefined.GetNumberOfPartitions() == 1 && reference.GetNumberOfPartitions() == 1,
          "one partition from each data model");
  const auto& a = predefined.GetPartition(0);
  const auto& b = reference.GetPartition(0);
  Require(a.GetNumberOfPoints() == 4 * pointsPerPlane && PointsOf(a) == PointsOf(b),
          "the predefined model's points are those of test-xgc.json");
  using Extrude = viskores::cont::CellSetExtrude;
  Require(a.GetCellSet().IsType<Extrude>() && b.GetCellSet().IsType<Extrude>(),
          "both meshes are extruded");
  const auto ca = a.GetCellSet().AsCellSet<Extrude>();
  const auto cb = b.GetCellSet().AsCellSet<Extrude>();
  Require(ca.GetNumberOfCells() == cb.GetNumberOfCells() &&
            ca.GetIsPeriodic() == cb.GetIsPeriodic() &&
            ca.GetNumberOfPlanes() == cb.GetNumberOfPlanes() &&
            ValuesOf(ca.GetConnectivityArray()) == ValuesOf(cb.GetConnectivityArray()),
          "the predefined model's cells are those of test-xgc.json");
  Require(a.HasPointField("dpot") &&
            ValuesOf(a.GetField("dpot").GetData()) == ValuesOf(b.GetField("dpot").GetData()),
          "the predefined model's dpot is that of test-xgc.json");
}

} // anonymous namespace

void validateSchema(const std::string& dir,
                    const std::string& dataModelStr,
                    const std::string& schemaFile)
{
  auto dataModel = fides::predefined::ConvertDataModelToEnum(dataModelStr);
  std::string filename = dir + "/" + bpFiles[static_cast<size_t>(dataModel)];
  std::shared_ptr<fides::predefined::InternalMetadataSource> metadataSource(
    new fides::predefined::InternalMetadataSource(filename));
  auto dm = fides::predefined::DataModelFactory::GetInstance().CreateDataModel(metadataSource);
  auto& doc = dm->GetDOM(true);
  rapidjson::StringBuffer buffer;
  rapidjson::Writer<rapidjson::StringBuffer> writer(buffer);
  doc.Accept(writer);

  // run through validator
  SchemaValidator validator(schemaFile);
  if (!validator.SetDocument(buffer.GetString()))
  {
    throw std::runtime_error("Converting JSON string to document failed");
  }

  if (!validator.Validate())
  {
    throw std::runtime_error("Validation failed");
  }
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#endif

  if (argc != 4)
  {
    std::cerr << "Usage: " << argv[0]
              << "predefined-model-name /path/to/dataroot fides-schema.json\n";
    return 1;
  }

  std::string dataModelStr = argv[1];
  auto dataModel = fides::predefined::ConvertDataModelToEnum(dataModelStr);
  switch (dataModel)
  {
    case fides::predefined::DataModelTypes::UNIFORM:
      testReader(argv[2], dataModelStr);
      validateSchema(argv[2], dataModelStr, argv[3]);
      break;
    case fides::predefined::DataModelTypes::RECTILINEAR:
      testReader(argv[2], dataModelStr);
      validateSchema(argv[2], dataModelStr, argv[3]);
      break;
    case fides::predefined::DataModelTypes::UNSTRUCTURED:
      testReader(argv[2], dataModelStr);
      validateSchema(argv[2], dataModelStr, argv[3]);
      break;
    case fides::predefined::DataModelTypes::UNSTRUCTURED_SINGLE:
      testReader(argv[2], dataModelStr);
      validateSchema(argv[2], dataModelStr, argv[3]);
      break;
    case fides::predefined::DataModelTypes::XGC:
      testReader(argv[2], dataModelStr);
      validateSchema(argv[2], dataModelStr, argv[3]);
      TestPredefinedXGC(argv[2]);
      break;
    default:
      throw std::runtime_error("Not a supported data model");
  }

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return 0;
}
