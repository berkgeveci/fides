//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSetWriter.h>
#include <fides/FieldData.h>
#include <fides/predefined/DataModelFactory.h>
#include <fides/predefined/DataModelHelperFunctions.h>
#include <fides/predefined/InternalMetadataSource.h>

#include <ios>
#include <stdexcept>
#include <vector>
#include <string>

#include <fides_rapidjson.h>
#include FIDES_RAPIDJSON(rapidjson/error/en.h)
#include FIDES_RAPIDJSON(rapidjson/filereadstream.h)
#include FIDES_RAPIDJSON(rapidjson/schema.h)
#include FIDES_RAPIDJSON(rapidjson/stringbuffer.h)
#include FIDES_RAPIDJSON(rapidjson/prettywriter.h)

#include <vtkm/cont/CoordinateSystem.h>
#include <vtkm/cont/DataSet.h>
#include <vtkm/cont/DynamicCellSet.h>

#include <fides/DataSource.h>
#include <fides/CellSet.h>
#include <fides/CoordinateSystem.h>
#include <fides/Field.h>

#ifdef FIDES_USE_MPI
#include <mpi.h>
#endif

namespace fides
{
namespace io
{

class DataSetWriter::GenericWriter
{
public:
  GenericWriter(const vtkm::cont::PartitionedDataSet& dataSets, const std::string& fname, const std::string& outputMode)
      : DataSets(dataSets)
      , OutputFileName(fname)
#ifdef FIDES_USE_MPI
      , Adios(MPI_COMM_WORLD, adios2::DebugON)
#else
      , Adios(true)
#endif
  {
#ifdef FIDES_USE_MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &this->Rank);
    MPI_Comm_size(MPI_COMM_WORLD, &this->NumRanks);
#endif

    this->ComputeGlobalBlockInfo();

    this->IO = this->Adios.DeclareIO(outputMode);
    this->Engine = this->IO.Open(this->OutputFileName, adios2::Mode::Write);
  }

  void Write()
  {
    this->DefineDataModelVariables();
    this->DefineFieldVariables();

    this->Engine.BeginStep();

    this->WriteSchema();
    this->WriteCoordinates();
    this->WriteCells();
    this->WriteFields();
    this->Engine.PerformPuts();

    this->Engine.EndStep();
  }

  virtual void WriteCoordinates() = 0;
  virtual void WriteCells() = 0;
  virtual void DefineDataModelVariables() = 0;

  virtual void WriteFields()
  {
    for (auto& var : this->PointCenteredFieldVars)
    {
      std::size_t ptsOffset = this->DataSetPointsOffset;
      for (vtkm::Id i = 0; i < this->DataSets.GetNumberOfPartitions(); i++)
      {
        const auto &ds = this->DataSets.GetPartition(i);
        std::size_t numPoints = static_cast<std::size_t>(ds.GetNumberOfPoints());

        auto field = ds.GetField(var.Name());
        std::size_t numComponents = static_cast<std::size_t>(field.GetData().GetNumberOfComponents());

        if (numComponents == 1)
        {
          adios2::Box<adios2::Dims> sel({ptsOffset}, {numPoints});
          var.SetSelection(sel);

          auto arr = field.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
          const vtkm::FloatDefault *buff = arr.GetReadPointer();
          this->Engine.Put<vtkm::FloatDefault>(var, buff);
        }
        else if (numComponents == 3)
        {
          adios2::Box<adios2::Dims> sel({ptsOffset, 0}, {numPoints, 3});
          var.SetSelection(sel);

          auto arr = field.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();
          const vtkm::Vec3f *buffVec = arr.GetReadPointer();
          const vtkm::FloatDefault *buff = &buffVec[0][0];
          this->Engine.Put<vtkm::FloatDefault>(var, buff);
        }

        ptsOffset += numPoints;
      }
    }

    for (auto& var : this->CellCenteredFieldVars)
    {
      std::size_t cellsOffset = this->DataSetCellsOffset;

      for (vtkm::Id i = 0; i < this->DataSets.GetNumberOfPartitions(); i++)
      {
        const auto &ds = this->DataSets.GetPartition(i);
        std::size_t numCells = static_cast<std::size_t>(ds.GetCellSet().GetNumberOfCells());

        auto field = ds.GetField(var.Name());
        std::size_t numComponents = static_cast<std::size_t>(field.GetData().GetNumberOfComponents());

        if (numComponents == 1)
        {
          auto arr = field.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::FloatDefault>>();
          const vtkm::FloatDefault *buff = arr.GetReadPointer();

          adios2::Box<adios2::Dims> sel({cellsOffset}, {numCells});
          var.SetSelection(sel);
          this->Engine.Put<vtkm::FloatDefault>(var, buff);
        }
        else if (numComponents == 3)
        {
          adios2::Box<adios2::Dims> sel({cellsOffset, 0}, {numCells, 3});
          var.SetSelection(sel);

          auto arr = field.GetData().Cast<vtkm::cont::ArrayHandleBasic<vtkm::Vec3f>>();
          const vtkm::Vec3f *buffVec = arr.GetReadPointer();
          const vtkm::FloatDefault *buff = &buffVec[0][0];
          this->Engine.Put<vtkm::FloatDefault>(var, buff);
        }

        cellsOffset += numCells;
      }
    }
  }

  void WriteSchema()
  {
    int rankWithDS = 0;
    for (int i = 0; i < this->NumRanks; i++)
    {
      if (this->DataSetsPerRank[static_cast<size_t>(i)] > 0)
      {
        rankWithDS = i;
        break;
      }
    }

    if (this->Rank == rankWithDS)
    {
      auto ds = this->DataSets.GetPartition(0);
      auto dm = fides::predefined::DataModelFactory::GetInstance().CreateDataModel(ds);

      auto& doc = dm->GetDOM(false);
      rapidjson::StringBuffer buf;
      rapidjson::PrettyWriter<rapidjson::StringBuffer> writer(buf);
      doc.Accept(writer);
      std::string schema = buf.GetString();
      this->IO.DefineAttribute<std::string>("fides/schema", schema);
    }
  }


  void DefineFieldVariables()
  {
    const auto &ds0 = this->DataSets.GetPartition(0);

    std::size_t numPoints = 0, numCells = 0;
    vtkm::IdComponent numFields = ds0.GetNumberOfFields();

    //Determine total number of points/cells.
    for (vtkm::Id i = 0; i < this->DataSets.GetNumberOfPartitions(); i++)
    {
      const auto &ds = this->DataSets.GetPartition(i);
      if (ds.GetNumberOfFields() != numFields)
      {
        throw std::runtime_error("DataSets with different number of fields not supported.");
      }

      numPoints += static_cast<std::size_t>(ds.GetNumberOfPoints());
      numCells += static_cast<std::size_t>(ds.GetCellSet().GetNumberOfCells());
    }

    for (vtkm::Id i = 0; i < numFields; i++)
    {
      const auto& field = ds0.GetField(i);
      const auto& name = field.GetName();
      std::size_t numComponents = static_cast<std::size_t>(field.GetData().GetNumberOfComponents());
      std::vector<std::size_t> shape, offset, size;

      if (field.GetAssociation() == vtkm::cont::Field::Association::POINTS)
      {
        if (numComponents == 1)
        {
          shape = {this->TotalNumberOfPoints};
          offset = {this->DataSetPointsOffset};
          size = {numPoints};
        }
        else
        {
          shape = {this->TotalNumberOfPoints, numComponents};
          offset = {this->DataSetPointsOffset, 0};
          size = {numPoints, numComponents};
        }

        auto var = this->IO.DefineVariable<vtkm::FloatDefault>(name, shape, offset, size);
        this->PointCenteredFieldVars.push_back(var);
      }
      else if (field.GetAssociation() == vtkm::cont::Field::Association::CELL_SET)
      {
        if (numComponents == 1)
        {
          shape = {this->TotalNumberOfCells};
          offset = {this->DataSetCellsOffset};
          size = {numCells};
        }
        else
        {
          shape = {this->TotalNumberOfCells, numComponents};
          offset = {this->DataSetCellsOffset, 0};
          size = {numCells, numComponents};
        }
        auto var = this->IO.DefineVariable<vtkm::FloatDefault>(name, shape, offset, size);
        this->CellCenteredFieldVars.push_back(var);
      }
    }
  }

protected:
  void ComputeGlobalBlockInfo()
  {
    std::vector<int> dataSetsPerRank;
    vtkm::Id numDS = this->DataSets.GetNumberOfPartitions();
    if (numDS == 0)
    {
      throw std::runtime_error("Zero datasets on a rank is not supported.");
    }

    this->DataSetsPerRank.resize(static_cast<size_t>(this->NumRanks), 0);
    this->DataSetsPerRank[static_cast<size_t>(this->Rank)] = static_cast<int>(numDS);

#ifdef FIDES_USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, this->DataSetsPerRank.data(), this->NumRanks, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif

    int tot = std::accumulate(this->DataSetsPerRank.begin(), this->DataSetsPerRank.end(), 0);
    this->TotalNumberOfDataSets = static_cast<std::size_t>(tot);

    this->DataSetOffset = 0;
    for (size_t i = 0; i < static_cast<size_t>(this->Rank); i++)
    {
      this->DataSetOffset += static_cast<size_t>(this->DataSetsPerRank[i]);
    }

    //Need to determine the point and cell offsets for each block.
    std::vector<int> numPoints(static_cast<size_t>(this->NumRanks), 0);
    std::vector<int> numCells(static_cast<size_t>(this->NumRanks), 0);

    for (vtkm::Id i = 0; i < numDS; i++)
    {
      const auto& ds = this->DataSets.GetPartition(i);
      numPoints[static_cast<size_t>(this->Rank)] += ds.GetNumberOfPoints();
      numCells[static_cast<size_t>(this->Rank)] += ds.GetCellSet().GetNumberOfCells();
    }

#ifdef FIDES_USE_MPI
    MPI_Allreduce(MPI_IN_PLACE, numPoints.data(), this->NumRanks, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, numCells.data(), this->NumRanks, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
#endif

    tot = std::accumulate(numPoints.begin(), numPoints.end(), 0);
    this->TotalNumberOfPoints = static_cast<std::size_t>(tot);
    tot = std::accumulate(numCells.begin(), numCells.end(), 0);
    this->TotalNumberOfCells = static_cast<std::size_t>(tot);

    this->DataSetPointsOffset = 0;
    this->DataSetCellsOffset = 0;
    for (size_t i = 0; i < static_cast<size_t>(this->Rank); i++)
    {
      this->DataSetPointsOffset += static_cast<size_t>(numPoints[i]);
      this->DataSetCellsOffset += static_cast<size_t>(numCells[i]);
    }
  }

  vtkm::cont::PartitionedDataSet DataSets;
  std::string OutputFileName;
  adios2::ADIOS Adios;
  adios2::IO IO;
  adios2::Engine Engine;

  std::vector<adios2::Variable<vtkm::FloatDefault>> PointCenteredFieldVars;
  std::vector<adios2::Variable<vtkm::FloatDefault>> CellCenteredFieldVars;

  int Rank = 0;
  int NumRanks = 1;
  std::vector<int> DataSetsPerRank;
  std::size_t TotalNumberOfDataSets = 0;
  std::size_t TotalNumberOfPoints = 0;
  std::size_t TotalNumberOfCells = 0;
  std::size_t DataSetOffset = 0;
  std::size_t DataSetPointsOffset = 0;
  std::size_t DataSetCellsOffset = 0;
};

class DataSetWriter::UniformDataSetWriter : public DataSetWriter::GenericWriter
{
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;
  using UniformCellType = vtkm::cont::CellSetStructured<3>;

public:
  UniformDataSetWriter(const vtkm::cont::PartitionedDataSet& dataSets,
                       const std::string& fname,
                       const std::string& outputMode)
    : GenericWriter(dataSets, fname, outputMode)
  {
  }

  void DefineDataModelVariables() override
  {
    std::size_t numDS = static_cast<std::size_t>(this->DataSets.GetNumberOfPartitions());
    std::vector<std::size_t> shape = {3 * this->TotalNumberOfDataSets};
    std::vector<std::size_t> offset = {3 * this->DataSetOffset};
    std::vector<std::size_t> size = {3 * numDS};

    this->DimsVar = this->IO.DefineVariable<std::size_t>("fides/dims", shape, offset, size);
    this->OriginsVar = this->IO.DefineVariable<double>("fides/origin", shape, offset, size);
    this->SpacingsVar = this->IO.DefineVariable<double>("fides/spacing", shape, offset, size);
  }

  void WriteCoordinates() override
  {
    this->DimsValues.resize(static_cast<size_t>(this->DataSets.GetNumberOfPartitions() * 3));
    this->OriginsValues.resize(static_cast<size_t>(this->DataSets.GetNumberOfPartitions() * 3));
    this->SpacingsValues.resize(static_cast<size_t>(this->DataSets.GetNumberOfPartitions() * 3));

    for (std::size_t i = 0; i < static_cast<size_t>(this->DataSets.GetNumberOfPartitions()); i++)
    {
      const auto &ds = this->DataSets.GetPartition(static_cast<vtkm::Id>(i));
      const auto& ucoords = ds.GetCoordinateSystem().GetData().Cast<UniformCoordType>();
      auto origin = ucoords.ReadPortal().GetOrigin();
      auto spacing = ucoords.ReadPortal().GetSpacing();
      const auto& cellSet = ds.GetCellSet().Cast<UniformCellType>();
      auto dim = cellSet.GetPointDimensions();

      for (int j = 0; j < 3; j++)
      {
        this->DimsValues[i*3 + static_cast<size_t>(j)] = static_cast<std::size_t>(dim[j]);
        this->OriginsValues[i*3 + static_cast<size_t>(j)] = origin[j];
        this->SpacingsValues[i*3 + static_cast<size_t>(j)] = spacing[j];
      }

      adios2::Box<adios2::Dims> sel({i*3 + (3 * this->DataSetOffset)}, {3});
      this->DimsVar.SetSelection(sel);
      this->OriginsVar.SetSelection(sel);
      this->SpacingsVar.SetSelection(sel);
      this->Engine.Put<std::size_t>(this->DimsVar, &this->DimsValues[i*3]);
      this->Engine.Put<double>(this->OriginsVar, &this->OriginsValues[i*3]);
      this->Engine.Put<double>(this->SpacingsVar, &this->SpacingsValues[i*3]);
    }
  }

  //Nothing to do for uniform coordinates
  void WriteCells() override {}

private:
  adios2::Variable<std::size_t> DimsVar;
  adios2::Variable<double> OriginsVar, SpacingsVar;
  std::vector<std::size_t> DimsValues;
  std::vector<double> OriginsValues, SpacingsValues;
};

DataSetWriter::DataSetWriter(const std::string& outputFile)
  : OutputFile(outputFile)
{
}

void
DataSetWriter::Write(const vtkm::cont::PartitionedDataSet& dataSets, const std::string& outputMode)
{
  using UniformCoordType = vtkm::cont::ArrayHandleUniformPointCoordinates;

  const auto &ds = dataSets.GetPartition(0);

  if (ds.GetCoordinateSystem().GetData().IsType<UniformCoordType>())
  {
    UniformDataSetWriter writeImpl(dataSets, this->OutputFile, outputMode);
    writeImpl.Write();
  }
}

} // end namespace io
} // end namespace fides
