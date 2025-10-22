//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_DataSource_H_
#define fides_datamodel_DataSource_H_

#include <fides/FidesTypes.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <fides/MetaData.h>

#include <map>
#include <set>
#include <vector>

namespace fides
{
namespace io
{

enum class FileNameMode
{
  Input,
  Relative
};

enum class EngineType
{
  BPFile,
  SST,
  Inline
};

enum class IsVector
{
  Yes,
  No,
  Auto
};

/// \brief Abstract data producer for Fides data models.
///
/// \c fides::io::DataSource is responsible of performing the
/// actual IO operations to load arrays into memory. It produces
/// RawArray objects. Only ADIOS2 is currently supported.
class DataSource
{
public:
  virtual ~DataSource() = 0;

  /// @brief Return a description
  /// @return Return a string containing a short description of this DataSource
  virtual std::string GetDescription() = 0;

  /// Set parameters needed by ADIOS. The \c params argument is a map of
  /// ADIOS engine parameters to be used. Currently, only the inline
  /// engine requires this to be called, which must happen before attempting
  /// to read.
  virtual void SetDataSourceParameters(const DataSourceParams& params) = 0;

  /// Prepare data source for reading. This needs to be called before
  /// any meta-data or heavy-data operations can be performed.
  /// A map of paths to find data sources and the name of the data source
  /// is provided to find the pathname of the source file.
  /// In most cases, useMPI should be true (the default value), but in some
  /// cases it is useful to open a source without using MPI
  /// (See DataSetReader::CheckForDataModelAttribute for details).
  /// useMPI is ignored if Fides is built without MPI support.
  virtual void OpenSource(const std::unordered_map<std::string, std::string>& paths,
                          const std::string& dataSourceName,
                          bool useMPI = true) = 0;

  /// Prepare data source for reading. This needs to be called before
  /// any meta-data or heavy-data operations can be performed.
  /// In most cases, useMPI should be true (the default value), but in some
  /// cases it is useful to open a source without using MPI
  /// (See DataSetReader::CheckForDataModelAttribute for details).
  /// useMPI is ignored if Fides is built without MPI support.
  virtual void OpenSource(const std::string& fname, bool useMPI = true) = 0;

  /// Returns the number of blocks (partitions) available from the
  /// data source for the given variable name.
  virtual size_t GetNumberOfBlocks(const std::string& varName) = 0;

  /// Returns the number of blocks (partitions) available from the
  /// data source for the given variable name inside the given path.
  virtual size_t GetNumberOfBlocks(const std::string& varName, const std::string& group) = 0;

  /// Returns all paths that contain a variable or attribute with the given name.
  virtual std::set<std::string> GetGroupNames(const std::string& name) const = 0;

  /// Prepares for reading the requested variable.
  /// Applies the provided set of selections to potentially restricted
  /// what is loaded. Actual reading happens when \c DoAllReads() or
  /// \c EndStep() is called.
  virtual std::vector<fides::RawArray> ReadVariable(const std::string& varName,
                                                    const fides::metadata::MetaData& selections,
                                                    IsVector isit = IsVector::Auto) = 0;

  /// Similar to\c ReadVariable() but for variables where multiple blocks
  /// should be written to a single array (useful for XGC, GTC).
  /// As with \c ReadVariable(), actual reading happens when \c DoAllReads() or
  /// \c EndStep() is called.
  /// Inline engine is not supported with this type of read
  virtual std::vector<fides::RawArray> ReadMultiBlockVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) = 0;

  /// Reads a scalar variable and can be used when when an
  /// actual value is needed immediately.
  virtual std::vector<fides::RawArray> GetScalarVariable(
    const std::string& varName,
    const fides::metadata::MetaData& selections) = 0;

  virtual std::vector<fides::RawArray> GetTimeArray(
    const std::string& varName,
    const fides::metadata::MetaData& selections) = 0;

  /// Returns the dimensions and start of an n-dimensional variable.
  /// The first n values are the dimensions and the last n the start.
  /// Unlike ReadVariable(), the values are accessible immediately.
  virtual std::vector<fides::RawArray> GetVariableDimensions(
    const std::string& varName,
    const fides::metadata::MetaData& selections) = 0;

  /// Returns the total number of steps available to the data source.
  virtual size_t GetNumberOfSteps() = 0;

  /// Get the shape (dimensions) of a variable
  virtual std::vector<size_t> GetVariableShape(std::string& varName) = 0;

  /// Get the shape (dimensions) of a variable inside the given group.
  virtual std::vector<size_t> GetVariableShape(std::string& varName, const std::string& group) = 0;

  /// Perform all scheduled reads for this data source. This can be one
  /// or more variables.
  virtual void DoAllReads() = 0;

  /// Start the next time step.
  virtual StepStatus BeginStep() = 0;

  /// get CurrentStep number
  virtual size_t CurrentStep() = 0;

  /// Finish the time step. This performs all scheduled reads for this
  /// data source.
  virtual void EndStep() = 0;

  /// Update the available variables for current time step
  virtual void Refresh() = 0;

  /// Returns the attribute type in a string. If attribute isn't found,
  /// returns an empty string.
  virtual std::string GetAttributeType(const std::string& attrName) = 0;

  /// Returns the type of attribute inside the given group as a string.
  /// If attribute isn't found, returns an empty string.
  virtual std::string GetAttributeType(const std::string& attrName, const std::string& group) = 0;

  /// Reads an attribute from ADIOS and returns in an std::vector.
  /// If an attribute is not found, returns an empty std::vector<AttributeType>.
  virtual std::vector<std::string> ReadAttribute(const std::string& attrName) = 0;

  /// Closes the engine.
  virtual void Close() = 0;
};

}
}

#endif
