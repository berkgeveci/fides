//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_vtk_VTKDataSetWriter_H_
#define fides_vtk_VTKDataSetWriter_H_

#include <fides/FidesWriter.h>

#include <vtkPartitionedDataSet.h>
#include <vtkSmartPointer.h>

#include <memory>
#include <set>
#include <string>
#include <vector>

#include <fides/fides_export.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

namespace fides
{
namespace io
{

/// \brief VTK wrapper for the Fides writer.
///
/// VTKDataSetWriter extracts data from VTK datasets into PartitionInfo
/// and delegates writing to FidesWriter.
class FIDES_EXPORT VTKDataSetWriter
{
public:
  VTKDataSetWriter(const std::string& outputFile, const std::string& outputMode = "BPFile");
#if FIDES_USE_MPI
  VTKDataSetWriter(const std::string& outputFile,
                   MPI_Comm comm,
                   const std::string& outputMode = "BPFile");
#endif
  ~VTKDataSetWriter();

  /// Single-shot write.
  void Write(vtkPartitionedDataSet* dataSets);

  /// Append mode API.
  void BeginStep();
  void WriteStep(vtkPartitionedDataSet* dataSets);
  void EndStep();
  void Close();

  /// Set which fields to write.
  void SetWriteFields(const std::vector<std::string>& fields);

  /// Generate a Fides JSON schema string from a VTK dataset,
  /// without writing any file. Useful for inspecting the data layout.
  static std::string GenerateSchema(vtkPartitionedDataSet* dataSets);

private:
  /// Extract PartitionInfo from VTK data.
  std::vector<PartitionInfo> ExtractFromVTK(vtkPartitionedDataSet* dataSets);

  std::unique_ptr<FidesWriter> Writer;
  std::set<std::string> FieldsToWrite;
  bool FilterFields = false;
};

} // namespace io
} // namespace fides

#endif // fides_vtk_VTKDataSetWriter_H_
