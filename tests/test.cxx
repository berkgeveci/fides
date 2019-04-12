#include "ADIOSDataSetReader.h"

#include <string>
#include <unordered_map>
#include <mpi.h>

int main(int argc, char** argv)
{
  MPI_Init(&argc, &argv);
  vtkm::io::reader::ADIOSDataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["the-source"] = "tris.bp";
  reader.ReadDataSet(paths);
  MPI_Finalize();
  return 0;
}