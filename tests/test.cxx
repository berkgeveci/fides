#include "ADIOSDataSetReader.h"

#include <string>
#include <unordered_map>

int main(int argc, char** argv)
{
  vtkm::io::reader::ADIOSDataSetReader reader(argv[1]);
  std::unordered_map<std::string, std::string> paths;
  paths["the-source"] = "/home/test/foo.bp";
  reader.ReadDataSet(paths);
  return 0;
}