//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Schema-level tests for the multi-dataset (PDC) reader: datasets[] parse,
// GetDataSetNames, step_information-in-body rejection, and assembly
// validation. Parsing happens in the DataSetReader constructor, so an
// invalid schema is expected to throw there. No data I/O.

#include <fides/DataSetReader.h>

#if FIDES_USE_MPI
#include <mpi.h>
#endif

#include <iostream>
#include <string>
#include <vector>

namespace
{
int retVal = 0;

// msg is a streaming-insertion expression, so it can't be parenthesized;
// suppress the clang-tidy bugprone-macro-parentheses warning it triggers.
// NOLINTBEGIN(bugprone-macro-parentheses)
#define CHECK(cond, msg)                                            \
  do                                                                \
  {                                                                 \
    if (!(cond))                                                    \
    {                                                               \
      std::cerr << "FAIL " << __LINE__ << ": " << msg << std::endl; \
      retVal = 1;                                                   \
    }                                                               \
  } while (0)
// NOLINTEND(bugprone-macro-parentheses)

using Input = fides::io::DataSetReader::DataModelInput;

// Two cell_grid datasets sharing one source. cell_grid bodies keep the
// parse trivial (CellGridModel needs only a cell_attributes array).
const char* kTwoDatasets = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } },
      { "name": "vapor", "cell_grid": { "cell_attributes": [ { "name": "scalar0", "data_source": "source" } ] } }
    ]
  }
})";

const char* kLegacySingle = R"({
  "cell_grid": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "cell_attributes": [ { "name": "shape", "data_source": "source" } ]
  }
})";

// Two top-level root keys. Fides schemas wrap the body in a single
// arbitrary root key; a second sibling at the top level makes "which
// subtree is the schema?" ambiguous and is rejected.
const char* kMultipleRoots = R"({
  "label":   { "data_sources": [ { "name": "source", "filename_mode": "input" } ],
               "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } },
  "sibling": { "data_sources": [ { "name": "source", "filename_mode": "input" } ],
               "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
})";

// datasets[].name with an illegal character ('/'); would otherwise be
// silently mangled into the materialized vtkDataAssembly.
const char* kInvalidDatasetName = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "bad/name", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
    ]
  }
})";

// datasets[].name in VTK's reserved "da*" namespace.
const char* kReservedDatasetName = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "database", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
    ]
  }
})";

// Assembly node name equal to the Fides-reserved auto-names subtree.
// A user-declared subtree with this name would collide with the
// reader-synthesized one (and the writer would silently skip it on
// re-serialize).
const char* kReservedAutoNamesAssemblyChild = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
    ],
    "assembly": { "name": "root", "children": [
      { "name": "__fides_auto_names", "datasets": ["fluid"] }
    ] }
  }
})";

// Assembly node name with an illegal character ('/').
const char* kInvalidAssemblyName = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
    ],
    "assembly": { "name": "root", "children": [
      { "name": "by/role", "datasets": ["fluid"] }
    ] }
  }
})";

// Two datasets[] entries with the same name. The item name doubles as
// the ADIOS variable group prefix, so duplicates would silently
// overwrite each other.
const char* kDuplicateName = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } },
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "scalar0", "data_source": "source" } ] } }
    ]
  }
})";

const char* kStepInBody = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": {
          "cell_attributes": [ { "name": "shape", "data_source": "source" } ],
          "step_information": { "data_source": "source", "variable": "time" } } }
    ]
  }
})";

const char* kAssemblyGood = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } },
      { "name": "vapor", "cell_grid": { "cell_attributes": [ { "name": "s", "data_source": "source" } ] } }
    ],
    "assembly": { "name": "root", "children": [
      { "name": "by_role", "children": [
        { "name": "carrier", "datasets": ["fluid"] },
        { "name": "tracer",  "datasets": ["vapor"] } ] } ] }
  }
})";

const char* kAssemblyBadName = R"({
  "label": {
    "data_sources": [ { "name": "source", "filename_mode": "input" } ],
    "datasets": [
      { "name": "fluid", "cell_grid": { "cell_attributes": [ { "name": "shape", "data_source": "source" } ] } }
    ],
    "assembly": { "name": "root", "datasets": ["nope"] }
  }
})";

bool ConstructThrows(const char* json)
{
  try
  {
    fides::io::DataSetReader reader(json, Input::JSONString);
    return false;
  }
  catch (const std::exception&)
  {
    return true;
  }
}
}

int main(int argc, char** argv)
{
#if FIDES_USE_MPI
  MPI_Init(&argc, &argv);
#else
  (void)argc;
  (void)argv;
#endif

  // datasets[] parse: GetDataSetNames returns the declared names in order.
  {
    fides::io::DataSetReader reader(kTwoDatasets, Input::JSONString);
    auto names = reader.GetDataSetNames();
    CHECK(names.size() == 2, "expected 2 dataset names, got " << names.size());
    if (names.size() == 2)
    {
      CHECK(names[0] == "fluid", "expected names[0]==fluid, got " << names[0]);
      CHECK(names[1] == "vapor", "expected names[1]==vapor, got " << names[1]);
    }
  }

  // Legacy single-dataset schema: GetDataSetNames is empty.
  {
    fides::io::DataSetReader reader(kLegacySingle, Input::JSONString);
    CHECK(reader.GetDataSetNames().empty(), "legacy schema should have no dataset names");
  }

  // A schema with two top-level root keys is ambiguous and must be rejected.
  CHECK(ConstructThrows(kMultipleRoots), "schema with multiple top-level root keys should throw");

  // Schema names must be valid vtkDataAssembly node names. Invalid
  // characters in a dataset name, a reserved "da*" name, and an
  // invalid character in an assembly node name must all throw at parse
  // time rather than be silently mangled downstream.
  CHECK(ConstructThrows(kInvalidDatasetName),
        "datasets[].name with an illegal character should throw");
  CHECK(ConstructThrows(kReservedDatasetName),
        "datasets[].name in VTK's reserved 'da*' namespace should throw");
  CHECK(ConstructThrows(kInvalidAssemblyName),
        "assembly node name with an illegal character should throw");
  CHECK(ConstructThrows(kReservedAutoNamesAssemblyChild),
        "assembly node named '__fides_auto_names' should throw");

  // Two datasets[] entries with the same name must be rejected at parse time.
  CHECK(ConstructThrows(kDuplicateName), "datasets[] with a duplicate item name should throw");

  // step_information inside a dataset body must be rejected at parse time.
  CHECK(ConstructThrows(kStepInBody), "step_information inside a dataset body should throw");

  // A valid assembly parses; a bad dataset reference throws.
  CHECK(!ConstructThrows(kAssemblyGood), "valid assembly should parse");
  CHECK(ConstructThrows(kAssemblyBadName), "assembly with unknown dataset name should throw");

#if FIDES_USE_MPI
  MPI_Finalize();
#endif
  return retVal;
}
