Fides 1.3.0 Release Notes
=========================

# Table of Contents
1. [Core](#Core)
    - Support reading vectors of any size
    - Add ability to load data sources without providing a path
    - Support changing MPI_Comm for DataSetWriter
    - Access variables and attributes inside ADIOS groups
    - Support more types in DataSetWriter
    - Improve support for SST
    - DataSetWriter: Support ADIOS2 config file
2. [Build](#Build)
    - Transition from VTK-m to Viskores
    - Correctly add target properties for files in subdirectories
3. [Other](#Other)
    - Small changes/bug fixes


# Core

## Support reading vectors of any size

Fides allows you to treat one of the dimensions of an array as a vector.
Previously, Fides supported only vectors of size 1, 2, and 3. Fides can
now read vectors of any size.

## Add ability to load data sources without providing a path

Previously, to load a JSON file with the data in a separate bp
file, you had to specify the directory or path of the data file
in the "paths" map provided to the `DataSetReader` read methods.
This is a problem because it makes the file format not
self-descriptive. When loading data in an application like
ParaView, you have to type in the directory to the bp file
attached to a magic string defined somewhere in the JSON file.

This change allows you to specify a relative path to the data
source .bp file within the JSON file. If you do not specify a
matching path, the reader will look for the .bp file relative to
the JSON file. If you do provide a path, then that path is used.
Thus, the old behavior is preserved.

## Support changing MPI_Comm for DataSetWriter

The `DataSetWriter` now allows an `MPI_Comm` to be passed in, with the default being `MPI_COMM_WORLD`.

## Access variables and attributes inside ADIOS groups

Fides can now read variables and attributes that live within ADIOS groups with path-like
structures, enabling support for hierarchical ADIOS data. `DataSetReader::GetGroupNames()`
returns the list of unique group names in the input file, and `DataSetReader::ReadMetaData()`
accepts a group name to fetch the meshes and fields belonging to that group. The new
`fides::keys::GROUP_SELECTION` key can be passed to `DataSetReader::ReadDataSet()` to read
datasets from a specific group.

## Support more types in DataSetWriter

`DataSetWriter` previously supported only a limited set of hardcoded types. It now handles
a broader range of types for unstructured grids (including `CellSetSingleType`) and for
fields, which is particularly useful when writing datasets produced by VTK's VTK-to-VTK-m
conversion pipeline. Improved error handling helps identify any remaining edge cases.

## Improve support for SST

Reading metadata from ADIOS attributes previously failed when using the SST (staging) engine.
Fides now properly sequences `BeginStep` calls before accessing attributes, as required by
both BP5 and SST. An `InternalSource` was added to `DataSetReaderImpl` to manage streaming
protocol requirements, and a flag on `DataSource` prevents duplicate `BeginStep` calls during
user-initiated step transitions. `DataSetWriter` now handles cases where some MPI ranks
contain no data, and `StepStatus::OtherError` is handled gracefully rather than looping
indefinitely on writer failures. MPI communicator configuration options have been expanded
in `DataSetReader` and `DataSource`. New tests cover JSON file/string inputs, attribute-based
metadata, and both streaming and random-access modes. Note that multiple SST sources are
still unsupported; single-source SST and single- or multi-source BP5 configurations work
reliably.

## DataSetWriter: Support ADIOS2 config file

`DataSetWriter` can now be configured using an ADIOS2 config file by calling
`writer.SetAdiosConfigFile(configFile)` prior to writing. When a config file is provided,
it takes precedence over any output mode passed to `Write()`. The IO object within the
config file must be named `fides-write-io`. Specifying an output mode directly (e.g.,
`BPFile`) is still supported for users who prefer not to use a config file.

# Build

## Transition from VTK-m to Viskores

VTK-m has been renamed to Viskores, and Fides has migrated to use Viskores in place
of VTK-m. This transition spans the source files, README, user guide, tests, examples,
and CI configuration. The minimum required Viskores version is 1.0.0.

## Correctly add target properties for files in subdirectories

The main fides directory has some files in subdirectories. Originally,
each subdirectory had its own CMakeLists.txt and added files to the
fides library target. However, when it came to adding properties to
this target, they were added in the subdirectory and did not propagate
to where the target was defined. This meant that the properties were
not properly applied, and Viskores does not set the proper compiler
features for that file. (See [CMake issue #18399].)

The problem is solved by moving the CMake code to the upper level
directory where the library target is created.

[CMake issue #18399](https://gitlab.kitware.com/cmake/cmake/-/issues/18399)

# Other

## Small changes/Bug Fixes

- Fix invalid memory access with time-invariant variables
- `DataSetWriter`: Fix integer overflow encountered at scale by using `size_t` for counting operations
