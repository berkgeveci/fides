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
