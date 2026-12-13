## Require ADIOS2 2.10.2

Fides now requires ADIOS2 2.10.2 or later, up from 2.10.0. Configuring
against an older ADIOS2 fails in CMake, and the installed Fides package
config requests the same minimum version.

ADIOS2 2.10.0 and 2.10.1 crash when a BP5 file is read step by step and a
rank that wrote blocks of a variable in an earlier step writes none in the
step being read, while a higher rank does. `FidesWriter` writes such files
when a rank has data for a data set in some steps only, or has partitions
without cells. ADIOS2 2.10.2 has the fix.

The minimum protects Fides' own build only. Any reader built on ADIOS2
2.10.0 or 2.10.1 crashes on such a file in the same way, whatever wrote
it: an older ParaView binary, for one. Read these files with an
application built on ADIOS2 2.10.2 or later.
