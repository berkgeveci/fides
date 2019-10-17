## TODO

- Write a README.md which gives a cogent explanation of the purpose of this library.
- Document the commit hashes of VTK-m on which we compile ADIS. Potentially do the same for ADIOS.
- Do not allow empty `.json` files to pass the schema validator.
- Incorporate the schema validation work done by Zhe Wang.
- Get ADIS to build on top of VTK-m 1.5.0.
- Support unstructured grids.
- Allow loading both files and strings in `DataSetReader`.
- Remove `test/vtk-uns-grid.json`, as it does not pass schema validation.
- Fix build when MPI is enabled.
