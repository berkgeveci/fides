## Support for multiple backends

Fides now supports optionally and transparently producing either VTK or Viskores
datasets. In order to produce any backend-specific type, support for that backend
must be enabled at configure time. To enable Viskores, include the following cmake
options:

```
    -DFIDES_USE_VISKORES=ON \
    -DViskores_DIR=<viskores-install-dir>/lib/cmake/viskores-<version> \
```

To enable VTK, include these cmake options:

```
    -DFIDES_USE_VTK=ON \
    -DVTK_DIR=<vtk-install-dir>/lib/cmake/vtk-<version> \

```

Once support for a backend is compiled in, request a specific backend using the
enum parameter (`fides::DataSetType::VTK` or `fides::DataSetType::Viskores`)
as the final parameter to the `ReadDataSet()` method. The default is to
produce a Viskores `viskores::cont::PartitionedDataSet`.

To keep the API free of any backend types, `fides::DataContainer` and
`fides::ConcreteDataWrapper` are used as an opaque wrapper to hold parameters or
return values. Use `fides::GetDataAs<type>()` or the convenience methods
`GetAsViskoresPDS()` / `GetAsVTKPDS()`to unwrap the data from the opaque wrapper.

Application developers can request a Fides install built with specific backend
support using the `COMPONENTS` argument to `find_package()`:

```
find_package(Fides REQUIRED COMPONENTS VTK)
```

Fides also provides runtime backend support detection methods, `fides::HasVTKSupport()`
and `fides::HasViskoresSupport()`, so that applications can check how the library
they're linked against was built.
