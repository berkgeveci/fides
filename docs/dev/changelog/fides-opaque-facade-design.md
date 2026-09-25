## Breaking Changes: Public API Consolidation

As part of a major version update, the Fides public interface is reduced to
the backend-agnostic intermediate representation (`fides::OutputBuilder`,
see the `conduit-ir` entry) and the reader / writer classes that produce
and consume it. Data types from backends (VTK, Viskores) never appear in
the core public headers.

To enforce this boundary, several classes that were previously exposed in the
public installation have been moved to a private internal implementation.

If your application previously included any of the headers listed below, you
will need to update your code to interact strictly with the core public API.

### Headers removed from the public API

- Array.h
- CellSet.h
- CoordinateSystem.h
- DataModel.h
- Field.h
- Value.h
- predefined/DataModelHelperFunctions.h
- predefined/DataModelFactory.h
- predefined/InternalMetadataSource.h
- predefined/PredefinedDataModel.h
- predefined/SupportedDataModels.h
