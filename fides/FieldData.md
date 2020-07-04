### Fides FieldData

`vtkm::cont::Field` has to specify data as having an association for points or cells, but we may have some situations where Fides needs to keep track of fields that do not have either association.
For example, XGC requires reading some fields that do not have the same dimensions as the fields that are associated with points in the planes.
For this situation, we now have `fides::datamodel::FieldData` objects that are very loosely based on `vtkm::cont::field` and this should only be used for data that does not have a point or cell association, because it does not become part of the `vtkm::cont::DataSet` that Fides creates.

When specifying fields in the data model JSON, the association should be set to `field_data`.
When reading, Fides will save that data into a `std::vector<vtkm::cont::VariantArrayHandle>`,
where each VariantArrayHandle is a block of the data read from ADIOS2.

Fides stores each `FieldData` object in the `fides::datamodel::FieldDataManager` with the name of the field (stored in a `std::unordered_map`).
Applications using Fides can then either ask for an individual field by its name, or ask for a reference to the full map of fields (the latter is used by VTK Fides reader for example).
