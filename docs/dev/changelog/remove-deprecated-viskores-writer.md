## The deprecated Viskores-only writer is removed

`fides::io::DataSetWriter` and `fides::io::DataSetAppendWriter`
(`fides/DataSetWriter.h`), deprecated since 2.1, are removed. Use
`fides::io::FidesDataSetWriter` (`fides/FidesDataSetWriter.h`): it accepts
`viskores::cont::PartitionedDataSet` and VTK datasets alike and uses an
explicit step lifecycle, so the append use case is

```cpp
fides::io::FidesDataSetWriter writer("output.bp");
for (...)
{
  writer.BeginStep();
  writer.Write(partitionedDataSet);
  writer.EndStep();
}
writer.Close();
```

`SetAdiosConfigFile` and `SetWriteFields` keep working; an ADIOS2 config
file must name its IO object `fides-write-io`.
