# Correct XGC reader topology and partitioning

The XGC reader now extrudes the physical mesh without using `nextnode` as
inter-plane connectivity. It also reads 3D fields per Fides partition, handles
periodic ghost planes consistently, and rejects plane insertion until
field-following interpolation is available. Periodic, non-periodic, and
partitioned data use Viskores `CellSetExtrude` with identity inter-plane
connectivity.
