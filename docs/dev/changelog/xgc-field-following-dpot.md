# Map XGC dpot to field-following half planes

The XGC reader can now consume the `eindex` and `value` arrays from
`xgc.ff_hdp_fwd.bp` and `xgc.ff_hdp_rev.bp`. It projects `dpot` from both
bounding real planes, averages the two values, and associates the result with
an untwisted mesh at the half-plane toroidal position. The mapping includes the
periodic source-plane seam and works with partitioned reads. Meshes that provide
`delta_phi` use that actual toroidal spacing, so a stored XGC wedge remains open.
Fides materializes the shifted coordinates as a standard Viskores array, so the
mapping does not require fractional-plane support in `ArrayHandleXGCCoordinates`.
