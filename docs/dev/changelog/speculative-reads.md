## Updated Caching for speculative reads

To implement the ability to selectively load blocks based on
value ranges, there will be some instances where the array being
queried will have to be loaded and introspected to get the range
of values for each block. This will requires a minor change to
the caching of `DataModel::ReadSelf`.

We have to be more careful about caching arrays being
read. It can cause problems if the cache of an array with one
block selection is used for the read of a different block
selection. This is exactly what can happen if an array is
read to compute its ranges, those ranges are used to subselect
the blocks, and we attempt to read in those subselected
blocks. To avoid these problems, the cache now saves a "key"
that encapsulates the state of the array load including
which blocks are in that cache.

For completeness, a similar key was added to the cache for
cell set arrays.
