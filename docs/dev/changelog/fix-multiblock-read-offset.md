## Fix reading blocks of different sizes into one contiguous array

When several blocks of an ADIOS2 variable were read into a single contiguous
array (the multi-block read used, e.g., for XGC and GTC data), each block after
the first was placed using its own size instead of the size of the block before
it. With blocks of different sizes this wrote data to the wrong offsets, and
past the end of the array when a later block was larger than an earlier one.
Blocks are now placed one right after the other. Reads where all blocks have
the same size were not affected.
