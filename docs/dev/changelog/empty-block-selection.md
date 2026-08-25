## Empty block selections are respected

Fides now respects block selections that are empty.

Fides has a metadata selection named `BLOCK_SELECTION` that allows you to
provide a list of blocks that should be loaded. Previously, Fides ignored this
list if it was empty. However, this would be unexpected behavior if you were
listing blocks that match criteria that is never met and getting all the blocks.
To align the selection with expected behavior, Fides will now provide an empty
data set if `BLOCK_SELECTION` has an empty array. To get all blocks, simply do
not provide the `BLOCK_SELECTION` metadata.
