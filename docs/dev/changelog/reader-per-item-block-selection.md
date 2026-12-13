## Select blocks per item when reading a collection

The items of a collection can have different numbers of blocks (partitions),
but a `BLOCK_SELECTION` applies to every item: an item with fewer blocks than
a selected index fails to read ("Cannot read block 2 ... there are only 2
blocks"), and an item with more blocks loses the ones not selected. Reading
each item with its own `DATASET_SELECTION` and `BLOCK_SELECTION` took one read
per item.

The new `fides::keys::DATASET_BLOCK_SELECTION()` key selects the blocks of
each item separately. Its value is a
`fides::metadata::Map<std::string, std::vector<size_t>>` (a new meta-data
item type) from item name, as returned by `DataSetReader::GetDataSetNames()`,
to the blocks to read for that item; `ReadMetaData(paths, itemName)` reports
each item's `NUMBER_OF_BLOCKS`. An item with an entry reads those blocks; an
empty entry gives the item no partitions, whatever its kind (data set or cell
grid). An item without an entry uses `BLOCK_SELECTION`, or all of its blocks
when that is not set, so existing selections read as before. A block an item
does not have is refused in an entry as in `BLOCK_SELECTION`. The key also
applies to a single group selected with `GROUP_SELECTION`, and combines with
`DATASET_SELECTION`: entries for items not selected are ignored. An entry
whose name is not that of any item (or group) read from is refused, naming the
items: the item it was meant for would otherwise read all of its blocks, on
every rank of a reader that splits blocks among ranks. For a source with a
single group read without `GROUP_SELECTION`, the entry of that group applies.
