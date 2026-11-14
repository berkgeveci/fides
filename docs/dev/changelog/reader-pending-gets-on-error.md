## Reader no longer corrupts memory after a failed read

When a `DataSetReader::ReadDataSet()` call threw part way through (for example,
because the block selection asked for a block that one of the variables does
not have), deferred ADIOS2 reads queued before the error kept pointing at
buffers that were freed while the error propagated. The next read, or closing
the reader, then wrote into freed memory, which could crash the application
later (e.g., at exit with "Incorrect checksum for freed object").

Fides now keeps the destination buffers of deferred reads alive until ADIOS2
has served them, validates a variable's whole block selection before queuing
any of its reads, and flushes reads left pending by a failed `ReadDataSet()`
before rethrowing. The error is still reported, and you can keep using the
same reader for subsequent reads.

In streaming mode, a failed `ReadDataSet()` leaves the current step open, so
you can either retry `ReadDataSet()` on that step (e.g., with a corrected
selection) or call `PrepareNextStep()` to give up on it and move to the next
step.
