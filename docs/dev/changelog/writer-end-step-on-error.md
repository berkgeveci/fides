## End the step when a write fails, and leave refused steps out of the file

A `FidesWriter` (or `FidesDataSetWriter`) write that threw left the writer
inside the ADIOS2 step. The next `BeginStep()` then threw ("BeginStep() is
called a second time"), `Close()` threw ("EndStep() must be called before
Close()", fatal when called from a destructor), and destroying the writer
committed the partial step, so readers saw a step with no partitions.

A write that throws now ends the step itself, on every MPI rank: the next
`BeginStep()` and `Close()` work, `EndStep()` does nothing, and the
destructor never throws. A write refused by the writer's checks (see "Write
rules" in `FidesWriter.h`) leaves nothing in the file: the engine's step is
only opened once all of a write's checks have passed, and the checks change
nothing in the writer, so the next step is written as if the refused one had
never been attempted. The file's steps are those written. ADIOS2 cannot drop
a step once data has been put to it, so a step that fails after its checks
(on an ADIOS2 error, say) is still committed with what was put before the
failure. If that is the file's first step, the file has no usable schema, so
every later `BeginStep()` and write throws ("the first step failed before the
schema was written; this file cannot be continued") instead of adding steps
nobody can read; `Close()` and the destructor still work. When the ADIOS2
engine cannot begin a step on some MPI rank only, the ranks agree on the
failure and all throw, instead of the others waiting in the next collective
call; the file cannot be continued then, and `Close()` and the destructor
leave the engine to ADIOS2 rather than close it collectively.
