## Usage of MPI

Fides now only uses MPI if the application requests it.

Previously, if Fides was built with FIDES_USE_MPI, it defaulted internal
communicators to MPI_COMM_WORLD and unconditionally executed MPI calls.

This caused downstream serial applications integrating Fides to crash, printing
an MPI error (observed: "Attempting to use <an MPI routine> before initializing
or after finalizing MPICH").

Now, internal communicators default to MPI_COMM_NULL, and all MPI calls are
guarded by a new FIDES_SAFE_MPI macro to ensure they are only executed on valid
communicators. Deprecated factory writer methods have also been updated now use
a new templated factory method that checks both compile-time MPI enabled state,
as well as checking for a non-null communicator.
