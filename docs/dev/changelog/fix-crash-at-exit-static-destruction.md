## Fix crash at exit when VTK objects outlive Fides' globals

The VTK backend keeps the buffers of zero-copy `vtkDataArray`s alive through a
global map protected by a mutex, and the `ExternalDataRegistry` that holds
registered Conduit nodes is a global protected by a mutex as well. Both were
destroyed with the library's other static objects at process exit. An
application that released a reader's output, or the reader itself, after that
point (for example, ParaView when `pvpython` calls `sys.exit()`) locked a
destroyed mutex, which aborted the process.

Fides now creates these objects once and never destroys them, so releasing VTK
arrays or unregistering Conduit nodes during exit is safe.
