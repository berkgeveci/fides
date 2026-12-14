## Fix crash at exit when registered Conduit nodes outlive Fides' globals

The `ExternalDataRegistry` that holds registered Conduit nodes is a global
protected by a mutex. It was destroyed with the library's other static objects
at process exit. An application that released the reader, or unregistered a
node, after that point (for example, ParaView when `pvpython` calls
`sys.exit()`) locked a destroyed mutex, which aborted the process.

Fides now creates the registry once and never destroys it, so unregistering
Conduit nodes during exit is safe.
