## Read variables missing from some steps at the right step

**Breaking change for JSON data models:** an array or dimensions variable
that is written in only one step of a file with several, such as a mesh
written once, must now be marked `"static": true` to be read in every step
by random access. Without it the variable is read only in the step that holds
it, so a data set whose mesh is not marked static has no partitions in the
other steps. Predefined data models mark these variables static themselves
(see below).

A random-access read (`STEP_SELECTION`) of a variable that is not in every
step of the file read the wrong step. ADIOS2 numbers a variable's steps among
the steps that hold it, but the reader passed the file's step, and only when
the variable had more than one step. So a field written only in step 0 was read
back in every step, and a field written in steps 1 and 3 was read from step 3
when step 1 was selected and from nowhere at step 3.

The reader now maps the selected step to the variable's own with
`GetAbsoluteSteps`. A variable that has no data in the selected step is absent
from it, as when reading step by step. A variable marked `"static"` in the data
model is read from the first step that holds it, so one written only once is
still read in every step, and a data source with a single step (such as a mesh
file read alongside a multi-step data file) is read at that step.

The same holds for dimensions taken from a variable (`"source":
"variable_dimensions"`). Marked `"static"`, they are read from the first step
that holds the variable, by random access and step by step. Not static, a
grid whose dimensions variable is missing from the selected step has no
partitions in that step, as when reading step by step.

A predefined data model (chosen from `Fides_Data_Model` attributes) marks the
mesh arrays of an unstructured or rectilinear grid, and the variable named by
`Fides_Dimension_Variable`, static when the file has several steps but the
variable only one: the `Fides_*` attributes have no way to mark a variable
static, so the reader infers it. A JSON data model must mark such arrays and
dimensions `"static": true` itself.
