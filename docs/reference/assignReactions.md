# Assign reaction conditions to students

Randomly assigns each student one substrate and one inhibition type
(excluding "no_inhibition"), then creates a paired condition for
"no_inhibition". Each student therefore has two rows: one inhibited and
one uninhibited reaction. The function writes a metadata Excel file to
the timestamped `assignments_output` folder.

## Usage

``` r
assignReactions(
  student_file = NULL,
  enzyme_file = NULL,
  project_path = getOption("maudr.project_path", "."),
  seed = NULL,
  verbose = TRUE
)
```

## Arguments

- student_file:

  Optional path to Excel file containing student list with columns
  `student_no`, `first_name`, and `surname`.

- enzyme_file:

  Optional path to Excel file containing enzyme parameters, with columns
  `rxn_substrate`, `inhibition_actual`, `Km` and `Vmax` (e.g.
  `reaction_parameters.xlsx`).

- project_path:

  Path to the top-level project folder created by
  [`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md).
  Defaults to the path registered by the most recent call to
  [`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md),
  falling back to the current working directory.

- seed:

  Random seed for reproducibility. If `NULL` (default), a random seed is
  chosen and saved in the metadata, so the run can be repeated by
  passing that seed.

- verbose:

  Logical; if TRUE (default), prints progress messages.

## Value

Invisibly returns a list with:

- timestamp:

  Timestamp string identifying the output folder.

- metadata:

  A tibble with all student–reaction assignments.

## Details

If no input files are provided, demo datasets bundled with the package
are used automatically.

Each student is identified by `student_no` and `first_name` (for example
`U123444_MAUD`); these identifiers must be unique. The enzyme parameters
file must contain a row for every combination of substrate and
inhibition type, including a `"no_inhibition"` row for each substrate.

## Examples

``` r
if (FALSE) { # \dontrun{
proj <- initialiseProject()
assignReactions(project_path = proj, seed = 4321)
} # }
```
