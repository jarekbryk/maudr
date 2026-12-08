# Generate assignment Excel files for each student

Reads the setup metadata (from
[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md))
and produces per-student Excel files with simulated absorbance vs. time
data. Each student receives both inhibited and uninhibited conditions in
one sheet. The true inhibition type remains in the instructor metadata.

## Usage

``` r
generateAssignments(
  run_timestamp,
  project_path = getOption("maudr.project_path", "."),
  verbose = TRUE,
  cuv_vol = 0.003,
  eps = 6220,
  enz_vol = 0.1,
  substr_conc = c(0, 10, 20, 40, 80, 160),
  time_vec = c(0.17, 0.33, 0.5, 0.66, 0.83, 1),
  use_jitter = TRUE,
  jitter_sd = 0.0025
)
```

## Arguments

- run_timestamp:

  Timestamp string (YYYY-MM-DD_HHMMSS) from
  [`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md).

- project_path:

  Path to the top-level project folder (defaults to the path registered
  by
  [`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md),
  falling back to ".").

- verbose:

  Logical; show progress messages (default TRUE).

- cuv_vol:

  Cuvette volume in litres (default 0.003).

- eps:

  Extinction coefficient (default 6220).

- enz_vol:

  Enzyme volume in millilitres (default 0.1).

- substr_conc:

  Vector of substrate concentrations in mM.

- time_vec:

  Vector of reaction time points in minutes.

- use_jitter:

  Logical; add random noise to absorbances (default TRUE).

- jitter_sd:

  Standard deviation of the normally distributed noise added to each
  absorbance reading, in absorbance units (default 0.0025). Readings are
  capped at 0.

## Value

Invisibly returns TRUE after writing one `<student_id>_data.xlsx` file
per student to the run's `assignments_output` folder.

## Details

Random measurement noise ("jitter") is optionally added to every
reading, reproducibly, using the seed saved in the run's metadata.

## Examples

``` r
if (FALSE) { # \dontrun{
proj <- initialiseProject()
setup <- assignReactions(project_path = proj)
generateAssignments(run_timestamp = setup$timestamp, project_path = proj)
} # }
```
