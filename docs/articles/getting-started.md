# Getting started with maudr

## Overview

**maudr** generates individualised enzyme kinetics datasets for
undergraduate teaching. Each student receives a unique Excel file
containing simulated absorbance data for an inhibited and non-inhibited
enzyme reaction. Instructors can then produce per-student answer PDFs
with plots and estimated kinetic parameters.

The package ships with demo data — a list of four imaginary students and
kinetic parameters for yeast alcohol dehydrogenase (ADH) — so you can
run the full workflow without preparing any input files.

The four main functions must be used in order:

1.  [`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md)
    — set up the folder structure
2.  [`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
    — assign each student a substrate and inhibitor
3.  [`generateAssignments()`](https://github.com/jarekbryk/maudr/reference/generateAssignments.md)
    — produce per-student Excel data files
4.  [`generateAnswers()`](https://github.com/jarekbryk/maudr/reference/generateAnswers.md)
    — produce per-student answer PDFs

------------------------------------------------------------------------

## Installation

**maudr** is available from GitHub only:

``` r

install.packages("remotes")
remotes::install_github("jarekbryk/maudr")
```

``` r

library(maudr)
```

------------------------------------------------------------------------

## Step 1: Initialise the project

[`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md)
creates a self-contained folder structure:

    maudr_assignments/
      data/
      output/
        assignments_output/
        answers_output/

``` r

initialiseProject(path = "~/Desktop")
```

By default the top-level folder is named `maudr_assignments` and is
created in the current working directory. Both can be changed:

``` r

initialiseProject(path = "~/Documents", name = "enzyme_project")
```

After
[`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md)
is called, **the project path is registered automatically** and all
subsequent functions will find it without you needing to pass
`project_path` again. You can still supply `project_path` explicitly if
you want to override this.

------------------------------------------------------------------------

## Step 2: Assign reactions to students

[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
randomly assigns each student a substrate and an inhibitor, then writes
a timestamped metadata file to `output/assignments_output/`.

### Demo mode

If no input files are provided, the function uses the bundled demo
student list (four imaginary students) and the default ADH parameters:

``` r

setup <- assignReactions()
```

### With your own files

Supply a student list and (optionally) a custom enzyme parameters file:

``` r

setup <- assignReactions(
  student_file = "~/Documents/students.xlsx",
  enzyme_file  = "~/Documents/my_enzyme_params.xlsx"
)
```

The student list must contain the columns `student_no`, `first_name`,
and `surname`. Each student is identified by `student_no` and
`first_name`, so this combination must be unique. The enzyme parameters
file must contain `rxn_substrate`, `inhibition_actual`, `Km` and `Vmax`
(other columns, such as `Kcat` and `enzyme_conc` in the default table,
are ignored). Both input files are automatically copied into the
project’s `data/` folder.

The function returns a list with two elements:

- `$timestamp` — a string (e.g. `"2025-08-22_084812"`) used to identify
  this run in later steps
- `$metadata` — the full student–reaction assignment table

------------------------------------------------------------------------

## Step 3: Generate student assignment files

[`generateAssignments()`](https://github.com/jarekbryk/maudr/reference/generateAssignments.md)
reads the metadata from Step 2 and writes one Excel file per student to
`output/assignments_output/<timestamp>/`. Each file contains simulated
absorbance vs time data across a range of substrate concentrations, for
both the inhibited and uninhibited condition.

``` r

generateAssignments(run_timestamp = setup$timestamp)
```

A small, reproducible amount of random noise is added to each student’s
data by default (`use_jitter = TRUE`), simulating experimental
variation. You can adjust the noise level or disable it:

``` r

generateAssignments(run_timestamp = setup$timestamp, use_jitter = FALSE)
generateAssignments(run_timestamp = setup$timestamp, jitter_sd = 0.05)
```

------------------------------------------------------------------------

## Step 4: Generate answer PDFs

[`generateAnswers()`](https://github.com/jarekbryk/maudr/reference/generateAnswers.md)
reads each student’s Excel file and produces:

- Absorbance vs time plot (faceted by condition, coloured by substrate
  concentration)
- Michaelis-Menten plot (both conditions on one plot, with optional
  fitted curve)
- Lineweaver-Burk plot (both conditions, with fitted regression lines
  and equations)
- A summary table of estimated K_(m) (mM) and V_(max) (ΔAbs/min) per
  condition

It also writes `answer_key.xlsx`, with one row per student: the assigned
inhibition type and K_(m), and the fitted K_(m) and V_(max) for both
conditions.

``` r

generateAnswers(run_timestamp = setup$timestamp)
```

By default a single combined PDF (`answers_all_students.pdf`) is written
to `output/answers_output/<timestamp>/`. Use `output_files` to control
this:

``` r

# One PDF per student
generateAnswers(run_timestamp = setup$timestamp, output_files = "separate")

# Both combined and individual files
generateAnswers(run_timestamp = setup$timestamp, output_files = "both")
```

------------------------------------------------------------------------

## Full demo workflow

The complete workflow in demo mode, using the bundled data:

``` r

library(maudr)

initialiseProject()

setup <- assignReactions()

generateAssignments(run_timestamp = setup$timestamp)

generateAnswers(run_timestamp = setup$timestamp, output_files = "both")
```

------------------------------------------------------------------------

## Using your own enzyme

To use an enzyme other than ADH, provide a custom `enzyme_file` with the
required columns. The `inhibition_actual` column must contain at least
one inhibition type, and the table needs a row for every substrate with
every inhibition type, plus a `"no_inhibition"` row for each substrate
(the uninhibited reaction).
[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
stops with an error naming any missing rows.

`Vmax` is the maximal reaction rate, in units of product concentration
per unit of time. In the default ADH table it is calculated as
`Kcat × enzyme_conc × 4`, because yeast alcohol dehydrogenase has four
active sites. For another enzyme, multiply by its own number of active
sites.

------------------------------------------------------------------------

## Reproducibility

[`assignReactions()`](https://github.com/jarekbryk/maudr/reference/assignReactions.md)
accepts a `seed` argument which controls both the random assignment of
students to conditions and the noise added in
[`generateAssignments()`](https://github.com/jarekbryk/maudr/reference/generateAssignments.md).
By default (`seed = NULL`) a random seed is chosen and saved in
`setup_metadata.xlsx`, so a new run on the same class list gives new
data. Passing that seed again on the same student list produces
identical assignments and data files. Your own R session’s random
numbers are not affected.
