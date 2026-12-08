# Generate answer PDFs from assignment Excel files

Reads student assignment files, estimates rates and Km/Vmax, and renders
per-student answer pages with:

- Absorbance vs time (faceted by rxn_condition)

- Michaelis-Menten (both conditions on one plot, with fitted nls curves)

- Lineweaver-Burk (both conditions on one plot; fitted lm lines)

## Usage

``` r
generateAnswers(
  run_timestamp,
  output_files = c("single", "separate", "both"),
  project_path = getOption("maudr.project_path", "."),
  verbose = TRUE
)
```

## Arguments

- run_timestamp:

  Timestamp string (YYYY-MM-DD_HHMMSS) from assignReactions().

- output_files:

  One of "single", "separate", or "both". Default "single".

- project_path:

  Path to the top-level project folder (defaults to the path registered
  by
  [`initialiseProject()`](https://github.com/jarekbryk/maudr/reference/initialiseProject.md),
  falling back to ".").

- verbose:

  Logical; show progress messages (default TRUE).

## Value

Invisibly TRUE. Also writes `answer_key.xlsx` to the answers folder: one
row per student with the assigned inhibition type and Km, and the fitted
Km and Vmax for both conditions (as shown on the answer sheets).

## Details

Rates and fitted Vmax are in absorbance units per minute
(\\\Delta\\Abs/min), as students would calculate them from their data;
they are not in the units of `Vmax` in the enzyme parameters file. Km is
in mM.

## Examples

``` r
if (FALSE) { # \dontrun{
proj <- initialiseProject()
setup <- assignReactions(project_path = proj)
generateAssignments(run_timestamp = setup$timestamp, project_path = proj)
generateAnswers(run_timestamp = setup$timestamp, project_path = proj)
} # }
```
