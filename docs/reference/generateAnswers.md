# Generate answer PDFs from assignment Excel files

Reads student assignment files, estimates rates and (optionally)
Km/Vmax, and renders per-student answer pages with:

- Absorbance vs time (faceted by rxn_condition)

- Michaelis-Menten (both conditions on one plot; optional nls fit)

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

  One of "separate", "single", or "both". Default "single".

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
