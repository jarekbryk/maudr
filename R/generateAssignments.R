#' Generate assignment Excel files for each student
#'
#' Reads the setup metadata (from [assignReactions()]) and produces per-student
#' Excel files with simulated absorbance vs. time data. Each student receives
#' both inhibited and uninhibited conditions in one sheet. The true inhibition
#' type remains in the instructor metadata.
#'
#' Random measurement noise ("jitter") is optionally added to every reading,
#' reproducibly, using the seed saved in the run's metadata.
#'
#' @param run_timestamp Timestamp string (YYYY-MM-DD_HHMMSS) from [assignReactions()].
#' @param project_path Path to the top-level project folder (defaults to the
#'   path registered by [initialiseProject()], falling back to ".").
#' @param verbose Logical; show progress messages (default TRUE).
#' @param cuv_vol Cuvette volume in litres (default 0.003).
#' @param eps Extinction coefficient (default 6220).
#' @param enz_vol Enzyme volume in millilitres (default 0.1).
#' @param substr_conc Vector of substrate concentrations in mM.
#' @param time_vec Vector of reaction time points in minutes.
#' @param use_jitter Logical; add random noise to absorbances (default TRUE).
#' @param jitter_sd Standard deviation of the normally distributed noise
#'   added to each absorbance reading, in absorbance units (default 0.0025).
#'   Readings are capped at 0.
#'
#' @return Invisibly returns TRUE after writing one `<student_id>_data.xlsx`
#'   file per student to the run's `assignments_output` folder.
#' @export
#'
#' @examples
#' \dontrun{
#' proj <- initialiseProject()
#' setup <- assignReactions(project_path = proj)
#' generateAssignments(run_timestamp = setup$timestamp, project_path = proj)
#' }
generateAssignments <- function(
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
) {
  assignment_dir <- assignment_path(project_path, run_timestamp)
  meta <- read_metadata(assignment_dir, run_timestamp)

  # --- Simulate absorbance data (both conditions) ----------------------------
  # Michaelis-Menten rate, converted to change in absorbance per minute
  all_data <- tidyr::expand_grid(
    meta,
    substrate_conc = substr_conc,
    rxn_time = time_vec
  ) |>
    dplyr::mutate(
      rxn_condition = rxn_condition_of(inhibition_actual),
      rate = Vmax * substrate_conc / (Km + substrate_conc),
      absorbance = rate * (enz_vol / 1e6) / cuv_vol * eps * rxn_time
    ) |>
    dplyr::arrange(student_id, rxn_condition, substrate_conc, rxn_time)

  # --- Add reproducible noise from the run seed ------------------------------
  if (use_jitter) {
    seed <- unique(meta$seed)
    if (length(seed) != 1 || is.na(seed)) {
      stop("Metadata must contain a single seed; rerun assignReactions().")
    }
    noise <- withr::with_seed(
      seed,
      stats::rnorm(nrow(all_data), mean = 0, sd = jitter_sd)
    )
    all_data <- all_data |>
      dplyr::mutate(absorbance = absorbance + noise)
  }

  # --- Write individual student files (inhibition type left out) -------------
  all_data |>
    dplyr::mutate(
      absorbance = round(pmax(absorbance, 0), 3),
      substrate_conc = paste0(substrate_conc, "_mM")
    ) |>
    dplyr::select(
      student_id,
      rxn_substrate,
      rxn_condition,
      rxn_time,
      substrate_conc,
      absorbance
    ) |>
    tidyr::pivot_wider(names_from = substrate_conc, values_from = absorbance) |>
    dplyr::group_by(student_id) |>
    dplyr::group_walk(
      \(student_data, key) {
        writexl::write_xlsx(
          student_data,
          file.path(assignment_dir, paste0(key$student_id, "_data.xlsx"))
        )
      },
      .keep = TRUE
    )

  if (verbose) {
    message(
      "Wrote ",
      dplyr::n_distinct(meta$student_id),
      " student files to: ",
      normalizePath(assignment_dir)
    )
  }

  invisible(TRUE)
}
