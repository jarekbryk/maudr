#' Assign reaction conditions to students
#'
#' Randomly assigns each student one substrate and one inhibition type
#' (excluding "no_inhibition"), then creates a paired condition for
#' "no_inhibition". Each student therefore has two rows:
#' one inhibited and one uninhibited reaction. The function writes
#' a metadata Excel file to the timestamped `assignments_output` folder.
#'
#' If no input files are provided, demo datasets bundled with the package
#' are used automatically.
#'
#' Each student is identified by `student_no` and `first_name` (for example
#' `U123444_MAUD`); these identifiers must be unique. The enzyme parameters
#' file must contain a row for every combination of substrate and inhibition
#' type, including a `"no_inhibition"` row for each substrate.
#'
#' @param student_file Optional path to Excel file containing student list
#'   with columns `student_no`, `first_name`, and `surname`.
#' @param enzyme_file Optional path to Excel file containing enzyme
#'   parameters, with columns `rxn_substrate`, `inhibition_actual`, `Km` and
#'   `Vmax` (e.g. `reaction_parameters.xlsx`).
#' @param project_path Path to the top-level project folder created by
#'   [initialiseProject()]. Defaults to the path registered by the most recent
#'   call to [initialiseProject()], falling back to the current working directory.
#' @param seed Random seed for reproducibility. If `NULL` (default), a random
#'   seed is chosen and saved in the metadata, so the run can be repeated
#'   by passing that seed.
#' @param verbose Logical; if TRUE (default), prints progress messages.
#'
#' @return Invisibly returns a list with:
#'   \describe{
#'     \item{timestamp}{Timestamp string identifying the output folder.}
#'     \item{metadata}{A tibble with all student–reaction assignments.}
#'   }
#' @export
#'
#' @examples
#' \dontrun{
#' proj <- initialiseProject()
#' assignReactions(project_path = proj, seed = 4321)
#' }
assignReactions <- function(
  student_file = NULL,
  enzyme_file = NULL,
  project_path = getOption("maudr.project_path", "."),
  seed = NULL,
  verbose = TRUE
) {
  check_project(project_path)

  # --- Load and check input files -------------------------------------------
  students <- read_input(
    student_file,
    "student_names.xlsx",
    "student file",
    project_path,
    verbose
  )
  enzymes <- read_input(
    enzyme_file,
    "reaction_parameters.xlsx",
    "enzyme parameters file",
    project_path,
    verbose
  )
  check_columns(
    students,
    c("student_no", "first_name", "surname"),
    "Student file"
  )
  check_columns(
    enzymes,
    c("rxn_substrate", "inhibition_actual", "Km", "Vmax"),
    "Enzyme parameters file"
  )

  # --- Prepare student IDs ---------------------------------------------------
  students <- students |>
    dplyr::mutate(
      student_id = stringr::str_c(student_no, first_name, sep = "_") |>
        stringr::str_squish() |>
        stringr::str_replace_all("\\s", "_") |>
        stringr::str_to_upper()
    )

  duplicated_ids <- unique(students$student_id[duplicated(students$student_id)])
  if (length(duplicated_ids) > 0) {
    stop(
      "Student IDs (student_no + first_name) must be unique. Duplicated: ",
      toString(duplicated_ids)
    )
  }

  # --- Check every substrate has every condition -----------------------------
  rxn_substr <- unique(enzymes$rxn_substrate)
  inh_types <- setdiff(unique(enzymes$inhibition_actual), "no_inhibition")
  if (length(inh_types) == 0) {
    stop("Enzyme parameters file needs at least one inhibition type.")
  }

  missing_rows <- tidyr::expand_grid(
    rxn_substrate = rxn_substr,
    inhibition_actual = c(inh_types, "no_inhibition")
  ) |>
    dplyr::anti_join(enzymes, by = c("rxn_substrate", "inhibition_actual"))
  if (nrow(missing_rows) > 0) {
    stop(
      "Enzyme parameters file has no row for: ",
      toString(stringr::str_c(
        missing_rows$rxn_substrate,
        missing_rows$inhibition_actual,
        sep = " + "
      ))
    )
  }

  # --- Random assignment of reaction conditions ------------------------------
  if (is.null(seed)) {
    seed <- sample.int(999999, 1)
  }
  if (verbose) {
    message("Using seed ", seed, " (saved in setup_metadata.xlsx)")
  }

  # Create timestamped subfolder for this run
  timestamp <- make_timestamp(
    file.path(project_path, "output", "assignments_output")
  )
  assignment_dir <- assignment_path(project_path, timestamp)
  dir.create(assignment_dir, recursive = TRUE, showWarnings = FALSE)

  # Each student gets one substrate + one inhibition type, plus a paired
  # uninhibited reaction with the same substrate
  metadata <- withr::with_seed(
    seed,
    students |>
      dplyr::mutate(
        rxn_substrate = sample(rxn_substr, dplyr::n(), replace = TRUE),
        inhibition_actual = sample(inh_types, dplyr::n(), replace = TRUE)
      )
  ) |>
    tidyr::uncount(2, .id = "id") |>
    dplyr::mutate(
      inhibition_actual = dplyr::if_else(
        id == 2,
        "no_inhibition",
        inhibition_actual
      )
    ) |>
    dplyr::select(-student_no, -first_name, -surname, -id) |>
    dplyr::left_join(
      enzymes,
      by = c("rxn_substrate", "inhibition_actual"),
      relationship = "many-to-one"
    ) |>
    dplyr::mutate(seed = seed, timestamp = timestamp)

  # --- Write metadata Excel file --------------------------------------------
  meta_path <- file.path(assignment_dir, "setup_metadata.xlsx")
  writexl::write_xlsx(metadata, meta_path)

  if (verbose) {
    message("Reaction assignments saved to: ", normalizePath(meta_path))
  }

  invisible(list(timestamp = timestamp, metadata = metadata))
}
