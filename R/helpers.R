# Internal helpers -----------------------------------------------------

make_timestamp <- function(base_dir) {
  stamp <- format(Sys.time(), "%Y-%m-%d_%H%M%S")
  run_id <- stamp
  n <- 1

  while (dir.exists(file.path(base_dir, run_id))) {
    n <- n + 1
    run_id <- paste0(stamp, "_", n)
  }

  run_id
}

check_project <- function(path) {
  if (
    !dir.exists(file.path(path, "output")) ||
      !dir.exists(file.path(path, "data"))
  ) {
    stop(
      "Project folders not found in '",
      path,
      "'. Run initialiseProject() first."
    )
  }
}

check_columns <- function(df, cols, label) {
  missing_cols <- setdiff(cols, names(df))
  if (length(missing_cols) > 0) {
    stop(label, " is missing column(s): ", toString(missing_cols))
  }
}

# Read a user-supplied Excel file (and copy it to data/), or the bundled demo
read_input <- function(file, demo_file, label, project_path, verbose) {
  if (is.null(file)) {
    if (verbose) message("Using bundled demo ", label, ".")
    return(readxl::read_excel(
      system.file("extdata", demo_file, package = "maudr", mustWork = TRUE)
    ))
  }

  dat <- readxl::read_excel(file)
  copied <- file.copy(
    file,
    file.path(project_path, "data", basename(file)),
    overwrite = TRUE
  )
  if (!copied) {
    stop("Could not copy ", file, " to the project's data/ folder.")
  }
  if (verbose) message("Copied ", label, " to data/ folder.")
  dat
}

assignment_path <- function(project_path, run_timestamp) {
  file.path(project_path, "output", "assignments_output", run_timestamp)
}

read_metadata <- function(assignment_dir, run_timestamp) {
  meta_file <- file.path(assignment_dir, "setup_metadata.xlsx")
  if (!file.exists(meta_file)) {
    stop("No setup metadata found for timestamp: ", run_timestamp)
  }
  readxl::read_excel(meta_file)
}

rxn_condition_of <- function(inhibition_actual) {
  dplyr::if_else(
    inhibition_actual == "no_inhibition",
    "without_inhibitor",
    "with_inhibitor"
  )
}

fit_mm <- function(df) {
  df <- df |>
    dplyr::filter(substrate_conc > 0, is.finite(rate), rate >= 0)

  if (nrow(df) < 3) {
    return(tibble::tibble(Km = NA_real_, Vmax = NA_real_))
  }

  tryCatch(
    {
      fit <- stats::nls(
        rate ~ Vmax * substrate_conc / (Km + substrate_conc),
        data = df,
        start = list(
          Vmax = max(df$rate),
          Km = stats::median(df$substrate_conc)
        ),
        algorithm = "port",
        lower = c(Vmax = 0, Km = 0)
      )
      pars <- stats::coef(fit)
      tibble::tibble(
        Km = round(pars[["Km"]], 3),
        Vmax = round(pars[["Vmax"]], 3)
      )
    },
    error = function(e) {
      tibble::tibble(Km = NA_real_, Vmax = NA_real_)
    }
  )
}
