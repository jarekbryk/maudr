#' Generate answer PDFs from assignment Excel files
#'
#' Reads student assignment files, estimates rates and Km/Vmax, and renders
#' per-student answer pages with:
#'  - Absorbance vs time (faceted by rxn_condition)
#'  - Michaelis-Menten (both conditions on one plot, with fitted nls curves)
#'  - Lineweaver-Burk (both conditions on one plot; fitted lm lines)
#'
#' Rates and fitted Vmax are in absorbance units per minute (\eqn{\Delta}Abs/min),
#' as students would calculate them from their data; they are not in the units
#' of `Vmax` in the enzyme parameters file. Km is in mM.
#'
#' @param run_timestamp Timestamp string (YYYY-MM-DD_HHMMSS) from assignReactions().
#' @param output_files One of "single", "separate", or "both". Default "single".
#' @param project_path Path to the top-level project folder (defaults to the
#'   path registered by [initialiseProject()], falling back to ".").
#' @param verbose Logical; show progress messages (default TRUE).
#' @return Invisibly TRUE. Also writes `answer_key.xlsx` to the answers folder:
#'   one row per student with the assigned inhibition type and Km, and the
#'   fitted Km and Vmax for both conditions (as shown on the answer sheets).
#' @export
#'
#' @examples
#' \dontrun{
#' proj <- initialiseProject()
#' setup <- assignReactions(project_path = proj)
#' generateAssignments(run_timestamp = setup$timestamp, project_path = proj)
#' generateAnswers(run_timestamp = setup$timestamp, project_path = proj)
#' }
generateAnswers <- function(
  run_timestamp,
  output_files = c("single", "separate", "both"),
  project_path = getOption("maudr.project_path", "."),
  verbose = TRUE
) {
  output_files <- match.arg(output_files)

  # --- Paths & metadata ------------------------------------------------------
  assignment_dir <- assignment_path(project_path, run_timestamp)
  meta <- read_metadata(assignment_dir, run_timestamp)

  student_files <- file.path(
    assignment_dir,
    paste0(unique(meta$student_id), "_data.xlsx")
  )
  missing_files <- student_files[!file.exists(student_files)]
  if (length(missing_files) > 0) {
    stop(
      "Student files not found (run generateAssignments() first?): ",
      toString(basename(missing_files))
    )
  }

  answers_dir <- file.path(project_path, "output", "answers_output", run_timestamp)
  dir.create(answers_dir, recursive = TRUE, showWarnings = FALSE)

  # --- Read student files, long format ---------------------------------------
  # Each file has: student_id | rxn_substrate | rxn_condition | rxn_time | 0_mM ... 160_mM
  long_dat <- student_files |>
    purrr::map(readxl::read_excel) |>
    purrr::list_rbind() |>
    tidyr::pivot_longer(
      cols = tidyselect::ends_with("_mM"),
      names_to = "substrate_conc",
      names_pattern = "(.*)_mM",
      names_transform = as.numeric,
      values_to = "absorbance"
    )

  # --- Rates: slope of absorbance ~ time per (student, condition, [S]) ------
  # 0 mM is kept for the MM plot; fit_mm() and plot_lb() leave it out.
  rate_dat <- long_dat |>
    dplyr::summarise(
      rate = stats::coef(stats::lm(absorbance ~ rxn_time))[["rxn_time"]],
      .by = c(student_id, rxn_substrate, rxn_condition, substrate_conc)
    )

  # --- Michaelis-Menten fit per student + condition --------------------------
  est_params <- rate_dat |>
    dplyr::summarise(
      fit_mm(dplyr::pick(substrate_conc, rate)),
      .by = c(student_id, rxn_substrate, rxn_condition)
    )

  inhibition <- meta |>
    dplyr::filter(inhibition_actual != "no_inhibition") |>
    dplyr::distinct(student_id, inhibition_assigned = inhibition_actual)

  # --- Build per-student pages (one nest per student, both conditions) ------
  answers_tbl <- long_dat |>
    tidyr::nest(data = -c(student_id, rxn_substrate)) |>
    dplyr::left_join(
      tidyr::nest(rate_dat, rates = -c(student_id, rxn_substrate)),
      by = c("student_id", "rxn_substrate")
    ) |>
    dplyr::left_join(
      tidyr::nest(est_params, est = -c(student_id, rxn_substrate)),
      by = c("student_id", "rxn_substrate")
    ) |>
    dplyr::left_join(inhibition, by = "student_id") |>
    dplyr::mutate(
      abs_vs_time_plot = purrr::map(data, plot_abs_vs_time),
      mm_plot = purrr::map2(rates, est, plot_mm),
      lb_plot = purrr::map(rates, plot_lb),
      table1 = purrr::pmap(
        list(student_id, rxn_substrate, inhibition_assigned),
        \(id, substrate, inhibition) {
          tibble::tibble(
            info = c("student", "substrate", "inhibition assigned"),
            value = c(id, substrate, inhibition)
          )
        }
      ),
      table2 = purrr::map(
        est,
        \(e) {
          dplyr::select(
            e,
            condition = rxn_condition,
            `Km (mM)` = Km,
            `Vmax (dAbs/min)` = Vmax
          )
        }
      )
    )

  # --- Write PDFs ------------------------------------------------------------
  if (output_files %in% c("separate", "both")) {
    answers_tbl |>
      dplyr::group_by(student_id) |>
      dplyr::group_walk(\(pages, key) {
        write_answer_pdf(
          file.path(answers_dir, paste0(key$student_id, "_answers.pdf")),
          pages
        )
        if (verbose) message("Wrote answers PDF for ", key$student_id)
      })
  }

  if (output_files %in% c("single", "both")) {
    pdf_all <- file.path(answers_dir, "answers_all_students.pdf")
    write_answer_pdf(pdf_all, answers_tbl)
    if (verbose) message("Wrote combined PDF: ", pdf_all)
  }

  # --- Answer key spreadsheet -----------------------------------------------
  answer_key <- est_params |>
    dplyr::left_join(
      meta |>
        dplyr::mutate(rxn_condition = rxn_condition_of(inhibition_actual)) |>
        dplyr::select(student_id, rxn_condition, Km_assigned = Km),
      by = c("student_id", "rxn_condition")
    ) |>
    dplyr::mutate(
      condition = dplyr::if_else(
        rxn_condition == "with_inhibitor",
        "inhibited",
        "uninhibited"
      )
    ) |>
    tidyr::pivot_wider(
      id_cols = c(student_id, rxn_substrate),
      names_from = condition,
      values_from = c(Km_assigned, Km, Vmax),
      names_glue = "{.value}_{condition}"
    ) |>
    dplyr::left_join(inhibition, by = "student_id") |>
    dplyr::select(
      student_id,
      rxn_substrate,
      inhibition_assigned,
      Km_assigned_uninhibited,
      Km_assigned_inhibited,
      Km_uninhibited,
      Vmax_uninhibited,
      Km_inhibited,
      Vmax_inhibited
    )

  key_file <- file.path(answers_dir, "answer_key.xlsx")
  writexl::write_xlsx(answer_key, key_file)
  if (verbose) message("Wrote answer key: ", key_file)

  invisible(TRUE)
}

# Internal plot and page builders ----------------------------------------

# Abs vs time: facet by condition; colour by [S]
plot_abs_vs_time <- function(df_long) {
  df_long |>
    dplyr::mutate(substrate_conc = factor(substrate_conc)) |>
    ggplot2::ggplot(ggplot2::aes(
      x = rxn_time,
      y = absorbance,
      colour = substrate_conc
    )) +
    ggplot2::geom_point() +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
    ggplot2::facet_wrap(~rxn_condition) +
    ggplot2::labs(
      x = "Reaction time (min)",
      y = "Absorbance (AU)",
      colour = "[S] (mM)"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

# MM: points for both conditions, with the fitted curve where the fit worked
plot_mm <- function(df_rate, df_est) {
  curves <- df_est |>
    dplyr::filter(!is.na(Km), !is.na(Vmax)) |>
    dplyr::reframe(
      substrate_conc = seq(0, max(df_rate$substrate_conc), length.out = 200),
      rate = Vmax * substrate_conc / (Km + substrate_conc),
      .by = rxn_condition
    )

  ggplot2::ggplot(
    df_rate,
    ggplot2::aes(x = substrate_conc, y = rate, colour = rxn_condition)
  ) +
    ggplot2::geom_point() +
    ggplot2::geom_line(data = curves) +
    ggplot2::labs(
      x = "Substrate concentration (mM)",
      y = expression("Reaction rate (" * Delta * "Abs/min)"),
      title = "Michaelis-Menten plot",
      colour = "Condition"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

# LB: least-squares line per condition on the reciprocals; x-axis extended to
# show every x-intercept (-1/Km)
plot_lb <- function(df_rate) {
  df_lb <- df_rate |>
    dplyr::filter(substrate_conc > 0, is.finite(rate), rate > 0) |>
    dplyr::mutate(x = 1 / substrate_conc, y = 1 / rate)

  if (nrow(df_lb) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::labs(title = "Lineweaver-Burk plot: insufficient data") +
        ggplot2::theme_minimal()
    )
  }

  fits <- df_lb |>
    dplyr::summarise(
      slope = stats::cov(x, y) / stats::var(x),
      intercept = mean(y) - slope * mean(x),
      .by = rxn_condition
    ) |>
    dplyr::mutate(x_intercept = -intercept / slope)

  xmin <- min(c(fits$x_intercept, 0), na.rm = TRUE)
  xmax <- max(df_lb$x)
  pad <- 0.1 * (xmax - xmin)
  ymax <- max(df_lb$y)

  ggplot2::ggplot(df_lb, ggplot2::aes(x = x, y = y, colour = rxn_condition)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
    ggplot2::geom_vline(xintercept = 0, colour = "grey50") +
    ggplot2::geom_abline(
      data = fits,
      ggplot2::aes(intercept = intercept, slope = slope, colour = rxn_condition)
    ) +
    ggplot2::geom_point() +
    ggplot2::coord_cartesian(
      xlim = c(xmin - pad, xmax + pad),
      ylim = c(-0.1 * ymax, 1.05 * ymax)
    ) +
    ggplot2::labs(
      x = "1 / [S] (1/mM)",
      y = expression("1 / rate (min/" * Delta * "Abs)"),
      title = "Lineweaver-Burk plot",
      colour = "Condition"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom") +
    ggpmisc::stat_poly_eq(ggplot2::aes(
      label = paste(
        ggplot2::after_stat(eq.label),
        ggplot2::after_stat(rr.label),
        sep = "*\", \"*"
      )
    ))
}

answer_page <- function(table1, table2, abs_vs_time_plot, mm_plot, lb_plot) {
  g1 <- gridExtra::tableGrob(table1, rows = NULL)
  g2 <- gridExtra::tableGrob(table2, rows = NULL)
  layout <- rbind(c(1, 2), c(3, 3), c(3, 3), c(4, 5), c(4, 5))
  gridExtra::grid.arrange(
    g1,
    g2,
    abs_vs_time_plot,
    mm_plot,
    lb_plot,
    layout_matrix = layout
  )
}

# One A4 page per row of `pages`
write_answer_pdf <- function(path, pages) {
  grDevices::pdf(path, width = 8.27, height = 11.69)
  on.exit(grDevices::dev.off(), add = TRUE)
  pages |>
    dplyr::select(table1, table2, abs_vs_time_plot, mm_plot, lb_plot) |>
    purrr::pwalk(answer_page)
}
