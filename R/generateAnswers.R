#' Generate answer PDFs from assignment Excel files
#'
#' Reads student assignment files, estimates rates and (optionally) Km/Vmax,
#' and renders per-student answer pages with:
#'  - Absorbance vs time (faceted by rxn_condition)
#'  - Michaelis-Menten (both conditions on one plot; optional nls fit)
#'  - Lineweaver-Burk (both conditions on one plot; fitted lm lines)
#'
#' @param run_timestamp Timestamp string (YYYY-MM-DD_HHMMSS) from assignReactions().
#' @param output_files One of "separate", "single", or "both". Default "single".
#' @param project_path Path to the top-level project folder (defaults to the
#'   path registered by [initialiseProject()], falling back to ".").
#' @param verbose Logical; show progress messages (default TRUE).
#' @return Invisibly TRUE. Also writes `answer_key.xlsx` to the answers folder:
#'   one row per student with the assigned inhibition type and Km, and the
#'   fitted Km and Vmax for both conditions (as shown on the answer sheets).
#' @export
generateAnswers <- function(
  run_timestamp,
  output_files = c("single", "separate", "both"),
  project_path = getOption("maudr.project_path", "."),
  verbose = TRUE
) {
  output_files <- match.arg(output_files)

  # --- Paths & metadata ------------------------------------------------------
  assignment_dir <- file.path(
    project_path,
    "output",
    "assignments_output",
    run_timestamp
  )
  answers_dir <- file.path(
    project_path,
    "output",
    "answers_output",
    run_timestamp
  )
  dir.create(answers_dir, recursive = TRUE, showWarnings = FALSE)

  meta_file <- file.path(assignment_dir, "setup_metadata.xlsx")
  if (!file.exists(meta_file)) {
    stop("No setup metadata found for timestamp: ", run_timestamp)
  }
  meta <- readxl::read_excel(meta_file)

  # Ensure assignment_file column exists
  if (!"assignment_file" %in% names(meta)) {
    meta <- meta |>
      dplyr::mutate(
        assignment_file = file.path(
          assignment_dir,
          paste0(student_id, "_data.xlsx")
        )
      )
  }

  # --- Read all student files (map_dfr) -------------------------------------
  # Each file has: student_id | rxn_substrate | rxn_condition | rxn_time | 0_mM ... 160_mM
  have_files <- meta |> dplyr::filter(file.exists(assignment_file))

  if (nrow(have_files) == 0) {
    stop("No assignment files found to read.")
  }

  student_raw <- purrr::map_df(
    unique(have_files$assignment_file),
    readxl::read_xlsx
  )

  # --- Long format for analysis ---------------------------------------------
  # Parse numeric substrate concentration from column names like "40_mM"
  long_dat <- student_raw |>
    tidyr::pivot_longer(
      cols = tidyselect::matches("^[0-9]+_mM$"),
      names_to = "substrate_label",
      values_to = "absorbance"
    ) |>
    dplyr::mutate(
      substrate_conc = readr::parse_number(substrate_label)
    ) |>
    dplyr::select(
      student_id,
      rxn_substrate,
      rxn_condition,
      rxn_time,
      substrate_conc,
      absorbance
    )

  # --- Estimate rates: slope of absorbance ~ time per (student, condition, [S]) ----
  # Keep 0 mM (rate ~ 0) for MM plotting points; exclude from LB fitting later.
  rate_dat <- long_dat |>
    dplyr::group_by(
      student_id,
      rxn_substrate,
      rxn_condition,
      substrate_conc
    ) |>
    dplyr::summarise(
      rate = {
        fit <- try(stats::lm(absorbance ~ rxn_time), silent = TRUE)
        if (inherits(fit, "try-error")) {
          NA_real_
        } else {
          unname(coef(fit)[["rxn_time"]])
        }
      },
      .groups = "drop"
    )

  # --- Michaelis-Menten fit per student + condition (fit_mm, bounded at 0) ---
  
  est_params <- rate_dat |>
    dplyr::group_by(student_id, rxn_substrate, rxn_condition) |>
    dplyr::summarise(
      fit_mm(dplyr::pick(substrate_conc, rate)),
      .groups = "drop"
    )

  # --- Plot builders ---------------------------------------------------------
  # Abs vs time: facet by condition; colour by [S]
  plotAbsVsTime <- function(df_long) {
    df_long |>
      dplyr::mutate(
        substrate_f = factor(
          substrate_conc,
          levels = sort(unique(substrate_conc))
        )
      ) |>
      ggplot2::ggplot(ggplot2::aes(
        x = rxn_time,
        y = absorbance,
        colour = substrate_f
      )) +
      ggplot2::geom_point() +
      ggplot2::geom_smooth(method = "lm", se = FALSE) +
      ggplot2::facet_wrap(~rxn_condition) +
      ggplot2::labs(
        x = "Reaction time (min)",
        y = "Absorbance (AU)",
        colour = "[S] (mM)"
      ) +
      ggplot2::theme_minimal() +
      theme(legend.position = "bottom")
  }

  # MM: points for both conditions on one plot (optional smooth from nls estimates if available)
  plotMM <- function(df_rate, df_est) {
    p <- ggplot2::ggplot(
      df_rate,
      ggplot2::aes(x = substrate_conc, y = rate, colour = rxn_condition)
    ) +
      ggplot2::geom_point() +
      ggplot2::labs(
        x = "Substrate concentration (mM)",
        y = expression("Reaction rate (" * Delta * "Abs/min)"),
        title = "Michaelis-Menten plot",
        colour = "Condition"
      ) +
      ggplot2::theme_minimal() +
      theme(legend.position = "bottom")

    # Optional curve: if both Vmax & Km exist, overlay a curve per condition
    add_curve <- function(p, Vmax, Km, cond, xs) {
      if (is.na(Vmax) || is.na(Km)) {
        return(p)
      }
      ys <- Vmax * xs / (Km + xs)
      p +
        ggplot2::geom_line(
          data = data.frame(
            substrate_conc = xs,
            rate = ys,
            rxn_condition = cond
          ),
          ggplot2::aes(x = substrate_conc, y = rate, colour = rxn_condition)
        )
    }

    # Try to add per-condition curves
    for (cond in unique(df_rate$rxn_condition)) {
      pars <- df_est |> dplyr::filter(rxn_condition == cond)
      if (nrow(pars) == 1) {
        xs <- seq(
          0,
          max(df_rate$substrate_conc, na.rm = TRUE),
          length.out = 200
        )
        p <- add_curve(p, pars$Vmax, pars$Km, cond, xs)
      }
    }
    p
  }

  # LB: lines per condition (lm on reciprocals), dynamic x-axis to include all x-intercepts
  plotLB <- function(df_rate) {
    df_pos <- df_rate |>
      dplyr::filter(substrate_conc > 0, is.finite(rate), rate > 0)
    if (nrow(df_pos) == 0) {
      return(
        ggplot2::ggplot() +
          ggplot2::labs(title = "Lineweaver-Burk plot: insufficient data") +
          ggplot2::theme_minimal()
      )
    }
    df_lb <- df_pos |>
      dplyr::mutate(x = 1 / substrate_conc, y = 1 / rate)

    # Fit lm per condition and compute x-intercepts (-a/b)
    fits <- df_lb |>
      dplyr::group_by(rxn_condition) |>
      dplyr::summarise(
        {
          model = tryCatch(coef(stats::lm(y ~ x)), error = \(e) NA_real_)
          tibble(
            intercept = model[1],
            slope = model[2],
            x_intercept = -intercept / slope
          )
        },
        .groups = "drop"
      )

    xmin <- min(fits$x_intercept, na.rm = TRUE)
    xmax <- max(df_lb$x, na.rm = TRUE)
    pad <- 0.1 * (xmax - xmin)
    xlim <- c(xmin - pad, xmax + pad)
    
    ymax <- max(df_lb$y, na.rm = TRUE)
    ylim <- c(-0.1 * ymax, ymax * 1.05)
    
    ggplot2::ggplot(df_lb, ggplot2::aes(x = x, y = y, colour = rxn_condition)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
      ggplot2::geom_vline(xintercept = 0, colour = "grey50") +
      ggplot2::geom_abline(
        data = fits,
        ggplot2::aes(
          intercept = intercept,
          slope = slope,
          colour = rxn_condition
        )
      ) +
      ggplot2::geom_point() +
      ggplot2::coord_cartesian(
        xlim = xlim,
        ylim = ylim
      ) +
      ggplot2::labs(
        x = "1 / [S] (1/mM)",
        y = expression("1 / rate (min/" * Delta * "Abs)"),
        title = "Lineweaver-Burk plot",
        colour = "Condition"
      ) +
      ggplot2::theme_minimal() +
      theme(legend.position = "bottom") +
      ggpmisc::stat_poly_eq(aes(
        label = paste(
          after_stat(eq.label),
          after_stat(rr.label),
          sep = "*\", \"*"
        )
      ))
  }

  # --- Build per-student objects (nest/map) ---------------------------------
  # Join rates + estimates back for convenience
  answers_tbl <- long_dat |>
    # one nest per student + substrate, containing BOTH conditions
    dplyr::group_by(student_id, rxn_substrate) |>
    tidyr::nest(data = -c(student_id, rxn_substrate)) |>

    # nest rates with BOTH conditions in the same tibble
    dplyr::left_join(
      rate_dat |>
        dplyr::group_by(student_id, rxn_substrate) |>
        tidyr::nest(rates = -c(student_id, rxn_substrate)),
      by = c("student_id", "rxn_substrate")
    ) |>

    # estimates remain per-condition, but nested under student+substrate
    dplyr::left_join(
      est_params |>
        dplyr::group_by(student_id, rxn_substrate) |>
        tidyr::nest(est = -c(student_id, rxn_substrate)),
      by = c("student_id", "rxn_substrate")
    ) |>

    # add inhibition info from metadata
    dplyr::left_join(
      meta |>
        dplyr::filter(inhibition_actual != "no_inhibition") |>
        dplyr::distinct(student_id, rxn_substrate, inhibition_actual),
      by = c("student_id", "rxn_substrate")
    ) |>

    dplyr::mutate(
      abs_vs_time_plot = purrr::map(data, plotAbsVsTime), # expects both conditions in `data`
      mm_plot = purrr::map2(rates, est, plotMM), # `rates` has both conds; `est` may have 0–2 rows
      lb_plot = purrr::map(rates, plotLB), # `rates` has both conds → OK
      table1 = purrr::pmap(
        list(student_id, rxn_substrate, inhibition_actual),
        function(student_id, rxn_substrate, inhibition_actual) {
          tibble::tibble(
            info = c("student", "substrate", "inhibition assigned"),
            value = c(student_id, rxn_substrate, inhibition_actual)
          )
        }
      ),
      table2 = purrr::map(
        est,
        ~ {
          if (is.null(.x) || nrow(.x) == 0) {
            tibble::tibble(rxn_condition = NA, Km = NA, Vmax = NA)
          } else {
            dplyr::select(.x, rxn_condition, Km, Vmax)
          }
        }
      )
    ) |>
    dplyr::ungroup()

  # Layout helper
  createAnswerPage <- function(table1, table2, p_abs, p_mm, p_lb) {
    g1 <- gridExtra::tableGrob(table1, rows = NULL)
    g2 <- gridExtra::tableGrob(table2, rows = NULL)
    layout <- rbind(c(1, 2), c(3, 3), c(3, 3), c(4, 5), c(4, 5))
    gridExtra::grid.arrange(g1, g2, p_abs, p_mm, p_lb, layout_matrix = layout)
  }

  # --- Write PDFs ------------------------------------------------------------
  if (output_files %in% c("separate", "both")) {
    answers_tbl |>
      dplyr::select(
        student_id,
        rxn_substrate,
        data,
        rates,
        est,
        abs_vs_time_plot,
        mm_plot,
        lb_plot,
        table1,
        table2
      ) |>
      purrr::pwalk(function(
        student_id,
        rxn_substrate,
        data,
        rates,
        est,
        abs_vs_time_plot,
        mm_plot,
        lb_plot,
        table1,
        table2
      ) {
        grDevices::pdf(
          file.path(answers_dir, paste0(student_id, "_answers.pdf")),
          width = 8.27,
          height = 11.69
        ) # A4 inches
        suppressWarnings(
          createAnswerPage(
            table1,
            table2,
            abs_vs_time_plot,
            mm_plot,
            lb_plot
          )
        )
        grDevices::dev.off()
        if (verbose) message("Wrote answers PDF for ", student_id)
      })
  }

  if (output_files %in% c("single", "both")) {
    pdf_all <- file.path(answers_dir, "answers_all_students.pdf")
    grDevices::pdf(pdf_all, width = 8.27, height = 11.69)
    purrr::pwalk(
      answers_tbl |>
        dplyr::select(table1, table2, abs_vs_time_plot, mm_plot, lb_plot),
      function(table1, table2, abs_vs_time_plot, mm_plot, lb_plot) {
        suppressWarnings(
          createAnswerPage(
            table1,
            table2,
            abs_vs_time_plot,
            mm_plot,
            lb_plot
          )
        )
      }
    )
    grDevices::dev.off()
    if (verbose) message("Wrote combined PDF: ", pdf_all)
  }

  # --- Answer key spreadsheet -----------------------------------------------
  assigned_km <- meta |>
    dplyr::mutate(
      condition = dplyr::if_else(
        inhibition_actual == "no_inhibition",
        "uninhibited",
        "inhibited"
      )
    ) |>
    dplyr::select(student_id, condition, Km) |>
    tidyr::pivot_wider(
      names_from = condition,
      values_from = Km,
      names_prefix = "Km_assigned_"
    )
  
  answer_key <- est_params |>
    dplyr::mutate(
      condition = dplyr::if_else(
        rxn_condition == "with_inhibitor",
        "inhibited",
        "uninhibited"
      )
    ) |>
    dplyr::select(student_id, rxn_substrate, condition, Km, Vmax) |>
    tidyr::pivot_wider(
      names_from = condition,
      values_from = c(Km, Vmax),
      names_glue = "{.value}_{condition}"
    )

  answer_key <- answer_key |>
    dplyr::left_join(
      meta |>
        dplyr::filter(inhibition_actual != "no_inhibition") |>
        dplyr::distinct(student_id, inhibition_assigned = inhibition_actual),
      by = "student_id"
    ) |>
    dplyr::left_join(
      assigned_km,
      by = "student_id"
    ) |>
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
