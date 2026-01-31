#' Convert ARD to gt Table
#'
#' Creates a publication-ready gt table from an ARD object for professional
#' safety reporting.
#'
#' @param ard An ARD object created by \code{ard_safety()}
#' @param n_events Number of events to display (default 20)
#' @param order_by How to order: "risk_diff", "pvalue", "n_events"
#' @param title Table title
#' @param subtitle Table subtitle
#' @param source_note Footer/source note
#' @param show_ci Logical, include confidence intervals (default TRUE)
#'
#' @return A gt table object
#' @export
#'
#' @examples
#' \dontrun{
#' ard <- ard_safety(adae, adsl)
#' ard_to_gt(ard, n_events = 15, title = "Adverse Events Summary")
#' }
ard_to_gt <- function(ard,
                      n_events = 20,
                      order_by = "risk_diff",
                      title = "Adverse Events Summary",
                      subtitle = "Safety Analysis Set",
                      source_note = NULL,
                      show_ci = TRUE) {

 if (!requireNamespace("gt", quietly = TRUE)) {
    stop("Package 'gt' is required. Install with: install.packages('gt')")
  }

  # Prepare data for table
  table_data <- .prepare_ard_table_data(ard, n_events, order_by, show_ci)

  # Create gt table
  tbl <- gt::gt(table_data) %>%
    gt::tab_header(
      title = title,
      subtitle = subtitle
    ) %>%
    gt::tab_spanner(
      label = "Treatment",
      columns = c("trt_n", "trt_pct")
    ) %>%
    gt::tab_spanner(
      label = "Placebo",
      columns = c("pbo_n", "pbo_pct")
    ) %>%
    gt::cols_label(
      ae_term = "Adverse Event",
      trt_n = "n",
      trt_pct = "%",
      pbo_n = "n",
      pbo_pct = "%",
      risk_diff = "Risk Diff",
      ci = "95% CI",
      pvalue = "P-value"
    ) %>%
    gt::fmt_number(
      columns = c("trt_pct", "pbo_pct"),
      decimals = 1
    ) %>%
    gt::fmt_number(
      columns = "risk_diff",
      decimals = 3
    ) %>%
    gt::fmt_number(
      columns = "pvalue",
      decimals = 4
    ) %>%
    gt::tab_style(
      style = gt::cell_text(weight = "bold"),
      locations = gt::cells_column_labels()
    ) %>%
    gt::tab_style(
      style = gt::cell_fill(color = "#f8f9fa"),
      locations = gt::cells_body(rows = seq(1, nrow(table_data), 2))
    ) %>%
    gt::cols_align(
      align = "center",
      columns = c("trt_n", "trt_pct", "pbo_n", "pbo_pct", "risk_diff", "ci", "pvalue")
    ) %>%
    gt::cols_align(
      align = "left",
      columns = "ae_term"
    )

  if (!show_ci) {
    tbl <- tbl %>% gt::cols_hide(columns = "ci")
  }

  if (!is.null(source_note)) {
    tbl <- tbl %>% gt::tab_source_note(source_note = source_note)
  }

  # Add footnote about risk difference interpretation
tbl <- tbl %>%
    gt::tab_footnote(
      footnote = "Positive risk difference indicates higher incidence in treatment group",
      locations = gt::cells_column_labels(columns = "risk_diff")
    )

  return(tbl)
}


#' Create gtsummary-style Table from ARD
#'
#' Creates a professional adverse event table using gtsummary conventions.
#'
#' @param ard An ARD object created by \code{ard_safety()}
#' @param n_events Number of events to display
#' @param order_by Ordering variable
#' @param statistic Format string for statistics (default "{n} ({p}%)")
#'
#' @return A gtsummary tbl_summary-like object (as gt table)
#' @export
#'
#' @examples
#' \dontrun{
#' ard <- ard_safety(adae, adsl)
#' ard_to_gtsummary(ard)
#' }
ard_to_gtsummary <- function(ard,
                             n_events = 20,
                             order_by = "risk_diff",
                             statistic = "{n} ({p}%)") {

  if (!requireNamespace("gt", quietly = TRUE)) {
    stop("Package 'gt' is required. Install with: install.packages('gt')")
  }

  # Prepare data
  table_data <- .prepare_ard_gtsummary_data(ard, n_events, order_by, statistic)

  # Get treatment levels
  trt_levels <- unique(table_data$Treatment)

  # Pivot to wide format
  wide_data <- table_data %>%
    tidyr::pivot_wider(
      names_from = Treatment,
      values_from = stat_display,
      id_cols = c(ae_term, risk_diff_display)
    )

  # Create gt table with gtsummary styling
  tbl <- gt::gt(wide_data) %>%
    gt::tab_header(
      title = gt::md("**Table 1. Adverse Events**"),
      subtitle = "Safety Analysis Set"
    ) %>%
    gt::cols_label(
      ae_term = gt::md("**Characteristic**"),
      risk_diff_display = gt::md("**Difference (95% CI)**")
    ) %>%
    gt::tab_style(
      style = list(
        gt::cell_borders(sides = "bottom", color = "#D3D3D3", weight = gt::px(1))
      ),
      locations = gt::cells_body()
    ) %>%
    gt::tab_style(
      style = gt::cell_text(weight = "bold"),
      locations = gt::cells_column_labels()
    ) %>%
    gt::cols_align(align = "center", columns = -ae_term) %>%
    gt::cols_align(align = "left", columns = "ae_term") %>%
    gt::tab_footnote(
      footnote = gt::md("n (%); CI = Confidence Interval"),
      locations = gt::cells_column_labels(columns = 1)
    )

  # Bold treatment column headers
  for (trt in trt_levels) {
    tbl <- tbl %>%
      gt::cols_label(!!rlang::sym(trt) := gt::md(paste0("**", trt, "**")))
  }

  return(tbl)
}


#' Convert ARD to cards-compatible Format
#'
#' Transforms the ARD into a format compatible with the pharmaverse cards package
#' for integration with broader clinical trial reporting workflows.
#'
#' @param ard An ARD object created by \code{ard_safety()}
#'
#' @return A tibble in cards-compatible ARD format with columns:
#' \describe{
#'   \item{group1}{Primary grouping variable}
#'   \item{group1_level}{Level of primary grouping}
#'   \item{variable}{Analysis variable}
#'   \item{variable_level}{Level of analysis variable}
#'   \item{stat_name}{Name of statistic}
#'   \item{stat_label}{Label for statistic}
#'   \item{stat}{Statistical value}
#'   \item{fmt_fn}{Formatting function (as list column)}
#'   \item{warning}{Any warnings}
#'   \item{error}{Any errors}
#' }
#' @export
#'
#' @examples
#' \dontrun{
#' ard <- ard_safety(adae, adsl)
#' cards_ard <- ard_to_cards(ard)
#' }
ard_to_cards <- function(ard) {

  # Transform to cards-compatible format
  cards_ard <- ard %>%
    dplyr::mutate(
      # Add formatting functions based on stat type
      fmt_fn = purrr::map(stat_name, function(x) {
        if (x %in% c("n_events", "N")) {
          function(x) as.character(round(x))
        } else if (x %in% c("proportion", "risk_diff")) {
          function(x) sprintf("%.3f", x)
        } else if (x == "pct") {
          function(x) sprintf("%.1f", x)
        } else if (x %in% c("p_value", "rd_pvalue", "adj_p_value")) {
          function(x) {
            if (is.na(x)) return(NA_character_)
            if (x < 0.001) return("<0.001")
            sprintf("%.3f", x)
          }
        } else if (x %in% c("hazard_ratio", "risk_ratio", "odds_ratio")) {
          function(x) sprintf("%.2f", x)
        } else {
          function(x) as.character(x)
        }
      }),
      warning = list(NULL),
      error = list(NULL)
    ) %>%
    dplyr::select(
      group1, group1_level, variable, variable_level,
      stat_name, stat_label, stat, fmt_fn, warning, error
    )

  # Add cards class
  class(cards_ard) <- c("card", "tbl_df", "tbl", "data.frame")

  return(cards_ard)
}


#' Create Safety Summary using cards/gtsummary Pattern
#'
#' High-level function that creates a complete safety summary following
#' the gtsummary/cards workflow pattern.
#'
#' @param adae Adverse Event dataset
#' @param adsl Subject Level dataset
#' @param by Treatment variable (default "TRT01A")
#' @param n_events Number of events to display
#' @param output Output type: "gt", "kable", "data.frame", "cards"
#' @param include_hr Include hazard ratios from Cox regression
#'
#' @return Formatted table or data frame
#' @export
#'
#' @examples
#' \dontrun{
#' tbl_ae_summary(adae, adsl, output = "gt")
#' }
tbl_ae_summary <- function(adae,
                           adsl,
                           by = "TRT01A",
                           n_events = 20,
                           output = "gt",
                           include_hr = FALSE) {

  # Generate ARD
  ard <- ard_safety(
    adae = adae,
    adsl = adsl,
    by_var = by,
    method = "proportion"
  )

  # Optionally add hazard ratios
  if (include_hr) {
    ard_hr <- ard_safety(
      adae = adae,
      adsl = adsl,
      by_var = by,
      method = "coxph"
    )
    ard <- dplyr::bind_rows(ard, ard_hr)
  }

  # Generate output
  if (output == "gt") {
    return(ard_to_gt(ard, n_events = n_events))
  } else if (output == "gtsummary") {
    return(ard_to_gtsummary(ard, n_events = n_events))
  } else if (output == "cards") {
    return(ard_to_cards(ard))
  } else if (output == "kable") {
    return(ard_table(ard, n_events = n_events, format = "kable"))
  } else {
    return(ard_table(ard, n_events = n_events, format = "data.frame"))
  }
}


#' Internal: Prepare ARD data for gt table
#' @keywords internal
.prepare_ard_table_data <- function(ard, n_events, order_by, show_ci) {

  # Get treatment-specific counts
  trt_data <- ard %>%
    dplyr::filter(context == "ard_safety") %>%
    dplyr::select(group1_level, variable_level, stat_name, stat) %>%
    dplyr::filter(stat_name %in% c("n_events", "pct")) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat)

  # Identify treatment groups
  grp_levels <- unique(trt_data$group1_level)
  pbo_level <- grp_levels[grepl("placebo|pbo", tolower(grp_levels))]
  if (length(pbo_level) == 0) pbo_level <- grp_levels[1]
  trt_level <- setdiff(grp_levels, pbo_level)[1]

  # Separate treatment and placebo
  trt_only <- trt_data %>%
    dplyr::filter(group1_level == trt_level) %>%
    dplyr::rename(trt_n = n_events, trt_pct = pct) %>%
    dplyr::select(-group1_level)

  pbo_only <- trt_data %>%
    dplyr::filter(group1_level == pbo_level) %>%
    dplyr::rename(pbo_n = n_events, pbo_pct = pct) %>%
    dplyr::select(-group1_level)

  # Get comparative statistics
  comp_data <- ard %>%
    dplyr::filter(context == "ard_safety_comparative") %>%
    dplyr::select(variable_level, stat_name, stat) %>%
    dplyr::filter(stat_name %in% c("risk_diff", "rd_lower", "rd_upper", "rd_pvalue")) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat)

  # Join all data
  table_data <- trt_only %>%
    dplyr::left_join(pbo_only, by = "variable_level") %>%
    dplyr::left_join(comp_data, by = "variable_level") %>%
    dplyr::filter(!is.na(risk_diff)) %>%
    dplyr::mutate(
      ae_term = stringr::str_to_title(as.character(variable_level)),
      ci = sprintf("(%.3f, %.3f)", rd_lower, rd_upper),
      pvalue = rd_pvalue
    )

  # Order and limit
  if (order_by == "risk_diff") {
    table_data <- table_data %>% dplyr::arrange(dplyr::desc(abs(risk_diff)))
  } else if (order_by == "pvalue") {
    table_data <- table_data %>% dplyr::arrange(pvalue)
  }

  table_data <- table_data %>%
    dplyr::slice_head(n = n_events) %>%
    dplyr::select(ae_term, trt_n, trt_pct, pbo_n, pbo_pct, risk_diff, ci, pvalue)

  return(table_data)
}


#' Internal: Prepare ARD data for gtsummary-style table
#' @keywords internal
.prepare_ard_gtsummary_data <- function(ard, n_events, order_by, statistic) {

  # Get treatment-specific data
  trt_data <- ard %>%
    dplyr::filter(context == "ard_safety") %>%
    dplyr::select(group1_level, variable_level, stat_name, stat) %>%
    dplyr::filter(stat_name %in% c("n_events", "pct")) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat) %>%
    dplyr::rename(n = n_events, p = pct)

  # Get comparative data
  comp_data <- ard %>%
    dplyr::filter(context == "ard_safety_comparative") %>%
    dplyr::select(variable_level, stat_name, stat) %>%
    dplyr::filter(stat_name %in% c("risk_diff", "rd_lower", "rd_upper")) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat)

  # Join and format
  table_data <- trt_data %>%
    dplyr::left_join(comp_data, by = "variable_level") %>%
    dplyr::filter(!is.na(risk_diff)) %>%
    dplyr::mutate(
      ae_term = stringr::str_to_title(as.character(variable_level)),
      stat_display = glue::glue(statistic),
      risk_diff_display = sprintf("%.3f (%.3f, %.3f)", risk_diff, rd_lower, rd_upper),
      Treatment = group1_level
    )

  # Order and limit
  if (order_by == "risk_diff") {
    top_events <- table_data %>%
      dplyr::distinct(variable_level, risk_diff) %>%
      dplyr::arrange(dplyr::desc(abs(risk_diff))) %>%
      dplyr::slice_head(n = n_events) %>%
      dplyr::pull(variable_level)
  } else {
    top_events <- table_data %>%
      dplyr::distinct(variable_level) %>%
      dplyr::slice_head(n = n_events) %>%
      dplyr::pull(variable_level)
  }

  table_data <- table_data %>%
    dplyr::filter(variable_level %in% top_events) %>%
    dplyr::select(ae_term, Treatment, stat_display, risk_diff_display)

  return(table_data)
}
