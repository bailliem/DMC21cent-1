#' Generate Analysis Results Dataset (ARD) for Safety Analysis
#'
#' This function creates an ARD-compliant data frame containing safety statistics
#' for adverse events. The ARD format follows pharmaverse conventions for
#' interoperable, tidy statistical results.
#'
#' @param adae Adverse Event dataset (ADaM format)
#' @param adsl Subject Level dataset (ADaM format)
#' @param by_var Character string specifying the treatment variable. Default is "TRT01A".
#' @param event_var Character string specifying the adverse event variable. Default is "AEDECOD".
#' @param include_ci Logical indicating whether to include confidence intervals. Default is TRUE.
#' @param conf_level Confidence level for intervals. Default is 0.95.
#' @param method Statistical method: "proportion" for simple proportions, "coxph" for
#'   time-to-event analysis with hazard ratios. Default is "proportion".
#'
#' @return A tibble in ARD format with columns:
#' \describe{
#'   \item{group1}{Treatment group variable name}
#'   \item{group1_level}{Treatment group level}
#'   \item{variable}{Analysis variable (adverse event term)}
#'   \item{variable_level}{Specific adverse event}
#'   \item{stat_name}{Name of the statistic}
#'   \item{stat_label}{Human-readable label for the statistic}
#'   \item{stat}{The statistical value}
#'   \item{stat_fmt}{Formatted statistical value}
#'   \item{context}{Analysis context identifier}
#' }
#'
#' @import dplyr
#' @importFrom tidyr pivot_wider pivot_longer nest unnest
#' @importFrom broom tidy
#' @importFrom survival coxph Surv
#' @importFrom stats prop.test p.adjust
#' @export
#'
#' @examples
#' \dontrun{
#' # Load data
#' load("data/adsl.rda")
#' load("data/adae.rda")
#'
#' # Generate ARD for adverse events
#' ard <- ard_safety(adae = adae, adsl = adsl)
#'
#' # View structure
#' print(ard)
#'
#' # Filter to specific statistics
#' ard %>% filter(stat_name == "risk_diff")
#' }
ard_safety <- function(adae,
                       adsl,
                       by_var = "TRT01A",
                       event_var = "AEDECOD",
                       include_ci = TRUE,
                       conf_level = 0.95,
                       method = "proportion") {

  # Validate inputs
  if (!by_var %in% names(adsl)) {
    stop(glue::glue("Variable '{by_var}' not found in adsl dataset"))
  }
  if (!event_var %in% names(adae)) {
    stop(glue::glue("Variable '{event_var}' not found in adae dataset"))
  }

  # Get treatment group denominators (Big N)
  big_n <- adsl %>%
    dplyr::filter(SAFFL == "Y") %>%
    dplyr::group_by(.data[[by_var]]) %>%
    dplyr::summarise(N = dplyr::n(), .groups = "drop")

  # Get unique treatment levels
  trt_levels <- unique(adsl[[by_var]])
  trt_levels <- trt_levels[!is.na(trt_levels)]

  # Identify reference group (placebo)
  ref_group <- trt_levels[grepl("placebo|pbo|control", tolower(trt_levels))]
  if (length(ref_group) == 0) {
    ref_group <- trt_levels[1]
  } else {
    ref_group <- ref_group[1]
  }
  trt_group <- setdiff(trt_levels, ref_group)

  if (method == "proportion") {
    ard <- .ard_proportion_method(adae, adsl, by_var, event_var, big_n,
                                   ref_group, trt_group, include_ci, conf_level)
  } else if (method == "coxph") {
    ard <- .ard_coxph_method(adae, adsl, by_var, event_var, big_n,
                              ref_group, trt_group, include_ci, conf_level)
  } else {
    stop("Method must be 'proportion' or 'coxph'")
  }

  # Add ARD class
  class(ard) <- c("ard_safety", "tbl_df", "tbl", "data.frame")

  return(ard)
}


#' Internal function for proportion-based ARD calculation
#' @keywords internal
.ard_proportion_method <- function(adae, adsl, by_var, event_var, big_n,
                                    ref_group, trt_group, include_ci, conf_level) {

  # Count events per treatment and event term
  event_counts <- adae %>%
    dplyr::group_by(.data[[by_var]], .data[[event_var]]) %>%
    dplyr::summarise(n_events = dplyr::n_distinct(USUBJID), .groups = "drop") %>%
    dplyr::rename(group1_level = !!by_var, variable_level = !!event_var)

  # Ensure all combinations exist
  all_events <- unique(event_counts$variable_level)
  all_trt <- unique(c(ref_group, trt_group))

  event_spine <- tidyr::expand_grid(
    group1_level = all_trt,
    variable_level = all_events
  )


  event_counts <- event_spine %>%
    dplyr::left_join(event_counts, by = c("group1_level", "variable_level")) %>%
    dplyr::mutate(n_events = dplyr::if_else(is.na(n_events), 0L, n_events))

  # Join with denominators
  event_counts <- event_counts %>%
    dplyr::left_join(big_n, by = c("group1_level" = by_var)) %>%
    dplyr::mutate(
      proportion = n_events / N,
      pct = proportion * 100
    )

  # Calculate comparative statistics
  comparative_stats <- event_counts %>%
    dplyr::group_by(variable_level) %>%
    dplyr::summarise(
      n_ref = n_events[group1_level == ref_group],
      N_ref = N[group1_level == ref_group],
      n_trt = n_events[group1_level == trt_group[1]],
      N_trt = N[group1_level == trt_group[1]],
      prop_ref = proportion[group1_level == ref_group],
      prop_trt = proportion[group1_level == trt_group[1]],
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      risk_diff = prop_trt - prop_ref,
      risk_ratio = dplyr::if_else(prop_ref > 0, prop_trt / prop_ref, NA_real_),
      odds_trt = prop_trt / (1 - prop_trt + 0.0001),
      odds_ref = prop_ref / (1 - prop_ref + 0.0001),
      odds_ratio = odds_trt / odds_ref,
      nnt = dplyr::if_else(risk_diff != 0, 1 / abs(risk_diff), NA_real_)
    )

  # Calculate confidence intervals if requested
  if (include_ci) {
    comparative_stats <- comparative_stats %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        ci_result = list(.calc_risk_diff_ci(n_trt, N_trt, n_ref, N_ref, conf_level))
      ) %>%
      dplyr::ungroup() %>%
      tidyr::unnest_wider(ci_result)
  }

  # Convert to long ARD format
  # First: treatment-specific statistics
  ard_by_trt <- event_counts %>%
    tidyr::pivot_longer(
      cols = c(n_events, N, proportion, pct),
      names_to = "stat_name",
      values_to = "stat"
    ) %>%
    dplyr::mutate(
      group1 = by_var,
      variable = event_var,
      stat_label = dplyr::case_when(
        stat_name == "n_events" ~ "n",
        stat_name == "N" ~ "N",
        stat_name == "proportion" ~ "Proportion",
        stat_name == "pct" ~ "Percentage",
        TRUE ~ stat_name
      ),
      stat_fmt = dplyr::case_when(
        stat_name %in% c("n_events", "N") ~ as.character(round(stat)),
        stat_name == "proportion" ~ sprintf("%.4f", stat),
        stat_name == "pct" ~ sprintf("%.1f%%", stat),
        TRUE ~ as.character(stat)
      ),
      context = "ard_safety"
    ) %>%
    dplyr::select(group1, group1_level, variable, variable_level,
                  stat_name, stat_label, stat, stat_fmt, context)

  # Second: comparative statistics
  comparative_long <- comparative_stats %>%
    dplyr::select(-c(n_ref, N_ref, n_trt, N_trt, prop_ref, prop_trt,
                     odds_trt, odds_ref)) %>%
    tidyr::pivot_longer(
      cols = -variable_level,
      names_to = "stat_name",
      values_to = "stat"
    ) %>%
    dplyr::mutate(
      group1 = by_var,
      group1_level = paste(trt_group[1], "vs.", ref_group),
      variable = event_var,
      stat_label = dplyr::case_when(
        stat_name == "risk_diff" ~ "Risk Difference",
        stat_name == "risk_ratio" ~ "Risk Ratio",
        stat_name == "odds_ratio" ~ "Odds Ratio",
        stat_name == "nnt" ~ "NNT/NNH",
        stat_name == "rd_lower" ~ "Risk Diff Lower CI",
        stat_name == "rd_upper" ~ "Risk Diff Upper CI",
        stat_name == "rd_pvalue" ~ "P-value",
        TRUE ~ stat_name
      ),
      stat_fmt = dplyr::case_when(
        stat_name == "risk_diff" ~ sprintf("%.3f", stat),
        stat_name == "risk_ratio" ~ sprintf("%.2f", stat),
        stat_name == "odds_ratio" ~ sprintf("%.2f", stat),
        stat_name == "nnt" ~ sprintf("%.1f", stat),
        stat_name %in% c("rd_lower", "rd_upper") ~ sprintf("%.3f", stat),
        stat_name == "rd_pvalue" ~ sprintf("%.4f", stat),
        TRUE ~ as.character(stat)
      ),
      context = "ard_safety_comparative"
    ) %>%
    dplyr::select(group1, group1_level, variable, variable_level,
                  stat_name, stat_label, stat, stat_fmt, context)

  # Combine
  ard <- dplyr::bind_rows(ard_by_trt, comparative_long)

  return(ard)
}


#' Internal function for Cox PH-based ARD calculation
#' @keywords internal
.ard_coxph_method <- function(adae, adsl, by_var, event_var, big_n,
                               ref_group, trt_group, include_ci, conf_level) {

  # Prepare time-to-event data
  pts_sub <- adae %>%
    dplyr::group_by(USUBJID, .data[[event_var]]) %>%
    dplyr::tally()

  pts_wide <- pts_sub %>%
    tidyr::pivot_wider(names_from = !!rlang::sym(event_var),
                       values_from = n, values_fill = 0)

  pts_long <- pts_wide %>%
    tidyr::pivot_longer(-USUBJID, names_to = event_var, values_to = "n")

  # Get censoring information
  cnsr <- adae %>%
    dplyr::filter(AOCCPFL == "Y") %>%
    dplyr::select(USUBJID, !!rlang::sym(event_var), TRTSDT, ASTDT) %>%
    dplyr::group_by(USUBJID, .data[[event_var]]) %>%
    dplyr::mutate(d = as.double(difftime(lubridate::ymd(ASTDT),
                                         lubridate::ymd(TRTSDT),
                                         units = "days")) + 1) %>%
    dplyr::ungroup()

  pts_cnsr <- pts_long %>%
    dplyr::left_join(cnsr, by = c("USUBJID", event_var))

  patients <- adsl %>%
    dplyr::select(USUBJID, TRTDUR, !!rlang::sym(by_var))

  pts_final <- pts_cnsr %>%
    dplyr::left_join(patients, by = "USUBJID") %>%
    dplyr::mutate(
      AVAL = dplyr::if_else(is.na(d), TRTDUR, d),
      CNSR = dplyr::if_else(n > 0, 1, 0)
    ) %>%
    dplyr::select(-c(TRTDUR, d, TRTSDT, ASTDT))

  # Fit Cox models and extract results
  hazard_results <- pts_final %>%
    tidyr::nest(data = -!!rlang::sym(event_var)) %>%
    dplyr::mutate(
      model = purrr::map(data, ~ {
        tryCatch(
          survival::coxph(survival::Surv(AVAL, CNSR) ~ .data[[by_var]], data = .),
          error = function(e) NULL
        )
      }),
      tidy_output = purrr::map(model, ~ {
        if (is.null(.)) return(NULL)
        tryCatch(
          broom::tidy(., conf.int = TRUE, conf.level = conf_level, exponentiate = TRUE),
          error = function(e) NULL
        )
      })
    ) %>%
    dplyr::filter(!purrr::map_lgl(tidy_output, is.null)) %>%
    tidyr::unnest(tidy_output) %>%
    dplyr::select(-c(data, model)) %>%
    dplyr::filter(term != "(Intercept)") %>%
    dplyr::mutate(
      adj_pvalue = stats::p.adjust(p.value, method = "fdr")
    )

  # Convert to ARD format
  ard <- hazard_results %>%
    dplyr::rename(variable_level = !!rlang::sym(event_var)) %>%
    tidyr::pivot_longer(
      cols = c(estimate, std.error, statistic, p.value, conf.low, conf.high, adj_pvalue),
      names_to = "stat_name",
      values_to = "stat"
    ) %>%
    dplyr::mutate(
      group1 = by_var,
      group1_level = paste(trt_group[1], "vs.", ref_group),
      variable = event_var,
      variable_level = stringr::str_to_title(variable_level),
      stat_name = dplyr::case_when(
        stat_name == "estimate" ~ "hazard_ratio",
        stat_name == "std.error" ~ "se_log_hr",
        stat_name == "statistic" ~ "z_statistic",
        stat_name == "p.value" ~ "p_value",
        stat_name == "conf.low" ~ "hr_lower",
        stat_name == "conf.high" ~ "hr_upper",
        stat_name == "adj_pvalue" ~ "adj_p_value",
        TRUE ~ stat_name
      ),
      stat_label = dplyr::case_when(
        stat_name == "hazard_ratio" ~ "Hazard Ratio",
        stat_name == "se_log_hr" ~ "SE (log HR)",
        stat_name == "z_statistic" ~ "Z Statistic",
        stat_name == "p_value" ~ "P-value",
        stat_name == "hr_lower" ~ paste0(conf_level * 100, "% CI Lower"),
        stat_name == "hr_upper" ~ paste0(conf_level * 100, "% CI Upper"),
        stat_name == "adj_p_value" ~ "FDR Adjusted P-value",
        TRUE ~ stat_name
      ),
      stat_fmt = dplyr::case_when(
        stat_name == "hazard_ratio" ~ sprintf("%.2f", stat),
        stat_name %in% c("hr_lower", "hr_upper") ~ sprintf("%.2f", stat),
        stat_name %in% c("p_value", "adj_p_value") ~ sprintf("%.4f", stat),
        TRUE ~ sprintf("%.3f", stat)
      ),
      context = "ard_safety_coxph"
    ) %>%
    dplyr::select(group1, group1_level, variable, variable_level,
                  stat_name, stat_label, stat, stat_fmt, context) %>%
    dplyr::select(-term)

  return(ard)
}


#' Internal function to calculate risk difference confidence interval
#' @keywords internal
.calc_risk_diff_ci <- function(n_trt, N_trt, n_ref, N_ref, conf_level) {

  # Handle edge cases

if (N_trt == 0 || N_ref == 0) {
    return(list(rd_lower = NA_real_, rd_upper = NA_real_, rd_pvalue = NA_real_))
  }

  p1 <- n_trt / N_trt
  p2 <- n_ref / N_ref
  rd <- p1 - p2

  # Newcombe-Wilson method for CI
  z <- stats::qnorm(1 - (1 - conf_level) / 2)

  # Wilson score intervals for each proportion
  wilson_ci <- function(x, n) {
    p <- x / n
    denom <- 1 + z^2 / n
    center <- (p + z^2 / (2 * n)) / denom
    margin <- (z / denom) * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
    c(lower = center - margin, upper = center + margin)
  }

  ci1 <- wilson_ci(n_trt, N_trt)
  ci2 <- wilson_ci(n_ref, N_ref)

  # Newcombe method
  rd_lower <- rd - sqrt((p1 - ci1["lower"])^2 + (ci2["upper"] - p2)^2)
  rd_upper <- rd + sqrt((ci1["upper"] - p1)^2 + (p2 - ci2["lower"])^2)

  # P-value from chi-square test (with continuity correction)
  pvalue <- tryCatch({
    if (n_trt + n_ref == 0 || n_trt + n_ref == N_trt + N_ref) {
      1.0
    } else {
      stats::prop.test(c(n_trt, n_ref), c(N_trt, N_ref))$p.value
    }
  }, error = function(e) NA_real_)

  list(
    rd_lower = unname(rd_lower),
    rd_upper = unname(rd_upper),
    rd_pvalue = pvalue
  )
}


#' Print method for ARD safety objects
#' @param x An ard_safety object
#' @param ... Additional arguments
#' @export
print.ard_safety <- function(x, ...) {
  cat("Analysis Results Dataset (ARD) for Safety\n")
  cat("------------------------------------------\n")
  n_events <- length(unique(x$variable_level))
  n_stats <- length(unique(x$stat_name))
  contexts <- unique(x$context)
  cat(sprintf("Events: %d unique terms\n", n_events))
  cat(sprintf("Statistics: %d types\n", n_stats))
  cat(sprintf("Context: %s\n", paste(contexts, collapse = ", ")))
  cat("\n")
  NextMethod()
}
