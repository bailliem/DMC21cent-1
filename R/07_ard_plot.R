#' Create Visualizations from Analysis Results Dataset (ARD)
#'
#' This function generates professional safety visualizations from ARD objects,
#' including forest plots, risk difference plots, and butterfly plots.
#'
#' @param ard An ARD object created by \code{ard_safety()}
#' @param kind Type of plot: "forest_rd" for risk difference forest plot,
#'   "forest_hr" for hazard ratio forest plot, "butterfly" for butterfly plot,
#'   "dotplot" for dot plot comparison. Default is "forest_rd".
#' @param filter_events Optional character vector of event names to include.
#'   If NULL, shows top events by absolute risk difference.
#' @param n_events Number of events to display (default 15). Ignored if
#'   filter_events is specified.
#' @param order_by How to order events: "risk_diff", "risk_ratio", "pvalue",
#'   "n_events". Default is "risk_diff".
#' @param descending Logical, order descending? Default is TRUE.
#' @param show_ci Logical, show confidence intervals? Default is TRUE.
#' @param title Main plot title
#' @param subtitle Plot subtitle
#' @param caption Plot caption
#' @param base_size Base font size for the theme
#' @param color_palette Named vector of colors for treatment groups
#'
#' @return A ggplot2 object
#' @import ggplot2
#' @export
#'
#' @examples
#' \dontrun{
#' # Generate ARD
#' ard <- ard_safety(adae, adsl, method = "proportion")
#'
#' # Forest plot of risk differences
#' ard_plot(ard, kind = "forest_rd",
#'          title = "Adverse Event Risk Differences",
#'          subtitle = "Treatment vs. Placebo")
#'
#' # Butterfly plot
#' ard_plot(ard, kind = "butterfly")
#' }
ard_plot <- function(ard,
                     kind = "forest_rd",
                     filter_events = NULL,
                     n_events = 15,
                     order_by = "risk_diff",
                     descending = TRUE,
                     show_ci = TRUE,
                     title = "",
                     subtitle = "",
                     caption = "",
                     base_size = 12,
                     color_palette = NULL) {

  # Validate ARD structure
  required_cols <- c("group1_level", "variable_level", "stat_name", "stat")
  if (!all(required_cols %in% names(ard))) {
    stop("Invalid ARD structure. Required columns: ", paste(required_cols, collapse = ", "))
  }

  # Default color palette
  if (is.null(color_palette)) {
    color_palette <- c("Treatment" = "#0073C2", "Placebo" = "#868686",
                       "Xanomeline High Dose" = "#0073C2", "Placebo" = "#868686")
  }

  # Dispatch to appropriate plotting function
  plot_out <- switch(
    kind,
    "forest_rd" = .plot_forest_rd(ard, filter_events, n_events, order_by,
                                   descending, show_ci, title, subtitle,
                                   caption, base_size),
    "forest_hr" = .plot_forest_hr(ard, filter_events, n_events, order_by,
                                   descending, show_ci, title, subtitle,
                                   caption, base_size),
    "butterfly" = .plot_butterfly(ard, filter_events, n_events, order_by,
                                   descending, title, subtitle, caption,
                                   base_size, color_palette),
    "dotplot" = .plot_dotplot(ard, filter_events, n_events, order_by,
                               descending, title, subtitle, caption,
                               base_size, color_palette),
    stop("Unknown plot kind: ", kind, ". Use 'forest_rd', 'forest_hr', 'butterfly', or 'dotplot'")
  )

  return(plot_out)
}


#' Internal: Forest plot for risk differences
#' @keywords internal
.plot_forest_rd <- function(ard, filter_events, n_events, order_by,
                             descending, show_ci, title, subtitle,
                             caption, base_size) {

  # Filter to comparative statistics
  ard_comp <- ard %>%
    dplyr::filter(context == "ard_safety_comparative")

  # Pivot to wide format for plotting
  plot_data <- ard_comp %>%
    dplyr::select(variable_level, stat_name, stat) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat) %>%
    dplyr::filter(!is.na(risk_diff))

  # Filter events
  if (!is.null(filter_events)) {
    plot_data <- plot_data %>%
      dplyr::filter(variable_level %in% filter_events)
  } else {
    # Select top N by ordering variable
    order_var <- if (order_by %in% names(plot_data)) order_by else "risk_diff"
    plot_data <- plot_data %>%
      dplyr::arrange(dplyr::desc(abs(.data[[order_var]]))) %>%
      dplyr::slice_head(n = n_events)
  }

  # Reorder factor for plotting
  if (order_by %in% names(plot_data)) {
    if (descending) {
      plot_data <- plot_data %>%
        dplyr::mutate(variable_level = forcats::fct_reorder(variable_level, .data[[order_by]]))
    } else {
      plot_data <- plot_data %>%
        dplyr::mutate(variable_level = forcats::fct_reorder(variable_level, -.data[[order_by]]))
    }
  }

  # Format for title case
  plot_data <- plot_data %>%
    dplyr::mutate(variable_level = stringr::str_to_title(as.character(variable_level)))

  # Recreate factor after str_to_title
  plot_data <- plot_data %>%
    dplyr::mutate(variable_level = forcats::fct_reorder(variable_level, risk_diff))

  # Create plot
  p <- ggplot(plot_data, aes(x = risk_diff, y = variable_level)) +
    geom_vline(xintercept = 0, color = "grey50", linetype = "solid", linewidth = 0.5) +
    geom_point(size = 3, color = "#0073C2")

  if (show_ci && "rd_lower" %in% names(plot_data) && "rd_upper" %in% names(plot_data)) {
    p <- p + geom_errorbarh(aes(xmin = rd_lower, xmax = rd_upper),
                             height = 0.2, color = "#0073C2", linewidth = 0.7)
  }

  p <- p +
    scale_x_continuous(
      labels = scales::percent_format(accuracy = 1),
      breaks = scales::pretty_breaks(n = 7)
    ) +
    labs(
      x = "Risk Difference (Treatment - Placebo)",
      y = NULL,
      title = if (title == "") "Adverse Event Risk Differences" else title,
      subtitle = subtitle,
      caption = if (caption == "") "Error bars represent 95% confidence intervals" else caption
    ) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(color = "black", hjust = 1),
      axis.text.x = element_text(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.subtitle = element_text(color = "grey40"),
      plot.caption = element_text(color = "grey50", hjust = 0)
    ) +
    annotate("text", x = min(plot_data$risk_diff, na.rm = TRUE) - 0.02,
             y = 0.5, label = "Favors Treatment", hjust = 1,
             size = 3, color = "grey50", fontface = "italic") +
    annotate("text", x = max(plot_data$risk_diff, na.rm = TRUE) + 0.02,
             y = 0.5, label = "Favors Placebo", hjust = 0,
             size = 3, color = "grey50", fontface = "italic")

  return(p)
}


#' Internal: Forest plot for hazard ratios
#' @keywords internal
.plot_forest_hr <- function(ard, filter_events, n_events, order_by,
                             descending, show_ci, title, subtitle,
                             caption, base_size) {

  # Filter to Cox PH results
  ard_hr <- ard %>%
    dplyr::filter(context == "ard_safety_coxph")

  if (nrow(ard_hr) == 0) {
    stop("No hazard ratio data found. Did you use method='coxph' in ard_safety()?")
  }

  # Pivot to wide format
  plot_data <- ard_hr %>%
    dplyr::select(variable_level, stat_name, stat) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = stat) %>%
    dplyr::filter(!is.na(hazard_ratio))

  # Filter events
  if (!is.null(filter_events)) {
    plot_data <- plot_data %>%
      dplyr::filter(variable_level %in% filter_events)
  } else {
    # Filter by p-value threshold and select top N
    plot_data <- plot_data %>%
      dplyr::arrange(p_value) %>%
      dplyr::slice_head(n = n_events)
  }

  # Reorder for plotting
  plot_data <- plot_data %>%
    dplyr::mutate(variable_level = forcats::fct_reorder(variable_level, hazard_ratio))

  # Create plot
  p <- ggplot(plot_data, aes(x = hazard_ratio, y = variable_level)) +
    geom_vline(xintercept = 1, color = "grey50", linetype = "solid", linewidth = 0.5) +
    geom_point(size = 3, color = "#E64B35")

  if (show_ci && "hr_lower" %in% names(plot_data) && "hr_upper" %in% names(plot_data)) {
    p <- p + geom_errorbarh(aes(xmin = hr_lower, xmax = hr_upper),
                             height = 0.2, color = "#E64B35", linewidth = 0.7)
  }

  p <- p +
    scale_x_continuous(
      trans = "log",
      breaks = c(0.25, 0.5, 1, 2, 4, 8),
      labels = c("0.25", "0.5", "1", "2", "4", "8")
    ) +
    labs(
      x = "Hazard Ratio (Treatment vs. Placebo)",
      y = NULL,
      title = if (title == "") "Adverse Event Hazard Ratios" else title,
      subtitle = subtitle,
      caption = if (caption == "") "From Cox proportional hazards regression. Error bars represent 95% CI." else caption
    ) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(color = "black", hjust = 1),
      axis.text.x = element_text(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.subtitle = element_text(color = "grey40"),
      plot.caption = element_text(color = "grey50", hjust = 0)
    ) +
    annotate("text", x = 0.3, y = 0.5, label = "Favors Treatment", hjust = 0.5,
             size = 3, color = "grey50", fontface = "italic") +
    annotate("text", x = 3, y = 0.5, label = "Favors Placebo", hjust = 0.5,
             size = 3, color = "grey50", fontface = "italic")

  return(p)
}


#' Internal: Butterfly plot
#' @keywords internal
.plot_butterfly <- function(ard, filter_events, n_events, order_by,
                             descending, title, subtitle, caption,
                             base_size, color_palette) {

  # Filter to treatment-specific proportions
  ard_trt <- ard %>%
    dplyr::filter(context == "ard_safety", stat_name == "pct") %>%
    dplyr::select(group1_level, variable_level, stat)

  # Get comparative stats for ordering
  ard_comp <- ard %>%
    dplyr::filter(context == "ard_safety_comparative", stat_name == "risk_diff") %>%
    dplyr::select(variable_level, risk_diff = stat)

  # Join and prepare
  plot_data <- ard_trt %>%
    dplyr::left_join(ard_comp, by = "variable_level")

  # Identify treatment and placebo
  trt_levels <- unique(plot_data$group1_level)
  placebo_level <- trt_levels[grepl("placebo|pbo", tolower(trt_levels))]
  if (length(placebo_level) == 0) placebo_level <- trt_levels[1]
  trt_level <- setdiff(trt_levels, placebo_level)[1]

  # Pivot wider
  plot_data_wide <- plot_data %>%
    tidyr::pivot_wider(names_from = group1_level, values_from = stat) %>%
    dplyr::filter(!is.na(risk_diff))

  # Filter and order
  if (is.null(filter_events)) {
    plot_data_wide <- plot_data_wide %>%
      dplyr::arrange(dplyr::desc(abs(risk_diff))) %>%
      dplyr::slice_head(n = n_events)
  } else {
    plot_data_wide <- plot_data_wide %>%
      dplyr::filter(variable_level %in% filter_events)
  }

  # Format variable names
  plot_data_wide <- plot_data_wide %>%
    dplyr::mutate(variable_level = stringr::str_to_title(as.character(variable_level)),
                  variable_level = forcats::fct_reorder(variable_level, risk_diff))

  # Reshape for butterfly
  plot_data_long <- plot_data_wide %>%
    tidyr::pivot_longer(
      cols = c(!!rlang::sym(placebo_level), !!rlang::sym(trt_level)),
      names_to = "Treatment",
      values_to = "Percentage"
    ) %>%
    dplyr::mutate(
      Percentage = dplyr::if_else(Treatment == placebo_level, -Percentage, Percentage)
    )

  # Create butterfly plot
  p <- ggplot(plot_data_long, aes(x = Percentage, y = variable_level, fill = Treatment)) +
    geom_col(width = 0.7, alpha = 0.85) +
    geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
    scale_x_continuous(
      labels = function(x) paste0(abs(x), "%"),
      breaks = scales::pretty_breaks(n = 8)
    ) +
    scale_fill_manual(values = color_palette) +
    labs(
      x = "Incidence (%)",
      y = NULL,
      fill = "Treatment",
      title = if (title == "") "Adverse Event Incidence by Treatment" else title,
      subtitle = subtitle,
      caption = caption
    ) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(color = "black"),
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )

  return(p)
}


#' Internal: Dot plot comparison
#' @keywords internal
.plot_dotplot <- function(ard, filter_events, n_events, order_by,
                           descending, title, subtitle, caption,
                           base_size, color_palette) {

  # Filter to treatment-specific proportions
  ard_trt <- ard %>%
    dplyr::filter(context == "ard_safety", stat_name == "proportion") %>%
    dplyr::select(group1_level, variable_level, proportion = stat)

  # Get comparative stats for ordering
  ard_comp <- ard %>%
    dplyr::filter(context == "ard_safety_comparative", stat_name == "risk_diff") %>%
    dplyr::select(variable_level, risk_diff = stat)

  plot_data <- ard_trt %>%
    dplyr::left_join(ard_comp, by = "variable_level") %>%
    dplyr::filter(!is.na(risk_diff))

  # Filter events
  if (is.null(filter_events)) {
    top_events <- plot_data %>%
      dplyr::distinct(variable_level, risk_diff) %>%
      dplyr::arrange(dplyr::desc(abs(risk_diff))) %>%
      dplyr::slice_head(n = n_events) %>%
      dplyr::pull(variable_level)
    plot_data <- plot_data %>%
      dplyr::filter(variable_level %in% top_events)
  } else {
    plot_data <- plot_data %>%
      dplyr::filter(variable_level %in% filter_events)
  }

  # Format and order
  plot_data <- plot_data %>%
    dplyr::mutate(
      variable_level = stringr::str_to_title(as.character(variable_level)),
      variable_level = forcats::fct_reorder(variable_level, risk_diff)
    )

  # Create connected dot plot
  p <- ggplot(plot_data, aes(x = proportion, y = variable_level)) +
    geom_line(aes(group = variable_level), color = "grey60", linewidth = 1.2, alpha = 0.5) +
    geom_point(aes(color = group1_level), size = 4, alpha = 0.9) +
    scale_x_continuous(
      labels = scales::percent_format(accuracy = 1),
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.1))
    ) +
    scale_color_manual(values = color_palette) +
    labs(
      x = "Incidence",
      y = NULL,
      color = "Treatment",
      title = if (title == "") "Adverse Event Incidence Comparison" else title,
      subtitle = subtitle,
      caption = caption
    ) +
    theme_minimal(base_size = base_size) +
    theme(
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      axis.text.y = element_text(color = "black"),
      plot.title = element_text(face = "bold")
    )

  return(p)
}


#' Create an ARD Summary Table
#'
#' Generates a formatted summary table from an ARD object suitable for
#' inclusion in safety reports.
#'
#' @param ard An ARD object created by \code{ard_safety()}
#' @param n_events Number of events to display (default 20)
#' @param order_by How to order: "risk_diff", "pvalue", "n_events"
#' @param format Output format: "kable" for kableExtra table, "gt" for gt table,
#'   "data.frame" for raw data frame
#'
#' @return A formatted table object
#' @export
#'
#' @examples
#' \dontrun{
#' ard <- ard_safety(adae, adsl)
#' ard_table(ard, n_events = 15)
#' }
ard_table <- function(ard, n_events = 20, order_by = "risk_diff", format = "kable") {

  # Get treatment-specific data
  trt_data <- ard %>%
    dplyr::filter(context == "ard_safety") %>%
    dplyr::select(group1_level, variable_level, stat_name, stat_fmt) %>%
    dplyr::filter(stat_name %in% c("n_events", "pct")) %>%
    tidyr::pivot_wider(names_from = c(group1_level, stat_name),
                       values_from = stat_fmt)

  # Get comparative data
  comp_data <- ard %>%
    dplyr::filter(context == "ard_safety_comparative") %>%
    dplyr::select(variable_level, stat_name, stat, stat_fmt) %>%
    dplyr::filter(stat_name %in% c("risk_diff", "rd_lower", "rd_upper", "rd_pvalue")) %>%
    tidyr::pivot_wider(names_from = stat_name, values_from = c(stat, stat_fmt))

  # Join data
  table_data <- trt_data %>%
    dplyr::left_join(comp_data, by = "variable_level") %>%
    dplyr::filter(!is.na(stat_risk_diff))

  # Order and select top N
  if (order_by == "risk_diff") {
    table_data <- table_data %>%
      dplyr::arrange(dplyr::desc(abs(stat_risk_diff)))
  } else if (order_by == "pvalue") {
    table_data <- table_data %>%
      dplyr::arrange(stat_rd_pvalue)
  }

  table_data <- table_data %>%
    dplyr::slice_head(n = n_events)

  # Format for display
  display_data <- table_data %>%
    dplyr::mutate(
      variable_level = stringr::str_to_title(as.character(variable_level)),
      `Risk Diff (95% CI)` = sprintf("%s (%s, %s)",
                                      stat_fmt_risk_diff,
                                      stat_fmt_rd_lower,
                                      stat_fmt_rd_upper),
      `P-value` = stat_fmt_rd_pvalue
    ) %>%
    dplyr::select(
      `Adverse Event` = variable_level,
      dplyr::matches("_n_events$"),
      dplyr::matches("_pct$"),
      `Risk Diff (95% CI)`,
      `P-value`
    )

  # Rename treatment columns
  names(display_data) <- gsub("_n_events", " n", names(display_data))
  names(display_data) <- gsub("_pct", " (%)", names(display_data))

  if (format == "data.frame") {
    return(display_data)
  }

  if (format == "kable") {
    tbl <- kableExtra::kbl(display_data, align = c("l", rep("c", ncol(display_data) - 1))) %>%
      kableExtra::kable_styling(
        bootstrap_options = c("striped", "hover", "condensed"),
        full_width = FALSE,
        font_size = 12
      ) %>%
      kableExtra::add_header_above(c(" " = 1, "Treatment" = 2, "Placebo" = 2, " " = 2))

    return(tbl)
  }

  return(display_data)
}
