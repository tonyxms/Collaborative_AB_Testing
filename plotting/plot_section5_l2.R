#!/usr/bin/env Rscript
# Figures 5 and 6 use the same saved y-axis scale for both response scenarios.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(gridExtra)
})

# Called by reproduce_figures.py with the input CSV and output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript plot_section5_l2.R INPUT.csv OUTPUT_DIR", call. = FALSE)
}
input_path <- args[[1L]]
output_dir <- args[[2L]]
results <- read_csv(input_path, show_col_types = FALSE)
axis_limits <- c("0" = 0.4, "20" = 0.4, "50" = 0.4, "100" = 0.55)
methods <- c("RAND", "PB", "SDR", "GREED-SDP", "GREED-BP")
omega_values <- c(0, 20, 50, 100)
stopifnot(all(c("mode", "omega", "method", "rep", "l2", "fit_status") %in% names(results)))
counts <- count(results, mode, omega, method)
# Forty distinct groups, each with all 100 replication numbers.
stopifnot(
  nrow(counts) == 40L, all(counts$n == 100L),
  !anyDuplicated(results[c("mode", "omega", "method", "rep")]),
  all(results$rep %in% seq_len(100L)),
  setequal(results$mode, c("fixed", "fresh_matched")),
  setequal(results$omega, omega_values), setequal(results$method, methods),
  all(results$fit_status %in% c("ok", "warning")),
  all(is.finite(results$l2)), all(results$l2 >= 0)
)
palette <- c(
  RAND = "#F8766D", PB = "#A3A500", SDR = "#00BF7D",
  "GREED-SDP" = "#00B0F6", "GREED-BP" = "#E76BF3"
)
method_labels <- c("RAND", "PB", "SDR", "GREED\nSDP", "GREED\nBP")
figure_files <- c(fixed = "case_l2_A_tau_su", fresh_matched = "case_l2_B_tau_su")
make_panel <- function(mode_name, omega_value, tag) {
  panel_data <- results %>%
    filter(mode == mode_name, omega == omega_value) %>%
    mutate(method = factor(method, levels = methods))
  upper_limit <- unname(axis_limits[as.character(omega_value)])
  if (any(panel_data$l2 > upper_limit)) {
    stop("Values exceed the saved y-axis: ", mode_name, ", omega=", omega_value)
  }

  ggplot(panel_data, aes(method, l2, fill = method)) +
    geom_boxplot(outlier.alpha = 0.35, outlier.size = 1, linewidth = 0.4) +
    scale_x_discrete(labels = method_labels, drop = FALSE) +
    scale_fill_manual(values = palette, drop = FALSE) +
    scale_y_continuous(
      limits = c(0, upper_limit), breaks = seq(0, upper_limit, 0.1),
      expand = expansion(mult = c(0.015, 0.025))
    ) +
    labs(x = "Method", y = expression(L[2] ~ "error"), tag = tag) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "none",
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      axis.title = element_text(size = 11), axis.text = element_text(size = 9, colour = "grey15"),
      plot.title = element_blank(), plot.tag = element_text(size = 11, face = "bold"),
      plot.tag.position = "topleft", plot.margin = margin(3, 6, 3, 3)
    )
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
pdf(file = NULL, width = 6.5, height = 4.8, useDingbats = FALSE)
for (mode_name in names(figure_files)) {
  panels <- lapply(seq_along(omega_values), function(k) {
    make_panel(mode_name, omega_values[k], paste0("(", letters[k], ")"))
  })
  ggsave(
    file.path(output_dir, paste0(figure_files[mode_name], ".pdf")),
    arrangeGrob(grobs = panels, ncol = 2),
    width = 6.5, height = 4.8, device = pdf, useDingbats = FALSE
  )
}
invisible(dev.off())
cat("Created Figures 5 and 6.\n")
