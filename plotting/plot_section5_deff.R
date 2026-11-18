#!/usr/bin/env Rscript
# Figure 4 and the supplementary D-efficiency figure from saved results.
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(gridExtra)
})

# Called by reproduce_figures.py with the input CSV and output directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript plot_section5_deff.R INPUT.csv OUTPUT_DIR", call. = FALSE)
}
input_path <- args[[1L]]
output_dir <- args[[2L]]
results <- read_csv(input_path, show_col_types = FALSE)
cases <- c(
  "No covariates added", "20 covariates (rand)",
  "50 covariates (rand)", "100 covariates (rand)"
)
method_levels <- c("random", "random_pb", "sdr", "sdp", "bp", "original")
method_labels <- c("RAND", "PB", "SDR", "GREED-SDP", "GREED-BP", "ORIGINAL")
palette <- c(random = "#F8766D", random_pb = "#7CAE00", sdr = "#00BFC4", sdp = "#C77CFF")

keys <- c("sigma", "tau", "case", "method")
stopifnot(all(c(keys, "run", "d_efficiency") %in% names(results)))
plot_data <- results %>%
  filter(case %in% cases) %>%
  mutate(position = match(method, method_levels))
stopifnot(
  !anyDuplicated(plot_data[c(keys, "run")]),
  all(plot_data$method %in% method_levels),
  setequal(plot_data$sigma, c(0.1, 1)),
  setequal(plot_data$tau, c(0.1, 1, 10)),
  all(is.finite(plot_data$d_efficiency)),
  all(plot_data$d_efficiency > 0)
)
# Every panel has 30 draws per randomized method and one BP/ORIGINAL value.
counts <- plot_data %>% count(sigma, tau, case, method)
stopifnot(
  nrow(counts) == 144L,
  all(counts$n == ifelse(counts$method %in% method_levels[1:4], 30L, 1L))
)

make_panel <- function(sigma_value, tau_value, case_name, panel_label) {
  panel_data <- plot_data %>%
    filter(sigma == sigma_value, tau == tau_value, case == case_name)
  deterministic <- filter(panel_data, method %in% c("bp", "original"))

  ggplot() +
    geom_boxplot(
      data = filter(panel_data, method %in% names(palette)),
      aes(position, d_efficiency, group = method, fill = method),
      width = 0.6, colour = "grey35", linewidth = 0.35,
      outlier.alpha = 0.35, outlier.size = 0.8
    ) +
    geom_segment(
      data = deterministic,
      aes(x = position - 0.24, xend = position + 0.24,
          y = d_efficiency, yend = d_efficiency),
      linewidth = 0.45, colour = "grey25", lineend = "butt"
    ) +
    scale_x_continuous(breaks = 1:6, labels = method_labels, limits = c(0.5, 6.5)) +
    scale_y_continuous(
      breaks = function(limits) pretty(limits, 5),
      labels = function(x) format(x, trim = TRUE, scientific = FALSE)
    ) +
    scale_fill_manual(values = palette) +
    labs(x = "Method", y = "D-efficiency", tag = paste0("(", panel_label, ")")) +
    theme_minimal(base_size = 5.5) +
    theme(
      legend.position = "none",
      panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
      axis.title = element_text(size = 5.5),
      axis.text.y = element_text(size = 5.5, colour = "grey15"),
      axis.text.x = element_text(size = 5, colour = "grey15", angle = 45, hjust = 1, vjust = 1),
      plot.title = element_blank(), plot.tag = element_text(size = 6.5, face = "bold"),
      plot.tag.position = "topleft", plot.margin = margin(2, 3, 2, 3)
    )
}

figure_plots <- list()
for (sigma_value in c(1, 0.1)) {
  panels <- list()
  panel_index <- 0L
  for (case_name in cases) {
    for (tau_value in c(0.1, 1, 10)) {
      panel_index <- panel_index + 1L
      panels[[panel_index]] <- make_panel(
        sigma_value, tau_value, case_name, letters[[panel_index]]
      )
    }
  }
  filename <- if (sigma_value == 1) {
    "d_efficiency_sigma_1_combined.pdf"
  } else {
    "d_efficiency_sigma_01_combined.pdf"
  }
  figure_plots[[filename]] <- panels
}

output_paths <- file.path(output_dir, names(figure_plots))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# The null device prevents an unintended Rplots.pdf during grob layout.
pdf(file = NULL, width = 6.5, height = 7.15, useDingbats = FALSE)
for (filename in names(figure_plots)) {
  grob <- arrangeGrob(grobs = figure_plots[[filename]], ncol = 3)
  ggsave(
    file.path(output_dir, filename), grob,
    width = 6.5, height = 7.15, device = pdf, useDingbats = FALSE
  )
}
invisible(dev.off())
cat(paste(output_paths, collapse = "\n"), "\n")
