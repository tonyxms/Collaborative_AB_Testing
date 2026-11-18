#!/usr/bin/env Rscript
# Figures 5 and 6: fixed saved designs and 100 paired response replications.
args <- commandArgs(trailingOnly = TRUE)
usage <- paste(
  'Usage: Rscript --vanilla experiments/section5_l2/run_simulation.R [options]',
  '  --parameters FILE    Default: inputs/section5_l2/parameters.rds',
  '  --design-dir DIR     Default: inputs/section5_l2',
  '  --output-dir DIR     Default: output/section5_l2',
  '  --mode MODE          both, fixed, or fresh_matched (default: both)',
  '  --cases NAMES        Comma-separated cases (default: all four)',
  '  --replications N     First N saved response draws (default: 100)',
  sep = '\n'
)
if ('--help' %in% args) {
  cat(usage, '\n')
  quit(status = 0L)
}
script <- normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE)))
project <- dirname(dirname(dirname(script)))
opts <- list(
  parameters = file.path(project, 'inputs/section5_l2/parameters.rds'),
  design_dir = file.path(project, 'inputs/section5_l2'),
  output_dir = file.path(project, 'output/section5_l2'),
  mode = 'both', cases = 'experiment,rand20,rand50,rand100', replications = 100L
)
argument_names <- c('--parameters', '--design-dir', '--output-dir', '--mode', '--cases', '--replications')
i <- 1L
while (i <= length(args)) {
  argument <- args[[i]]
  if (!argument %in% argument_names || i == length(args)) {
    stop('Unknown or incomplete argument: ', argument, '\n', usage)
  }
  i <- i + 1L
  opts[[gsub('-', '_', sub('^--', '', argument))]] <- args[[i]]
  i <- i + 1L
}

Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1)
# Supplies the simulator functions, case_settings, and method_suffixes.
source(file.path(project, 'simulator/response_simulator.R'))
params <- readRDS(opts$parameters)
validate_parameters(params)
cases <- strsplit(opts$cases, ',', fixed = TRUE)[[1]]
n_replications <- as.integer(opts$replications)
stopifnot(length(cases) > 0L, all(cases %in% names(case_settings)), !anyDuplicated(cases))
stopifnot(opts$mode %in% c('both', 'fixed', 'fresh_matched'))
stopifnot(
  n_replications == as.numeric(opts$replications),
  n_replications >= 1L, n_replications <= params$B
)
modes <- if (opts$mode == 'both') c('fixed', 'fresh_matched') else opts$mode

prepared <- list()
for (case in cases) {
  n_extra_covariates <- unname(case_settings[case])
  tag <- if (n_extra_covariates == 0L) '' else paste0('_', case)
  designs <- components <- list()
  for (method in names(method_suffixes)) {
    name <- paste0('design_bias_mse_experiment', tag, method_suffixes[method], '.txt')
    designs[[method]] <- read_design(file.path(opts$design_dir, name), params, n_extra_covariates)
    components[[method]] <- mean_components(designs[[method]], params, n_extra_covariates)
  }
  # Methods must differ only in allocation, preserving paired subjects and covariates.
  reference <- designs[[1]][, setdiff(names(designs[[1]]), 'x'), drop = FALSE]
  stopifnot(all(vapply(designs, function(design) {
    identical(design[, names(reference), drop = FALSE], reference)
  }, logical(1))))
  prepared[[case]] <- list(data = designs, components = components)
}

out <- normalizePath(opts$output_dir, mustWork = FALSE)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
path <- file.path(out, 'replication_metrics.csv')
if (file.exists(path)) stop('Output already exists: ', path)
first <- TRUE
failed <- warned <- 0L
for (mode in modes) {
  for (case in cases) {
    n_extra_covariates <- unname(case_settings[case])
    prepared_case <- prepared[[case]]
    for (replication in seq_len(n_replications)) {
      rows <- list()
      for (method in names(method_suffixes)) {
        design <- prepared_case$data[[method]]
        design$generated_response <- simulate_response(
          prepared_case$components[[method]], params, replication, mode
        )
        rows[[method]] <- fit_response(
          design, params, n_extra_covariates, mode, case, replication, method
        )
      }
      rows <- do.call(rbind, rows)
      failed <- failed + sum(!is.finite(rows$l2))
      warned <- warned + sum(rows$fit_status == 'warning')
      write.table(
        rows, path, sep = ',', row.names = FALSE, col.names = first,
        append = !first, na = 'NA', qmethod = 'double'
      )
      first <- FALSE
    }
  }
}
n_records <- length(modes) * length(cases) * n_replications * length(method_suffixes)
cat('Saved', n_records, 'fit records;', failed, 'failed;', warned, 'warnings. File:', path, '\n')
if (n_replications != params$B || length(cases) != length(case_settings) || length(modes) != 2L) {
  cat('Diagnostic subset; not the complete 4,000-fit study.\n')
}
# Finish all requested replications, then signal that the table contains failed fits.
if (failed > 0L) quit(status = 2L)
