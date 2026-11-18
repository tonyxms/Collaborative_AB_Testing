# Continuous-response simulator for Section 5; calibration is performed separately.
case_settings <- c(experiment = 0L, rand20 = 20L, rand50 = 50L, rand100 = 100L)
method_suffixes <- c(
  'GREED-BP' = '', 'GREED-SDP' = '_sdp', 'SDR' = '_sdr',
  'RAND' = '_random', 'PB' = '_random_pb'
)
base_covariates <- c(
  'avg_prior_percent_completion', 'avg_prior_percent_correct', 'Male', 'Unknown'
)
fixed_formula <- ~ problem_set * x + problem_set * avg_prior_percent_completion +
  problem_set * avg_prior_percent_correct + problem_set * Male + problem_set * Unknown

row_key <- function(design) {
  paste(design$User_ID, design$problem_set, sep = ':')
}

validate_parameters <- function(params) {
  # The response study uses 100 saved draws with unit error and effect scales.
  stopifnot(params$B == 100L, params$sigma == 1, params$theta == 1)
  stopifnot(
    length(params$problem_levels) == 3L,
    length(params$truth) == length(params$problem_levels),
    !anyNA(params$subject_levels), !anyDuplicated(params$subject_levels),
    identical(names(params$fixed_u), params$subject_levels),
    !anyNA(params$noise_keys), !anyDuplicated(params$noise_keys),
    identical(dim(params$noise), c(length(params$noise_keys), params$B)),
    identical(dim(params$matched_u), c(length(params$subject_levels), params$B))
  )
  stopifnot(all(is.finite(c(
    params$fixed_coefficients, params$truth, params$fixed_u,
    params$noise, params$matched_u
  ))))
}

read_design <- function(path, params, n_extra_covariates) {
  design <- read.delim(path)
  extra_names <- if (n_extra_covariates) paste0('c', seq_len(n_extra_covariates))
  expected <- c('User_ID', 'problem_set', 'x', base_covariates, extra_names)
  stopifnot(
    identical(names(design), expected),
    all(design$x %in% c(-1, 1)),
    !anyDuplicated(row_key(design)),
    setequal(row_key(design), params$noise_keys)
  )
  design$problem_set <- factor(design$problem_set, levels = params$problem_levels)
  design$User_ID <- factor(design$User_ID, levels = params$subject_levels)
  stopifnot(!anyNA(design))
  stopifnot(all(is.finite(as.matrix(design[, c('x', base_covariates, extra_names)]))))
  design
}

mean_components <- function(design, params, n_extra_covariates) {
  model_matrix <- model.matrix(
    fixed_formula, design, contrasts.arg = list(problem_set = 'contr.treatment')
  )
  stopifnot(identical(colnames(model_matrix), names(params$fixed_coefficients)))
  eta0 <- as.vector(model_matrix %*% params$fixed_coefficients)
  eta1 <- eta0 + unname(params$fixed_u[as.character(design$User_ID)])
  extra <- if (n_extra_covariates) {
    rowSums(as.matrix(design[, paste0('c', seq_len(n_extra_covariates)), drop = FALSE]))
  } else {
    rep(0, nrow(design))
  }
  # Retain the arithmetic order used by the saved predictor-based simulation.
  list(
    fixed = eta0 + (eta1 - eta0) * 1 + extra,
    population = eta0 + extra,
    noise_index = match(row_key(design), params$noise_keys),
    subject_index = match(as.character(design$User_ID), params$subject_levels)
  )
}

simulate_response <- function(component, params, replication, mode) {
  mu <- if (mode == 'fixed') {
    component$fixed
  } else {
    component$population + params$matched_u[component$subject_index, replication]
  }
  mu + params$noise[component$noise_index, replication]
}

analysis_formula <- function(n_extra_covariates) {
  terms <- c(
    '(1|User_ID)', 'problem_set*x', 'problem_set*avg_prior_percent_completion',
    'problem_set*avg_prior_percent_correct', 'problem_set*Male', 'problem_set*Unknown'
  )
  if (n_extra_covariates) {
    terms <- c(terms, paste0('problem_set*c', seq_len(n_extra_covariates)))
  }
  as.formula(paste('generated_response ~', paste(terms, collapse = ' + ')))
}

extract_x_effects <- function(beta, levels) {
  # The fixed formula uses these interaction names; missing coefficients yield NA.
  interactions <- paste0('problem_set', levels[-1], ':x')
  unname(c(beta['x'], beta['x'] + beta[interactions]))
}

fit_response <- function(design, params, n_extra_covariates, mode, setting, replication, method) {
  warnings <- messages <- character()
  error <- ''
  # Keep a record for each attempted fit, including failures and convergence warnings.
  fit <- tryCatch(
    withCallingHandlers(
      lme4::lmer(
        analysis_formula(n_extra_covariates), data = design, REML = FALSE,
        control = lme4::lmerControl(optimizer = 'bobyqa', optCtrl = list(maxfun = 1e5))
      ),
      warning = function(e) {
        warnings <<- c(warnings, conditionMessage(e))
        invokeRestart('muffleWarning')
      },
      message = function(e) {
        messages <<- c(messages, conditionMessage(e))
        invokeRestart('muffleMessage')
      }
    ),
    error = function(e) {
      error <<- conditionMessage(e)
      NULL
    }
  )
  estimates <- if (is.null(fit)) {
    rep(NA_real_, length(params$problem_levels))
  } else {
    extract_x_effects(lme4::fixef(fit), params$problem_levels)
  }
  usable <- all(is.finite(estimates))
  convergence <- if (is.null(fit)) '' else paste(fit@optinfo$conv$lme4$messages, collapse = ' | ')
  optimizer_code <- if (is.null(fit)) NA_integer_ else as.integer(fit@optinfo$conv$opt)
  if (!is.null(fit) && lme4::isSingular(fit)) messages <- c(messages, 'Singular fit')

  status <- if (is.null(fit)) {
    'error'
  } else if (!usable) {
    'coefficient_missing'
  } else if (nzchar(convergence) || any(optimizer_code != 0) || length(warnings)) {
    'warning'
  } else {
    'ok'
  }
  l2 <- if (usable) sqrt(sum((estimates - params$truth)^2)) else NA_real_
  detail <- unique(c(
    convergence, warnings, messages, error,
    if (any(optimizer_code != 0, na.rm = TRUE)) paste('Optimizer code', optimizer_code)
  ))
  data.frame(
    mode = mode, setting = setting, omega = n_extra_covariates, rep = replication,
    method = method, l2 = l2, fit_status = status,
    message = paste(detail[nzchar(detail)], collapse = ' | '), row.names = NULL
  )
}
