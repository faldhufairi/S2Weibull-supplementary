# =============================================================================
# S2-WEIBULL (S2W) SURVIVAL ANALYSIS — THREE APPLICATION DATASETS
#
# Datasets:
#   1. Allograft         (KMsurv::allograft)
#   2. Acute bone cancer (DataSetsUni::data_acutebcancer)
#   3. Leukemia AML      (spBayesSurv::LeukSurv)
#
# Model:
#   z = (x / theta)^k
#   H(x) = z + lambda * z / (1 + z)^2
#
# Parameter constraints:
#   k > 0
#   0 <= lambda <= 27
#   theta > 0
#
# Parameter order throughout: (k, lambda, theta)
# Weibull is nested at lambda = 0.
# Event indicator: d = 1 (event), d = 0 (right-censored).
# =============================================================================


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_packages <- c(
  "survival",
  "KMsurv",
  "DataSetsUni",
  "spBayesSurv",
  "ggplot2",
  "patchwork"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

suppressPackageStartupMessages({
  library(survival)
  library(KMsurv)
  library(DataSetsUni)
  library(spBayesSurv)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)


# -----------------------------------------------------------------------------
# 2. GENERAL NUMERICAL UTILITIES
# -----------------------------------------------------------------------------

safe_objective <- function(value, penalty = 1e100) {
  if (length(value) != 1L || !is.finite(value)) {
    return(penalty)
  }
  value
}

log1mexp <- function(u) {
  if (any(u > 0, na.rm = TRUE)) {
    return(rep(NA_real_, length(u)))
  }
  ans <- numeric(length(u))
  cutoff <- -log(2)
  i1 <- u < cutoff
  i2 <- !i1
  ans[i1] <- log1p(-exp(u[i1]))
  ans[i2] <- log(-expm1(u[i2]))
  ans[u == 0] <- -Inf
  ans
}

multi_start_optim <- function(fn, starts, lower, upper, maxit = 5000L) {
  fits <- vector("list", length(starts))
  
  for (i in seq_along(starts)) {
    start <- as.numeric(starts[[i]])
    if (length(start) != length(lower) || any(!is.finite(start))) {
      next
    }
    start <- pmax(start, lower)
    start <- pmin(start, upper)
    
    fits[[i]] <- tryCatch(
      optim(
        par = start,
        fn = fn,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(maxit = maxit, factr = 1e7)
      ),
      error = function(e) NULL
    )
  }
  
  fits <- Filter(
    function(z) !is.null(z) && length(z$value) == 1L && is.finite(z$value),
    fits
  )
  
  if (length(fits) == 0L) return(NULL)
  
  converged <- vapply(fits, function(z) z$convergence == 0L, logical(1))
  if (any(converged)) fits <- fits[converged]
  
  values <- vapply(fits, function(z) z$value, numeric(1))
  fits[[which.min(values)]]
}

make_fit_object <- function(par, logLik, convergence, boundary = FALSE, valid = TRUE) {
  convergence <- as.integer(convergence)
  list(
    par = par,
    logLik = as.numeric(logLik),
    convergence = convergence,
    boundary = isTRUE(boundary),
    valid = isTRUE(valid),
    converged = !is.na(convergence) && convergence == 0L
  )
}


# -----------------------------------------------------------------------------
# 3. S2-WEIBULL MODEL
# -----------------------------------------------------------------------------

LAMBDA_MAX_S2W <- 27

H_S2W <- function(x, k, lambda, theta) {
  if (any(!is.finite(c(k, lambda, theta))) ||
      k <= 0 || theta <= 0 ||
      lambda < 0 || lambda > LAMBDA_MAX_S2W) {
    return(rep(NA_real_, length(x)))
  }
  z <- (x / theta)^k
  z + lambda * z / (1 + z)^2
}

h_S2W <- function(x, k, lambda, theta) {
  if (any(!is.finite(c(k, lambda, theta))) ||
      k <= 0 || theta <= 0 ||
      lambda < 0 || lambda > LAMBDA_MAX_S2W) {
    return(rep(NA_real_, length(x)))
  }
  z <- (x / theta)^k
  hazard_factor <- 1 + lambda * (1 - z) / (1 + z)^3
  (k / x) * z * hazard_factor
}

S_S2W <- function(x, k, lambda, theta) {
  exp(-H_S2W(x, k, lambda, theta))
}

F_S2W <- function(x, k, lambda, theta) {
  -expm1(-H_S2W(x, k, lambda, theta))
}

f_S2W <- function(x, k, lambda, theta) {
  h_S2W(x, k, lambda, theta) * S_S2W(x, k, lambda, theta)
}

make_nll_S2W <- function(x, d) {
  force(x)
  force(d)
  
  function(p) {
    if (length(p) != 3L || any(!is.finite(p))) return(1e100)
    
    k <- exp(p[1])
    lambda <- p[2]
    theta <- exp(p[3])
    
    if (!is.finite(k) || !is.finite(theta) ||
        k <= 0 || theta <= 0 ||
        lambda < 0 || lambda > LAMBDA_MAX_S2W) {
      return(1e100)
    }
    
    z <- (x / theta)^k
    H <- z + lambda * z / (1 + z)^2
    hazard_factor <- 1 + lambda * (1 - z) / (1 + z)^3
    
    if (any(hazard_factor[d == 1] <= 0)) return(1e100)
    if (any(!is.finite(H)) || any(H < 0)) return(1e100)
    
    log_h_event <- log(k) - log(x[d == 1]) + log(z[d == 1]) + log(hazard_factor[d == 1])
    logLik <- sum(log_h_event) - sum(H)
    if (!is.finite(logLik)) return(1e100)
    
    -logLik
  }
}

fit_S2W <- function(x, d) {
  prepared <- prepare_survival_data(
    x = x, d = d, label = "S2W fitting", require_event = TRUE, min_n = 3L
  )
  x <- prepared$x
  d <- prepared$d
  
  xmax <- max(x)
  median_x <- median(x)
  
  lower <- c(log(0.02), 0, log(xmax * 1e-5))
  upper <- c(log(20), LAMBDA_MAX_S2W, log(xmax * 1e5))
  
  k_starts <- c(0.5, 1, 2)
  lambda_starts <- c(0.01, 5, 15, 26.9)
  starts <- list()
  
  for (kk in k_starts) {
    for (ll in lambda_starts) {
      objective_theta <- function(log_theta) {
        theta <- exp(log_theta)
        z <- (median_x / theta)^kk
        z + ll * z / (1 + z)^2 - log(2)
      }
      root <- tryCatch(
        uniroot(objective_theta, interval = c(log(xmax * 1e-5), log(xmax * 1e5)))$root,
        error = function(e) NA_real_
      )
      theta0 <- if (is.finite(root)) exp(root) else median_x / (log(2)^(1 / kk))
      starts[[length(starts) + 1L]] <- c(log(kk), ll, log(theta0))
    }
  }
  
  fit <- multi_start_optim(
    fn = make_nll_S2W(x, d),
    starts = starts,
    lower = lower,
    upper = upper,
    maxit = 5000L
  )
  
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(k = NA_real_, lambda = NA_real_, theta = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  
  k_hat <- exp(fit$par[1])
  lambda_hat <- fit$par[2]
  theta_hat <- exp(fit$par[3])
  boundary <- (abs(lambda_hat) < 1e-6 || abs(lambda_hat - LAMBDA_MAX_S2W) < 1e-6)
  
  make_fit_object(
    par = c(k = k_hat, lambda = lambda_hat, theta = theta_hat),
    logLik = -fit$value,
    convergence = fit$convergence,
    boundary = boundary,
    valid = is.finite(fit$value)
  )
}


# -----------------------------------------------------------------------------
# 4. EXPONENTIATED WEIBULL MODEL
# -----------------------------------------------------------------------------

F_EW <- function(x, shape, scale, alpha) {
  if (any(!is.finite(c(shape, scale, alpha))) || shape <= 0 || scale <= 0 || alpha <= 0) {
    return(rep(NA_real_, length(x)))
  }
  q <- -expm1(-(x / scale)^shape)
  q^alpha
}

S_EW <- function(x, shape, scale, alpha) {
  if (any(!is.finite(c(shape, scale, alpha))) || shape <= 0 || scale <= 0 || alpha <= 0) {
    return(rep(NA_real_, length(x)))
  }
  log_q <- log(-expm1(-(x / scale)^shape))
  -expm1(alpha * log_q)
}

f_EW <- function(x, shape, scale, alpha) {
  if (any(!is.finite(c(shape, scale, alpha))) || shape <= 0 || scale <= 0 || alpha <= 0) {
    return(rep(NA_real_, length(x)))
  }
  z <- (x / scale)^shape
  log_f <- log(alpha) + log(shape) - log(scale) +
    (shape - 1) * log(x / scale) - z + (alpha - 1) * log(-expm1(-z))
  exp(log_f)
}

make_nll_EW <- function(x, d) {
  force(x); force(d)
  function(p) {
    if (length(p) != 3L || any(!is.finite(p))) return(1e100)
    shape <- exp(p[1]); scale <- exp(p[2]); alpha <- exp(p[3])
    if (any(!is.finite(c(shape, scale, alpha)))) return(1e100)
    log_f <- log(f_EW(x[d == 1], shape, scale, alpha))
    log_s <- log(S_EW(x[d == 0], shape, scale, alpha))
    safe_objective(-sum(log_f) - sum(log_s))
  }
}

fit_EW <- function(x, d) {
  xmax <- max(x)
  starts <- list()
  for (shape in c(0.5, 1, 1.5, 2, 3, 5)) {
    for (alpha in c(0.5, 1, 1.5, 2, 3)) {
      scale0 <- median(x) / (log(2)^(1 / shape))
      starts[[length(starts) + 1L]] <- c(log(shape), log(scale0), log(alpha))
    }
  }
  fit <- multi_start_optim(
    fn = make_nll_EW(x, d),
    starts = starts,
    lower = c(log(0.02), log(xmax * 1e-5), log(0.02)),
    upper = c(log(20),   log(xmax * 1e5),  log(50))
  )
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(shape = NA_real_, scale = NA_real_, alpha = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  make_fit_object(
    par = c(shape = exp(fit$par[1]), scale = exp(fit$par[2]), alpha = exp(fit$par[3])),
    logLik = -fit$value, convergence = fit$convergence, valid = is.finite(fit$value)
  )
}


# -----------------------------------------------------------------------------
# 5. WEIBULL MODEL
# -----------------------------------------------------------------------------

H_Weibull <- function(x, shape, scale) (x / scale)^shape
S_Weibull <- function(x, shape, scale) exp(-H_Weibull(x, shape, scale))
F_Weibull <- function(x, shape, scale) -expm1(-H_Weibull(x, shape, scale))
f_Weibull <- function(x, shape, scale) {
  z <- (x / scale)^shape
  (shape / scale) * (x / scale)^(shape - 1) * exp(-z)
}

make_nll_Weibull <- function(x, d) {
  force(x); force(d)
  function(p) {
    if (length(p) != 2L || any(!is.finite(p))) return(1e100)
    shape <- exp(p[1]); scale <- exp(p[2])
    z <- (x / scale)^shape
    log_kernel <- log(shape) - log(scale) + (shape - 1) * log(x / scale)
    safe_objective(-sum(d * log_kernel - z))
  }
}

fit_Weibull <- function(x, d) {
  xmax <- max(x)
  starts <- lapply(c(0.4, 0.6, 0.8, 1, 1.5, 2, 3, 5), function(shape) {
    scale0 <- median(x) / (log(2)^(1 / shape))
    c(log(shape), log(scale0))
  })
  fit <- multi_start_optim(
    fn = make_nll_Weibull(x, d),
    starts = starts,
    lower = c(log(0.02), log(xmax * 1e-5)),
    upper = c(log(20),   log(xmax * 1e5))
  )
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(shape = NA_real_, scale = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  make_fit_object(
    par = c(shape = exp(fit$par[1]), scale = exp(fit$par[2])),
    logLik = -fit$value, convergence = fit$convergence, valid = is.finite(fit$value)
  )
}


# -----------------------------------------------------------------------------
# 6. GAMMA MODEL
# -----------------------------------------------------------------------------

H_Gamma <- function(x, alpha, beta) -pgamma(x, shape = alpha, rate = beta, lower.tail = FALSE, log.p = TRUE)
S_Gamma <- function(x, alpha, beta) pgamma(x, shape = alpha, rate = beta, lower.tail = FALSE)
F_Gamma <- function(x, alpha, beta) pgamma(x, shape = alpha, rate = beta)
f_Gamma <- function(x, alpha, beta) dgamma(x, shape = alpha, rate = beta)

make_nll_Gamma <- function(x, d) {
  force(x); force(d)
  function(p) {
    if (length(p) != 2L || any(!is.finite(p))) return(1e100)
    alpha <- exp(p[1]); beta <- exp(p[2])
    log_f <- dgamma(x[d == 1], shape = alpha, rate = beta, log = TRUE)
    log_s <- pgamma(x[d == 0], shape = alpha, rate = beta, lower.tail = FALSE, log.p = TRUE)
    safe_objective(-sum(log_f) - sum(log_s))
  }
}

fit_Gamma <- function(x, d) {
  xmax <- max(x)
  starts <- lapply(c(0.3, 0.5, 1, 2, 5, 10), function(alpha) {
    c(log(alpha), log(alpha / mean(x)))
  })
  fit <- multi_start_optim(
    fn = make_nll_Gamma(x, d),
    starts = starts,
    lower = c(log(0.01), log(1e-6)),
    upper = c(log(100),  log(1e6 / xmax))
  )
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(alpha = NA_real_, beta = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  make_fit_object(
    par = c(alpha = exp(fit$par[1]), beta = exp(fit$par[2])),
    logLik = -fit$value, convergence = fit$convergence, valid = is.finite(fit$value)
  )
}


# -----------------------------------------------------------------------------
# 7. LOGNORMAL MODEL
# -----------------------------------------------------------------------------

H_LNorm <- function(x, mu, sigma) -pnorm((log(x) - mu) / sigma, lower.tail = FALSE, log.p = TRUE)
S_LNorm <- function(x, mu, sigma) pnorm((log(x) - mu) / sigma, lower.tail = FALSE)
F_LNorm <- function(x, mu, sigma) pnorm((log(x) - mu) / sigma)
f_LNorm <- function(x, mu, sigma) dlnorm(x, meanlog = mu, sdlog = sigma)

make_nll_LNorm <- function(x, d) {
  force(x); force(d)
  function(p) {
    if (length(p) != 2L || any(!is.finite(p))) return(1e100)
    mu <- p[1]; sigma <- exp(p[2])
    if (!is.finite(sigma) || sigma <= 0) return(1e100)
    log_f <- dlnorm(x[d == 1], meanlog = mu, sdlog = sigma, log = TRUE)
    log_s <- pnorm((log(x[d == 0]) - mu) / sigma, lower.tail = FALSE, log.p = TRUE)
    safe_objective(-sum(log_f) - sum(log_s))
  }
}

fit_LNorm <- function(x, d) {
  lx <- log(x)
  starts <- lapply(c(0.3, 0.5, 0.8, 1, 1.5, 2), function(sigma) {
    c(median(lx), log(sigma))
  })
  fit <- multi_start_optim(
    fn = make_nll_LNorm(x, d),
    starts = starts,
    lower = c(min(lx) - 10, log(0.02)),
    upper = c(max(lx) + 10, log(10))
  )
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(mu = NA_real_, sigma = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  make_fit_object(
    par = c(mu = fit$par[1], sigma = exp(fit$par[2])),
    logLik = -fit$value, convergence = fit$convergence, valid = is.finite(fit$value)
  )
}


# -----------------------------------------------------------------------------
# 8. EXPONENTIAL MODEL
# -----------------------------------------------------------------------------

H_Exp <- function(x, rate) rate * x
S_Exp <- function(x, rate) exp(-rate * x)
F_Exp <- function(x, rate) -expm1(-rate * x)
f_Exp <- function(x, rate) rate * exp(-rate * x)

fit_Exp <- function(x, d) {
  total_time <- sum(x)
  n_events <- sum(d)
  if (!is.finite(total_time) || total_time <= 0 || n_events <= 0) {
    return(make_fit_object(
      par = c(rate = NA_real_), logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  rate_hat <- n_events / total_time
  logLik <- n_events * log(rate_hat) - rate_hat * total_time
  make_fit_object(par = c(rate = rate_hat), logLik = logLik, convergence = 0L, valid = TRUE)
}


# -----------------------------------------------------------------------------
# 8B. MODIFIED WEIBULL MODEL (Lai et al., 2003) — 3 parameters: (a, b, c)
# H(x) = a * x^b * exp(c * x)
# h(x) = a * x^(b - 1) * (b + c * x) * exp(c * x)
# -----------------------------------------------------------------------------

H_MW <- function(x, a, b, c) {
  a * (x^b) * exp(c * x)
}

S_MW <- function(x, a, b, c) {
  exp(-H_MW(x, a, b, c))
}

make_nll_MW <- function(x, d) {
  force(x); force(d)
  function(p) {
    if (length(p) != 3L || any(!is.finite(p))) return(1e100)
    a <- exp(p[1]); b <- exp(p[2]); c <- exp(p[3])
    if (any(!is.finite(c(a, b, c)))) return(1e100)
    H <- a * (x^b) * exp(c * x)
    log_h <- log(a) + (b - 1) * log(x[d == 1]) +
      log(b + c * x[d == 1]) + c * x[d == 1]
    safe_objective(-(sum(log_h) - sum(H)))
  }
}

fit_MW <- function(x, d) {
  starts <- list()
  for (b in c(0.5, 1, 1.5, 2)) {
    for (c_val in c(0.01, 0.2, 1.0)) {
      a0 <- log(2) / ((median(x)^b) * exp(c_val * median(x)))
      starts[[length(starts) + 1L]] <- c(log(a0), log(b), log(c_val))
    }
  }
  fit <- multi_start_optim(
    fn = make_nll_MW(x, d),
    starts = starts,
    lower = c(log(1e-6), log(0.02), log(1e-6)),
    upper = c(log(1e4),  log(20),   log(50))
  )
  if (is.null(fit)) {
    return(make_fit_object(
      par = c(a = NA_real_, b = NA_real_, c = NA_real_),
      logLik = NA_real_, convergence = NA_integer_, valid = FALSE
    ))
  }
  make_fit_object(
    par = c(a = exp(fit$par[1]), b = exp(fit$par[2]), c = exp(fit$par[3])),
    logLik = -fit$value, convergence = fit$convergence, valid = is.finite(fit$value)
  )
}


# =============================================================================
# 9. DATA PREPARATION AND GENERAL FUNCTIONS
# =============================================================================

prepare_survival_data <- function(x, d, label = "Dataset", require_event = TRUE, min_n = 3L) {
  if (length(x) != length(d)) {
    stop(label, ": time and event vectors have different lengths.")
  }
  
  x_original <- as.numeric(x)
  d_original <- d
  if (is.factor(d_original)) d_original <- as.character(d_original)
  if (is.logical(d_original)) d_original <- as.integer(d_original)
  d_original <- suppressWarnings(as.numeric(d_original))
  
  keep <- is.finite(x_original) & x_original > 0 &
    !is.na(d_original) & d_original %in% c(0, 1)
  
  x_clean <- x_original[keep]
  d_clean <- as.integer(d_original[keep])
  
  n_original <- length(x_original)
  n_used <- length(x_clean)
  n_removed <- n_original - n_used
  
  if (n_used < min_n) {
    stop(label, ": fewer than ", min_n, " valid observations remain.")
  }
  
  events <- sum(d_clean == 1L)
  censored <- sum(d_clean == 0L)
  if (require_event && events == 0L) stop(label, ": no observed events.")
  
  scale_factor <- max(x_clean)
  if (!is.finite(scale_factor) || scale_factor <= 0) stop(label, ": invalid time scale.")
  
  result <- list(
    label = label,
    x = x_clean / scale_factor,
    d = d_clean,
    scale_factor = scale_factor,
    n_original = n_original,
    n_used = n_used,
    n_removed = n_removed,
    events = events,
    censored = censored,
    censoring_percent = 100 * censored / n_used
  )
  class(result) <- "S2W_survival_data"
  result
}

get_dataset_column <- function(data, column, dataset_name) {
  if (!column %in% names(data)) {
    stop(
      dataset_name, ": column '", column, "' was not found. Available columns: ",
      paste(names(data), collapse = ", ")
    )
  }
  data[[column]]
}

convert_event_indicator <- function(d, dataset_name, event_level = NULL) {
  if (is.factor(d) || is.character(d)) {
    values <- unique(as.character(d[!is.na(d)]))
    if (length(values) != 2L) {
      stop(dataset_name, ": categorical event indicator does not have exactly two levels.")
    }
    if (is.null(event_level)) {
      stop(dataset_name, ": specify event_level explicitly for a categorical status.")
    }
    d <- ifelse(as.character(d) == event_level, 1L, 0L)
  } else {
    d <- as.numeric(d)
    if (any(!is.na(d) & !d %in% c(0, 1))) {
      stop(dataset_name, ": event indicator must contain only 0 and 1.")
    }
  }
  as.integer(d)
}

report_ties <- function(x, d, label, warn_threshold = 0.50) {
  event_times <- x[d == 1]
  if (length(event_times) == 0L) {
    cat("\n", label, ": no observed events.\n")
    return(invisible(NULL))
  }
  tie_table <- table(event_times)
  tied_groups <- sum(tie_table > 1)
  observations_in_ties <- sum(tie_table[tie_table > 1])
  tied_proportion <- observations_in_ties / length(event_times)
  
  cat("\n----------------------------------------\n")
  cat("Tie diagnostic:", label, "\n")
  cat("----------------------------------------\n")
  cat("Number of events:", length(event_times), "\n")
  cat("Number of distinct event times:", length(tie_table), "\n")
  cat("Number of tied event-time groups:", tied_groups, "\n")
  cat("Proportion of events belonging to tied groups:", round(tied_proportion, 4), "\n")
  
  if (tied_proportion >= warn_threshold) {
    warning(
      label, ": substantial tied event times. Interpret continuous-model ",
      "goodness-of-fit discrepancies descriptively."
    )
  }
  invisible(list(tied_groups = tied_groups, tied_proportion = tied_proportion))
}


# -----------------------------------------------------------------------------
# 10. MODEL FITTING AND MODEL COMPARISON
# -----------------------------------------------------------------------------

run_S2W <- function(x, d, label = "Dataset", uncensored = FALSE) {
  prepared <- prepare_survival_data(
    x = x, d = d, label = label, require_event = TRUE, min_n = 3L
  )
  x_scaled <- prepared$x
  d_clean <- prepared$d
  
  if (uncensored && any(d_clean == 0L)) {
    stop(label, ": uncensored = TRUE, but censored observations are present.")
  }
  
  cat("\n========================================\n")
  cat("S2W APPLICATION:", label, "\n")
  cat("========================================\n")
  cat("Observations:", prepared$n_used, "\n")
  cat("Events:", prepared$events, "\n")
  cat("Censored:", prepared$censored, "\n")
  cat("Censoring percentage:", round(prepared$censoring_percent, 2), "%\n")
  cat("Original time scale factor:", signif(prepared$scale_factor, 6), "\n")
  
  fits <- list(
    S2W         = fit_S2W(x_scaled, d_clean),
    EW          = fit_EW(x_scaled, d_clean),
    MW          = fit_MW(x_scaled, d_clean),
    Weibull     = fit_Weibull(x_scaled, d_clean),
    Gamma       = fit_Gamma(x_scaled, d_clean),
    LogNormal   = fit_LNorm(x_scaled, d_clean),
    Exponential = fit_Exp(x_scaled, d_clean)
  )
  
  parameter_counts <- c(
    S2W         = 3L,
    EW          = 3L,
    MW          = 3L,
    Weibull     = 2L,
    Gamma       = 2L,
    LogNormal   = 2L,
    Exponential = 1L
  )
  
  n <- length(x_scaled)
  
  comparison <- do.call(
    rbind,
    lapply(names(fits), function(model) {
      fit <- fits[[model]]
      p <- parameter_counts[model]
      if (!isTRUE(fit$valid) || !is.finite(fit$logLik)) {
        return(data.frame(
          Dataset = label, Model = model, LogLik = NA_real_, Parameters = p,
          AIC = NA_real_, BIC = NA_real_, Convergence = fit$convergence,
          Converged = fit$converged, Boundary = fit$boundary
        ))
      }
      data.frame(
        Dataset = label, Model = model, LogLik = fit$logLik, Parameters = p,
        AIC = -2 * fit$logLik + 2 * p,
        BIC = -2 * fit$logLik + log(n) * p,
        Convergence = fit$convergence,
        Converged = fit$converged,
        Boundary = fit$boundary
      )
    })
  )
  
  comparison <- comparison[order(comparison$AIC), , drop = FALSE]
  comparison$Delta_AIC <- comparison$AIC - min(comparison$AIC, na.rm = TRUE)
  comparison$Delta_BIC <- comparison$BIC - min(comparison$BIC, na.rm = TRUE)
  
  cat("\nModel comparison:\n")
  print(comparison, row.names = FALSE, digits = 5)
  
  nonconverged <- names(fits)[
    vapply(fits, function(z) isTRUE(z$valid) && !isTRUE(z$converged), logical(1))
  ]
  if (length(nonconverged) > 0L) {
    warning(
      label, ": finite solutions were obtained but convergence was not ",
      "confirmed for: ", paste(nonconverged, collapse = ", "),
      ". Inspect these fits before interpreting their results."
    )
  }
  
  result <- list(
    label = label,
    data = prepared,
    fits = fits,
    comparison = comparison,
    parameter_counts = parameter_counts,
    n = n,
    events = prepared$events,
    censored = prepared$censored,
    censoring_percent = prepared$censoring_percent,
    scale_factor = prepared$scale_factor
  )
  class(result) <- "S2W_application"
  result
}


# -----------------------------------------------------------------------------
# 11. DATASET 1: ALLOGRAFT
# -----------------------------------------------------------------------------

data("allograft", package = "KMsurv")
allograft_data   <- allograft
allograft_time   <- allograft_data$time
allograft_status <- convert_event_indicator(allograft_data$rejection, "Allograft")

dat_allograft <- prepare_survival_data(allograft_time, allograft_status, label = "Allograft")
report_ties(allograft_time, allograft_status, "Allograft")
res_allograft_s2w <- run_S2W(allograft_time, allograft_status, label = "Allograft")


# -----------------------------------------------------------------------------
# 12. DATASET 2: ACUTE BONE CANCER
# -----------------------------------------------------------------------------

data("data_acutebcancer", package = "DataSetsUni")
acute_raw <- DataSetsUni::data_acutebcancer
if (is.data.frame(acute_raw) || is.matrix(acute_raw)) {
  acute_raw <- as.data.frame(acute_raw)
  if ("time" %in% names(acute_raw)) {
    acute_time <- acute_raw$time
  } else {
    stop("Acute bone cancer: expected a numeric vector or a data frame containing a 'time' column.")
  }
} else {
  acute_time <- as.numeric(acute_raw)
}
acute_status <- rep(1L, length(acute_time))

dat_acute <- prepare_survival_data(acute_time, acute_status, label = "Acute bone cancer")
report_ties(acute_time, acute_status, "Acute bone cancer")
res_acute_s2w <- run_S2W(acute_time, acute_status, label = "Acute bone cancer", uncensored = TRUE)


# -----------------------------------------------------------------------------
# 13. DATASET 3: LEUKEMIA AML
# -----------------------------------------------------------------------------

data("LeukSurv", package = "spBayesSurv")
leukemia_data   <- LeukSurv
leukemia_time   <- get_dataset_column(leukemia_data, "time", "Leukemia AML")
leukemia_status <- convert_event_indicator(
  get_dataset_column(leukemia_data, "cens", "Leukemia AML"), "Leukemia AML"
)

dat_leukemia <- prepare_survival_data(leukemia_time, leukemia_status, label = "Leukemia AML")
stopifnot(
  dat_leukemia$n_used == 1043L,
  dat_leukemia$events == 879L,
  dat_leukemia$censored == 164L
)
report_ties(leukemia_time, leukemia_status, "Leukemia AML")
res_leukemia_s2w <- run_S2W(leukemia_time, leukemia_status, label = "Leukemia AML")


# =============================================================================
# 14. DATASET SUMMARY
# =============================================================================

dataset_info <- data.frame(
  Dataset = c("Allograft", "Acute bone cancer", "Leukemia AML"),
  N = c(dat_allograft$n_used, dat_acute$n_used, dat_leukemia$n_used),
  Events = c(dat_allograft$events, dat_acute$events, dat_leukemia$events),
  Censored = c(dat_allograft$censored, dat_acute$censored, dat_leukemia$censored),
  Censoring_Percent = c(
    dat_allograft$censoring_percent,
    dat_acute$censoring_percent,
    dat_leukemia$censoring_percent
  ),
  Time_Scale_Factor = c(
    dat_allograft$scale_factor,
    dat_acute$scale_factor,
    dat_leukemia$scale_factor
  )
)

cat("\n========================================\n")
cat("SUMMARY OF APPLICATION DATASETS\n")
cat("========================================\n")
print(dataset_info, row.names = FALSE, digits = 5)


# =============================================================================
# 15. COMBINE MODEL COMPARISONS
# =============================================================================

application_results <- list(
  Allograft       = res_allograft_s2w,
  AcuteBoneCancer = res_acute_s2w,
  Leukemia        = res_leukemia_s2w
)

combined_comparison <- do.call(rbind, lapply(application_results, function(z) z$comparison))
rownames(combined_comparison) <- NULL

cat("\n========================================\n")
cat("COMBINED MODEL COMPARISON\n")
cat("========================================\n")
print(combined_comparison, row.names = FALSE, digits = 5)

combined_comparison$Delta_AIC <- NA_real_
combined_comparison$Delta_BIC <- NA_real_

for (dataset in unique(combined_comparison$Dataset)) {
  ii <- combined_comparison$Dataset == dataset
  aic_values <- combined_comparison$AIC[ii]
  bic_values <- combined_comparison$BIC[ii]
  if (any(is.finite(aic_values))) {
    combined_comparison$Delta_AIC[ii] <- aic_values - min(aic_values, na.rm = TRUE)
  }
  if (any(is.finite(bic_values))) {
    combined_comparison$Delta_BIC[ii] <- bic_values - min(bic_values, na.rm = TRUE)
  }
}

best_models <- do.call(
  rbind,
  lapply(split(combined_comparison, combined_comparison$Dataset), function(z) {
    data.frame(
      Dataset  = z$Dataset[1],
      Best_AIC = if (any(is.finite(z$AIC))) z$Model[which.min(z$AIC)] else NA_character_,
      Best_BIC = if (any(is.finite(z$BIC))) z$Model[which.min(z$BIC)] else NA_character_
    )
  })
)
rownames(best_models) <- NULL

cat("\nBest-fitting models:\n")
print(best_models, row.names = FALSE)


# =============================================================================
# 16. S2W PARAMETER SUMMARY
# =============================================================================

extract_S2W_summary <- function(result) {
  fit <- result$fits$S2W
  if (!isTRUE(fit$valid) || any(!is.finite(fit$par))) {
    return(data.frame(
      Dataset = result$label, k = NA_real_, lambda = NA_real_,
      theta_scaled = NA_real_, theta_original = NA_real_,
      LogLik = NA_real_, Convergence = fit$convergence,
      Converged = fit$converged, Boundary = fit$boundary
    ))
  }
  k_hat <- fit$par["k"]
  lambda_hat <- fit$par["lambda"]
  theta_hat <- fit$par["theta"]
  
  data.frame(
    Dataset        = result$label,
    k              = unname(k_hat),
    lambda         = unname(lambda_hat),
    theta_scaled   = unname(theta_hat),
    theta_original = unname(theta_hat * result$scale_factor),
    LogLik         = fit$logLik,
    Convergence    = fit$convergence,
    Converged      = fit$converged,
    Boundary       = fit$boundary
  )
}

S2W_parameter_summary <- do.call(rbind, lapply(application_results, extract_S2W_summary))
rownames(S2W_parameter_summary) <- NULL

cat("\n========================================\n")
cat("S2W PARAMETER ESTIMATES\n")
cat("Parameter order: k, lambda, theta\n")
cat("========================================\n")
print(S2W_parameter_summary, row.names = FALSE, digits = 6)


# =============================================================================
# 17. NESTED-WEIBULL CHECK
# =============================================================================

nesting_check <- do.call(
  rbind,
  lapply(application_results, function(result) {
    ll_S2W <- result$fits$S2W$logLik
    ll_Weibull <- result$fits$Weibull$logLik
    difference <- ll_S2W - ll_Weibull
    data.frame(
      Dataset = result$label,
      LogLik_S2W = ll_S2W,
      LogLik_Weibull = ll_Weibull,
      Difference = difference,
      S2W_not_worse = (is.finite(difference) && difference >= -1e-4)
    )
  })
)

cat("\n========================================\n")
cat("S2W / WEIBULL NESTING CHECK\n")
cat("========================================\n")
print(nesting_check, row.names = FALSE, digits = 6)

if (any(!nesting_check$S2W_not_worse, na.rm = TRUE)) {
  warning(
    "At least one S2W fit has a lower log-likelihood than ",
    "the corresponding Weibull fit. Check optimizer convergence and starting values."
  )
}


# =============================================================================
# 18. PARAMETRIC-BOOTSTRAP GOODNESS-OF-FIT
# =============================================================================

get_model_survival <- function(model, x, fit) {
  p <- fit$par
  switch(
    model,
    S2W         = S_S2W(x, k = p["k"], lambda = p["lambda"], theta = p["theta"]),
    EW          = S_EW(x, shape = p["shape"], scale = p["scale"], alpha = p["alpha"]),
    MW          = S_MW(x, a = p["a"], b = p["b"], c = p["c"]),
    Weibull     = S_Weibull(x, shape = p["shape"], scale = p["scale"]),
    Gamma       = S_Gamma(x, alpha = p["alpha"], beta = p["beta"]),
    LogNormal   = S_LNorm(x, mu = p["mu"], sigma = p["sigma"]),
    Exponential = S_Exp(x, rate = p["rate"]),
    stop("Unknown model: ", model)
  )
}

gof_KM_descriptive <- function(x, d, model, fit, eps = 1e-8) {
  empty <- data.frame(KS_KM = NA_real_, W2_KM = NA_real_, A2_KM = NA_real_)
  if (!isTRUE(fit$valid) || any(!is.finite(fit$par))) return(empty)
  
  event_times <- sort(unique(x[d == 1]))
  if (length(event_times) == 0L) return(empty)
  
  km_fit <- survival::survfit(survival::Surv(x, d) ~ 1)
  km_summary <- summary(km_fit, times = event_times, extend = TRUE)
  
  S_KM <- km_summary$surv
  S_model <- get_model_survival(model, event_times, fit)
  
  if (length(S_KM) != length(event_times) || length(S_model) != length(event_times) ||
      any(!is.finite(S_KM)) || any(!is.finite(S_model))) {
    return(empty)
  }
  
  S_model <- pmin(pmax(S_model, eps), 1 - eps)
  discrepancy <- S_KM - S_model
  
  event_weights <- as.numeric(table(factor(x[d == 1], levels = event_times)))
  event_weights <- event_weights / sum(event_weights)
  
  data.frame(
    KS_KM = max(abs(discrepancy)),
    W2_KM = sum(event_weights * discrepancy^2),
    A2_KM = sum(event_weights * discrepancy^2 / (S_model * (1 - S_model)))
  )
}

estimate_censoring_distribution <- function(x, d) {
  if (length(x) != length(d) || any(!is.finite(x)) || any(x <= 0)) {
    stop("Invalid survival data for censoring estimation.")
  }
  if (all(d == 1)) return(list(time = Inf, prob = 1))
  
  reverse_fit <- survival::survfit(survival::Surv(x, 1 - d) ~ 1)
  reverse_times  <- reverse_fit$time
  reverse_surv   <- reverse_fit$surv
  reverse_events <- reverse_fit$n.event
  
  previous_surv    <- c(1, head(reverse_surv, -1))
  probability_mass <- pmax(0, previous_surv - reverse_surv)
  keep <- reverse_events > 0 & probability_mass > 0
  
  censor_times <- c(reverse_times[keep], Inf)
  censor_prob  <- c(probability_mass[keep], max(0, tail(reverse_surv, 1)))
  
  if (sum(censor_prob) <= 0 || any(!is.finite(censor_prob))) {
    stop("Could not estimate the censoring distribution.")
  }
  list(time = censor_times, prob = censor_prob / sum(censor_prob))
}

simulate_model_survival <- function(model, n, fit) {
  p <- fit$par
  switch(
    model,
    S2W = {
      k      <- as.numeric(p["k"])
      lambda <- as.numeric(p["lambda"])
      theta  <- as.numeric(p["theta"])
      e <- rexp(n)
      lower <- numeric(n)
      upper <- e
      for (iter in seq_len(60L)) {
        mid <- (lower + upper) / 2
        H_mid <- mid + lambda * mid / (1 + mid)^2
        update_lower <- H_mid < e
        lower[update_lower] <- mid[update_lower]
        upper[!update_lower] <- mid[!update_lower]
      }
      z <- (lower + upper) / 2
      theta * z^(1 / k)
    },
    EW = {
      shape <- p["shape"]; scale <- p["scale"]; alpha <- p["alpha"]
      u <- runif(n)
      q <- u^(1 / alpha)
      z <- -log1p(-q)
      scale * z^(1 / shape)
    },
    MW = {
      a <- as.numeric(p["a"]); b <- as.numeric(p["b"]); c_val <- as.numeric(p["c"])
      e <- rexp(n)
      lower <- numeric(n)
      upper <- pmax((e / a)^(1 / b), 1e-6)
      for (iter in seq_len(60L)) {
        mid <- (lower + upper) / 2
        H_mid <- a * (mid^b) * exp(c_val * mid)
        update_lower <- H_mid < e
        lower[update_lower] <- mid[update_lower]
        upper[!update_lower] <- mid[!update_lower]
      }
      (lower + upper) / 2
    },
    Weibull     = rweibull(n, shape = p["shape"], scale = p["scale"]),
    Gamma       = rgamma(n, shape = p["alpha"], rate = p["beta"]),
    LogNormal   = rlnorm(n, meanlog = p["mu"], sdlog = p["sigma"]),
    Exponential = rexp(n, rate = p["rate"]),
    stop("Unknown model: ", model)
  )
}

simulate_censoring_times <- function(n, censoring_distribution) {
  sample(
    x = censoring_distribution$time, size = n,
    replace = TRUE, prob = censoring_distribution$prob
  )
}

refit_bootstrap_model <- function(model, x, d) {
  tryCatch(
    switch(
      model,
      S2W         = fit_S2W(x, d),
      EW          = fit_EW(x, d),
      MW          = fit_MW(x, d),
      Weibull     = fit_Weibull(x, d),
      Gamma       = fit_Gamma(x, d),
      LogNormal   = fit_LNorm(x, d),
      Exponential = fit_Exp(x, d),
      stop("Unknown model: ", model)
    ),
    error = function(e) NULL
  )
}

bootstrap_gof <- function(x, d, model, fit, B = 1500, seed = 2026, min_success_rate = 0.95) {
  empty <- data.frame(
    KS_KM = NA_real_, W2_KM = NA_real_, A2_KM = NA_real_,
    p_KS = NA_real_, p_W2 = NA_real_, p_A2 = NA_real_,
    boot_success = 0L, boot_failed = B, boot_success_rate = 0
  )
  if (!isTRUE(fit$valid) || any(!is.finite(fit$par))) return(empty)
  
  observed <- gof_KM_descriptive(x = x, d = d, model = model, fit = fit)
  if (any(!is.finite(as.numeric(observed[1, ])))) return(empty)
  
  censoring_distribution <- tryCatch(estimate_censoring_distribution(x, d), error = function(e) NULL)
  if (is.null(censoring_distribution)) stop("Censoring distribution estimation failed for ", model)
  
  n <- length(x)
  bootstrap_statistics <- matrix(NA_real_, nrow = B, ncol = 3)
  colnames(bootstrap_statistics) <- c("KS_KM", "W2_KM", "A2_KM")
  
  set.seed(seed)
  successful <- 0L
  
  for (b in seq_len(B)) {
    T_star <- tryCatch(simulate_model_survival(model, n, fit), error = function(e) NULL)
    if (is.null(T_star) || length(T_star) != n || any(!is.finite(T_star)) || any(T_star <= 0)) next
    
    C_star <- tryCatch(simulate_censoring_times(n, censoring_distribution), error = function(e) NULL)
    if (is.null(C_star) || length(C_star) != n) next
    
    x_star <- pmin(T_star, C_star)
    d_star <- as.integer(T_star <= C_star)
    if (sum(d_star) < 3L) next
    
    fit_star <- refit_bootstrap_model(model, x_star, d_star)
    if (is.null(fit_star) || !isTRUE(fit_star$valid) || any(!is.finite(fit_star$par))) next
    
    gof_star <- tryCatch(gof_KM_descriptive(x_star, d_star, model, fit_star), error = function(e) NULL)
    if (is.null(gof_star) || any(!is.finite(as.numeric(gof_star[1, ])))) next
    
    successful <- successful + 1L
    bootstrap_statistics[successful, ] <- as.numeric(gof_star[1, ])
  }
  
  bootstrap_statistics <- bootstrap_statistics[seq_len(successful), , drop = FALSE]
  failed <- B - successful
  success_rate <- successful / B
  
  if (successful == 0L || success_rate < min_success_rate) {
    warning("Insufficient successful bootstrap fits for ", model, ". Successful: ", successful, " out of ", B)
    return(data.frame(
      KS_KM = observed$KS_KM, W2_KM = observed$W2_KM, A2_KM = observed$A2_KM,
      p_KS = NA_real_, p_W2 = NA_real_, p_A2 = NA_real_,
      boot_success = successful, boot_failed = failed, boot_success_rate = success_rate
    ))
  }
  
  data.frame(
    KS_KM = observed$KS_KM,
    W2_KM = observed$W2_KM,
    A2_KM = observed$A2_KM,
    p_KS = (1 + sum(bootstrap_statistics[, "KS_KM"] >= observed$KS_KM)) / (successful + 1),
    p_W2 = (1 + sum(bootstrap_statistics[, "W2_KM"] >= observed$W2_KM)) / (successful + 1),
    p_A2 = (1 + sum(bootstrap_statistics[, "A2_KM"] >= observed$A2_KM)) / (successful + 1),
    boot_success = successful,
    boot_failed = failed,
    boot_success_rate = success_rate
  )
}

B_BOOT_GOF    <- 1500
BOOT_GOF_SEED <- 2026

gof_results <- do.call(
  rbind,
  lapply(seq_along(application_results), function(i) {
    result <- application_results[[i]]
    do.call(rbind, lapply(seq_along(result$fits), function(j) {
      model <- names(result$fits)[j]
      cat("\nRunning Bootstrap GOF (B =", B_BOOT_GOF, "):", result$label, "-", model, "\n")
      gof <- bootstrap_gof(
        x = result$data$x, d = result$data$d, model = model,
        fit = result$fits[[model]], B = B_BOOT_GOF,
        seed = BOOT_GOF_SEED + i * 1000L + j
      )
      data.frame(Dataset = result$label, Model = model, gof, row.names = NULL)
    }))
  })
)
rownames(gof_results) <- NULL

cat("\n========================================\n")
cat("PARAMETRIC-BOOTSTRAP GOODNESS-OF-FIT (B = 1500)\n")
cat("========================================\n")
print(gof_results, row.names = FALSE, digits = 6)


# =============================================================================
# 19. FINAL COMBINED APPLICATION TABLE — THREE DATASETS
# =============================================================================

target_datasets <- c("Allograft", "Acute bone cancer", "Leukemia AML")
model_order <- c("S2W", "EW", "MW", "Weibull", "Gamma", "LogNormal", "Exponential")

model_comparison_real_xy <- merge(
  combined_comparison, gof_results, by = c("Dataset", "Model"), all.x = TRUE, sort = FALSE
)
model_comparison_real_xy <- model_comparison_real_xy[
  order(
    match(as.character(model_comparison_real_xy$Dataset), target_datasets),
    match(as.character(model_comparison_real_xy$Model), model_order)
  ), , drop = FALSE
]
rownames(model_comparison_real_xy) <- NULL

cat("\n========================================\n")
cat("FINAL APPLICATION RESULTS — THREE DATASETS\n")
cat("========================================\n")
print(model_comparison_real_xy, row.names = FALSE, digits = 5)





# =============================================================================
# PART 2: PUBLICATION FIGURES
#   Figure 1: Kaplan-Meier and fitted survival functions
#   Figure 2: Cox-Snell residual diagnostics
#   Figure 3: Estimated hazard functions
# =============================================================================

plot_datasets <- c("Allograft", "Acute Bone Cancer", "Leukemia AML")
models <- c("S2W", "EW", "MW", "Weibull", "Gamma", "LogNormal", "Exponential")

# --- Shared Visual Styles ---
model_colors <- c(
  "Kaplan-Meier"        = "black",
  "S2W"                 = "red3",
  "EW"                  = "blue3",
  "MW"                  = "magenta3",
  "Weibull"             = "darkgreen",
  "Gamma"               = "darkorange2",
  "LogNormal"           = "purple3",
  "Exponential"         = "gray35",
  "Reference: H(r) = r" = "black"
)

model_lty <- c(
  "Kaplan-Meier"        = "solid",
  "S2W"                 = "solid",
  "EW"                  = "dashed",
  "MW"                  = "42",
  "Weibull"             = "dotted",
  "Gamma"               = "dotdash",
  "LogNormal"           = "longdash",
  "Exponential"         = "twodash",
  "Reference: H(r) = r" = "dashed"
)

model_lwd <- c(
  "Kaplan-Meier"        = 1.0,
  "S2W"                 = 1.0,
  "EW"                  = 0.75,
  "MW"                  = 0.75,
  "Weibull"             = 0.75,
  "Gamma"               = 0.75,
  "LogNormal"           = 0.75,
  "Exponential"         = 0.75,
  "Reference: H(r) = r" = 0.85
)

fig1_breaks <- c("Kaplan-Meier", models)
fig2_breaks <- c(models, "Reference: H(r) = r")
fig3_breaks <- models

pub_theme <- function() {
  theme_bw(base_size = 10) +
    theme(
      plot.title       = element_text(size = 10, face = "bold", hjust = 0.5),
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.box       = "horizontal",
      legend.title     = element_blank(),
      panel.grid.minor = element_blank()
    )
}

combine_panels <- function(p1, p2, p3) {
  (p1 | p2 | p3) +
    plot_layout(guides = "collect") &
    guides(color = guide_legend(nrow = 1)) &
    theme(
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.box       = "horizontal",
      legend.key.width = unit(1.0, "cm")
    )
}

# --- Helper Functions ---
normalize_label <- function(x) tolower(gsub("[^[:alnum:]]", "", x))

get_application_result <- function(dataset_name, results) {
  target <- normalize_label(dataset_name)
  for (i in seq_along(results)) {
    current_label <- results[[i]]$label
    if (!is.null(current_label) && normalize_label(current_label) == target) {
      return(results[[i]])
    }
  }
  stop("Dataset not found in application_results: ", dataset_name)
}

plot_results <- lapply(plot_datasets, get_application_result, results = application_results)
names(plot_results) <- plot_datasets

predict_survival <- function(model, x, fit) {
  get_model_survival(model = model, x = x, fit = fit)
}

h_S2W_analytical <- function(x, k, lambda, theta) {
  z <- (x / theta)^k
  hazard <- (k * z / x) * (1 + lambda * (1 - z) / (1 + z)^3)
  hazard[!is.finite(hazard)] <- NA_real_
  hazard
}

estimate_hazard_numerical <- function(model, x, fit, max_time) {
  h <- pmax(x * 1e-4, max_time * 1e-7)
  x_lower <- pmax(x - h, max_time * 1e-10)
  x_upper <- x + h
  S_lower <- pmax(predict_survival(model, x_lower, fit), .Machine$double.xmin)
  S_upper <- pmax(predict_survival(model, x_upper, fit), .Machine$double.xmin)
  hazard <- -(log(S_upper) - log(S_lower)) / (x_upper - x_lower)
  hazard[!is.finite(hazard) | hazard < 0] <- NA_real_
  hazard
}

calculate_cs_na <- function(x, d, model, fit) {
  survival_hat <- as.numeric(predict_survival(model, as.numeric(x), fit))
  residuals <- -log(pmax(survival_hat, .Machine$double.xmin))
  d <- as.numeric(d)
  keep <- is.finite(residuals) & residuals >= 0 & is.finite(d) & d %in% c(0, 1)
  residuals <- residuals[keep]
  status <- d[keep]
  if (length(residuals) == 0L || sum(status == 1) == 0L) return(NULL)
  
  event_times  <- sort(unique(residuals[status == 1]))
  risk_set     <- vapply(event_times, function(t) sum(residuals >= t), numeric(1))
  event_counts <- vapply(event_times, function(t) sum(residuals == t & status == 1), numeric(1))
  data.frame(residuals = event_times, hazard = cumsum(event_counts / risk_set), model = model)
}

# --- Figure 1: Kaplan-Meier and Fitted Survival ---
make_fig1_panel <- function(dataset_name) {
  result <- plot_results[[dataset_name]]
  x <- result$data$x
  d <- result$data$d
  
  km <- survival::survfit(survival::Surv(x, d) ~ 1)
  x_grid <- seq(max(min(x[x > 0]) * 0.5, max(x) * 1e-5), max(x) * 1.05, length.out = 500)
  
  km_df <- rbind(
    data.frame(time = 0, surv = 1, model = "Kaplan-Meier"),
    data.frame(time = km$time, surv = km$surv, model = "Kaplan-Meier")
  )
  fit_df <- do.call(rbind, lapply(models, function(m) {
    data.frame(time = x_grid, surv = predict_survival(m, x_grid, result$fits[[m]]), model = m)
  }))
  
  df <- rbind(km_df, fit_df)
  df$model <- factor(df$model, levels = fig1_breaks)
  
  ggplot(df, aes(x = time, y = surv, color = model, linetype = model, linewidth = model)) +
    geom_step(data = subset(df, model == "Kaplan-Meier")) +
    geom_line(data = subset(df, model != "Kaplan-Meier")) +
    scale_color_manual(name = NULL, values = model_colors[fig1_breaks], breaks = fig1_breaks) +
    scale_linetype_manual(name = NULL, values = model_lty[fig1_breaks], breaks = fig1_breaks) +
    scale_linewidth_manual(name = NULL, values = model_lwd[fig1_breaks], breaks = fig1_breaks) +
    coord_cartesian(xlim = c(0, max(x) * 1.05), ylim = c(0, 1)) +
    labs(title = dataset_name, x = "Scaled time (t / max(t))", y = "Survival probability") +
    pub_theme()
}

fig1 <- combine_panels(
  make_fig1_panel("Allograft"),
  make_fig1_panel("Acute Bone Cancer"),
  make_fig1_panel("Leukemia AML")
)

# --- Figure 2: Cox-Snell Residual Diagnostics ---
make_fig2_panel <- function(dataset_name, x_lim = NULL, y_lim = NULL) {
  result <- plot_results[[dataset_name]]
  x <- result$data$x
  d <- result$data$d
  
  df_list <- list()
  for (m in models) {
    fit <- result$fits[[m]]
    if (is.null(fit) || is.null(fit$par) || !isTRUE(fit$valid)) {
      message(sprintf("[%s] Skipped model '%s' in Figure 2 (missing or invalid fit).", dataset_name, m))
      next
    }
    df_model <- tryCatch(calculate_cs_na(x, d, m, fit), error = function(e) NULL)
    if (is.null(df_model)) {
      message(sprintf("[%s] Skipped model '%s' in Figure 2 (empty Cox-Snell output).", dataset_name, m))
      next
    }
    df_list[[m]] <- df_model
  }
  if (length(df_list) == 0L) stop("No valid results for: ", dataset_name)
  
  df_na <- do.call(rbind, df_list)
  df_na$model <- factor(df_na$model, levels = models)
  
  x_max_val <- if (!is.null(x_lim)) x_lim else max(df_na$residuals, na.rm = TRUE) * 1.05
  y_max_val <- if (!is.null(y_lim)) y_lim else max(df_na$hazard, na.rm = TRUE) * 1.10
  
  ggplot(df_na, aes(x = residuals, y = hazard, color = model, linetype = model, linewidth = model)) +
    geom_step() +
    suppressWarnings(
      geom_abline(
        aes(color     = "Reference: H(r) = r",
            linetype  = "Reference: H(r) = r",
            linewidth = "Reference: H(r) = r"),
        slope = 1, intercept = 0
      )
    ) +
    scale_color_manual(name = NULL, values = model_colors[fig2_breaks], breaks = fig2_breaks) +
    scale_linetype_manual(name = NULL, values = model_lty[fig2_breaks], breaks = fig2_breaks) +
    scale_linewidth_manual(name = NULL, values = model_lwd[fig2_breaks], breaks = fig2_breaks) +
    coord_cartesian(xlim = c(0, x_max_val), ylim = c(0, y_max_val), expand = FALSE) +
    labs(title = dataset_name, x = "Cox-Snell residuals (r)", y = "Cumulative hazard H(r)") +
    pub_theme()
}

fig2 <- combine_panels(
  make_fig2_panel("Allograft", x_lim = 4.5, y_lim = 3.5),
  make_fig2_panel("Acute Bone Cancer", x_lim = 25.0, y_lim = 5.5),
  make_fig2_panel("Leukemia AML", x_lim = 8.5, y_lim = 3.5)
)

# --- Figure 3: Estimated Hazard Functions ---
make_fig3_panel <- function(dataset_name) {
  result <- plot_results[[dataset_name]]
  x <- result$data$x
  x_grid <- seq(max(min(x[x > 0]) * 0.5, max(x) * 1e-5), max(x) * 1.05, length.out = 500)
  
  hazard_list <- lapply(models, function(m) {
    fit <- result$fits[[m]]
    if (m == "S2W") {
      p <- fit$par
      h_S2W_analytical(x_grid, p["k"], p["lambda"], p["theta"])
    } else {
      estimate_hazard_numerical(m, x_grid, fit, max(x))
    }
  })
  names(hazard_list) <- models
  
  df <- do.call(rbind, lapply(models, function(m) {
    data.frame(time = x_grid, hazard = hazard_list[[m]], model = m)
  }))
  df$model <- factor(df$model, levels = fig3_breaks)
  
  all_hazards <- df$hazard[is.finite(df$hazard) & df$hazard >= 0]
  y_max <- as.numeric(quantile(all_hazards, 0.995, na.rm = TRUE))
  if (!is.finite(y_max) || y_max <= 0) y_max <- max(all_hazards, na.rm = TRUE)
  
  ggplot(df, aes(x = time, y = hazard, color = model, linetype = model, linewidth = model)) +
    geom_line(na.rm = TRUE) +
    scale_color_manual(name = NULL, values = model_colors[fig3_breaks], breaks = fig3_breaks) +
    scale_linetype_manual(name = NULL, values = model_lty[fig3_breaks], breaks = fig3_breaks) +
    scale_linewidth_manual(name = NULL, values = model_lwd[fig3_breaks], breaks = fig3_breaks) +
    coord_cartesian(xlim = range(x_grid), ylim = c(0, y_max * 1.08)) +
    labs(title = dataset_name, x = "Scaled time (t / max(t))", y = "Hazard rate") +
    pub_theme()
}

fig3 <- combine_panels(
  make_fig3_panel("Allograft"),
  make_fig3_panel("Acute Bone Cancer"),
  make_fig3_panel("Leukemia AML")
)

# =============================================================================
# EXPORT FIGURES TO PDF
# =============================================================================

figure_dir <- "S2W_Publication_Figures"
if (!dir.exists(figure_dir)) dir.create(figure_dir)

ggsave(file.path(figure_dir, "Figure_1_KM_Fitted_Survival.pdf"),  fig1, width = 12, height = 4.2, device = "pdf")
ggsave(file.path(figure_dir, "Figure_2_Cox_Snell_Residuals.pdf"), fig2, width = 12, height = 4.2, device = "pdf")
ggsave(file.path(figure_dir, "Figure_3_Estimated_Hazards.pdf"),   fig3, width = 12, height = 4.2, device = "pdf")

cat("\nSUCCESS: All publication figures exported to '", figure_dir, "'\n", sep = "")