# ==============================================================================
# S2-WEIBULL DISTRIBUTION
# Optimized simulation study
#
# Methods:
# MLE, LS, WLS, AD, CvM
#
#
# Simulation parameter order: (k, lambda, theta)
# Likelihood parameter order: (log(k), log(theta), lambda)
#
# All reported results, tables, and figures use the paper's order 
# (k, lambda, theta). Internally, the optimizer places the two 
# log-transformed Weibull parameters first, (log(k), log(theta), lambda), 
# for convenience in the analytic gradient and profile likelihood, and 
# maps outputs back to (k, lambda, theta).
# ==============================================================================


# ==============================================================================
# SECTION 1. PACKAGES & SETUP
# ==============================================================================

required_packages <- c("numDeriv")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# The simulation itself uses base R and parallel.
# dplyr, tidyr and ggplot2 can be loaded later for tables and figures.

LAMBDA_MAX_S2W <- 27

# Numerical upper bound used in optimization.
# The endpoint lambda = 27 can produce a zero hazard factor.
LAMBDA_OPT_MAX_S2W <- LAMBDA_MAX_S2W - 1e-6

make_fit_object <- function(par, logLik, convergence,
                            boundary = FALSE, valid = TRUE) {
  list(
    par = par,
    logLik = as.numeric(logLik),
    convergence = as.integer(convergence),
    boundary = isTRUE(boundary),
    valid = isTRUE(valid)
  )
}


# ==============================================================================
# SECTION 2. S2-WEIBULL CORE PRIMITIVES
# ==============================================================================

H_S2W <- function(x, k, theta, lambda) {
  z <- (x / theta)^k
  z + lambda * z / (1 + z)^2
}


h_S2W <- function(x, k, theta, lambda) {
  z <- (x / theta)^k
  hazard_factor <- 1 + lambda * (1 - z) / (1 + z)^3
  (k / x) * z * hazard_factor
}


S_S2W <- function(x, k, theta, lambda) {
  exp(-H_S2W(x, k, theta, lambda))
}


F_S2W <- function(x, k, theta, lambda) {
  -expm1(-H_S2W(x, k, theta, lambda))
}


f_S2W <- function(x, k, theta, lambda) {
  h_S2W(x, k, theta, lambda) *
    S_S2W(x, k, theta, lambda)
}


# ------------------------------------------------------------------------------
# Negative log-likelihood
# Supports complete and independently right-censored observations.
#
# par = c(log(k), log(theta), lambda)
# d = 1: event
# d = 0: right-censored
# ------------------------------------------------------------------------------

nll_S2W <- function(par, x, d) {
  
  bad <- 1e100
  if (length(par) != 3L ||
      length(x) != length(d) ||
      length(x) < 1L ||
      any(!is.finite(par)) ||
      any(!is.finite(x)) ||
      any(x <= 0) ||
      any(!d %in% c(0, 1)) ||
      !any(d == 1)) {
    return(bad)
  }
  
  k      <- exp(par[1])
  theta  <- exp(par[2])
  lambda <- par[3]
  
  if (!all(is.finite(c(k, theta, lambda))) ||
      k <= 0 ||
      theta <= 0 ||
      lambda < 0 ||
      lambda >= LAMBDA_MAX_S2W) {
    return(bad)
  }
  
  a <- k * (log(x) - log(theta))
  z <- exp(a)
  if (any(!is.finite(z))) return(bad)
  H <- z + lambda * z / (1 + z)^2
  hf <- 1 + lambda * (1 - z) / (1 + z)^3
  if (any(!is.finite(H)) ||
      any(!is.finite(hf)) ||
      any(hf <= 0)) {
    return(bad)
  }
  
  event <- which(d == 1)
  log_h <- log(k) - log(x[event]) +
    a[event] + log(hf[event])
  nll <- sum(H) - sum(log_h)
  if (!is.finite(nll)) return(bad)
  nll
}


# ==============================================================================
# SECTION 3. LIKELIHOOD WITH ANALYTIC GRADIENT
# ==============================================================================

# Quantities are calculated only once per dataset.
#
# a = log(z) = k * (log(x) - log(theta))
#
# H = z + lambda*z/(1+z)^2
#
# hf = 1 + lambda*(1-z)/(1+z)^3
#
# Parameter order:
# c(log(k), log(theta), lambda)

make_nll_S2W_fast <- function(x, d) {
  
  stopifnot(
    length(x) == length(d),
    length(x) > 0L,
    all(is.finite(x)),
    all(x > 0),
    all(d %in% c(0, 1)),
    any(d == 1)
  )
  
  lx <- log(x)
  ev <- which(d == 1)
  ne <- length(ev)
  
  # Cache the most recent evaluation so optim() can reuse it.
  last_par <- NULL
  last_val <- NULL
  
  evaluate <- function(p) {
    if (!is.null(last_par) && identical(p, last_par)) {
      return(last_val)
    }
    
    bad_result <- list(
      fn = 1e100,
      gr = c(0, 0, 0)
    )
    
    if (length(p) != 3L || any(!is.finite(p))) {
      return(bad_result)
    }
    
    k   <- exp(p[1])
    lt  <- p[2]
    lam <- p[3]
    
    if (!is.finite(k) ||
        k <= 0 ||
        lam < 0 ||
        lam >= LAMBDA_MAX_S2W) {
      return(bad_result)
    }
    
    a <- k * (lx - lt)
    z <- exp(a)
    if (any(!is.finite(z))) {
      return(bad_result)
    }
    
    w <- 1 + z
    # Stable forms of the deformation terms.
    invw <- 1 / w
    kernel <- (z / w) * invw
    hf <- 1 + lam * (1 - z) * invw^3
    H <- z + lam * kernel
    if (any(!is.finite(H)) ||
        any(!is.finite(hf)) ||
        any(hf <= 0)) {
      return(bad_result)
    }
    
    # Negative log-likelihood.
    log_h <- p[1] - lx[ev] + a[ev] + log(hf[ev])
    value <- sum(H) - sum(log_h)
    if (!is.finite(value)) {
      return(bad_result)
    }
    
    # Derivative of hf with respect to a = log(z).
    dhf_da <- lam * (z / w) *
      (2 * z - 4) * invw^3
    
    # dH/da = z * hf
    g_a <- z * hf
    
    # Event contribution to the derivative.
    g_a[ev] <- g_a[ev] -
      1 - dhf_da[ev] / hf[ev]
    
    # Derivative with respect to lambda.
    dhf_dlam <- (1 - z) * invw^3
    g_lam <- sum(kernel) -
      sum(dhf_dlam[ev] / hf[ev])
    
    # Derivatives with respect to:
    # log(k), log(theta), lambda
    gradient <- c(
      -ne + sum(g_a * a),
      -k * sum(g_a),
      g_lam
    )
    
    if (any(!is.finite(gradient))) {
      return(bad_result)
    }
    
    result <- list(
      fn = value,
      gr = gradient
    )
    
    last_par <<- p
    last_val <<- result
    result
  }
  
  list(
    fn = function(p) evaluate(p)$fn,
    gr = function(p) evaluate(p)$gr
  )
}


# ==============================================================================
# SECTION 4.  RANDOM NUMBER GENERATOR
# ==============================================================================

# ------------------------------------------------------------------------------
# Single quantile function retained for compatibility.
# ------------------------------------------------------------------------------

qS2W_single <- function(u, k, lambda, theta) {
  if (!is.finite(u) || u < 0 || u > 1) return(NA_real_)
  if (u == 0) return(0)
  if (u == 1) return(Inf)
  target <- -log1p(-u)
  if (lambda == 0) {
    return(theta * target^(1 / k))
  }
  
  fn <- function(z) {
    z + lambda * z / (1 + z)^2 - target
  }
  
  root <- stats::uniroot(
    fn,
    interval = c(0, target),
    tol = 1e-12
  )$root
  
  theta * root^(1 / k)
}


# ------------------------------------------------------------------------------
# Vectorized random number generator.
#
# Solves:
# z + lambda*z/(1+z)^2 = -log(1-u)
#
# Then:
# x = theta*z^(1/k)
# ------------------------------------------------------------------------------

rS2W <- function(n, k, lambda, theta) {
  
  stopifnot(
    length(n) == 1L,
    n >= 1,
    is.finite(k),
    is.finite(lambda),
    is.finite(theta),
    k > 0,
    theta > 0,
    lambda >= 0,
    lambda <= LAMBDA_MAX_S2W
  )
  
  target <- -log1p(-stats::runif(n))
  if (lambda == 0) {
    return(theta * target^(1 / k))
  }
  
  lo <- numeric(n)
  hi <- target
  for (i in seq_len(50L)) {
    z <- (lo + hi) / 2
    H <- z + lambda * z / (1 + z)^2
    left <- H < target
    lo[left] <- z[left]
    
    hi[!left] <- z[!left]
  }
  
  z <- (lo + hi) / 2
  theta * z^(1 / k)
}


# ==============================================================================
# SECTION 5.  MLE FITTER
# ==============================================================================

fit_S2W_sim <- function(x, d, truth = NULL) {
  
  # truth is retained for compatibility.
  # It is not used to initialize the estimator.
  
  invalid_fit <- function() {
    
    make_fit_object(
      par = c(
        k = NA_real_,
        lambda = NA_real_,
        theta = NA_real_
      ),
      logLik = NA_real_,
      convergence = 999L,
      valid = FALSE
    )
  }
  
  if (length(x) != length(d) ||
      length(x) < 3L ||
      any(!is.finite(x)) ||
      any(x <= 0) ||
      any(!d %in% c(0, 1)) ||
      !any(d == 1)) {
    return(invalid_fit())
  }
  
  med_x <- stats::median(x)
  obj <- make_nll_S2W_fast(x, d)
  lower <- c(
    log(1e-4),
    log(max(min(x) * 1e-5, .Machine$double.xmin)),
    0
  )
  
  upper <- c(
    log(20),
    log(100 * max(x)),
    LAMBDA_OPT_MAX_S2W
  )
  
  run_fit <- function(start) {
    start <- pmin(pmax(start, lower), upper)
    tryCatch(
      stats::optim(
        par = start,
        fn = obj$fn,
        gr = obj$gr,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(
          maxit = 500L,
          factr = 1e7,
          pgtol = 1e-7
        )
      ),
      error = function(e) NULL
    )
  }
  
  # First optimization.
  best <- run_fit(
    c(log(1), log(med_x), 2)
  )
  
  # Additional starts when optimization fails.
  retry <- is.null(best) ||
    !is.finite(best$value) ||
    best$value >= 1e99 ||
    best$convergence != 0L
  
  if (retry) {
    
    alt <- run_fit(
      c(log(1.5), log(med_x), 6)
    )
    
    if (!is.null(alt) &&
        is.finite(alt$value) &&
        alt$value < 1e99 &&
        (is.null(best) ||
         !is.finite(best$value) ||
         alt$value < best$value ||
         (best$convergence != 0L &&
          alt$convergence == 0L &&
          alt$value <= best$value + 1e-7))) {
      
      best <- alt
    }
  }
  
  if (is.null(best) ||
      !is.finite(best$value) ||
      best$value >= 1e99) {
    return(invalid_fit())
  }
  
  par <- c(
    k = exp(best$par[1]),
    lambda = best$par[3],
    theta = exp(best$par[2])
  )
  
  # Remove inherited names from optim parameters.
  names(par) <- c("k", "lambda", "theta")
  
  boundary <- par[2] <= 1e-4 ||
    par[2] >= LAMBDA_OPT_MAX_S2W - 1e-4
  
  make_fit_object(
    par = par,
    logLik = -best$value,
    convergence = best$convergence,
    boundary = boundary,
    valid = best$convergence == 0L
  )
}


# ==============================================================================
# SECTION 6. DISTANCE-BASED ESTIMATORS
# ==============================================================================

fit_S2W_nonMLE <- function(
    x,
    method = "LS",
    init = c(k = 1.2, lambda = 0.5, theta = 1.0)) {
  
  n <- length(x)
  
  na <- rep(NA_real_, 3L)
  
  if (n < 3L ||
      any(!is.finite(x)) ||
      any(x <= 0) ||
      !(method %in% c("LS", "WLS", "AD", "CvM"))) {
    return(na)
  }
  
  x_ord <- sort(x)
  lx <- log(x_ord)
  
  # Fixed plotting positions and weights.
  i <- seq_len(n)
  p_ls <- i / (n + 1)
  p_cvm <- (2 * i - 1) / (2 * n)
  w <- ((n + 1)^2 * (n + 2)) /
    (i * (n - i + 1))
  ad_w <- 2 * i - 1
  
  # Optimize on log(k), log(theta), lambda.
  # Returned order remains k, lambda, theta.
  
  lower <- c(
    log(1e-4),
    log(max(min(x) * 1e-5, .Machine$double.xmin)),
    0
  )
  
  upper <- c(
    log(20),
    log(100 * max(x)),
    LAMBDA_OPT_MAX_S2W
  )
  
  if (length(init) != 3L ||
      any(!is.finite(init)) ||
      init[1] <= 0 ||
      init[3] <= 0) {
    
    init <- c(1, 0.5, stats::median(x))
  }
  
  start <- c(
    log(init[1]),
    log(init[3]),
    init[2]
  )
  
  start <- pmin(pmax(start, lower), upper)
  
  # Select objective once, outside optimization.
  loss <- switch(
    method,
    
    "LS" = function(F) {
      sum((F - p_ls)^2)
    },
    
    "WLS" = function(F) {
      sum(w * (F - p_ls)^2)
    },
    
    "AD" = function(F) {
      -n - sum(
        ad_w * (log(F) + log1p(-rev(F)))
      ) / n
    },
    
    "CvM" = function(F) {
      1 / (12 * n) + sum((F - p_cvm)^2)
    }
  )
  
  obj <- function(p) {
    
    k <- exp(p[1])
    
    lt <- p[2]
    
    lambda <- p[3]
    
    if (!is.finite(k) ||
        k <= 0 ||
        !is.finite(lt) ||
        lambda < 0 ||
        lambda >= LAMBDA_MAX_S2W) {
      return(1e100)
    }
    
    z <- exp(k * (lx - lt))
    
    if (any(!is.finite(z))) {
      return(1e100)
    }
    
    H <- z + lambda * z / (1 + z)^2
    
    if (any(!is.finite(H))) {
      return(1e100)
    }
    
    F <- -expm1(-H)
    
    # Protect logarithms in AD.
    if (method == "AD") {
      F <- pmin(pmax(F, 1e-15), 1 - 1e-15)
    }
    
    value <- loss(F)
    
    if (!is.finite(value)) return(1e100)
    
    value
  }
  
  res <- tryCatch(
    stats::optim(
      par = start,
      fn = obj,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(
        maxit = 500L,
        factr = 1e7
      )
    ),
    error = function(e) NULL
  )
  
  # Retry from a generic start if the first optimization fails.
  if (is.null(res) ||
      !is.finite(res$value) ||
      res$value >= 1e99 ||
      res$convergence != 0L) {
    
    alt_start <- c(
      log(1),
      log(stats::median(x)),
      2
    )
    
    alt_start <- pmin(pmax(alt_start, lower), upper)
    
    alt <- tryCatch(
      stats::optim(
        par = alt_start,
        fn = obj,
        method = "L-BFGS-B",
        lower = lower,
        upper = upper,
        control = list(
          maxit = 1000L,
          factr = 1e7
        )
      ),
      error = function(e) NULL
    )
    
    if (!is.null(alt) &&
        is.finite(alt$value) &&
        alt$convergence == 0L &&
        (is.null(res) ||
         !is.finite(res$value) ||
         alt$value <= res$value + 1e-7)) {
      
      res <- alt
    }
  }
  
  if (is.null(res) ||
      !is.finite(res$value) ||
      res$value >= 1e99 ||
      res$convergence != 0L ||
      any(!is.finite(res$par))) {
    return(na)
  }
  
  c(
    k = unname(exp(res$par[1])),
    lambda = unname(res$par[3]),
    theta = unname(exp(res$par[2]))
  )
}


# ==============================================================================
# SECTION 7. OBSERVED-INFORMATION STANDARD ERRORS
# ==============================================================================

# Hessian is calculated on the transformed parameter scale:
# (log(k), log(theta), lambda).
#
# Standard errors are then transformed to the natural scale.
#
# d is optional for compatibility with the original function.
# For censored data, explicitly supply d.

observed_info_SE_S2W_MLE <- function(
    x, par, d = rep(1L, length(x))) {
  
  na_out <- list(
    valid = FALSE,
    se = rep(NA_real_, 3L)
  )
  
  if (length(x) < 3L ||
      length(x) != length(d) ||
      any(!is.finite(x)) ||
      any(x <= 0) ||
      length(par) != 3L ||
      any(!is.finite(par)) ||
      par[1] <= 0 ||
      par[2] < 0 ||
      par[2] >= LAMBDA_MAX_S2W ||
      par[3] <= 0) {
    return(na_out)
  }
  
  # Ordinary two-sided Hessian inference is not regular
  # at a lambda boundary.
  if (par[2] <= 1e-6 ||
      par[2] >= LAMBDA_MAX_S2W - 1e-6) {
    return(na_out)
  }
  
  p <- c(
    log(par[1]),
    log(par[3]),
    par[2]
  )
  
  obj <- make_nll_S2W_fast(x, d)
  
  H <- tryCatch(
    numDeriv::jacobian(obj$gr, p),
    error = function(e) NULL
  )
  
  if (is.null(H) || any(!is.finite(H))) {
    return(na_out)
  }
  
  H <- (H + t(H)) / 2
  
  # Require positive-definite observed information.
  R <- tryCatch(
    chol(H),
    error = function(e) NULL
  )
  
  if (is.null(R)) return(na_out)
  
  V <- tryCatch(
    chol2inv(R),
    error = function(e) NULL
  )
  
  if (is.null(V) || any(!is.finite(V))) {
    return(na_out)
  }
  
  # Delta method:
  # transformed order: log(k), log(theta), lambda
  # natural order: k, lambda, theta
  
  vv <- diag(V)
  
  if (any(!is.finite(vv)) || any(vv <= 0)) {
    return(na_out)
  }
  
  se <- c(
    par[1] * sqrt(vv[1]),
    sqrt(vv[3]),
    par[3] * sqrt(vv[2])
  )
  
  list(
    valid = TRUE,
    se = unname(se),
    vcov_transformed = V
  )
}


# ==============================================================================
# SECTION 8. NONPARAMETRIC BOOTSTRAP
# ==============================================================================

bootstrap_S2W_nonMLE <- function(
    x, method, par_hat, B = 200L) {
  
  methods <- c("LS", "WLS", "AD", "CvM")
  
  if (!(method %in% methods)) {
    stop("Unknown distance-based method.")
  }
  
  if (length(x) < 3L ||
      any(!is.finite(x)) ||
      any(x <= 0)) {
    
    return(list(
      valid = FALSE,
      se = rep(NA_real_, 3L),
      lower = rep(NA_real_, 3L),
      upper = rep(NA_real_, 3L),
      n_success = 0L
    ))
  }
  
  B <- as.integer(B)
  
  if (is.na(B) || B < 2L) {
    stop("B must be at least 2.")
  }
  
  boot_est <- matrix(
    NA_real_,
    nrow = B,
    ncol = 3L,
    dimnames = list(NULL, c("k", "lambda", "theta"))
  )
  
  n <- length(x)
  
  for (b in seq_len(B)) {
    
    xb <- sample(x, size = n, replace = TRUE)
    
    fit_b <- tryCatch(
      fit_S2W_nonMLE(
        xb,
        method = method,
        init = par_hat
      ),
      error = function(e) rep(NA_real_, 3L)
    )
    
    if (length(fit_b) == 3L &&
        all(is.finite(fit_b)) &&
        fit_b[1] > 0 &&
        fit_b[2] >= 0 &&
        fit_b[2] < LAMBDA_MAX_S2W &&
        fit_b[3] > 0) {
      
      boot_est[b, ] <- as.numeric(fit_b)
    }
  }
  
  good <- boot_est[
    stats::complete.cases(boot_est),
    ,
    drop = FALSE
  ]
  
  n_success <- nrow(good)
  
  if (n_success < 2L) {
    
    return(list(
      valid = FALSE,
      se = rep(NA_real_, 3L),
      lower = rep(NA_real_, 3L),
      upper = rep(NA_real_, 3L),
      n_success = n_success
    ))
  }
  
  list(
    valid = TRUE,
    
    se = apply(
      good,
      2,
      stats::sd
    ),
    
    lower = apply(
      good,
      2,
      stats::quantile,
      probs = 0.025,
      na.rm = TRUE,
      names = FALSE
    ),
    
    upper = apply(
      good,
      2,
      stats::quantile,
      probs = 0.975,
      na.rm = TRUE,
      names = FALSE
    ),
    
    n_success = n_success
  )
}


# ==============================================================================
# SECTION 9. PROFILE LIKELIHOOD FOR LAMBDA
# ==============================================================================

# Retained for separate inference applications.
# Not called inside the simulation engine below.

profile_logLik_S2W <- function(
    x, d = rep(1L, length(x)), lambda) {
  
  if (length(x) != length(d) ||
      length(x) < 3L ||
      any(!is.finite(x)) ||
      any(x <= 0) ||
      any(!d %in% c(0, 1)) ||
      !any(d == 1) ||
      !is.finite(lambda) ||
      lambda < 0 ||
      lambda >= LAMBDA_MAX_S2W) {
    return(NA_real_)
  }
  
  obj <- make_nll_S2W_fast(x, d)
  
  fn <- function(q) {
    obj$fn(c(q[1], q[2], lambda))
  }
  
  gr <- function(q) {
    obj$gr(c(q[1], q[2], lambda))[1:2]
  }
  
  lower <- c(
    log(1e-4),
    log(max(min(x) * 1e-5, .Machine$double.xmin))
  )
  
  upper <- c(
    log(20),
    log(100 * max(x))
  )
  
  start <- c(
    log(1),
    log(stats::median(x))
  )
  
  start <- pmin(pmax(start, lower), upper)
  
  fit <- tryCatch(
    stats::optim(
      par = start,
      fn = fn,
      gr = gr,
      method = "L-BFGS-B",
      lower = lower,
      upper = upper,
      control = list(
        maxit = 500L,
        factr = 1e7
      )
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit) ||
      !is.finite(fit$value) ||
      fit$value >= 1e99 ||
      fit$convergence != 0L) {
    return(NA_real_)
  }
  
  -fit$value
}


# ------------------------------------------------------------------------------
# Profile-likelihood confidence limits.
# Boundary calibration requires separate consideration.
# ------------------------------------------------------------------------------

profile_CI_lambda_S2W <- function(
    x,
    d = rep(1L, length(x)),
    mle_fit,
    level = 0.95,
    grid_length = 301L) {
  
  if (is.null(mle_fit) || !isTRUE(mle_fit$valid)) {
    stop("A valid MLE fit is required.")
  }
  
  if (level <= 0 || level >= 1) {
    stop("level must lie between 0 and 1.")
  }
  
  if (grid_length < 21L) {
    stop("grid_length should be at least 21.")
  }
  
  lambda_hat <- as.numeric(mle_fit$par[2])
  
  lambda_grid <- sort(unique(c(
    seq(
      0,
      LAMBDA_OPT_MAX_S2W,
      length.out = as.integer(grid_length)
    ),
    lambda_hat
  )))
  
  prof <- vapply(
    lambda_grid,
    function(lam) {
      profile_logLik_S2W(x, d, lam)
    },
    numeric(1)
  )
  
  cutoff <- stats::qchisq(level, df = 1)
  
  lr <- 2 * (as.numeric(mle_fit$logLik) - prof)
  
  accepted <- is.finite(lr) & lr <= cutoff
  
  if (!any(accepted)) {
    
    return(data.frame(
      level = level,
      lambda_hat = lambda_hat,
      lower = NA_real_,
      upper = NA_real_,
      note = "No grid point satisfied the likelihood-ratio cutoff."
    ))
  }
  
  i_lo <- min(which(accepted))
  
  i_hi <- max(which(accepted))
  
  lr_fun <- function(lam) {
    
    ll <- profile_logLik_S2W(x, d, lam)
    
    if (!is.finite(ll)) {
      stop("Profile optimization failed.")
    }
    
    2 * (as.numeric(mle_fit$logLik) - ll) - cutoff
  }
  
  if (i_lo == 1L) {
    
    lower <- 0
    
  } else {
    
    lower <- tryCatch(
      stats::uniroot(
        lr_fun,
        c(lambda_grid[i_lo - 1L], lambda_grid[i_lo]),
        tol = 1e-6
      )$root,
      error = function(e) NA_real_
    )
  }
  
  if (i_hi == length(lambda_grid)) {
    
    upper <- LAMBDA_OPT_MAX_S2W
    
  } else {
    
    upper <- tryCatch(
      stats::uniroot(
        lr_fun,
        c(lambda_grid[i_hi], lambda_grid[i_hi + 1L]),
        tol = 1e-6
      )$root,
      error = function(e) NA_real_
    )
  }
  
  note <- if (i_lo == 1L ||
              i_hi == length(lambda_grid)) {
    
    paste(
      "At least one limit reaches the parameter-space boundary;",
      "boundary-aware calibration is required."
    )
    
  } else {
    
    paste(
      "Profile-likelihood limits with chi-square(1) calibration;",
      "verify regularity."
    )
  }
  
  data.frame(
    level = level,
    lambda_hat = lambda_hat,
    lower = lower,
    upper = upper,
    note = note
  )
}


# ==============================================================================
# SECTION 10. SIMULATION SETTINGS
# ==============================================================================

methods_s2w <- c(
  "MLE",
  "LS",
  "WLS",
  "AD",
  "CvM"
)

sample_sizes_s2w <- c(
  100L,
  250L,
  500L
)

# Full simulation settings from your uploaded code.
N_repl_s2w <- 500L

B_BOOT_S2W <- 500L

seed_s2w <- 2026L

# ------------------------------------------------------------------------------
# For a quick pilot, temporarily use:
#
# N_repl_s2w <- 10L
# B_BOOT_S2W <- 20L
#
# For a larger pilot:
#
# N_repl_s2w <- 30L
# B_BOOT_S2W <- 50L
#
# Restore the final settings before the final run.
# ------------------------------------------------------------------------------

true_par_s2w <- list(
  
  I = c(
    k = 0.75,
    lambda = 0.75,
    theta = 1.00
  ),
  
  II = c(
    k = 1.25,
    lambda = 2.00,
    theta = 1.00
  ),
  
  III = c(
    k = 0.75,
    lambda = 6.00,
    theta = 0.75
  ),
  
  IV = c(
    k = 1.25,
    lambda = 3.00,
    theta = 5.00
  )
)

simulation_columns_s2w <- c(
  "scenario",
  "n",
  "replication",
  "method",
  "k",
  "lambda",
  "theta",
  "convergence",
  "valid",
  "boundary",
  "se_k",
  "se_lambda",
  "se_theta",
  "ci_lower_k",
  "ci_lower_lambda",
  "ci_lower_theta",
  "ci_upper_k",
  "ci_upper_lambda",
  "ci_upper_theta",
  "uncertainty_method",
  "bootstrap_success"
)


# ==============================================================================
# SECTION 11. GRADIENT CHECK
# ==============================================================================

check_gradient_S2W <- function() {
  
  set.seed(123)
  
  x <- rS2W(
    n = 250L,
    k = 1.25,
    lambda = 2,
    theta = 1
  )
  
  d <- rep(1L, length(x))
  
  obj <- make_nll_S2W_fast(x, d)
  
  p <- c(
    log(1.25),
    log(1),
    2
  )
  
  analytic <- obj$gr(p)
  
  numeric_grad <- numDeriv::grad(
    obj$fn,
    p
  )
  
  difference <- max(
    abs(analytic - numeric_grad)
  )
  
  cat("\nAnalytic gradient:\n")
  print(analytic)
  
  cat("\nNumerical gradient:\n")
  print(numeric_grad)
  
  cat("\nMaximum absolute difference:",
      difference, "\n")
  
  # Also check the likelihood against the original expression.
  likelihood_difference <- abs(
    obj$fn(p) - nll_S2W(p, x, d)
  )
  
  cat("Likelihood difference:",
      likelihood_difference, "\n")
  
  if (difference > 1e-4 ||
      likelihood_difference > 1e-6) {
    
    warning(
      "Check the analytic gradient or likelihood before the full run."
    )
  }
  
  invisible(list(
    analytic = analytic,
    numerical = numeric_grad,
    difference = difference,
    likelihood_difference = likelihood_difference
  ))
}


# ==============================================================================
# SECTION 12. ONE SIMULATION REPLICATION
# ==============================================================================

# Each call generates one dataset and fits all five methods.
# The same dataset is used for all estimators.

run_one_s2w <- function(scen, nn, r) {
  
  tp <- true_par_s2w[[scen]]
  
  x <- rS2W(
    n = nn,
    k = tp["k"],
    lambda = tp["lambda"],
    theta = tp["theta"]
  )
  
  if (any(!is.finite(x)) ||
      any(x <= 0) ||
      length(unique(x)) < 10L) {
    
    stop(
      "Data generation failed: scenario ",
      scen,
      ", n = ",
      nn,
      ", replication = ",
      r
    )
  }
  
  d <- rep(1L, length(x))
  
  rows <- vector(
    "list",
    length(methods_s2w)
  )
  
  # --------------------------------------------------------------------------
  # MLE
  # --------------------------------------------------------------------------
  
  fit_mle <- tryCatch(
    fit_S2W_sim(x, d),
    error = function(e) NULL
  )
  
  valid_mle <- !is.null(fit_mle) &&
    isTRUE(fit_mle$valid)
  
  if (valid_mle) {
    
    par_mle <- as.numeric(fit_mle$par)
    
    conv_mle <- as.integer(fit_mle$convergence)
    
    bnd_mle <- isTRUE(fit_mle$boundary)
    
  } else {
    
    par_mle <- rep(NA_real_, 3L)
    
    conv_mle <- if (!is.null(fit_mle)) {
      as.integer(fit_mle$convergence)
    } else {
      999L
    }
    
    bnd_mle <- FALSE
  }
  
  # --------------------------------------------------------------------------
  # Observed-information standard errors
  # --------------------------------------------------------------------------
  
  hs_mle <- if (valid_mle) {
    
    tryCatch(
      observed_info_SE_S2W_MLE(
        x,
        par_mle,
        d
      ),
      error = function(e) NULL
    )
    
  } else {
    
    NULL
  }
  
  se_mle <- if (!is.null(hs_mle) &&
                isTRUE(hs_mle$valid)) {
    
    as.numeric(hs_mle$se)
    
  } else {
    
    rep(NA_real_, 3L)
  }
  
  ci_lo_mle <- rep(NA_real_, 3L)
  
  ci_hi_mle <- rep(NA_real_, 3L)
  
  if (valid_mle && all(is.finite(se_mle))) {
    
    zcrit <- stats::qnorm(0.975)
    
    # k: log-Wald interval.
    se_log_k <- se_mle[1] / par_mle[1]
    
    ci_lo_mle[1] <- exp(
      log(par_mle[1]) - zcrit * se_log_k
    )
    
    ci_hi_mle[1] <- exp(
      log(par_mle[1]) + zcrit * se_log_k
    )
    
    # lambda: clipped natural-scale Wald interval.
    # This is not a profile-likelihood interval.
    ci_lo_mle[2] <- max(
      0,
      par_mle[2] - zcrit * se_mle[2]
    )
    
    ci_hi_mle[2] <- min(
      LAMBDA_MAX_S2W,
      par_mle[2] + zcrit * se_mle[2]
    )
    
    # theta: log-Wald interval.
    se_log_theta <- se_mle[3] / par_mle[3]
    
    ci_lo_mle[3] <- exp(
      log(par_mle[3]) - zcrit * se_log_theta
    )
    
    ci_hi_mle[3] <- exp(
      log(par_mle[3]) + zcrit * se_log_theta
    )
  }
  
  rows[[1L]] <- data.frame(
    
    scenario = scen,
    
    n = nn,
    
    replication = r,
    
    method = "MLE",
    
    k = par_mle[1],
    
    lambda = par_mle[2],
    
    theta = par_mle[3],
    
    convergence = conv_mle,
    
    valid = valid_mle,
    
    boundary = bnd_mle,
    
    se_k = se_mle[1],
    
    se_lambda = se_mle[2],
    
    se_theta = se_mle[3],
    
    ci_lower_k = ci_lo_mle[1],
    
    ci_lower_lambda = ci_lo_mle[2],
    
    ci_lower_theta = ci_lo_mle[3],
    
    ci_upper_k = ci_hi_mle[1],
    
    ci_upper_lambda = ci_hi_mle[2],
    
    ci_upper_theta = ci_hi_mle[3],
    
    uncertainty_method = "Observed information (Wald)",
    
    bootstrap_success = NA_integer_,
    
    stringsAsFactors = FALSE
  )
  
  # --------------------------------------------------------------------------
  # LS, WLS, AD, CvM
  # --------------------------------------------------------------------------
  
  warm <- if (valid_mle) {
    
    par_mle
    
  } else {
    
    c(
      1,
      0.5,
      stats::median(x)
    )
  }
  
  non_methods <- methods_s2w[
    methods_s2w != "MLE"
  ]
  
  for (j in seq_along(non_methods)) {
    
    meth <- non_methods[j]
    
    par <- tryCatch(
      
      fit_S2W_nonMLE(
        x,
        method = meth,
        init = warm
      ),
      
      error = function(e) {
        rep(NA_real_, 3L)
      }
    )
    
    ok <- length(par) == 3L &&
      all(is.finite(par)) &&
      par[1] > 0 &&
      par[2] >= 0 &&
      par[2] < LAMBDA_MAX_S2W &&
      par[3] > 0
    
    bnd <- if (ok) {
      
      par[2] <= 1e-4 ||
        par[2] >= LAMBDA_OPT_MAX_S2W - 1e-4
      
    } else {
      
      FALSE
    }
    
    # ------------------------------------------------------------------------
    # Bootstrap inference
    # ------------------------------------------------------------------------
    
    boot <- if (ok) {
      
      tryCatch(
        
        bootstrap_S2W_nonMLE(
          x,
          method = meth,
          par_hat = par,
          B = B_BOOT_S2W
        ),
        
        error = function(e) NULL
      )
      
    } else {
      
      NULL
    }
    
    boot_ok <- !is.null(boot) &&
      isTRUE(boot$valid)
    
    se <- if (boot_ok) {
      
      as.numeric(boot$se)
      
    } else {
      
      rep(NA_real_, 3L)
    }
    
    ci_lo <- if (boot_ok) {
      
      as.numeric(boot$lower)
      
    } else {
      
      rep(NA_real_, 3L)
    }
    
    ci_hi <- if (boot_ok) {
      
      as.numeric(boot$upper)
      
    } else {
      
      rep(NA_real_, 3L)
    }
    
    n_boot_ok <- if (!is.null(boot)) {
      
      as.integer(boot$n_success)
      
    } else {
      
      0L
    }
    
    rows[[j + 1L]] <- data.frame(
      
      scenario = scen,
      
      n = nn,
      
      replication = r,
      
      method = meth,
      
      k = if (ok) par[1] else NA_real_,
      
      lambda = if (ok) par[2] else NA_real_,
      
      theta = if (ok) par[3] else NA_real_,
      
      convergence = if (ok) 0L else 999L,
      
      valid = ok,
      
      boundary = bnd,
      
      se_k = se[1],
      
      se_lambda = se[2],
      
      se_theta = se[3],
      
      ci_lower_k = ci_lo[1],
      
      ci_lower_lambda = ci_lo[2],
      
      ci_lower_theta = ci_lo[3],
      
      ci_upper_k = ci_hi[1],
      
      ci_upper_lambda = ci_hi[2],
      
      ci_upper_theta = ci_hi[3],
      
      uncertainty_method =
        "Nonparametric bootstrap (percentile)",
      
      bootstrap_success = n_boot_ok,
      
      stringsAsFactors = FALSE
    )
  }
  
  out <- do.call(
    rbind,
    rows
  )
  
  rownames(out) <- NULL
  
  out[, simulation_columns_s2w, drop = FALSE]
}


# ==============================================================================
# SECTION 13. REPRODUCIBLE RNG STREAMS
# ==============================================================================

# Assign one independent RNG stream to each simulation task.
# Results are reproducible across different worker counts.

make_rng_streams_S2W <- function(n_tasks, seed = 2026L) {
  
  RNGkind("L'Ecuyer-CMRG")
  
  set.seed(seed)
  
  streams <- vector(
    "list",
    n_tasks
  )
  
  streams[[1L]] <- .Random.seed
  
  if (n_tasks > 1L) {
    
    for (i in 2:n_tasks) {
      
      streams[[i]] <- parallel::nextRNGStream(
        streams[[i - 1L]]
      )
    }
  }
  
  streams
}


# ==============================================================================
# SECTION 14. PARALLEL SIMULATION ENGINE
# ==============================================================================

# One task per scenario, sample size and replication.
run_task_S2W <- function(task) {
  assign(".Random.seed", task$stream, envir = .GlobalEnv)
  run_one_s2w(task$scenario, task$n, task$replication)
}

run_simulation_S2W <- function(workers = 4L,
                               checkpoint_dir = "S2W_checkpoints",
                               resume = TRUE) {
  stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1)
  workers <- as.integer(workers)
  dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(checkpoint_dir)) stop("Cannot create checkpoint directory.")

  tasks <- expand.grid(
    scenario = names(true_par_s2w),
    n = sample_sizes_s2w,
    replication = seq_len(N_repl_s2w),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  streams <- make_rng_streams_S2W(nrow(tasks), seed_s2w)
  blocks <- expand.grid(
    scenario = names(true_par_s2w), n = sample_sizes_s2w,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
  )
  config <- list(version = "S2W_v2", true_par = true_par_s2w,
                 sizes = sample_sizes_s2w, reps = N_repl_s2w,
                 B = B_BOOT_S2W, seed = seed_s2w, methods = methods_s2w)
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    exports <- c("LAMBDA_MAX_S2W", "LAMBDA_OPT_MAX_S2W", "make_fit_object",
      "make_nll_S2W_fast", "rS2W", "fit_S2W_sim", "fit_S2W_nonMLE",
      "observed_info_SE_S2W_MLE", "bootstrap_S2W_nonMLE", "run_one_s2w",
      "run_task_S2W", "true_par_s2w", "methods_s2w", "B_BOOT_S2W",
      "simulation_columns_s2w")
    parallel::clusterExport(cl, exports, envir = environment(run_simulation_S2W))
  }
  block_results <- vector("list", nrow(blocks))
  start_time <- Sys.time()
  for (b in seq_len(nrow(blocks))) {
    scen <- blocks$scenario[b]
    nn <- blocks$n[b]
    idx <- which(tasks$scenario == scen & tasks$n == nn)
    checkpoint_file <- file.path(checkpoint_dir, paste0("S2W_", scen, "_n", nn, ".rds"))
    cat("\nScenario:", scen, "| n =", nn, "\n")
    if (resume && file.exists(checkpoint_file)) {
      saved <- tryCatch(readRDS(checkpoint_file), error = function(e) NULL)
      if (!is.null(saved) && identical(saved$config, config) &&
          is.data.frame(saved$results) &&
          nrow(saved$results) == length(idx) * length(methods_s2w) &&
          all(simulation_columns_s2w %in% names(saved$results))) {
        block_results[[b]] <- saved$results
        cat("Loaded checkpoint.\n")
        next
      }
      cat("Invalid or incompatible checkpoint; rerunning.\n")
    }
    task_list <- lapply(idx, function(i) {
      list(scenario = tasks$scenario[i], n = tasks$n[i],
           replication = tasks$replication[i], stream = streams[[i]])
    })
    block_start <- Sys.time()
    ans <- if (workers > 1L) {
      parallel::parLapplyLB(cl, task_list, run_task_S2W)
    } else {
      lapply(task_list, run_task_S2W)
    }
    block_df <- do.call(rbind, ans)
    rownames(block_df) <- NULL
    block_results[[b]] <- block_df
    saveRDS(list(config = config, results = block_df), checkpoint_file)
    cat("Completed rows:", nrow(block_df), "| minutes:",
        round(as.numeric(difftime(Sys.time(), block_start, units = "mins")), 2), "\n")
  }
  result <- do.call(rbind, block_results)
  rownames(result) <- NULL
  cat("\nSimulation complete. Total rows:", nrow(result), "| minutes:",
      round(as.numeric(difftime(Sys.time(), start_time, units = "mins")), 2), "\n")
  result
}

# ==============================================================================
# SECTION 15. SUMMARY STATISTICS
# ==============================================================================

# Calculate:
# Bias
# Relative bias
# MSE
# RMSE
# Mean estimated SE
# Empirical SD
# Coverage probability
# Valid estimation rate
# Boundary rate
# Bootstrap success rate
#
# Coverage is calculated among replications with available intervals.
# The number of available intervals is also reported.

summarize_S2W <- function(results) {
  
  parameters <- c(
    "k",
    "lambda",
    "theta"
  )
  
  groups <- unique(
    
    results[, c(
      "scenario",
      "n",
      "method"
    )]
  )
  
  out <- vector(
    
    "list",
    
    nrow(groups) * length(parameters)
  )
  
  counter <- 0L
  
  for (g in seq_len(nrow(groups))) {
    
    scen <- groups$scenario[g]
    
    nn <- groups$n[g]
    
    meth <- groups$method[g]
    
    sub <- results[
      
      results$scenario == scen &
        
        results$n == nn &
        
        results$method == meth,
      
      ,
      
      drop = FALSE
    ]
    
    for (p in parameters) {
      
      truth <- unname(
        
        true_par_s2w[[scen]][p]
      )
      
      est <- sub[[p]]
      
      se <- sub[[paste0("se_", p)]]
      
      lo <- sub[[paste0("ci_lower_", p)]]
      
      hi <- sub[[paste0("ci_upper_", p)]]
      
      good <- sub$valid &
        
        is.finite(est)
      
      ci_good <- good &
        
        is.finite(lo) &
        
        is.finite(hi) &
        
        lo <= hi
      
      se_good <- good &
        
        is.finite(se)
      
      e <- est[good]
      
      n_valid <- length(e)
      
      n_ci <- sum(ci_good)
      
      bias <- if (n_valid > 0L) {
        
        mean(e - truth)
        
      } else {
        
        NA_real_
      }
      
      mse <- if (n_valid > 0L) {
        
        mean((e - truth)^2)
        
      } else {
        
        NA_real_
      }
      
      empirical_sd <- if (n_valid > 1L) {
        
        stats::sd(e)
        
      } else {
        
        NA_real_
      }
      
      coverage <- if (n_ci > 0L) {
        
        mean(
          
          lo[ci_good] <= truth &
            
            hi[ci_good] >= truth
        )
        
      } else {
        
        NA_real_
      }
      
      boot_rate <- if (meth != "MLE") {
        
        mean(
          
          sub$bootstrap_success,
          
          na.rm = TRUE
        ) / B_BOOT_S2W
        
      } else {
        
        NA_real_
      }
      
      counter <- counter + 1L
      
      out[[counter]] <- data.frame(
        
        scenario = scen,
        
        n = nn,
        
        method = meth,
        
        parameter = p,
        
        true_value = truth,
        
        mean_estimate = if (n_valid > 0L) {
          mean(e)
        } else {
          NA_real_
        },
        
        bias = bias,
        
        relative_bias = if (truth != 0) {
          bias / truth
        } else {
          NA_real_
        },
        
        mse = mse,
        
        rmse = sqrt(mse),
        
        empirical_sd = empirical_sd,
        
        mean_se = if (any(se_good)) {
          mean(se[se_good])
        } else {
          NA_real_
        },
        
        coverage = coverage,
        
        n_valid = n_valid,
        
        n_ci = n_ci,
        
        valid_rate = mean(sub$valid),
        
        boundary_rate = mean(sub$boundary),
        
        bootstrap_success_rate = boot_rate,
        
        stringsAsFactors = FALSE
      )
    }
  }
  
  ans <- do.call(
    
    rbind,
    
    out
  )
  
  rownames(ans) <- NULL
  
  ans
}


# ==============================================================================
# SECTION 16. EXECUTION
# ==============================================================================

# ------------------------------------------------------------------------------
# Step 1: Check the analytic gradient.
# ------------------------------------------------------------------------------

gradient_check <- check_gradient_S2W()


# ------------------------------------------------------------------------------
# Step 2: Set the number of workers.
#
# Recommended starting point for Windows:
# Use 4 workers if your computer has enough physical cores.
#
# Increase only after checking CPU and memory usage.
# ------------------------------------------------------------------------------

N_WORKERS_S2W <- 4L


# ------------------------------------------------------------------------------
# Step 3: Run the simulation.
#
# For the first test, change the settings in Section 10 to:
#
# N_repl_s2w <- 10L
# B_BOOT_S2W <- 20L
#
# For the final simulation, restore your intended settings.
# ------------------------------------------------------------------------------

simulation_results_s2w <- run_simulation_S2W(
  
  workers = N_WORKERS_S2W,
  
  checkpoint_dir = "S2W_checkpoints",
  
  resume = TRUE
)


# ------------------------------------------------------------------------------
# Step 4: Save the full simulation results.
# ------------------------------------------------------------------------------

saveRDS(
  
  simulation_results_s2w,
  
  file = "S2W_simulation_results.rds"
)

utils::write.csv(
  
  simulation_results_s2w,
  
  file = "S2W_simulation_results.csv",
  
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Step 5: Calculate summary statistics.
# ------------------------------------------------------------------------------

simulation_summary_s2w <- summarize_S2W(
  
  simulation_results_s2w
)


# ------------------------------------------------------------------------------
# Step 6: Save summary statistics.
# ------------------------------------------------------------------------------

saveRDS(
  
  simulation_summary_s2w,
  
  file = "S2W_simulation_summary.rds"
)

utils::write.csv(
  
  simulation_summary_s2w,
  
  file = "S2W_simulation_summary.csv",
  
  row.names = FALSE
)


# ------------------------------------------------------------------------------
# Step 7: Display results.
# ------------------------------------------------------------------------------

cat("\nSimulation results:\n")

print(
  
  head(
    
    simulation_results_s2w,
    
    10
  )
)

cat("\nSimulation summary:\n")

print(
  
  head(
    
    simulation_summary_s2w,
    
    15
  )
)


# ==============================================================================
# SECTION 17. DIAGNOSTICS
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Number of results by method
# ------------------------------------------------------------------------------

cat("\nResults by method:\n")

print(
  
  table(
    
    simulation_results_s2w$method
  )
)


# ------------------------------------------------------------------------------
# 2. Valid and invalid fits
# ------------------------------------------------------------------------------

cat("\nValidity by method:\n")

print(
  
  with(
    
    simulation_results_s2w,
    
    table(
      
      method,
      
      valid
    )
  )
)


# ------------------------------------------------------------------------------
# 3. Boundary estimates
# ------------------------------------------------------------------------------

cat("\nBoundary estimates by method:\n")

print(
  
  with(
    
    simulation_results_s2w,
    
    table(
      
      method,
      
      boundary
    )
  )
)


# ------------------------------------------------------------------------------
# 4. Bootstrap success
# ------------------------------------------------------------------------------

cat("\nBootstrap success summary:\n")

print(
  
  summary(
    
    simulation_results_s2w$bootstrap_success[
      simulation_results_s2w$method != "MLE"
    ]
  )
)


# ------------------------------------------------------------------------------
# 5. Missing MLE standard errors
# ------------------------------------------------------------------------------

mle_rows <- simulation_results_s2w$method == "MLE"

cat("\nValid MLE fits with missing standard errors:\n")

print(
  
  sum(
    
    mle_rows &
      
      simulation_results_s2w$valid &
      
      !is.finite(simulation_results_s2w$se_k)
  )
)


# ------------------------------------------------------------------------------
# 6. Coverage summary
# ------------------------------------------------------------------------------

cat("\nCoverage probabilities:\n")

print(
  
  simulation_summary_s2w[, c(
    
    "scenario",
    
    "n",
    
    "method",
    
    "parameter",
    
    "coverage",
    
    "n_ci"
  )]
)




# ==============================================================================
# SECTION 18. SUMMARY COMPUTATIONS (SHARED CORE + WIDE / LONG WRAPPERS)
# ==============================================================================

required_summary_pkgs <- c("dplyr", "tidyr", "knitr")
for (pkg in required_summary_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(dplyr)
library(tidyr)

# ------------------------------------------------------------------------------
# 1.  SHARED CORE: reshape + join truth (used by BOTH wide and long summaries)
# ------------------------------------------------------------------------------
build_long_estimates <- function(sim_res, true_par_list) {
  long_k <- sim_res %>% select(scenario, n, replication, method, valid,
                               estimate = k, se = se_k,
                               ci_lower = ci_lower_k, ci_upper = ci_upper_k) %>% mutate(param = "k")
  long_lambda <- sim_res %>% select(scenario, n, replication, method, valid,
                                    estimate = lambda, se = se_lambda,
                                    ci_lower = ci_lower_lambda, ci_upper = ci_upper_lambda) %>% mutate(param = "lambda")
  long_theta <- sim_res %>% select(scenario, n, replication, method, valid,
                                   estimate = theta, se = se_theta,
                                   ci_lower = ci_lower_theta, ci_upper = ci_upper_theta) %>% mutate(param = "theta")
  
  df_long <- bind_rows(long_k, long_lambda, long_theta)
  truth_df <- do.call(rbind, lapply(names(true_par_list), function(scen) {
    tp <- true_par_list[[scen]]
    data.frame(scenario = scen, param = c("k", "lambda", "theta"),
               truth = as.numeric(c(tp["k"], tp["lambda"], tp["theta"])),
               stringsAsFactors = FALSE)
  }))
  df_long %>% left_join(truth_df, by = c("scenario", "param"))
}

# ------------------------------------------------------------------------------
# 2.  WIDE SUMMARY  (feeds Section 8 LaTeX tables)
#      → one row per (scenario, n, param)
# ------------------------------------------------------------------------------
summarize_simulation_results_wide <- function(sim_res, true_par_list) {
  
  df_long <- build_long_estimates(sim_res, true_par_list)
  
  metrics <- df_long %>%
    group_by(scenario, n, param, method) %>%
    summarise(
      N_fit  = sum(valid & is.finite(estimate)),
      Bias   = mean(estimate[valid & is.finite(estimate)] -
                      truth   [valid & is.finite(estimate)], na.rm = TRUE),
      MSE    = mean((estimate[valid & is.finite(estimate)] -
                       truth   [valid & is.finite(estimate)])^2, na.rm = TRUE),
      RMSE   = sqrt(MSE),
      Emp_SD = sd(estimate[valid & is.finite(estimate)], na.rm = TRUE),
      N_CI = sum(valid & is.finite(estimate) & is.finite(ci_lower) & is.finite(ci_upper)),
      
      # Coverage is calculated from the actual interval stored for each fit:
      # Wald intervals for MLE and bootstrap percentile intervals otherwise.
      CP95 = {
        keep <- valid & is.finite(estimate) & is.finite(ci_lower) & is.finite(ci_upper)
        if (any(keep)) mean(ci_lower[keep] <= truth[keep] & ci_upper[keep] >= truth[keep]) else NA_real_
      },
      .groups = "drop"
    )
  
  best_estimators <- metrics %>%
    group_by(scenario, n, param) %>%
    slice_min(order_by = RMSE, n = 1, with_ties = FALSE) %>%
    select(scenario, n, param,
           Best_Est = method, Best_Emp_SD = Emp_SD, Best_CP95 = CP95)
  
  wide_bias <- metrics %>%
    pivot_wider(id_cols = c(scenario, n, param),
                names_from = method, values_from = Bias,
                names_prefix = "Bias_")
  
  wide_rmse <- metrics %>%
    pivot_wider(id_cols = c(scenario, n, param),
                names_from = method, values_from = RMSE,
                names_prefix = "RMSE_")
  
  wide_bias %>%
    left_join(wide_rmse,       by = c("scenario", "n", "param")) %>%
    left_join(best_estimators, by = c("scenario", "n", "param")) %>%
    arrange(scenario, n, factor(param, levels = c("k", "lambda", "theta")))
}

# ------------------------------------------------------------------------------
# 3.  LONG SUMMARY  (feeds Section 7 MSE plots)
#      → one row per (scenario, n, method, param); needs only Bias / MSE / RMSE
# ------------------------------------------------------------------------------
summarize_simulation_results_long <- function(sim_res, true_par_list) {
  build_long_estimates(sim_res, true_par_list) %>%
    group_by(scenario, n, method, param) %>%
    summarise(
      N_fit = sum(valid & is.finite(estimate)),
      Bias  = mean(estimate[valid & is.finite(estimate)] - truth[valid & is.finite(estimate)], na.rm = TRUE),
      MSE   = mean((estimate[valid & is.finite(estimate)] - truth[valid & is.finite(estimate)])^2, na.rm = TRUE),
      RMSE  = sqrt(MSE),
      .groups = "drop"
    ) %>% as.data.frame()
}


# ------------------------------------------------------------------------------
# 4.  Run both summaries
# ------------------------------------------------------------------------------
simulation_summary_wide <- summarize_simulation_results_wide(simulation_results_s2w, true_par_s2w)
simulation_summary      <- summarize_simulation_results_long(simulation_results_s2w, true_par_s2w)




# ==============================================================================
# SECTION 19. HIGH-QUALITY MSE PLOTS FOR ALL SCENARIOS
# ==============================================================================

library(ggplot2)

# Fixed method palette — explicit, not palette-dependent
METHOD_LEVELS <- c("MLE", "LS", "WLS", "AD", "CvM")
METHOD_COLORS <- c(
  MLE = "#E41A1C", LS  = "#377EB8", WLS = "#4DAF4A",
  AD  = "#984EA3", CvM = "#FF7F00"
)
METHOD_SHAPES <- c(MLE = 16, LS = 17, WLS = 15, AD = 18, CvM = 3)

# ------------------------------------------------------------------------------
# Plotting function: LaTeX math in facet strips via a facet_grid labeller
# ------------------------------------------------------------------------------
plot_scenario_mse <- function(summary_df, scen_name) {
  
  df_sub <- summary_df %>%
    filter(scenario == scen_name) %>%
    mutate(
      # Keep param as a character for the labeller; do NOT put expression() here
      param  = factor(param, levels = c("k", "lambda", "theta")),
      method = factor(method, levels = METHOD_LEVELS)
    )
  
  # labeller: maps "k" -> "MSE(k)", "lambda" -> "MSE(λ)", "theta" -> "MSE(θ)"
  param_labeller <- as_labeller(
    c(
      k      = "MSE(k)",
      lambda = "MSE(lambda)",
      theta  = "MSE(theta)"
    ),
    default = label_parsed
  )
  
  ggplot(df_sub, aes(x = n, y = MSE,
                     color = method, shape = method, group = method)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.8) +
    facet_wrap(~ param, scales = "free_y", labeller = param_labeller) +
    scale_x_continuous(breaks = sort(unique(df_sub$n))) +
    scale_color_manual(values = METHOD_COLORS, drop = FALSE) +
    scale_shape_manual(values = METHOD_SHAPES, drop = FALSE) +
    labs(x = "Sample Size (n)", y = "MSE",
         color = "Estimator", shape = "Estimator") +
    theme_bw(base_size = 12) +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold",
                                      margin = margin(b = 10)),
      legend.position  = "bottom",
      legend.title     = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text       = element_text(face = "bold")
    )
}

# ------------------------------------------------------------------------------
# Build plot list + preview
# ------------------------------------------------------------------------------
if (!exists("simulation_summary")) {
  simulation_summary <- summarize_simulation_results_long(
    simulation_results_s2w, true_par_s2w
  )
}

plots_list <- lapply(names(true_par_s2w),
                     function(s) plot_scenario_mse(simulation_summary, s))
names(plots_list) <- names(true_par_s2w)

if ("I" %in% names(plots_list)) print(plots_list[["I"]])

### Check the rest
if ("II" %in% names(plots_list)) print(plots_list[["II"]])
if ("III" %in% names(plots_list)) print(plots_list[["III"]])
if ("IV" %in% names(plots_list)) print(plots_list[["IV"]])

# ------------------------------------------------------------------------------
# Export graphs (PDF + 200-DPI PNG) into outputs/
# ------------------------------------------------------------------------------
output_dir <- "outputs"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

for (scen_name in names(plots_list)) {
  
  p <- plots_list[[scen_name]]
  
  pdf_path <- file.path(output_dir,
                        paste0("S2W_MSE_Scenario_", scen_name, ".pdf"))
  pdf(file = pdf_path, width = 10, height = 5); print(p); dev.off()
  
  png_path <- file.path(output_dir,
                        paste0("S2W_MSE_Scenario_", scen_name, ".png"))
  png(filename = png_path, width = 2400, height = 1200, res = 200)
  print(p); dev.off()
  
  cat("Saved graphs for Scenario", scen_name,
      "->", pdf_path, "and", png_path, "\n")
}


# ==============================================================================
# SECTION 20. LATEX WIDE SUMMARY TABLE EXPORT
# ==============================================================================

generate_latex_wide_table <- function(summary_wide_df, scen_name, true_par_list,
                                      N_repl = if (exists("N_repl_s2w"))
                                        N_repl_s2w else 500) { 
  # --- 1. True parameters for this scenario ---
  tp         <- true_par_list[[scen_name]]
  k_val      <- as.numeric(tp["k"])
  lambda_val <- as.numeric(tp["lambda"])
  theta_val  <- as.numeric(tp["theta"])
  
  # --- 2. Build df_sub  (THIS WAS MISSING) ---
  df_sub <- summary_wide_df %>%
    filter(scenario == scen_name) %>%
    select(
      n, Parameter = param, Best_Est,
      MLE_Bias = Bias_MLE, MLE_RMSE = RMSE_MLE,
      LS_Bias  = Bias_LS,  LS_RMSE  = RMSE_LS,
      WLS_Bias = Bias_WLS, WLS_RMSE = RMSE_WLS,
      AD_Bias  = Bias_AD,  AD_RMSE  = RMSE_AD,
      CvM_Bias = Bias_CvM, CvM_RMSE = RMSE_CvM,
      Emp_SD   = Best_Emp_SD, CP95 = Best_CP95
    ) %>%
    arrange(n, factor(Parameter, levels = c("k", "lambda", "theta")))
  
  # --- 3. Caption (values read from true_par_list; precision preserved) ---
  fmt_par <- function(x) {
    s <- sprintf("%.3f", x)
    s <- sub("0+$", "", s)
    s <- sub("\\.$", "", s)
    s
  }
  
  caption_str <- sprintf(
    paste0(
      "Monte Carlo simulation results for the S2-Weibull distribution in Scenario %s ",
      "with true parameters $(k,\\lambda,\\theta) = (%s, %s, %s)$ across $N = %d$ ",
      "replications per cell. The 'Best Est.' column indicates the estimator with the ",
      "lowest RMSE, which is bolded. The bias and RMSE are reported, and the empirical ",
      "standard deviation and the 95\\%% coverage probability are calculated based on ",
      "the best method."
    ),
    scen_name,
    fmt_par(k_val), fmt_par(lambda_val), fmt_par(theta_val),
    as.integer(N_repl)
  )
  
  # --- 4. Preamble ---
  latex_code <- paste0(
    "\\begin{table}[!htbp]\n",
    "\t\\centering\n",
    "\t\\caption{", caption_str, "}\n",
    "\t\\label{tab:s2w_scenario_", tolower(scen_name), "}\n",
    "\t\\small\n",
    "\t\\setlength{\\tabcolsep}{4pt}\n",
    "\t\\resizebox{\\textwidth}{!}{%\n",
    "\t\t\\begin{tabular}{cll *{10}{r} rr}\n",
    "\t\t\t\\toprule\n",
    "\t\t\t\\multirow{2}{*}{$n$} & \\multirow{2}{*}{Param} & \\multirow{2}{*}{Best Est.}\n",
    "\t\t\t  & \\multicolumn{2}{c}{MLE} & \\multicolumn{2}{c}{LS}\n",
    "\t\t\t  & \\multicolumn{2}{c}{WLS} & \\multicolumn{2}{c}{AD}\n",
    "\t\t\t  & \\multicolumn{2}{c}{CvM}\n",
    "\t\t\t  & \\multirow{2}{*}{Emp.\\ SD} & \\multirow{2}{*}{CP$_{95}$} \\\\\n",
    "\t\t\t\\cmidrule(lr){4-5} \\cmidrule(lr){6-7} \\cmidrule(lr){8-9}\n",
    "\t\t\t\\cmidrule(lr){10-11} \\cmidrule(lr){12-13}\n",
    "\t\t\t & & & Bias & RMSE & Bias & RMSE & Bias & RMSE & Bias & RMSE & Bias & RMSE & (best) & (best) \\\\\n",
    "\t\t\t\\midrule\n"
  )
  
  methods <- c("MLE", "LS", "WLS", "AD", "CvM")
  
  # --- 5. Body rows (uses df_sub) ---
  for (i in seq_len(nrow(df_sub))) {
    
    row <- df_sub[i, ]
    
    rmse_vals <- c(
      MLE = row$MLE_RMSE,
      LS  = row$LS_RMSE,
      WLS = row$WLS_RMSE,
      AD  = row$AD_RMSE,
      CvM = row$CvM_RMSE
    )
    
    fmt_bias <- sprintf("%.3f", c(row$MLE_Bias, row$LS_Bias, row$WLS_Bias,
                                  row$AD_Bias,  row$CvM_Bias))
    fmt_rmse <- sprintf("%.3f", rmse_vals)
    fmt_sd   <- sprintf("%.3f", row$Emp_SD)
    fmt_cp95 <- sprintf("%.3f", row$CP95)
    
    fmt_bias[fmt_bias == "-0.000"] <- "0.000"
    fmt_rmse[fmt_rmse == "-0.000"] <- "0.000"
    
    best_idx <- match(row$Best_Est, methods)
    
    if (!is.na(best_idx)) {
      fmt_rmse[best_idx] <- paste0("\\textbf{", fmt_rmse[best_idx], "}")
      best_est_cell      <- paste0("\\textbf{", row$Best_Est, "}")
    } else {
      best_est_cell <- as.character(row$Best_Est)
      warning(sprintf(
        "No matching best estimator for scenario %s, n = %d, param = %s",
        scen_name, row$n, row$Parameter
      ))
    }
    
    param_tex <- switch(
      row$Parameter,
      "k"      = "$k$",
      "lambda" = "$\\lambda$",
      "theta"  = "$\\theta$",
      row$Parameter
    )
    
    latex_code <- paste0(
      latex_code,
      sprintf(
        "\t\t\t%d & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\\n",
        row$n, param_tex, best_est_cell,
        fmt_bias[1], fmt_rmse[1],
        fmt_bias[2], fmt_rmse[2],
        fmt_bias[3], fmt_rmse[3],
        fmt_bias[4], fmt_rmse[4],
        fmt_bias[5], fmt_rmse[5],
        fmt_sd, fmt_cp95
      )
    )
  }
  
  # --- 6. Closing ---
  latex_code <- paste0(
    latex_code,
    "\t\t\t\\bottomrule\n",
    "\t\t\\end{tabular}%\n",
    "\t}\n",
    "\\end{table}\n"
  )
  
  return(latex_code)
}

# Preview Scenario I in the console
cat(generate_latex_wide_table(simulation_summary_wide, "I", true_par_s2w))

##check
cat(generate_latex_wide_table(simulation_summary_wide, "II", true_par_s2w))
cat(generate_latex_wide_table(simulation_summary_wide, "III", true_par_s2w))
cat(generate_latex_wide_table(simulation_summary_wide, "IV", true_par_s2w))


# ==============================================================================
# EXPORT ALL WIDE LATEX SUMMARY TABLES TO STANDALONE .TEX FILES
# ==============================================================================

export_latex_tables <- function(summary_wide_df, true_par_list,
                                output_dir = "outputs") {
  
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  for (scen_name in names(true_par_list)) {
    
    latex_table_code <- generate_latex_wide_table(
      summary_wide_df = summary_wide_df,
      scen_name       = scen_name,
      true_par_list   = true_par_list
    )
    
    file_path <- file.path(
      output_dir,
      paste0("S2W_Table_Scenario_", scen_name, ".tex")
    )
    
    writeLines(latex_table_code, con = file_path)
    
    cat("Saved LaTeX table for Scenario", scen_name, "->", file_path, "\n")
  }
}

# Run the export
export_latex_tables(
  summary_wide_df = simulation_summary_wide,
  true_par_list   = true_par_s2w
)



#########################################
#########################################

# ==============================================================================
# ADDITIONAL MLE SIMULATIONS: SMALL-n, RIGHT CENSORING, LARGE LAMBDA, BOUNDARY
# (Paste after Section 4 of S2W_simulation_bootstrap_revised.R)
# ==============================================================================

# Calibrate Exponential censoring rate gamma so P(C < T) approx target_cens
calibrate_exp_cens_rate <- function(k, lambda, theta, target_cens, n_mc = 20000L) {
  if (target_cens <= 0) return(0)
  t_mc <- rS2W(n_mc, k = k, lambda = lambda, theta = theta)
  f <- function(rate) mean(rexp(n_mc, rate = rate) < t_mc) - target_cens
  uniroot(f, interval = c(1e-6, 100), tol = 1e-4)$root
}

extra_scenarios <- data.frame(
  label       = c("Small-n (0% cens)", "Small-n (15% cens)", "Small-n (30% cens)",
                  "Large lambda",      "Boundary (lam=0)",   "Near upper (lam=25)"),
  n           = c(30L, 50L, 50L, 75L, 100L, 100L),
  k           = c(1.25, 1.25, 1.25, 1.25, 1.25, 1.25),
  lambda      = c(3.0,  3.0,  3.0,  15.0, 0.0,  25.0),
  theta       = c(1.0,  1.0,  1.0,  1.0,  1.0,  1.0),
  target_cens = c(0.00, 0.15, 0.30, 0.00, 0.00, 0.00),
  stringsAsFactors = FALSE
)

N_extra <- 500L  

# ------------------------------------------------------------------------------
# For a quick pilot, temporarily use:
#
#  N_extra <- 100L 
#
# For a larger pilot:
#
# Restore the final settings before the final run.
# ------------------------------------------------------------------------------

set.seed(2026L)

extra_summary <- lapply(seq_len(nrow(extra_scenarios)), function(i) {
  sc <- extra_scenarios[i, ]
  tp <- c(k = sc$k, lambda = sc$lambda, theta = sc$theta)
  rate_c <- calibrate_exp_cens_rate(sc$k, sc$lambda, sc$theta, sc$target_cens)
  
  est_mat   <- matrix(NA_real_, N_extra, 3L, dimnames = list(NULL, c("k", "lambda", "theta")))
  wald_cov  <- matrix(NA,       N_extra, 3L)
  prof_cov  <- rep(NA, N_extra)
  bnd_lo    <- rep(FALSE, N_extra)
  bnd_hi    <- rep(FALSE, N_extra)
  valid_vec <- rep(FALSE, N_extra)
  
  for (r in seq_len(N_extra)) {
    t_sim <- rS2W(sc$n, k = sc$k, lambda = sc$lambda, theta = sc$theta)
    if (rate_c > 0) {
      c_sim <- rexp(sc$n, rate = rate_c)
      x <- pmin(t_sim, c_sim)
      d <- as.integer(t_sim <= c_sim)
    } else {
      x <- t_sim
      d <- rep(1L, sc$n)
    }
    
    fit <- tryCatch(fit_S2W_sim(x, d, tp), error = function(e) NULL)
    if (!is.null(fit) && isTRUE(fit$valid)) {
      valid_vec[r] <- TRUE
      p <- as.numeric(fit$par)
      est_mat[r, ] <- p
      bnd_lo[r] <- p[2] < 1e-4
      bnd_hi[r] <- p[2] > (LAMBDA_MAX_S2W - 1e-4)
      
      # Wald CI (complete cases use observed_info_SE_S2W_MLE; censored uses numDeriv on nll_S2W)
      nll_nat <- function(par) nll_S2W(c(log(par[1]), log(par[2] + 0), par[3])[c(1, 3, 2)], x, d)
      H <- tryCatch(numDeriv::hessian(function(par) nll_S2W(c(log(par[1]), log(par[3]), par[2]), x, d), p),
                    error = function(e) NULL)
      if (!is.null(H) && all(is.finite(H))) {
        V <- tryCatch(solve((H + t(H)) / 2), error = function(e) NULL)
        if (!is.null(V) && all(is.finite(diag(V))) && all(diag(V) > 0)) {
          se <- sqrt(diag(V))
          wald_cov[r, ] <- (p - 1.96 * se <= tp) & (p + 1.96 * se >= tp)
        }
      }
      
      # Profile-likelihood CI for lambda
      pci <- tryCatch(profile_CI_lambda_S2W(x, d, fit, level = 0.95, grid_length = 101L),
                      error = function(e) NULL)
      if (!is.null(pci) && is.finite(pci$lower) && is.finite(pci$upper)) {
        prof_cov[r] <- (pci$lower <= sc$lambda) && (pci$upper >= sc$lambda)
      }
    }
  }
  
  data.frame(
    Scenario   = sc$label,
    n          = sc$n,
    Cens       = sc$target_cens,
    N_valid    = sum(valid_vec),
    Bnd_0      = sum(bnd_lo, na.rm = TRUE),
    Bnd_27     = sum(bnd_hi, na.rm = TRUE),
    Bias_lam   = mean(est_mat[, "lambda"] - sc$lambda, na.rm = TRUE),
    RMSE_lam   = sqrt(mean((est_mat[, "lambda"] - sc$lambda)^2, na.rm = TRUE)),
    WaldCP_lam = mean(wald_cov[, 2], na.rm = TRUE),
    ProfCP_lam = mean(prof_cov, na.rm = TRUE)
  )
})

extra_summary_df <- do.call(rbind, extra_summary)
print(extra_summary_df, digits = 3)




############################################################
#########################################################


# ==============================================================================
# FIGURES FOR S2W PAPER
# ==============================================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Install ggplot2: install.packages('ggplot2')")
}
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Install patchwork: install.packages('patchwork')")
}

library(ggplot2)
library(patchwork)

if (!exists("h_S2W") || !exists("f_S2W")) {
  stop("Source the main analysis file first (Sections 1-3).")
}

# ------------------------------------------------------------------------------
# Figure 1: Hazard rate behaviour, 2x2 panel
# ------------------------------------------------------------------------------

scenarios <- list(
  I   = list(k = 0.75, lambda = 0.75, theta = 1.0, title = "I: weak deformation"),
  II  = list(k = 1.25, lambda = 2.0, theta = 1.0,  title = "II: moderate deformation"),
  III = list(k = 0.75, lambda = 6.0, theta = 0.75,   title = "III: strong deformation"),
  IV  = list(k = 1.25, lambda = 3.0, theta = 5.0,  title = "IV: moderate deformation, large scale")
)


make_hazard_panel <- function(scen) {
  tp <- scenarios[[scen]]
  k   <- tp$k
  lam <- tp$lambda
  th  <- tp$theta
  
  # Standardize x-axis: Use a fixed range for all panels so shapes are comparable
  x <- seq(1e-4, 5, length.out = 500)
  
  df <- data.frame(
    x       = rep(x, 2),
    hazard  = c(h_S2W(x, k, th, lam),
                h_S2W(x, k, th, 0)),
    model   = factor(rep(c("S2W", "Weibull (lambda = 0)"), each = length(x)),
                     levels = c("S2W", "Weibull (lambda = 0)"))
  )
  df$hazard[!is.finite(df$hazard) | df$hazard > 50] <- NA
  
  # Use bquote to render Greek symbols correctly in the PDF device
  subtitle_expr <- bquote(k == .(k) * ", " ~ lambda == .(lam) * ", " ~ theta == .(th))
  
  ggplot(df, aes(x = x, y = hazard, colour = model, linetype = model)) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(values = c("S2W" = "#1f77b4",
                                   "Weibull (lambda = 0)" = "grey40")) +
    scale_linetype_manual(values = c("S2W" = "solid",
                                     "Weibull (lambda = 0)" = "dashed")) +
    labs(
      title    = tp$title,
      subtitle = subtitle_expr,      # <--- Use the expression here
      x = "x", y = "hazard h(x)",
      colour = NULL, linetype = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(
      legend.position = "bottom",
      legend.margin = margin(0, 0, 0, 0),
      legend.key.width = unit(1.2, "cm"),
      plot.title = element_text(size = 10, face = "bold"),
      plot.subtitle = element_text(size = 9, colour = "grey30")
    )
}

p1 <- make_hazard_panel("I")
p2 <- make_hazard_panel("II")
p3 <- make_hazard_panel("III")
p4 <- make_hazard_panel("IV")

fig_hazard <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    # title = "S2W hazard rates under the four simulation scenarios",
    #  subtitle = "Solid: S2W; dashed: Weibull baseline (same k and theta).",
    tag_levels = "A"
  )

# Use standard PDF device instead of Cairo
ggsave("fig_s2w_hazard.pdf", fig_hazard, width = 8, height = 6.5, device = "pdf")
ggsave("fig_s2w_hazard.png", fig_hazard, width = 8, height = 6.5, dpi = 300)

cat("Figure 1 saved: fig_s2w_hazard.pdf / .png\n")

# ------------------------------------------------------------------------------
# Figure 2: Densities for the four scenarios, single panel
# ------------------------------------------------------------------------------

x <- seq(1e-4, 20, length.out = 800)


df_dens <- do.call(rbind, lapply(names(scenarios), function(scen) {
  tp <- scenarios[[scen]]
  k <- tp$k; lam <- tp$lambda; th <- tp$theta
  dens <- f_S2W(x, k, th, lam)
  df <- data.frame(x = x, density = dens,
                   scenario = factor(scen, levels = c("I", "II", "III", "IV"),
                                     labels = c("I: weak deformation",
                                                "II: moderate deformation",
                                                "III: strong deformation",
                                                "IV: moderate deformation, large scale")))
  df[is.finite(df$density) & df$density <= 5, ]
}))

fig_density <- ggplot(df_dens, aes(x = x, y = density, colour = scenario)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c("#4daf4a", "#377eb8", "#e41a1c", "#984ea3")) +
  labs(#title = "S2W densities for the four simulation scenarios",
    x = "x", y = "density f(x)", colour = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = c(0.70, 0.70),
        legend.background = element_rect(fill = "white", colour = "grey70"),
        plot.title = element_text(size = 10, face = "bold"))

######################################################## new
# Zoomed density panel over [0, 5] for Figure 2
fig_density_zoom <- fig_density +
  coord_cartesian(xlim = c(0, 5)) +
  labs(title = "Zoomed view: x in [0, 5]") +
  theme(legend.position = "none")

fig_density_combined <- fig_density | fig_density_zoom
ggsave("fig_s2w_density_scenarios.pdf", fig_density_combined, width = 10, height = 4.5, device = "pdf")

####################################################  new 
# Use standard PDF device instead of Cairo
#ggsave("fig_s2w_density_scenarios.pdf", fig_density, width = 7, height = 4.5, device = "pdf")
ggsave("fig_s2w_density_scenarios.png", fig_density, width = 7, height = 4.5, dpi = 300)

cat("Figure 2 saved: fig_s2w_density_scenarios.pdf / .png\n")





