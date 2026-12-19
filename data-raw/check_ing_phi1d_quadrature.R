## Score the optional phi1d sampler against quadrature on the Dobson and
## mtcars Prior_Setup() cases. Not run by R CMD check.
##
##   Rscript data-raw/check_ing_phi1d_quadrature.R
##
## Truncated comparison: envelope sampler, then phi1d on the package window.
## Untruncated comparison: phi1d with ing_truncate = "none", scored against
## quadrature on a wide precision interval whose omitted tails are reported.

pkg_root <- if (file.exists("DESCRIPTION")) "." else "C:/Rpackages/glmbayesCore"
if (requireNamespace("devtools", quietly = TRUE)) {
  devtools::load_all(pkg_root, quiet = TRUE)
} else {
  library(glmbayesCore)
}

old_opts <- options(
  glmbayesCore.ing_sampler = "envelope",
  glmbayesCore.ing_truncate = "package"
)
on.exit(options(old_opts), add = TRUE)

dense_at <- function(y, x, mu, Sigma, shape, rate, psi, n_w) {
  phi <- exp(psi)
  x <- as.matrix(x)
  y <- as.numeric(y)
  mu <- as.numeric(mu)
  P <- solve(Sigma)
  Q <- phi * crossprod(x) + P
  m <- as.numeric(solve(Q, phi * crossprod(x, y) + P %*% mu))
  res <- y - as.numeric(x %*% m)
  S <- phi * sum(res^2) + as.numeric(crossprod(m - mu, P %*% (m - mu)))
  ell <- (shape + n_w / 2) * psi - rate * phi -
    0.5 * as.numeric(determinant(Q, logarithm = TRUE)$modulus) -
    0.5 * S
  list(ell = ell, mean = m, var = diag(solve(Q)), disp = exp(-psi))
}

quadrature_moments <- function(y, x, prior_list, disp_lower, disp_upper,
                               n_grid = 8001L) {
  psi_lo <- if (is.finite(disp_upper) && disp_upper > 0) -log(disp_upper) else -40
  psi_hi <- if (is.finite(disp_lower) && disp_lower > 0) -log(disp_lower) else 40
  mu <- as.numeric(prior_list$mu)
  Sigma <- as.matrix(prior_list$Sigma)
  shape <- as.numeric(prior_list$shape)
  rate <- as.numeric(prior_list$rate)
  n_w <- length(y)
  p <- ncol(as.matrix(x))
  psi <- seq(psi_lo, psi_hi, length.out = n_grid)
  ell <- numeric(n_grid)
  cond_mean <- matrix(NA_real_, n_grid, p)
  cond_var <- matrix(NA_real_, n_grid, p)
  disp <- numeric(n_grid)
  for (i in seq_len(n_grid)) {
    d <- dense_at(y, x, mu, Sigma, shape, rate, psi[i], n_w)
    ell[i] <- d$ell
    cond_mean[i, ] <- d$mean
    cond_var[i, ] <- d$var
    disp[i] <- d$disp
  }
  w <- exp(ell - max(ell))
  trap <- function(v) sum(diff(psi) * (v[-1] + v[-length(v)]) / 2)
  mass <- trap(w)
  dens <- w / mass
  mean_of <- function(v) trap(dens * v)
  second_of <- function(v) trap(dens * v^2)
  beta_mean <- vapply(seq_len(p), function(j) mean_of(cond_mean[, j]), 0)
  beta_second <- vapply(seq_len(p), function(j) {
    mean_of(cond_var[, j] + cond_mean[, j]^2)
  }, 0)
  list(
    tail = max(w[1L], w[n_grid]) / max(w),
    disp_mean = mean_of(disp),
    disp_sd = sqrt(max(second_of(disp) - mean_of(disp)^2, 0)),
    beta_mean = beta_mean,
    beta_sd = sqrt(pmax(beta_second - beta_mean^2, 0)),
    coef_names = colnames(as.matrix(x))
  )
}

score_one <- function(draws, exact_mean, exact_sd) {
  n <- length(draws)
  c(
    z_mean = (mean(draws) - exact_mean) / (sd(draws) / sqrt(n)),
    z_sd = (sd(draws) - exact_sd) / (exact_sd / sqrt(2 * n))
  )
}

report_fit <- function(fit, exact, label) {
  cat(sprintf("\n-- %s --\n", label))
  cat(sprintf("   window [%g, %g], tail density ratio %.3g\n",
              fit$sim_bounds$low, fit$sim_bounds$upp, exact$tail))
  rows <- rbind(
    dispersion = score_one(fit$dispersion, exact$disp_mean, exact$disp_sd),
    t(vapply(seq_len(ncol(fit$coefficients)), function(j) {
      score_one(fit$coefficients[, j], exact$beta_mean[j], exact$beta_sd[j])
    }, c(z_mean = 0, z_sd = 0)))
  )
  rownames(rows) <- c("dispersion", exact$coef_names)
  print(round(rows, 3))
  max(abs(rows))
}

check_case <- function(ps, label, n = 4000L, seed = 360L) {
  prior_list <- list(
    mu = ps$mu, Sigma = ps$Sigma, shape = ps$shape_ING, rate = ps$rate,
    max_disp_perc = 0.99
  )
  cat(sprintf("\n================ %s ================\n", label))

  options(glmbayesCore.ing_sampler = "envelope", glmbayesCore.ing_truncate = "package")
  set.seed(seed)
  env_fit <- rindepNormalGamma_reg(
    n, ps$y, ps$x, prior_list, progbar = FALSE, verbose = FALSE, use_parallel = FALSE
  )
  exact_tr <- quadrature_moments(
    ps$y, ps$x, prior_list, env_fit$sim_bounds$low, env_fit$sim_bounds$upp
  )
  z_env <- report_fit(env_fit, exact_tr, "envelope, package truncation")

  options(glmbayesCore.ing_sampler = "phi1d", glmbayesCore.ing_truncate = "package")
  set.seed(seed)
  phi_tr <- rindepNormalGamma_reg(
    n, ps$y, ps$x, prior_list, progbar = FALSE, verbose = TRUE, use_parallel = FALSE
  )
  if (!isTRUE(all.equal(phi_tr$sim_bounds, env_fit$sim_bounds, tolerance = 1e-8))) {
    stop("phi1d package window does not match the envelope window.", call. = FALSE)
  }
  z_phi_tr <- report_fit(phi_tr, exact_tr, "phi1d, package truncation")

  options(glmbayesCore.ing_sampler = "phi1d", glmbayesCore.ing_truncate = "none")
  set.seed(seed)
  phi_free <- rindepNormalGamma_reg(
    n, ps$y, ps$x, prior_list, progbar = FALSE, verbose = TRUE, use_parallel = FALSE
  )
  exact_free <- quadrature_moments(ps$y, ps$x, prior_list, 0, Inf)
  z_phi_free <- report_fit(phi_free, exact_free, "phi1d, no truncation")

  invisible(c(envelope = z_env, phi_trunc = z_phi_tr, phi_free = z_phi_free))
}

ctl <- c(4.17, 5.58, 5.18, 6.11, 4.50, 4.61, 5.17, 4.53, 5.33, 5.14)
trt <- c(4.81, 4.17, 4.41, 3.59, 5.87, 3.83, 6.03, 4.89, 4.32, 4.69)
group <- gl(2, 10, 20, labels = c("Ctl", "Trt"))
weight <- c(ctl, trt)

scores <- list()
scores$dobson <- check_case(Prior_Setup(weight ~ group), "Dobson, Prior_Setup defaults")
scores$dobson_full <- check_case(
  Prior_Setup(weight ~ group, intercept_source = "full_model", effects_source = "full_model"),
  "Dobson, full_model prior means"
)
data("mtcars", package = "datasets")
mt <- mtcars
mt$c_wt <- as.numeric(scale(mtcars$wt, center = TRUE, scale = FALSE))
mt$c_cyl <- as.numeric(scale(mtcars$cyl, center = TRUE, scale = FALSE))
scores$mtcars <- check_case(
  Prior_Setup(
    mpg ~ c_wt + c_cyl, gaussian(), data = mt,
    intercept_source = "full_model", effects_source = "full_model"
  ),
  "mtcars, full_model prior means"
)

options(glmbayesCore.ing_sampler = "envelope", glmbayesCore.ing_truncate = "none")
none_err <- tryCatch(
  rindepNormalGamma_reg(
    5L, weight, model.matrix(weight ~ group),
    list(mu = rep(0, 2), Sigma = diag(2), shape = 1.6, rate = 0.3),
    progbar = FALSE, verbose = FALSE, use_parallel = FALSE
  ),
  error = function(e) e
)
if (!inherits(none_err, "error")) stop("envelope + none should stop.", call. = FALSE)
cat("\nenvelope + none stopped as required:\n", conditionMessage(none_err), "\n")

options(glmbayesCore.ing_sampler = "phi1d", glmbayesCore.ing_truncate = "package")
ps_block <- Prior_Setup(weight ~ group)
block_msg <- character()
set.seed(1)
withCallingHandlers(
  block_fit <- rindepNormalGamma_reg(
    1L, ps_block$y, ps_block$x,
    list(mu = ps_block$mu, Sigma = ps_block$Sigma,
         shape = ps_block$shape_ING, rate = ps_block$rate),
    progbar = FALSE, verbose = TRUE, use_parallel = FALSE
  ),
  message = function(m) {
    block_msg <<- c(block_msg, conditionMessage(m))
    invokeRestart("muffleMessage")
  }
)
## The block-1 guard keys on n = 1 and progbar = FALSE, so this call must stay
## on the envelope sampler even though the option requests phi1d.
if (any(grepl("sampler = phi1d", block_msg, fixed = TRUE))) {
  stop("block-1 style call used the phi1d sampler.", call. = FALSE)
}
cat("block-1 style call stayed on the envelope sampler; window:",
    block_fit$sim_bounds$low, block_fit$sim_bounds$upp, "\n")

worst <- max(unlist(scores))
cat(sprintf("\nlargest |z| across reported scores: %.3f\n", worst))
if (worst > 4) stop("a sampler score exceeded 4 Monte Carlo standard errors.", call. = FALSE)
