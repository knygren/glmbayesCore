## Stage 4: known-variance rglmerb front door.
## Run from the package root:
##   Rscript tests/cursor_tests/check-rglmerb-known.R
##
## Draw equality against a seed is not required. The C++ samplers do not
## use R seeds. Gaussian calls are checked for the same route as rlmerb().

pkgload::load_all(".", compile = FALSE, quiet = TRUE)

set.seed(1)
J <- 6L
n_per <- 4L
group <- factor(rep(paste0("g", seq_len(J)), each = n_per))
b0 <- stats::setNames(stats::rnorm(J, sd = 0.4), levels(group))

## Gaussian, fixed residual dispersion: same route as rlmerb().
dat_g <- data.frame(group = group)
dat_g$y <- 1 + b0[as.character(group)] + stats::rnorm(length(group), sd = 0.5)
design_g <- model_setup(y ~ (1 | group), data = dat_g, family = gaussian())
pf_g <- stats::setNames(
  list(dNormal(mu = 0, Sigma = matrix(1, 1, 1), dispersion = 1)),
  design_g$groupef.names
)
disp_fixed <- list(dispersion = 0.25)

fit_lmer <- rlmerb(
  n = 4L,
  design = design_g,
  pfamily_list = pf_g,
  dispprior_list = disp_fixed,
  progbar = FALSE,
  verbose = FALSE
)
fit_fixed <- rglmerb(
  n = 4L,
  design = design_g,
  pfamily_list = pf_g,
  dispprior_list = disp_fixed,
  family = gaussian(),
  progbar = FALSE,
  verbose = FALSE
)
stopifnot(inherits(fit_fixed, "rglmerb"))
stopifnot(all(is.finite(unlist(fit_fixed$popef))))
stopifnot(identical(
  fit_fixed$convergence_info$sim_method_used,
  fit_lmer$convergence_info$sim_method_used
))
stopifnot(identical(
  fit_fixed$convergence_info$draw_engine,
  fit_lmer$convergence_info$draw_engine
))

## Gaussian, pooled dGamma(): exact pooled sampler, m_convergence = 1.
disp_pool <- dGamma(shape = 2, rate = 1, beta = 0)
fit_pool <- rglmerb(
  n = 4L,
  design = design_g,
  pfamily_list = pf_g,
  dispprior_list = disp_pool,
  family = gaussian(),
  progbar = FALSE,
  verbose = FALSE
)
stopifnot(identical(fit_pool$m_convergence, 1L) || identical(fit_pool$m_convergence, 1))
stopifnot(identical(fit_pool$convergence_info$draw_engine, "lmm_pooled_sigma2_iid"))
stopifnot(all(is.finite(fit_pool$group.dispersion)))

## Poisson known variance, default Newton top-up.
dat_p <- data.frame(group = group)
dat_p$y <- stats::rpois(length(group), lambda = exp(1.1 + b0[as.character(group)]))
design_p <- model_setup(y ~ (1 | group), data = dat_p, family = poisson())
pf_p <- stats::setNames(
  list(dNormal(mu = 0, Sigma = matrix(1, 1, 1), dispersion = 1)),
  design_p$groupef.names
)
fit_p <- rglmerb(
  n = 4L,
  design = design_p,
  pfamily_list = pf_p,
  family = poisson(),
  progbar = FALSE,
  verbose = FALSE
)
stopifnot(inherits(fit_p, "rglmerb"))
stopifnot(all(is.finite(unlist(fit_p$popef))))
stopifnot(identical(fit_p$convergence_info$draw_engine, "rGLMM_sweep_cpp"))
stopifnot(isTRUE(fit_p$newton), isTRUE(fit_p$gradient))

## Estimated variance is not supported yet.
pf_est <- pf_p
pf_est[[1L]] <- dIndependent_Normal_Gamma(
  mu = 0,
  Sigma = matrix(1, 1, 1),
  shape = 3,
  rate = 2,
  disp_lower = 0.2,
  disp_upper = 1 / stats::qgamma(0.01, shape = 3, rate = 2)
)
rejected <- tryCatch(
  rglmerb(
    n = 2L,
    design = design_p,
    pfamily_list = pf_est,
    family = poisson(),
    progbar = FALSE,
    verbose = FALSE
  ),
  error = function(e) e
)
stopifnot(inherits(rejected, "error"))
stopifnot(grepl("not supported yet", conditionMessage(rejected), fixed = TRUE))

cat("known-variance rglmerb checks passed\n")
