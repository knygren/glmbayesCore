## Stage 5: simulate = FALSE point estimates and rglmerb methods.
## Run from the package root:
##   Rscript tests/cursor_tests/check-rglmerb-point-methods.R
##
## Draw equality against a seed is not required. The C++ samplers do not
## use R seeds. Point estimates are deterministic.

pkgload::load_all(".", compile = FALSE, quiet = TRUE)

set.seed(1)
J <- 6L
n_per <- 4L
group <- factor(rep(paste0("g", seq_len(J)), each = n_per))
b0 <- stats::setNames(stats::rnorm(J, sd = 0.4), levels(group))

## Gaussian joint mode.
dat_g <- data.frame(group = group)
dat_g$y <- 1 + b0[as.character(group)] + stats::rnorm(length(group), sd = 0.5)
design_g <- model_setup(y ~ (1 | group), data = dat_g, family = gaussian())
pf_g <- stats::setNames(
  list(dNormal(mu = 0, Sigma = matrix(1, 1, 1), dispersion = 1)),
  design_g$groupef.names
)
disp_fixed <- list(dispersion = 0.25)

fit_g <- rglmerb(
  n = 4L,
  design = design_g,
  pfamily_list = pf_g,
  dispprior_list = disp_fixed,
  family = gaussian(),
  simulate = FALSE,
  verbose = FALSE
)
stopifnot(inherits(fit_g, "rglmerb"))
stopifnot(is.null(fit_g$popef), is.null(fit_g$groupef))
stopifnot(all(is.finite(unlist(fit_g$popef.mode))))
stopifnot(all(is.finite(unlist(fit_g$groupef.mode))))
stopifnot(isTRUE(fit_g$icm_info$converged))

fit_g2 <- rglmerb(
  n = 4L,
  design = design_g,
  pfamily_list = pf_g,
  dispprior_list = disp_fixed,
  family = gaussian(),
  simulate = FALSE,
  verbose = FALSE
)
stopifnot(isTRUE(all.equal(fit_g$popef.mode, fit_g2$popef.mode)))
stopifnot(isTRUE(all.equal(fit_g$groupef.mode, fit_g2$groupef.mode)))

## Poisson joint mode.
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
  simulate = FALSE,
  verbose = FALSE
)
stopifnot(inherits(fit_p, "rglmerb"))
stopifnot(is.null(fit_p$popef), is.null(fit_p$groupef))
stopifnot(all(is.finite(unlist(fit_p$popef.mode))))
stopifnot(all(is.finite(unlist(fit_p$groupef.mode))))
stopifnot(isTRUE(fit_p$icm_info$converged))

## Estimated variance is not supported yet on the point path.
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
    simulate = FALSE,
    verbose = FALSE
  ),
  error = function(e) e
)
stopifnot(inherits(rejected, "error"))
stopifnot(grepl("not supported yet", conditionMessage(rejected), fixed = TRUE))

## summary() on a simulated known-variance fit.
fit_sim <- rglmerb(
  n = 8L,
  design = design_p,
  pfamily_list = pf_p,
  family = poisson(),
  progbar = FALSE,
  verbose = FALSE
)
sm <- summary(fit_sim)
stopifnot(inherits(sm, "summary.rlmerb"))
stopifnot(is.numeric(sm$n), length(sm$n) == 1L, sm$n >= 8)
stopifnot(identical(as.integer(sm$n), nrow(fit_sim$popef[[1L]])))
stopifnot(all(is.finite(unlist(sm$popef_overview))))
invisible(capture.output(print(sm)))

cat("rglmerb point-estimate and method checks passed\n")
