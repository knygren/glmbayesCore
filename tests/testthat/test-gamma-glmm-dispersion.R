## Gamma GLMM: the fixed observation-level dispersion reaches the posterior
## mode (ICM) step. glmbayesCore 0.7.0 required a dispersion for Gamma in
## .lmebayes_resolve_group_dispersion() but rejected it in
## glmerb_posterior_mode(), so no Gamma GLMM could be fitted.

gamma_glmm_data <- function() {
  set.seed(20261225)
  J   <- 8L
  n_j <- 40L
  g   <- factor(rep(sprintf("g%02d", seq_len(J)), each = n_j))
  b   <- stats::rnorm(J, 0, 0.3)
  mu  <- exp(1 + b[as.integer(g)])
  y   <- stats::rgamma(length(g), shape = 2, rate = 2 / mu)  # phi = 1/2
  data.frame(y = y, g = g)
}

test_that("rglmerb(simulate = FALSE) runs for Gamma with a fixed dispersion", {
  dat  <- gamma_glmm_data()
  form <- y ~ 1 + (1 | g)
  fam  <- Gamma(link = "log")

  ## glmmTMB reference: maximum-likelihood phi, used consistently (glmer's
  ## Gamma phi is moment-type and its RX covariance is scaled by it, which
  ## makes lme4 warn when the two covariances are compared).
  ref <- glmmTMB::glmmTMB(form, data = dat, family = fam)
  phi <- stats::sigma(ref)^2

  design <- model_setup(form, data = dat, family = fam)
  ps     <- Prior_Setup_GLMM(form, data = dat, family = fam, pop.pwt = 0.01)

  pt <- rglmerb(
    design         = design,
    pfamily_list   = pfamily_list(ps),
    family         = fam,
    dispprior_list = phi,
    simulate       = FALSE,
    verbose        = FALSE
  )
  mode_int <- unname(unlist(pt$popef.mode))[1L]
  se_int   <- sqrt(diag(as.matrix(stats::vcov(ref)$cond)))[1L]
  expect_true(is.finite(mode_int))
  expect_lt(abs(mode_int - unname(glmmTMB::fixef(ref)$cond)[1L]), 3 * se_int)
})

test_that("Gamma without a dispersion is rejected with a clear error", {
  dat  <- gamma_glmm_data()
  form <- y ~ 1 + (1 | g)
  fam  <- Gamma(link = "log")
  design <- model_setup(form, data = dat, family = fam)
  ps     <- Prior_Setup_GLMM(form, data = dat, family = fam, pop.pwt = 0.01)

  expect_error(
    rglmerb(
      design       = design,
      pfamily_list = pfamily_list(ps),
      family       = fam,
      simulate     = FALSE,
      verbose      = FALSE
    ),
    "group.dispersion"
  )
})

test_that("Gamma: priors and dispersion come from a glmmTMB reference fit", {
  skip_if_not_installed("glmmTMB")
  dat  <- gamma_glmm_data()
  form <- y ~ 1 + (1 | g)
  fam  <- Gamma(link = "log")

  design <- model_setup(form, data = dat, family = fam)
  expect_s3_class(design$glmmTMB_fit, "glmmTMB")

  ps <- Prior_Setup_GLMM(form, data = dat, family = fam, pop.pwt = 0.01)
  expect_identical(ps$calibration_source, "glmmTMB")

  ref <- glmmTMB::glmmTMB(form, data = dat, family = fam)
  expect_equal(as.numeric(ps$group.dispersion), stats::sigma(ref)^2,
               tolerance = 1e-6)
  expect_match(attr(ps$group.dispersion, "source"), "glmmTMB")

  ## The returned dispersion is accepted by the sampler front end.
  pt <- rglmerb(
    design         = design,
    pfamily_list   = pfamily_list(ps),
    family         = fam,
    dispprior_list = ps$group.dispersion,
    simulate       = FALSE,
    verbose        = FALSE
  )
  expect_true(all(is.finite(unlist(pt$popef.mode))))
})

test_that("Poisson and binomial calibrate from a glmmTMB reference fit", {
  set.seed(1)
  dat <- data.frame(g = factor(rep(1:8, each = 30)))
  eta <- 1 + stats::rnorm(8, 0, 0.3)[as.integer(dat$g)]
  dat$y <- stats::rpois(nrow(dat), exp(eta))
  design <- model_setup(y ~ 1 + (1 | g), data = dat, family = poisson())
  expect_s3_class(design$glmmTMB_fit, "glmmTMB")
  ps <- Prior_Setup_GLMM(y ~ 1 + (1 | g), data = dat, family = poisson(),
                         pop.pwt = 0.01)
  expect_identical(ps$calibration_source, "glmmTMB")
  expect_null(ps$group.dispersion)

  dat$yb <- stats::rbinom(nrow(dat), 1, stats::plogis(eta - 1))
  for (lnk in c("logit", "probit")) {
    ps_b <- Prior_Setup_GLMM(yb ~ 1 + (1 | g), data = dat,
                             family = binomial(link = lnk), pop.pwt = 0.01)
    expect_identical(ps_b$calibration_source, "glmmTMB")
    expect_null(ps_b$group.dispersion)
  }
})

test_that("Gaussian with dispformula = ~1 keeps the lmer reference fit", {
  design <- model_setup(Reaction ~ Days + (Days || Subject),
                        data = lme4::sleepstudy)
  expect_null(design$glmmTMB_fit)
})

test_that("glmmTMB reference formula: (a || g) becomes diag(a | g)", {
  f  <- glmbayesCore:::.lmebayes_glmmtmb_formula(y ~ x + (1 + x || g))
  expect_identical(deparse(f), "y ~ x + diag(1 + x | g)")
  f2 <- glmbayesCore:::.lmebayes_glmmtmb_formula(y ~ x + (1 + x | g))
  expect_identical(deparse(f2), "y ~ x + (1 + x | g)")
})
