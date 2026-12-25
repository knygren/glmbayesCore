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

  ref <- lme4::glmer(form, data = dat, family = fam)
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
  se_int   <- sqrt(diag(as.matrix(stats::vcov(ref, use.hessian = FALSE))))[1L]
  expect_true(is.finite(mode_int))
  expect_lt(abs(mode_int - unname(lme4::fixef(ref))[1L]), 3 * se_int)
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
