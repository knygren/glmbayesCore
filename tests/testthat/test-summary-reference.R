## summary.rlmerb()/summary.rglmerb() compare against the fit that
## Prior_Setup_GLMM() calibrates from: glmmTMB for binomial/poisson/Gamma,
## lmer for Gaussian with dispformula = ~1.

test_that("summary reference is glmmTMB for binomial and Gamma, lmer for Gaussian", {
  set.seed(7)
  g   <- factor(rep(sprintf("g%02d", 1:10), each = 30))
  ## x is a group-level covariate (constant within g): a level-2 predictor of
  ## the random intercept, as model_setup() requires for a fixed effect
  ## without a matching random slope.
  x   <- stats::rnorm(10)[as.integer(g)]
  b0  <- stats::rnorm(10, 0, 0.6)[as.integer(g)]
  dat <- data.frame(g = g, x = x)
  dat$yb <- stats::rbinom(length(g), 1, stats::plogis(-0.2 + 0.5 * x + b0))
  mu <- exp(1 + 0.3 * x + b0 / 2)
  dat$yg <- stats::rgamma(length(g), shape = 2, rate = 2 / mu)

  ## Binomial: glmmTMB reference; the reference fixed effects are found
  ## (they were NA when the summary looked for design$lmer).
  d_b <- suppressMessages(model_setup(yb ~ x + (1 | g), data = dat,
                                      family = binomial()))
  r_b <- .lmebayes_design_reference(d_b)
  expect_identical(r_b$label, "glmmTMB")
  expect_s3_class(r_b$fit, "glmmTMB")
  expect_true(all(is.finite(r_b$Psi)))
  lk <- .lmebayes_reference_fixef_lookup(r_b$fit, "(Intercept)", "x")
  expect_equal(lk$estimate,
               unname(glmmTMB::fixef(d_b$glmmTMB_fit)$cond[["x"]]))
  expect_true(is.finite(lk$se))

  ## Gamma: the reference dispersion is glmmTMB's maximum-likelihood phi.
  d_g <- suppressMessages(model_setup(yg ~ x + (1 | g), data = dat,
                                      family = Gamma(link = "log")))
  r_g <- .lmebayes_design_reference(d_g)
  expect_identical(r_g$label, "glmmTMB")
  expect_equal(r_g$dispersion, stats::sigma(d_g$glmmTMB_fit)^2)

  ## Gaussian, pooled dispersion: lmer, as before.
  d_n <- model_setup(Reaction ~ Days + (Days || Subject),
                     data = lme4::sleepstudy)
  r_n <- .lmebayes_design_reference(d_n)
  expect_identical(r_n$label, "lmer")
  expect_identical(r_n$fit, d_n$lmer)

  ## Priors may come from anywhere, but the reference comes from the design:
  ## with fit_mer = FALSE there is none, and the lookups give NA.
  d_0 <- model_setup(Reaction ~ Days + (Days || Subject),
                     data = lme4::sleepstudy, fit_mer = FALSE)
  r_0 <- .lmebayes_design_reference(d_0)
  expect_null(r_0$fit)
  expect_identical(r_0$label, "lmer")
  expect_true(is.na(
    .lmebayes_reference_fixef_lookup(r_0$fit, "(Intercept)", "(Intercept)")$estimate
  ))
})

test_that("reference columns are relabelled after the reference fit", {
  tab <- cbind("Prior Mean" = 0, "Prior.sd" = 1, "lmer" = 0.5, "lmer.se" = 0.1)
  out <- .lmebayes_relabel_reference(tab, "glmmTMB")
  expect_identical(colnames(out),
                   c("Prior Mean", "Prior.sd", "glmmTMB", "glmmTMB.se"))
  df  <- data.frame(lmer = 1, `lmer SD` = 1, check.names = FALSE)
  expect_identical(colnames(.lmebayes_relabel_reference(df, "glmer")),
                   c("glmer", "glmer SD"))
  expect_identical(.lmebayes_relabel_reference(tab, "lmer"), tab)
})
