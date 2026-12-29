## glmmTMB reference fits under precision weights (step 1e,
## DESIGN_weights_conventions.md 11.3). glmmTMB's own weights are frequency
## weights; the references reproduce lmer()-style precision weights. The
## checks use version-independent references (lmer(), direct maximum
## likelihood), so a change in glmmTMB's dispersion parameterization (as in
## 1.1.9) fails here instead of silently.

ref_data <- function() {
  d <- lme4::sleepstudy
  set.seed(14)
  d$w <- sample(1:3, nrow(d), replace = TRUE)
  d$o <- 5 * d$Days
  d
}
form_ss <- Reaction ~ Days + (Days || Subject)

test_that("Gaussian, pooled: precision reference reproduces lmer(weights = w)", {
  d <- ref_data()
  f_l <- lme4::lmer(form_ss, data = d, weights = w, offset = o, REML = FALSE)
  f_t <- suppressWarnings(.lmebayes_fit_glmmtmb_reference(
    form_ss, d, gaussian(), ~1, REML = FALSE, weights = d$w, offset = d$o))
  s2 <- stats::sigma(f_t)^2 * attr(f_t, "lmebayes_sigma2_scale")
  expect_equal(s2, stats::sigma(f_l)^2, tolerance = 1e-4)
  expect_equal(unname(glmmTMB::fixef(f_t)$cond), unname(lme4::fixef(f_l)), tolerance = 1e-4)
})

test_that("Gaussian, per group: sigma_j^2 is a variance, rescaled back under weights", {
  d <- ref_data()
  lev <- levels(d$Subject)
  g0 <- suppressWarnings(.lmebayes_fit_glmmtmb_reference(
    form_ss, d, gaussian(), ~Subject, REML = FALSE))
  s0 <- .lmebayes_glmmtmb_group_sigma2(g0, "Subject", lev)
  ## A variance, not a standard deviation: within a factor 4 of each group's
  ## mean squared conditional residual from lmer (SDs would be ~40x smaller).
  r <- stats::resid(lme4::lmer(form_ss, data = d, REML = FALSE))
  msr <- tapply(r^2, d$Subject, mean)[lev]
  expect_true(all(s0 / msr > 0.25 & s0 / msr < 4))

  ## Weights constant within each group: precision sigma_j^2 = c_j * the
  ## unweighted value (the mean model is unchanged).
  c_j <- stats::setNames(rep(c(1, 2, 3), length.out = length(lev)), lev)
  g1 <- suppressWarnings(.lmebayes_fit_glmmtmb_reference(
    form_ss, d, gaussian(), ~Subject, REML = FALSE,
    weights = unname(c_j[as.character(d$Subject)])))
  s1 <- .lmebayes_glmmtmb_group_sigma2(g1, "Subject", lev)
  expect_equal(unname(s1), unname(c_j * s0), tolerance = 1e-5)
})

test_that("Gamma: dispersion offset log(w) reproduces precision-weighted ML", {
  set.seed(3)
  n <- 400
  x <- stats::rnorm(n)
  wg <- sample(1:3, n, replace = TRUE)
  y <- stats::rgamma(n, shape = wg / 0.4, scale = exp(1 + 0.5 * x) * 0.4 / wg)
  dg <- data.frame(y = y, x = x)
  nll <- function(p) {
    -sum(stats::dgamma(y, shape = wg / exp(p[3]),
                       scale = exp(p[1] + p[2] * x) * exp(p[3]) / wg, log = TRUE))
  }
  op <- suppressWarnings(stats::optim(c(0, 0, 0), nll, method = "BFGS",
                                      control = list(reltol = 1e-12)))
  fg <- .lmebayes_fit_glmmtmb_reference(y ~ x, dg, Gamma(link = "log"), ~1,
                                        REML = FALSE, weights = wg)
  expect_equal(stats::sigma(fg)^2, exp(op$par[3]), tolerance = 1e-4)
  expect_equal(as.numeric(stats::logLik(fg)), -op$value, tolerance = 1e-6)
  ## frequency weights keep glmmTMB's own convention
  ff <- .lmebayes_fit_glmmtmb_reference(y ~ x, dg, Gamma(link = "log"), ~1,
                                        REML = FALSE, weights = wg,
                                        weight_type = "frequency")
  expect_false(isTRUE(all.equal(stats::sigma(ff)^2, stats::sigma(fg)^2, tolerance = 0.05)))
})

test_that("binomial / Poisson references keep their weights", {
  set.seed(5)
  dp <- data.frame(g = factor(rep(1:20, each = 8)), x = stats::rnorm(160))
  dp$y <- stats::rpois(160, exp(1 + 0.3 * dp$x))
  e <- rep(c(1, 2), 80)
  fp <- .lmebayes_fit_glmmtmb_reference(y ~ x + (1 | g), dp, poisson(), ~1,
                                        REML = FALSE, weights = e)
  expect_equal(unname(stats::weights(fp)), e)
})
