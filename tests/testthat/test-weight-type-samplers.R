## weight_type in the Gaussian dispersion samplers (step 1d-i of
## DESIGN_weights_conventions.md). Only the count entering sigma^2's shape
## differs: n under "precision" (the default since step 3), sum(w) under
## "frequency".

wt_setup <- function() {
  d <- datasets::cars
  set.seed(41)
  w <- sample(1:3, nrow(d), replace = TRUE)
  ps <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d))
  list(d = d, w = w, n = nrow(d), ps = ps, y = ps$y, x = as.matrix(ps$x))
}

test_that("n_eff helper and weight_type validation", {
  expect_equal(.glmbayes_n_eff(c(1, 2, 3), 3L, "frequency"), 6)
  expect_equal(.glmbayes_n_eff(c(1, 2, 3), 3L, "precision"), 3)
  expect_equal(.glmbayes_n_eff(NULL, 5L, "frequency"), 5)
  expect_error(.glmbayes_check_weight_type("case", "f()"), "precision")
})

test_that("phi1d: the shape count is sum(w) (frequency) or n (precision)", {
  s <- wt_setup()
  prep <- function(type) {
    .ing_phi1d_prepare(s$y, s$x, s$ps$mu, s$ps$Sigma, s$ps$shape_ING, s$ps$rate,
                       NULL, s$w, NULL, NULL, weight_type = type)
  }
  expect_equal(prep("frequency")$N, sum(s$w))
  expect_equal(prep("precision")$N, s$n)
  ## default: precision
  expect_equal(.ing_phi1d_prepare(s$y, s$x, s$ps$mu, s$ps$Sigma, s$ps$shape_ING,
                                  s$ps$rate, NULL, s$w, NULL, NULL)$N, s$n)
})

test_that("unit weights: precision and frequency give identical draws", {
  s <- wt_setup()
  pl_ing <- dIndependent_Normal_Gamma(s$ps$mu, s$ps$Sigma, shape = s$ps$shape_ING,
                                      rate = s$ps$rate)$prior_list
  pl_cnj <- dNormal_Gamma(s$ps$mu, Sigma_0 = s$ps$Sigma_0, shape = s$ps$shape,
                          rate = s$ps$rate)$prior_list
  run <- function(fun, pl, type) {
    set.seed(42)
    utils::capture.output(r <- suppressMessages(
      fun(n = 200, y = s$y, x = s$x, prior_list = pl, weights = rep(1, s$n),
          use_parallel = FALSE, progbar = FALSE, weight_type = type)))
    r$dispersion
  }
  expect_identical(run(rindepNormalGamma_reg, pl_ing, "precision"),
                   run(rindepNormalGamma_reg, pl_ing, "frequency"))
  expect_identical(run(rNormalGamma_reg, pl_cnj, "precision"),
                   run(rNormalGamma_reg, pl_cnj, "frequency"))
})

test_that("conjugate sampler: precision shape is shape + n/2, frequency shape + sum(w)/2", {
  s <- wt_setup()
  pl <- dNormal_Gamma(s$ps$mu, Sigma_0 = s$ps$Sigma_0, shape = s$ps$shape,
                      rate = s$ps$rate)$prior_list
  draw_prec <- function(type) {
    set.seed(43)
    utils::capture.output(r <- suppressMessages(
      rNormalGamma_reg(n = 4000, y = s$y, x = s$x, prior_list = pl, weights = s$w,
                       use_parallel = FALSE, weight_type = type)))
    mean(1 / r$dispersion)
  }
  ## Both posteriors for 1/sigma^2 are Gamma with the same rate, so the ratio
  ## of their means is the ratio of the shapes.
  ratio <- draw_prec("precision") / draw_prec("frequency")
  expected <- (s$ps$shape + s$n / 2) / (s$ps$shape + sum(s$w) / 2)
  expect_lt(abs(ratio / expected - 1), 0.03)
})

test_that("old envelope sampler stops on precision weights", {
  s <- wt_setup()
  old <- options(glmbayesCore.ing_sampler = "envelope")
  on.exit(options(old), add = TRUE)
  pl <- dIndependent_Normal_Gamma(s$ps$mu, s$ps$Sigma, shape = s$ps$shape_ING,
                                  rate = s$ps$rate)$prior_list
  expect_error(rindepNormalGamma_reg(n = 5, y = s$y, x = s$x, prior_list = pl,
                                     weights = s$w, weight_type = "precision",
                                     use_parallel = FALSE, progbar = FALSE),
               "frequency weights only")
})

test_that("pooled mixed-model route: count n by default, sum(w) under frequency", {
  dm <- lme4::sleepstudy
  set.seed(44)
  w <- sample(1:3, nrow(dm), replace = TRUE)
  form <- Reaction ~ Days + (Days || Subject)
  d <- suppressMessages(do.call(model_setup, list(form, data = dm, weights = w)))
  ps <- suppressMessages(do.call(Prior_Setup_GLMM, list(form, data = dm, weights = w)))
  pf <- pfamily_list(ps)
  pre <- .lmm_pooled_sigma2_prepare(d, pf, ps$group.ing_prior$shape,
                                    ps$group.ing_prior$rate)
  expect_equal(pre$n_obs, nrow(dm))
  d$weight_type <- "frequency"
  pre_f <- .lmm_pooled_sigma2_prepare(d, pf, ps$group.ing_prior$shape,
                                      ps$group.ing_prior$rate)
  expect_equal(pre_f$n_obs, sum(w))
})

## ---- 1d-ii: calibrations -------------------------------------------------

test_that("Prior_Setup(): n_effective follows weight_type (Gaussian), not for Poisson", {
  s <- wt_setup()
  d <- s$d
  d$w <- s$w
  ps_f <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d,
                                       weights = w, weight_type = "frequency"))
  ps_p <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d,
                                       weights = w))
  expect_equal(ps_f$PriorSettings$n_effective, sum(s$w))
  expect_equal(ps_p$PriorSettings$n_effective, s$n)
  expect_identical(ps_p$PriorSettings$weight_type, "precision")
  ## The calibrated dispersion is near lm()'s weighted sigma^2 under precision
  ## weights, and near the replicated-data sigma^2 under frequency weights
  ## (the two differ by about sum(w)/n = 2 here; the weak default prior adds a
  ## small term, hence 10%).
  s2_prec <- summary(stats::lm(dist ~ speed, data = d, weights = w))$sigma^2
  dr <- d[rep(seq_len(nrow(d)), d$w), ]
  s2_freq <- summary(stats::lm(dist ~ speed, data = dr))$sigma^2
  expect_lt(abs(as.numeric(ps_p$dispersion) / s2_prec - 1), 0.10)
  expect_lt(abs(as.numeric(ps_f$dispersion) / s2_freq - 1), 0.10)

  counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
  dA <- data.frame(counts, outcome = gl(3, 1, 9), treatment = gl(3, 3), e = 1:9)
  pP_f <- suppressMessages(Prior_Setup(counts ~ outcome + treatment, family = poisson(),
                                       data = dA, weights = e, weight_type = "frequency"))
  pP_p <- suppressMessages(Prior_Setup(counts ~ outcome + treatment, family = poisson(),
                                       data = dA, weights = e))
  expect_equal(pP_p$PriorSettings$n_effective, pP_f$PriorSettings$n_effective)
})

test_that("per-group sigma^2 calibration: frequency weights = replicated rows", {
  dat <- lme4::sleepstudy
  dj <- dat[dat$Subject == "308", ]
  sdt <- c("(Intercept)" = 25, Days = 6)
  w <- c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1)
  f <- .lmebayes_ing_prior_measurement_group_glm_inputs(
    "308", dj, Reaction ~ Days, sdt, weights = w, weight_type = "frequency")
  r <- .lmebayes_ing_prior_measurement_group_glm_inputs(
    "308", dj[rep(seq_len(nrow(dj)), w), ], Reaction ~ Days, sdt)
  expect_equal(f$dispersion_classical, r$dispersion_classical)
  expect_equal(f$n_j, sum(w))
  p <- .lmebayes_ing_prior_measurement_group_glm_inputs(
    "308", dj, Reaction ~ Days, sdt, weights = w)
  expect_equal(p$n_j, nrow(dj))   # precision (the mixed-model default)
})

## ---- 1d-iii: where the type lives ------------------------------------------

test_that("model_setup() / Prior_Setup_GLMM() record precision; frequency is gated", {
  dm <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  d <- suppressMessages(model_setup(form, data = dm))
  expect_identical(d$weight_type, "precision")
  expect_error(suppressMessages(model_setup(form, data = dm, weight_type = "frequency")),
               "not available for mixed models")
  expect_error(suppressMessages(model_setup(form, data = dm, weight_type = "case")),
               "precision")
  ps <- suppressMessages(Prior_Setup_GLMM(form, data = dm))
  expect_identical(ps$weight_type, "precision")
  ## hand-edited designs are gated in the samplers too
  d$weight_type <- "frequency"
  expect_error(rlmerb(n = 5, design = d, pfamily_list = pfamily_list(ps),
                      dispprior_list = list(dispersion = ps$group.dispersion)),
               "not available for mixed models")
})

test_that("rlmb() / rglmb() pass weight_type to the samplers that use it", {
  s <- wt_setup()
  pf_ng <- dNormal_Gamma(s$ps$mu, Sigma_0 = s$ps$Sigma_0, shape = s$ps$shape,
                         rate = s$ps$rate)
  run <- function(type) {
    set.seed(45)
    utils::capture.output(r <- suppressMessages(
      rlmb(n = 2000, y = s$y, x = s$x, pfamily = pf_ng, weights = s$w,
           weight_type = type, use_parallel = FALSE)))
    r
  }
  r_p <- run("precision"); r_f <- run("frequency")
  expect_identical(r_p$weight_type, "precision")
  expect_identical(r_p$simfun_args$weight_type, "precision")
  ratio <- mean(1 / r_p$dispersion) / mean(1 / r_f$dispersion)
  expect_lt(abs(ratio / ((s$ps$shape + s$n / 2) / (s$ps$shape + sum(s$w) / 2)) - 1), 0.04)
  ## a sampler without a dispersion (fixed dispersion here) ignores it
  pf_n <- dNormal(mu = s$ps$mu, Sigma = s$ps$Sigma, dispersion = s$ps$dispersion)
  set.seed(46)
  a <- rglmb(n = 20, y = s$y, x = s$x, family = gaussian(), pfamily = pf_n,
             weights = s$w, weight_type = "precision")
  set.seed(46)
  b <- rglmb(n = 20, y = s$y, x = s$x, family = gaussian(), pfamily = pf_n,
             weights = s$w, weight_type = "frequency")
  expect_identical(a$coefficients, b$coefficients)
  expect_identical(a$weight_type, "precision")
  expect_identical(b$weight_type, "frequency")
  set.seed(46)
  c0 <- rglmb(n = 2, y = s$y, x = s$x, family = gaussian(), pfamily = pf_n, weights = s$w)
  expect_identical(c0$weight_type, "precision")   # the default since step 3
})
