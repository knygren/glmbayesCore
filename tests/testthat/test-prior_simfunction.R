## Tests for R/prior_simfunction.R: rNormal_prior, rGamma_prior,
## rGamma_Conjugate_prior, rNormal_Gamma_prior,
## rIndependent_Normal_Gamma_prior, rBeta_prior
## -----------------------------------------------------------------------
## These functions are wired into each pfamily() constructor as $pfun and
## into matrix-regression fits via simfunction.R; exercised here directly
## against prior_list inputs and known distributional properties.
##
## Covers:
##   1. All six share an identical (n, prior_list, params, ...) signature
##      and can be called generically via do.call().
##   2. rNormal_prior() draws from the true joint N(mu, Sigma), recovering
##      off-diagonal correlation (not just per-parameter marginals).
##   3. rGamma_prior() (Inv_Dispersion = TRUE) returns dispersion only,
##      matching InverseGamma(shape, rate) moments (or a truncated version
##      when disp_lower/disp_upper are supplied).
##   4. rGamma_Conjugate_prior() draws each coefficient independently from
##      Gamma(shape, rate), including for multi-parameter beta.
##   5. rNormal_Gamma_prior() returns both a coefficient block (joint normal)
##      and an (untruncated) InverseGamma dispersion column.
##   6. rIndependent_Normal_Gamma_prior() returns both a coefficient block
##      and an InverseGamma dispersion column. A truncated fit keeps draws
##      inside disp_lower/disp_upper; the default max_disp_perc = 1 fit
##      uses the open window and draws the untruncated prior.
##   7. rBeta_prior() draws each coefficient independently from
##      Beta(shape1, shape2), including for multi-parameter beta.
##   8. params overrides rownames(prior_list$mu); both fall back to "V1",
##      "V2", ... when neither is available.
##   9. Each pfamily() constructor sets the matching $pfun.

test_that("each pfamily() constructor sets the matching pfun", {
  mu <- c(0, 0)
  Sigma <- diag(2)
  beta <- c(0.1, 0.2)

  expect_identical(dNormal(mu = mu, Sigma = Sigma)$pfun, rNormal_prior)
  expect_identical(dGamma(shape = 2, rate = 3, beta = beta, Inv_Dispersion = TRUE)$pfun, rGamma_prior)
  expect_identical(dGamma(shape = 2, rate = 3, beta = beta, Inv_Dispersion = FALSE)$pfun, rGamma_Conjugate_prior)
  expect_identical(dBeta(shape1 = 2, shape2 = 3, beta = beta)$pfun, rBeta_prior)
  expect_identical(dNormal_Gamma(mu = mu, Sigma = Sigma, shape = 2, rate = 3)$pfun, rNormal_Gamma_prior)
  expect_identical(dIndependent_Normal_Gamma(mu = mu, Sigma = Sigma, shape = 2, rate = 3)$pfun, rIndependent_Normal_Gamma_prior)
})

test_that("all six prior_simfuncs share an identical signature", {
  prior_funs <- list(
    rNormal_prior, rGamma_prior, rGamma_Conjugate_prior,
    rNormal_Gamma_prior, rIndependent_Normal_Gamma_prior, rBeta_prior
  )
  for (f in prior_funs) {
    expect_identical(names(formals(f)), c("n", "prior_list", "params", "..."))
  }

  pl <- list(mu = c(0, 0), Sigma = diag(2))
  draws <- do.call(rNormal_prior, list(n = 10, prior_list = pl))
  expect_equal(nrow(draws), 10L)
})

test_that("rNormal_prior() draws from the true joint N(mu, Sigma)", {
  mu <- c(0, 0, 0)
  Sigma <- matrix(c(10, 0, 0,
                     0, 10, 4,
                     0,  4, 10), nrow = 3)
  pl <- list(mu = mu, Sigma = Sigma)

  set.seed(1)
  draws <- rNormal_prior(20000, pl, params = c("a", "b", "c"))
  expect_s3_class(draws, "data.frame")
  expect_identical(colnames(draws), c("a", "b", "c"))
  expect_equal(nrow(draws), 20000L)

  expect_equal(stats::var(draws$a), 10, tolerance = 0.15)
  expect_equal(stats::var(draws$b), 10, tolerance = 0.15)
  expect_equal(stats::var(draws$c), 10, tolerance = 0.15)

  true_cor <- Sigma[2, 3] / sqrt(Sigma[2, 2] * Sigma[3, 3])
  expect_equal(stats::cor(draws$b, draws$c), true_cor, tolerance = 0.05)
  expect_equal(stats::cor(draws$a, draws$b), 0, tolerance = 0.05)
})

test_that("rGamma_prior() draws InverseGamma(shape, rate), truncated when bounds given", {
  pl <- list(shape = 5, rate = 8)
  set.seed(1)
  draws <- rGamma_prior(20000, pl)
  expect_identical(colnames(draws), "dispersion")
  expect_equal(mean(draws$dispersion), pl$rate / (pl$shape - 1), tolerance = 0.05)

  pl_trunc <- list(shape = 5, rate = 8, disp_lower = 0.5, disp_upper = 1.5)
  set.seed(1)
  draws_trunc <- rGamma_prior(20000, pl_trunc)
  expect_true(all(draws_trunc$dispersion >= 0.5 - 1e-8))
  expect_true(all(draws_trunc$dispersion <= 1.5 + 1e-8))
})

test_that("rGamma_Conjugate_prior() draws each coefficient independently from Gamma(shape, rate)", {
  mu <- matrix(c(2, 2, 2), ncol = 1, dimnames = list(c("a", "b", "c"), NULL))
  pl <- list(shape = 6, rate = 3, mu = mu)

  set.seed(1)
  draws <- rGamma_Conjugate_prior(20000, pl)
  expect_identical(colnames(draws), c("a", "b", "c"))
  expect_equal(mean(draws$a), pl$shape / pl$rate, tolerance = 0.05)
  expect_equal(mean(draws$b), pl$shape / pl$rate, tolerance = 0.05)

  expect_false(isTRUE(all(draws$a == draws$b)))
  expect_equal(stats::cor(draws$a, draws$b), 0, tolerance = 0.05)
})

test_that("rNormal_Gamma_prior() returns joint-normal coefficients plus untruncated dispersion", {
  mu <- c(1, -1)
  Sigma <- matrix(c(4, 1, 1, 4), nrow = 2)
  pl <- list(mu = mu, Sigma = Sigma, shape = 6, rate = 10)

  set.seed(1)
  draws <- rNormal_Gamma_prior(20000, pl, params = c("x1", "x2"))
  expect_identical(colnames(draws), c("x1", "x2", "dispersion"))
  expect_equal(mean(draws$x1), 1, tolerance = 0.1)
  expect_equal(mean(draws$x2), -1, tolerance = 0.1)
  expect_equal(mean(draws$dispersion), pl$rate / (pl$shape - 1), tolerance = 0.1)
})

test_that("rIndependent_Normal_Gamma_prior() truncates dispersion exactly like a real fit", {
  data(mtcars)
  mt <- mtcars
  mt$c_wt  <- as.numeric(scale(mtcars$wt, center = TRUE, scale = FALSE))
  mt$c_cyl <- as.numeric(scale(mtcars$cyl, center = TRUE, scale = FALSE))
  ps <- Prior_Setup(mpg ~ c_wt + c_cyl, gaussian(), data = mt, n_prior = 5)
  x <- model.matrix(~ c_wt + c_cyl, data = mt)

  fit <- rglmb(
    n = 200L,
    y = mt$mpg,
    x = x,
    pfamily = dIndependent_Normal_Gamma(
      mu = ps$mu, Sigma = ps$Sigma,
      shape = ps$shape_ING, rate = ps$rate,
      max_disp_perc = 0.99
    ),
    family = gaussian(),
    verbose = FALSE,
    use_parallel = FALSE
  )
  pl <- fit$pfamily$prior_list
  expect_true(is.numeric(pl$disp_lower) && is.numeric(pl$disp_upper))
  expect_true(is.finite(pl$disp_lower) && is.finite(pl$disp_upper))

  set.seed(1)
  draws <- rIndependent_Normal_Gamma_prior(20000, pl, params = colnames(fit$coefficients))
  expect_identical(colnames(draws), c(colnames(fit$coefficients), "dispersion"))
  expect_true(all(draws$dispersion >= pl$disp_lower - 1e-8))
  expect_true(all(draws$dispersion <= pl$disp_upper + 1e-8))

  set.seed(1)
  untrunc <- 1 / stats::rgamma(20000, shape = pl$shape, rate = pl$rate)
  expect_true(mean(untrunc < pl$disp_lower | untrunc > pl$disp_upper) > 0.05)

  expect_equal(nrow(draws), 20000L)
})

test_that("dIndependent_Normal_Gamma() defaults to the open dispersion window", {
  pf <- dIndependent_Normal_Gamma(
    mu = c(0, 0), Sigma = diag(2), shape = 3, rate = 2
  )
  expect_equal(pf$prior_list$max_disp_perc, 1)
  expect_error(
    dIndependent_Normal_Gamma(
      mu = c(0, 0), Sigma = diag(2), shape = 3, rate = 2,
      max_disp_perc = 1.01
    ),
    "at most 1"
  )

  set.seed(1)
  n <- 30L
  x <- cbind(1, rnorm(n))
  y <- rnorm(n)
  fit <- rglmb(
    n = 40L, y = y, x = x, pfamily = pf,
    family = gaussian(), verbose = FALSE, use_parallel = FALSE
  )
  pl <- fit$pfamily$prior_list
  expect_equal(pl$disp_lower, 0)
  expect_equal(pl$disp_upper, Inf)

  set.seed(2)
  draws <- rIndependent_Normal_Gamma_prior(5000, pl, params = colnames(fit$coefficients))
  expect_true(all(draws$dispersion > 0))
  expect_true(all(is.finite(draws$dispersion)))
})

test_that("rBeta_prior() draws each coefficient independently from Beta(shape1, shape2)", {
  beta <- matrix(c(0.5, 0.5), ncol = 1, dimnames = list(c("p1", "p2"), NULL))
  pl <- list(shape1 = 2, shape2 = 7, beta = beta,
             mu = beta * 0 + 2 / 9,
             Sigma = diag(2) * (2 * 7 / (81 * 10)))
  rownames(pl$mu) <- rownames(beta)

  set.seed(1)
  draws <- rBeta_prior(20000, pl)
  expect_identical(colnames(draws), c("p1", "p2"))
  expect_true(all(draws$p1 > 0 & draws$p1 < 1))
  expect_equal(mean(draws$p1), 2 / 9, tolerance = 0.02)
  expect_equal(stats::var(draws$p1), 2 * 7 / (81 * 10), tolerance = 0.01)
  expect_false(isTRUE(all(draws$p1 == draws$p2)))
})

test_that("params overrides rownames(prior_list$mu); both fall back to V1, V2, ...", {
  mu <- matrix(c(0, 0), ncol = 1, dimnames = list(c("a", "b"), NULL))
  pl <- list(mu = mu, Sigma = diag(2))

  draws1 <- rNormal_prior(5, pl)
  expect_identical(colnames(draws1), c("a", "b"))

  draws2 <- rNormal_prior(5, pl, params = c("x", "y"))
  expect_identical(colnames(draws2), c("x", "y"))

  pl_unnamed <- list(mu = c(0, 0), Sigma = diag(2))
  draws3 <- rNormal_prior(5, pl_unnamed)
  expect_identical(colnames(draws3), c("V1", "V2"))
})

test_that("rindepNormalGamma_reg fit pfamily carries pfun", {
  set.seed(1)
  n <- 30L
  x <- cbind(1, rnorm(n))
  y <- rnorm(n)
  pf <- dIndependent_Normal_Gamma(
    mu = c(0, 0), Sigma = diag(2), shape = 3, rate = 2
  )
  fit <- rindepNormalGamma_reg(
    n = 50L, y = y, x = x, prior_list = pf$prior_list,
    use_parallel = FALSE, verbose = FALSE, progbar = FALSE
  )
  expect_identical(fit$pfamily$pfun, rIndependent_Normal_Gamma_prior)
})

test_that("rindepNormalGamma_reg defaults to phi1d and keeps the envelope option", {
  set.seed(1)
  n <- 30L
  x <- cbind(1, rnorm(n))
  y <- rnorm(n)
  prior_list <- dIndependent_Normal_Gamma(
    mu = c(0, 0), Sigma = diag(2), shape = 3, rate = 2
  )$prior_list
  old <- options(
    glmbayesCore.ing_sampler = NULL,
    glmbayesCore.ing_truncate = NULL
  )
  on.exit(options(old), add = TRUE)

  default_msg <- character()
  withCallingHandlers(
    fit_default <- rindepNormalGamma_reg(
      n = 20L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = TRUE, progbar = FALSE
    ),
    message = function(m) {
      default_msg <<- c(default_msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("sampler = phi1d", default_msg, fixed = TRUE)))
  expect_equal(nrow(fit_default$coefficients), 20L)
  expect_equal(fit_default$sim_bounds$low, 0)
  expect_equal(fit_default$sim_bounds$upp, Inf)

  options(glmbayesCore.ing_sampler = "envelope")
  expect_error(
    rindepNormalGamma_reg(
      n = 5L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = FALSE, progbar = FALSE
    ),
    "finite dispersion window"
  )
  prior_env <- prior_list
  prior_env$max_disp_perc <- 0.99
  fit_env <- rindepNormalGamma_reg(
    n = 20L, y = y, x = x, prior_list = prior_env,
    use_parallel = FALSE, verbose = FALSE, progbar = FALSE
  )
  expect_equal(nrow(fit_env$coefficients), 20L)
  expect_true(all(is.finite(fit_env$dispersion)))

  options(glmbayesCore.ing_sampler = "phi1d", glmbayesCore.ing_truncate = "caller")
  expect_error(
    rindepNormalGamma_reg(
      n = 5L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = FALSE, progbar = FALSE
    ),
    "disp_lower"
  )

  options(glmbayesCore.ing_sampler = NULL, glmbayesCore.ing_truncate = NULL)
  one_msg <- character()
  withCallingHandlers(
    fit_one <- rindepNormalGamma_reg(
      n = 1L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = TRUE, progbar = FALSE
    ),
    message = function(m) {
      one_msg <<- c(one_msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("sampler = phi1d", one_msg, fixed = TRUE)))
  expect_equal(nrow(fit_one$coefficients), 1L)
})

test_that("rindepNormalGamma_reg uses phi1d when the prior exceeds the data", {
  set.seed(1)
  n <- 8L
  x <- cbind(1, rnorm(n))
  y <- rnorm(n)
  ## shape = 8 and p = 2 imply n_prior = 13, above n_w = 8.
  prior_list <- dIndependent_Normal_Gamma(
    mu = c(0, 0), Sigma = diag(2), shape = 8, rate = 2
  )$prior_list
  old <- options(
    glmbayesCore.ing_sampler = NULL,
    glmbayesCore.ing_truncate = NULL
  )
  on.exit(options(old), add = TRUE)

  default_msg <- character()
  withCallingHandlers(
    fit_default <- rindepNormalGamma_reg(
      n = 12L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = FALSE, progbar = FALSE
    ),
    message = function(m) {
      default_msg <<- c(default_msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_false(any(grepl("envelope sampler requires", default_msg, fixed = TRUE)))
  expect_equal(nrow(fit_default$coefficients), 12L)
  expect_true(all(is.finite(fit_default$dispersion)))
  expect_equal(fit_default$sim_bounds$low, 0)
  expect_equal(fit_default$sim_bounds$upp, Inf)

  options(glmbayesCore.ing_sampler = "envelope")
  envelope_msg <- character()
  withCallingHandlers(
    fit_env <- rindepNormalGamma_reg(
      n = 12L, y = y, x = x, prior_list = prior_list,
      use_parallel = FALSE, verbose = FALSE, progbar = FALSE
    ),
    message = function(m) {
      envelope_msg <<- c(envelope_msg, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl(
    "envelope sampler requires n_prior <= n_w",
    envelope_msg,
    fixed = TRUE
  )))
  expect_true(any(grepl("default precision sampler", envelope_msg, fixed = TRUE)))
  expect_equal(nrow(fit_env$coefficients), 12L)
  expect_true(all(is.finite(fit_env$dispersion)))
  expect_equal(fit_env$sim_bounds$low, 0)
  expect_equal(fit_env$sim_bounds$upp, Inf)
})

test_that("phi1d stops cleanly when weights sum to less than rank(X) (frequency weights)", {
  ## Under frequency weights the shape count is sum(w); under precision
  ## weights (the default) it is n, so this case cannot arise there.
  set.seed(1)
  n <- 30L
  x <- cbind(1, rnorm(n), rnorm(n))   # rank 3
  y <- rnorm(n)
  old <- options(glmbayesCore.ing_sampler = "phi1d",
                 glmbayesCore.ing_truncate = "none")
  on.exit(options(old), add = TRUE)
  w <- rep(1 / n, n)                  # sum(w) = 1 < rank 3

  ## shape + (1 - 3)/2 = 0.5 - 1 < 0: must stop with the clear message
  pl_bad <- dIndependent_Normal_Gamma(mu = c(0, 0, 0), Sigma = diag(3),
                                      shape = 0.5, rate = 2)$prior_list
  expect_error(
    rindepNormalGamma_reg(n = 5L, y = y, x = x, prior_list = pl_bad,
                          weights = w, use_parallel = FALSE,
                          verbose = FALSE, progbar = FALSE,
                          weight_type = "frequency"),
    "sum(weights) - rank(X)", fixed = TRUE
  )

  ## shape + (1 - 3)/2 = 2 - 1 > 0: same weights, larger shape, must run
  pl_ok <- dIndependent_Normal_Gamma(mu = c(0, 0, 0), Sigma = diag(3),
                                     shape = 2, rate = 2)$prior_list
  fit <- rindepNormalGamma_reg(n = 20L, y = y, x = x, prior_list = pl_ok,
                               weights = w, use_parallel = FALSE,
                               verbose = FALSE, progbar = FALSE,
                               weight_type = "frequency")
  expect_equal(nrow(fit$coefficients), 20L)
  expect_true(all(is.finite(fit$dispersion)))
  ## precision weights (the default): the count is n, so the small shape runs
  fit_p <- rindepNormalGamma_reg(n = 5L, y = y, x = x, prior_list = pl_bad,
                                 weights = w, use_parallel = FALSE,
                                 verbose = FALSE, progbar = FALSE)
  expect_true(all(is.finite(fit_p$dispersion)))
})

test_that("phi1d accept_bound is a valid lower bound on the acceptance rate", {
  set.seed(1)
  n <- 40L
  x <- cbind(1, rnorm(n))
  y <- as.vector(1 + 2 * x[, 2] + rnorm(n))
  cases <- list(
    weak = list(mu = c(0, 0), Sigma = diag(2), shape = 2, rate = 2),
    ## tight prior far from the data: strong prior-data conflict
    conflict = list(mu = c(0, 5), Sigma = diag(c(1, 0.01)), shape = 2, rate = 2)
  )
  for (cs in cases) {
    pre <- .ing_phi1d_prepare(y, x, cs$mu, cs$Sigma, cs$shape, cs$rate,
                              NULL, rep(1, n), NULL, NULL)
    env <- .ing_phi1d_envelope(pre)
    ell <- function(p) vapply(p, function(t) pre$eval(t)$ell - env$lmax, 0)
    Zl <- integrate(function(p) exp(ell(p)), env$psihat - 30, env$psihat + 30,
                    subdivisions = 2000L, rel.tol = 1e-10)$value
    ZU <- sum(exp(env$logmass - env$lmax))
    expect_gt(env$accept_bound, 0)
    expect_lte(env$accept_bound, Zl / ZU * (1 + 1e-6))
  }
})
