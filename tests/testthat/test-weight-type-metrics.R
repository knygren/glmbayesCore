## Frequency weights: each row stands for w_i identical rows, so the
## log-likelihood behind DIC / logLik() / summary() must equal the one on the
## replicated data. Checked for the f1 wrapper (Gaussian, Gamma) and for the
## DIC of fitted models, against DIC_Info() on replicated rows with the same
## posterior draws. Also the dGamma() samplers' weight handling.

test_that("frequency f1 equals the replicated-row negative log-likelihood", {
  set.seed(7)
  n <- 12L
  x <- cbind(1, rnorm(n))
  w <- sample(1:3, n, replace = TRUE)
  b <- c(0.2, 0.5)
  phi <- 0.8
  r <- rep(seq_len(n), w)

  yg <- as.vector(x %*% b) + rnorm(n)
  fg <- glmbfamfunc(gaussian())
  f1g <- .glmbayes_frequency_f1(fg$f1, gaussian(), w)
  expect_equal(f1g(b, yg, x, 0, w / phi),
               fg$f1(b, yg[r], x[r, , drop = FALSE], 0, rep(1 / phi, length(r))))

  ya <- stats::rgamma(n, shape = 2, rate = 2)
  fa <- glmbfamfunc(Gamma(link = "log"))
  f1a <- .glmbayes_frequency_f1(fa$f1, Gamma(link = "log"), w)
  expect_equal(f1a(b, ya, x, 0, w / phi),
               fa$f1(b, ya[r], x[r, , drop = FALSE], 0, rep(1 / phi, length(r))))

  ## unit weights and other families: unchanged
  expect_identical(.glmbayes_famfunc_for_weight_type(fg, gaussian(), rep(1, n), "frequency"), fg)
  fp <- glmbfamfunc(poisson())
  expect_identical(.glmbayes_famfunc_for_weight_type(fp, poisson(), w, "frequency"), fp)
  expect_identical(.glmbayes_famfunc_for_weight_type(fg, gaussian(), w, "precision"), fg)
})

wt_rep_setup <- function() {
  d <- datasets::cars
  set.seed(61)
  w <- sample(1:3, nrow(d), replace = TRUE)
  list(d = d, w = w, y = d$dist, x = cbind(1, d$speed),
       r = rep(seq_len(nrow(d)), w))
}

test_that("rlmb(frequency), sampled sigma^2: DIC equals the replicated-row DIC", {
  s <- wt_rep_setup()
  w <- s$w
  ps <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = s$d,
                                     weights = w, weight_type = "frequency"))
  pf <- dIndependent_Normal_Gamma(ps$mu, ps$Sigma, shape = ps$shape_ING, rate = ps$rate)
  set.seed(62)
  f <- rlmb(n = 200, y = s$y, x = s$x, pfamily = pf, weights = w,
            weight_type = "frequency", progbar = FALSE)
  fu <- glmbfamfunc(gaussian())
  ref <- DIC_Info(f$coefficients, y = s$y[s$r], x = s$x[s$r, , drop = FALSE],
                  alpha = 0, f1 = fu$f1, f4 = fu$f4, wt = rep(1, length(s$r)),
                  dispersion = f$dispersion)
  sm <- summary(f)
  expect_equal(sm$DIC, ref$DIC, tolerance = 1e-8)
  expect_equal(sm$pD, ref$pD, tolerance = 1e-8)
  expect_identical(f$weight_type, "frequency")
})

test_that("rglmb(frequency), fixed dispersion: DIC equals the replicated-row DIC", {
  s <- wt_rep_setup()
  w <- s$w
  ps <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = s$d,
                                     weights = w, weight_type = "frequency"))
  set.seed(63)
  f <- rglmb(n = 200, y = s$y, x = s$x, family = gaussian(),
             pfamily = dNormal(mu = ps$mu, Sigma = ps$Sigma, dispersion = ps$dispersion),
             weights = w, weight_type = "frequency")
  fu <- glmbfamfunc(gaussian())
  ref <- DIC_Info(f$coefficients, y = s$y[s$r], x = s$x[s$r, , drop = FALSE],
                  alpha = 0, f1 = fu$f1, f4 = fu$f4,
                  wt = rep(1 / ps$dispersion, length(s$r)), dispersion = 1)
  sm <- summary(f)
  expect_equal(sm$DIC, ref$DIC, tolerance = 1e-8)
  expect_equal(sm$pD, ref$pD, tolerance = 1e-8)
})

test_that("rGamma_reg(gaussian): shape gains n/2 (precision) or sum(w)/2 (frequency)", {
  s <- wt_rep_setup()
  w <- s$w
  b <- unname(stats::coef(stats::lm(dist ~ speed, data = s$d, weights = w)))
  pl <- list(shape = 2, rate = 2, beta = b)
  set.seed(64)
  gp <- rGamma_reg(n = 5L, y = s$y, x = s$x, prior_list = pl, weights = w)
  set.seed(64)
  gf <- rGamma_reg(n = 5L, y = s$y, x = s$x, prior_list = pl, weights = w,
                   weight_type = "frequency")
  set.seed(64)
  gr <- rGamma_reg(n = 5L, y = s$y[s$r], x = s$x[s$r, , drop = FALSE], prior_list = pl)
  ## frequency weights reproduce the replicated data exactly
  expect_equal(gf$dispersion, gr$dispersion)
  ## precision: a Gamma(shape + n/2, rate + RSS_w/2) precision posterior,
  ## i.e. the draws differ from the frequency ones
  expect_false(isTRUE(all.equal(gp$dispersion, gf$dispersion)))
})

test_that("rGamma_reg(Gamma): non-unit precision weights are refused, frequency runs", {
  data("carinsca", package = "glmbayesCore", envir = environment())
  y <- carinsca$Cost / carinsca$Claims
  x <- stats::model.matrix(~ factor(Merit) + factor(Class), data = carinsca)
  w <- carinsca$Claims / 1000
  g <- stats::glm(y ~ x - 1, family = Gamma(link = "log"), weights = w)
  pl <- list(shape = 2, rate = 2, beta = unname(stats::coef(g)))
  expect_error(rGamma_reg(n = 2L, y = y, x = x, prior_list = pl, weights = w,
                          family = Gamma(link = "log")),
               "frequency weights only", fixed = TRUE)
  set.seed(65)
  f <- rGamma_reg(n = 2L, y = y, x = x, prior_list = pl, weights = w,
                  family = Gamma(link = "log"), weight_type = "frequency")
  expect_true(all(is.finite(f$dispersion)))
  ## unit weights: either convention
  set.seed(65)
  u <- rGamma_reg(n = 2L, y = y, x = x, prior_list = pl, family = Gamma(link = "log"))
  expect_true(all(is.finite(u$dispersion)))
})
