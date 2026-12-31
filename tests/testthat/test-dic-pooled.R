## DIC of pooled fits (rlmb / rglmb) through .glmbayes_pooled_dic(), and the
## extractAIC() / deviance() methods (DESIGN_model_comparison.md, round 1c,
## glmbayesCore part). Hand-built fit objects, so every family and
## dispersion treatment is covered without the samplers.

dp_cars <- function() {
  y <- datasets::cars$dist
  x <- cbind("(Intercept)" = 1, speed = datasets::cars$speed)
  list(y = y, x = x, n = length(y))
}

## An rglmb-like fit with S draws around the least-squares fit.
dp_fake_fit <- function(family = stats::gaussian(), S = 200L, dispersion = 236,
                        offset = NULL, weights = NULL, y = NULL, seed = 4) {
  set.seed(seed)
  d <- dp_cars()
  if (!is.null(y)) d$y <- y
  wt <- if (is.null(weights)) rep(1, d$n) else weights
  g <- stats::glm(d$y ~ d$x - 1, family = family, weights = wt,
                  offset = if (is.null(offset)) NULL else offset)
  B <- MASS::mvrnorm(S, stats::coef(g), stats::vcov(g))
  colnames(B) <- colnames(d$x)
  fit <- list(
    coefficients = B, coef.mode = stats::coef(g), dispersion = dispersion,
    y = d$y, x = d$x, prior.weights = wt, famfunc = glmbfamfunc(family),
    family = family, offset2 = offset,
    pfamily = dNormal(mu = c(0, 0), Sigma = diag(1e4, 2), dispersion = 1),
    Prior = list(mean = c(0, 0), Variance = diag(1e4, 2))
  )
  class(fit) <- c("rlmb", "rglmb", "glmb", "glm", "lm")
  fit
}

## The DIC that summary.rglmb() computed before this change.
dp_old_dic <- function(fit) {
  off <- if (is.null(fit$offset2)) rep(0, length(fit$y)) else fit$offset2
  disp <- fit$dispersion
  wt <- fit$prior.weights
  if (length(disp) == 1L && fit$family$family %in% c("gaussian", "Gamma")) {
    wt <- wt / disp
    disp <- 1
  }
  DIC_Info(fit$coefficients, y = fit$y, x = fit$x, alpha = off,
           f1 = fit$famfunc$f1, f4 = fit$famfunc$f4, wt = wt, dispersion = disp)
}

dp_vec <- function(d) c(Dbar = d$Dbar, pD = d$pD, DIC = d$DIC)

test_that("the pooled DIC equals summary.rglmb()'s previous computation", {
  d <- dp_cars()
  cases <- list(
    dp_fake_fit(stats::gaussian()),
    dp_fake_fit(stats::gaussian(), offset = 0.5 * d$x[, 2]),
    dp_fake_fit(stats::gaussian(), weights = rep(1:2, 25)),
    dp_fake_fit(stats::gaussian(), dispersion = stats::rgamma(200, 50, 50 / 236)),
    dp_fake_fit(poisson(), dispersion = 1, y = round(d$y)),
    dp_fake_fit(Gamma(link = "log"), dispersion = 0.3, y = d$y + 1)
  )
  for (fit in cases) {
    new <- .rglmb_dic_info(fit)
    old <- dp_old_dic(fit)
    expect_equal(dp_vec(new), dp_vec(old), tolerance = 1e-12)
    expect_equal(new$Deviance, old$Deviance, tolerance = 1e-12)
    ## summary() and the methods report the same values
    s <- summary(fit)
    expect_equal(c(pD = s$pD, DIC = s$DIC), extractAIC(fit), tolerance = 1e-12)
    expect_equal(deviance(fit), as.numeric(old$Deviance), tolerance = 1e-12)
    expect_equal(extractAIC(s), extractAIC(fit))
    expect_equal(deviance(s), deviance(fit))
  }
})

test_that("frequency weights: the fit's wrapped famfunc carries the term", {
  d <- dp_cars()
  w <- rep(1:2, 25)
  fit <- dp_fake_fit(stats::gaussian(), weights = w)
  fit$famfunc <- .glmbayes_famfunc_for_weight_type(fit$famfunc, stats::gaussian(),
                                                   w, "frequency")
  ## replicated rows with unit weights give the same DIC
  i <- rep(seq_len(d$n), w)
  fit_r <- fit
  fit_r$y <- d$y[i]; fit_r$x <- d$x[i, ]; fit_r$prior.weights <- rep(1, length(i))
  fit_r$famfunc <- glmbfamfunc(stats::gaussian())
  expect_equal(extractAIC(fit), extractAIC(fit_r), tolerance = 1e-10)
})

test_that("one fixed coefficient vector with dispersion draws uses every draw", {
  fit <- dp_fake_fit(stats::gaussian(), dispersion = stats::rgamma(500, 50, 50 / 236))
  fit$coefficients <- fit$coefficients[1, , drop = FALSE]
  B_rep <- fit$coefficients[rep(1, 500), , drop = FALSE]
  full <- DIC_Info(B_rep, y = fit$y, x = fit$x, alpha = 0, f1 = fit$famfunc$f1,
                   f4 = fit$famfunc$f4, wt = fit$prior.weights,
                   dispersion = fit$dispersion)
  expect_equal(dp_vec(.rglmb_dic_info(fit)), dp_vec(full), tolerance = 1e-12)
  ## DIC_Info() with the single row used only the first dispersion draw
  one <- DIC_Info(fit$coefficients, y = fit$y, x = fit$x, alpha = 0,
                  f1 = fit$famfunc$f1, f4 = fit$famfunc$f4,
                  wt = fit$prior.weights, dispersion = fit$dispersion)
  expect_false(isTRUE(all.equal(one$Dbar, full$Dbar)))
  ## extractAIC() works on dGamma (rGamma_reg-classed) fits
  class(fit) <- c("rGamma_reg", class(fit))
  expect_equal(extractAIC(fit), c(pD = full$pD, DIC = full$DIC), tolerance = 1e-12)
})

test_that("pooled and hierarchical DIC use the same deviance", {
  ## A hierarchical fit whose groups all share the pooled coefficients in
  ## every draw has exactly the pooled DIC.
  d <- dp_cars()
  dat <- data.frame(dist = d$y, speed = d$x[, 2],
                    g = factor(rep(paste0("g", 1:5), each = 10)))
  fit <- dp_fake_fit(stats::gaussian())
  ms <- suppressMessages(model_setup(dist ~ speed + (speed || g), data = dat,
                                     fit_mer = FALSE))
  S <- nrow(fit$coefficients)
  ge <- do.call(rbind, lapply(seq_len(S), function(s) {
    data.frame(draw = s, g = levels(dat$g),
               "(Intercept)" = fit$coefficients[s, 1],
               speed = fit$coefficients[s, 2], check.names = FALSE)
  }))
  hfit <- list(groupef = ge, design = ms, family = stats::gaussian(),
               prior = list(dispersion_mode = "fixed"), group.dispersion = 236)
  expect_equal(dp_vec(.lmebayes_hier_dic(hfit)), dp_vec(.rglmb_dic_info(fit)),
               tolerance = 1e-10)
})

test_that("a summary is not an rglmb fit, and the methods still accept it", {
  fit <- dp_fake_fit(stats::gaussian())
  s <- summary(fit)
  expect_identical(class(s), c("summary.rglmb", "glm", "lm"))
  expect_false(inherits(s, "rglmb"))
  expect_equal(extractAIC(s), extractAIC(fit))
  expect_equal(deviance(s), deviance(fit))
  expect_equal(nobs(s), length(fit$y))
  expect_identical(family(s)$family, "gaussian")
})
