## Conditional (observation-level) DIC for hierarchical fits
## (DESIGN_model_comparison.md, round 1a). The checks use hand-built fit
## objects (draws chosen at random), so every family, dispersion treatment
## and weighting can be compared with a direct computation from the base R
## densities, independent of the samplers.

dic_data <- function(seed = 1) {
  set.seed(seed)
  J <- 5L; nj <- 6L; n <- J * nj
  dat <- data.frame(
    g = factor(rep(paste0("g", 1:J), each = nj)),
    x = stats::rnorm(n),
    z = stats::runif(n),
    w = sample(1:3, n, replace = TRUE),
    o = stats::rnorm(n, sd = 0.1)
  )
  dat$yg <- 1 + dat$x + 0.5 * dat$z + stats::rnorm(n)
  dat$yp <- stats::rpois(n, exp(0.5 + 0.3 * dat$x))
  dat$yb <- stats::rbinom(n, 1, stats::plogis(0.2 + dat$x))
  dat$yG <- stats::rgamma(n, shape = 2, rate = 2 / exp(0.3 + 0.2 * dat$x))
  dat
}

## A fit-like list: S draws of the group effects (and common effects).
dic_fake_fit <- function(design, family, S = 40L, phi = NULL, phi_draws = NULL,
                         seed = 2) {
  set.seed(seed)
  re <- design$groupef.names
  gl <- levels(design$group)
  groupef <- do.call(rbind, lapply(seq_len(S), function(s) {
    df <- data.frame(draw = s, grp = gl, stringsAsFactors = FALSE)
    for (k in re) df[[k]] <- stats::rnorm(length(gl), sd = 0.3) + 0.5
    df
  }))
  names(groupef)[2] <- design$group_name
  fit <- list(groupef = groupef, design = design, family = family,
              prior = list(dispersion_mode = if (is.null(phi_draws)) "fixed" else "gamma",
                           group.dispersion = phi))
  fit$group.dispersion <- if (is.null(phi_draws)) phi else phi_draws
  if (ncol(design$X_common) > 0L) {
    fit$commonef <- matrix(stats::rnorm(S * ncol(design$X_common), 0.4, 0.2), S,
                           dimnames = list(NULL, colnames(design$X_common)))
  }
  fit
}

## Direct computation: linear predictor per draw, -2 log density summed.
dic_brute <- function(fit, w = NULL) {
  d <- fit$design; fam <- fit$family$family
  y <- d$y; n <- length(y)
  wo <- if (is.null(d$weights)) rep(1, n) else d$weights
  off <- if (is.null(d$offset)) rep(0, n) else d$offset
  ge <- fit$groupef
  S <- max(ge$draw)
  ws <- if (is.null(w)) rep(1 / S, S) else w / sum(w)
  freq <- identical(d$weight_type, "frequency")
  eta_s <- function(s) {
    B <- as.matrix(ge[ge$draw == s, d$groupef.names, drop = FALSE])
    rownames(B) <- ge[ge$draw == s, d$group_name]
    e <- off + rowSums(d$D * B[as.character(d$group), , drop = FALSE])
    if (!is.null(fit$commonef)) e <- e + as.vector(d$X_common %*% fit$commonef[s, ])
    e
  }
  phi_s <- function(s) {
    if (fam == "gaussian") {
      if (identical(fit$prior$dispersion_mode, "gamma")) return(fit$group.dispersion[s])
      p <- fit$group.dispersion
      if (length(p) > 1L) return(p[as.character(d$group)])
      return(p)
    }
    if (fam == "Gamma") return(fit$prior$group.dispersion)
    1
  }
  dev <- function(eta, phi) {
    if (fam == "gaussian") {
      if (freq) {   # w_i replicated rows, unit weights
        i <- rep(seq_len(n), wo)
        return(-2 * sum(stats::dnorm(y[i], eta[i], sqrt(rep_len(phi, n)[i]), log = TRUE)))
      }
      return(-2 * sum(stats::dnorm(y, eta, sqrt(phi / wo), log = TRUE)))
    }
    if (fam == "poisson") return(-2 * sum(wo * stats::dpois(y, exp(eta), log = TRUE)))
    if (fam == "binomial") return(-2 * sum(stats::dbinom(wo * y, wo, stats::plogis(eta), log = TRUE)))
    if (fam == "Gamma") {
      if (freq) {
        i <- rep(seq_len(n), wo)
        return(-2 * sum(stats::dgamma(y[i], shape = 1 / phi, scale = exp(eta[i]) * phi, log = TRUE)))
      }
      return(-2 * sum(stats::dgamma(y, shape = wo / phi, scale = exp(eta) * phi / wo, log = TRUE)))
    }
  }
  Ds <- vapply(seq_len(S), function(s) dev(eta_s(s), phi_s(s)), numeric(1))
  eta_bar <- Reduce(`+`, lapply(seq_len(S), function(s) ws[s] * eta_s(s)))
  phi_bar <- if (fam == "gaussian" && identical(fit$prior$dispersion_mode, "gamma")) {
    sum(ws * fit$group.dispersion)
  } else {
    phi_s(1)
  }
  Dbar <- sum(ws * Ds)
  Dthetabar <- dev(eta_bar, phi_bar)
  c(Dbar = Dbar, pD = Dbar - Dthetabar, DIC = 2 * Dbar - Dthetabar)
}

dic_vec <- function(d) c(Dbar = d$Dbar, pD = d$pD, DIC = d$DIC)

test_that("conditional DIC matches the base R densities: Gaussian", {
  dat <- dic_data()
  ## random intercept and slope, a common effect (z), weights and an offset
  d <- suppressMessages(model_setup(yg ~ x + z + (x || g), data = dat,
                                    weights = w, offset = o, fit_mer = FALSE))
  expect_identical(d$commonef.names, "z")
  fit <- dic_fake_fit(d, stats::gaussian(), phi = 0.9)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit)), dic_brute(fit), tolerance = 1e-10)
  ## importance weights on the draws
  wts <- stats::runif(40)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit, w = wts)), dic_brute(fit, w = wts),
               tolerance = 1e-10)
  ## per-group fixed sigma^2
  fit_v <- fit
  fit_v$group.dispersion <- stats::setNames(c(0.5, 0.8, 1, 1.3, 2), levels(d$group))
  expect_equal(dic_vec(.lmebayes_hier_dic(fit_v)), dic_brute(fit_v), tolerance = 1e-10)
  ## sampled pooled sigma^2: plug-in at the mean of sigma^2
  fit_s <- dic_fake_fit(d, stats::gaussian(), phi_draws = stats::runif(40, 0.6, 1.4))
  expect_equal(dic_vec(.lmebayes_hier_dic(fit_s)), dic_brute(fit_s), tolerance = 1e-10)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit_s, w = wts)), dic_brute(fit_s, w = wts),
               tolerance = 1e-10)
})

test_that("frequency weights equal replicated rows (Gaussian and Gamma)", {
  dat <- dic_data()
  d <- suppressMessages(model_setup(yg ~ x + (x || g), data = dat, weights = w,
                                    weight_type = "frequency", fit_mer = FALSE))
  expect_identical(d$weight_type, "frequency")
  fit <- dic_fake_fit(d, stats::gaussian(), phi = 0.9)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit)), dic_brute(fit), tolerance = 1e-10)
  fit_s <- dic_fake_fit(d, stats::gaussian(), phi_draws = stats::runif(40, 0.6, 1.4))
  expect_equal(dic_vec(.lmebayes_hier_dic(fit_s)), dic_brute(fit_s), tolerance = 1e-10)

  dG <- suppressMessages(model_setup(yG ~ x + (x || g), data = dat, weights = w,
                                     family = Gamma(link = "log"),
                                     weight_type = "frequency", fit_mer = FALSE))
  fitG <- dic_fake_fit(dG, Gamma(link = "log"), phi = 0.4)
  fitG$prior$group.dispersion <- 0.4
  expect_equal(dic_vec(.lmebayes_hier_dic(fitG)), dic_brute(fitG), tolerance = 1e-10)
})

test_that("conditional DIC matches the base R densities: Poisson, binomial, Gamma", {
  dat <- dic_data()
  dp <- suppressMessages(model_setup(yp ~ x + (x || g), data = dat, weights = w,
                                     offset = o, family = poisson(), fit_mer = FALSE))
  fp <- dic_fake_fit(dp, poisson())
  expect_equal(dic_vec(.lmebayes_hier_dic(fp)), dic_brute(fp), tolerance = 1e-10)
  wts <- stats::runif(40)
  expect_equal(dic_vec(.lmebayes_hier_dic(fp, w = wts)), dic_brute(fp, w = wts),
               tolerance = 1e-10)

  db <- suppressMessages(model_setup(yb ~ x + (x || g), data = dat,
                                     family = binomial(), fit_mer = FALSE))
  fb <- dic_fake_fit(db, binomial())
  expect_equal(dic_vec(.lmebayes_hier_dic(fb)), dic_brute(fb), tolerance = 1e-10)

  dG <- suppressMessages(model_setup(yG ~ x + (x || g), data = dat, weights = w,
                                     family = Gamma(link = "log"), fit_mer = FALSE))
  fG <- dic_fake_fit(dG, Gamma(link = "log"))
  fG$prior$group.dispersion <- 0.4
  expect_equal(dic_vec(.lmebayes_hier_dic(fG)), dic_brute(fG), tolerance = 1e-10)
})

test_that("a common effect held fixed equals the same value in the offset", {
  dat <- dic_data()
  d <- suppressMessages(model_setup(yg ~ x + z + (x || g), data = dat,
                                    fit_mer = FALSE))
  fit <- dic_fake_fit(d, stats::gaussian(), phi = 0.9)
  fit$commonef[] <- 0.7                      # every draw at alpha = 0.7
  d0 <- suppressMessages(model_setup(yg ~ x + (x || g), data = dat,
                                     offset = 0.7 * z, fit_mer = FALSE))
  fit0 <- fit
  fit0$design <- d0
  fit0$commonef <- NULL
  expect_equal(dic_vec(.lmebayes_hier_dic(fit)), dic_vec(.lmebayes_hier_dic(fit0)),
               tolerance = 1e-10)
})

test_that("rlmerb(): extractAIC() and summary() report the same DIC", {
  dat <- lme4::sleepstudy
  f <- Reaction ~ Days + (Days || Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  ps <- suppressMessages(Prior_Setup_GLMM(f, data = dat))
  pf <- pfamily_list(ps)
  set.seed(9)
  fit <- rlmerb(n = 300, design = d, pfamily_list = pf,
                dispprior_list = list(dispersion = ps$group.dispersion),
                progbar = FALSE, verbose = FALSE, print_icm_table = FALSE)
  a <- extractAIC(fit)
  expect_named(a, c("pD", "DIC"))
  sm <- summary(fit)
  expect_equal(unname(sm$dic[c("pD", "DIC")]), unname(a))
  expect_output(print(sm), "Effective number of parameters (pD)", fixed = TRUE)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit)), dic_brute(fit), tolerance = 1e-8)
  ## pD lies between complete pooling (2 coefficients) and no pooling
  ## (18 subjects x 2)
  expect_gt(a[["pD"]], 2)
  expect_lt(a[["pD"]], 36)

  ## pooled dGamma() sigma^2 and a common effect
  f2 <- Reaction ~ Days + (1 | Subject)
  d2 <- suppressMessages(model_setup(f2, data = dat))
  ps2 <- suppressMessages(Prior_Setup_GLMM(f2, data = dat))
  m <- ps2$group.ing_prior
  pooled <- dGamma(shape = m$shape, rate = m$rate,
                   beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
                   Inv_Dispersion = TRUE, disp_lower = m$disp_lower,
                   disp_upper = m$disp_upper)
  fit2 <- rlmerb(n = 300, design = d2, pfamily_list = pfamily_list(ps2),
                 dispprior_list = pooled, progbar = FALSE, verbose = FALSE,
                 print_icm_table = FALSE)
  expect_equal(dic_vec(.lmebayes_hier_dic(fit2)), dic_brute(fit2), tolerance = 1e-8)
  expect_named(extractAIC(fit2), c("pD", "DIC"))

  ## no draws: NULL
  pt <- rlmerb(design = d2, pfamily_list = pfamily_list(ps2),
               dispprior_list = list(dispersion = ps2$group.dispersion),
               simulate = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_null(extractAIC(pt))
})
