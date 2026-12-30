## Prior weights and an offset in the mixed-model samplers.
## Supported: Gaussian models with a fixed dispersion (exact and two-block
## routes) or a pooled dGamma() dispersion (exact route), and every
## non-Gaussian model (test-weights-offset-glmm.R). Explicit weights/offset
## arguments must match the design's. Priors come from Prior_Setup_GLMM() at
## its defaults.

gate_setup <- function() {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  ps   <- suppressMessages(Prior_Setup_GLMM(form, data = dat))
  list(dat = dat, form = form, ps = ps, pf = pfamily_list(ps),
       disp = list(dispersion = ps$group.dispersion),
       n = nrow(dat))
}

gate_design <- function(s, weights = NULL, offset = NULL) {
  args <- list(s$form, data = s$dat)
  if (!is.null(weights)) args$weights <- weights
  if (!is.null(offset))  args$offset  <- offset
  suppressMessages(do.call(model_setup, args))
}

run_quiet <- function(expr) {
  utils::capture.output(res <- suppressMessages(expr))
  res
}

test_that("exact route: weights equal replicated rows, offset equals a shifted response", {
  s <- gate_setup()
  set.seed(11)
  w <- sample(1:3, s$n, replace = TRUE)
  d_w   <- gate_design(s, weights = w)
  d_rep <- suppressMessages(model_setup(s$form, data = s$dat[rep(seq_len(s$n), w), ]))

  for (sim in c(FALSE, TRUE)) {
    f_w   <- run_quiet(rlmerb(n = 20, design = d_w,   pfamily_list = s$pf,
                              dispprior_list = s$disp, simulate = sim,
                              progbar = FALSE, verbose = FALSE))
    f_rep <- run_quiet(rlmerb(n = 20, design = d_rep, pfamily_list = s$pf,
                              dispprior_list = s$disp, simulate = sim,
                              progbar = FALSE, verbose = FALSE))
    expect_equal(unlist(f_w$popef.mode), unlist(f_rep$popef.mode),
                 tolerance = 1e-8)
  }

  o <- 10 + 3 * s$dat$Days
  d_o <- gate_design(s, offset = o)
  dat2 <- s$dat
  dat2$Reaction <- dat2$Reaction - o
  d_sh <- suppressMessages(model_setup(s$form, data = dat2))
  f_o  <- run_quiet(rlmerb(n = 20, design = d_o,  pfamily_list = s$pf,
                           dispprior_list = s$disp, simulate = FALSE,
                           verbose = FALSE))
  f_sh <- run_quiet(rlmerb(n = 20, design = d_sh, pfamily_list = s$pf,
                           dispprior_list = s$disp, simulate = FALSE,
                           verbose = FALSE))
  expect_equal(unlist(f_o$popef.mode), unlist(f_sh$popef.mode), tolerance = 1e-8)
})

pooled_disp_prior <- function(ps) {
  ## Pooled dGamma() prior on sigma^2, built as in demo Ex_23 (lmebayes).
  m_disp <- ps$group.ing_prior
  dGamma(
    shape          = m_disp$shape,
    rate           = m_disp$rate,
    beta           = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
    Inv_Dispersion = TRUE,
    disp_lower     = m_disp$disp_lower,
    disp_upper     = m_disp$disp_upper
  )
}

test_that("two-block route: weights equal replicated rows, offset equals a shifted response", {
  s <- gate_setup()
  set.seed(13)
  w <- sample(1:3, s$n, replace = TRUE)
  d_w   <- gate_design(s, weights = w)
  d_rep <- suppressMessages(model_setup(s$form, data = s$dat[rep(seq_len(s$n), w), ]))
  tb <- function(d, n = 20) {
    run_quiet(rlmerb(n = n, design = d, pfamily_list = s$pf,
                     dispprior_list = s$disp, sim_method = "TWO_BLOCK_GIBBS",
                     progbar = FALSE, verbose = FALSE))
  }
  f_w <- tb(d_w); f_rep <- tb(d_rep)
  ## The certified start (the exact mode) and the rate are deterministic.
  expect_equal(unlist(f_w$popef.mode), unlist(f_rep$popef.mode), tolerance = 1e-8)
  expect_equal(f_w$convergence_info$lambda_star,
               f_rep$convergence_info$lambda_star, tolerance = 1e-10)
  expect_identical(f_w$m_convergence, f_rep$m_convergence)

  o <- 10 + 3 * s$dat$Days
  d_o <- gate_design(s, offset = o)
  dat2 <- s$dat
  dat2$Reaction <- dat2$Reaction - o
  d_sh <- suppressMessages(model_setup(s$form, data = dat2))
  f_o <- tb(d_o); f_sh <- tb(d_sh)
  expect_equal(unlist(f_o$popef.mode), unlist(f_sh$popef.mode), tolerance = 1e-8)
  expect_identical(f_o$m_convergence, f_sh$m_convergence)

})

test_that("two-block draws match exact iid draws with weights and an offset", {
  ## Prior from the same weighted, offset model (the real workflow); the
  ## sampler uses ps$design, so prior and sampler share one model.
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  set.seed(15)
  w <- sample(1:3, nrow(dat), replace = TRUE)
  o <- 10 + 3 * dat$Days
  ps <- suppressMessages(Prior_Setup_GLMM(form, data = dat, weights = w, offset = o))
  n  <- 2000
  run <- function(sm) run_quiet(rlmerb(
    n = n, design = ps$design, pfamily_list = pfamily_list(ps),
    dispprior_list = list(dispersion = ps$group.dispersion),
    sim_method = sm, progbar = FALSE, verbose = FALSE))
  set.seed(16); ex <- run("DEFAULT")
  set.seed(17); tb <- run("TWO_BLOCK_GIBBS")
  for (k in names(ex$popef)) {
    a <- ex$popef[[k]]; b <- tb$popef[[k]]
    z <- (colMeans(b) - colMeans(a)) /
      sqrt(apply(a, 2, stats::var) / n + apply(b, 2, stats::var) / n)
    expect_true(all(abs(z) < 4))
    ## SD ratio: sampling sd of log(ratio) is about sqrt(1/n) = 0.022 here.
    expect_true(all(abs(log(apply(b, 2, stats::sd) / apply(a, 2, stats::sd))) < 0.1))
  }
})

test_that("pooled dGamma() sigma^2: offset equals a shifted response", {
  s <- gate_setup()
  dp <- pooled_disp_prior(s$ps)
  o <- 10 + 3 * s$dat$Days
  d_o <- gate_design(s, offset = o)
  dat2 <- s$dat
  dat2$Reaction <- dat2$Reaction - o
  d_sh <- suppressMessages(model_setup(s$form, data = dat2))
  pr_o  <- .lmm_pooled_sigma2_prepare(d_o,  s$pf, s$ps$group.ing_prior$shape,
                                      s$ps$group.ing_prior$rate)
  pr_sh <- .lmm_pooled_sigma2_prepare(d_sh, s$pf, s$ps$group.ing_prior$shape,
                                      s$ps$group.ing_prior$rate)
  for (s2 in c(400, 700, 1200)) {
    expect_equal(.lmm_pooled_sigma2_log_lik(pr_o, s2)$log_lik,
                 .lmm_pooled_sigma2_log_lik(pr_sh, s2)$log_lik, tolerance = 1e-8)
  }
  expect_equal(pr_o$rss_min, pr_sh$rss_min, tolerance = 1e-8)
})

test_that("pooled dGamma() sigma^2: weighted log p(y | sigma^2) matches the full Gaussian marginal", {
  s <- gate_setup()
  set.seed(14)
  w <- sample(1:3, s$n, replace = TRUE)
  o <- 5 * s$dat$Days
  d <- gate_design(s, weights = w, offset = o)
  pre <- .lmm_pooled_sigma2_prepare(d, s$pf, s$ps$group.ing_prior$shape,
                                    s$ps$group.ing_prior$rate)
  mpl <- pre$mpl
  re  <- names(mpl$pop.prior_list)
  g   <- as.integer(d$group)

  ## Brute force: y - o ~ N(Xg mu_gamma, sigma^2 diag(1/w) + Z Psi Z' + Xg Sigma_gamma Xg')
  ## with Xg[i, gamma_k] = D[i, k] * W_k[group(i), ] and Z the block-diagonal
  ## group design.
  Xg <- do.call(cbind, lapply(re, function(k) d$D[, k] * as.matrix(d$W[[k]])[g, , drop = FALSE]))
  mu_g  <- unlist(lapply(re, function(k) as.numeric(mpl$pop.prior_list[[k]]$mu)))
  Sig_g <- as.matrix(Matrix::bdiag(lapply(re, function(k) as.matrix(mpl$pop.prior_list[[k]]$Sigma))))
  Psi   <- as.matrix(mpl$group.Sigma)
  same  <- outer(g, g, "==")
  ZPZ   <- (d$D %*% Psi %*% t(d$D)) * same
  r     <- (d$y - o) - as.numeric(Xg %*% mu_g)
  brute <- function(s2) {
    C <- diag(s2 / w) + ZPZ + Xg %*% Sig_g %*% t(Xg)
    R <- chol(C)
    -sum(log(diag(R))) - 0.5 * sum(backsolve(R, r, transpose = TRUE)^2)
  }
  ll <- function(s2) .lmm_pooled_sigma2_log_lik(pre, s2)$log_lik
  ## Differences across sigma^2 (the omitted constants cancel).
  for (pair in list(c(400, 900), c(600, 1500))) {
    expect_equal(ll(pair[1]) - ll(pair[2]), brute(pair[1]) - brute(pair[2]),
                 tolerance = 1e-6)
  }

  ## and the full route runs with weights and an offset
  f <- run_quiet(rlmerb(n = 50, design = d, pfamily_list = s$pf,
                        dispprior_list = pooled_disp_prior(s$ps),
                        progbar = FALSE, verbose = FALSE))
  expect_true(all(is.finite(unlist(f$popef.mode))))
})

test_that("pooled dGamma() sigma^2: stacked phi1d marginal equals the joint-system marginal", {
  ## The sampler draws sigma^2 with phi1d on the stacked problem (population
  ## coefficients integrated out). Its log density on psi = log(1/sigma^2)
  ## must equal log p(y | sigma^2) + log Gamma prior + Jacobian, as computed
  ## independently by .lmm_pooled_sigma2_log_lik(), up to a constant.
  s <- gate_setup()
  set.seed(15)
  cfgs <- list(
    list(w = NULL, o = NULL),
    list(w = sample(1:3, s$n, replace = TRUE), o = 5 * s$dat$Days)
  )
  for (cfg in cfgs) {
    d <- gate_design(s, weights = cfg$w, offset = cfg$o)
    pre <- .lmm_pooled_sigma2_prepare(d, s$pf, s$ps$group.ing_prior$shape,
                                      s$ps$group.ing_prior$rate)
    pp <- .lmm_pooled_phi1d_prepare(pre)
    expect_equal(pp$rank, pp$p)
    psi <- log(1 / c(300, 500, 700, 1000, 1500))
    diffs <- vapply(psi, function(t) {
      pp$eval(t)$ell -
        (.lmm_pooled_sigma2_log_lik(pre, exp(-t))$log_lik +
           pre$shape * t - pre$rate * exp(t))
    }, numeric(1))
    expect_lt(diff(range(diffs)), 1e-6)
  }
})

test_that("pooled dGamma() sigma^2: draws follow the exact marginal (incl. n = 4000 with weights and offset)", {
  s <- gate_setup()
  set.seed(16)
  w <- sample(1:3, s$n, replace = TRUE)
  d <- gate_design(s, weights = w, offset = 5 * s$dat$Days)
  pre <- .lmm_pooled_sigma2_prepare(d, s$pf, s$ps$group.ing_prior$shape,
                                    s$ps$group.ing_prior$rate)
  pp <- .lmm_pooled_phi1d_prepare(pre)
  ## n = 4000 failed with the earlier chord envelope ("target exceeded the
  ## envelope after repeated rebuilds").
  set.seed(17)
  dr <- .lmm_pooled_sigma2_sample(4000, pre)
  expect_length(dr$dispersion, 4000)
  expect_true(all(is.finite(dr$dispersion) & dr$dispersion > 0))

  ## Probability-integral transform against the grid CDF of psi = -log(sigma^2).
  ctr <- -log(stats::median(dr$dispersion))
  grid <- seq(ctr - 3, ctr + 3, length.out = 3001L)
  lp <- vapply(grid, function(t) pp$eval(t)$ell, numeric(1))
  pw <- exp(lp - max(lp))
  cdf <- cumsum(pw) / sum(pw)
  u <- stats::approx(grid, cdf, xout = -log(dr$dispersion), rule = 2)$y
  expect_gt(suppressWarnings(stats::ks.test(u, "punif")$p.value), 1e-3)
})

test_that("pooled dGamma() sigma^2: reported mode is the mode of the sigma^2 marginal density", {
  s <- gate_setup()
  d <- gate_design(s)
  pre <- .lmm_pooled_sigma2_prepare(d, s$pf, s$ps$group.ing_prior$shape,
                                    s$ps$group.ing_prior$rate)
  pp <- .lmm_pooled_phi1d_prepare(pre)
  set.seed(18)
  dr <- .lmm_pooled_sigma2_sample(5, pre)
  ## log p(sigma^2 | y) = ell(psi) + psi + const with psi = -log(sigma^2)
  ld <- function(s2) pp$eval(-log(s2))$ell - log(s2)
  m <- dr$sigma2_post_mode
  expect_true(ld(m) >= ld(m * 0.999) && ld(m) >= ld(m * 1.001))
  ## The density mode sits below the log-scale mode used as the plug-in.
  expect_lt(m, dr$sigma2_mode)
})

test_that("Prior_Setup_GLMM(): the sigma^2 calibration uses weights and offset", {
  s <- gate_setup()
  o <- 10 + 3 * s$dat$Days
  dat2 <- s$dat
  dat2$Reaction <- dat2$Reaction - o
  ## Values are passed with do.call() so that nothing depends on where the
  ## formula was created (lmer()-style lookup uses the formula's environment).
  ps_o  <- suppressMessages(do.call(Prior_Setup_GLMM,
                                    list(s$form, data = s$dat, offset = o)))
  ps_sh <- suppressMessages(Prior_Setup_GLMM(s$form, data = dat2))
  expect_equal(as.numeric(ps_o$group.dispersion), as.numeric(ps_sh$group.dispersion),
               tolerance = 1e-8)
  expect_equal(ps_o$group.ing_prior$rate, ps_sh$group.ing_prior$rate, tolerance = 1e-8)

  ## Weights averaging about 2: sigma^2 (variance of a unit-weight
  ## observation, as in lmer()) roughly doubles. Before the fix the
  ## calibration ignored the weights (748.6 against 749.3).
  ## seed 14: the weighted lmer() reference converges cleanly (seed 19 gave
  ## a convergence warning, which Prior_Setup_GLMM() treats as an error).
  set.seed(14)
  w <- sample(1:3, s$n, replace = TRUE)
  ps_w <- suppressMessages(do.call(Prior_Setup_GLMM,
                                   list(s$form, data = s$dat, weights = w)))
  dat_w <- s$dat
  dat_w$w_ <- w
  form_w <- stats::as.formula(deparse1(s$form))  # formula environment = here
  ref  <- stats::sigma(lme4::lmer(form_w, data = dat_w, weights = w_, REML = FALSE))^2
  ratio <- as.numeric(ps_w$group.dispersion) / ref
  expect_gt(ratio, 0.7)
  expect_lt(ratio, 1.4)
  expect_gt(as.numeric(ps_w$group.dispersion) / as.numeric(s$ps$group.dispersion), 1.5)
})

test_that("weights and offset are looked up in data first, as in lmer()", {
  s <- gate_setup()
  dat <- s$dat
  set.seed(14)
  dat$w <- sample(1:3, s$n, replace = TRUE)
  dat$o <- 5 * dat$Days
  ## Stray objects with the same names in the calling environment must not
  ## be used when 'data' has the columns (they used to be).
  w <- stats::runif(378)
  o <- numeric(0)
  d_nse <- suppressMessages(model_setup(s$form, data = dat, weights = w, offset = o))
  expect_equal(as.numeric(d_nse$weights), dat$w)
  expect_equal(as.numeric(d_nse$offset), dat$o)

  ## Same prior as passing the vectors themselves.
  ps_nse <- suppressMessages(Prior_Setup_GLMM(s$form, data = dat, weights = w, offset = o))
  ps_vec <- suppressMessages(do.call(Prior_Setup_GLMM,
                                     list(s$form, data = dat, weights = dat$w, offset = dat$o)))
  expect_equal(as.numeric(ps_nse$group.dispersion), as.numeric(ps_vec$group.dispersion),
               tolerance = 1e-10)

  ## Vectors from the caller's environment still work when data has no column.
  ww <- dat$w
  d_var <- suppressMessages(model_setup(s$form, data = s$dat, weights = ww))
  expect_equal(as.numeric(d_var$weights), dat$w)
})

test_that("lFormula() errors are reported, not masked as a grouping-factor error", {
  s <- gate_setup()
  expect_error(
    suppressMessages(do.call(model_setup, list(s$form, data = s$dat, weights = stats::runif(378)))),
    "variable lengths differ"
  )
})

test_that("rglmerb(family = gaussian()) with weights follows rlmerb()", {
  s  <- gate_setup()
  set.seed(12)
  w  <- sample(1:3, s$n, replace = TRUE)
  dw <- gate_design(s, weights = w)
  f_g <- run_quiet(rglmerb(n = 10, design = dw, family = gaussian(),
                           pfamily_list = s$pf, dispprior_list = s$disp,
                           simulate = FALSE, verbose = FALSE))
  f_l <- run_quiet(rlmerb(n = 10, design = dw, pfamily_list = s$pf,
                          dispprior_list = s$disp, simulate = FALSE,
                          verbose = FALSE))
  expect_equal(unlist(f_g$popef.mode), unlist(f_l$popef.mode), tolerance = 1e-8)
  ## explicit arguments must still match the design
  expect_error(run_quiet(rglmerb(n = 10, design = dw, family = gaussian(),
                                 pfamily_list = s$pf, dispprior_list = s$disp,
                                 weights = 2, simulate = FALSE)),
               "must match the design")
})

test_that("explicit weights or offset arguments must match the design", {
  s <- gate_setup()
  d <- gate_design(s)
  expect_error(rlmerb(n = 10, design = d, weights = 2), "must match the design")
  expect_error(rlmerb(n = 10, design = d, offset = 0.5, simulate = FALSE),
               "must match the design")
  ## Explicitly repeating the design's values is fine.
  expect_silent(.lmebayes_check_explicit_weights_offset(
    d, offset = NULL, weights = 1, offset_missing = FALSE,
    weights_missing = FALSE, where = "test"
  ))
  ## The full gate on the non-Gaussian samplers resolves explicit values too.
  expect_silent(.lmebayes_gate_weights_offset(
    d, offset = NULL, weights = 1,
    offset_missing = TRUE, weights_missing = TRUE, where = "test"
  ))
})

test_that("model_setup()/Prior_Setup_GLMM() pass weights and offset once to the glmmTMB reference", {
  ## Weights and offset were passed to glmmTMB() twice ("formal argument
  ## matched by multiple actual arguments") for every family with a glmmTMB
  ## reference fit. Prior_Setup_GLMM() is not gated, so weighted and offset
  ## models must still set up.
  dat <- lme4::cbpp
  dat$prop <- dat$incidence / dat$size

  ps_w <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(
    prop ~ 1 + (1 | herd), data = dat, family = binomial(),
    weights = dat$size
  )))
  expect_identical(ps_w$calibration_source, "glmmTMB")
  expect_equal(unname(ps_w$design$weights), dat$size)

  ps_o <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(
    incidence ~ 1 + (1 | herd), data = dat, family = poisson(),
    offset = log(dat$size)
  )))
  expect_identical(ps_o$calibration_source, "glmmTMB")
  expect_equal(unname(ps_o$design$offset), log(dat$size))
})
