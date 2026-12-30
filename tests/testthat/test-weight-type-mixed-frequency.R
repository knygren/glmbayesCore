## Gaussian mixed models with frequency weights: each row stands for w_i
## identical rows, so the reference fit, the calibrated priors and the
## pooled sigma^2 posterior must match the same model fitted to the data with
## every row repeated w_i times. The frequency reference is glmmTMB with
## weights = w (lmer() reads weights as precision weights); the replicated
## reference is lmer(), so values agree to optimiser precision.

freq_setup <- function() {
  dm <- lme4::sleepstudy
  set.seed(14)
  w <- sample(1:3, nrow(dm), replace = TRUE)
  form <- Reaction ~ Days + (Days || Subject)
  list(dm = dm, w = w, form = form, dr = dm[rep(seq_len(nrow(dm)), w), ])
}

test_that("model_setup(frequency): variance components match the replicated rows", {
  skip_if_not_installed("glmmTMB")
  s <- freq_setup()
  d_f <- suppressMessages(do.call(model_setup, list(s$form, data = s$dm, weights = s$w,
                                                    weight_type = "frequency")))
  d_r <- suppressMessages(model_setup(s$form, data = s$dr))
  expect_identical(d_f$weight_type, "frequency")
  expect_s3_class(d_f$glmmTMB_fit, "glmmTMB")
  expect_equal(unname(d_f$Psi), unname(d_r$Psi), tolerance = 1e-3)
  expect_equal(as.numeric(d_f$dispersion), as.numeric(d_r$dispersion), tolerance = 1e-3)
})

test_that("Prior_Setup_GLMM(frequency): priors match the replicated rows", {
  skip_if_not_installed("glmmTMB")
  s <- freq_setup()
  ps_f <- suppressMessages(do.call(Prior_Setup_GLMM, list(s$form, data = s$dm, weights = s$w,
                                                          weight_type = "frequency")))
  ps_r <- suppressMessages(Prior_Setup_GLMM(s$form, data = s$dr))
  expect_identical(ps_f$calibration_source, "glmmTMB")
  expect_equal(as.numeric(ps_f$group.dispersion), as.numeric(ps_r$group.dispersion),
               tolerance = 1e-3)
  expect_equal(as.numeric(ps_f$group.ing_prior$shape), as.numeric(ps_r$group.ing_prior$shape),
               tolerance = 1e-3)
  expect_equal(as.numeric(ps_f$group.ing_prior$rate), as.numeric(ps_r$group.ing_prior$rate),
               tolerance = 1e-3)
  for (k in names(ps_r$pop.prior_list)) {
    expect_equal(unname(ps_f$pop.prior_list[[k]]$mu), unname(ps_r$pop.prior_list[[k]]$mu),
                 tolerance = 1e-3)
    expect_equal(as.numeric(ps_f$pop.prior_list[[k]]$dispersion),
                 as.numeric(ps_r$pop.prior_list[[k]]$dispersion), tolerance = 1e-3)
  }
  ## provenance recorded on the dispersion values (non-unit weights)
  expect_identical(attr(ps_f$group.dispersion, "glmbayes_weight_type"), "frequency")
  expect_null(attr(ps_r$group.dispersion, "glmbayes_weight_type"))
})

test_that("rlmerb(frequency), pooled dGamma() sigma^2: same posterior as the replicated rows", {
  skip_if_not_installed("glmmTMB")
  s <- freq_setup()
  ## one prior for both fits (built on the replicated rows)
  ps <- suppressMessages(Prior_Setup_GLMM(s$form, data = s$dr))
  m <- ps$group.ing_prior
  disp <- dGamma(shape = m$shape, rate = m$rate,
                 beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
                 Inv_Dispersion = TRUE, disp_lower = m$disp_lower, disp_upper = m$disp_upper)
  d_f <- suppressMessages(do.call(model_setup, list(s$form, data = s$dm, weights = s$w,
                                                    weight_type = "frequency")))
  d_r <- suppressMessages(model_setup(s$form, data = s$dr))
  set.seed(15)
  f_f <- suppressMessages(rlmerb(n = 200, design = d_f, pfamily_list = pfamily_list(ps),
                                 dispprior_list = disp, progbar = FALSE, verbose = FALSE,
                                 print_icm_table = FALSE))
  set.seed(15)
  f_r <- suppressMessages(rlmerb(n = 200, design = d_r, pfamily_list = pfamily_list(ps),
                                 dispprior_list = disp, progbar = FALSE, verbose = FALSE,
                                 print_icm_table = FALSE))
  expect_equal(f_f$group.dispersion, f_r$group.dispersion, tolerance = 1e-6)
  expect_equal(unlist(f_f$popef.mode), unlist(f_r$popef.mode), tolerance = 1e-6)
})

gamma_freq_setup <- function() {
  set.seed(52)
  J <- 10L
  nj <- 6L
  g <- factor(rep(seq_len(J), each = nj))
  xg <- rep(stats::rnorm(J), each = nj)
  mu <- exp(1 + 0.3 * xg + rep(stats::rnorm(J, 0, 0.3), each = nj))
  dat <- data.frame(y = stats::rgamma(J * nj, shape = 4, rate = 4 / mu), xg = xg, g = g,
                    w = sample(1:3, J * nj, replace = TRUE))
  list(dat = dat, form = y ~ xg + (1 | g),
       dr = dat[rep(seq_len(nrow(dat)), dat$w), ])
}

test_that("Gamma, frequency weights: reference phi and priors match the replicated rows", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  s <- gamma_freq_setup()
  fam <- Gamma(link = "log")
  ps_f <- suppressWarnings(suppressMessages(do.call(Prior_Setup_GLMM, list(
    s$form, data = s$dat, family = fam, weights = s$dat$w, weight_type = "frequency"))))
  ps_r <- suppressWarnings(suppressMessages(Prior_Setup_GLMM(s$form, data = s$dr,
                                                             family = fam)))
  expect_equal(as.numeric(ps_f$group.dispersion), as.numeric(ps_r$group.dispersion),
               tolerance = 1e-3)
  for (k in names(ps_r$pop.prior_list)) {
    expect_equal(unname(ps_f$pop.prior_list[[k]]$mu), unname(ps_r$pop.prior_list[[k]]$mu),
                 tolerance = 1e-3)
  }
  ## precision weights give a different phi (shape w_i / phi)
  ps_p <- suppressWarnings(suppressMessages(do.call(Prior_Setup_GLMM, list(
    s$form, data = s$dat, family = fam, weights = s$dat$w))))
  expect_false(isTRUE(all.equal(as.numeric(ps_p$group.dispersion),
                                as.numeric(ps_f$group.dispersion), tolerance = 1e-3)))
})

test_that("Poisson: frequency and precision weights give the same priors", {
  skip_on_cran()
  skip_if_not_installed("glmmTMB")
  set.seed(53)
  J <- 10L
  nj <- 6L
  g <- factor(rep(seq_len(J), each = nj))
  xg <- rep(stats::rnorm(J), each = nj)
  dat <- data.frame(y = stats::rpois(J * nj, exp(0.5 + 0.4 * xg)), xg = xg, g = g,
                    w = sample(1:3, J * nj, replace = TRUE))
  form <- y ~ xg + (1 | g)
  ps_f <- suppressWarnings(suppressMessages(do.call(Prior_Setup_GLMM, list(
    form, data = dat, family = poisson(), weights = dat$w, weight_type = "frequency"))))
  ps_p <- suppressWarnings(suppressMessages(do.call(Prior_Setup_GLMM, list(
    form, data = dat, family = poisson(), weights = dat$w))))
  for (k in names(ps_p$pop.prior_list)) {
    expect_equal(unname(ps_f$pop.prior_list[[k]]$mu), unname(ps_p$pop.prior_list[[k]]$mu),
                 tolerance = 1e-8)
    expect_equal(unname(ps_f$pop.prior_list[[k]]$Sigma), unname(ps_p$pop.prior_list[[k]]$Sigma),
                 tolerance = 1e-8)
  }
})

test_that("a Prior_Setup_GLMM() dispersion records its weight type; rlmerb() says when it differs", {
  skip_if_not_installed("glmmTMB")
  s <- freq_setup()
  ps_f <- suppressMessages(do.call(Prior_Setup_GLMM, list(s$form, data = s$dm, weights = s$w,
                                                          weight_type = "frequency")))
  d_p <- suppressMessages(do.call(model_setup, list(s$form, data = s$dm, weights = s$w)))
  expect_message(
    rlmerb(n = 5, design = d_p, pfamily_list = pfamily_list(ps_f),
           dispprior_list = list(dispersion = ps_f$group.dispersion), simulate = FALSE,
           verbose = FALSE, print_icm_table = FALSE),
    "weight_type = \"frequency\"", fixed = TRUE
  )
})
