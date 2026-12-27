## Prior weights and an offset in the mixed-model samplers.
## Supported: Gaussian models with a fixed dispersion on the exact route
## (sim_method = "DEFAULT", or simulate = FALSE). Gated (stop rather than be
## ignored): the Gaussian two-block route, a dGamma() dispersion prior, and
## every non-Gaussian model. Explicit weights/offset arguments must match the
## design's. Priors come from Prior_Setup_GLMM() at its defaults.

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

test_that("still gated: the two-block route, a dGamma() dispersion, and rglmerb()", {
  s  <- gate_setup()
  dw <- gate_design(s, weights = rep(2, s$n))
  expect_error(
    run_quiet(rlmerb(n = 20, design = dw, pfamily_list = s$pf,
                     dispprior_list = s$disp, sim_method = "TWO_BLOCK_GIBBS",
                     progbar = FALSE)),
    "exact iid route"
  )
  ## Pooled dGamma() prior on sigma^2, built as in demo Ex_23 (lmebayes).
  m_disp <- s$ps$group.ing_prior
  disp_pf <- dGamma(
    shape          = m_disp$shape,
    rate           = m_disp$rate,
    beta           = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
    Inv_Dispersion = TRUE,
    disp_lower     = m_disp$disp_lower,
    disp_upper     = m_disp$disp_upper
  )
  expect_error(
    run_quiet(rlmerb(n = 20, design = dw, pfamily_list = s$pf,
                     dispprior_list = disp_pf, progbar = FALSE)),
    "exact iid route"
  )
  expect_error(rglmerb(n = 10, design = dw), "non-unit 'weights'")
  do <- gate_design(s, offset = rep(1, s$n))
  expect_error(rglmerb(n = 10, design = do, simulate = FALSE), "non-zero 'offset'")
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
