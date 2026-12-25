## Reference-fit safeguards in model_setup() / Prior_Setup_GLMM():
##  - 'start' goes to the full-formula reference fit only, not to the
##    random-intercept-only null model (which has fewer parameters);
##  - the reference fixed-effect covariance is checked against the RX-based
##    one before it sets the prior covariances.

test_that("Prior_Setup_GLMM: full-model 'start' is not passed to the null model", {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  ref  <- lme4::lmer(form, data = dat,
                     control = lme4::lmerControl(optimizer = "bobyqa"))
  st   <- list(theta = lme4::getME(ref, "theta"))   # two thetas; null model has one

  expect_no_error(
    ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01, start = st)
  )
  expect_s3_class(ps, "Prior_Setup_GLMM")
})

test_that("reference vcov check: agreeing covariances are kept", {
  ref <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                     data = lme4::cbpp, family = binomial())
  V   <- as.matrix(stats::vcov(ref))
  chk <- glmbayesCore:::.lmebayes_reference_vcov_check(ref, V, "test fit")
  expect_equal(chk$V, V)
  expect_true(all(chk$se_ratio > 0.5 & chk$se_ratio < 2))
})

test_that("reference vcov check: a too-small covariance is replaced by the RX one", {
  ref <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                     data = lme4::cbpp, family = binomial())
  V_bad <- as.matrix(stats::vcov(ref)) / 1000   # standard errors ~30 times too small
  expect_warning(
    chk <- glmbayesCore:::.lmebayes_reference_vcov_check(ref, V_bad, "test fit"),
    "differ by more than a factor"
  )
  V_rx <- as.matrix(suppressWarnings(stats::vcov(ref, use.hessian = FALSE)))
  expect_equal(unname(chk$V), unname(V_rx))
  expect_match(chk$source, "RX-based")
})

test_that("restart helper returns a converged fit unchanged", {
  ref <- lme4::lmer(Reaction ~ Days + (Days || Subject), data = lme4::sleepstudy)
  out <- glmbayesCore:::.lmebayes_mer_restart_if_unconverged(
    ref, function(start) stop("refit should not be called"), "test fit"
  )
  expect_identical(out, ref)
  expect_null(attr(out, "lmebayes_restart"))
})
