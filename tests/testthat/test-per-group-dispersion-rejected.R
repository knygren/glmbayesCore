## Per-group random residual dispersion (a dGamma_list() prior) has no
## convergence bound yet, so glmbayesCore's samplers reject it; the sampler
## stays in lmebayesCore.

test_that("route key rejects per-group dGamma_list() dispersion", {
  expect_error(
    glmbayesCore:::.lmebayes_reg_route_key(
      family = stats::gaussian(), disp_mode = "gamma_list",
      any_non_normal = FALSE
    ),
    "lmebayesCore"
  )
  expect_identical(
    glmbayesCore:::.lmebayes_reg_route_key(
      family = stats::gaussian(), disp_mode = "gamma",
      any_non_normal = FALSE
    ),
    "lmm_gamma_known"
  )
})

test_that("engine validator rejects per-group ING measurement priors", {
  flat_group <- list(
    shape_group      = c(a = 2, b = 2),
    rate_group       = c(a = 1, b = 1),
    disp_lower_group = c(a = 0.1, b = 0.1),
    disp_upper_group = c(a = 10, b = 10)
  )
  expect_error(
    glmbayesCore:::.rLMM_validate_ing_measurement_prior_list(
      flat_group, p_re = 1L, fn_name = "rLMMindepNormalGamma_reg_known_vcov",
      group_levels = c("a", "b")
    ),
    "per-group random residual dispersion"
  )
})
