## Prior_Setup() records the weight convention on the dispersion values it
## calibrates (non-unit weights only); the pfamily constructors carry it, and
## rglmb() / rlmb() give a message when it differs from the fit's. Hand-built
## priors carry nothing and are never checked.

prov_setup <- function() {
  d <- datasets::cars
  set.seed(81)
  d$w <- sample(1:3, nrow(d), replace = TRUE)
  d
}

test_that("Prior_Setup() tags only with non-unit weights", {
  d <- prov_setup()
  ps_w <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d,
                                       weights = w, weight_type = "frequency"))
  ps_u <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d))
  expect_identical(attr(ps_w$dispersion, "glmbayes_weight_type"), "frequency")
  expect_identical(attr(ps_w$shape_ING, "glmbayes_weight_type"), "frequency")
  expect_null(attr(ps_u$dispersion, "glmbayes_weight_type"))
  pf <- dIndependent_Normal_Gamma(ps_w$mu, ps_w$Sigma, shape = ps_w$shape_ING,
                                  rate = ps_w$rate)
  expect_identical(attr(pf, "glmbayes_weight_type"), "frequency")
  expect_null(attr(dNormal(ps_u$mu, ps_u$Sigma, dispersion = 2), "glmbayes_weight_type"))
})

test_that("rlmb()/rglmb(): message on a mismatch, none when they agree or for hand-built priors", {
  d <- prov_setup()
  y <- d$dist
  x <- cbind(1, d$speed)
  ps_f <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d,
                                       weights = w, weight_type = "frequency"))
  pf_f <- dIndependent_Normal_Gamma(ps_f$mu, ps_f$Sigma, shape = ps_f$shape_ING,
                                    rate = ps_f$rate)
  expect_message(rlmb(n = 5, y = y, x = x, pfamily = pf_f, weights = d$w,
                      progbar = FALSE),
                 "weight_type = \"frequency\"", fixed = TRUE)
  expect_no_message(rlmb(n = 5, y = y, x = x, pfamily = pf_f, weights = d$w,
                         weight_type = "frequency", progbar = FALSE),
                    message = "the prior was set up")
  pf_hand <- dIndependent_Normal_Gamma(as.numeric(ps_f$mu), ps_f$Sigma, shape = 3, rate = 600)
  expect_no_message(rlmb(n = 5, y = y, x = x, pfamily = pf_hand, weights = d$w,
                         progbar = FALSE),
                    message = "the prior was set up")
  pf_n <- dNormal(ps_f$mu, ps_f$Sigma, dispersion = ps_f$dispersion)
  expect_message(rglmb(n = 5, y = y, x = x, family = gaussian(), pfamily = pf_n,
                       weights = d$w),
                 "the prior was set up", fixed = TRUE)
})
