## residuals() for rglmb / rlmb / summary.rglmb objects: types as in
## residuals.glm(), and the offset included when the fitted values are
## rebuilt from the draws (plain rglmb objects store none).

test_that("residuals.rglmb(): offset included; deviance / pearson / response types", {
  counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
  dA <- data.frame(counts, outcome = gl(3, 1, 9), treatment = gl(3, 3))
  ps <- suppressMessages(Prior_Setup(counts ~ outcome + treatment,
                                     family = poisson(), data = dA))
  o <- log(seq(1, 2, length.out = 9))
  set.seed(21)
  r <- rglmb(n = 50, y = ps$y, x = as.matrix(ps$x), family = poisson(),
             pfamily = dNormal(mu = ps$mu, Sigma = ps$Sigma),
             offset = o, weights = rep(1, 9))
  ## Reference: the same draws, fitted values built by hand with the offset.
  mu <- exp(t(o + as.matrix(ps$x) %*% t(r$coefficients)))
  y_mat <- matrix(ps$y, nrow(mu), 9, byrow = TRUE)
  expect_equal(unname(residuals(r, type = "response")), unname(y_mat - mu))
  expect_equal(unname(residuals(r, type = "pearson")), unname((y_mat - mu) / sqrt(mu)))
  dev_ref <- t(vapply(seq_len(nrow(mu)), function(i) {
    sign(ps$y - mu[i, ]) * sqrt(poisson()$dev.resids(ps$y, mu[i, ], 1))
  }, numeric(9)))
  expect_equal(unname(residuals(r)), unname(dev_ref))  # default: deviance
  ## summary() stores fitted values (with the offset); both routes agree.
  expect_equal(unname(residuals(summary(r))), unname(residuals(r)))
  expect_error(residuals(r, type = "working"), "should be one of")
})
