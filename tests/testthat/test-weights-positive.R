## Prior weights must be finite and strictly positive; observations to leave
## out are dropped with 'subset' (DESIGN_weights_conventions.md, 11.2).

test_that("zero, negative and non-finite weights stop at every entry point", {
  d <- datasets::cars
  w0 <- rep(1, nrow(d)); w0[3] <- 0
  wn <- rep(1, nrow(d)); wn[3] <- -1
  wi <- rep(1, nrow(d)); wi[3] <- Inf
  for (w in list(w0, wn, wi)) {
    expect_error(suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(),
                                              data = d, weights = w)),
                 "finite and positive")
  }
  ps <- suppressMessages(Prior_Setup(dist ~ speed, family = gaussian(), data = d))
  pf <- dNormal(mu = ps$mu, Sigma = ps$Sigma, dispersion = ps$dispersion)
  expect_error(rglmb(n = 5, y = ps$y, x = as.matrix(ps$x), family = gaussian(),
                     pfamily = pf, weights = w0), "use 'subset'")
  expect_error(rlmb(n = 5, y = ps$y, x = as.matrix(ps$x), pfamily = pf,
                    weights = w0), "finite and positive")

  dm <- lme4::sleepstudy
  wm <- rep(1, nrow(dm)); wm[5] <- 0
  form <- Reaction ~ Days + (Days || Subject)
  expect_error(suppressMessages(do.call(model_setup, list(form, data = dm, weights = wm))),
               "finite and positive")
  expect_error(suppressMessages(do.call(Prior_Setup_GLMM, list(form, data = dm, weights = wm))),
               "finite and positive")
})

test_that("positive weights and subset still work", {
  dm <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  d1 <- suppressMessages(do.call(model_setup,
                                 list(form, data = dm, weights = rep(2, nrow(dm)))))
  expect_equal(unique(as.numeric(d1$weights)), 2)
  d2 <- suppressMessages(model_setup(form, data = dm, subset = Days > 0))
  expect_equal(length(d2$y), sum(dm$Days > 0))
})
