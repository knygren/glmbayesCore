## Prior weights and an offset in non-Gaussian mixed models (rglmerb()).
## Weights are read as in glm(): binomial trials with a proportion response,
## Poisson likelihood weights, Gamma precision weights. Each test checks an
## exact invariance, so weights and offsets must reach every Block 1
## likelihood, the ICM point and the curvature behind the certificates.

glmm_quiet <- function(expr) {
  utils::capture.output(res <- suppressWarnings(suppressMessages(expr)))
  res
}

## same prior for both fits; one RE component "(Intercept)"
glmm_fit <- function(design, pf, family, simulate = FALSE, disp = NULL, n = 20L) {
  glmm_quiet(rglmerb(n = n, design = design, family = family,
                     pfamily_list = pf, dispprior_list = disp,
                     simulate = simulate, progbar = FALSE, verbose = FALSE))
}

shift_prior_mean <- function(pf, k, delta) {
  pl <- pf[[k]]$prior_list
  pf[[k]] <- dNormal(mu = as.numeric(pl$mu) + delta, Sigma = pl$Sigma,
                     dispersion = pl$dispersion)
  pf
}

test_that("binomial: trials as weights equal the Bernoulli rows (modes and rate)", {
  skip_on_cran()
  dat <- lme4::cbpp
  dat <- dat[dat$size > 0, ]
  dat$prop <- dat$incidence / dat$size
  form <- prop ~ 1 + (1 | herd)
  ## one Bernoulli row per trial
  bern <- do.call(rbind, lapply(seq_len(nrow(dat)), function(i) {
    data.frame(herd = dat$herd[i],
               prop = c(rep(1, dat$incidence[i]), rep(0, dat$size[i] - dat$incidence[i])))
  }))
  ps <- glmm_quiet(do.call(Prior_Setup_GLMM, list(form, data = dat, family = binomial(),
                                                  weights = dat$size)))
  pf <- pfamily_list(ps)
  d_w <- glmm_quiet(do.call(model_setup, list(form, data = dat, family = binomial(),
                                              weights = dat$size)))
  d_b <- glmm_quiet(model_setup(form, data = bern, family = binomial()))

  m_w <- glmm_fit(d_w, pf, binomial())
  m_b <- glmm_fit(d_b, pf, binomial())
  expect_equal(unlist(m_w$popef.mode), unlist(m_b$popef.mode), tolerance = 1e-5)
  expect_equal(unname(as.matrix(m_w$groupef.mode)), unname(as.matrix(m_b$groupef.mode)),
               tolerance = 1e-5)

  set.seed(31)
  s_w <- glmm_fit(d_w, pf, binomial(), simulate = TRUE)
  set.seed(31)
  s_b <- glmm_fit(d_b, pf, binomial(), simulate = TRUE)
  ## the certified rate comes from the curvature at the joint mode
  expect_equal(s_w$convergence_info$lambda_star, s_b$convergence_info$lambda_star,
               tolerance = 1e-5)
  expect_true(all(is.finite(unlist(s_w$popef.mean))))
})

pois_setup <- function() {
  set.seed(41)
  J <- 10L
  nj <- 6L
  g <- factor(rep(seq_len(J), each = nj))
  xg <- rep(stats::rnorm(J), each = nj)
  t_exp <- stats::runif(J * nj, 0.5, 3)
  b <- rep(stats::rnorm(J, 0, 0.4), each = nj)
  y <- stats::rpois(J * nj, t_exp * exp(0.3 + 0.5 * xg + b))
  data.frame(y = y, xg = xg, g = g, t_exp = t_exp,
             w = sample(1:3, J * nj, replace = TRUE))
}

test_that("Poisson: integer weights equal the replicated rows", {
  skip_on_cran()
  dat <- pois_setup()
  form <- y ~ xg + (1 | g)
  ps <- glmm_quiet(Prior_Setup_GLMM(form, data = dat, family = poisson()))
  pf <- pfamily_list(ps)
  d_w <- glmm_quiet(do.call(model_setup, list(form, data = dat, family = poisson(),
                                              weights = dat$w)))
  d_r <- glmm_quiet(model_setup(form, data = dat[rep(seq_len(nrow(dat)), dat$w), ],
                                family = poisson()))
  m_w <- glmm_fit(d_w, pf, poisson())
  m_r <- glmm_fit(d_r, pf, poisson())
  expect_equal(unlist(m_w$popef.mode), unlist(m_r$popef.mode), tolerance = 1e-5)
  expect_equal(unname(as.matrix(m_w$groupef.mode)), unname(as.matrix(m_r$groupef.mode)),
               tolerance = 1e-5)
})

test_that("Poisson: an offset c * x_g equals shifting that coefficient's prior mean", {
  skip_on_cran()
  dat <- pois_setup()
  form <- y ~ xg + (1 | g)
  ps <- glmm_quiet(Prior_Setup_GLMM(form, data = dat, family = poisson()))
  pf <- pfamily_list(ps)
  cc <- 0.4
  ## eta = c x_g + g0 + g1' x_g + b with g1' = g1 - c, prior mean moved by -c
  pf_o <- shift_prior_mean(pf, "(Intercept)", c(0, -cc))
  d_0 <- glmm_quiet(model_setup(form, data = dat, family = poisson()))
  d_o <- glmm_quiet(do.call(model_setup, list(form, data = dat, family = poisson(),
                                              offset = cc * dat$xg)))
  m_0 <- glmm_fit(d_0, pf, poisson())
  m_o <- glmm_fit(d_o, pf_o, poisson())
  g_0 <- unlist(m_0$popef.mode)
  g_o <- unlist(m_o$popef.mode)
  expect_equal(unname(g_o), unname(g_0 - c(0, cc)), tolerance = 1e-5)
  ## group coefficients (rows in level order) move by -c x_g
  x_g <- as.numeric(tapply(dat$xg, dat$g, `[`, 1)[levels(dat$g)])
  expect_equal(unname(as.matrix(m_o$groupef.mode))[, 1],
               unname(as.matrix(m_0$groupef.mode))[, 1] - cc * x_g, tolerance = 1e-5)
})

test_that("Gamma: precision weights w with dispersion phi equal unit weights with phi / w", {
  skip_on_cran()
  set.seed(51)
  J <- 8L
  nj <- 5L
  g <- factor(rep(seq_len(J), each = nj))
  xg <- rep(stats::rnorm(J), each = nj)
  mu <- exp(1 + 0.3 * xg + rep(stats::rnorm(J, 0, 0.3), each = nj))
  dat <- data.frame(y = stats::rgamma(J * nj, shape = 3, rate = 3 / mu), xg = xg, g = g)
  form <- y ~ xg + (1 | g)
  ps <- glmm_quiet(Prior_Setup_GLMM(form, data = dat, family = Gamma(link = "log")))
  pf <- pfamily_list(ps)
  phi <- 0.4
  d_w <- glmm_quiet(do.call(model_setup, list(form, data = dat, family = Gamma(link = "log"),
                                              weights = rep(2, nrow(dat)))))
  d_u <- glmm_quiet(model_setup(form, data = dat, family = Gamma(link = "log")))
  m_w <- glmm_fit(d_w, pf, Gamma(link = "log"), disp = phi)
  m_u <- glmm_fit(d_u, pf, Gamma(link = "log"), disp = phi / 2)
  expect_equal(unlist(m_w$popef.mode), unlist(m_u$popef.mode), tolerance = 1e-5)
})

test_that("glmmTMB references use the design's subset (glmmTMB() has no 'subset')", {
  skip_if_not_installed("glmmTMB")
  dat <- lme4::cbpp
  dat$prop <- dat$incidence / dat$size
  s <- dat$period != "1"
  d <- glmm_quiet(do.call(model_setup, list(prop ~ 1 + (1 | herd), data = dat,
                                            family = binomial(), weights = dat$size,
                                            subset = s)))
  expect_equal(length(d$y), sum(s))
  expect_equal(stats::nobs(d$glmmTMB_fit), sum(s))
  r <- glmmTMB::glmmTMB(prop ~ 1 + (1 | herd), data = dat[s, ], family = binomial(),
                        weights = size)
  expect_equal(unname(glmmTMB::fixef(d$glmmTMB_fit)$cond),
               unname(glmmTMB::fixef(r)$cond), tolerance = 1e-6)
})
