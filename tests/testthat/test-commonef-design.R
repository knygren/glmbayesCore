## Common effects (fixed effects without a matching random effect, one
## coefficient shared by every group), round 1: design extraction,
## identifiability, and the prior from Prior_Setup_GLMM()
## (PLAN_likelihood_fixed_effects_gaussian.md); the samplers are tested in
## test-commonef-samplers.R. Example: Days in
## Reaction ~ Days + (1 | Subject) on lme4::sleepstudy.

ce_form <- Reaction ~ Days + (1 | Subject)

test_that("model_setup(): within-group covariates without a random slope become common effects", {
  d <- suppressMessages(model_setup(ce_form, data = lme4::sleepstudy))
  expect_identical(d$commonef.names, "Days")
  expect_equal(dim(d$X_common), c(180L, 1L))
  expect_equal(unname(d$X_common[, "Days"]), lme4::sleepstudy$Days)
  expect_identical(colnames(d$W[["(Intercept)"]]), "(Intercept)")
  expect_identical(colnames(d$D), "(Intercept)")
  expect_true(d$commonef.rank_ok)
  expect_true(d$commonef.x_rank_ok)
  expect_equal(unname(d$commonef.col_groups), 18L)
  expect_output(print(d), "Common Effects", fixed = TRUE)

  ## models without them are unchanged
  d0 <- suppressMessages(model_setup(Reaction ~ Days + (Days || Subject),
                                     data = lme4::sleepstudy))
  expect_identical(d0$commonef.names, character(0))
  expect_equal(ncol(d0$X_common), 0L)
  expect_true(d0$commonef.rank_ok)
})

test_that("identifiability: a common effect absorbed by the group effects is reported", {
  dat <- lme4::sleepstudy
  set.seed(1)
  ## x = Days + a group constant: with a random slope on Days, x carries no
  ## information beyond the group effects
  dat$x <- dat$Days + rep(stats::rnorm(18), each = 10)
  form <- Reaction ~ Days + x + (1 + Days || Subject)
  d <- suppressMessages(model_setup(form, data = dat))
  expect_identical(d$commonef.names, "x")
  expect_true(d$commonef.x_rank_ok)
  expect_false(d$commonef.rank_ok)
  expect_equal(unname(d$commonef.col_groups), 0L)
  expect_length(d$commonef.absorbing_groups, 18L)
  expect_error(suppressMessages(Prior_Setup_GLMM(form, data = dat)),
               "do not vary within any group", fixed = TRUE)

  ## two common effects collinear after removing the group effects
  dat$x3 <- 2 * dat$Days + rep(stats::rnorm(18), each = 10)
  d3 <- suppressMessages(model_setup(Reaction ~ Days + x3 + (1 | Subject), data = dat))
  expect_false(d3$commonef.rank_ok)
  expect_true(all(c("Days", "x3") %in% rownames(d3$commonef.null_dirs)))

  ## identified when the covariate varies within only some groups
  dat$z <- rep(stats::rnorm(18), each = 10)
  dat$z[1:20] <- dat$z[1:20] + stats::rnorm(20)
  dz <- suppressMessages(model_setup(Reaction ~ z + (1 | Subject), data = dat))
  expect_true(dz$commonef.rank_ok)
  expect_equal(unname(dz$commonef.col_groups), 2L)
})

test_that("common effects stop for non-Gaussian families", {
  dat <- lme4::sleepstudy
  dat$y <- stats::rpois(nrow(dat), 3)
  expect_error(suppressMessages(model_setup(y ~ Days + (1 | Subject), data = dat,
                                            family = poisson())),
               "family = gaussian() only", fixed = TRUE)
})

test_that("Prior_Setup_GLMM(): common-effects prior from the reference fit", {
  dat <- lme4::sleepstudy
  ps <- suppressMessages(Prior_Setup_GLMM(ce_form, data = dat))
  ref <- lme4::lmer(ce_form, data = dat, REML = TRUE)
  v_days <- as.matrix(stats::vcov(ref))["Days", "Days"]
  expect_equal(unname(ps$commonef.prior_list$mu), 0)          # null_effects default
  expect_equal(unname(ps$commonef.pwt), 0.01)
  expect_equal(unname(as.matrix(ps$commonef.prior_list$Sigma)[1, 1]),
               v_days * (1 - 0.01) / 0.01, tolerance = 1e-6)
  pf <- pfamily_list(ps)
  expect_true(".commonef" %in% names(pf))
  expect_s3_class(pf[[".commonef"]], "pfamily")
  expect_output(print(ps), "Common effects", fixed = TRUE)

  ## full_model: centered at the reference estimate
  ps_f <- suppressMessages(Prior_Setup_GLMM(ce_form, data = dat,
                                            pop.effects_source = "full_model"))
  expect_equal(unname(ps_f$commonef.prior_list$mu), unname(lme4::fixef(ref)["Days"]),
               tolerance = 1e-6)
  ## nprior override: pwt = nprior / (nprior + n)
  ps_n <- suppressMessages(Prior_Setup_GLMM(ce_form, data = dat, commonef.nprior = 20))
  expect_equal(unname(ps_n$commonef.pwt), 20 / (20 + 180))
  expect_error(suppressMessages(Prior_Setup_GLMM(ce_form, data = dat,
                                                 commonef.pwt = 0.1, commonef.nprior = 5)),
               "at most one", fixed = TRUE)

  ## the pooled sigma^2 calibration uses the residuals after Days: close to
  ## lmer's residual variance with Days, far from the one without it
  s2_with <- stats::sigma(ref)^2
  s2_without <- stats::sigma(lme4::lmer(Reaction ~ 1 + (1 | Subject), data = dat))^2
  r <- as.numeric(ps$group.dispersion) / s2_with
  expect_gt(r, 0.8)
  expect_lt(r, 1.25)
  expect_lt(as.numeric(ps$group.dispersion), 0.8 * s2_without)

  ## models without common effects: nothing added
  ps0 <- suppressMessages(Prior_Setup_GLMM(Reaction ~ Days + (Days || Subject), data = dat))
  expect_null(ps0$commonef.prior_list)
  expect_false(".commonef" %in% names(pfamily_list(ps0)))
  expect_error(suppressMessages(Prior_Setup_GLMM(Reaction ~ Days + (Days || Subject),
                                                 data = dat, commonef.pwt = 0.1)),
               "no common effects", fixed = TRUE)
})

test_that("no random intercept: the fixed intercept is a common effect", {
  dat <- lme4::sleepstudy
  f <- Reaction ~ Days + (0 + Days | Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  expect_identical(d$commonef.names, "(Intercept)")
  expect_identical(d$groupef.names, "Days")
  expect_identical(colnames(d$D), "Days")
  expect_identical(colnames(d$W[["Days"]]), "(Intercept)")   # mean slope
  expect_true(d$commonef.rank_ok)
  expect_match(deparse(lmerb_default_vcov_formula(f, data = dat)), "(0 + Days || Subject)",
               fixed = TRUE)

  ps <- suppressMessages(Prior_Setup_GLMM(f, data = dat))
  ref <- lme4::lmer(f, data = dat, REML = TRUE)
  ## null model y ~ 1: the mean of y
  expect_equal(unname(ps$commonef.prior_list$mu), mean(dat$Reaction))
  expect_equal(unname(as.matrix(ps$commonef.prior_list$Sigma)[1, 1]),
               as.matrix(stats::vcov(ref))["(Intercept)", "(Intercept)"] * 99,
               tolerance = 1e-6)
  ps_f <- suppressMessages(Prior_Setup_GLMM(f, data = dat, pop.intercept_source = "full_model"))
  expect_equal(unname(ps_f$commonef.prior_list$mu), unname(lme4::fixef(ref)["(Intercept)"]),
               tolerance = 1e-6)
  ## sigma^2 calibrated with the intercept held at its reference value
  r <- as.numeric(ps$group.dispersion) / stats::sigma(ref)^2
  expect_gt(r, 0.8)
  expect_lt(r, 1.25)

  ## weights and an offset: weighted mean of y - offset
  set.seed(3)
  dat$w <- sample(1:3, nrow(dat), replace = TRUE)
  dat$o <- 2 * dat$Days
  ps_w <- suppressMessages(Prior_Setup_GLMM(Reaction ~ Days + offset(o) + (0 + Days | Subject),
                                            data = dat, weights = w))
  expect_equal(unname(ps_w$commonef.prior_list$mu),
               stats::weighted.mean(dat$Reaction - dat$o, dat$w))

  ## rlmerb() uses it (round 2)
  pt <- rlmerb(design = d, pfamily_list = pfamily_list(ps),
               dispprior_list = list(dispersion = ps$group.dispersion),
               simulate = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_identical(names(pt$commonef.mode), "(Intercept)")
})

test_that("no random intercept: intercept, a level-1 covariate and a group-level term together", {
  dat <- lme4::sleepstudy
  set.seed(4)
  dat$x <- stats::rnorm(nrow(dat))                                  # varies within groups
  dat$a <- as.numeric(dat$Subject)[match(dat$Subject, dat$Subject)] # group-level
  dat$a <- (dat$a - mean(dat$a)) / 10
  f <- Reaction ~ Days + x + a + (0 + Days | Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  expect_identical(d$commonef.names, c("(Intercept)", "x", "a"))
  expect_true(d$commonef.rank_ok)

  ps <- suppressMessages(Prior_Setup_GLMM(f, data = dat))
  ref <- lme4::lmer(f, data = dat, REML = TRUE)
  nms <- c("(Intercept)", "x", "a")
  ## intercept from y ~ 1, the other two at 0 (null_effects)
  expect_equal(unname(ps$commonef.prior_list$mu), c(mean(dat$Reaction), 0, 0))
  ## Sigma is the full reference vcov block (with its covariances), scaled
  expect_equal(unname(as.matrix(ps$commonef.prior_list$Sigma)),
               unname(as.matrix(stats::vcov(ref))[nms, nms]) * 99, tolerance = 1e-6)
  ## full_model for both
  ps_f <- suppressMessages(Prior_Setup_GLMM(f, data = dat, pop.intercept_source = "full_model",
                                            pop.effects_source = "full_model"))
  expect_equal(unname(ps_f$commonef.prior_list$mu), unname(lme4::fixef(ref)[nms]),
               tolerance = 1e-6)
  ## intercept from the null model, slopes from the reference fit
  ps_m <- suppressMessages(Prior_Setup_GLMM(f, data = dat, pop.effects_source = "full_model"))
  expect_equal(unname(ps_m$commonef.prior_list$mu),
               c(mean(dat$Reaction), unname(lme4::fixef(ref)[c("x", "a")])), tolerance = 1e-6)

  ## with a random intercept, the group-level term stays in W and the
  ## intercept is not a common effect
  d1 <- suppressMessages(model_setup(Reaction ~ Days + x + a + (1 | Subject), data = dat))
  expect_identical(d1$commonef.names, c("Days", "x"))
  expect_identical(colnames(d1$W[["(Intercept)"]]), c("(Intercept)", "a"))
})

test_that("common effects stop for non-Gaussian families in the samplers", {
  dat <- lme4::sleepstudy
  d <- suppressMessages(model_setup(ce_form, data = dat))
  ps <- suppressMessages(Prior_Setup_GLMM(ce_form, data = dat))
  ## model_setup() already refuses them for other families; the samplers'
  ## own check covers a design passed with another family
  expect_error(
    .rlmerb_prepare_prior(design = d, pfamily_list = pfamily_list(ps),
                          dispprior_list = list(dispersion = ps$group.dispersion),
                          family = stats::poisson(), fn_name = "rglmerb"),
    "Gaussian models only", fixed = TRUE
  )
  ## rlmerb() runs
  set.seed(3)
  fit <- rlmerb(n = 5, design = d, pfamily_list = pfamily_list(ps),
                dispprior_list = list(dispersion = ps$group.dispersion),
                progbar = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_equal(dim(fit$commonef), c(5L, 1L))
})
