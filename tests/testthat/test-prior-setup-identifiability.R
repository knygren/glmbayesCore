## Prior_Setup_GLMM() stops when the population (level-2) design restricted to
## the estimable groups is rank-deficient (design$popef.rank_ok is FALSE).

test_that("Prior_Setup_GLMM stops when only non-estimable groups identify a population effect", {
  set.seed(42)
  ## Groups 1-6: mixed outcomes (estimable), group-level covariate z = 0.
  ## Groups 7-8: every outcome 1 (separation; not estimable), z = 1.
  ## So z varies only across the non-estimable groups: the full design is
  ## full rank, but restricted to the estimable groups the z column is
  ## constant and the level-2 design is rank-deficient.
  g <- factor(rep(sprintf("g%d", 1:8), each = 20))
  z <- as.integer(g %in% c("g7", "g8"))
  y <- ifelse(z == 1L, 1L, stats::rbinom(length(g), 1, 0.4))
  dat <- data.frame(y = y, z = z, g = g)
  form <- y ~ z + (1 | g)

  design <- suppressWarnings(suppressMessages(
    model_setup(form, data = dat, family = binomial())
  ))
  expect_false(design$popef.rank_ok)

  expect_error(
    suppressWarnings(suppressMessages(
      Prior_Setup_GLMM(form, data = dat, family = binomial(), pop.pwt = 0.01)
    )),
    "full column rank when restricted to the estimable groups"
  )
})

test_that("Prior_Setup_GLMM runs when the estimable groups identify the population effects", {
  set.seed(42)
  g <- factor(rep(sprintf("g%d", 1:8), each = 20))
  z <- as.integer(g %in% c("g1", "g2", "g7", "g8"))
  ## Real between-group variation, so the reference fit is not singular.
  u <- stats::rnorm(nlevels(g), 0, 0.8)[as.integer(g)]
  y <- stats::rbinom(length(g), 1, stats::plogis(-0.3 + 0.5 * z + u))
  dat <- data.frame(y = y, z = z, g = g)
  form <- y ~ z + (1 | g)

  design <- suppressWarnings(suppressMessages(
    model_setup(form, data = dat, family = binomial())
  ))
  expect_true(design$popef.rank_ok)
  expect_no_error(
    suppressWarnings(suppressMessages(
      Prior_Setup_GLMM(form, data = dat, family = binomial(), pop.pwt = 0.01)
    ))
  )
})
