## The mixed-model samplers do not use prior weights or an offset yet.
## rlmerb()/rglmerb() (and their simulate = FALSE paths) must stop on
## non-default values instead of silently ignoring them, whether the values
## come from the design or from explicit arguments.

gate_design <- function(weights = NULL, offset = NULL) {
  dat  <- lme4::sleepstudy
  args <- list(Reaction ~ Days + (Days || Subject), data = dat)
  if (!is.null(weights)) args$weights <- weights
  if (!is.null(offset))  args$offset  <- offset
  suppressMessages(do.call(glmbayesCore::model_setup, args))
}

test_that("default weights and offset pass the gate", {
  d <- gate_design()
  expect_silent(.lmebayes_gate_weights_offset(
    d, offset = NULL, weights = 1,
    offset_missing = TRUE, weights_missing = TRUE, where = "test"
  ))
})

test_that("design weights or offset stop rlmerb() and rglmerb()", {
  n  <- nrow(lme4::sleepstudy)
  dw <- gate_design(weights = rep(2, n))
  do <- gate_design(offset = rep(1, n))

  expect_error(rlmerb(n = 10, design = dw), "non-unit 'weights'")
  expect_error(rlmerb(n = 10, design = do), "non-zero 'offset'")
  expect_error(rlmerb(n = 10, design = dw, simulate = FALSE),
               "non-unit 'weights'")
  expect_error(rglmerb(n = 10, design = dw), "non-unit 'weights'")
  expect_error(rglmerb(n = 10, design = do, simulate = FALSE),
               "non-zero 'offset'")
})

test_that("explicit weights or offset arguments stop rlmerb() and rglmerb()", {
  d <- gate_design()
  expect_error(rlmerb(n = 10, design = d, weights = 2), "non-unit 'weights'")
  expect_error(rglmerb(n = 10, design = d, offset = 0.5), "non-zero 'offset'")
  ## An explicit default clears a design value, as the resolver documents.
  dw <- gate_design(weights = rep(2, nrow(lme4::sleepstudy)))
  expect_silent(.lmebayes_gate_weights_offset(
    dw, offset = NULL, weights = 1,
    offset_missing = TRUE, weights_missing = FALSE, where = "test"
  ))
})
