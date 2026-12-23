## Proposition F.3(a) offset in .rGLMM_icm_offsets(): for a scalar group
## effect (q = 1) the bound on ||delta||_{K_lo} is the scalar form
## (k_hi - k_lo) / (k_hi + k_lo) of Core 29-S02, Proposition F.3(a).

test_that("icm offsets: ratio bound equals the scalar form when q = 1", {
  J      <- 6L
  n_j    <- c(2L, 5L, 10L, 20L, 50L, 200L)
  rwt    <- 0.01
  Psi    <- 0.5
  H      <- seq(-1, 1, length.out = J)
  lev    <- paste0("g", seq_len(J))
  ## binary rows, one random intercept per group
  group  <- factor(rep(lev, n_j), levels = lev)
  D      <- matrix(1, length(group), 1L, dimnames = list(NULL, "(Intercept)"))
  ## curvature at the mode: n_j p (1 - p) at a few success rates
  p_hat  <- c(0.5, 0.3, 0.1, 0.5, 0.05, 0.4)
  C_Q    <- n_j * p_hat * (1 - p_hat)
  K_lo   <- rwt * C_Q + 1 / Psi
  P0     <- 0.01 + sum(H^2) / Psi
  rate <- list(
    dims        = list(p_re = 1L),
    lambda_star = sum(H^2 / (Psi * K_lo * Psi)) / P0,
    P11         = matrix(P0),
    P22         = diag(K_lo, J),
    P12         = matrix(-H / Psi, nrow = 1L)
  )
  mode_w <- list(B_lik = stats::setNames(lapply(C_Q, matrix), lev))
  design <- list(D = D, group = group)

  off <- glmbayesCore:::.rGLMM_icm_offsets(
    rate, mode_w, design, binomial(), rwt, lev
  )
  K_hi   <- (1 - rwt) * 0.25 * n_j + rwt * C_Q + 1 / Psi
  scalar <- (K_hi - K_lo) / (K_hi + K_lo)
  expect_equal(off$b_a, scalar, tolerance = 1e-10)
  ## the bound used for each group is the smallest available one
  expect_equal(off$b, pmin(off$b_sqrt, off$b_a, off$b_b, na.rm = TRUE))
})
