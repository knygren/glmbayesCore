## Stress the phi1d accept-reject step by loosening the envelope.
## Coarser grids should reject some proposals. Acceptance should rise as the
## grid is refined. Not run by R CMD check.
##
##   Rscript data-raw/stress_ing_phi1d_acceptance.R

pkg_root <- if (file.exists("DESCRIPTION")) "." else "C:/Rpackages/glmbayesCore"
devtools::load_all(pkg_root, quiet = TRUE)

## Build the same tangent pieces from a prescribed set of psi points.
## Tail pieces are added only when the support is unbounded.
envelope_from_points <- function(pre, psi_pts) {
  psi_pts <- sort(unique(psi_pts))
  psi_pts <- psi_pts[psi_pts >= pre$psi_lo - 1e-12 & psi_pts <= pre$psi_hi + 1e-12]
  pts <- lapply(psi_pts, pre$eval)
  pieces <- list(.ing_phi1d_left_piece(pts[[1L]], pre))
  max_loss <- 0
  if (length(pts) >= 2L) {
    for (i in seq_len(length(pts) - 1L)) {
      cl <- .ing_phi1d_cell(pts[[i]], pts[[i + 1L]], pre)
      max_loss <- max(max_loss, cl$loss)
      pieces[[length(pieces) + 1L]] <- cl$pieces
    }
  }
  pieces[[length(pieces) + 1L]] <- .ing_phi1d_right_piece(pts[[length(pts)]], pre)
  pieces <- do.call(rbind, pieces)
  colnames(pieces) <- c("lo", "hi", "beta", "rho", "alpha")
  pieces <- pieces[pieces[, "hi"] > pieces[, "lo"], , drop = FALSE]
  lm <- apply(pieces, 1, .ing_phi1d_piece_logmass)
  probe <- seq(
    if (is.finite(pre$psi_lo)) pre$psi_lo else min(psi_pts) - 8,
    if (is.finite(pre$psi_hi)) pre$psi_hi else max(psi_pts) + 8,
    length.out = 401L
  )
  env <- list(
    pieces = pieces,
    prob = exp(lm - max(lm)) / sum(exp(lm - max(lm))),
    max_loss = max_loss,
    accept_bound = exp(-max_loss)
  )
  gap <- vapply(probe, function(ps) {
    pre$eval(ps)$ell - .ing_phi1d_envelope_value(env, ps)
  }, 0)
  env$violation <- max(gap)
  env$tangencies <- length(psi_pts)
  env
}

draw_envelope <- function(pre, env, n, seed) {
  set.seed(seed)
  iters <- integer(n)
  rejected <- 0L
  for (i in seq_len(n)) {
    k <- 0L
    repeat {
      k <- k + 1L
      j <- sample.int(nrow(env$pieces), 1L, prob = env$prob)
      ps <- .ing_phi1d_piece_draw(env$pieces[j, ])
      e <- .ing_phi1d_eval(pre, ps)
      if (log(runif(1)) <= e$ell - .ing_phi1d_envelope_value(env, ps)) break
      rejected <- rejected + 1L
    }
    iters[i] <- k
  }
  list(
    acceptance = n / sum(iters),
    rejected = rejected,
    proposals = sum(iters)
  )
}

proposal_gaps <- function(pre, env, n = 4000L, seed = 361L) {
  set.seed(seed)
  gap <- numeric(n)
  for (i in seq_len(n)) {
    j <- sample.int(nrow(env$pieces), 1L, prob = env$prob)
    ps <- .ing_phi1d_piece_draw(env$pieces[j, ])
    gap[i] <- .ing_phi1d_envelope_value(env, ps) - pre$eval(ps)$ell
  }
  c(
    median_gap = median(gap),
    max_gap = max(gap),
    share_below_99 = mean(exp(-gap) < 0.99)
  )
}

report_case <- function(label, y, x, prior_list, disp_lower, disp_upper, n = 4000L) {
  cat(sprintf("\n================ %s ================\n", label))
  cat(sprintf("dispersion window [%g, %g]\n",
              if (is.null(disp_lower)) 0 else disp_lower,
              if (is.null(disp_upper)) Inf else disp_upper))
  pre <- .ing_phi1d_prepare(
    y, x, prior_list$mu, prior_list$Sigma, prior_list$shape, prior_list$rate,
    offset = NULL, weights = 1,
    disp_lower = disp_lower, disp_upper = disp_upper
  )
  default_env <- .ing_phi1d_envelope(pre, eps = 0.05)
  mode <- default_env$psihat
  lo <- if (is.finite(pre$psi_lo)) pre$psi_lo else mode - 6
  hi <- if (is.finite(pre$psi_hi)) pre$psi_hi else mode + 6
  grids <- list(
    "3 points" = c(lo, mode, hi),
    "5 points" = seq(lo, hi, length.out = 5L),
    "7 points" = seq(lo, hi, length.out = 7L),
    "11 points" = seq(lo, hi, length.out = 11L),
    "default grid" = default_env$pieces[, "lo"]
  )
  grids[["default grid"]] <- sort(unique(c(
    default_env$pieces[, "lo"], default_env$pieces[, "hi"]
  )))
  grids[["default grid"]] <- grids[["default grid"]][
    is.finite(grids[["default grid"]])
  ]

  cat(sprintf("%-14s %11s %10s %10s %10s %9s %10s %10s %10s\n",
              "grid", "tangencies", "max_loss", "bound", "accept",
              "rejected", "envelope", "med_gap", "p_acc<.99"))
  for (nm in names(grids)) {
    env <- envelope_from_points(pre, grids[[nm]])
    draw <- draw_envelope(pre, env, n, seed = 360L)
    gaps <- proposal_gaps(pre, env)
    cat(sprintf("%-14s %11d %10.4f %10.4f %10.4f %9d %10.2e %10.4f %10.3f\n",
                nm, env$tangencies, env$max_loss, env$accept_bound,
                draw$acceptance, draw$rejected, env$violation,
                gaps[["median_gap"]], gaps[["share_below_99"]]))
  }
  cat("envelope is the largest target-minus-envelope gap on a probe grid; positive means the envelope is not an upper bound.\n")
}

ctl <- c(4.17, 5.58, 5.18, 6.11, 4.50, 4.61, 5.17, 4.53, 5.33, 5.14)
trt <- c(4.81, 4.17, 4.41, 3.59, 5.87, 3.83, 6.03, 4.89, 4.32, 4.69)
group <- gl(2, 10, 20, labels = c("Ctl", "Trt"))
weight <- c(ctl, trt)
ps <- Prior_Setup(weight ~ group)
prior_list <- list(mu = ps$mu, Sigma = ps$Sigma, shape = ps$shape_ING, rate = ps$rate)

options(glmbayesCore.ing_sampler = "envelope", glmbayesCore.ing_truncate = "package")
env_fit <- rindepNormalGamma_reg(
  20L, ps$y, ps$x, c(prior_list, list(max_disp_perc = 0.99)),
  progbar = FALSE, verbose = FALSE, use_parallel = FALSE
)

report_case(
  "Dobson, package truncation",
  ps$y, ps$x, prior_list,
  env_fit$sim_bounds$low, env_fit$sim_bounds$upp
)
report_case(
  "Dobson, no truncation",
  ps$y, ps$x, prior_list,
  NULL, NULL
)

data("mtcars", package = "datasets")
mt <- mtcars
mt$c_wt <- as.numeric(scale(mtcars$wt, center = TRUE, scale = FALSE))
mt$c_cyl <- as.numeric(scale(mtcars$cyl, center = TRUE, scale = FALSE))
ps_mt <- Prior_Setup(
  mpg ~ c_wt + c_cyl, gaussian(), data = mt,
  intercept_source = "full_model", effects_source = "full_model"
)
prior_mt <- list(
  mu = ps_mt$mu, Sigma = ps_mt$Sigma, shape = ps_mt$shape_ING, rate = ps_mt$rate
)
env_mt <- rindepNormalGamma_reg(
  20L, ps_mt$y, ps_mt$x, c(prior_mt, list(max_disp_perc = 0.99)),
  progbar = FALSE, verbose = FALSE, use_parallel = FALSE
)
report_case(
  "mtcars, package truncation",
  ps_mt$y, ps_mt$x, prior_mt,
  env_mt$sim_bounds$low, env_mt$sim_bounds$upp
)
report_case(
  "mtcars, no truncation",
  ps_mt$y, ps_mt$x, prior_mt,
  NULL, NULL
)
