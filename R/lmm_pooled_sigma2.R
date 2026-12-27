## Pooled residual-dispersion marginal for the Gaussian mixed model.
##
## When every population component is dNormal(), Psi is known and the
## coefficient prior is Gaussian. Conditionally on the pooled residual
## variance sigma^2 the data are multivariate normal, so the dGamma()
## posterior of sigma^2 is one-dimensional. The evaluator below gets
## log p(y | sigma^2) from the existing Gaussian posterior system rather
## than from an n-by-n covariance. The sampler draws sigma^2 on (0, Inf)
## by accept-reject and does not use the mixed-model truncation window.

.lmm_pooled_logdet <- function(A) {
  A <- as.matrix(A)
  if (nrow(A) != ncol(A)) {
    stop("log-determinant requires a square matrix.", call. = FALSE)
  }
  if (nrow(A) > 1L) {
    A <- 0.5 * (A + t(A))
  }
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  if (any(!is.finite(ev)) || any(ev <= 0)) {
    return(-Inf)
  }
  sum(log(ev))
}

.lmm_pooled_quad <- function(x, P) {
  x <- as.numeric(x)
  as.numeric(crossprod(x, P %*% x))
}

#' Prior weights and offset of a design as full-length vectors (unit weights
#' and a zero offset when absent).  As in lmer(), observation i has variance
#' sigma^2 / w_i and the offset is subtracted from the response;
#' zero-weight observations carry no information.
#' @noRd
.lmm_pooled_weights_offset <- function(design) {
  n <- length(design$y)
  w <- if (is.null(design$weights)) rep(1, n) else
    rep_len(as.numeric(design$weights), n)
  o <- if (is.null(design$offset)) rep(0, n) else
    rep_len(as.numeric(design$offset), n)
  list(w = w, o = o)
}

#' Unnormalized pieces of the pooled sigma^2 marginal
#'
#' @return List with \code{log_lik} = log p(y | sigma^2) and the Gaussian
#'   system used for that evaluation.
#' @noRd
.lmm_pooled_sigma2_log_lik <- function(pre, sigma2) {
  sigma2 <- as.numeric(sigma2)[1L]
  if (!is.finite(sigma2) || sigma2 <= 0) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }

  mpl <- pre$mpl
  mpl$group.dispersion <- sigma2
  system <- tryCatch(
    .lmerb_posterior_normal_system(pre$design, mpl),
    error = function(e) NULL
  )
  if (is.null(system)) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }

  M <- 0.5 * (system$M + t(system$M))
  gamma_full <- tryCatch(
    as.vector(solve(M, system$v)),
    error = function(e) NULL
  )
  if (is.null(gamma_full) || any(!is.finite(gamma_full))) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }

  re_names <- pre$re_names
  fixef <- stats::setNames(
    lapply(re_names, function(k) {
      g <- gamma_full[system$idx[[k]]]
      names(g) <- colnames(pre$design$W[[k]])
      g
    }),
    re_names
  )
  binfo <- tryCatch(
    .lmerb_posterior_b_given_gamma(system, pre$design, fixef),
    error = function(e) NULL
  )
  if (is.null(binfo) || any(!is.finite(binfo$b))) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }

  wo <- .lmm_pooled_weights_offset(pre$design)
  y <- pre$design$y - wo$o
  D <- pre$design$D
  g_chr <- as.character(pre$design$group)
  rss <- 0
  log_prior_b <- 0
  logdet_psi <- .lmm_pooled_logdet(pre$Psi)
  if (!is.finite(logdet_psi)) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }
  p_re <- pre$p_re
  for (jj in seq_len(pre$J)) {
    lev <- pre$group_levels[jj]
    rows <- which(g_chr == lev)
    fitted <- as.vector(D[rows, , drop = FALSE] %*% binfo$b[jj, ])
    rss <- rss + sum(wo$w[rows] * (y[rows] - fitted)^2)
    dev <- binfo$b[jj, ] - binfo$mu_all[, jj]
    log_prior_b <- log_prior_b -
      0.5 * p_re * log(2 * pi) -
      0.5 * logdet_psi -
      0.5 * .lmm_pooled_quad(dev, system$P_b)
  }

  log_prior_g <- 0
  for (k in re_names) {
    pl <- pre$mpl$pop.prior_list[[k]]
    Sigma_k <- as.matrix(pl$Sigma)
    P_k <- solve(Sigma_k)
    logdet_k <- .lmm_pooled_logdet(Sigma_k)
    pk <- length(fixef[[k]])
    dev <- fixef[[k]] - as.numeric(pl$mu)
    log_prior_g <- log_prior_g -
      0.5 * pk * log(2 * pi) -
      0.5 * logdet_k -
      0.5 * .lmm_pooled_quad(dev, P_k)
  }

  ## n counts positive-weight observations; the constant 0.5 * sum(log(w))
  ## from the weighted Gaussian density does not depend on sigma^2 and is
  ## left out here and in the upper bound .lmm_pooled_sigma2_upper().
  n <- pre$n_obs
  log_lik_y <- -0.5 * n * log(2 * pi) - 0.5 * n * log(sigma2) - 0.5 * rss / sigma2

  logdet_post <- .lmm_pooled_logdet(M)
  for (lev in pre$group_levels) {
    logdet_post <- logdet_post + .lmm_pooled_logdet(system$post_P_j_list[[lev]])
  }
  dim_theta <- system$P_total + pre$J * p_re
  log_post <- -0.5 * dim_theta * log(2 * pi) + 0.5 * logdet_post

  log_lik <- log_lik_y + log_prior_b + log_prior_g - log_post
  if (!is.finite(log_lik)) log_lik <- -Inf

  list(
    log_lik = log_lik,
    system = system,
    fixef = fixef,
    b = binfo$b,
    gamma_full = gamma_full
  )
}

#' Log prior density of sigma^2 induced by a dGamma() prior on 1/sigma^2.
#' @noRd
.lmm_pooled_sigma2_log_prior <- function(pre, sigma2) {
  sigma2 <- as.numeric(sigma2)[1L]
  if (!is.finite(sigma2) || sigma2 <= 0) return(-Inf)
  pre$shape * log(pre$rate) - lgamma(pre$shape) -
    (pre$shape + 1) * log(sigma2) - pre$rate / sigma2
}

#' Log posterior density of psi = log(sigma^2), including the Jacobian.
#' @noRd
.lmm_pooled_sigma2_ell <- function(pre, psi) {
  psi <- as.numeric(psi)[1L]
  if (!is.finite(psi)) return(-Inf)
  sigma2 <- exp(psi)
  if (!is.finite(sigma2) || sigma2 <= 0) return(-Inf)
  ll <- .lmm_pooled_sigma2_log_lik(pre, sigma2)$log_lik
  lp <- .lmm_pooled_sigma2_log_prior(pre, sigma2)
  ell <- ll + lp + psi
  if (!is.finite(ell)) -Inf else ell
}

#' Global upper bound on the log posterior density of psi = log(sigma^2).
#'
#' Uses p(y | sigma^2) <= (2 pi sigma^2)^(-n/2) exp(-RSS_min / (2 sigma^2)),
#' which holds because the marginal likelihood cannot exceed the maximised
#' Gaussian likelihood. RSS_min is the residual sum of squares from the
#' unconstrained within-group (weighted) least-squares fit of y - offset.
#' @noRd
.lmm_pooled_sigma2_upper <- function(pre, psi) {
  psi <- as.numeric(psi)
  c0 <- pre$shape * log(pre$rate) - lgamma(pre$shape) -
    0.5 * pre$n_obs * log(2 * pi)
  c0 - (pre$shape + pre$n_obs / 2) * psi -
    (pre$rate + pre$rss_min / 2) * exp(-psi)
}

.lmm_pooled_sigma2_rss_min <- function(design) {
  wo <- .lmm_pooled_weights_offset(design)
  g_chr <- as.character(design$group)
  rss <- 0
  for (lev in levels(design$group)) {
    rows <- which(g_chr == lev & wo$w > 0)
    if (!length(rows)) next
    Z <- design$D[rows, , drop = FALSE]
    yy <- design$y[rows] - wo$o[rows]
    fit <- stats::lm.wfit(Z, yy, w = wo$w[rows])
    rss <- rss + sum(wo$w[rows] * fit$residuals^2)
  }
  rss
}

.lmm_pooled_sigma2_prepare <- function(design, pfamily_list, shape, rate) {
  re_names <- design$groupef.names
  group_levels <- levels(design$group)
  P <- .rLMM_P_from_pfamily_list(pfamily_list, re_names)
  prior_list_block1 <- list(
    dispersion = 1,
    P = P,
    ddef = FALSE
  )
  mpl <- .two_block_measurement_prior_list(
    prior_list_block1 = prior_list_block1,
    pfamily_list = pfamily_list,
    re_names = re_names,
    x_hyper = design$W,
    family = gaussian()
  )
  pre <- list(
    design = design,
    mpl = mpl,
    Psi = as.matrix(mpl$group.Sigma),
    re_names = re_names,
    group_levels = group_levels,
    J = length(group_levels),
    p_re = length(re_names),
    n_obs = sum(.lmm_pooled_weights_offset(design)$w > 0),
    shape = as.numeric(shape)[1L],
    rate = as.numeric(rate)[1L]
  )
  pre$rss_min <- .lmm_pooled_sigma2_rss_min(design)
  if (!is.finite(pre$rss_min) || pre$rss_min < 0) pre$rss_min <- 0
  pre
}

.lmm_pooled_sigma2_mode <- function(pre) {
  obj <- function(psi) {
    ell <- .lmm_pooled_sigma2_ell(pre, psi)
    if (!is.finite(ell)) 1e300 else -ell
  }
  grid <- seq(-25, 25, length.out = 81L)
  vals <- vapply(grid, function(psi) .lmm_pooled_sigma2_ell(pre, psi), numeric(1L))
  if (!any(is.finite(vals))) {
    stop("pooled sigma^2 marginal is not finite on the search grid.", call. = FALSE)
  }
  i <- which.max(vals)
  lo <- grid[max(1L, i - 1L)]
  hi <- grid[min(length(grid), i + 1L)]
  if (i == 1L) lo <- grid[1L] - 10
  if (i == length(grid)) hi <- grid[length(grid)] + 10
  opt <- stats::optimize(obj, interval = c(lo, hi), tol = 1e-8)
  opt$minimum
}

## Piece layouts, all on psi = log(sigma^2):
## linear: columns lo, hi, alpha, beta; value alpha + beta * psi
## left tail uses the global bound const - c psi - rho exp(-psi) on (-Inf, lo]
## right tail uses the same global bound on [hi, Inf)

.lmm_pooled_linear_logmass <- function(lo, hi, alpha, beta) {
  if (!(hi > lo)) return(-Inf)
  z <- beta * (hi - lo)
  lw <- if (abs(z) < 1e-12) {
    log(hi - lo)
  } else if (z > 0) {
    z + log(-expm1(-z)) - log(beta)
  } else {
    log(-expm1(z)) - log(-beta)
  }
  alpha + beta * lo + lw
}

.lmm_pooled_linear_draw <- function(lo, hi, alpha, beta) {
  z <- beta * (hi - lo)
  lu <- log(stats::runif(1))
  if (abs(z) < 1e-12) return(lo + exp(lu) * (hi - lo))
  lo + log1p(exp(lu) * expm1(z)) / beta
}

.lmm_pooled_bound_logmass_left <- function(pre, psi_hi) {
  cshape <- pre$shape + pre$n_obs / 2
  rho <- pre$rate + pre$rss_min / 2
  u_hi <- exp(-psi_hi)
  const <- pre$shape * log(pre$rate) - lgamma(pre$shape) -
    0.5 * pre$n_obs * log(2 * pi)
  ## integral of exp(const - c psi - rho exp(-psi)) on (-Inf, psi_hi]
  ## = exp(const) * rho^(-c) * Gamma(c) * P(U >= exp(-psi_hi)), U ~ Gamma(c, rate rho)
  const - cshape * log(rho) + lgamma(cshape) +
    stats::pgamma(u_hi, shape = cshape, rate = rho, lower.tail = FALSE, log.p = TRUE)
}

.lmm_pooled_bound_draw_left <- function(pre, psi_hi) {
  cshape <- pre$shape + pre$n_obs / 2
  rho <- pre$rate + pre$rss_min / 2
  u_hi <- exp(-psi_hi)
  cdf_hi <- stats::pgamma(u_hi, shape = cshape, rate = rho)
  u_draw <- stats::qgamma(
    cdf_hi + stats::runif(1) * (1 - cdf_hi),
    shape = cshape,
    rate = rho
  )
  if (!is.finite(u_draw) || u_draw < u_hi) u_draw <- u_hi
  -log(u_draw)
}

.lmm_pooled_bound_logmass_right <- function(pre, psi_lo) {
  cshape <- pre$shape + pre$n_obs / 2
  rho <- pre$rate + pre$rss_min / 2
  u_lo <- exp(-psi_lo)
  const <- pre$shape * log(pre$rate) - lgamma(pre$shape) -
    0.5 * pre$n_obs * log(2 * pi)
  ## psi from psi_lo to Inf <=> u = exp(-psi) from exp(-psi_lo) down to 0
  const - cshape * log(rho) + lgamma(cshape) +
    stats::pgamma(u_lo, shape = cshape, rate = rho, lower.tail = TRUE, log.p = TRUE)
}

.lmm_pooled_bound_draw_right <- function(pre, psi_lo) {
  cshape <- pre$shape + pre$n_obs / 2
  rho <- pre$rate + pre$rss_min / 2
  u_lo <- exp(-psi_lo)
  cdf <- stats::pgamma(u_lo, shape = cshape, rate = rho)
  u_draw <- stats::qgamma(cdf * stats::runif(1), shape = cshape, rate = rho)
  if (!is.finite(u_draw) || u_draw <= 0) u_draw <- min(u_lo, .Machine$double.xmin)
  if (u_draw > u_lo) u_draw <- u_lo
  -log(u_draw)
}

.lmm_pooled_envelope_value <- function(env, psi) {
  if (psi <= env$psi_left) {
    return(.lmm_pooled_sigma2_upper(env$pre, psi))
  }
  if (psi >= env$psi_right) {
    return(.lmm_pooled_sigma2_upper(env$pre, psi))
  }
  pc <- env$pieces
  i <- which(pc[, "lo"] <= psi & psi <= pc[, "hi"])[1L]
  if (is.na(i)) return(-Inf)
  pc[i, "alpha"] + pc[i, "beta"] * psi
}

.lmm_pooled_build_envelope <- function(pre, drop = 25, max_cells = 400L) {
  psihat <- .lmm_pooled_sigma2_mode(pre)
  lmax <- .lmm_pooled_sigma2_ell(pre, psihat)
  if (!is.finite(lmax)) {
    stop("pooled sigma^2 marginal mode is not finite.", call. = FALSE)
  }

  n_eval <- 1L
  eval_ell <- function(psi) {
    n_eval <<- n_eval + 1L
    .lmm_pooled_sigma2_ell(pre, psi)
  }

  ## Grow a grid until the density and the global bound have both fallen.
  step <- 0.25
  psi_left <- psihat
  ell_left <- lmax
  repeat {
    psi_left <- psi_left - step
    ell_left <- eval_ell(psi_left)
    bound_left <- .lmm_pooled_sigma2_upper(pre, psi_left)
    if (is.finite(ell_left) && ell_left <= lmax - drop &&
        bound_left <= lmax - 8) {
      break
    }
    if (ell_left <= lmax - drop) step <- min(2, step * 1.5)
    if (psi_left < psihat - 80) {
      stop(
        "pooled sigma^2: left tail of the marginal is not integrable.",
        call. = FALSE
      )
    }
  }

  step <- 0.25
  psi_right <- psihat
  ell_right <- lmax
  repeat {
    psi_right <- psi_right + step
    ell_right <- eval_ell(psi_right)
    bound_right <- .lmm_pooled_sigma2_upper(pre, psi_right)
    if (is.finite(ell_right) && ell_right <= lmax - drop &&
        bound_right <= lmax - 8) {
      break
    }
    if (ell_right <= lmax - drop) step <- min(2, step * 1.5)
    if (psi_right > psihat + 80) {
      stop(
        "pooled sigma^2: right tail of the marginal is not integrable.",
        call. = FALSE
      )
    }
  }

  knots <- seq(psi_left, psi_right, length.out = 33L)
  ells <- vapply(knots, eval_ell, numeric(1L))

  build_pieces <- function(knots, ells) {
    K <- length(knots)
    pieces <- matrix(NA_real_, nrow = K - 1L, ncol = 4L)
    colnames(pieces) <- c("lo", "hi", "alpha", "beta")
    for (i in seq_len(K - 1L)) {
      lo <- knots[i]
      hi <- knots[i + 1L]
      ## Start from the chord through the endpoint values, then raise it
      ## after the verification pass records any excess.
      e_lo <- ells[i]
      e_hi <- ells[i + 1L]
      beta <- (e_hi - e_lo) / (hi - lo)
      alpha <- e_lo - beta * lo
      pieces[i, ] <- c(lo, hi, alpha, beta)
    }
    pieces
  }

  pieces <- build_pieces(knots, ells)
  excess <- rep(0, nrow(pieces))

  verify_and_split <- function(knots, ells, pieces, excess) {
    changed <- FALSE
    new_knots <- knots[1L]
    new_ells <- ells[1L]
    new_excess <- numeric(0)
    for (i in seq_len(nrow(pieces))) {
      lo <- pieces[i, "lo"]
      hi <- pieces[i, "hi"]
      chk <- seq(lo, hi, length.out = 9L)[-c(1L, 9L)]
      ev <- vapply(chk, eval_ell, numeric(1L))
      uv <- pieces[i, "alpha"] + excess[i] + pieces[i, "beta"] * chk
      gap <- ev - uv
      worst <- max(gap, na.rm = TRUE)
      if (is.finite(worst) && worst > 1e-7) {
        changed <- TRUE
        mid <- (lo + hi) / 2
        new_knots <- c(new_knots, mid, hi)
        new_ells <- c(new_ells, eval_ell(mid), ells[i + 1L])
        new_excess <- c(new_excess, 0, 0)
      } else {
        new_knots <- c(new_knots, hi)
        new_ells <- c(new_ells, ells[i + 1L])
        new_excess <- c(new_excess, excess[i])
      }
    }
    list(knots = new_knots, ells = new_ells, excess = new_excess, changed = changed)
  }

  for (pass in seq_len(12L)) {
    pieces <- build_pieces(knots, ells)
    if (length(excess) != nrow(pieces)) excess <- rep(0, nrow(pieces))
    ## Raise each chord by the worst checked excess, with a small margin.
    for (i in seq_len(nrow(pieces))) {
      lo <- pieces[i, "lo"]
      hi <- pieces[i, "hi"]
      chk <- seq(lo, hi, length.out = 11L)
      ev <- vapply(chk, eval_ell, numeric(1L))
      uv <- pieces[i, "alpha"] + pieces[i, "beta"] * chk
      worst <- max(ev - uv)
      if (!is.finite(worst)) worst <- 0
      excess[i] <- max(0, worst) + 1e-6
      pieces[i, "alpha"] <- pieces[i, "alpha"] + excess[i]
    }
    split <- verify_and_split(knots, ells, pieces, rep(0, nrow(pieces)))
    if (!split$changed) break
    if (length(split$knots) - 1L > max_cells) {
      stop(
        "pooled sigma^2: envelope construction exceeded the cell limit.",
        call. = FALSE
      )
    }
    knots <- split$knots
    ells <- split$ells
  }

  pieces <- build_pieces(knots, ells)
  for (i in seq_len(nrow(pieces))) {
    lo <- pieces[i, "lo"]
    hi <- pieces[i, "hi"]
    chk <- seq(lo, hi, length.out = 15L)
    ev <- vapply(chk, eval_ell, numeric(1L))
    uv <- pieces[i, "alpha"] + pieces[i, "beta"] * chk
    worst <- max(ev - uv)
    if (!is.finite(worst)) worst <- 0
    pieces[i, "alpha"] <- pieces[i, "alpha"] + max(0, worst) + 1e-6
  }

  ## Final dense check: the target must not exceed the envelope.
  for (i in seq_len(nrow(pieces))) {
    chk <- seq(pieces[i, "lo"], pieces[i, "hi"], length.out = 21L)
    ev <- vapply(chk, eval_ell, numeric(1L))
    uv <- pieces[i, "alpha"] + pieces[i, "beta"] * chk
    if (any(ev > uv + 1e-6)) {
      stop(
        "pooled sigma^2: interior envelope does not dominate the marginal.",
        call. = FALSE
      )
    }
  }

  logmass_int <- apply(pieces, 1L, function(pc) {
    .lmm_pooled_linear_logmass(pc[["lo"]], pc[["hi"]], pc[["alpha"]], pc[["beta"]])
  })
  logmass_left <- .lmm_pooled_bound_logmass_left(pre, psi_left)
  logmass_right <- .lmm_pooled_bound_logmass_right(pre, psi_right)
  logmass <- c(logmass_left, logmass_int, logmass_right)
  if (any(!is.finite(logmass))) {
    stop("pooled sigma^2: envelope mass is not finite.", call. = FALSE)
  }
  mmax <- max(logmass)
  prob <- exp(logmass - mmax)
  prob <- prob / sum(prob)

  ## Envelope integral relative to the mode, used as an acceptance reference.
  log_env_mass <- mmax + log(sum(exp(logmass - mmax)))
  accept_bound <- exp(lmax - log_env_mass)
  if (!is.finite(accept_bound) || accept_bound <= 0) accept_bound <- 0

  list(
    pre = pre,
    pieces = pieces,
    psi_left = psi_left,
    psi_right = psi_right,
    psihat = psihat,
    lmax = lmax,
    logmass = logmass,
    prob = prob,
    n_eval = n_eval,
    accept_bound = accept_bound,
    cells = nrow(pieces)
  )
}

#' Accept-reject draws of pooled sigma^2 on (0, Inf).
#' @noRd
.lmm_pooled_sigma2_sample <- function(n, pre, progbar = FALSE, verbose = FALSE) {
  n <- as.integer(n)[1L]
  env <- .lmm_pooled_build_envelope(pre)
  if (isTRUE(verbose)) {
    message(sprintf(
      "pooled sigma^2: envelope ready: %d cells, reference acceptance %.3f",
      env$cells, env$accept_bound
    ))
  }

  disp <- numeric(n)
  iters <- integer(n)
  total <- 0L
  max_proposals <- max(200L * n, 2000L)
  rebuilds <- 0L
  pb <- NULL
  if (isTRUE(progbar) && n > 1L) {
    pb <- utils::txtProgressBar(min = 0, max = n, style = 3)
    on.exit(close(pb), add = TRUE)
  }

  draw_psi <- function(env) {
    j <- sample.int(length(env$prob), 1L, prob = env$prob)
    if (j == 1L) {
      return(.lmm_pooled_bound_draw_left(env$pre, env$psi_left))
    }
    if (j == length(env$prob)) {
      return(.lmm_pooled_bound_draw_right(env$pre, env$psi_right))
    }
    pc <- env$pieces[j - 1L, ]
    .lmm_pooled_linear_draw(pc[["lo"]], pc[["hi"]], pc[["alpha"]], pc[["beta"]])
  }

  for (i in seq_len(n)) {
    k <- 0L
    accepted <- FALSE
    while (!accepted) {
      k <- k + 1L
      total <- total + 1L
      if (total > max_proposals) {
        stop(
          sprintf(
            paste0(
              "pooled sigma^2: %d proposals for %d accepted draws; ",
              "acceptance is far below the envelope bound."
            ),
            total, i - 1L
          ),
          call. = FALSE
        )
      }
      psi <- draw_psi(env)
      ell <- .lmm_pooled_sigma2_ell(pre, psi)
      uv <- .lmm_pooled_envelope_value(env, psi)
      if (is.finite(ell) && is.finite(uv) && ell > uv + 1e-6) {
        rebuilds <- rebuilds + 1L
        if (rebuilds > 8L) {
          stop(
            "pooled sigma^2: target exceeded the envelope after repeated rebuilds.",
            call. = FALSE
          )
        }
        env <- .lmm_pooled_build_envelope(pre)
        next
      }
      if (is.finite(ell) && is.finite(uv) && log(stats::runif(1)) <= ell - uv) {
        accepted <- TRUE
        disp[i] <- exp(psi)
        iters[i] <- k
      }
    }
    if (!is.null(pb) && (i %% max(1L, n %/% 100L) == 0L || i == n)) {
      utils::setTxtProgressBar(pb, i)
    }
  }

  list(
    dispersion = disp,
    iters = iters,
    sigma2_mode = exp(env$psihat),
    psi_mode = env$psihat,
    envelope = env,
    proposals = total
  )
}

#' TRUE when a measurement prior is one pooled dGamma() shape/rate.
#' @noRd
.rLMM_is_pooled_dgamma_prior <- function(dispprior_list) {
  if (inherits(dispprior_list, "pfamily")) {
    return(identical(dispprior_list$pfamily, "dGamma"))
  }
  if (!is.list(dispprior_list)) return(FALSE)
  if (!is.null(dispprior_list$shape_group) || !is.null(dispprior_list$rate_group)) {
    return(FALSE)
  }
  if (length(dispprior_list) > 0L &&
      all(vapply(dispprior_list, function(x) inherits(x, "pfamily"), logical(1L)))) {
    return(FALSE)
  }
  !is.null(dispprior_list$shape) && !is.null(dispprior_list$rate)
}

#' Shape and rate for the pooled iid route. Truncation bounds are ignored.
#' @noRd
.rLMM_validate_pooled_dgamma_prior <- function(dispprior_list, fn_name) {
  if (inherits(dispprior_list, "pfamily")) {
    if (!identical(dispprior_list$pfamily, "dGamma")) {
      stop(
        fn_name, "(): a 'dispprior_list' pfamily object must be dGamma() ",
        "(pooled measurement-dispersion prior); got \"",
        dispprior_list$pfamily, "\".",
        call. = FALSE
      )
    }
    pl <- dispprior_list$prior_list
  } else {
    pl <- dispprior_list
  }
  shape <- as.numeric(pl$shape[1L])
  rate <- as.numeric(pl$rate[1L])
  if (!is.finite(shape) || shape <= 0) {
    stop(fn_name, "(): pooled dGamma() 'shape' must be a positive scalar.",
         call. = FALSE)
  }
  if (!is.finite(rate) || rate <= 0) {
    stop(fn_name, "(): pooled dGamma() 'rate' must be a positive scalar.",
         call. = FALSE)
  }
  out <- list(shape = shape, rate = rate)
  if (!is.null(pl$max_disp_perc)) out$max_disp_perc <- pl$max_disp_perc
  ## Bounds may be present from prior setup. The iid route samples (0, Inf)
  ## and does not use them.
  if (!is.null(pl$disp_lower)) out$disp_lower <- pl$disp_lower
  if (!is.null(pl$disp_upper)) out$disp_upper <- pl$disp_upper
  out
}

#' IID engine for pooled dGamma() residual dispersion and known tau^2.
#' @noRd
.rLMM_pooled_sigma2_iid_run <- function(
    inp,
    group,
    pfamily_list,
    ing_prior_list,
    progbar,
    verbose,
    engine_label,
    result_class,
    cl
) {
  re_names <- inp$re_names
  group_levels <- inp$group_levels
  group_name <- inp$group_name
  n <- inp$n
  J <- length(group_levels)
  p_re <- length(re_names)

  design <- list(
    y = inp$y,
    D = inp$D,
    group = factor(group, levels = group_levels),
    W = inp$W,
    groupef.names = re_names,
    group_name = group_name,
    ## resolved prior weights and offset (see .lmebayes_resolve_offset_weights)
    weights = inp$weights,
    offset = inp$offset
  )
  pre <- .lmm_pooled_sigma2_prepare(
    design, pfamily_list, ing_prior_list$shape, ing_prior_list$rate
  )

  if (isTRUE(verbose)) {
    message(engine_label, ": drawing pooled sigma^2 by accept-reject, then ",
            "exact Gaussian coefficients.")
  }

  sigma_draw <- .lmm_pooled_sigma2_sample(
    n, pre, progbar = progbar, verbose = verbose
  )

  mode_mpl <- pre$mpl
  mode_mpl$group.dispersion <- sigma_draw$sigma2_mode
  mode_factor <- .rLMMNormal_factor_system(design, mode_mpl)

  fixef_draws <- stats::setNames(
    lapply(re_names, function(k) {
      matrix(
        NA_real_, nrow = n, ncol = length(mode_factor$fixef_mean[[k]]),
        dimnames = list(NULL, names(mode_factor$fixef_mean[[k]]))
      )
    }),
    re_names
  )
  b_arr <- array(NA_real_, dim = c(J, p_re, n))
  tau2 <- vapply(re_names, function(k) {
    as.numeric(pre$mpl$pop.prior_list[[k]]$dispersion)
  }, numeric(1L))

  for (i in seq_len(n)) {
    one <- .rLMMNormal_draw_given_sigma2(design, pre$mpl, sigma_draw$dispersion[i])
    for (k in re_names) {
      fixef_draws[[k]][i, ] <- one$fixef[[k]]
    }
    b_arr[, , i] <- one$b
  }

  coef_cols <- c("draw", group_name, re_names)
  draw_rows <- vector("list", n)
  for (i in seq_len(n)) {
    draw_df <- data.frame(draw = rep(i, J), stringsAsFactors = FALSE)
    draw_df[[group_name]] <- group_levels
    for (jj in seq_len(p_re)) {
      draw_df[[re_names[jj]]] <- b_arr[, jj, i]
    }
    draw_rows[[i]] <- draw_df
  }
  coefficients <- do.call(rbind, draw_rows)
  rownames(coefficients) <- NULL
  coefficients <- coefficients[, coef_cols, drop = FALSE]

  dispersion_fixef_draws <- matrix(
    tau2, nrow = n, ncol = p_re, byrow = TRUE,
    dimnames = list(NULL, re_names)
  )
  iters_fixef_draws <- matrix(
    1L, nrow = n, ncol = p_re,
    dimnames = list(NULL, re_names)
  )

  v2_out <- list(
    fixef_draws = fixef_draws,
    coefficients = coefficients,
    dispersion_fixef_draws = dispersion_fixef_draws,
    iters_fixef_draws = iters_fixef_draws,
    n = n
  )
  staged <- .rLMM_format_v2_out(
    v2_out = v2_out,
    n = n,
    re_names = re_names,
    group_levels = group_levels,
    fixef_mode = mode_factor$fixef_mean,
    fixef_init = mode_factor$fixef_mean
  )
  staged[["group.dispersion"]] <- sigma_draw$dispersion
  staged[["group.dispersion.mean"]] <- mean(sigma_draw$dispersion)
  staged[["group.dispersion.iters"]] <- sigma_draw$iters

  .lmebayes_assemble_reg_result(
    staged = staged,
    call = cl,
    m_convergence = 1L,
    convergence_info = list(
      method = "exact_iid",
      m_convergence = 1L,
      m_min = 0L,
      lambda_star = 0,
      eigenvalues = NULL,
      sigma2_mode = sigma_draw$sigma2_mode
    ),
    pfamily_list = pfamily_list,
    dispprior_list = ing_prior_list,
    family = gaussian(),
    groupef.mode = mode_factor$b_mean,
    any_non_normal = FALSE,
    design = design,
    result_class = result_class,
    parent_class = "rLMMindepNormalGamma_reg",
    draw_engine = "lmm_pooled_sigma2_iid",
    sim_method_used = "DEFAULT",
    icm_info = list(converged = TRUE, iterations = 1L, delta = 0),
    offset = inp$offset,
    weights = if (is.null(inp$weights)) 1 else inp$weights
  )
}
