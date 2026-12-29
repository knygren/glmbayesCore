## One-dimensional marginal sampler for the independent Normal-Gamma
## regression model. This is the default sampler. The earlier envelope
## sampler remains available through
## options(glmbayesCore.ing_sampler = "envelope").
##
## The data contribution to the precision shape is the effective count
## n_eff: sum(weights) under frequency weights (the single-level default,
## matching the envelope sampler) and n under precision weights (see
## .glmbayes_n_eff()). For unit weights both are the number of observations.

.ing_phi1d_log1mexp <- function(x) {
  ifelse(x > -0.693, log(-expm1(x)), log1p(-exp(x)))
}

.ing_phi1d_prepare <- function(y, x, mu, Sigma, shape, rate, offset, weights,
                               disp_lower, disp_upper,
                               weight_type = "frequency") {
  x <- as.matrix(x)
  n_obs <- nrow(x)
  offset <- if (is.null(offset)) rep(0, n_obs) else rep_len(as.numeric(offset), n_obs)
  weights <- rep_len(as.numeric(weights), n_obs)
  if (any(weights < 0)) stop("weights must be non-negative.", call. = FALSE)
  mu <- as.numeric(mu)

  r <- y - offset
  r0 <- r - as.vector(x %*% mu)
  A <- crossprod(x, weights * x)
  xtwr0 <- crossprod(x, weights * r0)
  sw <- sqrt(weights)
  R0 <- sum(qr.resid(qr(sw * x), sw * r)^2)
  if (R0 < 1e-10 * sum(weights * r^2)) R0 <- 0

  N <- .glmbayes_n_eff(weights, n_obs, weight_type)
  floor_msg <- if (identical(weight_type, "precision")) {
    function(shape_floor, shape, N, rank) {
      sprintf(paste0(
        "phi1d: need shape + (n - rank(X))/2 > 0, got %.4g ",
        "(shape = %.4g, n = %g, rank = %d). Use a larger prior shape."),
        shape_floor, shape, N, rank)
    }
  } else {
    NULL
  }
  .ing_phi1d_prepare_stats(
    A = A, xtwr0 = xtwr0, R0 = R0, N = N,
    mu = mu, Sigma = Sigma, shape = shape, rate = rate,
    disp_lower = disp_lower, disp_upper = disp_upper,
    coef_names = colnames(x), floor_msg = floor_msg
  )
}

#' Core of the 1-D precision marginal, from sufficient statistics.
#'
#' The model is y - offset ~ N(X beta, W^{-1} / phi), beta ~ N(mu, Sigma)
#' with Sigma free of phi, and phi ~ Gamma(shape, rate). The data enter only
#' through A = X' W X, xtwr0 = X' W (y - offset - X mu), the minimum weighted
#' residual sum of squares R0 and the shape count N (sum(weights) in the
#' single-level samplers). This lets callers with structured designs (the
#' pooled mixed-model route) build these without forming X.
#'
#' @param floor_msg Optional function(shape_floor, shape, N, rank) returning
#'   the Assumption A error message.
#' @noRd
.ing_phi1d_prepare_stats <- function(A, xtwr0, R0, N, mu, Sigma, shape, rate,
                                     disp_lower, disp_upper, coef_names = NULL,
                                     floor_msg = NULL) {
  A <- as.matrix(A)
  p <- ncol(A)
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  shape <- as.numeric(shape)
  rate <- as.numeric(rate)
  if (!(shape > 0 && rate > 0)) stop("need shape > 0 and rate > 0.", call. = FALSE)

  lo <- if (is.null(disp_lower)) 0 else as.numeric(disp_lower)
  hi <- if (is.null(disp_upper)) Inf else as.numeric(disp_upper)
  if (!(lo >= 0 && hi > lo)) stop("need 0 <= disp_lower < disp_upper.", call. = FALSE)

  R <- chol(Sigma)
  eg <- eigen(R %*% A %*% t(R), symmetric = TRUE)
  lambda <- pmax(eg$values, 0)
  lambda[lambda <= 1e-12 * max(lambda)] <- 0
  B <- t(R) %*% eg$vectors
  tt <- as.vector(crossprod(B, as.numeric(xtwr0)))

  pos <- lambda > 0
  ## Assumption A (Core-05, Section 3): every envelope piece takes its Gamma
  ## shape from V'(psi) > shape + (n_w - r)/2, so this bound must be positive.
  ## r is the number of identified directions, rank(W^{1/2} X).
  rank_w <- sum(pos)
  shape_floor <- shape + (N - rank_w) / 2
  if (!(shape_floor > 0)) {
    msg <- if (is.function(floor_msg)) {
      floor_msg(shape_floor, shape, N, rank_w)
    } else {
      sprintf(paste0(
        "phi1d: need shape + (sum(weights) - rank(X))/2 > 0, got %.4g ",
        "(shape = %.4g, sum(weights) = %.4g, rank = %d). This happens only when ",
        "the weights sum to less than the rank of the model matrix; rescale the ",
        "weights or use a larger prior shape."),
        shape_floor, shape, N, rank_w)
    }
    stop(msg, call. = FALSE)
  }
  pre <- list(
    p = p, mu = mu, B = B, lambda = lambda, t = tt, pos = pos, rank = rank_w,
    logdetSigma = 2 * sum(log(diag(R))),
    N = N, R0 = R0, a = shape, b = rate,
    psi_lo = if (is.finite(hi)) -log(hi) else -Inf,
    psi_hi = if (lo > 0) -log(lo) else Inf,
    coef_names = coef_names,
    disp_lower = lo, disp_upper = hi
  )
  pre$eval <- function(psi) .ing_phi1d_eval(pre, psi)
  pre
}

.ing_phi1d_eval <- function(pre, psi) {
  phi <- exp(psi)
  lam <- pre$lambda
  t <- pre$t
  den <- 1 + phi * lam
  zs <- phi * t / den
  ldQ <- -pre$logdetSigma + sum(log(den))
  ps <- pre$pos
  if (any(ps)) {
    w2 <- t[ps]^2 / lam[ps]
    Sp <- sum(phi * w2 / den[ps])
    Spp <- sum(w2 / den[ps]^2)
  } else {
    Sp <- 0
    Spp <- 0
  }
  rss <- pre$R0 + Spp
  trQA <- sum(lam / den)
  a <- pre$a
  b <- pre$b
  R0 <- pre$R0
  N <- pre$N
  C <- (a + N / 2) * psi - (b + R0 / 2) * phi - 0.5 * ldQ
  Cp <- (a + N / 2) - (b + R0 / 2) * phi - 0.5 * phi * trQA
  list(
    psi = psi, phi = phi, zs = zs, den = den,
    C = C, Cp = Cp,
    V = C + (b + R0 / 2) * phi,
    Vp = Cp + (b + R0 / 2) * phi,
    Splus = Sp, Splus_p = Spp,
    ell = C - 0.5 * Sp,
    ellp = (a + N / 2) - b * phi - 0.5 * phi * (trQA + rss)
  )
}

.ing_phi1d_mode <- function(pre, ev) {
  lo <- max(pre$psi_lo, -30)
  hi <- min(pre$psi_hi, 30)
  f <- function(t) ev(t)$ellp
  flo <- f(lo)
  fhi <- f(hi)
  if (flo <= 0) return(lo)
  if (fhi >= 0) return(hi)
  x <- min(max(log((pre$a + pre$N / 2) / (pre$b + pre$R0 / 2 + 1)), lo), hi)
  for (it in seq_len(100L)) {
    fx <- f(x)
    if (fx > 0) lo <- x else hi <- x
    if (abs(fx) < 1e-10 || hi - lo < 1e-12) break
    h <- 1e-5
    d2 <- (f(x + h) - f(x - h)) / (2 * h)
    xn <- if (is.finite(d2) && d2 < 0) x - fx / d2 else (lo + hi) / 2
    if (!(xn > lo && xn < hi)) xn <- (lo + hi) / 2
    x <- xn
  }
  x
}

.ing_phi1d_piece_logmass <- function(pc) {
  lo <- pc[1]
  hi <- pc[2]
  beta <- pc[3]
  rho <- pc[4]
  alpha <- pc[5]
  if (!(hi > lo)) return(-Inf)
  if (rho == 0) {
    if (is.infinite(lo)) return(alpha + beta * hi - log(beta))
    if (is.infinite(hi)) return(alpha + beta * lo - log(-beta))
    z <- beta * (hi - lo)
    lw <- if (abs(z) < 1e-12) {
      log(hi - lo)
    } else if (z > 0) {
      z + log(-expm1(-z)) - log(beta)
    } else {
      log(-expm1(z)) - log(-beta)
    }
    return(alpha + beta * lo + lw)
  }
  xl <- if (is.infinite(lo)) 0 else rho * exp(lo)
  xh <- if (is.infinite(hi)) Inf else rho * exp(hi)
  if (xl < beta) {
    lph <- pgamma(xh, beta, log.p = TRUE)
    lpl <- if (xl == 0) -Inf else pgamma(xl, beta, log.p = TRUE)
    ld <- lph + .ing_phi1d_log1mexp(lpl - lph)
  } else {
    lql <- pgamma(xl, beta, lower.tail = FALSE, log.p = TRUE)
    lqh <- if (is.infinite(xh)) -Inf else pgamma(xh, beta, lower.tail = FALSE, log.p = TRUE)
    ld <- lql + .ing_phi1d_log1mexp(lqh - lql)
  }
  alpha + lgamma(beta) - beta * log(rho) + ld
}

.ing_phi1d_piece_draw <- function(pc) {
  lo <- pc[1]
  hi <- pc[2]
  beta <- pc[3]
  rho <- pc[4]
  lu <- log(runif(1))
  if (rho == 0) {
    if (is.infinite(lo)) return(hi + lu / beta)
    if (is.infinite(hi)) return(lo + lu / beta)
    z <- beta * (hi - lo)
    if (abs(z) < 1e-12) return(lo + exp(lu) * (hi - lo))
    return(lo + log1p(exp(lu) * expm1(z)) / beta)
  }
  xl <- if (is.infinite(lo)) 0 else rho * exp(lo)
  xh <- if (is.infinite(hi)) Inf else rho * exp(hi)
  if (xl < beta) {
    lph <- pgamma(xh, beta, log.p = TRUE)
    lpl <- if (xl == 0) -Inf else pgamma(xl, beta, log.p = TRUE)
    ld <- lph + .ing_phi1d_log1mexp(lpl - lph)
    lp <- if (is.infinite(lpl)) {
      lu + ld
    } else {
      max(lpl, lu + ld) + log1p(exp(-abs(lpl - (lu + ld))))
    }
    x <- qgamma(lp, beta, log.p = TRUE)
  } else {
    lql <- pgamma(xl, beta, lower.tail = FALSE, log.p = TRUE)
    lqh <- if (is.infinite(xh)) -Inf else pgamma(xh, beta, lower.tail = FALSE, log.p = TRUE)
    ld <- lql + .ing_phi1d_log1mexp(lqh - lql)
    lq <- if (is.infinite(lqh)) {
      lu + ld
    } else {
      max(lqh, lu + ld) + log1p(exp(-abs(lqh - (lu + ld))))
    }
    x <- qgamma(lq, beta, lower.tail = FALSE, log.p = TRUE)
  }
  log(min(max(x, xl), xh) / rho)
}

.ing_phi1d_cell <- function(pu, pv, pre) {
  u <- pu$psi
  v <- pv$psi
  s <- max(pv$Splus_p, 0)
  Bu <- -0.5 * (pu$Splus - s * pu$phi)
  Bv <- -0.5 * (pv$Splus - s * pv$phi)
  fu <- pu$V
  fup <- pu$Vp
  fv <- pv$V
  fvp <- pv$Vp
  rho <- pre$b + pre$R0 / 2 + s / 2
  loss <- (fup - fvp) * (v - u) / 4 + (Bu - Bv)
  x <- if (abs(fup - fvp) < 1e-14) {
    v
  } else {
    ((fv - fvp * v) - (fu - fup * u)) / (fup - fvp)
  }
  x <- min(max(x, u), v)
  list(
    loss = loss,
    pieces = rbind(
      c(u, x, fup, rho, fu - fup * u + Bu),
      c(x, v, fvp, rho, fv - fvp * v + Bu)
    )
  )
}

.ing_phi1d_left_piece <- function(p0, pre) {
  if (is.finite(pre$psi_lo) && p0$psi <= pre$psi_lo + 1e-12) return(NULL)
  ## Chord slope of the concave S_+ through the origin. S_+ is concave with
  ## S_+(0) = 0, so S_+(phi) >= s * phi for phi <= phi_0, with equality at
  ## phi_0. The older tangent slope S_+'(phi_0) is valid but leaves a gap at
  ## the grid point.
  s <- if (p0$phi > 0) max(p0$Splus / p0$phi, 0) else max(p0$Splus_p, 0)
  c(pre$psi_lo, p0$psi, p0$Vp, pre$b + pre$R0 / 2 + s / 2, p0$V - p0$Vp * p0$psi)
}

.ing_phi1d_right_piece <- function(pK, pre) {
  if (is.finite(pre$psi_hi) && pK$psi >= pre$psi_hi - 1e-12) return(NULL)
  BK <- -0.5 * pK$Splus
  c(pK$psi, pre$psi_hi, pK$Vp, pre$b + pre$R0 / 2, pK$V - pK$Vp * pK$psi + BK)
}

.ing_phi1d_envelope <- function(pre, eps = 0.05, h0 = 1, drop = 25, top = 20,
                                max_cells = 2000L) {
  n_eval <- 0L
  ev <- function(t) {
    n_eval <<- n_eval + 1L
    pre$eval(t)
  }

  psihat <- .ing_phi1d_mode(pre, ev)
  pm <- ev(psihat)
  lmax <- pm$ell
  hh <- 1e-4
  e1 <- ev(min(psihat + hh, pre$psi_hi))
  e0 <- ev(max(psihat - hh, pre$psi_lo))
  curv <- -(e1$ellp - e0$ellp) / (e1$psi - e0$psi)
  sd <- if (is.finite(curv) && curv > 0) 1 / sqrt(curv) else 0.1

  pts <- list(pm)
  tailmass <- function(pc) {
    if (is.null(pc)) -Inf else if (anyNA(pc)) Inf else .ing_phi1d_piece_logmass(pc) - lmax
  }

  t <- psihat
  step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_hi) && t >= pre$psi_hi - 1e-12) break
    t <- min(t + step, pre$psi_hi)
    pts[[length(pts) + 1L]] <- ev(t)
    if (pts[[length(pts)]]$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.ing_phi1d_right_piece(pts[[length(pts)]], pre)) <= -drop) break
    if (t > psihat + 60) {
      stop("phi1d: right tail of the precision marginal is not integrable.", call. = FALSE)
    }
  }

  t <- psihat
  step <- h0 * sd
  repeat {
    if (is.finite(pre$psi_lo) && t <= pre$psi_lo + 1e-12) break
    t <- max(t - step, pre$psi_lo)
    pts[[length(pts) + 1L]] <- ev(t)
    if (pts[[length(pts)]]$ell <= lmax - drop) step <- 2 * step
    if (tailmass(.ing_phi1d_left_piece(pts[[length(pts)]], pre)) <= -drop) break
    if (t < psihat - 60) stop("phi1d: left tail did not converge.", call. = FALSE)
  }

  sort_pts <- function(P) P[order(vapply(P, `[[`, 0, "psi"))]
  repeat {
    pts <- sort_pts(pts)
    K <- length(pts)
    if (K - 1L >= max_cells) {
      warning("phi1d: max_cells reached; envelope remains valid with lower acceptance.",
              call. = FALSE)
      break
    }
    new <- list()
    for (i in seq_len(K - 1L)) {
      cl <- .ing_phi1d_cell(pts[[i]], pts[[i + 1L]], pre)
      if (cl$loss > eps && max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top) {
        new[[length(new) + 1L]] <- ev((pts[[i]]$psi + pts[[i + 1L]]$psi) / 2)
      }
    }
    if (!length(new)) break
    pts <- c(pts, new)
  }
  pts <- sort_pts(pts)
  K <- length(pts)

  ## Each piece carries the loss bound of its cell (Lemma 8), or NA for a
  ## tail piece. The guaranteed acceptance (Core-05, Corollary 1) is
  ##   sum over interior pieces of exp(-loss) * mass / total envelope mass,
  ## because log-posterior >= envelope - loss on every interior cell.
  left <- .ing_phi1d_left_piece(pts[[1L]], pre)
  pieces <- list(left)
  ploss <- rep(NA_real_, if (is.null(left)) 0L else 1L)
  max_loss <- 0
  for (i in seq_len(K - 1L)) {
    cl <- .ing_phi1d_cell(pts[[i]], pts[[i + 1L]], pre)
    if (max(pts[[i]]$ell, pts[[i + 1L]]$ell) + cl$loss > lmax - top) {
      max_loss <- max(max_loss, cl$loss)
    }
    pieces[[length(pieces) + 1L]] <- cl$pieces
    ploss <- c(ploss, rep(cl$loss, nrow(cl$pieces)))
  }
  right <- .ing_phi1d_right_piece(pts[[K]], pre)
  pieces[[length(pieces) + 1L]] <- right
  ploss <- c(ploss, rep(NA_real_, if (is.null(right)) 0L else 1L))
  pieces <- do.call(rbind, pieces)
  colnames(pieces) <- c("lo", "hi", "beta", "rho", "alpha")
  keep <- pieces[, "hi"] > pieces[, "lo"]
  pieces <- pieces[keep, , drop = FALSE]
  ploss <- ploss[keep]
  lm <- apply(pieces, 1, .ing_phi1d_piece_logmass)
  lm_max <- max(lm)
  interior <- !is.na(ploss)
  accept_bound <- if (any(interior)) {
    sum(exp(lm[interior] - ploss[interior] - lm_max)) / sum(exp(lm - lm_max))
  } else {
    0
  }
  list(
    pieces = pieces,
    logmass = lm,
    prob = exp(lm - max(lm)) / sum(exp(lm - max(lm))),
    psihat = psihat,
    lmax = lmax,
    cells = K - 1L,
    n_eval = n_eval,
    max_loss = max_loss,
    accept_bound = accept_bound
  )
}

.ing_phi1d_envelope_value <- function(env, psi) {
  P <- env$pieces
  i <- which(P[, "lo"] <= psi & psi <= P[, "hi"])[1L]
  if (is.na(i)) return(-Inf)
  P[i, "alpha"] + P[i, "beta"] * psi - P[i, "rho"] * exp(psi)
}

#' TRUE when the stored dispersion window is the open support (0, Inf).
#' @noRd
.ing_untruncated_disp_bounds <- function(disp_lower, disp_upper) {
  if (is.null(disp_lower) || is.null(disp_upper)) {
    return(FALSE)
  }
  if (!is.numeric(disp_lower) || !is.numeric(disp_upper) ||
      length(disp_lower) < 1L || length(disp_upper) < 1L) {
    return(FALSE)
  }
  lo <- as.numeric(disp_lower)[[1L]]
  hi <- as.numeric(disp_upper)[[1L]]
  isTRUE(lo == 0) && is.infinite(hi) && hi > 0
}

#' Package dispersion window used by the envelope sampler.
#'
#' \code{max_disp_perc = 1} is the open window \code{[0, Inf]}.
#' @noRd
.ing_package_disp_bounds <- function(y, x, mu, P, offset, wt, shape, rate,
                                     max_disp_perc, Gridtype,
                                     disp_lower, disp_upper,
                                     weight_type = "frequency") {
  if (!is.null(disp_lower) && !is.null(disp_upper)) {
    return(list(low = as.numeric(disp_lower)[1L], upp = as.numeric(disp_upper)[1L]))
  }
  if (isTRUE(as.numeric(max_disp_perc)[1L] >= 1)) {
    return(list(low = 0, upp = Inf))
  }
  cen <- .EnvelopeCentering_cpp(
    y, x, mu, P, offset, wt, shape, rate, Gridtype, verbose = FALSE
  )
  n_w <- .glmbayes_n_eff(wt, length(y), weight_type)
  shape2 <- shape + n_w / 2
  rate3 <- rate + as.numeric(cen$RSS_post) / 2
  list(
    low = 1 / stats::qgamma(max_disp_perc, shape = shape2, rate = rate3),
    upp = 1 / stats::qgamma(1 - max_disp_perc, shape = shape2, rate = rate3)
  )
}

#' Read the independent Normal-Gamma sampler options.
#' @noRd
.ing_sampler_choice <- function() {
  sampler <- getOption("glmbayesCore.ing_sampler", "phi1d")
  truncate <- getOption("glmbayesCore.ing_truncate", "package")
  if (!sampler %in% c("envelope", "phi1d")) {
    stop("glmbayesCore.ing_sampler must be \"envelope\" or \"phi1d\".", call. = FALSE)
  }
  if (!truncate %in% c("package", "caller", "none")) {
    stop("glmbayesCore.ing_truncate must be \"package\", \"caller\", or \"none\".",
         call. = FALSE)
  }
  list(sampler = sampler, truncate = truncate)
}

#' Draw from the 1-D precision marginal, then from beta given phi.
#' @noRd
.ing_phi1d_sample <- function(n, y, x, mu, Sigma, shape, rate, offset, weights,
                              disp_lower, disp_upper, progbar = FALSE,
                              verbose = FALSE, eps = 0.05,
                              weight_type = "frequency") {
  pre <- .ing_phi1d_prepare(
    y, x, mu, Sigma, shape, rate, offset, weights, disp_lower, disp_upper,
    weight_type = weight_type
  )
  if (isTRUE(verbose)) {
    message(sprintf(
      "phi1d: building precision envelope (n_w = %g, p = %d)",
      pre$N, pre$p
    ))
  }
  env <- .ing_phi1d_envelope(pre, eps = eps)
  if (isTRUE(verbose)) {
    message(sprintf(
      "phi1d: envelope ready: %d cells, rejection rate <= %.3e",
      env$cells, 1 - env$accept_bound
    ))
  }
  out <- .ing_phi1d_draw(n, pre, env, progbar = progbar, draw_coef = TRUE)
  e_hat <- .ing_phi1d_eval(pre, env$psihat)
  list(
    coefficients = out$coefficients,
    coef.mode = pre$mu + as.vector(pre$B %*% e_hat$zs),
    dispersion = out$dispersion,
    iters = out$iters,
    low = pre$disp_lower,
    upp = pre$disp_upper
  )
}

#' Accept-reject draws of the precision (and optionally beta given phi)
#' from a prepared phi1d problem and its envelope.
#'
#' With draw_coef = TRUE the random-number stream is exactly that of the
#' original single-level sampler. With draw_coef = FALSE only phi is drawn
#' (the pooled mixed-model route draws its coefficients separately).
#' @noRd
.ing_phi1d_draw <- function(n, pre, env, progbar = FALSE, draw_coef = TRUE,
                            label = "phi1d") {
  coef <- if (isTRUE(draw_coef)) {
    matrix(NA_real_, n, pre$p, dimnames = list(NULL, pre$coef_names))
  } else {
    NULL
  }
  disp <- numeric(n)
  iters <- integer(n)
  total <- 0L
  max_proposals <- 100L * as.integer(n) + 1000L
  pb <- NULL
  if (isTRUE(progbar)) {
    pb <- utils::txtProgressBar(min = 0, max = n, style = 3)
    on.exit(close(pb), add = TRUE)
  }
  for (i in seq_len(n)) {
    k <- 0L
    repeat {
      k <- k + 1L
      total <- total + 1L
      if (total > max_proposals) {
        stop(sprintf(
          "%s: %d proposals for %d accepted draws; acceptance is far below the envelope bound.",
          label, total, i - 1L
        ), call. = FALSE)
      }
      j <- sample.int(nrow(env$pieces), 1L, prob = env$prob)
      ps <- .ing_phi1d_piece_draw(env$pieces[j, ])
      e <- .ing_phi1d_eval(pre, ps)
      if (log(runif(1)) <= e$ell - .ing_phi1d_envelope_value(env, ps)) break
    }
    if (isTRUE(draw_coef)) {
      z <- e$zs + stats::rnorm(pre$p) / sqrt(e$den)
      coef[i, ] <- pre$mu + as.vector(pre$B %*% z)
    }
    disp[i] <- exp(-ps)
    iters[i] <- k
    if (!is.null(pb) && (i %% max(1L, n %/% 100L) == 0L || i == n)) {
      utils::setTxtProgressBar(pb, i)
    }
  }
  list(coefficients = coef, dispersion = disp, iters = iters, proposals = total)
}
