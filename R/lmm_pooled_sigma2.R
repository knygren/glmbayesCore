## Pooled residual-dispersion marginal for the Gaussian mixed model.
##
## When every population component is dNormal(), Psi is known and the
## coefficient prior is Gaussian. Conditionally on the pooled residual
## variance sigma^2 the data are multivariate normal, so the dGamma()
## posterior of sigma^2 is one-dimensional. With the population
## coefficients integrated out, it is the single-level independent
## Normal-Gamma problem in stacked form, so sigma^2 is drawn on (0, Inf)
## with the phi1d precision envelope (Core-05); see
## .lmm_pooled_phi1d_stats(). The evaluator .lmm_pooled_sigma2_log_lik()
## computes the same marginal through the joint Gaussian posterior system
## and is kept as an independent reference (tests and diagnostics). The
## route does not use the mixed-model truncation window.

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

  ## theta = (gamma_full, alpha): alpha is empty without common effects.
  re_names <- pre$re_names
  parts <- .lmerb_split_theta(system, pre$design, gamma_full)
  fixef <- parts$fixef
  alpha <- parts$alpha
  binfo <- tryCatch(
    .lmerb_posterior_b_given_gamma(system, pre$design, fixef, alpha),
    error = function(e) NULL
  )
  if (is.null(binfo) || any(!is.finite(binfo$b))) {
    return(list(log_lik = -Inf, system = NULL, fixef = NULL, b = NULL))
  }

  wo <- .lmm_pooled_weights_offset(pre$design)
  y <- pre$design$y - wo$o
  if (!is.null(alpha)) {
    y <- y - as.vector(as.matrix(pre$design$X_common) %*% alpha)
  }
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
  if (!is.null(alpha)) {
    cp <- pre$mpl$commonef.prior
    Sigma_a <- as.matrix(cp$Sigma)
    log_prior_g <- log_prior_g -
      0.5 * length(alpha) * log(2 * pi) -
      0.5 * .lmm_pooled_logdet(Sigma_a) -
      0.5 * .lmm_pooled_quad(alpha - as.numeric(cp$mu), solve(Sigma_a))
  }

  ## n is the count for sigma^2's shape (pre$n_obs: n under precision
  ## weights, sum(w) under frequency weights); the constant 0.5 * sum(log(w))
  ## from the weighted Gaussian density does not depend on sigma^2 and is
  ## left out here (it cancels in every comparison across sigma^2).
  n <- pre$n_obs
  log_lik_y <- -0.5 * n * log(2 * pi) - 0.5 * n * log(sigma2) - 0.5 * rss / sigma2

  logdet_post <- .lmm_pooled_logdet(M)
  for (lev in pre$group_levels) {
    logdet_post <- logdet_post + .lmm_pooled_logdet(system$post_P_j_list[[lev]])
  }
  dim_theta <- system$P_theta + pre$J * p_re
  log_post <- -0.5 * dim_theta * log(2 * pi) + 0.5 * logdet_post

  log_lik <- log_lik_y + log_prior_b + log_prior_g - log_post
  if (!is.finite(log_lik)) log_lik <- -Inf

  list(
    log_lik = log_lik,
    system = system,
    fixef = fixef,
    commonef = alpha,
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

.lmm_pooled_sigma2_rss_min <- function(design) {
  wo <- .lmm_pooled_weights_offset(design)
  g_chr <- as.character(design$group)
  X_c <- design$X_common
  p_alpha <- if (is.null(X_c)) 0L else NCOL(X_c)
  if (p_alpha > 0L) {
    ## Minimum over the joint design [blockdiag(D_j) | X_common]: residualise
    ## y and X_common on D_j within each group (weighted), then regress the
    ## stacked residuals of y on those of X_common. The stacked design is
    ## never formed.
    X_c <- as.matrix(X_c)
    ry <- numeric(0)
    rX <- matrix(0, 0, p_alpha)
    ww <- numeric(0)
    for (lev in levels(design$group)) {
      rows <- which(g_chr == lev & wo$w > 0)
      if (!length(rows)) next
      Z <- design$D[rows, , drop = FALSE]
      wj <- wo$w[rows]
      yy <- design$y[rows] - wo$o[rows]
      ry <- c(ry, stats::lm.wfit(Z, yy, w = wj)$residuals)
      rX <- rbind(rX, matrix(
        stats::lm.wfit(Z, X_c[rows, , drop = FALSE], w = wj)$residuals,
        ncol = p_alpha
      ))
      ww <- c(ww, wj)
    }
    if (!length(ry)) return(0)
    fit <- stats::lm.wfit(as.matrix(rX), ry, w = ww)
    return(sum(ww * fit$residuals^2))
  }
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

.lmm_pooled_sigma2_prepare <- function(design, pfamily_list, shape, rate,
                                       commonef_prior = NULL) {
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
  ## Common effects (design$X_common): prior list(mu, Sigma), or NULL.
  mpl$commonef.prior <- commonef_prior
  pre <- list(
    design = design,
    mpl = mpl,
    Psi = as.matrix(mpl$group.Sigma),
    re_names = re_names,
    group_levels = group_levels,
    J = length(group_levels),
    p_re = length(re_names),
    ## Count for sigma^2's shape: n (precision weights, the mixed-model
    ## default, as in lmer()) or sum(w) (frequency weights). Read from the
    ## design when it records a weight_type.
    n_obs = .glmbayes_n_eff(
      .lmm_pooled_weights_offset(design)$w, length(design$y),
      if (is.null(design$weight_type)) "precision" else design$weight_type
    ),
    shape = as.numeric(shape)[1L],
    rate = as.numeric(rate)[1L]
  )
  pre$rss_min <- .lmm_pooled_sigma2_rss_min(design)
  if (!is.finite(pre$rss_min) || pre$rss_min < 0) pre$rss_min <- 0
  pre
}

## Stacked phi1d statistics for the pooled sigma^2 marginal
##
## Integrating the population coefficients out of
## beta_j = W_j gamma + u_j, u_j ~ N(0, Psi), gamma_k ~ N(mu_k, Sigma_k)
## gives the stacked group coefficients beta = (beta_1, ..., beta_J) the
## prior N(m, S) with m_{jk} = W_k[j, ] mu_k and
## S = I_J (x) Psi + sum_k H_k Sigma_k H_k', where H_k puts W_k[j, ] in the
## row of beta_{jk}. S does not involve sigma^2, and the data satisfy
## y - offset ~ N(blockdiag(D_j) beta, sigma^2 W^{-1}). That is exactly the
## single-level independent Normal-Gamma problem solved by phi1d, so the
## sigma^2 marginal and its proven envelope (Core-05) carry over. The
## statistics are built group by group; the stacked design is never formed.
## Coefficients are index (j, k) -> (j - 1) * q + k; common effects alpha
## (design$X_common), when present, follow at J * q + 1, ..., J * q + p_alpha
## with their own independent dNormal() prior.
##
## The shape count N is pre$n_obs: n under precision weights (as in lmer():
## observation i has variance sigma^2 / w_i), sum(w) under frequency weights.
.lmm_pooled_phi1d_stats <- function(pre) {
  design <- pre$design
  re <- pre$re_names
  q <- length(re)
  gl <- pre$group_levels
  J <- length(gl)
  Jq <- J * q
  idx <- function(j) (j - 1L) * q + seq_len(q)

  wo <- .lmm_pooled_weights_offset(design)
  D <- as.matrix(design$D)
  if (!is.null(colnames(D)) && all(re %in% colnames(D))) D <- D[, re, drop = FALSE]
  Psi <- as.matrix(pre$Psi)
  if (!is.null(rownames(Psi)) && all(re %in% rownames(Psi))) Psi <- Psi[re, re, drop = FALSE]

  W_k <- lapply(re, function(k) {
    Wk <- as.matrix(design$W[[k]])
    if (!is.null(rownames(Wk)) && all(gl %in% rownames(Wk))) Wk <- Wk[gl, , drop = FALSE]
    Wk
  })
  names(W_k) <- re

  m <- numeric(Jq)
  S <- kronecker(diag(J), Psi)
  for (kk in seq_len(q)) {
    k <- re[kk]
    pl <- pre$mpl$pop.prior_list[[k]]
    ik <- (seq_len(J) - 1L) * q + kk
    m[ik] <- as.vector(W_k[[k]] %*% as.numeric(pl$mu))
    S[ik, ik] <- S[ik, ik] + W_k[[k]] %*% as.matrix(pl$Sigma) %*% t(W_k[[k]])
  }
  S <- 0.5 * (S + t(S))

  ## Common effects alpha ~ N(mu_alpha, Sigma_alpha), independent of the
  ## group coefficients a priori: the stacked vector becomes
  ## (beta_1, ..., beta_J, alpha) and the design [blockdiag(D_j) | X_common].
  X_c <- design$X_common
  p_alpha <- if (is.null(X_c)) 0L else NCOL(X_c)
  dim_all <- Jq + p_alpha
  ia <- Jq + seq_len(p_alpha)
  if (p_alpha > 0L) {
    X_c <- as.matrix(X_c)
    cp <- pre$mpl$commonef.prior
    m <- c(m, as.numeric(cp$mu))
    S_all <- matrix(0, dim_all, dim_all)
    S_all[seq_len(Jq), seq_len(Jq)] <- S
    S_all[ia, ia] <- as.matrix(cp$Sigma)
    S <- 0.5 * (S_all + t(S_all))
  }

  A <- matrix(0, dim_all, dim_all)
  xtwr0 <- numeric(dim_all)
  g_chr <- as.character(design$group)
  r_all <- design$y - wo$o
  for (j in seq_len(J)) {
    rows <- which(g_chr == gl[j])
    if (!length(rows)) next
    ij <- idx(j)
    Dj <- D[rows, , drop = FALSE]
    wj <- wo$w[rows]
    A[ij, ij] <- crossprod(Dj, wj * Dj)
    rj0 <- r_all[rows] - as.vector(Dj %*% m[ij])
    if (p_alpha > 0L) {
      Xj <- X_c[rows, , drop = FALSE]
      rj0 <- rj0 - as.vector(Xj %*% m[ia])
      A[ij, ia] <- crossprod(Dj, wj * Xj)
      A[ia, ij] <- t(A[ij, ia])
      A[ia, ia] <- A[ia, ia] + crossprod(Xj, wj * Xj)
      xtwr0[ia] <- xtwr0[ia] + as.vector(crossprod(Xj, wj * rj0))
    }
    xtwr0[ij] <- as.vector(crossprod(Dj, wj * rj0))
  }

  R0 <- pre$rss_min
  if (R0 < 1e-10 * sum(wo$w * r_all^2)) R0 <- 0

  list(A = A, xtwr0 = xtwr0, R0 = R0, N = pre$n_obs, mu = m, Sigma = S,
       J = J, q = q, p_alpha = p_alpha)
}

#' phi1d problem for the pooled sigma^2 marginal (no truncation window).
#' @noRd
.lmm_pooled_phi1d_prepare <- function(pre) {
  st <- .lmm_pooled_phi1d_stats(pre)
  floor_msg <- function(shape_floor, shape, N, rank) {
    sprintf(paste0(
      "pooled sigma^2: need shape + (n - r)/2 > 0, where n = %g ",
      "observations (effective count) and r = %d is the rank of the stacked ",
      "group design (%d groups x %d group effects, plus %d common effects); ",
      "got %.4g (shape = %.4g). ",
      "Use a larger prior shape or more observations per group."),
      N, rank, st$J, st$q, st$p_alpha, shape_floor, shape)
  }
  .ing_phi1d_prepare_stats(
    A = st$A, xtwr0 = st$xtwr0, R0 = st$R0, N = st$N,
    mu = st$mu, Sigma = st$Sigma, shape = pre$shape, rate = pre$rate,
    disp_lower = NULL, disp_upper = NULL, floor_msg = floor_msg
  )
}

#' IID draws of pooled sigma^2 on (0, Inf) from its exact marginal.
#'
#' Uses the phi1d precision envelope (Core-05) on the stacked problem built
#' by .lmm_pooled_phi1d_stats(). Only sigma^2 is drawn here; the caller
#' draws (gamma, beta) given each sigma^2 with the fixed-dispersion sampler.
#' @noRd
.lmm_pooled_sigma2_sample <- function(n, pre, progbar = FALSE, verbose = FALSE) {
  n <- as.integer(n)[1L]
  pp <- .lmm_pooled_phi1d_prepare(pre)
  if (isTRUE(verbose)) {
    message(sprintf(
      "pooled sigma^2: building phi1d precision envelope (n = %g, stacked dimension = %d, rank = %d)",
      pp$N, pp$p, pp$rank
    ))
  }
  env <- .ing_phi1d_envelope(pp, eps = 0.05)
  if (isTRUE(verbose)) {
    message(sprintf(
      "pooled sigma^2: envelope ready: %d cells, rejection rate <= %.3e",
      env$cells, 1 - env$accept_bound
    ))
  }
  out <- .ing_phi1d_draw(
    n, pp, env, progbar = isTRUE(progbar) && n > 1L, draw_coef = FALSE,
    label = "pooled sigma^2"
  )
  ## Mode of the marginal posterior density of sigma^2 itself. On
  ## psi = log(1/sigma^2), log p(sigma^2 | y) = ell(psi) + psi + const, so the
  ## mode solves ell'(psi) = -1; ell is concave and ell'(psihat) = 0, so the
  ## root lies above psihat.
  fp <- function(t) pp$eval(t)$ellp + 1
  hi <- env$psihat + 1
  for (it in seq_len(60L)) {
    if (fp(hi) < 0) break
    hi <- hi + 1
  }
  psi_m <- stats::uniroot(fp, c(env$psihat, hi), tol = 1e-10)$root
  list(
    dispersion = out$dispersion,
    iters = out$iters,
    ## sigma^2 at the mode of the log-precision (= log sigma^2) marginal;
    ## used as the plug-in for the coefficient modes
    sigma2_mode = exp(-env$psihat),
    ## mode of the marginal posterior density of sigma^2 (reported as
    ## Post.Mode in summaries)
    sigma2_post_mode = exp(-psi_m),
    envelope = env,
    proposals = out$proposals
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
    offset = inp$offset,
    weight_type = if (is.null(inp$weight_type)) "precision" else inp$weight_type,
    X_common = inp$X_common
  )
  pre <- .lmm_pooled_sigma2_prepare(
    design, pfamily_list, ing_prior_list$shape, ing_prior_list$rate,
    commonef_prior = inp$commonef_prior
  )
  p_alpha <- if (is.null(inp$X_common)) 0L else ncol(inp$X_common)

  if (isTRUE(verbose)) {
    message(engine_label, ": drawing pooled sigma^2 from its exact marginal (phi1d), then ",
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
  commonef_draws <- if (p_alpha > 0L) {
    matrix(NA_real_, nrow = n, ncol = p_alpha,
           dimnames = list(NULL, colnames(inp$X_common)))
  } else {
    NULL
  }
  tau2 <- vapply(re_names, function(k) {
    as.numeric(pre$mpl$pop.prior_list[[k]]$dispersion)
  }, numeric(1L))

  for (i in seq_len(n)) {
    one <- .rLMMNormal_draw_given_sigma2(design, pre$mpl, sigma_draw$dispersion[i])
    for (k in re_names) {
      fixef_draws[[k]][i, ] <- one$fixef[[k]]
    }
    b_arr[, , i] <- one$b
    if (p_alpha > 0L) commonef_draws[i, ] <- one$commonef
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
  staged[["group.dispersion.mode"]] <- sigma_draw$sigma2_post_mode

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
    pfamily_list = if (p_alpha > 0L) {
      c(pfamily_list, list(.commonef = inp$commonef_pfamily))
    } else {
      pfamily_list
    },
    dispprior_list = ing_prior_list,
    family = gaussian(),
    groupef.mode = mode_factor$b_mean,
    commonef = commonef_draws,
    commonef.mode = mode_factor$commonef_mean,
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
