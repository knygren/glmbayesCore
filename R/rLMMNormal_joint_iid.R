#' Exact iid draws from the two-block Gaussian posterior (no Gibbs sweeps)
#'
#' @description
#' Exact iid simulation for the known-variance Gaussian LMM, restricted to
#' \code{family = gaussian()} with fixed (known) observation dispersion and every population
#' component \code{\link[glmbayesCore]{dNormal}} (known/fixed variance
#' components) -- the "known \eqn{\tau^2_k}" route documented in
#' \code{vignette("Core-28-S01", package = "glmbayesCore")}. Under these conditions the
#' joint posterior over \eqn{(\gamma, b_1, ..., b_J)} is \emph{exactly}
#' multivariate normal (see \code{\link{lmerb_posterior_mean}} Details), so
#' every stored draw is generated directly from that Gaussian -- no
#' block-conditional Gibbs sweeps, no burn-in, and no residual
#' autocorrelation between draws.
#' Not exported: call via \code{glmbayesCore:::rLMMNormal_joint_iid()}.
#' Production callers should use
#' \code{\link{rLMMNormal_reg_known_vcov_iid}} (or
#' \code{\link{rLMMNormal_reg_known_vcov}} with \code{sim_method = "DEFAULT"}).
#'
#' @details
#' \code{.lmerb_posterior_normal_system()} builds the posterior
#' precision \code{M} of the stacked Block~2 hyperparameter vector
#' \code{gamma_full} and, per group \eqn{j}, the conditional precision
#' \code{post_P_j} of \eqn{b_j \mid \gamma} (both independent of
#' \code{gamma}). \code{.lmerb_posterior_system_cholesky()}
#' Cholesky-factors \code{M} and every \code{post_P_j} \emph{once}
#' (verifying \code{M} is numerically symmetric first -- see that
#' function's Details for when this can fail); each of the \code{n}
#' replicates then costs one small triangular solve for \code{gamma_full}
#' plus one per group for \code{b_j} -- no iteration, tolerance, or
#' non-convergence is possible.
#'
#' @param n Number of iid draws (integer, at least 1).
#' @param y,x,group,x_hyper,pfamily_list
#'   Response, level-1 design, grouping factor, level-2 designs, and
#'   population priors. Every \code{pfamily_list} component must be
#'   \code{dNormal()}. \code{x} must have unique, non-empty
#'   \code{colnames(x)} and \code{group} must be a factor (there are no
#'   separate \code{groupef.names}/\code{group_levels} arguments). The
#'   grouping-column name (\code{group_name}) is resolved from
#'   \code{attr(group, "group_name")} if set, otherwise from \code{group}'s
#'   own variable name via \code{substitute()}.
#' @param prior_list_block1 Block~1 prior: a fixed \code{dispersion} (a
#'   single positive scalar, or a numeric vector of length
#'   \code{length(group_levels)} giving one fixed, known dispersion per
#'   group). Random (\code{dIndependent_Normal_Gamma}) measurement
#'   dispersion is not supported. The Block~1 random-effect prior precision
#'   (formerly a separate \code{P}/\code{Sigma} field) is always derived
#'   internally from \code{pfamily_list}; \code{prior_list_block1} must not
#'   contain \code{P} or \code{Sigma}.
#' @param progbar Show a text progress bar while drawing.
#' @param verbose Currently unused; accepted so callers can pass the same
#'   flag they pass to \code{\link{rLMMNormal_reg_known_vcov}}.
#' @param offset,weights Optional offset and prior weights, one per
#'   observation, as in \code{lmer()}: observation \eqn{i} has variance
#'   \eqn{\sigma^2 / w_i}, and the offset is subtracted from the response.
#'   \code{NULL} (default) means no offset and unit weights.
#' @param x_common Optional common-effects design: one row per observation,
#'   columns whose coefficients \eqn{\alpha} are shared by every group
#'   (\code{design$X_common} of \code{\link{model_setup}}). Their prior is the
#'   \code{.commonef} element of \code{pfamily_list}, a \code{dNormal()}.
#'   \eqn{\alpha} is drawn jointly with \eqn{\gamma}. \code{NULL} (default)
#'   means none.
#' @return Object of class \code{"rLMMNormal_joint_iid"}, a list with
#'   components \code{fixef_draws}, \code{coefficients}, \code{fixef_last},
#'   \code{b_last}, \code{mu_all_last}, \code{dispersion_fixef_draws},
#'   \code{iters_fixef_draws}, \code{pfamily_list}, \code{family}, \code{n},
#'   \code{m_convergence} (always \code{1L}), \code{sampling},
#'   \code{fixef_start}, \code{groupef.names}, \code{group_levels},
#'   \code{group_name}, \code{call}, plus \code{fixef_mean} -- the exact
#'   posterior mean that every draw is centered on (what
#'   \code{\link{lmerb_posterior_mean}} would return as \code{fixef}) -- and
#'   \code{b_mean} (\code{J x p_re}, dimnamed by \code{group_levels}/
#'   \code{re_names}) -- the exact posterior mean of \eqn{\beta_j}, the
#'   group-\eqn{b_j} analogue of \code{fixef_mean}. Unlike \code{b_last}
#'   (the random effects from the final stored draw only), \code{b_mean} is
#'   a stable point estimate: it is computed once, directly from
#'   \code{fixef_mean}, with no Monte Carlo noise. With common effects, also
#'   \code{commonef_draws} (\code{n x p_alpha}) and \code{commonef_mean}.
#' @seealso \code{\link{lmerb_posterior_mean}},
#'   \code{\link{lmerb_posterior_covariance}},
#'   \code{\link{rLMMNormal_reg_known_vcov}}.
#'
#'   Vignette: \code{vignette("Core-28-S01", package = "glmbayesCore")}.
#' @keywords internal
rLMMNormal_joint_iid <- function(
    n,
    y,
    x,
    group,
    x_hyper,
    prior_list_block1,
    pfamily_list,
    progbar       = TRUE,
    verbose       = FALSE,
    offset        = NULL,
    weights       = NULL,
    x_common      = NULL
) {
  cl <- match.call()

  group_name <- .lmebayes_resolve_group_name(
    group, substitute(group), fn_name = "rLMMNormal_joint_iid"
  )

  n <- as.integer(n[1L])
  if (n < 1L) {
    stop("'n' must be at least 1.", call. = FALSE)
  }

  y <- as.vector(y)
  x <- as.matrix(x)
  l2 <- nrow(x)
  if (length(y) != l2) {
    stop("length(y) must equal nrow(x).", call. = FALSE)
  }

  re_names <- colnames(x)
  if (is.null(re_names) || length(re_names) != ncol(x) || anyNA(re_names) ||
      any(!nzchar(re_names)) || anyDuplicated(re_names)) {
    stop(
      "'x' must have unique, non-empty column names (colnames(x)); ",
      "there is no 'groupef.names' argument to override this.",
      call. = FALSE
    )
  }
  p_re <- length(re_names)

  if (!is.factor(group)) {
    stop(
      "'group' must be a factor (wrap with factor(group, levels = ...) ",
      "to control level order or supply a fixed superset of levels); ",
      "there is no 'group_levels' argument to override this.",
      call. = FALSE
    )
  }
  group_levels <- levels(group)
  if (length(group_levels) < 1L) {
    stop("'group' must have at least one level.", call. = FALSE)
  }
  J <- length(group_levels)

  if (!is.list(x_hyper) || is.data.frame(x_hyper)) {
    stop("'x_hyper' must be a list of design matrices.", call. = FALSE)
  }
  if (length(x_hyper) != length(re_names)) {
    stop(
      "length(x_hyper) must equal ncol(x) = ", length(re_names), ".",
      call. = FALSE
    )
  }
  if (!setequal(names(x_hyper), re_names)) {
    stop(
      "names(x_hyper) must match colnames(x): ",
      paste(re_names, collapse = ", "), ".", call. = FALSE
    )
  }
  x_hyper <- x_hyper[re_names]
  x_hyper <- lapply(x_hyper, as.matrix)

  ## Common effects: X_common and the .commonef prior, kept apart from the
  ## group-effect priors.
  ce <- .rLMM_split_commonef(pfamily_list, x_common, l2, "rLMMNormal_joint_iid")
  pfamily_list <- ce$pfamily_list

  pfamily_list <- .two_block_validate_pfamily_list(
    pfamily_list, re_names,
    J = J
  )
  pf_summary <- .two_block_summarize_pfamily_list(pfamily_list)
  if (!pf_summary$all_dNormal) {
    stop(
      "rLMMNormal_joint_iid(): all Block~2 components must be dNormal() ",
      "(known/fixed variance components). ",
      "Estimated between-group variances are not supported yet.",
      call. = FALSE
    )
  }

  if (!is.null(prior_list_block1$P) || !is.null(prior_list_block1$Sigma)) {
    stop(
      "'prior_list_block1' must not contain 'P'/'Sigma'; the Block~1 ",
      "random-effect prior precision is derived internally from ",
      "'pfamily_list'.",
      call. = FALSE
    )
  }
  prior_list_block1$P <- .rLMM_P_from_pfamily_list(pfamily_list, re_names)

  .two_block_validate_block1_prior(prior_list_block1, family = gaussian())

  if (!is.null(weights)) {
    weights <- as.numeric(weights)
    if (length(weights) == 1L) weights <- rep(weights, l2)
    if (length(weights) != l2 || anyNA(weights) || any(weights < 0)) {
      stop("'weights' must be NULL, a scalar, or a non-negative vector of ",
           "length nrow(x).", call. = FALSE)
    }
  }
  if (!is.null(offset)) {
    offset <- as.numeric(offset)
    if (length(offset) == 1L) offset <- rep(offset, l2)
    if (length(offset) != l2 || anyNA(offset)) {
      stop("'offset' must be NULL, a scalar, or a vector of length nrow(x).",
           call. = FALSE)
    }
  }

  design <- list(
    y             = y,
    D             = x,
    group         = factor(group, levels = group_levels),
    W             = x_hyper,
    groupef.names = re_names,
    group_name    = group_name,
    weights       = weights,
    offset        = offset,
    X_common      = ce$X_common
  )

  measurement_prior_list <- .two_block_measurement_prior_list(
    prior_list_block1 = prior_list_block1,
    pfamily_list      = pfamily_list,
    re_names          = re_names,
    x_hyper           = x_hyper,
    family            = gaussian()
  )
  measurement_prior_list$commonef.prior <- ce$prior

  ## Dispersion is fixed on this route, so the Gaussian system and its
  ## Cholesky factors are built once. The pooled dGamma() route rebuilds
  ## the same system at each accepted sigma^2.
  factored <- .rLMMNormal_factor_system(design, measurement_prior_list)
  system <- factored$system
  fixef_mean <- factored$fixef_mean
  b_mean <- factored$b_mean

  tau2 <- vapply(re_names, function(k) {
    as.numeric(measurement_prior_list$pop.prior_list[[k]]$dispersion)
  }, numeric(1L))

  fixef_draws <- stats::setNames(
    lapply(re_names, function(k) {
      matrix(
        NA_real_, nrow = n, ncol = length(fixef_mean[[k]]),
        dimnames = list(NULL, names(fixef_mean[[k]]))
      )
    }),
    re_names
  )
  b_arr <- array(NA_real_, dim = c(J, p_re, n))
  commonef_draws <- if (ce$p > 0L) {
    matrix(NA_real_, nrow = n, ncol = ce$p,
           dimnames = list(NULL, colnames(ce$X_common)))
  } else {
    NULL
  }

  if (isTRUE(progbar) && n > 1L) {
    pb <- utils::txtProgressBar(min = 0, max = n, style = 3)
    on.exit(close(pb), add = TRUE)
  }

  fixef_i  <- fixef_mean
  mu_all_i <- NULL
  for (i in seq_len(n)) {
    one <- .rLMMNormal_draw_from_factor(design, factored)
    fixef_i <- one$fixef
    mu_all_i <- one$mu_all
    for (k in re_names) {
      fixef_draws[[k]][i, ] <- fixef_i[[k]]
    }
    b_arr[, , i] <- one$b
    if (ce$p > 0L) commonef_draws[i, ] <- one$commonef

    if (isTRUE(progbar) && n > 1L) utils::setTxtProgressBar(pb, i)
  }

  fixef_last <- fixef_i
  b_last <- matrix(
    b_arr[, , n], nrow = J, ncol = p_re,
    dimnames = list(group_levels, re_names)
  )
  mu_all_last <- mu_all_i
  dimnames(mu_all_last) <- list(re_names, group_levels)

  dispersion_fixef_draws <- matrix(
    tau2, nrow = n, ncol = p_re, byrow = TRUE,
    dimnames = list(NULL, re_names)
  )
  iters_fixef_draws <- matrix(
    1L, nrow = n, ncol = p_re,
    dimnames = list(NULL, re_names)
  )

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

  out <- structure(
    list(
      fixef_draws            = fixef_draws,
      coefficients           = coefficients,
      fixef_last             = fixef_last,
      fixef_mean             = fixef_mean,
      b_last                 = b_last,
      b_mean                 = b_mean,
      mu_all_last            = mu_all_last,
      dispersion_fixef_draws = dispersion_fixef_draws,
      iters_fixef_draws      = iters_fixef_draws,
      pfamily_list           = pfamily_list,
      family                 = gaussian(),
      n                      = n,
      m_convergence          = 1L,
      sampling               = "replicate",
      fixef_start            = fixef_mean,
      groupef.names          = re_names,
      group_levels           = group_levels,
      group_name             = group_name,
      call                   = cl
    ),
    class = c("rLMMNormal_joint_iid", "list")
  )
  if (ce$p > 0L) {
    out$commonef_draws <- commonef_draws
    out$commonef_mean <- factored$commonef_mean
    out$pfamily_list <- c(pfamily_list, list(.commonef = ce$pfamily))
  }
  out
}

#' Factor the known-dispersion Gaussian posterior for one or more draws
#'
#' Builds \code{.lmerb_posterior_normal_system()} and its Cholesky factors
#' at the dispersion stored on \code{measurement_prior_list}, then records
#' the exact posterior means of \eqn{\gamma} and \eqn{\beta_j}.
#' @noRd
.rLMMNormal_factor_system <- function(design, measurement_prior_list) {
  system <- .lmerb_posterior_normal_system(design, measurement_prior_list)
  chol_sys <- .lmerb_posterior_system_cholesky(system)
  re_names <- system$re_names
  group_levels <- system$group_levels

  ## theta = (gamma_full, alpha); alpha is empty without common effects.
  gamma_mean <- as.vector(solve(system$M, system$v))
  parts <- .lmerb_split_theta(system, design, gamma_mean)
  fixef_mean <- parts$fixef

  mu_all_mean <- as.matrix(
    build_mu_all(design, fixef_mean, group_levels = group_levels)$mu_all
  )
  b_mean <- matrix(
    NA_real_, nrow = system$J, ncol = system$p_re,
    dimnames = list(group_levels, re_names)
  )
  for (jj in seq_len(system$J)) {
    lev <- group_levels[jj]
    mu_j <- mu_all_mean[, jj]
    post_v_j <- .lmerb_post_v_j(system, lev, mu_j, parts$alpha)
    b_mean[jj, ] <- as.numeric(solve(system$post_P_j_list[[lev]], post_v_j))
  }

  list(
    system = system,
    chol_sys = chol_sys,
    gamma_mean = gamma_mean,
    fixef_mean = fixef_mean,
    commonef_mean = parts$alpha,
    b_mean = b_mean
  )
}

#' One exact Gaussian draw of gamma, the common effects and the group coefficients
#'
#' Uses a system already factored by \code{.rLMMNormal_factor_system()}:
#' theta = (gamma, alpha) from its Gaussian, then each beta_j given theta.
#' @noRd
.rLMMNormal_draw_from_factor <- function(design, factored) {
  system <- factored$system
  chol_sys <- factored$chol_sys
  re_names <- system$re_names
  group_levels <- system$group_levels
  p_re <- system$p_re

  z_theta <- stats::rnorm(nrow(chol_sys$R_M))
  theta <- factored$gamma_mean + backsolve(chol_sys$R_M, z_theta)
  parts <- .lmerb_split_theta(system, design, theta)
  fixef <- parts$fixef

  mu_all <- as.matrix(
    build_mu_all(design, fixef, group_levels = group_levels)$mu_all
  )
  b <- matrix(
    NA_real_, nrow = system$J, ncol = p_re,
    dimnames = list(group_levels, re_names)
  )
  for (jj in seq_len(system$J)) {
    lev <- group_levels[jj]
    mu_j <- mu_all[, jj]
    post_v_j <- .lmerb_post_v_j(system, lev, mu_j, parts$alpha)
    mean_j <- solve(system$post_P_j_list[[lev]], post_v_j)
    z_j <- stats::rnorm(p_re)
    b[jj, ] <- as.numeric(mean_j) + backsolve(chol_sys$R_j_list[[lev]], z_j)
  }

  list(fixef = fixef, commonef = parts$alpha, b = b, mu_all = mu_all)
}

#' Rebuild the Gaussian system at one residual variance and draw once
#'
#' The known-dispersion system depends on \code{sigma2}, so each accepted
#' pooled-dispersion draw needs its own factorization.
#' @noRd
.rLMMNormal_draw_given_sigma2 <- function(design, measurement_prior_list, sigma2) {
  mpl <- measurement_prior_list
  mpl$group.dispersion <- as.numeric(sigma2)[1L]
  factored <- .rLMMNormal_factor_system(design, mpl)
  one <- .rLMMNormal_draw_from_factor(design, factored)
  one$factored <- factored
  one
}
