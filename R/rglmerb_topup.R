#' Top up an rglmerb fit with further draws
#'
#' Draws further chains for a fitted \code{\link{rglmerb}} model without
#' repeating its setup: the ICM posterior mode, the rate and ridge bounds,
#' the Monte Carlo sweep certificate and the timing run are taken from
#' \code{fit}. The new chains start from the same certified start, run the
#' same number of sweeps at the same ridge weight \code{rwt}, and so target
#' the same distribution as the draws in \code{fit}. Pool the two with
#' \code{\link{rglmerb_combine}}.
#'
#' Supply either \code{n} or \code{target_ess}. With \code{target_ess},
#' \code{n} is the smallest number of further draws for which the ESS of the
#' ridge importance weights of the pooled draws reaches \code{target_ess}
#' with probability at least \code{prob}. The distribution of that ESS
#' comes from the weights of \code{fit} alone, by the delta method; it
#' allows for the Monte Carlo error in the mean and variance of the weights
#' estimated from \code{fit}.
#'
#' @param fit An \code{rglmerb} fit with ridge importance weights (a
#'   non-Gaussian family with \code{dNormal} population priors).
#' @param n Number of further draws, or \code{NULL} when \code{target_ess}
#'   is given.
#' @param target_ess Target ESS of the pooled draws (\code{fit} plus the
#'   top-up), or \code{NULL} when \code{n} is given.
#' @param prob Probability that the pooled ESS reaches \code{target_ess}.
#' @param progbar Show progress bars and the planning messages.
#' @return An object of class \code{"rglmerb"} with the same components as
#'   \code{fit}, holding only the \code{n} new draws: \code{popef},
#'   \code{groupef} and the other per-draw components, \code{n},
#'   \code{popef.means} and \code{ridge_weights} refer to the new draws. The
#'   modes, \code{m_convergence}, \code{convergence} (except its
#'   \code{timing}), \code{pilot}, \code{rwt}, \code{prior}, \code{design}
#'   and \code{family} are those of \code{fit}, and \code{call} is the call
#'   to \code{rglmerb_topup()}. \code{NULL}, with a message, when
#'   \code{fit} already reaches \code{target_ess}.
#' @seealso \code{\link{rglmerb}}, \code{\link{rglmerb_combine}}
#' @noRd
rglmerb_topup <- function(fit, n = NULL, target_ess = NULL, prob = 0.95,
                          progbar = TRUE) {
  cl <- match.call()
  if (!inherits(fit, "rglmerb")) {
    stop("'fit' must be an rglmerb fit.", call. = FALSE)
  }
  n <- .lmebayes_topup_n(fit, n, target_ess, prob)
  if (n == 0L) {
    message(sprintf("'fit' already reaches an ESS of %g; no top-up drawn.",
                    target_ess))
    return(invisible(NULL))
  }
  .lmebayes_rglmerb_topup_run(
    fit, n,
    design          = fit$design,
    cl              = cl,
    progbar         = progbar,
    offset          = fit$offset,
    weights         = fit$prior.weights,
    offset_missing  = is.null(fit$offset),
    weights_missing = is.null(fit$prior.weights)
  )
}

#' Top-up draws in the form of an rglmerb fit
#'
#' Runs the main stage from the plan of \code{fit} and finishes the result
#' as \code{rglmerb()} does. Used by \code{rglmerb_topup()} and by
#' \code{lmebayes::glmerb_topup()}, which passes the \code{model_setup} of a
#' \code{glmerb} fit as \code{design}.
#' @return Object of class \code{"rglmerb"} for the new draws.
#' @noRd
.lmebayes_rglmerb_topup_run <- function(fit, n, design, cl, progbar = TRUE,
                                        offset = NULL, weights = 1,
                                        offset_missing = TRUE,
                                        weights_missing = TRUE,
                                        report_ridge = TRUE) {
  out <- .lmebayes_run_glmm_topup(
    fit, n,
    design          = design,
    progbar         = progbar,
    offset          = offset,
    weights         = weights,
    offset_missing  = offset_missing,
    weights_missing = weights_missing,
    report_ridge    = report_ridge
  )
  out <- .lmebayes_add_popef_summaries(out)
  out$call        <- cl
  out$convergence <- out$convergence_info
  out$prior       <- fit$prior
  out$Prior       <- fit$Prior
  out$design      <- design
  out$family      <- fit$family
  class(out) <- c("rglmerb", "list")
  out
}

#' Automatic top-up at the end of rglmerb()
#'
#' With \code{topup} and \code{newton} on and ridge importance weights from a
#' \code{dNormal} fit, draws the smallest top-up for which the pooled ESS
#' reaches \code{n} with probability 0.95 and pools it with \code{out}.
#' Returns \code{out} unchanged otherwise, or when the main run already
#' reaches \code{n} or the weights cannot size a top-up.
#' @return The \code{rglmerb} fit, pooled when a top-up ran.
#' @noRd
.lmebayes_rglmerb_auto_topup <- function(out, n, design, cl, mc_args, topup,
                                         verbose = TRUE, progbar = FALSE,
                                         offset = NULL, weights = 1,
                                         offset_missing = TRUE,
                                         weights_missing = TRUE) {
  if (!isTRUE(topup) || !isTRUE(mc_args$newton) ||
      is.null(out$ridge_weights) || isTRUE(out$prior$any_non_normal)) {
    return(out)
  }
  prob <- 0.95
  talk <- isTRUE(verbose) || isTRUE(progbar)
  ess_main <- out$ridge_weights$ess
  n2 <- tryCatch(
    .lmebayes_topup_n(out, NULL, n, prob),
    error = function(e) {
      if (talk) message("[topup] skipped: ", conditionMessage(e))
      0L
    }
  )
  if (n2 == 0L) {
    return(out)
  }
  if (talk) {
    message(sprintf(paste0("[topup] main run ESS %.1f of %d; adding %d ",
                           "draws for P(ESS >= %d) >= %.0f%%"),
                    ess_main, n, n2, n, 100 * prob))
  }
  ## Show the top-up bar under the same rule as the main stage
  ## (progbar || verbose), so a verbose run does not go silent here.
  top <- .lmebayes_rglmerb_topup_run(
    out, n2,
    design          = design,
    cl              = cl,
    progbar         = talk,
    offset          = offset,
    weights         = weights,
    offset_missing  = offset_missing,
    weights_missing = weights_missing,
    report_ridge    = FALSE
  )
  pooled <- .lmebayes_combine_draws(list(out, top))
  pooled$n <- as.integer(nrow(as.matrix(pooled$popef[[1L]])))
  pooled$call <- cl
  rec <- list(n_main = as.integer(n), n_topup = as.integer(n2),
              target_ess = n, prob = prob, ess_main = ess_main,
              ess_pooled = pooled$ridge_weights$ess)
  pooled$convergence_info$topup <- rec
  pooled$convergence$topup <- rec
  .rGLMM_report_ridge_distance(pooled$ridge_weights, pooled$rwt, show = talk)
  class(pooled) <- class(out)
  pooled
}

#' Run the main stage of a GLMM top-up from the plan of a fit
#'
#' Builds the engine inputs as \code{rglmerb()} does for the
#' known-variance GLMM route and calls the pipeline with the plan of
#' \code{fit}, bypassing the exported matrix-level driver.
#' @param fit An \code{rglmerb} or \code{glmerb} fit.
#' @param n Number of new draws.
#' @param design The \code{model_setup} design of \code{fit}.
#' @return The engine result (class \code{"rGLMM_reg_known_vcov"}) for the
#'   new draws.
#' @noRd
.lmebayes_run_glmm_topup <- function(fit, n, design, progbar = TRUE,
                                     offset = NULL, weights = 1,
                                     offset_missing = TRUE,
                                     weights_missing = TRUE,
                                     report_ridge = TRUE) {
  plan <- .rGLMM_plan_from_fit(fit)
  plan$report_ridge <- report_ridge
  cv <- plan$convergence_info
  first <- function(...) Find(Negate(is.null), list(...))
  mc_args <- .lmebayes_validate_mc_args(
    gradient      = isTRUE(fit$gradient),
    newton        = isTRUE(fit$newton),
    mc_alpha      = if (is.null(fit$mc_alpha)) 0.05 else fit$mc_alpha,
    mc_target_pct = fit$mc_target_pct
  )
  args <- .lmebayes_matrix_args_glmm(
    n               = n,
    design          = design,
    prior           = fit$prior,
    family          = fit$family,
    gap_tol         = first(fit$gap_tol, cv$gap_tol, 0.0196),
    tv_tol          = first(cv$tv_tol, 0.01),
    mode_gap_max    = first(fit$mode_gap_max, cv$mode_gap_max, 1.0),
    verbose         = FALSE,
    progbar         = progbar,
    collect_block1  = TRUE,
    offset          = offset,
    weights         = weights,
    offset_missing  = offset_missing,
    weights_missing = weights_missing,
    rwt             = plan$rwt,
    mc_args         = mc_args
  )
  inp <- .rGLMM_validate_matrix_inputs(
    n              = args$n,
    y              = args$y,
    D              = args$D,
    group          = args$group,
    W              = args$W,
    tv_tol         = args$tv_tol,
    group_name     = design$group_name,
    family         = args$family,
    mode_gap_max   = args$mode_gap_max,
    gap_tol        = args$gap_tol,
    pfamily_list   = args$pfamily_list,
    dispprior_list = args$dispprior_list,
    rwt            = plan$rwt,
    mc_args        = mc_args
  )
  inp$offset  <- args$offset
  inp$weights <- args$weights
  inp$plan    <- plan
  out <- .rGLMM_reg_run(
    inp              = inp,
    icm_tol          = 1e-6,
    icm_maxit        = 200L,
    mode_gap_max     = args$mode_gap_max,
    verbose          = FALSE,
    progbar          = progbar,
    stage_verbose    = FALSE,
    rate_calibration = NULL,
    collect_block1   = TRUE,
    engine_label     = "rGLMM_reg_known_vcov",
    result_class     = "rGLMM_reg_known_vcov",
    cl               = match.call()
  )
  .lmebayes_attach_group_dispersion(out, list(mode = "none"))
}

#' Number of top-up draws
#'
#' With \code{target_ess}, the smallest \eqn{n_2} with
#' \eqn{E[f] - z_p \sqrt{\mathrm{Var}(f)} \ge} \code{target_ess}, where
#' \eqn{f = (S_1 + S_2)^2 / (Q_1 + Q_2)} is the ESS of the pooled ridge
#' weights, \eqn{S = \sum w} and \eqn{Q = \sum w^2}. \eqn{S_1, Q_1} are fixed
#' by \code{fit}; \eqn{S_2, Q_2} are sums of \eqn{n_2} draws with the mean and
#' covariance of \eqn{(w, w^2)} estimated from \code{fit}. The factor
#' \eqn{n_2 + n_2^2 / n_1} in the variance covers the draws themselves and
#' the error in the estimated mean, which the extrapolation multiplies by
#' \eqn{n_2}.
#' @return Integer \code{n} (\code{0L} when \code{fit} already reaches
#'   \code{target_ess}).
#' @noRd
.lmebayes_topup_n <- function(fit, n, target_ess, prob) {
  if (!is.null(n) && !is.null(target_ess)) {
    stop("Supply either 'n' or 'target_ess', not both.", call. = FALSE)
  }
  if (!is.null(n)) {
    if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 1) {
      stop("'n' must be a single number of draws, at least 1.", call. = FALSE)
    }
    return(as.integer(n))
  }
  if (is.null(target_ess)) {
    stop("Supply 'n' or 'target_ess'.", call. = FALSE)
  }
  if (!is.numeric(target_ess) || length(target_ess) != 1L ||
      !is.finite(target_ess) || target_ess <= 0) {
    stop("'target_ess' must be a single positive number.", call. = FALSE)
  }
  if (!is.numeric(prob) || length(prob) != 1L || !is.finite(prob) ||
      prob <= 0 || prob >= 1) {
    stop("'prob' must be a single value in (0, 1).", call. = FALSE)
  }
  lw <- fit$ridge_weights$log_weights
  if (is.null(lw)) {
    stop("'fit' has no ridge importance weights; supply 'n'.", call. = FALSE)
  }
  w  <- exp(lw - max(lw))
  n1 <- length(w)
  S1 <- sum(w)
  Q1 <- sum(w^2)
  if (S1^2 / Q1 >= target_ess) {
    return(0L)
  }
  mu <- mean(w)
  nu <- mean(w^2)
  V  <- stats::cov(cbind(w, w^2))
  z  <- stats::qnorm(prob)
  lower <- function(n2) {
    T <- S1 + n2 * mu
    U <- Q1 + n2 * nu
    g <- c(2 * T / U, -T^2 / U^2)
    T^2 / U - z * sqrt((n2 + n2^2 / n1) * drop(crossprod(g, V %*% g)))
  }
  g_inf <- c(2 * mu / nu, -mu^2 / nu^2)
  slope <- mu^2 / nu - z * sqrt(drop(crossprod(g_inf, V %*% g_inf)) / n1)
  if (slope <= 0) {
    stop("The weights of 'fit' are too uncertain to reach 'target_ess' ",
         "with probability 'prob'; lower 'prob' or supply 'n'.", call. = FALSE)
  }
  n_point <- (target_ess - S1^2 / Q1) / (S1^2 / Q1 / n1)
  n2 <- if (prob > 0.5) max(1L, as.integer(floor(0.9 * n_point))) else 1L
  while (lower(n2) < target_ess) {
    n2 <- n2 + 1L
  }
  n2
}
