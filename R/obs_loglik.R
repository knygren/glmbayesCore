## Observation-level (conditional) deviance and DIC for hierarchical fits.
##
## DESIGN_model_comparison.md, section 1: every model is scored by
##   D(theta) = -2 sum_i log p(y_i | eta_i(theta), phi, w_i),
## with eta_i the observation's linear predictor (offset included), phi the
## dispersion (Gaussian sigma^2, Gamma phi, 1 otherwise) and w_i the prior
## weight read under the fit's weight_type. For a hierarchical fit
##   eta_i = offset_i + x_i' alpha + d_i' beta_{j(i)},
## where alpha are the common effects (design$X_common; none for most models)
## and beta_j the group effects. pD and DIC follow Spiegelhalter et al. (2002):
##   Dbar = E[D(theta)], Dthetabar = D(theta-bar), pD = Dbar - Dthetabar,
##   DIC = Dbar + pD,
## with theta-bar the posterior mean of each coefficient vector (alpha, every
## beta_j) and of phi itself (not of 1/phi). The deviance uses the family's
## full log density, glmbfamfunc(family)$f1, so values are on the same scale
## as the DIC of lmb() / glmb().
##
## Nothing here runs inside the samplers: it is computed on demand from what a
## fit already stores (summary(), extractAIC(), and the lmebayes wrappers at
## fit time).

#' Conditional DIC of a hierarchical fit (rlmerb / rglmerb / lmerb / glmerb)
#'
#' @param fit A fit with \code{groupef} draws (long format: \code{draw}, the
#'   grouping column, one column per group effect), its design
#'   (\code{fit$design} or \code{fit$model_setup}), \code{family}, and the
#'   dispersion (\code{group.dispersion}; for Gamma \code{prior$group.dispersion}).
#' @param w Optional importance weights, one per draw (indexed by
#'   \code{draw}); normalized here. \code{NULL} means equal weights.
#' @return \code{list(pD, Dbar, Dthetabar, DIC)}, or \code{NULL} when the fit
#'   has no stored draws.
#' @noRd
.lmebayes_hier_dic <- function(fit, w = NULL) {
  draws <- fit$groupef
  if (is.null(draws)) {
    return(NULL)
  }
  design <- if (!is.null(fit$design)) fit$design else fit$model_setup
  if (is.null(design)) {
    stop("The fit has no design (model_setup), so its DIC cannot be computed.",
         call. = FALSE)
  }
  family <- if (!is.null(fit$family)) fit$family else stats::gaussian()

  re_names <- design$groupef.names
  grp_col <- design$group_name
  y <- as.numeric(design$y)
  n_obs <- length(y)
  off <- if (is.null(design$offset)) numeric(n_obs) else
    rep_len(as.numeric(design$offset), n_obs)
  w_obs <- if (is.null(design$weights)) rep(1, n_obs) else
    rep_len(as.numeric(design$weights), n_obs)
  D <- as.matrix(design$D)[, re_names, drop = FALSE]
  g_obs <- as.character(design$group)
  g_draw <- as.character(draws[[grp_col]])
  draw_id <- as.integer(draws$draw)
  S <- max(draw_id)

  if (!is.null(w)) {
    w <- as.numeric(w)
    if (length(w) != S) {
      stop("'w' must have one weight per stored draw.", call. = FALSE)
    }
    w <- w / sum(w)
  }
  wmean <- function(v) if (is.null(w)) mean(v) else sum(w * v)

  phi <- .lmebayes_hier_dic_phi(fit, family, design, S)
  phi_bar <- if (is.null(phi$draws)) NULL else wmean(phi$draws)

  ## Common effects: x_i' alpha_s added to every draw's linear predictor.
  A <- fit[["commonef"]]
  Xc <- design$X_common
  has_ce <- !is.null(A) && !is.null(Xc) && NCOL(Xc) > 0L
  if (has_ce) {
    A <- as.matrix(A)
    Xc <- as.matrix(Xc)[, colnames(A), drop = FALSE]
    if (nrow(A) != S) {
      stop("fit$commonef must have one row per stored draw.", call. = FALSE)
    }
  }

  f1 <- glmbfamfunc(family)$f1
  Dbar <- 0
  Dthetabar <- 0
  for (lev in unique(g_obs)) {
    r <- which(g_obs == lev)
    sel <- which(g_draw == lev)
    m <- length(sel)
    if (m == 0L) {
      stop("No draws for group '", lev, "'.", call. = FALSE)
    }
    ids <- draw_id[sel]
    B <- t(as.matrix(draws[sel, re_names, drop = FALSE]))
    eta <- D[r, , drop = FALSE] %*% B
    if (has_ce) {
      eta <- eta + Xc[r, , drop = FALSE] %*% t(A[ids, , drop = FALSE])
    }
    ## Precision weights per observation and draw: w_i / phi.
    wt_r <- if (is.null(phi$draws)) w_obs[r] / phi$obs[r] else NULL
    wt_col <- function(i) {
      if (is.null(phi$draws)) wt_r else w_obs[r] / phi$draws[ids[i]]
    }

    if (is.null(w)) {
      wt_all <- if (is.null(phi$draws)) rep(wt_r, m) else
        as.vector(outer(w_obs[r], phi$draws[ids], "/"))
      Dbar <- Dbar + 2 * f1(b = 1, y = rep(y[r], m),
                            x = matrix(as.vector(eta)),
                            alpha = rep(off[r], m), wt = wt_all) / m
      ws <- rep(1 / m, m)
    } else {
      ws <- w[ids]
      dev_i <- vapply(seq_len(m), function(i) {
        2 * f1(b = 1, y = y[r], x = eta[, i, drop = FALSE],
               alpha = off[r], wt = wt_col(i))
      }, numeric(1))
      Dbar <- Dbar + sum(ws * dev_i)
    }
    ## eta is linear in (alpha, beta_j): its weighted mean is eta at the
    ## posterior means.
    eta_bar <- eta %*% ws
    wt_bar <- if (is.null(phi$draws)) wt_r else w_obs[r] / phi_bar
    Dthetabar <- Dthetabar + 2 * f1(b = 1, y = y[r], x = eta_bar,
                                    alpha = off[r], wt = wt_bar)
  }

  ## Frequency weights: each observation counts w_i times. The difference from
  ## the precision form is a function of (y, w, phi) only
  ## (.glmbayes_frequency_ll_correction()), added on the full data: once
  ## when phi is fixed (it shifts Dbar and Dthetabar alike), per draw when
  ## phi is sampled. Binomial and Poisson are the same under both types.
  if (identical(.lmebayes_design_weight_type(design), "frequency")) {
    corr <- .glmbayes_frequency_ll_correction(family)
    if (!is.null(corr)) {
      if (is.null(phi$draws)) {
        shift <- 2 * corr(y, w_obs, phi$obs)
        Dbar <- Dbar + shift
        Dthetabar <- Dthetabar + shift
      } else {
        shifts <- vapply(phi$draws, function(p) {
          2 * corr(y, w_obs, rep(p, n_obs))
        }, numeric(1))
        Dbar <- Dbar + wmean(shifts)
        Dthetabar <- Dthetabar + 2 * corr(y, w_obs, rep(phi_bar, n_obs))
      }
    }
  }

  pD <- Dbar - Dthetabar
  list(pD = pD, Dbar = Dbar, Dthetabar = Dthetabar, DIC = pD + Dbar)
}

#' Dispersion for the conditional deviance of a hierarchical fit
#'
#' Gaussian: the sampled pooled sigma^2 (one value per draw, dispersion mode
#' "gamma"), or the fixed sigma^2 (scalar, or one value per group). Gamma: the
#' fixed phi of the prior. Other families: 1.
#' @return \code{list(draws, obs)}: \code{draws} (length S) when phi is
#'   sampled, else \code{NULL}; \code{obs} (length n) when phi is fixed.
#' @noRd
.lmebayes_hier_dic_phi <- function(fit, family, design, S) {
  n <- length(design$y)
  fam <- family$family
  if (identical(fam, "gaussian")) {
    gd <- fit$group.dispersion
    if (identical(fit$prior$dispersion_mode, "gamma")) {
      if (length(gd) != S) {
        stop("A sampled sigma^2 needs one group.dispersion draw per stored ",
             "draw.", call. = FALSE)
      }
      return(list(draws = as.numeric(gd), obs = NULL))
    }
    if (is.null(gd)) gd <- fit$prior$group.dispersion
    if (is.null(gd)) {
      stop("The fit has no residual variance (group.dispersion).", call. = FALSE)
    }
    if (length(gd) == 1L) {
      return(list(draws = NULL, obs = rep(as.numeric(gd), n)))
    }
    lev <- levels(design$group)
    if (!is.null(names(gd)) && all(lev %in% names(gd))) gd <- gd[lev]
    if (length(gd) != length(lev)) {
      stop("A per-group sigma^2 needs one value per group.", call. = FALSE)
    }
    return(list(draws = NULL, obs = as.numeric(gd)[as.integer(design$group)]))
  }
  if (identical(fam, "Gamma")) {
    disp <- fit$prior$group.dispersion
    if (is.null(disp)) disp <- 1
    if (length(disp) != 1L) {
      stop("DIC for Gamma needs a single fixed dispersion.", call. = FALSE)
    }
    return(list(draws = NULL, obs = rep(as.numeric(disp), n)))
  }
  list(draws = NULL, obs = rep(1, n))
}

#' DIC for rlmerb and rglmerb fits
#'
#' Computed on demand from the stored draws (nothing is added to the
#' samplers): the observation-level (conditional) deviance
#' \eqn{D(\theta) = -2\sum_i \log p(y_i \mid \eta_i, \phi, w_i)}, with
#' \eqn{\eta_i} the offset plus the common effects plus the group effects of
#' observation \eqn{i}'s group, the family's full log density, and the prior
#' weights read under the fit's \code{weight_type}. \eqn{\bar D} averages it
#' over the draws, \eqn{D(\bar\theta)} evaluates it at the posterior means of
#' the coefficients and of the dispersion, \eqn{p_D = \bar D - D(\bar\theta)}
#' and \eqn{\mathrm{DIC} = \bar D + p_D}. The same deviance is used for every
#' pooling level (\code{rlmb()}, \code{rlmerb()}, and per-group fits), so
#' their DIC values on the same data can be compared.
#'
#' For \code{rglmerb()} fits with ridge draws, the draws are importance-weighted
#' to the \code{rwt = 0} posterior (PSIS weights by default), as in
#' \code{summary()}.
#'
#' @param fit An \code{rlmerb} or \code{rglmerb} fit with stored draws.
#' @param scale,k Ignored (present for consistency with
#'   \code{\link[stats]{extractAIC}}).
#' @param ridge_weights For \code{rglmerb} fits: \code{"psis"} (default),
#'   \code{"raw"} or \code{"none"}, as in \code{\link{summary.rglmerb}}.
#' @param \ldots Ignored.
#' @return Named numeric vector \code{c(pD, DIC)}, or \code{NULL} when the fit
#'   has no stored draws (\code{simulate = FALSE}).
#' @seealso \code{\link{rlmerb}}, \code{\link{rglmerb}}.
#' @references
#' Spiegelhalter DJ, Best NG, Carlin BP, van der Linde A (2002). Bayesian
#' measures of model complexity and fit. \emph{Journal of the Royal
#' Statistical Society B}, 64(4), 583--639.
#' @importFrom stats extractAIC
#' @export
#' @method extractAIC rlmerb
extractAIC.rlmerb <- function(fit, scale = 0, k = 2, ...) {
  d <- .lmebayes_hier_dic(fit)
  if (is.null(d)) return(NULL)
  c(pD = d$pD, DIC = d$DIC)
}

#' @rdname extractAIC.rlmerb
#' @export
#' @method extractAIC rglmerb
extractAIC.rglmerb <- function(fit, scale = 0, k = 2,
                               ridge_weights = c("psis", "raw", "none"), ...) {
  rw <- .lmebayes_resolve_ridge_weights(fit, match.arg(ridge_weights))
  d <- .lmebayes_hier_dic(fit, w = rw$w)
  if (is.null(d)) return(NULL)
  c(pD = d$pD, DIC = d$DIC)
}

## ---------------------------------------------------------------------------
## Pooled (single-level) fits: rlmb / rglmb, and lmb() / glmb() in glmbayes.
## ---------------------------------------------------------------------------

#' DIC of a pooled (single-level) fit from its draws
#'
#' Deviance and DIC of a single-level Bayesian GLM from its posterior draws.
#' Used by \code{summary.rglmb()} and \code{extractAIC()} for \code{rglmb()} /
#' \code{rlmb()} fits, and by \code{lmb()} / \code{glmb()} in \pkg{glmbayes}, so
#' DIC values from these functions are on the same scale and directly
#' comparable. Most users want \code{extractAIC()} or \code{summary()} instead.
#'
#' One entry point for the deviance and DIC of a single-level fit, in place of
#' the per-caller branches around \code{DIC_Info()}: the offset (\code{NULL}
#' means none), a fixed dispersion folded into the weights for Gaussian and
#' Gamma models (\code{wt / dispersion}), and sampled dispersion draws (one per
#' draw; plug-in at their mean). A fit with one fixed coefficient vector and
#' dispersion draws (a \code{dGamma()} prior) is evaluated at that vector for
#' every draw; \code{DIC_Info()} on its own used only the first draw there.
#'
#' \code{famfunc} is the fit's own (\code{object$famfunc}): it carries any
#' likelihood shape, and \code{rglmb()} / \code{rlmb()} have already wrapped
#' it for \code{weight_type = "frequency"}, so no frequency term is added
#' here.
#'
#' @param coefficients Draws, one row per draw (or one row with dispersion
#'   draws).
#' @param y,x Response and design matrix.
#' @param offset Offset, or \code{NULL}.
#' @param famfunc The fit's family functions (\code{f1}, \code{f4}).
#' @param family The family object (decides whether a fixed dispersion is
#'   folded into the weights).
#' @param wt Prior weights.
#' @param dispersion Fixed dispersion (scalar) or one draw per draw.
#' @return A list: \code{Deviance} (a one-column matrix, one value per draw),
#'   \code{Dbar} (mean of \eqn{-2} log-likelihood over the draws),
#'   \code{Dthetabar} (\eqn{-2} log-likelihood at the posterior means),
#'   \code{pD} (\code{Dbar - Dthetabar}) and \code{DIC} (\code{Dbar + pD}).
#' @seealso \code{\link{summary.rglmb}}, \code{\link{rglmb}}, \code{\link{rlmb}}.
#' @examples
#' ps <- Prior_Setup(dist ~ speed, family = gaussian(), data = cars)
#' fit <- rglmb(n = 200, y = ps$y, x = as.matrix(ps$x), family = gaussian(),
#'              pfamily = dNormal(ps$mu, ps$Sigma, dispersion = ps$dispersion))
#' d <- pooled_dic(fit$coefficients, y = fit$y, x = fit$x,
#'                 famfunc = fit$famfunc, family = fit$family,
#'                 wt = fit$prior.weights, dispersion = fit$dispersion)
#' d[c("pD", "DIC")]
#' @keywords internal
#' @export
pooled_dic <- function(coefficients, y, x, offset = NULL, famfunc,
                       family = NULL, wt = 1, dispersion = 1) {
  coefficients <- as.matrix(coefficients)
  alpha <- if (is.null(offset)) 0 else offset
  dispersion <- as.numeric(dispersion)
  if (length(dispersion) > 1L && nrow(coefficients) == 1L) {
    coefficients <- coefficients[rep(1L, length(dispersion)), , drop = FALSE]
  }
  fam_name <- if (is.null(family)) NULL else family$family
  if (length(dispersion) == 1L && !is.null(fam_name) &&
      fam_name %in% c("gaussian", "Gamma")) {
    ## DIC_Info() uses a dispersion only when it is a vector of draws; a fixed
    ## Gaussian or Gamma dispersion belongs in the weights.
    return(DIC_Info(coefficients, y = y, x = x, alpha = alpha,
                    f1 = famfunc$f1, f4 = famfunc$f4,
                    wt = wt / dispersion, dispersion = 1))
  }
  DIC_Info(coefficients, y = y, x = x, alpha = alpha,
           f1 = famfunc$f1, f4 = famfunc$f4, wt = wt, dispersion = dispersion)
}

#' DIC of an rglmb / rlmb fit, from what the fit stores
#' @noRd
.rglmb_dic_info <- function(object) {
  pooled_dic(
    object$coefficients, y = object$y, x = object$x,
    offset = .rglmb_get_offset(object), famfunc = object$famfunc,
    family = object$family, wt = object$prior.weights,
    dispersion = object$dispersion
  )
}

#' DIC and deviance for rglmb and rlmb fits
#'
#' Computed on demand from the stored draws, as in
#' \code{\link{summary.rglmb}} (nothing is added to the samplers).
#' \code{extractAIC()} returns \code{c(pD, DIC)}: the deviance is
#' \eqn{-2} times the family's full log-likelihood, with prior weights (read
#' under the fit's \code{weight_type}), the offset and the dispersion,
#' \eqn{\bar D} its mean over the draws, \eqn{D(\bar\theta)} its value at the
#' posterior means of the coefficients and of a sampled dispersion,
#' \eqn{p_D = \bar D - D(\bar\theta)} and \eqn{\mathrm{DIC} = \bar D + p_D}.
#' This is the observation-level deviance of \code{\link{extractAIC.rlmerb}},
#' so DIC values of pooled and hierarchical fits to the same data can be
#' compared. \code{deviance()} returns the residual deviance of each draw
#' (one value per draw), as \code{\link{summary.rglmb}} stores it.
#'
#' Both also accept the \code{summary.rglmb} object and then return the
#' values it holds.
#'
#' @param fit,object An \code{rglmb} or \code{rlmb} fit (or its summary).
#' @param scale,k Ignored (present for consistency with
#'   \code{\link[stats]{extractAIC}}).
#' @param \ldots Ignored.
#' @return \code{extractAIC()}: named numeric \code{c(pD, DIC)}.
#'   \code{deviance()}: numeric vector, one deviance per draw.
#' @seealso \code{\link{summary.rglmb}}, \code{\link{rglmb}}, \code{\link{rlmb}}.
#' @importFrom stats extractAIC deviance
#' @export
#' @method extractAIC rglmb
extractAIC.rglmb <- function(fit, scale = 0, k = 2, ...) {
  if (inherits(fit, "summary.rglmb")) {
    return(c(pD = fit$pD, DIC = fit$DIC))
  }
  d <- .rglmb_dic_info(fit)
  c(pD = d$pD, DIC = d$DIC)
}

#' @rdname extractAIC.rglmb
#' @export
#' @method deviance rglmb
deviance.rglmb <- function(object, ...) {
  if (inherits(object, "summary.rglmb")) {
    return(as.numeric(object$deviance))
  }
  as.numeric(.rglmb_dic_info(object)$Deviance)
}

#' @rdname extractAIC.rglmb
#' @export
#' @method extractAIC summary.rglmb
extractAIC.summary.rglmb <- function(fit, scale = 0, k = 2, ...) {
  c(pD = fit$pD, DIC = fit$DIC)
}

#' @rdname extractAIC.rglmb
#' @export
#' @method deviance summary.rglmb
deviance.summary.rglmb <- function(object, ...) {
  as.numeric(object$deviance)
}
