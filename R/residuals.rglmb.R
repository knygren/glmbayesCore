#' Residuals for \code{rglmb} and \code{summary.rglmb} Objects
#'
#' Returns a matrix of residuals across posterior draws (one row per draw).
#' The types follow \code{\link[stats]{residuals.glm}}: deviance residuals
#' (the default) use the fitted object's \code{family$dev.resids},
#' \eqn{\mathrm{sign}(y_i - \mu_i)\sqrt{w_i d_i}}; Pearson residuals are
#' \eqn{(y_i - \mu_i)\sqrt{w_i / V(\mu_i)}}; response residuals are
#' \eqn{y_i - \mu_i}.  Fitted values include the offset.
#'
#' @param object an object of class \code{rglmb}, \code{rlmb}, or
#'   \code{summary.rglmb}.
#' @param ysim optional matrix of simulated responses (one row per draw), as
#'   produced by a posterior-predictive simulation. When supplied, \code{ysim}
#'   substitutes for the observed response \code{y} while the fitted value for
#'   each draw is held fixed at that draw's own fit; this builds a reference
#'   ("what would a typical residual look like under the model") distribution
#'   for posterior-predictive residual checks, comparable to the residuals
#'   obtained from the actual data (\code{ysim = NULL}).
#' @param type the type of residuals: \code{"deviance"}, \code{"pearson"} or
#'   \code{"response"}, as in \code{\link[stats]{residuals.glm}}. The default
#'   is \code{"deviance"} for \code{rglmb} and \code{summary.rglmb} objects
#'   and \code{"response"} for \code{rlmb} objects (as
#'   \code{\link[stats]{residuals.lm}}; for a Gaussian model the deviance and
#'   Pearson residuals are \eqn{\sqrt{w_i}(y_i - \mu_i)}).
#' @param ... further arguments (currently unused).
#' @return A numeric matrix of residuals with one row per draw.
#' @seealso \code{\link{rglmb}}, \code{\link{summary.rglmb}},
#'   \code{\link[stats]{residuals.glm}}.
#' @example inst/examples/Ex_residuals.rglmb.R
#' @export
#' @method residuals rglmb
residuals.rglmb <- function(object, ysim = NULL,
                            type = c("deviance", "pearson", "response"), ...) {
  .residuals_rglmb_draws(object, ysim = ysim, type = match.arg(type))
}

#' @rdname residuals.rglmb
#' @export
#' @method residuals summary.rglmb
residuals.summary.rglmb <- function(object, ysim = NULL,
                            type = c("deviance", "pearson", "response"), ...) {
  .residuals_rglmb_draws(object, ysim = ysim, type = match.arg(type))
}

#' @rdname residuals.rglmb
#' @export
#' @method residuals rlmb
residuals.rlmb <- function(object, ysim = NULL,
                           type = c("response", "pearson", "deviance"), ...) {
  ## Default "response" (y - mu), as residuals.lm() and glmbayes' lmb();
  ## it used to be "deviance" (sqrt(w) (y - mu) for this Gaussian model).
  .residuals_rglmb_draws(object, ysim = ysim, type = match.arg(type))
}

.residuals_rglmb_draws <- function(object, ysim = NULL,
                                   type = c("deviance", "pearson", "response")) {
  type <- match.arg(type)
  y <- object$y
  n <- nrow(object$coefficients)
  wts <- object$prior.weights
  if (is.null(wts)) wts <- 1
  wts <- rep_len(as.numeric(wts), length(y))

  if (!is.null(object$fitted.values)) {
    fv_mat <- object$fitted.values
  } else {
    ## Plain rglmb/rlmb objects store no fitted values: rebuild them from the
    ## draws, including the offset (it used to be left out).
    off <- rep_len(as.numeric(.rglmb_get_offset(object)), length(y))
    lp_mat <- t(off + object$x %*% t(object$coefficients))
    fv_mat <- object$family$linkinv(lp_mat)
  }

  devfun <- object$family$dev.resids
  varfun <- object$family$variance
  DevRes <- matrix(0, nrow = n, ncol = length(y))

  ## ysim (when supplied) substitutes for the observed response y, with the
  ## fitted value mu held fixed at each draw's own fit -- not the reverse.
  ## This matches the posterior-predictive-check convention used by
  ## glmbayes::residuals.glmb() (simulate new data, recompute residuals
  ## against the same fitted values, and compare to the actual residuals).
  for (i in seq_len(n)) {
    mu_vec <- fv_mat[i, ]
    y_vec <- if (is.null(ysim)) y else ysim[i, ]
    DevRes[i, ] <- switch(
      type,
      deviance = sign(y_vec - mu_vec) * sqrt(devfun(y_vec, mu_vec, wts)),
      pearson  = (y_vec - mu_vec) * sqrt(wts) / sqrt(varfun(mu_vec)),
      response = y_vec - mu_vec
    )
  }

  colnames(DevRes) <- names(y)
  DevRes
}
