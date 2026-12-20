## summary() for rglmerb. The rlmerb method lives in summary.rlmerb.R.

#' Summary for an rglmerb fit
#'
#' Uses the same builder as \code{\link{summary.rlmerb}}, which
#' accepts an \code{rglmerb} fit as well as an \code{rlmerb} fit.
#'
#' The stored draws come from the ridged target at \code{rwt}. By default the
#' posterior means, SDs, Monte Carlo errors, tail probabilities and
#' percentiles are importance-weighted back to the \code{rwt = 0} posterior
#' with the weights in \code{object$ridge_weights}. Fits without importance
#' weights (\code{gaussian()}, or \code{simulate = FALSE}) are summarized
#' unweighted whatever \code{ridge_weights} is set to.
#'
#' @param object An \code{rglmerb} fit.
#' @param groups Optional groups to include in the group-effect detail.
#'   Passed through to \code{\link{summary.rlmerb}}.
#' @param ridge_weights Which importance weights to apply: \code{"psis"}
#'   (default; Pareto-smoothed, falling back to the raw weights when
#'   smoothing was not possible), \code{"raw"} (the normalized
#'   \code{exp(rwt * h)} weights), or \code{"none"} (the ridged draws as
#'   stored).
#' @param ... Ignored.
#' @return An object of class \code{"summary.rlmerb"}, as returned by
#'   \code{\link{summary.rlmerb}}. Its \code{ridge_weights}
#'   component is the weighting mode used, and \code{weighting} is a list with
#'   \code{mode}, \code{type} (label of the weights applied), \code{applied}
#'   (logical), \code{rwt}, \code{n}, \code{ess}, \code{k_hat} and \code{tv},
#'   or \code{NULL} when the fit carries no importance weights.
#' @seealso \code{\link{summary.rlmerb}}, \code{\link{rglmerb}}
#' @export
#' @method summary rglmerb
summary.rglmerb <- function(object, groups = NULL,
                            ridge_weights = c("psis", "raw", "none"), ...) {
  rw <- .lmebayes_resolve_ridge_weights(object, ridge_weights)
  .lmebayes_summary_rlmerb_build(
    object, groups = groups, w = rw$w, weighting = rw$weighting
  )
}

## Normalized importance weights (one per stored draw) for summary methods.
## Returns list(w, weighting): w is NULL for "none" or when the fit has no
## ridge_weights; weighting is NULL only in the latter case.
#' @noRd
.lmebayes_resolve_ridge_weights <- function(object,
                                            ridge_weights = c("psis", "raw",
                                                              "none")) {
  mode <- match.arg(ridge_weights)
  rw <- object$ridge_weights
  if (is.null(rw) || is.null(rw$weights)) {
    return(list(w = NULL, weighting = NULL))
  }

  type <- mode
  w <- NULL
  if (identical(mode, "psis")) {
    if (!is.null(rw$psis_log_weights)) {
      w <- exp(rw$psis_log_weights)
    } else {
      w <- rw$weights
      type <- "raw (PSIS unavailable)"
    }
  } else if (identical(mode, "raw")) {
    w <- rw$weights
  }

  n_draws <- if (!is.null(object$popef) && length(object$popef)) {
    nrow(as.matrix(object$popef[[1L]]))
  } else {
    length(rw$weights)
  }
  if (!is.null(w)) {
    w <- as.numeric(w)
    if (length(w) != n_draws || any(!is.finite(w)) || any(w < 0)) {
      stop("'ridge_weights' on the fit do not match its ", n_draws,
           " stored draws.", call. = FALSE)
    }
    w <- w / sum(w)
  }

  list(
    w = w,
    weighting = list(
      mode    = mode,
      type    = type,
      applied = !is.null(w),
      rwt     = rw$rwt,
      n       = n_draws,
      ess     = if (is.null(w)) rw$ess else 1 / sum(w^2),
      k_hat   = rw$k_hat,
      tv      = rw$tv
    )
  )
}
