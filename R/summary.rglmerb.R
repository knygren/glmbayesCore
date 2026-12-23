## summary() for rglmerb. Documentation lives on summary.rlmerb.

#' @name summary.rlmerb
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
