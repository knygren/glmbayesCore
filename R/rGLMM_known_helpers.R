## Helpers used by the known-variance GLMM engine.

#' @noRd
.lmebayes_validate_rwt <- function(rwt) {
  if (!is.numeric(rwt) || length(rwt) != 1L || !is.finite(rwt) ||
      rwt <= 0 || rwt > 1) {
    stop("'rwt' must be a single finite value in (0, 1].", call. = FALSE)
  }
  as.numeric(rwt)
}

#' Validate the Monte Carlo certificate arguments
#'
#' \code{newton = TRUE} implies \code{gradient = TRUE}. \code{mc_target_pct}
#' \code{NULL} or \code{NA} means a fixed \code{glmbayesCore.mc_M} draws
#' per group.
#' @return List with \code{gradient}, \code{newton}, \code{mc_alpha} and
#'   \code{mc_target_pct} (\code{NULL} for a fixed M).
#' @noRd
.lmebayes_validate_mc_args <- function(gradient = FALSE, newton = FALSE,
                                       mc_alpha = 0.05, mc_target_pct = 0.01) {
  is_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!is_flag(gradient)) {
    stop("'gradient' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_flag(newton)) {
    stop("'newton' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(mc_alpha) || length(mc_alpha) != 1L ||
      !is.finite(mc_alpha) || mc_alpha <= 0 || mc_alpha >= 1) {
    stop("'mc_alpha' must be a single value in (0, 1).", call. = FALSE)
  }
  if (length(mc_target_pct) == 1L && is.na(mc_target_pct)) {
    mc_target_pct <- NULL
  }
  if (!is.null(mc_target_pct) &&
      (!is.numeric(mc_target_pct) || length(mc_target_pct) != 1L ||
       !is.finite(mc_target_pct) || mc_target_pct <= 0 ||
       mc_target_pct >= 1)) {
    stop("'mc_target_pct' must be NULL, NA or a single value in (0, 1).",
         call. = FALSE)
  }
  list(gradient      = gradient || newton,
       newton        = newton,
       mc_alpha      = as.numeric(mc_alpha),
       mc_target_pct = if (is.null(mc_target_pct)) NULL else
         as.numeric(mc_target_pct))
}

#' Echo the validated certificate arguments on a fit
#' @return \code{out} with \code{gradient}, \code{newton}, \code{mc_alpha}
#'   and \code{mc_target_pct} set.
#' @noRd
.lmebayes_attach_mc_args <- function(out, mc_args) {
  out[c("gradient", "newton", "mc_alpha", "mc_target_pct")] <-
    mc_args[c("gradient", "newton", "mc_alpha", "mc_target_pct")]
  out
}
