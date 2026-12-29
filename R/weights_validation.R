## Prior weights must be finite and strictly positive (design note
## DESIGN_weights_conventions.md, section 11.2). Observations to leave out are
## dropped with 'subset', not given a zero weight; this keeps log(w) finite
## (the glmmTMB precision reference puts log(w) into the dispersion model) and
## makes n_eff = n under precision weights.

#' Stop unless prior weights are finite and strictly positive
#'
#' @param weights Weight vector, or \code{NULL} (no weights: accepted).
#' @param where Name of the calling function, for the error message.
#' @return \code{weights}, invisibly.
#' @noRd
.glmbayes_check_positive_weights <- function(weights, where) {
  if (is.null(weights)) return(invisible(weights))
  if (!is.numeric(weights)) {
    stop(where, ": 'weights' must be numeric.", call. = FALSE)
  }
  bad <- !is.finite(weights) | weights <= 0
  if (any(bad)) {
    stop(
      where, ": prior weights must be finite and positive (", sum(bad),
      " of ", length(weights), " are not). To leave observations out, use ",
      "'subset' instead of a zero weight.",
      call. = FALSE
    )
  }
  invisible(weights)
}

## Weight conventions (DESIGN_weights_conventions.md, sections 1, 8, 11):
##   "precision": observation i has variance sigma^2 / w_i (lm / glm / lmer);
##   "frequency": observation i stands for w_i identical copies (glmmTMB).
## They differ only in the count that enters the dispersion's shape:
## n under precision weights, sum(w) under frequency weights.

#' Validate a weight_type value
#' @noRd
.glmbayes_check_weight_type <- function(weight_type, where) {
  ok <- c("precision", "frequency")
  if (!is.character(weight_type) || length(weight_type) != 1L ||
      !weight_type %in% ok) {
    stop(where, ": 'weight_type' must be \"precision\" or \"frequency\".",
         call. = FALSE)
  }
  weight_type
}

#' Effective count for the dispersion's shape under a weight convention
#'
#' @param weights Weight vector (or NULL for unit weights).
#' @param n Number of observations (used when weights is NULL).
#' @param weight_type "precision" (n) or "frequency" (sum of the weights).
#' @noRd
.glmbayes_n_eff <- function(weights, n, weight_type) {
  if (is.null(weights)) return(n)
  weights <- rep_len(as.numeric(weights), n)
  if (identical(weight_type, "frequency")) sum(weights) else n
}

#' Weight convention recorded on a mixed-model design (default "precision",
#' the lmer() convention used by the mixed-model samplers)
#' @noRd
.lmebayes_design_weight_type <- function(design) {
  wt <- design$weight_type
  if (is.null(wt)) "precision" else wt
}
