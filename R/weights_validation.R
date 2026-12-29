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
