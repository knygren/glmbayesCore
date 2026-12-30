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

## ---- Prior provenance: which weight convention a prior was built under ----
##
## Prior_Setup() and Prior_Setup_GLMM() calibrate the dispersion prior (and,
## for Gaussian models, the dispersion estimate) differently under precision
## and frequency weights. When they saw non-unit weights they attach the
## convention as the attribute "glmbayes_weight_type" to those values; the
## pfamily constructors carry it into the pfamily object, and the fitting
## functions give a message when it differs from their own weight_type.
## Hand-built priors carry no attribute and are never checked, and nothing
## is required of the user. Unit weights are the same under both conventions,
## so they are never tagged.

#' @noRd
.glmbayes_tag_weight_type <- function(x, weight_type) {
  if (!is.null(x)) attr(x, "glmbayes_weight_type") <- weight_type
  x
}

#' The recorded convention of the first argument that carries one (also
#' looking one level into lists, e.g. list(dispersion = x)), or NULL.
#' @noRd
.glmbayes_weight_type_of <- function(...) {
  for (x in list(...)) {
    if (is.null(x)) next
    a <- attr(x, "glmbayes_weight_type", exact = TRUE)
    if (!is.null(a)) return(a)
    if (is.list(x) && !is.data.frame(x)) {
      for (el in x) {
        if (is.null(el) || is.function(el)) next
        a <- attr(el, "glmbayes_weight_type", exact = TRUE)
        if (!is.null(a)) return(a)
      }
    }
  }
  NULL
}

#' Message (not an error) when a prior's recorded convention differs from the
#' fit's, for non-unit weights.
#' @noRd
.glmbayes_message_weight_type_mismatch <- function(prior_type, weight_type,
                                                   weights, where) {
  if (is.null(prior_type) || identical(prior_type, weight_type)) {
    return(invisible(FALSE))
  }
  if (is.null(weights) || all(as.numeric(weights) == 1)) {
    return(invisible(FALSE))
  }
  message(
    where, ": the prior was set up with weight_type = \"", prior_type,
    "\", but this fit uses weight_type = \"", weight_type, "\". The ",
    "dispersion prior (and Prior_Setup()'s dispersion estimate) depend on ",
    "how the weights are read; use the same weight_type in both unless the ",
    "difference is intended."
  )
  invisible(TRUE)
}
