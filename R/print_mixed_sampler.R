#' Population blocks present on a mixed-model sampler return
#' @noRd
.lmebayes_popef_present <- function(popef) {
  if (is.null(popef) || !length(popef)) {
    return(FALSE)
  }
  any(vapply(popef, function(block) !is.null(block) && length(block) > 0L, logical(1L)))
}

#' Print one named list of population coefficient blocks
#' @noRd
.lmebayes_print_popef_blocks <- function(popef, digits, as_draws) {
  nms <- names(popef)
  for (i in seq_along(popef)) {
    block <- popef[[i]]
    if (is.null(block) || !length(block)) {
      next
    }
    nm <- if (!is.null(nms)) nms[[i]] else ""
    if (!is.null(nm) && nzchar(nm)) {
      cat("\n", nm, ":\n", sep = "")
    } else {
      cat("\n")
    }
    if (isTRUE(as_draws)) {
      mat <- as.matrix(block)
    } else {
      vec <- as.numeric(block)
      cn <- names(block)
      if (is.null(cn) && !is.null(dim(block))) {
        cn <- colnames(block)
      }
      mat <- matrix(vec, nrow = 1L, dimnames = list(NULL, cn))
    }
    print.default(
      format(mat, digits = digits),
      print.gap = 2,
      quote = FALSE
    )
  }
}

#' Print an rlmerb or rglmerb draw object
#'
#' Matches \code{print.rglmb}: the call, then the simulated population
#' coefficients. Group draws stay on \code{print_groupef()}.
#' @noRd
.lmebayes_print_mixed_sampler <- function(
    x,
    digits = max(3, getOption("digits") - 3)
) {
  cat(
    "\nCall:  ",
    paste(deparse(x$call), sep = "\n", collapse = "\n"),
    "\n\n",
    sep = ""
  )

  if (.lmebayes_popef_present(x$popef)) {
    cat("Simulated Population Coefficients:\n")
    .lmebayes_print_popef_blocks(x$popef, digits = digits, as_draws = TRUE)
    if (!is.null(x[["commonef"]])) {
      cat("\nSimulated Common Effects (same for every group):\n")
      .lmebayes_print_popef_blocks(list(x[["commonef"]]), digits = digits,
                                   as_draws = TRUE)
    }
    if (!is.null(x$groupef)) {
      cat(
        "\nGroup draws are in $groupef. Use print_groupef() to display them.\n\n",
        sep = ""
      )
    } else {
      cat("\n")
    }
  } else if (.lmebayes_popef_present(x$popef.mode)) {
    cat("Population Modes:\n")
    .lmebayes_print_popef_blocks(x$popef.mode, digits = digits, as_draws = FALSE)
    if (!is.null(x$commonef.mode)) {
      cat("\nCommon Effects (same for every group):\n")
      .lmebayes_print_popef_blocks(list(x$commonef.mode), digits = digits,
                                   as_draws = FALSE)
    }
    cat("\nNo simulated draws\n\n")
  } else {
    cat("No coefficients\n\n")
  }

  invisible(x)
}
