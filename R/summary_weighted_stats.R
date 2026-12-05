## Weighted posterior summaries for mixed-model summary() methods.
##
## `w` is NULL (plain draws) or a vector of normalized importance weights,
## one per draw. With w = NULL every helper reduces to the base R call it
## replaces, so unweighted summaries are unchanged.

#' @noRd
.lmebayes_wmean <- function(x, w = NULL) {
  if (is.null(w)) mean(x) else sum(w * x)
}

#' @noRd
.lmebayes_wcolmeans <- function(X, w = NULL) {
  if (is.null(w)) colMeans(X) else colSums(w * X)
}

## Reliability-weighted SD; equals sd(x) for uniform weights.
#' @noRd
.lmebayes_wsd <- function(x, w = NULL) {
  if (is.null(w)) {
    return(stats::sd(x))
  }
  z <- x - sum(w * x)
  sqrt(sum(w * z^2) / (1 - sum(w^2)))
}

## Monte Carlo SE of the (self-normalized importance-weighted) mean.
#' @noRd
.lmebayes_wmcse <- function(x, w = NULL) {
  if (is.null(w)) {
    return(stats::sd(x) / sqrt(length(x)))
  }
  z <- x - sum(w * x)
  sqrt(sum(w^2 * z^2))
}

#' @noRd
.lmebayes_wprob_below <- function(x, cut, w = NULL) {
  if (is.null(w)) mean(x < cut) else sum(w * (x < cut))
}

## Weighted inverse ECDF, interpolated at the midpoints cumsum(w) - w / 2.
#' @noRd
.lmebayes_wquantile <- function(x, probs, w = NULL) {
  if (is.null(w)) {
    return(stats::quantile(x, probs = probs))
  }
  o  <- order(x)
  xs <- x[o]
  ws <- w[o]
  p  <- cumsum(ws) - ws / 2
  q  <- stats::approx(p, xs, xout = probs, rule = 2, ties = "ordered")$y
  names(q) <- paste0(formatC(100 * probs, format = "fg", width = 1,
                             digits = max(2L, getOption("digits"))), "%")
  q
}

## Skewness and excess kurtosis from (weighted) central moments.
#' @noRd
.lmebayes_wmoments <- function(x, w = NULL) {
  if (is.null(w)) {
    z  <- x - mean(x)
    m2 <- mean(z^2)
    return(c(skew = mean(z^3) / m2^1.5, ex_kurt = mean(z^4) / m2^2 - 3))
  }
  z  <- x - sum(w * x)
  m2 <- sum(w * z^2)
  c(skew = sum(w * z^3) / m2^1.5, ex_kurt = sum(w * z^4) / m2^2 - 3)
}

## `w` when it lines up with `n_rows` draws, otherwise NULL (unweighted).
#' @noRd
.lmebayes_w_if_aligned <- function(n_rows, w = NULL) {
  if (!is.null(w) && length(w) == n_rows) w else NULL
}

## Weights for the rows of a groupef data frame (one row per group per draw).
#' @noRd
.lmebayes_groupef_row_weights <- function(groupef, w = NULL) {
  if (is.null(w)) {
    return(NULL)
  }
  if (is.null(groupef$draw)) {
    stop("Weighted summaries need a 'draw' column on groupef.", call. = FALSE)
  }
  w[as.integer(groupef$draw)]
}

## One-line description of how the posterior summaries were weighted, or
## NULL when the fit carries no importance weights.
#' @noRd
.lmebayes_weighting_line <- function(weighting) {
  if (is.null(weighting)) {
    return(NULL)
  }
  rwt <- format(signif(weighting$rwt, 3), scientific = FALSE, trim = TRUE,
                drop0trailing = TRUE)
  if (!isTRUE(weighting$applied)) {
    return(sprintf(
      "Unweighted ridged draws (rwt = %s); importance weights not applied.",
      rwt
    ))
  }
  k_txt <- if (is.finite(weighting$k_hat)) {
    sprintf(", Pareto k %.2f", weighting$k_hat)
  } else {
    ""
  }
  sprintf(
    "Posterior summaries importance-weighted to rwt = 0 (%s weights; ESS %.0f of %d%s).",
    sub("^psis$", "PSIS", weighting$type), weighting$ess,
    as.integer(weighting$n), k_txt
  )
}
