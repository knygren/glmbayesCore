## Frequency-weight versions of the likelihood-based metrics.
##
## glmbfamfunc()'s f1 (the negative log-likelihood used by DIC_Info(),
## logLik() and summary()) reads weights as precision weights: it is called
## with wt = w / phi, so Gaussian observation i has variance phi / w_i and a
## Gamma observation has shape w_i / phi. Under frequency weights observation
## i stands for w_i identical rows, so its log-likelihood is w_i times the
## unit-weight one. For the Gaussian (identity link) and Gamma (log link)
## families the two differ by a term that depends on (w, phi, y) but not on
## the coefficients:
##
##   Gaussian: sum_i [ (w_i - 1)/2 * log(2 pi phi) + log(w_i)/2 ]
##   Gamma:    sum_i [ w_i lgamma(1/phi) - lgamma(w_i/phi) + (w_i/phi) log(w_i)
##                     + (w_i - 1) log(y_i) ]
##
## so the frequency f1 is the precision f1 plus that term (checked against
## replicated rows in tests/testthat/test-weight-type-metrics.R). The
## deviance (f4) is unchanged, because the term cancels against the
## saturated model, and so is pD with a fixed dispersion. With a sampled
## dispersion, Dbar, Dthetabar, pD and DIC change, because the term depends
## on phi.
##
## The wrapped f1 recovers phi from the weights it is called with
## (phi_i = w_i / wt_i), which holds for every caller: DIC_Info() (fixed and
## sampled dispersion), summary.rglmb() and logLik.glmb().

#' @noRd
.glmbayes_frequency_ll_correction <- function(family) {
  if (is.null(family)) return(NULL)
  fam <- family$family
  link <- family$link
  if (identical(fam, "gaussian") && identical(link, "identity")) {
    return(function(y, w, phi) {
      sum((w - 1) / 2 * log(2 * pi * phi) + 0.5 * log(w))
    })
  }
  if (identical(fam, "Gamma") && identical(link, "log")) {
    return(function(y, w, phi) {
      sum(w * lgamma(1 / phi) - lgamma(w / phi) + (w / phi) * log(w) +
            (w - 1) * log(y))
    })
  }
  NULL
}

#' Wrap a precision-weight f1 so it returns the frequency-weight negative
#' log-likelihood (see the header of this file).
#' @noRd
.glmbayes_frequency_f1 <- function(f1, family, w) {
  corr <- .glmbayes_frequency_ll_correction(family)
  if (is.null(corr) || is.null(f1)) return(f1)
  force(f1)
  w0 <- as.numeric(w)
  function(b, y, x, alpha = 0, wt = 1) {
    n <- length(y)
    w_i <- rep_len(w0, n)
    phi <- w_i / rep_len(as.numeric(wt), n)
    f1(b, y, x, alpha, wt) + corr(y, w_i, phi)
  }
}

#' Apply the frequency f1 to a fit's famfunc when weight_type = "frequency".
#' Unit weights need nothing: both conventions coincide.
#' @noRd
.glmbayes_famfunc_for_weight_type <- function(famfunc, family, weights,
                                              weight_type) {
  if (!identical(weight_type, "frequency") || is.null(famfunc) ||
      is.null(weights) || all(as.numeric(weights) == 1)) {
    return(famfunc)
  }
  if (is.null(.glmbayes_frequency_ll_correction(family))) return(famfunc)
  cls <- class(famfunc)
  famfunc$f1 <- .glmbayes_frequency_f1(famfunc$f1, family, weights)
  class(famfunc) <- cls
  famfunc
}
