## Common effects (likelihood fixed effects): within-group covariates without
## a random slope, with one coefficient alpha shared by every group,
##   y_ij = offset_ij + x_ij' alpha + d_ij' beta_j + e_ij.
## Gaussian models only (roadmap item 1; PLAN_likelihood_fixed_effects_gaussian.md).
## The design carries X_common and commonef.names (extract_re_hyper_matrices())
## and the identifiability flags commonef.* (check_identifiability()).

#' Prior for the common effects, from the reference fit
#'
#' \code{dNormal}-type prior for alpha with the same conventions as the
#' population effects in \code{Prior_Setup_GLMM()}. Mean: for
#' \code{(Intercept)} (a common effect when the model has no random
#' intercept) the intercept of \code{lm(y ~ 1)} (weighted, offset subtracted)
#' under \code{intercept_source = "null_model"} (the default) or the
#' reference fit's estimate under \code{"full_model"}; for the other columns
#' 0 under \code{effects_source = "null_effects"} (the default) or the
#' reference fit's estimate under \code{"full_model"}. Covariance the matching block of
#' the reference fit's \code{vcov()} scaled by \code{(1 - pwt) / pwt}, with
#' the default \code{pwt} chosen by dimension (\code{pwt_default_low} below
#' 14 coefficients, \code{pwt_default_high} from 14), as \code{Prior_Setup()}
#' does. \code{commonef.nprior} gives \code{pwt = nprior / (nprior + n)}, with
#' \code{n} the number of observations on the weight convention's scale.
#'
#' Also returns a calibration copy of the design whose offset includes
#' \code{X_common \%*\% alpha_hat} (the reference fit's estimate), so the
#' per-group sigma^2 calibrations keep regressing on the group effects alone.
#' @return \code{list(prior_list = list(mu, Sigma), pwt, nprior, alpha_hat,
#'   design_cal)}; the first four are \code{NULL} when the model has no
#'   common effects, and \code{design_cal} is then \code{design}.
#' @noRd
.lmebayes_commonef_prior <- function(design, fe, V_fe, effects_source,
                                     intercept_source = "null_model",
                                     commonef.pwt = NULL, commonef.nprior = NULL,
                                     pwt_default_low = 0.01,
                                     pwt_default_high = 0.05,
                                     ref_label = "reference",
                                     threshold = 14L) {
  nms <- design$commonef.names
  if (!length(nms)) {
    if (!is.null(commonef.pwt) || !is.null(commonef.nprior)) {
      stop("'commonef.pwt' / 'commonef.nprior' were given, but the model has no ",
           "common effects (fixed effects without a matching random effect).",
           call. = FALSE)
    }
    return(list(prior_list = NULL, pwt = NULL, nprior = NULL, alpha_hat = NULL,
                design_cal = design))
  }
  if (!isTRUE(design$commonef.rank_ok)) {
    stop(.lmebayes_commonef_identifiability_message(design, "Prior_Setup_GLMM()"),
         call. = FALSE)
  }
  miss <- setdiff(nms, names(fe))
  if (length(miss)) {
    stop("Prior_Setup_GLMM(): the ", ref_label, " reference fit has no fixed effect ",
         "for the common effect(s) ", paste(miss, collapse = ", "),
         " (dropped as rank-deficient?).", call. = FALSE)
  }
  if (!is.null(commonef.pwt) && !is.null(commonef.nprior)) {
    stop("Supply at most one of 'commonef.pwt' and 'commonef.nprior'.", call. = FALSE)
  }
  p <- length(nms)
  n_eff <- .glmbayes_n_eff(design$weights, length(design$y),
                           .lmebayes_design_weight_type(design))

  if (!is.null(commonef.nprior)) {
    np <- as.numeric(commonef.nprior)
    if (!length(np) %in% c(1L, p) || anyNA(np) || any(np <= 0)) {
      stop("'commonef.nprior' must be positive, of length 1 or ", p, ".", call. = FALSE)
    }
    pwt <- rep_len(np, p) / (rep_len(np, p) + n_eff)
  } else if (!is.null(commonef.pwt)) {
    pw <- as.numeric(commonef.pwt)
    if (!length(pw) %in% c(1L, p) || anyNA(pw) || any(pw <= 0 | pw >= 1)) {
      stop("'commonef.pwt' must be in (0, 1), of length 1 or ", p, ".", call. = FALSE)
    }
    pwt <- rep_len(pw, p)
  } else {
    w <- if (p >= threshold) pwt_default_high else pwt_default_low
    pwt <- rep(as.numeric(w), p)
    message(
      "Using default commonef.pwt = ", w, " for the common effects (",
      paste(nms, collapse = ", "), "; ", if (p >= threshold) "high-d" else "low-d",
      " default, p = ", p, ")."
    )
  }
  names(pwt) <- nms

  alpha_hat <- fe[nms]
  mu <- if (identical(effects_source, "null_effects")) {
    stats::setNames(rep(0, p), nms)
  } else {
    stats::setNames(as.numeric(alpha_hat), nms)
  }
  if ("(Intercept)" %in% nms) {
    ## The model has no random intercept, so the null model is y ~ 1 (lme4
    ## cannot fit it without a random term): the weighted mean of y - offset.
    mu[["(Intercept)"]] <- if (identical(intercept_source, "null_model")) {
      .lmebayes_commonef_null_intercept(design)
    } else {
      unname(alpha_hat[["(Intercept)"]])
    }
  }
  sc <- sqrt((1 - pwt) / pwt)
  Sigma <- V_fe[nms, nms, drop = FALSE] * outer(sc, sc)
  Sigma <- (Sigma + t(Sigma)) / 2
  dimnames(Sigma) <- list(nms, nms)

  design_cal <- design
  n <- length(design$y)
  o <- if (is.null(design$offset)) rep(0, n) else rep_len(as.numeric(design$offset), n)
  design_cal$offset <- o + as.vector(as.matrix(design$X_common)[, nms, drop = FALSE] %*%
                                       as.numeric(alpha_hat))

  list(
    prior_list = list(mu = mu, Sigma = Sigma),
    pwt        = pwt,
    nprior     = stats::setNames(pwt / (1 - pwt) * n_eff, nms),
    alpha_hat  = alpha_hat,
    design_cal = design_cal
  )
}

#' Intercept of the null model y ~ 1 for a design without a random intercept:
#' \code{lm(y - offset ~ 1, weights = w)}, i.e. the weighted mean (the same
#' under precision and frequency weights).
#' @noRd
.lmebayes_commonef_null_intercept <- function(design) {
  y <- as.numeric(design$y)
  n <- length(y)
  o <- if (is.null(design$offset)) rep(0, n) else rep_len(as.numeric(design$offset), n)
  w <- if (is.null(design$weights)) rep(1, n) else rep_len(as.numeric(design$weights), n)
  unname(stats::lm.wfit(matrix(1, n, 1L), y - o, w)$coefficients[1L])
}

#' Stop when a design has common effects and the sampler does not use them yet
#' (rglmerb(); rlmerb() uses them on its exact Gaussian routes).
#' @noRd
.lmebayes_stop_if_commonef <- function(design, where) {
  nms <- design$commonef.names
  if (length(nms)) {
    stop(
      where, ": common effects (fixed effects without a matching random ",
      "effect: ", paste(nms, collapse = ", "), ") are supported by ",
      "rlmerb() for Gaussian models, but not by this sampler yet. ",
      "Use rlmerb(), or give each a random effect (a random intercept for ",
      "'(Intercept)' and group-level terms, a random slope for a covariate), ",
      "or drop it.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Separate and check the common effects of a matrix-engine call
#'
#' The rLMM* engines take the common-effects design as \code{X_common} (one
#' row per observation) and its prior as the \code{.commonef} element of
#' \code{pfamily_list} (a \code{dNormal()}). Returns the group-effect
#' \code{pfamily_list} without \code{.commonef}, the checked \code{X_common}
#' (\code{NULL} when it has no columns), the prior as \code{list(mu, Sigma)}
#' in \code{X_common}'s column order, and the \code{.commonef} pfamily itself.
#' @noRd
.rLMM_split_commonef <- function(pfamily_list, X_common, n_obs, fn_name) {
  has_pf <- is.list(pfamily_list) && !inherits(pfamily_list, "pfamily") &&
    ".commonef" %in% names(pfamily_list)
  pf_c <- if (has_pf) pfamily_list[[".commonef"]] else NULL
  if (has_pf) {
    pfamily_list <- pfamily_list[setdiff(names(pfamily_list), ".commonef")]
  }
  p <- if (is.null(X_common)) 0L else NCOL(X_common)
  if (p == 0L) {
    if (has_pf) {
      stop(fn_name, "(): 'pfamily_list' has a '.commonef' element, but there ",
           "are no common effects ('X_common' is NULL or has no columns).",
           call. = FALSE)
    }
    return(list(pfamily_list = pfamily_list, X_common = NULL, prior = NULL,
                pfamily = NULL, p = 0L))
  }
  X <- as.matrix(X_common)
  cn <- colnames(X)
  if (!is.numeric(X) || nrow(X) != n_obs || any(!is.finite(X))) {
    stop(fn_name, "(): 'X_common' must be a finite numeric matrix with one ",
         "row per observation (", n_obs, ").", call. = FALSE)
  }
  if (is.null(cn) || anyNA(cn) || any(!nzchar(cn)) || anyDuplicated(cn)) {
    stop(fn_name, "(): 'X_common' must have unique, non-empty column names.",
         call. = FALSE)
  }
  if (!has_pf) {
    stop(fn_name, "(): there are common effects (", paste(cn, collapse = ", "),
         ") but 'pfamily_list' has no '.commonef' element for their prior. ",
         "Use pfamily_list(Prior_Setup_GLMM(...)), or add ",
         "'.commonef' = dNormal(mu, Sigma).", call. = FALSE)
  }
  if (!inherits(pf_c, "pfamily") || !identical(pf_c$pfamily, "dNormal")) {
    stop(fn_name, "(): pfamily_list$.commonef must be a dNormal() prior.",
         call. = FALSE)
  }
  mu <- pf_c$prior_list$mu
  mu_nms <- if (is.matrix(mu)) rownames(mu) else names(mu)
  mu <- as.numeric(mu)
  Sigma <- as.matrix(pf_c$prior_list$Sigma)
  if (length(mu) != p || !identical(dim(Sigma), c(p, p))) {
    stop(fn_name, "(): pfamily_list$.commonef must have a mean of length ", p,
         " and a ", p, " x ", p, " covariance (one per common effect: ",
         paste(cn, collapse = ", "), ").", call. = FALSE)
  }
  if (!is.null(mu_nms) && all(nzchar(mu_nms))) {
    if (!setequal(mu_nms, cn)) {
      stop(fn_name, "(): the names of pfamily_list$.commonef (",
           paste(mu_nms, collapse = ", "), ") do not match the common effects (",
           paste(cn, collapse = ", "), ").", call. = FALSE)
    }
    ord <- match(cn, mu_nms)
    mu <- mu[ord]
    Sigma <- Sigma[ord, ord, drop = FALSE]
  }
  Sigma <- 0.5 * (Sigma + t(Sigma))
  if (inherits(try(chol(Sigma), silent = TRUE), "try-error")) {
    stop(fn_name, "(): the covariance of pfamily_list$.commonef must be ",
         "positive definite.", call. = FALSE)
  }
  names(mu) <- cn
  dimnames(Sigma) <- list(cn, cn)
  pf_c$prior_list$mu <- matrix(mu, ncol = 1L, dimnames = list(cn, NULL))
  pf_c$prior_list$Sigma <- Sigma
  list(pfamily_list = pfamily_list, X_common = X,
       prior = list(mu = mu, Sigma = Sigma), pfamily = pf_c, p = p)
}

#' Stop on a route that does not use the common effects yet
#' @noRd
.rLMM_stop_commonef_route <- function(fn_name, route) {
  stop(fn_name, "(): common effects are supported by the exact Gaussian ",
       "routes (fixed sigma^2 with sim_method = \"DEFAULT\", and a pooled ",
       "dGamma() sigma^2), not by ", route, " yet.", call. = FALSE)
}

#' Record the checked common effects on an engine's input list
#' @noRd
.rLMM_attach_commonef <- function(inp, ce) {
  if (ce$p > 0L) {
    inp$X_common <- ce$X_common
    inp$commonef_prior <- ce$prior
    inp$commonef_pfamily <- ce$pfamily
  }
  inp
}
