## Internal glmmTMB reference-fit helpers for model_setup() /
## Prior_Setup_GLMM().  A glmmTMB::glmmTMB() reference model replaces the lme4
## merMod reference (i) when dispformula requests per-group measurement
## dispersion (see inst/DGAMMA_LIST_MARGINAL_AND_BOUNDS.md), and (ii) for all
## non-Gaussian families (binomial, poisson, Gamma).  For those, comparisons
## of lme4::glmer() and glmmTMB on the package demos
## (data-raw/compare_lme4_glmmTMB_reference.R) showed:
##   - canonical links (binomial logit, poisson log): identical fits;
##   - non-canonical links (probit, cloglog): glmmTMB reaches a higher
##     Laplace log-likelihood and converges without warnings, where glmer's
##     default optimizer can stop short (probit), leaving too-small
##     Hessian-based standard errors;
##   - Gamma: glmer reports a moment-type dispersion that it does not use in
##     its own conditional modes, while glmmTMB estimates it by maximum
##     likelihood and uses it consistently.
## Gaussian models keep lme4::lmer() (REML), which is exact there, except
## under frequency weights with non-unit weights: lmer() reads weights as
## precision weights, while glmmTMB's own 'weights' are frequency weights, so
## glmmTMB with weights = w is then the reference (equal to the fit on the data
## with each row repeated w_i times).

## Families whose prior calibration uses a glmmTMB reference fit even with a
## pooled dispformula (~1).
#' @noRd
.lmebayes_glmmtmb_reference_families <- function() c("binomial", "poisson", "Gamma")

## Does this family / dispformula / weight convention calibrate from glmmTMB?
#' @noRd
.lmebayes_uses_glmmtmb_reference <- function(family, dispformula_kind,
                                             weight_type = "precision",
                                             weights = NULL) {
  gaussian <- identical(family$family, "gaussian")
  freq_w <- identical(weight_type, "frequency") && !is.null(weights) &&
    any(as.numeric(weights) != 1)
  (gaussian && (identical(dispformula_kind, "group") || freq_w)) ||
    family$family %in% .lmebayes_glmmtmb_reference_families()
}

## Rewrite lme4's uncorrelated '(a || g)' random-effects terms as glmmTMB's
## 'diag(a | g)', so the glmmTMB reference fits the same covariance structure
## (one diagonal block per grouping factor) whatever glmmTMB version is used.
#' @noRd
.lmebayes_glmmtmb_formula <- function(formula) {
  rewrite <- function(e) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("(")) && is.call(e[[2L]]) &&
        identical(e[[2L]][[1L]], as.name("||"))) {
      inner <- e[[2L]]
      return(call("diag", call("|", inner[[2L]], inner[[3L]])))
    }
    if (identical(e[[1L]], as.name("||"))) {
      return(call("diag", call("|", e[[2L]], e[[3L]])))
    }
    for (i in seq_along(e)[-1L]) {
      if (!is.null(e[[i]])) e[[i]] <- rewrite(e[[i]])
    }
    e
  }
  out <- formula
  out[[length(out)]] <- rewrite(formula[[length(formula)]])
  out
}

## Classify 'dispformula' as "pooled" (~1) or "group" (~<group_name>, matching
## the random-effects grouping factor exactly). Shared by model_setup()
## (gates whether it fits and stores design$glmmTMB_fit) and
## Prior_Setup_GLMM() (gates the analogous, fragile per-group
## within-group-regression calibration in
## .lmebayes_calibrate_ing_prior_measurement_group()). Mirrors
## lmebayes:::.lmebayes_validate_dispformula(), which performs the analogous
## check against the resolved dispersion_ranef mode at lmerb()/glmerb() time;
## the dispformula arguments across all three functions are independent and
## must be kept consistent by the caller.
#' @keywords internal
#' @noRd
.lmebayes_dispformula_kind <- function(dispformula, group_name) {
  if (!inherits(dispformula, "formula") || length(dispformula) != 2L) {
    stop(
      "'dispformula' must be a one-sided formula, either ~1 (pooled) or ~",
      group_name, " (per-group).",
      call. = FALSE
    )
  }
  vars <- all.vars(dispformula)
  if (length(vars) == 0L) {
    return("pooled")
  }
  if (length(vars) == 1L && identical(vars, group_name)) {
    return("group")
  }
  stop(
    "'dispformula' must be ~1 (pooled) or ~", group_name,
    " (per-group, matching the random-effects grouping factor); got ",
    deparse(dispformula), ".",
    call. = FALSE
  )
}

#' Fit a \code{glmmTMB::glmmTMB()} reference model with per-group residual
#' dispersion.
#'
#' Used by \code{\link{Prior_Setup_GLMM}} as the calibration reference
#' (fixed effects, RE variances, per-group coefficients and dispersion) when
#' \code{dispformula} requests per-group measurement dispersion. The
#' lme4-embedded \code{lmer}/\code{glmer} reference fit
#' (\code{design$lmer} / \code{design$glmer}) is fit separately and
#' unconditionally by \code{\link{model_setup}} for backward compatibility.
#'
#' @param formula Mixed-model formula (same as \code{Prior_Setup_GLMM}).
#' @param data Data frame.
#' @param family A \code{\link[stats]{family}} object.
#' @param dispformula One-sided formula for \code{glmmTMB}'s dispersion model.
#' @param REML Logical, passed to \code{glmmTMB}.
#' @param control Optional \code{glmmTMB::glmmTMBControl()}; omitted (glmmTMB
#'   default) when \code{NULL}.
#' @param ... Passed to \code{glmmTMB::glmmTMB()}.
#' @param weight_type How \code{weights} (in \code{...}) are read. glmmTMB's
#'   own \code{weights} are frequency weights; for \code{"precision"} (the
#'   mixed-model default, as in \code{lmer()}) see
#'   \code{.lmebayes_glmmtmb_precision_args()}.
#' @return A fitted \code{"glmmTMB"} object. Under precision weights with a
#'   Gaussian family it carries \code{attr(, "lmebayes_sigma2_scale")}, used
#'   by \code{.lmebayes_glmmtmb_group_sigma2()}.
#' @keywords internal
#' @noRd
.lmebayes_fit_glmmtmb_reference <- function(
    formula, data, family, dispformula, REML = TRUE, control = NULL, ...,
    weight_type = "precision"
) {
  dots <- list(...)
  ## glmmTMB() has no 'subset' argument: apply it here, to the data and to
  ## full-length weight / offset vectors, so the reference uses the same rows
  ## as the design and the lme4 fit.
  sub <- .lmebayes_glmmtmb_apply_subset(data, dots)
  data <- sub$data
  dots <- sub$dots
  prec <- .lmebayes_glmmtmb_precision_args(formula, data, family, dispformula,
                                           dots, weight_type)
  data <- prec$data
  dispformula <- prec$dispformula
  dots <- prec$dots
  tmb_args <- c(
    list(
      formula     = .lmebayes_glmmtmb_formula(formula),
      data        = data,
      family      = family,
      dispformula = dispformula,
      ## REML only for Gaussian models; maximum likelihood otherwise
      ## (matching glmer, which has no REML criterion).
      REML        = isTRUE(REML) && identical(family$family, "gaussian")
    ),
    if (!is.null(control)) list(control = control),
    dots
  )
  fit <- do.call(glmmTMB::glmmTMB, tmb_args)
  if (!is.null(prec$sigma2_scale)) {
    attr(fit, "lmebayes_sigma2_scale") <- prec$sigma2_scale
  }

  ## do.call() builds fit$call with 'data'/'family' bound to the *literal*
  ## objects passed in tmb_args (not symbols referencing a variable in some
  ## calling frame), because tmb_args$data/tmb_args$family are already-
  ## realized R objects, not unevaluated expressions. glmmTMB's own
  ## print.summary.glmmTMB() deparses fit$call$data (and $family) to build
  ## its "Data:"/family header lines, so without this, printing summary()
  ## on the returned fit dumps the *entire* data.frame (and the full
  ## family() object) inline instead of showing a short symbol. Overwrite
  ## just the display-facing 'call' slot with placeholder symbols; this
  ## does not touch fit$frame or any other component actually used for
  ## inference (vcov(), fixef(), predict(), etc. all read from those, not
  ## from fit$call).
  if (!is.null(fit$call)) {
    fit$call$data   <- quote(data)
    fit$call$family <- quote(family)
  }
  fit
}

## Apply a 'subset' (logical or row indices into 'data') before calling
## glmmTMB(), which has no such argument. Weight and offset vectors of the full
## data's length are subset alongside; anything else is left as is.
#' @noRd
.lmebayes_glmmtmb_apply_subset <- function(data, dots) {
  s <- dots$subset
  dots$subset <- NULL
  if (is.null(s)) return(list(data = data, dots = dots))
  n <- nrow(data)
  keep <- if (is.logical(s)) {
    s <- rep_len(s, n)
    !is.na(s) & s
  } else {
    seq_len(n) %in% as.integer(s)
  }
  for (nm in c("weights", "offset")) {
    v <- dots[[nm]]
    if (!is.null(v) && is.atomic(v) && length(v) == n) dots[[nm]] <- v[keep]
  }
  list(data = data[keep, , drop = FALSE], dots = dots)
}

## glmmTMB's 'weights' are frequency weights (each observation's
## log-likelihood is multiplied by its weight). The mixed-model samplers use
## precision weights (observation i has dispersion phi / w_i, as in lmer()),
## so under weight_type = "precision" the reference is built without them
## (DESIGN_weights_conventions.md, section 11.3):
##
## * Gaussian: the weights are rescaled to average 1 -- within each group for
##   a per-group dispformula, overall otherwise -- and passed as glmmTMB
##   weights. That likelihood equals the precision-weighted one with
##   sigma^2 = wbar * sigma*^2 (wbar the group's, or overall, mean weight):
##   identical fixed effects, random-effect variances and conditional modes;
##   only the dispersion is rescaled (returned as "lmebayes_sigma2_scale").
##   (A dispersion offset -log(w) / -0.5 log(w) is equivalent in theory, but
##   its scale changed in glmmTMB 1.1.9 and the fits proved unreliable.)
## * Gamma: no weights; the dispersion model gets offset(log(w)) on glmmTMB's
##   log-shape scale (shape_i = w_i / phi), so sigma(fit)^2 is phi for a unit
##   weight. Verified against direct maximum likelihood (glmmTMB 1.1.8 and
##   1.1.14).
## * binomial / Poisson: unchanged (trials / exposure; no dispersion).
#' @noRd
.lmebayes_glmmtmb_precision_args <- function(formula, data, family, dispformula,
                                             dots, weight_type) {
  out <- list(data = data, dispformula = dispformula, dots = dots,
              sigma2_scale = NULL)
  if (!identical(weight_type, "precision") || is.null(dots$weights) ||
      !family$family %in% c("gaussian", "Gamma")) {
    return(out)
  }
  n <- nrow(data)
  w <- rep_len(as.numeric(dots$weights), n)
  .glmbayes_check_positive_weights(w, "glmmTMB reference fit")
  if (all(w == 1)) {
    return(out)
  }
  out$dots$weights <- NULL

  if (identical(family$family, "Gamma")) {
    out$data[[".lmebayes_logw"]] <- log(w)
    rhs <- paste(deparse(dispformula[[2L]]), collapse = " ")
    out$dispformula <- stats::as.formula(
      paste("~", rhs, "+ offset(.lmebayes_logw)"),
      env = environment(dispformula)
    )
    return(out)
  }

  ## Gaussian: rows actually used (subset, complete cases) set the means.
  used <- rep(TRUE, n)
  if (!is.null(dots$subset)) {
    s <- dots$subset
    used <- if (is.logical(s)) rep_len(s, n) else seq_len(n) %in% s
  }
  vars <- intersect(all.vars(formula), names(data))
  if (length(vars)) {
    used <- used & stats::complete.cases(data[, vars, drop = FALSE])
  }
  gvar <- all.vars(dispformula)
  if (length(gvar) == 1L && gvar %in% names(data)) {
    g <- as.character(data[[gvar]])
    wbar_g <- tapply(w[used], g[used], mean)
    scale_i <- unname(wbar_g[g])
    scale_i[is.na(scale_i)] <- 1
    out$sigma2_scale <- wbar_g
  } else {
    wbar <- mean(w[used])
    scale_i <- rep(wbar, n)
    out$sigma2_scale <- wbar
  }
  out$dots$weights <- w / scale_i
  out
}

## Return character issue messages when a glmmTMB fit failed to converge
## (nlminb convergence code != 0) or has a non-positive-definite Hessian.
## Empty character() = OK. Mirrors .lmebayes_mer_convergence_issues().
#' @noRd
.lmebayes_glmmtmb_convergence_issues <- function(fit, label = "reference fit") {
  if (is.null(fit)) {
    return(sprintf("%s: fit is NULL", label))
  }
  if (!inherits(fit, "glmmTMB")) {
    return(sprintf("%s: not a glmmTMB object", label))
  }
  issues <- character(0)
  conv_code <- fit$fit$convergence
  if (!is.null(conv_code) && !identical(as.numeric(conv_code), 0)) {
    issues <- c(
      issues,
      sprintf("%s: optimizer did not converge (convergence = %s)", label, conv_code)
    )
  }
  pd_hess <- fit$sdr$pdHess
  if (!is.null(pd_hess) && !isTRUE(pd_hess)) {
    issues <- c(
      issues,
      sprintf("%s: Hessian is not positive-definite (pdHess = FALSE)", label)
    )
  }
  issues
}

## Dispatch helpers so downstream calibration code can treat a merMod or a
## glmmTMB reference fit uniformly.
#' @noRd
.lmebayes_reference_fixef <- function(fit) {
  if (inherits(fit, "glmmTMB")) {
    glmmTMB::fixef(fit)$cond
  } else {
    lme4::fixef(fit)
  }
}

#' @noRd
.lmebayes_reference_vcov <- function(fit) {
  ## glmmTMB does not export its own vcov(); vcov.glmmTMB is a registered
  ## S3 method on the stats::vcov generic (returns a $cond/$disp/... list).
  if (inherits(fit, "glmmTMB")) {
    as.matrix(stats::vcov(fit)$cond)
  } else {
    as.matrix(stats::vcov(fit))
  }
}

## Check the reference fit's fixed-effect covariance before it sets the prior
## covariances.  For lme4 fits, vcov() is by default built from a numerical
## Hessian at the point where the optimizer stopped; when that point is not
## quite the optimum, the Hessian can be badly off (a probit glmer fit gave
## standard errors 30-50 times too small, and so a far too strong "weak"
## prior).  The RX-based covariance (vcov(fit, use.hessian = FALSE)) does not
## use numerical derivatives.  If any standard error differs by more than a
## factor 'tol', warn and use the covariance with the larger standard errors
## (the weaker prior).  Returns list(V, source, se_ratio).
#' @noRd
.lmebayes_reference_vcov_check <- function(fit, V, label = "reference fit",
                                           tol = 2) {
  out <- list(V = V, source = "default vcov()", se_ratio = NULL)
  if (!inherits(fit, "merMod")) {
    return(out)
  }
  V_rx <- tryCatch(
    as.matrix(suppressWarnings(stats::vcov(fit, use.hessian = FALSE))),
    error = function(e) NULL
  )
  if (is.null(V_rx) || !identical(dim(V_rx), dim(V))) {
    return(out)
  }
  se_def <- sqrt(diag(V))
  se_rx  <- sqrt(diag(V_rx))
  ratio  <- stats::setNames(se_def / se_rx, rownames(V))
  out$se_ratio <- ratio
  bad <- !is.finite(ratio) | ratio > tol | ratio < 1 / tol
  if (!any(bad)) {
    out$source <- "default vcov() (agrees with RX)"
    return(out)
  }
  use_rx <- any(!is.finite(se_def)) ||
    mean(log(se_rx)) > mean(log(se_def))
  warning(
    label, ": the default (Hessian-based) and RX-based fixed-effect standard ",
    "errors differ by more than a factor of ", tol, " (ratio ",
    paste(sprintf("%s = %.3g", names(ratio), ratio), collapse = ", "),
    "). The numerical Hessian is probably unreliable; the ",
    if (use_rx) "RX-based" else "Hessian-based",
    " covariance (larger standard errors, weaker prior) is used for the ",
    "prior covariances. Check the reference fit, e.g. with lme4::allFit().",
    call. = FALSE
  )
  out$V <- if (use_rx) V_rx else V
  dimnames(out$V) <- dimnames(V)
  out$source <- if (use_rx) {
    "RX-based vcov (Hessian-based disagreed)"
  } else {
    "default vcov() (RX-based disagreed)"
  }
  out
}

## coef(merMod) and coef.glmmTMB(fit)$cond both return a named list, one
## data.frame per grouping factor, in the same layout (rows = levels, columns
## = RE coefficient names); this returns that list uniformly. coef.glmmTMB is
## a registered S3 method on the stats::coef generic, not a glmmTMB export.
#' @noRd
.lmebayes_reference_coef <- function(fit) {
  if (inherits(fit, "glmmTMB")) {
    stats::coef(fit)$cond
  } else {
    stats::coef(fit)
  }
}

## Dispatch to the correct extractor (merMod vs glmmTMB) for a reference fit
## that may be either, depending on the caller's dispformula. Used by
## lmebayes's summary.lmerb() call sites, which read the reference fit via
## .lmerb_reference_fit() -- that may now return object$glmmTMB (per-group
## dispersion) instead of object$lmer/object$glmer, and the two fit types
## need different extractors (extract_mer_variance_components() hard-stops
## on a non-merMod fit).
#' @keywords internal
#' @noRd
.lmebayes_extract_reference_variance_components <- function(
    fit, groupef.names, group_name = NULL
) {
  if (inherits(fit, "glmmTMB")) {
    if (is.null(group_name)) {
      stop(
        "'group_name' is required to extract variance components from a ",
        "glmmTMB fit.",
        call. = FALSE
      )
    }
    return(extract_glmmtmb_variance_components(fit, groupef.names, group_name))
  }
  extract_mer_variance_components(fit, groupef.names)
}

#' Extract random-effect variance components from a glmmTMB reference fit
#'
#' Mirrors \code{\link{extract_mer_variance_components}} for a
#' \code{glmmTMB} fit: reads \code{RE} standard deviations from
#' \code{glmmTMB::VarCorr(fit)$cond[[group_name]]}'s \code{"stddev"}
#' attribute. The residual (observation-level) variance is not a single
#' scalar under a per-group \code{dispformula} and is reported as \code{NA}
#' here; see \code{\link{.lmebayes_glmmtmb_group_sigma2}} for the per-group
#' values.
#'
#' @param fit A fitted \code{"glmmTMB"} object.
#' @param groupef.names Random coefficient names (as in
#'   \code{design$groupef.names}).
#' @param group_name Name of the random-effects grouping factor.
#' @return List with \code{varcorr} (raw \code{VarCorr.glmmTMB} object),
#'   \code{Psi} (named numeric vector, one entry per \code{groupef.names}),
#'   and \code{dispersion} (\code{NA_real_}).
#' @keywords internal
#' @noRd
extract_glmmtmb_variance_components <- function(fit, groupef.names, group_name) {
  if (!inherits(fit, "glmmTMB")) {
    stop("fit must be a glmmTMB object.", call. = FALSE)
  }

  vc    <- glmmTMB::VarCorr(fit)
  ## One block per grouping factor for diag(); an expanded '||' term can
  ## instead give several blocks named group_name, group_name.1, ...
  blk_names <- names(vc$cond)
  hit <- blk_names == group_name |
    startsWith(blk_names, paste0(group_name, "."))
  if (!any(hit)) {
    stop(
      "Could not find grouping factor '", group_name,
      "' in glmmTMB VarCorr(fit)$cond.",
      call. = FALSE
    )
  }
  sd_vec <- unlist(lapply(vc$cond[hit], function(b) attr(b, "stddev")),
                   use.names = FALSE)
  names(sd_vec) <- unlist(lapply(vc$cond[hit], function(b) names(attr(b, "stddev"))),
                          use.names = FALSE)
  missing_coefs <- setdiff(groupef.names, names(sd_vec))
  if (length(missing_coefs) > 0L) {
    stop(
      "Could not find variance components for: ",
      paste(missing_coefs, collapse = ", "),
      call. = FALSE
    )
  }

  Psi <- (sd_vec[groupef.names])^2
  names(Psi) <- groupef.names

  list(varcorr = vc, Psi = Psi, dispersion = NA_real_)
}

#' Per-group observation-level dispersion from a glmmTMB reference fit
#'
#' Reads \code{predict(fit, type = "disp")} (constant within each level of
#' \code{group_name} when \code{dispformula = ~group_name}) and aggregates by
#' group. \code{predict(type = "disp")} returns the residual standard
#' deviation (\code{sigma()} scale) in both glmmTMB parameterizations (before
#' and after 1.1.9), so it is squared; it used to be returned unsquared. A fit
#' built with precision weights rescaled within groups (see
#' \code{.lmebayes_glmmtmb_precision_args()}) is mapped back with its
#' \code{"lmebayes_sigma2_scale"}.
#'
#' @param fit A fitted \code{"glmmTMB"} object with a per-group
#'   \code{dispformula}.
#' @param group_name Name of the random-effects grouping factor.
#' @param group_levels Character vector of group levels, in the desired
#'   output order.
#' @return Named numeric vector (length \code{length(group_levels)}) of
#'   per-group residual variances \eqn{\sigma^2_j}.
#' @keywords internal
#' @noRd
.lmebayes_glmmtmb_group_sigma2 <- function(fit, group_name, group_levels) {
  if (!inherits(fit, "glmmTMB")) {
    stop("fit must be a glmmTMB object.", call. = FALSE)
  }

  disp_hat <- stats::predict(fit, type = "disp")^2
  grp      <- as.character(stats::model.frame(fit)[[group_name]])
  scale_g  <- attr(fit, "lmebayes_sigma2_scale")

  sigma2_group <- vapply(group_levels, function(lev) {
    vals <- disp_hat[grp == lev]
    if (length(vals) == 0L) {
      return(NA_real_)
    }
    if (diff(range(vals)) > sqrt(.Machine$double.eps) * max(abs(vals), 1)) {
      warning(
        "glmmTMB per-observation dispersion is not constant within group '",
        lev, "'; using the mean.",
        call. = FALSE
      )
    }
    s <- if (!is.null(scale_g) && !is.null(names(scale_g)) && lev %in% names(scale_g)) {
      as.numeric(scale_g[[lev]])
    } else if (length(scale_g) == 1L) {
      as.numeric(scale_g)
    } else {
      1
    }
    mean(vals) * s
  }, numeric(1L))

  stats::setNames(sigma2_group, group_levels)
}
