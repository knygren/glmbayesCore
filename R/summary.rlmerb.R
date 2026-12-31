#' Summarizing Bayesian mixed model distribution functions
#'
#' These functions are \code{\link{methods}} for class \code{rlmerb},
#' \code{rglmerb}, or \code{summary.rlmerb} objects, following the layout of
#' \code{\link[glmbayesCore]{summary.rglmb}} extended to the two-block mixed
#' model: Block~2 (population/level-2) tables are reported per random-effects
#' component, and Block~1 (group-level) effects are summarized in aggregate.
#' \code{summary.rglmerb} uses the same builder as \code{summary.rlmerb}.
#'
#' @details
#' Like \code{\link[glmbayesCore]{summary.rglmb}}, which fits its own
#' \code{\link[stats]{glm}} maximum-likelihood reference, this method computes
#' its reference comparison internally from the \code{\link{model_setup}}
#' object carried on the fit --- nothing needs to be supplied by the caller.
#'
#' The reference is the classical fit stored on the \code{model_setup()}
#' design (\code{object$design}), whatever the source of the priors
#' (\code{\link{Prior_Setup_GLMM}} or supplied directly): the
#' \code{glmmTMB} fit (\code{design$glmmTMB_fit}) for binomial, Poisson and
#' Gamma models and for Gaussian models with per-group dispersion, and
#' otherwise the \code{lmer} fit.  This is the fit
#' \code{\link{Prior_Setup_GLMM}} calibrates its default priors from.  With
#' \code{model_setup(fit_mer = FALSE)} there is no reference fit, and the
#' reference columns are \code{NA}.  The reference columns are labelled with that fit's name
#' (\code{"glmmTMB"}, \code{"lmer"} or \code{"glmer"}; below written
#' \emph{ref}), and \code{reference_label} records it.  Its fixed effects
#' are on a different footing from the Block~2 hyperparameters: \eqn{\gamma}
#' is indexed by (random-effect component, level-2 parameter), whereas the
#' reference fit reports one flat coefficient vector. The two are put on a
#' common footing before being tabulated (see \sQuote{Reference
#' correspondence} below), so the \emph{ref} column is the coefficient that
#' estimates the same quantity, not merely one with a similar name.
#'
#' For an \code{rglmerb} fit, the stored draws come from the ridged target
#' at \code{rwt}. By default the posterior means, SDs, Monte Carlo errors,
#' tail probabilities and percentiles are importance-weighted back to the
#' \code{rwt = 0} posterior with the weights in \code{object$ridge_weights}.
#' Fits without importance weights (\code{gaussian()}, or
#' \code{simulate = FALSE}) are summarized unweighted whatever
#' \code{ridge_weights} is set to.
#'
#' @section Reference correspondence:
#' Writing \eqn{k} for the random-effect component and \eqn{p} for the level-2
#' parameter within that component, \eqn{\gamma_{k,p}} maps to a reference-fit
#' fixed effect as follows:
#' \describe{
#'   \item{\eqn{k} and \eqn{p} both the intercept}{the reference intercept.}
#'   \item{\eqn{p} the intercept, \eqn{k} a slope}{the main effect \eqn{k}: the
#'     average of the random slope \eqn{k} across groups.}
#'   \item{\eqn{k} the intercept, \eqn{p} a covariate}{the main effect \eqn{p}:
#'     a group-level predictor of the random intercept.}
#'   \item{both \eqn{k} and \eqn{p} slopes}{the cross-level interaction
#'     \eqn{p{:}k}, since \eqn{p} moderates the random slope \eqn{k}. The
#'     interaction column recorded in
#'     \code{model_setup()$popef.moderation} is used when available, and the
#'     \eqn{p{:}k} / \eqn{k{:}p} orderings are tried otherwise.}
#' }
#' Coefficients with no counterpart are reported as \code{NA} rather than
#' matched approximately.
#'
#' @param object An object of class \code{"rlmerb"} or \code{"rglmerb"}.
#' @param groups Optional character vector of grouping levels for which to
#'   include a per-group Block~1 detail table. When \code{NULL} (default) only
#'   the aggregate \code{groupef_overview} is returned.
#' @param ridge_weights For \code{summary.rglmerb}, which importance weights
#'   to apply: \code{"psis"} (default; Pareto-smoothed, falling back to the
#'   raw weights when smoothing was not possible), \code{"raw"} (the
#'   normalized \code{exp(rwt * h)} weights), or \code{"none"} (the ridged
#'   draws as stored).
#' @param x An object of class \code{"summary.rlmerb"}.
#' @param digits The number of significant digits to use when printing.
#' @param \ldots Additional optional arguments.
#'
#' @return \code{summary.rlmerb} returns an object of class
#'   \code{"summary.rlmerb"}, a list with components:
#'   \item{call, formula}{The originating call and model formula.}
#'   \item{n}{Integer number of stored draws.}
#'   \item{sim_method_used, method, draw_engine}{Character labels for the
#'     engine that produced the draws.}
#'   \item{m_convergence, lambda_star}{Sweeps per stored draw, and the
#'     convergence rate \eqn{\lambda^*}{lambda*} (both \code{NULL} for the
#'     exact iid route).}
#'   \item{n_obs, n_groups, group_name, groupef.names}{Design dimensions.}
#'   \item{reference_label}{Name of the reference fit: \code{"glmmTMB"},
#'     \code{"lmer"} or \code{"glmer"} (see Details).}
#'   \item{varcor}{The reference fit's variance-correlation object.}
#'   \item{popef}{Named list, one entry per random-effect component, each a
#'     list of matrices \code{coefficients0} (\code{Prior Mean},
#'     \code{Prior.sd}, \emph{ref}, \emph{ref}\code{.se}), \code{coefficients}
#'     (\code{Post.Mode}, \code{Post.Mean}, \code{Post.Sd}, \code{MC Error},
#'     \code{Pr(Prior_tail)}) and \code{Percentiles}.}
#'   \item{popef_prior_overview, popef_overview, popef_percentiles_overview}{
#'     The same three tables stacked across components, with rows named
#'     \code{component::parameter}.}
#'   \item{tau2_prior_overview, tau2_overview, tau2_percentiles_overview}{
#'     Block~2 variance components \eqn{\tau^2_k}{tau^2_k}. In this package
#'     every population component is \code{dNormal}, so these values are
#'     the known variances. The prior overview compares them with the
#'     reference-fit estimate (columns \emph{ref} and \emph{ref}\code{ SD}).
#'     A \code{Residual} row for the observation variance or dispersion
#'     \eqn{\sigma^2}{sigma^2} is appended when it is pooled; for Gamma
#'     models its reference value is \code{glmmTMB}'s maximum-likelihood
#'     dispersion.
#'     Estimated between-group variances are not supported yet.}
#'   \item{sigma2_group_overview}{Per-group \eqn{\sigma^2}{sigma^2} table when
#'     the measurement dispersion is per-group, otherwise \code{NULL}.}
#'   \item{groupef_overview}{Distribution of the Block~1 posterior modes
#'     across groups, per component.}
#'   \item{groupef_groups}{Per-group detail for the levels named in
#'     \code{groups}, or \code{NULL}.}
#'   \item{any_non_normal}{\code{TRUE} when any Block~2 component uses a
#'     non-\code{dNormal} prior. Mixed-model fits from this package keep
#'     this \code{FALSE}.}
#'   \item{dic}{\code{c(Dbar, pD, DIC)}: the conditional DIC from the
#'     observation-level deviance (see \code{\link{extractAIC.rlmerb}}),
#'     with the same draw weights as the tables.}
#'   \item{commonef}{For a Gaussian fit with common effects
#'     (\code{design$X_common}): a list with \code{coefficients0} (prior and
#'     reference-fit columns), \code{coefficients} and \code{Percentiles},
#'     laid out like the population effects; \code{NULL} otherwise.}
#'   \item{ridge_weights, weighting}{For an \code{rglmerb} fit summarized with
#'     importance weights: the weighting mode (\code{"psis"}, \code{"raw"}
#'     or \code{"none"}) and a list describing the weights (\code{mode},
#'     \code{type}, \code{applied}, \code{rwt}, \code{n}, \code{ess},
#'     \code{k_hat}, \code{tv}). Both \code{NULL} for an \code{rlmerb} fit.}
#'
#'   \code{print.summary.rlmerb} returns its argument invisibly and is called
#'   for the side effect of printing.
#'
#' @seealso \code{\link{rlmerb}}, \code{\link{rglmerb}},
#'   \code{\link{model_setup}}, \code{\link{Prior_Setup_GLMM}},
#'   \code{\link[glmbayesCore]{summary.rglmb}}
#' @name summary.rlmerb
#' @family mixedmodelfuns
#' @example inst/examples/Ex_rlmerb.R
#' @export
#' @method summary rlmerb
summary.rlmerb <- function(object, groups = NULL, ...) {
  .lmebayes_summary_rlmerb_build(object, groups = groups)
}

## Builds the summary.rlmerb object. `w` holds normalized importance weights,
## one per stored draw (NULL for plain draws); `weighting` describes them for
## printing (see .lmebayes_weighting_line()).
#' @noRd
.lmebayes_summary_rlmerb_build <- function(object, groups = NULL, w = NULL,
                                           weighting = NULL) {

  if (!inherits(object, c("rlmerb", "rglmerb"))) {
    stop("'object' must be an rlmerb or rglmerb fit.", call. = FALSE)
  }

  design <- object$design
  prior  <- object$prior
  if (is.null(design) || is.null(prior)) {
    stop(
      "'object' is missing its design/prior components; summary() needs the ",
      "fit as returned by rlmerb()/rglmerb().",
      call. = FALSE
    )
  }

  re_names <- design$groupef.names
  n_draws  <- nrow(object$popef[[re_names[1L]]])
  ci       <- object$convergence_info
  ref      <- .lmebayes_design_reference(design)

  popef_parts <- stats::setNames(
    lapply(re_names, function(k) {
      .lmebayes_popef_component_summary(object, k, n_draws = n_draws, w = w)
    }),
    re_names
  )
  if (!is.null(w) && length(w) != n_draws) {
    stop("'w' must have one weight per stored draw.", call. = FALSE)
  }

  res <- list(
    call            = object$call,
    formula         = design$formula,
    n               = n_draws,
    sim_method_used = if (!is.null(ci)) ci$sim_method_used else NULL,
    method          = if (!is.null(ci)) ci$method else NULL,
    draw_engine     = if (!is.null(ci)) ci$draw_engine else NULL,
    m_convergence   = object$m_convergence,
    lambda_star     = if (!is.null(ci)) ci$lambda_star else NULL,
    n_obs           = length(design$y),
    n_groups        = nlevels(design$group),
    group_name      = design$group_name,
    groupef.names   = re_names,
    reference_label = ref$label,
    varcor          = ref$varcor,
    dispersion_mode = prior$dispersion_mode,
    any_non_normal  = isTRUE(object$any_non_normal) ||
      isTRUE(prior$any_non_normal),

    popef                      = popef_parts,
    popef_prior_overview       = .lmebayes_stack_popef(popef_parts,
                                                       "coefficients0"),
    popef_overview             = .lmebayes_stack_popef(popef_parts,
                                                       "coefficients"),
    popef_percentiles_overview = .lmebayes_stack_popef(popef_parts,
                                                       "Percentiles"),

    tau2_prior_overview       = .lmebayes_tau2_prior_overview(object),
    tau2_overview             = .lmebayes_tau2_overview(object, n_draws, w = w),
    tau2_percentiles_overview = .lmebayes_tau2_percentiles_overview(object,
                                                                    w = w),
    sigma2_group_overview     = .lmebayes_sigma2_group_overview(object, w = w),

    commonef         = .lmebayes_commonef_summary(object, n_draws = n_draws,
                                                  w = w),
    groupef_overview = .lmebayes_groupef_overview(object, w = w),
    ## Conditional DIC (observation-level deviance; obs_loglik.R), with the
    ## same draw weights as the tables above.
    dic              = .lmebayes_dic_vector(.lmebayes_hier_dic(object, w = w)),
    ridge_weights    = if (!is.null(weighting)) weighting$mode else NULL,
    weighting        = weighting
  )

  if (!is.null(groups) && length(groups) > 0L) {
    res$groupef_groups <- .lmebayes_groupef_groups_detail(object, groups,
                                                          w = w)
  }

  ## The tables are built with placeholder "lmer" reference columns; name
  ## them after the reference fit actually used.
  for (nm in c("popef_prior_overview", "tau2_prior_overview",
               "sigma2_group_overview")) {
    res[[nm]] <- .lmebayes_relabel_reference(res[[nm]], ref$label)
  }
  res$popef <- lapply(res$popef, function(p) {
    p$coefficients0 <- .lmebayes_relabel_reference(p$coefficients0, ref$label)
    p
  })
  if (!is.null(res$commonef)) {
    res$commonef$coefficients0 <-
      .lmebayes_relabel_reference(res$commonef$coefficients0, ref$label)
  }

  class(res) <- "summary.rlmerb"
  res
}

## Reference fit for summaries of rlmerb/rglmerb fits: the classical fit
## stored on the model_setup() design, whatever the source of the priors.
## model_setup() stores a glmmTMB fit for binomial, poisson, Gamma, and
## Gaussian with per-group dispersion (the fit Prior_Setup_GLMM() calibrates
## from), and otherwise uses the lme4 fit.  With fit_mer = FALSE there is no
## fit: 'fit' is NULL and the reference columns come out NA, labelled after
## the fit model_setup() would have used.
## Returns list(fit, label, Psi, varcor, dispersion); 'dispersion' is a
## scalar, or per-group (named by level) for per-group dispersion.
#' @noRd
.lmebayes_design_reference <- function(design) {
  tmb <- design$glmmTMB_fit
  if (inherits(tmb, "glmmTMB")) {
    vc <- tryCatch(
      extract_glmmtmb_variance_components(
        tmb, design$groupef.names, design$group_name
      ),
      error = function(e) NULL
    )
    per_group <- identical(
      tryCatch(.lmebayes_dispformula_kind(design$dispformula, design$group_name),
               error = function(e) "pooled"),
      "group"
    )
    disp <- if (per_group) {
      tryCatch(
        .lmebayes_glmmtmb_group_sigma2(tmb, design$group_name,
                                       levels(design$group)),
        error = function(e) design$dispersion
      )
    } else if (identical(design$family$family, "Gamma")) {
      stats::sigma(tmb)^2
    } else {
      design$dispersion
    }
    return(list(
      fit        = tmb,
      label      = "glmmTMB",
      Psi        = if (!is.null(vc)) vc$Psi else design$Psi,
      varcor     = if (!is.null(vc)) vc$varcorr else design$varcorr,
      dispersion = disp
    ))
  }
  is_gaussian <- is.null(design$family) ||
    identical(design$family$family, "gaussian")
  mer <- if (is_gaussian) design$lmer else design$glmer
  label <- if (is_gaussian) {
    "lmer"
  } else if (!is.null(mer)) {
    "glmer"   # glmmTMB fit unavailable; lme4 fit present
  } else {
    "glmmTMB" # fit_mer = FALSE: nothing fitted (columns NA)
  }
  list(
    fit        = mer,
    label      = label,
    Psi        = design$Psi,
    varcor     = design$varcorr,
    dispersion = design$dispersion
  )
}

## c(Dbar, pD, DIC) from .lmebayes_hier_dic(), or NULL.
#' @noRd
.lmebayes_dic_vector <- function(d) {
  if (is.null(d)) return(NULL)
  c(Dbar = d$Dbar, pD = d$pD, DIC = d$DIC)
}

## Rename the placeholder reference columns ("lmer", "lmer SD", "lmer.se").
#' @noRd
.lmebayes_relabel_reference <- function(tab, label) {
  if (is.null(tab) || identical(label, "lmer")) {
    return(tab)
  }
  cn <- colnames(tab)
  cn[cn == "lmer"]    <- label
  cn[cn == "lmer SD"] <- paste(label, "SD")
  cn[cn == "lmer.se"] <- paste0(label, ".se")
  colnames(tab) <- cn
  tab
}

#' @rdname summary.rlmerb
#' @export
#' @method print summary.rlmerb
print.summary.rlmerb <- function(x, digits = max(3, getOption("digits") - 3),
                                 ...) {

  cat("Call\n")
  print(x$call)

  cat(sprintf(
    "\nBayesian mixed model fit based on %d draws [%s]\n",
    x$n, .lmebayes_engine_label(x)
  ))
  w_line <- .lmebayes_weighting_line(x$weighting)
  if (!is.null(w_line)) {
    cat(w_line, "\n", sep = "")
  }
  if (!is.null(x$formula)) {
    cat("Formula:", deparse1(x$formula), "\n")
  }
  cat(sprintf(
    "Number of obs: %d,  groups: %s, %d\n",
    x$n_obs, x$group_name, x$n_groups
  ))

  if (!is.null(x$varcor)) {
    ref_lab <- if (is.null(x$reference_label)) "lmer" else x$reference_label
    cat(sprintf("\nRandom effects (%s reference):\n", ref_lab))
    print(x$varcor, comp = "Std.Dev.", digits = digits)
  }

  if (!is.null(x$tau2_prior_overview)) {
    cat("\n=== Block 2 variance components (tau^2_k) ===\n")
    cat(sprintf("\nPrior and %s reference\n\n",
                if (is.null(x$reference_label)) "lmer" else x$reference_label))
    .lmebayes_print_table(x$tau2_prior_overview, digits = digits)

    ## With every component dNormal and a fixed sigma^2 nothing here is
    ## sampled, so the posterior tables would just repeat the fixed values.
    if (.lmebayes_tau2_is_sampled(x)) {
      cat("\nPosterior summaries\n\n")
      stats::printCoefmat(x$tau2_overview, digits = digits, quote = FALSE)
      cat("\nDistribution percentiles (tau^2)\n\n")
      stats::printCoefmat(x$tau2_percentiles_overview, digits = digits,
                          quote = FALSE)
    } else {
      cat("\n  (All variance components held fixed; nothing sampled.)\n")
    }
  }

  if (!is.null(x$sigma2_group_overview)) {
    cat("\n=== Block 1 measurement dispersion (sigma^2_j) ===\n\n")
    .lmebayes_print_table(x$sigma2_group_overview, digits = digits)
  }

  cat("\n=== Block 2 population effects (level-2 hyperparameters) ===\n")
  cat("\nPrior Estimates with Standard Deviations\n\n")
  stats::printCoefmat(x$popef_prior_overview, digits = digits, quote = FALSE,
                      na.print = "NA")
  cat("\nBayesian Estimates Based on", x$n, "draws\n\n")
  ## Pr(Prior_tail) is a prior/posterior conflict diagnostic, not a
  ## significance test, so it is printed without significance stars.
  stats::printCoefmat(x$popef_overview, digits = digits, quote = FALSE,
                      signif.stars = FALSE)
  cat("\nDistribution Percentiles\n\n")
  stats::printCoefmat(x$popef_percentiles_overview, digits = digits,
                      quote = FALSE)

  if (!is.null(x$commonef)) {
    cat("\n=== Common effects (same for every group) ===\n")
    cat("\nPrior Estimates with Standard Deviations\n\n")
    stats::printCoefmat(x$commonef$coefficients0, digits = digits,
                        quote = FALSE, na.print = "NA")
    cat("\nBayesian Estimates Based on", x$n, "draws\n\n")
    stats::printCoefmat(x$commonef$coefficients, digits = digits,
                        quote = FALSE, signif.stars = FALSE)
    cat("\nDistribution Percentiles\n\n")
    stats::printCoefmat(x$commonef$Percentiles, digits = digits,
                        quote = FALSE)
  }

  if (!is.null(x$dic)) {
    cat("\n=== Model fit (observation-level deviance) ===\n\n")
    cat(sprintf("Expected deviance (Dbar):             %.2f\n", x$dic[["Dbar"]]))
    cat(sprintf("Effective number of parameters (pD):  %.2f\n", x$dic[["pD"]]))
    cat(sprintf("DIC:                                  %.2f\n", x$dic[["DIC"]]))
    if (!is.null(x$weighting)) {
      cat("  (importance-weighted draws, as the tables above)\n")
    }
  }

  cat("\n=== Block 1 group effects ===\n")
  cat("\nDistribution of posterior modes across groups\n\n")
  stats::printCoefmat(x$groupef_overview, digits = digits, quote = FALSE)

  if (!is.null(x$groupef_groups)) {
    cat("\nPer-group detail (requested levels)\n\n")
    print(x$groupef_groups, digits = digits, row.names = FALSE)
  } else {
    cat(
      "\nPer-group effects: inspect fit$groupef.mode or fit$groupef, or call\n",
      "  summary(fit, groups = <level ids>) for selected groups.\n",
      sep = ""
    )
  }
  cat("\n")

  invisible(x)
}

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

#' @noRd
.lmebayes_engine_label <- function(x) {
  if (identical(x$method, "exact_iid")) {
    return("exact iid draws")
  }
  sweeps <- if (!is.null(x$m_convergence)) {
    sprintf(", %d sweeps/draw", as.integer(x$m_convergence))
  } else {
    ""
  }
  paste0("two-block Gibbs", sweeps)
}

## TRUE when at least one variance component actually varies across draws.
#' @noRd
.lmebayes_tau2_is_sampled <- function(x) {
  if (is.null(x$tau2_overview) || is.null(x$tau2_percentiles_overview)) {
    return(FALSE)
  }
  sds <- x$tau2_overview[, "Post.Sd"]
  any(is.finite(sds) & sds > 0)
}

#' @noRd
.lmebayes_print_table <- function(tab, digits) {
  if (is.null(tab) || nrow(tab) == 0L) {
    return(invisible(tab))
  }
  out <- tab
  num <- vapply(out, is.numeric, logical(1L))
  out[num] <- lapply(out[num], round, digits = digits)
  print(out, right = TRUE)
  invisible(out)
}

#' Map a Block~2 hyperparameter onto the equivalent reference fixed effect
#'
#' Cross-level moderation columns (a level-2 covariate \code{par_name}
#' moderating the random slope \code{re_name}) correspond to the interaction
#' term, not to the level-2 main effect; \code{popef.moderation} records the
#' interaction column name built by \code{\link{model_setup}}.
#'
#' @noRd
.lmebayes_reference_fixef_lookup <- function(fit, re_name, par_name,
                                             moderation = NULL) {

  if (is.null(fit)) {
    return(list(estimate = NA_real_, se = NA_real_))
  }
  fe <- tryCatch(.lmebayes_reference_fixef(fit), error = function(e) NULL)
  if (is.null(fe)) {
    return(list(estimate = NA_real_, se = NA_real_))
  }

  candidates <- if (par_name == "(Intercept)" && re_name == "(Intercept)") {
    "(Intercept)"
  } else if (par_name == "(Intercept)") {
    re_name
  } else if (re_name == "(Intercept)") {
    par_name
  } else {
    from_map <- character(0)
    if (!is.null(moderation) && nrow(moderation) > 0L) {
      hit <- moderation$random_slope == re_name &
        moderation$moderator == par_name
      if (any(hit)) {
        from_map <- unique(moderation$interaction_col[hit])
      }
    }
    c(from_map, paste0(par_name, ":", re_name), paste0(re_name, ":", par_name))
  }

  hit <- candidates[candidates %in% names(fe)]
  if (length(hit) == 0L) {
    return(list(estimate = NA_real_, se = NA_real_))
  }

  nm <- hit[1L]
  se <- tryCatch({
    V <- .lmebayes_reference_vcov(fit)
    if (nm %in% rownames(V)) sqrt(V[nm, nm]) else NA_real_
  }, error = function(e) NA_real_)

  list(estimate = unname(fe[[nm]]), se = se)
}

#' @noRd
.lmebayes_popef_component_summary <- function(object, k, n_draws, w = NULL) {

  design <- object$design
  pl_k   <- object$prior$pop.prior_list[[k]]
  draws  <- object$popef[[k]]
  par    <- colnames(draws)

  prior_mean <- as.numeric(pl_k$mu)
  prior_sd   <- sqrt(diag(as.matrix(pl_k$Sigma)))

  ref <- lapply(par, function(nm) {
    .lmebayes_reference_fixef_lookup(
      .lmebayes_design_reference(design)$fit, k, nm,
      moderation = design$popef.moderation
    )
  })

  Tab0 <- cbind(
    "Prior Mean" = prior_mean,
    "Prior.sd"   = prior_sd,
    "lmer"       = vapply(ref, `[[`, numeric(1), "estimate"),
    "lmer.se"    = vapply(ref, `[[`, numeric(1), "se")
  )
  rownames(Tab0) <- par

  post_sd <- apply(draws, 2L, .lmebayes_wsd, w = w)
  pval2 <- vapply(seq_along(par), function(j) {
    p1 <- .lmebayes_wprob_below(draws[, j], prior_mean[j], w = w)
    min(p1, 1 - p1)
  }, numeric(1))

  TAB <- cbind(
    "Post.Mode"      = as.numeric(object$popef.mode[[k]]),
    "Post.Mean"      = if (is.null(w)) {
      as.numeric(object$popef.means[[k]])
    } else {
      as.numeric(.lmebayes_wcolmeans(draws, w))
    },
    "Post.Sd"        = post_sd,
    "MC Error"       = if (is.null(w)) {
      post_sd / sqrt(n_draws)
    } else {
      apply(draws, 2L, .lmebayes_wmcse, w = w)
    },
    "Pr(Prior_tail)" = pval2
  )
  rownames(TAB) <- par

  pct <- t(apply(draws, 2L, .lmebayes_wquantile,
                 probs = c(0.01, 0.025, 0.05, 0.5, 0.95, 0.975, 0.99), w = w))
  colnames(pct) <- c("1.0%", "2.5%", "5.0%", "Median",
                     "95.0%", "97.5%", "99.0%")
  rownames(pct) <- par

  list(coefficients0 = Tab0, coefficients = TAB, Percentiles = pct)
}

## Common effects (design$X_common): prior, reference-fit estimate, and
## posterior tables in the layout of the population effects. NULL when the
## fit has none.
#' @noRd
.lmebayes_commonef_summary <- function(object, n_draws, w = NULL) {
  ## [[ ]]: $ would partial-match commonef.mode on fits without draws.
  draws <- object[["commonef"]]
  cp <- object$prior$commonef.prior
  if (is.null(draws) || is.null(cp)) {
    return(NULL)
  }
  par <- colnames(draws)
  prior_mean <- as.numeric(cp$mu[par])
  prior_sd <- sqrt(diag(as.matrix(cp$Sigma))[par])

  fit <- .lmebayes_design_reference(object$design)$fit
  fe <- if (is.null(fit)) NULL else
    tryCatch(.lmebayes_reference_fixef(fit), error = function(e) NULL)
  V <- if (is.null(fit)) NULL else
    tryCatch(.lmebayes_reference_vcov(fit), error = function(e) NULL)
  ref_est <- vapply(par, function(nm) {
    if (!is.null(fe) && nm %in% names(fe)) unname(fe[[nm]]) else NA_real_
  }, numeric(1))
  ref_se <- vapply(par, function(nm) {
    if (!is.null(V) && nm %in% rownames(V)) sqrt(V[nm, nm]) else NA_real_
  }, numeric(1))

  Tab0 <- cbind(
    "Prior Mean" = prior_mean,
    "Prior.sd"   = prior_sd,
    "lmer"       = ref_est,
    "lmer.se"    = ref_se
  )
  rownames(Tab0) <- par

  post_sd <- apply(draws, 2L, .lmebayes_wsd, w = w)
  pval2 <- vapply(seq_along(par), function(j) {
    p1 <- .lmebayes_wprob_below(draws[, j], prior_mean[j], w = w)
    min(p1, 1 - p1)
  }, numeric(1))
  post_mean <- if (is.null(w)) {
    if (!is.null(object$commonef.means)) as.numeric(object$commonef.means[par])
    else colMeans(draws)
  } else {
    as.numeric(.lmebayes_wcolmeans(draws, w))
  }
  mode <- object$commonef.mode
  TAB <- cbind(
    "Post.Mode"      = if (is.null(mode)) NA_real_ else as.numeric(mode[par]),
    "Post.Mean"      = post_mean,
    "Post.Sd"        = post_sd,
    "MC Error"       = if (is.null(w)) {
      post_sd / sqrt(n_draws)
    } else {
      apply(draws, 2L, .lmebayes_wmcse, w = w)
    },
    "Pr(Prior_tail)" = pval2
  )
  rownames(TAB) <- par

  pct <- t(apply(draws, 2L, .lmebayes_wquantile,
                 probs = c(0.01, 0.025, 0.05, 0.5, 0.95, 0.975, 0.99), w = w))
  if (length(par) == 1L && nrow(pct) != 1L) pct <- t(pct)
  colnames(pct) <- c("1.0%", "2.5%", "5.0%", "Median",
                     "95.0%", "97.5%", "99.0%")
  rownames(pct) <- par

  list(coefficients0 = Tab0, coefficients = TAB, Percentiles = pct)
}

#' @noRd
.lmebayes_stack_popef <- function(parts, what) {
  rows <- lapply(names(parts), function(k) {
    tab <- parts[[k]][[what]]
    if (is.null(tab) || nrow(tab) == 0L) {
      return(NULL)
    }
    rownames(tab) <- paste0(k, "::", rownames(tab))
    tab
  })
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) {
    return(NULL)
  }
  do.call(rbind, rows)
}

## Prior family and moments for tau^2_k, next to the lmer variance component.
#' @noRd
.lmebayes_tau2_prior_overview <- function(object) {

  ptypes <- object$prior$ptypes
  if (is.null(ptypes)) {
    return(NULL)
  }
  re_names <- object$design$groupef.names
  Psi      <- .lmebayes_design_reference(object$design)$Psi

  tab <- do.call(rbind, lapply(re_names, function(k) {
    pf <- object$prior$pfamily_list[[k]]
    pl <- if (!is.null(pf)) pf$prior_list else object$prior$pop.prior_list[[k]]

    if (identical(as.character(ptypes[[k]]), "dIndependent_Normal_Gamma")) {
      shape <- as.numeric(pl$shape[1L])
      rate  <- as.numeric(pl$rate[1L])
      E_tau2 <- if (is.finite(shape) && shape > 1 && is.finite(rate)) {
        rate / (shape - 1)
      } else {
        NA_real_
      }
      d_lo <- suppressWarnings(as.numeric(pl$disp_lower))
      d_hi <- suppressWarnings(as.numeric(pl$disp_upper))
    } else {
      E_tau2 <- as.numeric(object$prior$pop.prior_list[[k]]$dispersion)
      d_lo <- d_hi <- NA_real_
    }

    mer_tau2 <- if (!is.null(Psi) && k %in% names(Psi)) {
      unname(Psi[[k]])
    } else {
      NA_real_
    }

    data.frame(
      Prior           = as.character(ptypes[[k]]),
      `E[tau2]`       = E_tau2,
      `sqrt(E[tau2])` = if (is.finite(E_tau2) && E_tau2 >= 0) {
        sqrt(E_tau2)
      } else {
        NA_real_
      },
      disp_lower      = if (is.finite(d_lo)) d_lo else NA_real_,
      disp_upper      = if (is.finite(d_hi)) d_hi else NA_real_,
      lmer            = mer_tau2,
      `lmer SD`       = if (is.finite(mer_tau2) && mer_tau2 >= 0) {
        sqrt(mer_tau2)
      } else {
        NA_real_
      },
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
  }))
  rownames(tab) <- re_names

  .lmebayes_append_residual_row(tab, object, kind = "prior")
}

#' @noRd
.lmebayes_tau2_overview <- function(object, n_draws, w = NULL) {

  re_names <- object$design$groupef.names
  td <- object$popef.dispersion
  if (is.null(td)) {
    return(NULL)
  }
  td <- td[, re_names, drop = FALSE]
  wt <- .lmebayes_w_if_aligned(nrow(td), w)

  post_sd <- apply(td, 2L, .lmebayes_wsd, w = wt)
  out <- cbind(
    "Post.Mean" = .lmebayes_wcolmeans(td, wt),
    "Post.Sd"   = post_sd,
    "MC Error"  = if (is.null(wt)) {
      post_sd / sqrt(n_draws)
    } else {
      apply(td, 2L, .lmebayes_wmcse, w = wt)
    },
    "Mean SD"   = apply(sqrt(td), 2L, .lmebayes_wmean, w = wt)
  )
  rownames(out) <- re_names
  .lmebayes_append_residual_row(out, object, kind = "overview", w = w)
}

#' @noRd
.lmebayes_tau2_percentiles_overview <- function(object, w = NULL) {

  re_names <- object$design$groupef.names
  td <- object$popef.dispersion
  if (is.null(td)) {
    return(NULL)
  }
  td <- td[, re_names, drop = FALSE]
  wt <- .lmebayes_w_if_aligned(nrow(td), w)

  pct <- t(apply(td, 2L, .lmebayes_wquantile,
                 probs = c(0.01, 0.025, 0.05, 0.5, 0.95, 0.975, 0.99), w = wt))
  colnames(pct) <- c("1.0%", "2.5%", "5.0%", "Median",
                     "95.0%", "97.5%", "99.0%")
  rownames(pct) <- re_names
  .lmebayes_append_residual_row(pct, object, kind = "percentiles", w = w)
}

## The pooled observation variance sigma^2 shares the tau^2 tables' columns,
## so it is appended as a Residual row. Per-group dispersion has no single
## pooled value and is tabulated by .lmebayes_sigma2_group_overview() instead.
#' @noRd
.lmebayes_append_residual_row <- function(tab, object, kind, w = NULL) {

  mode <- object$prior$dispersion_mode
  if (is.null(tab) || is.null(mode) ||
      !mode %in% c("fixed", "gamma")) {
    return(tab)
  }

  sigma2 <- object$group.dispersion
  draws  <- if (identical(mode, "gamma") && !is.null(sigma2)) {
    as.numeric(sigma2)
  } else {
    NULL
  }
  wd <- if (is.null(draws)) NULL else .lmebayes_w_if_aligned(length(draws), w)
  fixed_val <- as.numeric(object$prior$group.dispersion)[1L]
  ref_disp   <- .lmebayes_design_reference(object$design)$dispersion
  mer_sigma2 <- if (length(ref_disp) == 1L) as.numeric(ref_disp) else NA_real_

  if (identical(kind, "prior")) {
    ## Prior expectation of sigma^2. For a dGamma() prior on 1/sigma^2 this
    ## is rate / (shape - 1) (NA when shape <= 1); it used to show the
    ## posterior mean of the draws.
    prior_E <- if (identical(mode, "gamma")) {
      pl <- object$prior$dispersion_prior_list
      sh <- if (is.null(pl$shape)) NA_real_ else as.numeric(pl$shape)[1L]
      rt <- if (is.null(pl$rate)) NA_real_ else as.numeric(pl$rate)[1L]
      if (is.finite(sh) && sh > 1 && is.finite(rt) && rt > 0) rt / (sh - 1) else NA_real_
    } else {
      fixed_val
    }
    df <- data.frame(
      Prior           = if (identical(mode, "gamma")) "dGamma" else "fixed",
      `E[tau2]`       = prior_E,
      `sqrt(E[tau2])` = if (is.finite(prior_E) && prior_E >= 0) sqrt(prior_E) else NA_real_,
      disp_lower      = NA_real_,
      disp_upper      = NA_real_,
      lmer            = mer_sigma2,
      `lmer SD`       = if (is.finite(mer_sigma2) && mer_sigma2 >= 0) {
        sqrt(mer_sigma2)
      } else {
        NA_real_
      },
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
    rownames(df) <- "Residual"
    return(rbind(tab, df))
  }

  if (identical(kind, "overview")) {
    if (is.null(draws)) {
      out <- cbind("Post.Mean" = fixed_val, "Post.Sd" = 0,
                   "MC Error" = 0, "Mean SD" = sqrt(fixed_val))
    } else {
      sd_d <- .lmebayes_wsd(draws, wd)
      out <- cbind("Post.Mean" = .lmebayes_wmean(draws, wd), "Post.Sd" = sd_d,
                   "MC Error" = if (is.null(wd)) {
                     sd_d / sqrt(length(draws))
                   } else {
                     .lmebayes_wmcse(draws, wd)
                   },
                   "Mean SD" = .lmebayes_wmean(sqrt(draws), wd))
    }
    rownames(out) <- "Residual"
    return(rbind(tab, out))
  }

  if (identical(kind, "percentiles")) {
    vals <- if (is.null(draws)) rep(fixed_val, 7L) else {
      unname(.lmebayes_wquantile(
        draws, probs = c(0.01, 0.025, 0.05, 0.5, 0.95, 0.975, 0.99), w = wd
      ))
    }
    out <- matrix(vals, nrow = 1L, dimnames = list("Residual", colnames(tab)))
    return(rbind(tab, out))
  }

  tab
}

## Per-group sigma^2_j, for dispformula models (estimated or known per group).
#' @noRd
.lmebayes_sigma2_group_overview <- function(object, w = NULL) {

  mode <- object$prior$dispersion_mode
  if (is.null(mode) || !mode %in% c("gamma_list", "fixed_vector")) {
    return(NULL)
  }

  ref_disp <- .lmebayes_design_reference(object$design)$dispersion
  ## Reference sigma^2 per group (by level name) when the reference fit has
  ## per-group dispersion, otherwise the pooled value for every group.
  ref_by_group <- function(grp) {
    if (length(ref_disp) > 1L && !is.null(names(ref_disp))) {
      unname(as.numeric(ref_disp[grp]))
    } else {
      as.numeric(ref_disp)[1L]
    }
  }
  sigma2 <- object$group.dispersion

  if (identical(mode, "fixed_vector") || !is.matrix(sigma2)) {
    vals <- as.numeric(object$prior$group.dispersion)
    grp  <- names(object$prior$group.dispersion)
    if (is.null(grp)) grp <- levels(object$design$group)
    out <- data.frame(
      `Fixed sigma2` = vals,
      lmer           = ref_by_group(grp),
      check.names      = FALSE,
      stringsAsFactors = FALSE
    )
    rownames(out) <- grp
    return(out)
  }

  grp <- colnames(sigma2)
  wt  <- .lmebayes_w_if_aligned(nrow(sigma2), w)
  out <- data.frame(
    Post.Mean = .lmebayes_wcolmeans(sigma2, wt),
    Post.Sd   = apply(sigma2, 2L, .lmebayes_wsd, w = wt),
    `Mean SD` = .lmebayes_wcolmeans(sqrt(sigma2), wt),
    `2.5%`    = apply(sigma2, 2L, .lmebayes_wquantile, probs = 0.025, w = wt),
    Median    = if (is.null(wt)) {
      apply(sigma2, 2L, stats::median)
    } else {
      apply(sigma2, 2L, .lmebayes_wquantile, probs = 0.5, w = wt)
    },
    `97.5%`   = apply(sigma2, 2L, .lmebayes_wquantile, probs = 0.975, w = wt),
    lmer      = ref_by_group(grp),
    check.names      = FALSE,
    stringsAsFactors = FALSE
  )
  rownames(out) <- grp
  out
}

#' @noRd
.lmebayes_groupef_overview <- function(object, w = NULL) {

  re_names <- object$design$groupef.names
  b_mode   <- object$groupef.mode
  grp_col  <- object$design$group_name
  rw       <- .lmebayes_groupef_row_weights(object$groupef, w)

  out <- t(vapply(re_names, function(k) {
    v <- b_mode[, k]
    mcmc_mean <- if (is.null(rw)) {
      mean(tapply(object$groupef[[k]], object$groupef[[grp_col]], mean))
    } else {
      mean(tapply(rw * object$groupef[[k]], object$groupef[[grp_col]], sum))
    }
    c(Mean = mean(v), SD = stats::sd(v), Min = min(v),
      Q1 = unname(stats::quantile(v, 0.25)),
      Median = stats::median(v),
      Q3 = unname(stats::quantile(v, 0.75)),
      Max = max(v), MCMC.mean = mcmc_mean)
  }, numeric(8)))

  rownames(out) <- re_names
  out
}

#' @noRd
.lmebayes_groupef_groups_detail <- function(object, groups, w = NULL) {

  re_names <- object$design$groupef.names
  grp_col  <- object$design$group_name
  groups   <- as.character(groups)

  known <- rownames(object$groupef.mode)
  bad <- setdiff(groups, known)
  if (length(bad)) {
    stop(
      "Unknown grouping level(s): ", paste(bad, collapse = ", "),
      call. = FALSE
    )
  }

  rw <- .lmebayes_groupef_row_weights(object$groupef, w)

  rows <- lapply(groups, function(lev) {
    out <- data.frame(group = lev, stringsAsFactors = FALSE)
    idx <- object$groupef[[grp_col]] == lev
    wi  <- if (is.null(rw)) NULL else rw[idx]
    for (k in re_names) {
      out[[paste0(k, ".mode")]] <- object$groupef.mode[lev, k]
      out[[paste0(k, ".mean")]] <- .lmebayes_wmean(object$groupef[idx, k], wi)
      out[[paste0(k, ".sd")]]   <- .lmebayes_wsd(object$groupef[idx, k], wi)
    }
    out
  })

  do.call(rbind, rows)
}
