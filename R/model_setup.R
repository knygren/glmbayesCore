#' Model setup for generalized linear mixed models
#'
#' Wrapper around \code{\link[lme4]{lmer}} or \code{\link[lme4]{glmer}} for
#' models with exactly one grouping factor. Design matrices come from
#' \code{formula} (including cross-level RE moderation terms). Random-effect
#' and residual variance components (\code{Psi}, \code{dispersion}) come
#' from the same reference \code{lmer}/\code{glmer} fit on \code{formula}, so
#' printed summaries match \code{summary(lmer(...))} on that formula.
#'
#' \strong{Uncorrelated random effects (\code{||}).}
#' The sampler treats \code{Sigma_ranef} as diagonal (no off-diagonal
#' covariance). Multi-coefficient random terms must use \code{||}, e.g.
#' \code{(1 + x || group)} rather than \code{(1 + x | group)}. A single
#' random intercept may use \code{(1 | group)}; \code{(1 || group)} is not
#' supported by \code{lme4}.
#'
#' @details
#' \strong{Fixed-effect constraints.}
#' \code{model_setup} accepts the same formula language as
#' \code{\link[lme4]{lmer}}, subject to one structural rule: every fixed
#' effect that does \emph{not} correspond to a random-slope term must be a
#' \emph{group-constant} (level-2) covariate---a predictor whose value is the
#' same for every observation within a given group.  School-level attributes
#' such as \code{private_school} or \code{title1} satisfy this constraint.
#' Student-level covariates that vary \emph{within} groups may appear as fixed
#' main effects only when they \emph{also} appear as random slopes (they then
#' represent the population mean slope \eqn{\gamma_{10}}, e.g.,
#' \code{distracted_ppvt}).  Cross-level interactions of the form
#' \code{level2_var:random_slope} (e.g.,
#' \code{free_reduced_lunch:distracted_a1}) are additionally permitted; they
#' moderate the prior mean of the corresponding random slope across groups (see
#' \code{\link{extract_re_hyper_matrices}}).  Fixed terms that are none of
#' these three types---level-2 covariate, population mean slope, or cross-level
#' moderation interaction---are rejected with an informative error.
#'
#' \strong{Two-step identifiability assessment.}
#' After fitting \code{lmer}/\code{glmer}, \code{model_setup} calls
#' \code{\link{check_identifiability}} to assess whether the model is
#' empirically identified at both the within-group (\code{groupef.rank},
#' \code{groupef.estimable}, \code{groupef.glm_check}) and across-group
#' (\code{popef.rank}, \code{popef.deficient}, \code{popef.rank_ok}) levels,
#' and copies its fields onto the returned design object -- see
#' \code{\link{check_identifiability}} for the full algorithm description
#' (including the family-specific estimability checks and how
#' \code{popef.rank_ok} is derived). Non-estimable groups are flagged but
#' retained in the \code{lmer}/\code{glmer} fit;
#' \code{\link{Prior_Setup_GLMM}} excludes them when calibrating priors,
#' and requires \code{popef.rank_ok = TRUE} to derive default hyperpriors
#' automatically.
#'
#' The example uses \code{big_word_club} from \pkg{bayesrules}
#' (see \code{?bayesrules::big_word_club}) and the same
#' formula as the full \code{lmerb()} demo in lmebayes
#' (\code{demo("Ex_12_lmerb_BigWordClub", package = "lmebayes")}).
#'
#' @param formula A two-sided linear formula, as in \code{\link[lme4]{lmer}}:
#'   response on the left of \code{~}, fixed and random-effects terms
#'   (\code{(terms | group)}) on the right. Used for both design extraction
#'   and the reference \code{lmer}/\code{glmer} fit (fixed effects, hyper
#'   calibration, and variance components); see Details for the
#'   single-grouping-factor / \code{||} constraints.
#' @param data An optional data frame containing the variables named in
#'   \code{formula} (as in \code{\link[lme4]{lmer}}); if omitted, variables
#'   are taken from the environment of \code{formula}.
#' @param family As in \code{\link[stats]{glm}}: a character string naming a
#'   family function, a family function, or the result of a call to one.
#'   Defaults to \code{gaussian()}, in which case \code{\link[lme4]{lmer}} is
#'   used. Non-Gaussian families use \code{\link[lme4]{glmer}}.
#' @param REML Logical scalar, as in \code{lmer}'s own \code{REML} argument:
#'   should the reference fit's estimates optimize the REML criterion rather
#'   than the log-likelihood? Passed to \code{lmer} when
#'   \code{family = gaussian()}; ignored otherwise (\code{glmer} has no REML
#'   criterion).
#' @param control \code{\link[lme4]{lmerControl}} when
#'   \code{family = gaussian()}, otherwise \code{\link[lme4]{glmerControl}} --
#'   including the nonlinear optimizer and its settings (as in
#'   \code{lmer}/\code{glmer}'s own \code{control} argument); passed through
#'   to the reference fit when \code{fit_mer = TRUE}. \code{NULL} (default)
#'   resolves to \code{lmerControl()}'s defaults for Gaussian families, or
#'   \code{glmer}'s own default control otherwise.
#'
#'   If the reference fit ends with an \code{lme4} convergence warning (for
#'   example a large \code{max|grad|}), it is refitted once, starting from the
#'   estimates it reported (\code{lme4}'s first recommendation in
#'   \code{?lme4::convergence}); for \code{glmer} the restart uses the
#'   \code{bobyqa} optimizer (\code{maxfun = 2e5}) unless \code{control} was
#'   given, since \code{glmer}'s default ends with Nelder-Mead, which tends
#'   to stop short again. The restarted fit is kept if it converges
#'   without a warning, and a message says so; otherwise the original fit is
#'   kept. If both fail, try another optimizer through \code{control} and
#'   compare optimizers with \code{lme4::allFit()}.
#' @param fit_mer If \code{TRUE} (default), fit the reference
#'   \code{lmer}/\code{glmer} model and extract variance components --
#'   analogous to \code{glmmTMB}'s \code{doFit} argument. If \code{FALSE},
#'   skip the reference fit and return design matrices and rank diagnostics
#'   only (used by \code{glmerb()} in \pkg{lmebayes}, which fits its own
#'   \code{glmer} separately).
#' @param weight_type How prior weights are read: \code{"precision"}
#'   (default; observation \eqn{i} has variance \eqn{\sigma^2 / w_i}, as in
#'   \code{lmer()}) or \code{"frequency"} (observation \eqn{i} stands for
#'   \eqn{w_i} identical observations, as in \code{glmmTMB()}). With
#'   non-unit frequency weights the reference variance components (and, for
#'   Gaussian and Gamma models, the dispersion) come from \code{glmmTMB}
#'   with \code{weights = w}, which matches the replicated data. For
#'   binomial and Poisson models both types give the same likelihood. Stored
#'   on the returned design as \code{weight_type}; the samplers and
#'   \code{\link{Prior_Setup_GLMM}()} read it from there.
#' @param dispformula As in \code{glmmTMB}'s \code{dispformula} argument: a
#'   one-sided formula selecting the measurement-dispersion structure:
#'   \code{~1} (default, pooled) or \code{~<group_name>} (matching the
#'   random-effects grouping factor exactly, requesting per-group
#'   dispersion). Only affects \code{design$glmmTMB_fit} (see \code{@return});
#'   \code{design$lmer}/\code{design$glmer} are always the plain
#'   pooled-dispersion \code{lmer}/\code{glmer} fit, regardless of
#'   \code{dispformula}. \code{~<group_name>} additionally requires
#'   \code{family = gaussian()} (no observation-level dispersion parameter
#'   to model per group otherwise). Mirrors the \code{dispformula} argument
#'   on \code{\link{Prior_Setup_GLMM}} and on
#'   \code{lmerb()}/\code{glmerb()} in \pkg{lmebayes}; all three are
#'   independent arguments that must be kept consistent by the caller.
#' @param start Optional starting values, passed to the reference
#'   \code{lmer}/\code{glmer} fit's own \code{start} argument (numeric vector
#'   or named list with \code{par}/\code{theta}, and for \code{glmer} also
#'   \code{fixef}/\code{beta}; see their documentation). \code{NULL} (default)
#'   uses \code{lme4}'s own defaults.
#' @param verbose Integer scalar passed to the reference \code{lmer} (or
#'   \code{glmer} for non-Gaussian \code{family}); see their \code{verbose}
#'   argument (\code{> 0} prints optimizer iterations; \code{> 1} also prints
#'   inner PIRLS steps).
#' @param subset An optional expression indicating the subset of rows of
#'   \code{data} to use, as in \code{lmer}'s \code{subset} argument.  Passed
#'   to both \code{\link{extract_re_hyper_matrices}} (via
#'   \code{\link[lme4]{lFormula}}) and the reference \code{lmer}/\code{glmer}
#'   (and \code{glmmTMB} when used) so the sampler design matrices and the
#'   classical reference fit share the same rows.
#' @param weights Optional prior weights, as in \code{lmer}'s \code{weights}
#'   argument: a vector, or an expression in the columns of \code{data}
#'   (as in \code{lmer()}, names are looked up in \code{data} first, then in
#'   the calling environment).  Observation \eqn{i} has variance
#'   \eqn{\sigma^2 / w_i}.  Passed to design extraction (\code{lFormula}),
#'   the reference \code{lmer}/\code{glmer} fit, and \code{glmmTMB} when
#'   used, so dropped rows match \code{subset}/\code{na.action}.  Stored on
#'   the returned design as length-\code{n} \code{weights} (default all
#'   ones).  The Gaussian mixed-model samplers use them; the non-Gaussian
#'   samplers stop on non-unit weights for now.
#' @param na.action A function indicating what should happen when \code{data}
#'   contain \code{NA}s (default \code{na.omit}, as in \code{lmer}).  Passed
#'   to both design extraction (\code{lFormula}) and the reference fit so
#'   dropped rows match.
#' @param offset An optional a priori known component to include in the
#'   linear predictor, as in \code{lmer}'s \code{offset} argument (plus any
#'   \code{offset()} term in \code{formula}); a vector or an expression in
#'   the columns of \code{data}, looked up as for \code{weights}.  Passed to
#'   design extraction and the reference fit; stored on the returned design
#'   as length-\code{n} \code{offset} (default all zeros).  The Gaussian
#'   mixed-model samplers use it; the non-Gaussian samplers stop on a
#'   non-zero offset for now.
#' @param contrasts An optional list of contrasts (see the
#'   \code{contrasts.arg} of \code{model.matrix.default}, as in \code{lmer}).
#'   Passed to both design extraction (\code{lFormula}) and the reference
#'   fit so factor coding in \code{W}/\code{D} matches \code{fixef}/\code{vcov}.
#' @param devFunOnly Logical, as in \code{lmer}'s \code{devFunOnly} argument:
#'   if \code{TRUE}, return only the deviance evaluation function instead of
#'   a fitted model. Gaussian \code{lmer} fits only; ignored for \code{glmer}.
#' @param ... Additional arguments passed to \code{extract_re_hyper_matrices()}
#'   for design extraction and, when \code{fit_mer = TRUE}, to the reference
#'   \code{lmer}/\code{glmer} fit (as in \code{lm}/\code{glm}'s own
#'   \code{...}: further arguments passed to or from other methods).
#' @return Object of class \code{"model_setup"} with:
#'   \describe{
#'     \item{\code{y}}{Response vector, length \code{nrow(D)}.}
#'     \item{\code{weights}}{Numeric prior-weight vector of length
#'       \code{length(y)} (ones when unspecified), aligned with \code{y}/
#'       \code{D}/\code{group} after \code{subset}/\code{na.action}.}
#'     \item{\code{offset}}{Numeric offset vector of length \code{length(y)}
#'       (zeros when unspecified and no formula \code{offset()}), aligned
#'       with \code{y}/\code{D}/\code{group}.}
#'     \item{\code{D}}{Group-effects model matrix (\code{n_obs} x
#'       \code{p_re}): per-observation loadings on the within-group
#'       group-effect coefficient vector (columns \code{groupef.names}).}
#'     \item{\code{group}}{Factor of length \code{nrow(D)} for block
#'       subsetting; \code{levels(group)} fixes group order used elsewhere.
#'       Also carries \code{attr(group, "group_name")} (same value as
#'       \code{group_name}) so \code{group} alone can be passed to sampler
#'       engine functions without a separate \code{group_name} argument.}
#'     \item{\code{group_name}}{Grouping factor name.}
#'     \item{\code{groupef.names}}{Group-effect coefficient names from
#'       \code{lme4}; always identical to \code{names(W)} (and to
#'       \code{colnames(D)}).}
#'     \item{\code{W}}{Named list of group-level hyper-design matrices (one
#'       per \code{groupef.names} entry, one row per group level).}
#'     \item{\code{popef.moderation}}{Cross-level moderation metadata; see
#'       \code{\link{extract_re_hyper_matrices}}.}
#'     \item{\code{formula}}{The \code{formula} argument, as supplied.}
#'     \item{\code{family}}{The normalized \code{\link[stats]{family}}
#'       object.}
#'     \item{\code{call}}{The matched call.}
#'     \item{\code{terms}}{The \code{\link[stats]{terms}} object for
#'       \code{formula}, as in \code{lm}/\code{glm} (and
#'       \code{glmbayes::glmb}/\code{lmb}).}
#'     \item{\code{data}}{The \code{data} argument, as supplied (\code{NULL}
#'       when omitted), as in \code{lm}/\code{glm} (and
#'       \code{glmbayes::glmb}/\code{lmb}).}
#'     \item{\code{dispformula}}{The \code{dispformula} argument, as
#'       supplied.}
#'     \item{\code{lmer} / \code{glmer}}{The reference
#'       \code{\link[lme4]{lmer}} (Gaussian) or \code{\link[lme4]{glmer}}
#'       (otherwise) fit on \code{formula}; \code{NULL} when
#'       \code{fit_mer = FALSE}.}
#'     \item{\code{varcorr}}{The raw \code{\link[lme4]{VarCorr}} object from
#'       the reference fit.}
#'     \item{\code{Psi}}{Named numeric vector (names \code{groupef.names}) of
#'       group-effect variances.}
#'     \item{\code{dispersion}}{Residual (measurement) variance from the
#'       reference fit.}
#'     \item{\code{glmmTMB_fit}}{A \code{\link[glmmTMB]{glmmTMB}} fit on
#'       \code{formula} (with \code{(a || g)} terms written as
#'       \code{diag(a | g)}) in two cases: \code{family = gaussian()} with a
#'       per-group \code{dispformula} (fitted by REML when \code{REML = TRUE},
#'       like \code{lmer}), and every non-Gaussian family:
#'       \code{binomial()} (all links), \code{poisson()} and \code{Gamma()}
#'       (fitted by maximum likelihood).  \code{NULL} otherwise (Gaussian
#'       with \code{dispformula = ~1}), or when \code{fit_mer = FALSE}.
#'       \code{\link{Prior_Setup_GLMM}} calibrates the priors of these models
#'       from this fit.  For canonical links (logit, Poisson log) it agrees
#'       with \code{glmer}.  For non-canonical links (probit, cloglog) it
#'       reaches a higher Laplace log-likelihood and converges more reliably,
#'       where \code{glmer}'s default optimizer can stop short.  For Gamma
#'       models \code{glmer} reports a moment-type dispersion that it does not
#'       use in its own conditional modes, while \code{glmmTMB} estimates the
#'       dispersion by maximum likelihood and uses it consistently.  This is
#'       \strong{additive}:
#'       \code{lmer}/\code{glmer} are never replaced by a \code{glmmTMB} fit.
#'       \code{\link{Prior_Setup_GLMM}} and \code{lmerb()} (in
#'       \pkg{lmebayes}) reuse \code{glmmTMB_fit} as their calibration
#'       reference instead of fitting \code{glmmTMB} a second time.}
#'     \item{\code{groupef.rank}}{Named logical (names \code{levels(group)}):
#'       \code{TRUE} if that group's \eqn{D_j} is full column rank; see
#'       \code{\link{check_identifiability}}.}
#'     \item{\code{groupef.estimable}}{Named logical, same names as
#'       \code{groupef.rank}: \code{TRUE} if the group is additionally
#'       estimable (family-specific MLE/dispersion check); see
#'       \code{\link{check_identifiability}}.}
#'     \item{\code{groupef.glm_check}}{Per-group diagnostic data frame from
#'       \code{\link{check_identifiability}} (family-dependent; may be
#'       \code{NULL}).}
#'     \item{\code{popef.rank}}{Named logical (names \code{groupef.names}):
#'       \code{TRUE} if \code{W[[k]]} is full column rank when restricted to
#'       \code{groupef.estimable} groups.}
#'     \item{\code{popef.deficient}}{Negation of \code{popef.rank}.}
#'     \item{\code{popef.rank_ok}}{Scalar \code{TRUE} only when every
#'       \code{popef.rank} entry is \code{TRUE}; required by
#'       \code{\link{Prior_Setup_GLMM}} to derive default hyperpriors
#'       automatically.}
#'     \item{\code{X_common}, \code{commonef.names}}{Common effects:
#'       coefficients that are the same for every group (Gaussian models
#'       only). These are the within-group covariates without a random slope
#'       and, when the model has no random intercept (for example
#'       \code{(0 + x | g)}), the fixed intercept and the group-level main
#'       effects. Formally group effects with zero between-group variance;
#'       Gelman and Hill's non-varying coefficients.}
#'     \item{\code{commonef.x_rank_ok}, \code{commonef.rank_ok}}{Whether the
#'       common effects are identified: their columns have full rank on the
#'       estimable groups, and they are not absorbed by the group effects
#'       (the joint design with the group effects has full rank).}
#'     \item{\code{commonef.within_rank}, \code{commonef.col_groups},
#'       \code{commonef.null_dirs}, \code{commonef.absorbing_groups}}{Per
#'       group, the rank of the common-effects columns after removing the
#'       group effects; per column, the number of estimable groups in which
#'       it varies after removing them; on failure, the unidentified
#'       directions and the groups whose effects absorb them.}
#'   }
#' @seealso \code{\link{check_identifiability}},
#'   \code{\link{extract_re_hyper_matrices}}
#' @references
#' \insertRef{Bates2015}{glmbayesCore}
#'
#' \insertRef{Brooks2017}{glmbayesCore}
#'
#' @example inst/examples/Ex_model_setup.R
#' @family mixedsetup
#' @export
model_setup <- function(
    formula,
    data = NULL,
    family = gaussian(),
    REML = TRUE,
    control = NULL,
    start = NULL,
    verbose = 0L,
    subset,
    weights,
    na.action,
    offset,
    contrasts = NULL,
    devFunOnly = FALSE,
    fit_mer = TRUE,
    dispformula = ~1,
    weight_type = "precision",
    ...
) {
  cl <- match.call()
  weight_type <- .glmbayes_check_weight_type(weight_type, "model_setup()")
  ## As in lmer(): weights and offset are looked up in 'data' first, then in
  ## the caller's environment (subset is handled the same way below).
  if (!missing(weights)) {
    weights <- .lmebayes_eval_frame_arg(cl$weights, data, parent.frame())
  }
  if (!missing(offset)) {
    offset <- .lmebayes_eval_frame_arg(cl$offset, data, parent.frame())
  }
  family <- .lmebayes_normalize_family(family)
  is_gaussian <- identical(family$family, "gaussian")
  ## Frequency weights: for binomial and Poisson models the two conventions
  ## give the same likelihood; for Gamma (fixed phi) the coefficient posterior
  ## is the same too, and only the glmmTMB reference phi and the DIC constant
  ## differ (handled with design$weight_type).
  user_control <- control
  if (is.null(control) && is_gaussian) {
    control <- lme4::lmerControl()
  }

  ## Shared model-frame args for design extraction and reference fits so
  ## design$y/D/group/W and lmer/glmer/glmmTMB see the same rows and
  ## factor coding (lFormula + lmer both accept these).
  ## Evaluate subset against data here (as model.frame does) so we can
  ## forward a concrete index through do.call(); passing the language
  ## object via do.call() would re-evaluate it in the wrong environment.
  ## weights/offset are force-evaluated (concrete vectors) and passed into
  ## lFormula so model.weights(fr)/model.offset(fr) match the design rows.
  frame_args <- list()
  if (!is.null(cl$subset)) {
    frame_args$subset <- eval(cl$subset, envir = data, enclos = parent.frame())
  }
  if (!missing(weights)) {
    frame_args$weights <- weights
  }
  if (!missing(offset)) {
    frame_args$offset <- offset
  }
  if (!missing(na.action)) {
    frame_args$na.action <- na.action
  }
  if (!is.null(contrasts)) {
    frame_args$contrasts <- contrasts
  }

  design <- do.call(
    extract_re_hyper_matrices,
    c(list(formula = formula, data = data), frame_args, list(...))
  )
  .glmbayes_check_positive_weights(design$weights, "model_setup()")
  ## Common effects (within-group covariates without a random slope):
  ## Gaussian models only (roadmap item 1); other families need new theory
  ## (roadmap item 3).
  if (length(design$commonef.names) && !is_gaussian) {
    stop(
      "model_setup(): fixed effects without a matching random effect ",
      "(common effects: ", paste(design$commonef.names, collapse = ", "),
      ") are supported for family = gaussian() only. For family = ",
      family$family, "(), give each a random effect in ", design$group_name,
      " (a random intercept for '(Intercept)' and group-level terms, a ",
      "random slope for a covariate), or drop it.",
      call. = FALSE
    )
  }
  design$weight_type <- weight_type
  design$call    <- cl
  design$formula <- formula
  design$family  <- family
  design$terms   <- stats::terms(formula, data = data)
  design$data    <- data

  dispformula_kind <- .lmebayes_dispformula_kind(dispformula, design$group_name)
  if (identical(dispformula_kind, "group") && !is_gaussian) {
    stop(
      "'dispformula' must be ~1 for family = ", family$family,
      "() (no observation-level dispersion parameter for per-group ",
      "measurement-dispersion calibration).",
      call. = FALSE
    )
  }
  design$dispformula <- dispformula
  design$glmmTMB_fit <- NULL

  if (isTRUE(fit_mer)) {
    mer_args <- c(
      list(
        data = data,
        verbose = verbose
      ),
      if (!is.null(control)) list(control = control),
      .lmebayes_mer_optional_args(
        start = start,
        subset = if (!is.null(frame_args$subset)) frame_args$subset,
        weights = weights,
        na.action = na.action,
        offset = offset,
        contrasts = contrasts
      ),
      list(...)
    )

    fit_ref_once <- function(start_override = NULL) {
      args_i <- mer_args
      if (!is.null(start_override)) {
        args_i$start <- start_override
        ## glmer's default optimizer ends with Nelder-Mead, which tends to
        ## stop short again in the same flat direction; restart with bobyqa
        ## unless the user chose the control.
        if (!is_gaussian && is.null(user_control)) {
          args_i$control <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
        }
      }
      if (is_gaussian) {
        do.call(
          lme4::lmer,
          c(list(formula = formula, REML = REML, devFunOnly = devFunOnly), args_i)
        )
      } else {
        do.call(
          lme4::glmer,
          c(list(formula = formula, family = family), args_i)
        )
      }
    }
    ## Hold back lme4's convergence warnings from the first fit: they are
    ## re-issued below only if the restart does not converge either.
    conv_warnings <- character()
    fit_full <- withCallingHandlers(
      fit_ref_once(),
      warning = function(w) {
        if (grepl("converge", conditionMessage(w), ignore.case = TRUE)) {
          conv_warnings <<- c(conv_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      }
    )
    if (!isTRUE(devFunOnly)) {
      fit_full <- .lmebayes_mer_restart_if_unconverged(
        fit_full, fit_ref_once,
        label = sprintf("%s reference fit", if (is_gaussian) "lmer" else "glmer")
      )
    }
    if (is.null(attr(fit_full, "lmebayes_restart"))) {
      for (msg in unique(conv_warnings)) warning(msg, call. = FALSE)
    }

    if (lme4::isSingular(fit_full)) {
      message(
        if (is_gaussian) "lmer" else "glmer",
        " reference fit is singular -- check VarCorr; ",
        "RE variances may be on boundary."
      )
    }

    ## Guard: design extraction and the reference fit must agree on n.
    n_design <- length(design$y)
    n_fit <- length(stats::fitted(fit_full))
    if (n_design != n_fit) {
      stop(
        "Internal error: design extraction used ", n_design,
        " observation(s) but the reference ",
        if (is_gaussian) "lmer" else "glmer",
        " fit used ", n_fit,
        ". Pass the same subset/na.action/contrasts to both paths ",
        "(model_setup should do this automatically).",
        call. = FALSE
      )
    }

    vc <- extract_mer_variance_components(
      fit_full,
      design$groupef.names
    )
    if (is_gaussian) {
      design$lmer <- fit_full
    } else {
      design$glmer <- fit_full
    }
    design$varcorr <- vc$varcorr
    design$Psi <- vc$Psi
    design$dispersion <- vc$dispersion

    ## Additive: fit and store a glmmTMB reference alongside (never instead
    ## of) the lme4 fit above, when 'dispformula' requests per-group
    ## dispersion (Gaussian) or for a non-Gaussian model (see
    ## .lmebayes_uses_glmmtmb_reference()). Prior_Setup_GLMM() and lmerb()
    ## (lmebayes) reuse this as their calibration reference instead of
    ## fitting glmmTMB a second time; see
    ## inst/DGAMMA_LIST_MARGINAL_AND_BOUNDS.md.
    if (.lmebayes_uses_glmmtmb_reference(family, dispformula_kind,
                                         weight_type, design$weights)) {
      design$glmmTMB_fit <- do.call(
        .lmebayes_fit_glmmtmb_reference,
        c(
          list(
            formula     = formula,
            data        = data,
            family      = family,
            dispformula = dispformula,
            REML        = REML,
            weight_type = weight_type
          ),
          ## frame_args already carries weights/offset (and subset,
          ## na.action, contrasts); adding them again passed them twice.
          frame_args
        )
      )
      ## Gaussian, frequency weights: lmer() above read the weights as
      ## precision weights, so the design's variance components come from
      ## the glmmTMB fit (frequency weights, as on the replicated rows).
      ## design$lmer is kept for comparison.
      if (is_gaussian && identical(weight_type, "frequency")) {
        vc_tmb <- extract_glmmtmb_variance_components(
          design$glmmTMB_fit, design$groupef.names, design$group_name
        )
        design$varcorr <- vc_tmb$varcorr
        design$Psi <- vc_tmb$Psi
        if (identical(dispformula_kind, "pooled")) {
          design$dispersion <- stats::sigma(design$glmmTMB_fit)^2
        }
      }
    }
  }

  # Two-step identifiability/estimability assessment (Level 1 rank +
  # estimability on D_j, Level 2 rank on W restricted to estimable
  # groups) -- see check_identifiability() for the full algorithm
  # description; model_setup() just copies its fields onto design.
  ident <- check_identifiability(
    y          = design$y,
    D          = design$D,
    group      = design$group,
    W          = design$W,
    family     = family,
    group_name = design$group_name,
    weights    = design$weights,
    offset     = design$offset,
    X_common   = design$X_common
  )
  design$groupef.rank      <- ident$groupef.rank
  design$groupef.estimable <- ident$groupef.estimable
  design$groupef.glm_check <- ident$groupef.glm_check
  design$popef.rank        <- ident$popef.rank
  design$popef.deficient   <- ident$popef.deficient
  design$popef.rank_ok     <- ident$popef.rank_ok
  for (nm in grep("^commonef\\.", names(ident), value = TRUE)) {
    if (!identical(nm, "commonef.names")) design[[nm]] <- ident[[nm]]
  }

  design
}

## Return character issue messages when an lme4 merMod fit failed checkConv
## or the inner optimizer (conv$opt != 0).  Empty character() = OK.
#' @noRd
.lmebayes_mer_convergence_issues <- function(fit, label = "reference fit") {
  if (is.null(fit)) {
    return(sprintf("%s: fit is NULL", label))
  }
  if (!inherits(fit, "merMod")) {
    return(sprintf("%s: not a merMod object", label))
  }
  issues <- character(0)
  conv   <- fit@optinfo$conv
  if (!is.null(conv$opt) && conv$opt != 0L) {
    issues <- c(
      issues,
      sprintf("%s: optimizer did not converge (conv$opt = %s)", label, conv$opt)
    )
  }
  lme4c <- conv$lme4
  if (!is.null(lme4c)) {
    code <- lme4c$code
    msgs <- lme4c$messages
    failed_code <- !is.null(code) && length(code) >= 1L &&
      !is.na(code[1L]) && code[1L] != 0L
    failed_msgs <- !is.null(msgs) && length(msgs) >= 1L
    if (failed_code || failed_msgs) {
      msg_txt <- if (failed_msgs) {
        paste(
          vapply(msgs, function(m) gsub("\\s+", " ", m), character(1L)),
          collapse = "; "
        )
      } else {
        sprintf("lme4 convergence code %s", code[1L])
      }
      issues <- c(issues, sprintf("%s: %s", label, msg_txt))
    }
  }
  issues
}

## If an lme4 reference fit ended with a convergence warning, refit once
## from the estimates it reported (lme4's first recommendation in
## ?lme4::convergence) and keep the restart when it converges cleanly.
## 'refit' is a function(start) that repeats the original call with that
## start.  Returns the fit to use; a kept restart carries attribute
## "lmebayes_restart" (the original convergence messages).
#' @noRd
.lmebayes_mer_restart_if_unconverged <- function(fit, refit, label = "reference fit") {
  if (!inherits(fit, "merMod")) {
    return(fit)
  }
  issues <- .lmebayes_mer_convergence_issues(fit, label)
  if (!length(issues)) {
    return(fit)
  }
  start <- if (lme4::isGLMM(fit)) {
    list(theta = lme4::getME(fit, "theta"), fixef = lme4::fixef(fit))
  } else {
    list(theta = lme4::getME(fit, "theta"))
  }
  fit2 <- tryCatch(
    suppressWarnings(refit(start)),
    error = function(e) NULL
  )
  if (is.null(fit2) || !inherits(fit2, "merMod") ||
      length(.lmebayes_mer_convergence_issues(fit2, label))) {
    return(fit)
  }
  message(
    label, ": the first fit ended with a convergence warning (",
    paste(sub("^[^:]*: ", "", issues), collapse = "; "),
    "); a restart from its estimates converged without a warning and is used."
  )
  attr(fit2, "lmebayes_restart") <- issues
  fit2
}

#' Evaluate a model-frame argument (weights, offset, subset) as lm(), glm(),
#' lmer() and glmer() do: names are looked up in \code{data} first, then in
#' the caller's environment. A value that is already a vector (for example
#' passed through do.call()) evaluates to itself.
#' @param expr The argument's expression, from match.call().
#' @param data The \code{data} argument (data frame, list, environment or NULL).
#' @param enclos The caller's environment (parent.frame() of the entry point).
#' @noRd
.lmebayes_eval_frame_arg <- function(expr, data, enclos) {
  if (is.environment(data)) {
    return(eval(expr, envir = data))
  }
  eval(expr, envir = data, enclos = enclos)
}

#' @noRd
.lmebayes_mer_optional_args <- function(
    start,
    subset,
    weights,
    na.action,
    offset,
    contrasts
) {
  args <- list()
  if (!missing(start) && !is.null(start)) {
    args$start <- start
  }
  if (!missing(subset)) {
    args$subset <- subset
  }
  if (!missing(weights)) {
    args$weights <- weights
  }
  if (!missing(na.action)) {
    args$na.action <- na.action
  }
  if (!missing(offset)) {
    args$offset <- offset
  }
  if (!missing(contrasts)) {
    args$contrasts <- contrasts
  }
  args
}

#' Gate for mixed-model sampling paths that do not yet use prior weights or
#' an offset: stop on non-unit \code{weights} or a non-zero \code{offset}
#' instead of ignoring them.  \code{model_setup()}, the reference fits and
#' \code{Prior_Setup_GLMM()} do use them, so ignoring them in the sampler
#' would give a posterior for a different model than the one the priors were
#' calibrated on.  Remove the call from a path once that path uses them.
#' @noRd
.lmebayes_stop_if_nondefault_weights_offset <- function(
    weights,
    offset,
    where = "sampler"
) {
  n <- length(weights)
  if (n < 1L) {
    return(invisible(NULL))
  }
  if (!isTRUE(all.equal(as.numeric(weights), rep(1, n), tolerance = 0))) {
    stop(
      where, ": non-unit 'weights' are not supported yet by the mixed-model ",
      "samplers. They would be ignored in sampling, while the reference fit ",
      "and Prior_Setup_GLMM() use them. Refit without weights.",
      call. = FALSE
    )
  }
  if (!isTRUE(all.equal(as.numeric(offset), rep(0, n), tolerance = 0))) {
    stop(
      where, ": a non-zero 'offset' is not supported yet by the mixed-model ",
      "samplers. It would be ignored in sampling, while the reference fit ",
      "and Prior_Setup_GLMM() use it. Refit without an offset.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Does the design carry non-unit prior weights or a non-zero offset?
#' @noRd
.lmebayes_design_has_weights_offset <- function(design) {
  n <- length(design$y)
  w <- if (is.null(design$weights)) rep(1, n) else rep_len(as.numeric(design$weights), n)
  o <- if (is.null(design$offset)) rep(0, n) else rep_len(as.numeric(design$offset), n)
  !isTRUE(all.equal(w, rep(1, n), tolerance = 0)) ||
    !isTRUE(all.equal(o, rep(0, n), tolerance = 0))
}

#' Explicit \code{weights}/\code{offset} arguments to a sampler must agree
#' with the design's: the reference fit, the priors and the identifiability
#' checks were all built from the design's values.
#' @noRd
.lmebayes_check_explicit_weights_offset <- function(design, offset, weights,
                                                    offset_missing,
                                                    weights_missing, where) {
  .glmbayes_check_positive_weights(design$weights, where)
  n <- length(design$y)
  full <- function(v, default) {
    if (is.null(v)) return(rep(default, n))
    v <- as.numeric(v)
    if (length(v) == 1L) rep(v, n) else v
  }
  check <- function(arg, dv, default, what) {
    a <- full(arg, default)
    d <- full(dv, default)
    if (length(a) != n || !isTRUE(all.equal(a, d, check.attributes = FALSE))) {
      stop(
        where, ": '", what, "' must match the design's. Set ", what,
        " in model_setup() (or lmerb() / glmerb()), so the reference fit, ",
        "the priors and the identifiability checks use the same values.",
        call. = FALSE
      )
    }
  }
  if (!isTRUE(weights_missing)) check(weights, design$weights, 1, "weights")
  if (!isTRUE(offset_missing))  check(offset,  design$offset,  0, "offset")
  invisible(NULL)
}

#' Gaussian samplers: dispersion modes whose routes use prior weights and an
#' offset (a fixed scalar or per-group sigma^2, on the exact or the two-block
#' route; a pooled dGamma() sigma^2 on its exact route).
#' @noRd
.lmebayes_weights_offset_gaussian_modes <- function() {
  c("fixed", "fixed_vector", "gamma")
}

#' Stop when the design has weights or an offset and the route does not use
#' them.
#' @noRd
.lmebayes_gate_weights_offset_gaussian <- function(design, route_ok, where) {
  if (.lmebayes_design_has_weights_offset(design) && !isTRUE(route_ok)) {
    stop(
      where, ": prior 'weights' and an 'offset' are supported for Gaussian ",
      "models with a fixed dispersion (a scalar or a fixed per-group vector) ",
      "or a pooled dGamma() dispersion prior; this dispersion setting does ",
      "not use them yet.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Apply the weights/offset gate to the values a sampler would actually use:
#' explicit \code{offset}/\code{weights} arguments when supplied, otherwise
#' \code{design$offset}/\code{design$weights} (as resolved by
#' \code{.lmebayes_resolve_offset_weights()}).  Scalars are recycled to the
#' number of observations.
#' @noRd
.lmebayes_gate_weights_offset <- function(design, offset, weights,
                                          offset_missing, weights_missing,
                                          where) {
  eff <- .lmebayes_resolve_offset_weights(
    offset          = offset,
    weights         = weights,
    design          = design,
    offset_missing  = offset_missing,
    weights_missing = weights_missing
  )
  n_obs <- length(design$y)
  as_full <- function(v, default, what) {
    if (is.null(v)) {
      return(rep(default, n_obs))
    }
    v <- as.numeric(v)
    if (length(v) == 1L) {
      return(rep(v, n_obs))
    }
    if (length(v) != n_obs) {
      stop(where, ": '", what, "' must have length 1 or ", n_obs,
           " (the number of observations).", call. = FALSE)
    }
    v
  }
  .lmebayes_stop_if_nondefault_weights_offset(
    weights = as_full(eff$weights, 1, "weights"),
    offset  = as_full(eff$offset, 0, "offset"),
    where   = where
  )
}

#' @rdname model_setup
#' @method print model_setup
#' @param x A \code{model_setup} object.
#' @param ... Ignored.
#' @export
print.model_setup <- function(x, ...) {

  resp     <- deparse(x$formula[[2L]])
  re_names <- x$groupef.names
  grp      <- x$group_name
  n_obs    <- length(x$y)
  n_lev    <- nlevels(x$group)

  # ---- Call ------------------------------------------------------------------
  if (!is.null(x$call)) {
    cat("Call:\n  ", deparse1(x$call), "\n\n", sep = "")
  }

  # ---- Section 1: Level 1 (within-group) ------------------------------------
  cat("--- Level 1 (Within-Group) ---\n")
  ## '0 +' marks a model without a random intercept (y ~ x would read as
  ## having one); the fixed intercept is then a common effect.
  lvl1_rhs <- paste(re_names, collapse = " + ")
  if (!("(Intercept)" %in% re_names)) lvl1_rhs <- paste("0 +", lvl1_rhs)
  cat(sprintf("  %s ~ %s\n\n", resp, lvl1_rhs))
  cat(sprintf("  Observations             : %d\n", n_obs))
  cat(sprintf("  Group-effect coefficients: %d\n", length(re_names)))
  cat(sprintf("  Group                    : %s  [%d levels]\n", grp, n_lev))
  if (!is.null(x$groupef.rank)) {
    n_full <- sum(x$groupef.rank)
    cat(sprintf("  Full-rank D_j: %d of %d groups\n", n_full, n_lev))
    if (n_full < n_lev) {
      deficient <- names(x$groupef.rank)[!x$groupef.rank]
      shown     <- deficient[seq_len(min(10L, length(deficient)))]
      suffix    <- if (length(deficient) > 10L)
        sprintf(", ... (%d more)", length(deficient) - 10L) else ""
      cat(sprintf("    rank-deficient: %s%s\n",
                  paste(shown, collapse = ", "), suffix))
    }
  }
  if (!is.null(x$groupef.glm_check) && !is.null(x$groupef.estimable)) {
    n_est <- sum(x$groupef.estimable[x$groupef.rank])
    cat(sprintf(
      "  Full-rank & estimable: %d of %d full-rank (%d of %d total %s)\n",
      n_est, n_full, n_est, n_lev, grp
    ))
    if (n_est < n_full) {
      not_est <- names(x$groupef.estimable)[x$groupef.rank & !x$groupef.estimable]
      shown   <- not_est[seq_len(min(10L, length(not_est)))]
      suffix  <- if (length(not_est) > 10L)
        sprintf(", ... (%d more)", length(not_est) - 10L) else ""
      cat(sprintf("    full-rank but not estimable: %s%s\n",
                  paste(shown, collapse = ", "), suffix))
    }
  }
  cat("\n")

  # ---- Common effects (coefficients without a group distribution) -----------
  if (length(x$commonef.names)) {
    cat("--- Common Effects (same for every group) ---\n")
    cat(sprintf("  %s\n", paste(x$commonef.names, collapse = " + ")))
    if (length(x$commonef.col_groups)) {
      n_est <- if (!is.null(x$groupef.estimable)) sum(x$groupef.estimable) else NA
      for (nm in names(x$commonef.col_groups)) {
        cat(sprintf("  %s: not absorbed by the group effects in %d of %s estimable %s\n", nm,
                    x$commonef.col_groups[[nm]], format(n_est), grp))
      }
    }
    status <- if (isTRUE(x$commonef.rank_ok)) {
      "identified"
    } else if (isFALSE(x$commonef.x_rank_ok)) {
      "NOT identified (collinear columns)"
    } else if (isFALSE(x$commonef.rank_ok)) {
      "NOT identified (absorbed by the group effects)"
    } else "unknown"
    cat(sprintf("  Status: %s\n\n", status))
  }

  # ---- Section 2: Level 2 (across-group) ------------------------------------
  cat("--- Level 2 (Across-Group) ---\n")

  w <- max(nchar(re_names))

  for (nm in re_names) {
    Xj    <- x$W[[nm]]
    other <- setdiff(colnames(Xj), "(Intercept)")

    hyper_rhs <- if (length(other) == 0L) "1" else paste(c("1", other), collapse = " + ")

    cat(sprintf("  %-*s ~ %s\n", w, nm, hyper_rhs))
  }
  cat("\n")

  # ---- Section 3: Hyper-design rank (estimable groups only) -----------------
  if (!is.null(x$popef.rank) && !is.null(x$groupef.estimable)) {
    n_est_groups <- sum(x$groupef.estimable)
    cat("--- Level 2 Rank ---\n")
    cat(sprintf("  (Restricted to %d estimable %s)\n\n", n_est_groups, grp))
    deficient_nms <- character(0)
    for (nm in re_names) {
      Xh      <- x$W[[nm]]
      p_hyper <- ncol(Xh)
      is_fr   <- if (nm %in% names(x$popef.rank)) x$popef.rank[[nm]] else NA
      status  <- if (isTRUE(is_fr)) "full-rank" else if (isFALSE(is_fr)) "RANK-DEFICIENT" else "unknown"
      cat(sprintf("  %-*s  groups=%-3d  predictors=%-2d  %s\n",
                  w, nm, n_est_groups, p_hyper, status))
      if (isFALSE(is_fr)) deficient_nms <- c(deficient_nms, nm)
    }
    # Per-RE deficient flags
    cat("\n")
    flag_strs <- ifelse(x$popef.deficient[re_names], "TRUE (deficient)", "FALSE")
    cat("  Rank-deficient flags:\n")
    for (nm in re_names) {
      cat(sprintf("    %-*s  %s\n", w, nm, flag_strs[nm]))
    }

    # Overall indicator
    ok_label <- if (isTRUE(x$popef.rank_ok)) "TRUE  -- model rank looks OK" else
                  "FALSE -- rank issues detected (see above)"
    cat(sprintf("\n  popef.rank_ok: %s\n", ok_label))

    if (length(deficient_nms) > 0L) {
      cat("\n")
      for (nm in deficient_nms) {
        cat(sprintf(
          "  NOTE: W for '%s' is rank-deficient after restricting to\n",
          nm))
        cat(sprintf(
          "  %d estimable %s. Consider removing predictors or merging\n",
          n_est_groups, grp))
        cat("  factor levels.\n")
      }
    }
    cat("\n")
  }

  invisible(x)
}


#' Weights and offset for rglmerb() / rglmerb_point(): explicit arguments must
#' agree with the design (checked first); non-Gaussian samplers use them on
#' every route; Gaussian models keep lmerb()'s route-specific gate.
#' @noRd
.lmebayes_gate_weights_offset_glmm <- function(design, offset, weights,
                                               offset_missing, weights_missing,
                                               family, disp_mode, where) {
  .lmebayes_check_explicit_weights_offset(
    design, offset, weights,
    offset_missing  = offset_missing,
    weights_missing = weights_missing,
    where           = where
  )
  if (identical(family$family, "gaussian")) {
    .lmebayes_gate_weights_offset_gaussian(
      design,
      route_ok = disp_mode %in% .lmebayes_weights_offset_gaussian_modes(),
      where    = where
    )
  }
  invisible(NULL)
}
