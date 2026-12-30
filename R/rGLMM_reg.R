#' Simulation Functions for Generalized Linear Mixed Models
#'
#' @description
#' Posterior draws for Bayesian generalized linear mixed models, given
#' design matrices \code{y}, \code{D}, \code{W} and population priors
#' \code{pfamily_list}. The model is the two-stage structure documented in
#' \code{\link{rLMM_reg}} with a link function applied within groups; see
#' \code{\link{rglmerb}} for the model statement and for how to read the
#' returned draws.
#'
#' These are the engine-level entry points, normally reached through
#' \code{\link{rglmerb}} (or \code{glmerb()} in \pkg{lmebayes}). Gaussian
#' responses use the \code{\link{rLMM_reg}} engines instead. Each returned
#' draw is one replicate chain's state at its final sweep.
#'
#' @section What the prior choices mean:
#' Callers never name a route. Given a non-Gaussian \code{family}, every
#' population component must be \code{dNormal}, so the between-group
#' variances \eqn{\tau^2_k} are known. The engine is
#' \code{rGLMM_reg_known_vcov}. A component that is not \code{dNormal} is
#' rejected. Estimated between-group variances are not supported yet.
#' A \code{gaussian()} family is handled by the \code{\link{rLMM_reg}}
#' engines instead.
#'
#' Because the observation-level dispersion is fixed by the family for
#' \code{poisson()} and \code{binomial()}, there is no residual-variance
#' decision to make: the second axis present in \code{\link{rLMM_reg}}
#' collapses.
#'
#' @section How this differs from the Gaussian case:
#' Three properties hold for every GLMM route and are worth knowing before
#' interpreting the output:
#' \describe{
#'   \item{No exact draws}{The posterior is never jointly Gaussian, so there
#'     is no closed form to sample from. Draws always come from the final
#'     sweep of a calibrated chain.}
#'   \item{\code{popef.mode} is a mode, not a mean}{With a skewed posterior
#'     the two differ, so the reported mode should not be read as a posterior
#'     mean the way it can be on the exact Gaussian route.}
#'   \item{The sweep count is certified for the ridge posterior}{The
#'     main-stage count \code{m_convergence} bounds the total-variation
#'     distance of each draw from the ridge-modified posterior at weight
#'     \code{rwt}, for chains started at the joint posterior mode (or one
#'     Newton step from it) \insertCite{Nygren2026}{glmbayesCore}. The
#'     distance to the true (\code{rwt = 0}) posterior is estimated, not
#'     bounded, by the importance weights in \code{ridge_weights}
#'     \insertCite{VehtariEtAl2024}{glmbayesCore}.}
#' }
#'
#' Because the chains start at the joint mode, the pilot stage that runs
#' first is only a timing run: its draws are kept in \code{pilot} for
#' inspection and are never part of the returned sample. See
#' \code{vignette("Core-30", package = "glmbayesCore")} for the pipeline and
#' \code{vignette("Core-29", package = "glmbayesCore")} for the theory.
#'
#' @param n Number of stored main-stage draws. If \code{length(n) > 1}, the
#'   length is used.
#' @param y Response vector of length \code{l2} (\code{= nrow(D)}).
#' @param D Level-1 design matrix (\code{l2 x p_re}). Must have unique,
#'   non-empty \code{colnames(D)}: these are the random-effect coefficient
#'   names used to key \code{W} and \code{pfamily_list} (there is no
#'   separate \code{groupef.names} argument to override them).
#' @param group Grouping factor of length \code{l2} (must be a \code{factor};
#'   \code{levels(group)} fixes the row order of \code{groupef} draws -- there
#'   is no separate \code{group_levels} argument. To use a level order/superset
#'   not present in the observed data, construct \code{group} as
#'   \code{factor(observed_group, levels = full_superset)} yourself. The name
#'   used for the grouping column in \code{groupef} (\code{group_name})
#'   is resolved from \code{attr(group, "group_name")} if set, otherwise from
#'   \code{group}'s own variable name via \code{substitute()} -- this only
#'   works when \code{group} is passed as a bare variable (e.g.
#'   \code{group = school_id}); otherwise attach the name yourself via
#'   \code{attr(group, "group_name") <- "school_id"}.
#' @param W Named list of group-level design matrices (\code{J x q_k}),
#'   one per column of \code{D}.
#' @param pfamily_list Named list of population \code{pfamily} objects. Every
#'   component must be \code{dNormal}. The fixed \code{dispersion}
#'   \eqn{\tau^2_k} of each component is assembled into the diagonal group
#'   random-effect prior precision. Estimated between-group variances are
#'   not supported yet.
#' @param dispprior_list Observation-dispersion prior container:
#'   \code{dispersion} (required for \code{gaussian()}), optional \code{ddef}.
#'   For non-Gaussian families this is often an empty list. The group
#'   random-effect prior precision (formerly a separate \code{P}/\code{Sigma}
#'   field) is always derived internally from \code{pfamily_list};
#'   \code{dispprior_list} must not contain \code{P} or \code{Sigma}.
#' @param icm_tol,icm_maxit ICM convergence controls for the internal
#'   population start. The ICM stops when the largest change in the
#'   population effects, measured in posterior standard deviations, falls
#'   below \code{icm_tol} (default \code{1e-6}), and warns when that has not
#'   happened after \code{icm_maxit} iterations.
#' @param offset,weights Observation offset and prior weights (glmbayes-style
#'   formals: \code{offset = NULL}, \code{weights = 1}). Normalized to length
#'   \code{length(y)} and echoed on the return as \code{offset}/
#'   \code{offset2}/\code{prior.weights}. Prior weights are read as in
#'   \code{glm()} (binomial trials with a proportion response, Poisson
#'   likelihood weights, Gamma precision weights) and, with the offset, enter
#'   every Block 1 likelihood, the ICM start and the curvature behind the
#'   convergence certificates of \code{rGLMM_reg_known_vcov()}.
#' @param family Likelihood family (length-\code{l2} recycling rules follow
#'   the group-level likelihood).
#' @param gap_tol Legacy mode--mean gap for pilot chain count when \code{tv_tol}
#'   is \code{NULL}.
#' @param tv_tol Total-variation tolerance for Theorem~3 calibration.
#'   \code{n_pilot}, \code{m_convergence_pilot}, and main-stage
#'   \code{m_convergence} are derived internally.
#' @param rwt Ridge weight in \code{(0, 1]}, default \code{0.01}. For a
#'   non-Gaussian family this scales the mode curvature in the ridge rate,
#'   which sets the main-stage sweep count for a start at the joint
#'   posterior mode (a priori gradient bound with the gradient-certificate
#'   starting constant; see
#'   \code{vignette("Core-29", package = "glmbayesCore")},
#'   Corollaries 4.7 and 4.8, with the offsets of Propositions F.2 and F.3 in
#'   \code{vignette("Core-29-S02", package = "glmbayesCore")}).
#'   When that count is
#'   finite and no population component is ING, the pilot is only a timing
#'   run (about 1\% of \code{n} chains, at least 10, at the same count from
#'   the mode; its draws are not used by the main stage) and the main stage
#'   starts at the mode; otherwise the pilot stays on the Theorem~3 schedule. In
#'   \code{rGLMM_reg_known_vcov} (compiled
#'   sweep) the group likelihood in both stages is raised to the power
#'   \code{1 - rwt}; for Poisson, binomial and Gamma the ridge term at the
#'   posterior mode is added to the group prior.
#'   \code{rwt} must be below 1 there. For a non-Gaussian family the weight
#'   is raised above this value when \code{lambda*_ridge} at it exceeds
#'   \code{rwt_lambda_max}, up to option \code{glmbayesCore.rwt_max}
#'   (default \code{0.5}).
#' @param rwt_lambda_max Cap on \code{lambda*_ridge} in \code{(0, 1)}.
#'   \code{NULL} (default) reads option \code{glmbayesCore.rwt_lambda_max}
#'   (default \code{0.99}; \code{options(glmbayesCore.rwt_lambda_max = NULL)}
#'   turns the raise off). A number overrides the option for this call.
#'   \code{NA} keeps the supplied \code{rwt}. Ignored for a Gaussian family.
#' @param gradient Logical, default \code{FALSE}. With the default the
#'   main stage runs the certified count from the a priori gradient bound
#'   (Corollary 4.8). \code{TRUE} estimates the marginal gradient at the
#'   joint posterior mode by Monte Carlo and runs the count from the smaller
#'   of that and the Proposition F.4 bound, certified as
#'   \code{TV <= tv_tol} with confidence \code{1 - mc_alpha}. Applies only
#'   to non-Gaussian families with all population components
#'   \code{dNormal} and a non-\code{NULL} \code{tv_tol}; ignored otherwise.
#' @param newton Logical, default \code{FALSE}. \code{TRUE} (which implies
#'   \code{gradient = TRUE}) takes one Newton step towards the marginal mode
#'   from the gradient batch, certifies the new start with a fresh batch,
#'   and starts the main stage there when that gives the smaller bound.
#' @param mc_alpha Confidence level of the Monte Carlo certificate is
#'   \code{1 - mc_alpha}; default \code{0.05}. Used when \code{gradient}
#'   or \code{newton} is \code{TRUE}.
#' @param mc_target_pct Monte Carlo draws per group are planned so the
#'   certified count is at most this fraction above its zero-gradient best
#'   case; default \code{0.01}. \code{NULL} or \code{NA} uses a fixed
#'   number of draws (option \code{glmbayesCore.mc_M}, default 10000).
#' @param mode_gap_max Pilot inner-sweep calibration when a pilot stage runs.
#' @param Gridtype,n_envopt,use_parallel,use_opencl Reserved (not yet forwarded).
#' @param verbose Print stage headers and convergence calibration lines.
#' @param progbar Progress bars during sampling.
#' @param stage_verbose Print pilot chi-squared and post-pilot UB diagnostics.
#' @param rate_calibration Optional rate object for \code{stage_verbose}.
#' @param collect_block1 Collect \code{groupef} draws from main chains.
#'
#' @return An object of class \code{c("<route>", "rGLMM_reg", "list")}, where
#'   \code{<route>} is \code{"rGLMM_reg_known_vcov"}. Components use package
#'   \strong{group}/\strong{population} names (see
#'   \code{vignette("Core-28", package = "glmbayesCore")}),
#'   in glm/glmbayes-style order:
#'   \describe{
#'     \item{\code{groupef}}{Draws of non-centered group coefficients
#'       \eqn{\beta_j} (when \code{collect_block1} is \code{TRUE}): grouping
#'       column plus one column per \code{colnames(D)}.}
#'     \item{\code{groupef.mode}}{\eqn{J \times p_{re}} matrix of ICM group
#'       coefficients \eqn{\hat\beta_j}. \strong{Not} \code{lme4}'s mean-zero
#'       \eqn{u_j}.}
#'     \item{\code{groupef.iters}}{Optional group-level envelope iteration counts.}
#'     \item{\code{popef}}{Named list of \code{n x q_k} matrices of population
#'       coefficient draws \eqn{\gamma_k}.}
#'     \item{\code{popef.mode}, \code{popef.init}}{ICM population point estimates
#'       and main-stage starts.}
#'     \item{\code{popef.dispersion}, \code{popef.iters}}{Optional population
#'       per-draw diagnostics when produced by the sampler.}
#'     \item{\code{pfamily_list}, \code{dispprior_list}}{Population and
#'       observation-dispersion priors that were used.}
#'     \item{\code{prior.weights}, \code{offset}, \code{offset2}}{Normalized
#'       copies of the \code{weights}/\code{offset} arguments (glmbayes
#'       naming). Not yet consumed by sampling.}
#'     \item{\code{any_non_normal}}{Whether any population component is not
#'       \code{dNormal}.}
#'     \item{\code{family}, \code{design}, \code{n}}{Likelihood family, matrix
#'       inputs (including echoed \code{weights}/\code{offset}), and chain
#'       count.}
#'     \item{\code{call}}{Matched call.}
#'     \item{\code{m_convergence}}{Inner Gibbs sweeps per stored main-stage
#'       draw.}
#'     \item{\code{convergence_info}}{Theorem~3 / UB calibration details,
#'       including \code{draw_engine} and \code{icm_info}.
#'       \code{draw_engine} is \code{"rGLMM_sweep_cpp"} on
#'       \code{rGLMM_reg_known_vcov} (compiled sweep). For a non-Gaussian
#'       family, \code{ridge} holds the joint-mode-start count at curvature
#'       weights scaled by \code{rwt} (\code{lambda_star}, \code{q},
#'       \code{sum_q}, gradient bound \code{G}, starting constant \code{D},
#'       \code{k}, \code{m_convergence}). That count is the main-stage
#'       length.}
#'     \item{\code{rwt}}{Ridge weight used. For a non-Gaussian family this
#'       is the supplied weight, raised when \code{lambda*_ridge} at that
#'       weight would exceed \code{rwt_lambda_max}. It
#'       sets the non-Gaussian main-stage sweep count and, in
#'       \code{rGLMM_reg_known_vcov}, scales the group likelihood weights by
#'       \code{1 - rwt}.}
#'     \item{\code{rwt_requested}}{Ridge weight supplied to the call, before
#'       any raise.}
#'     \item{\code{ridge_weights}}{Importance weights from the ridged draws
#'       to the \code{rwt = 0} posterior, one per chain in draw order (entry
#'       \code{i} goes with row \code{i} of each \code{popef} matrix and the
#'       \code{groupef} rows with \code{draw == i}). A list with \code{rwt},
#'       the ridge gap \code{h}, \code{log_weights} (\code{rwt * h}),
#'       normalized \code{weights}, \code{psis_log_weights} (Pareto-smoothed
#'       and normalized, log scale, from \code{loo::psis()}; \code{NULL} if
#'       that fit fails),
#'       and the diagnostics \code{tv}, \code{ess}, \code{n} and \code{k_hat}
#'       reported by the \code{[ridge]} message. \code{NULL} when no ridge
#'       term is used (Gaussian family).}
#'     \item{\code{gradient}, \code{newton}, \code{mc_alpha},
#'       \code{mc_target_pct}}{The Monte Carlo certificate arguments as
#'       used (\code{gradient} is \code{TRUE} when \code{newton} is;
#'       \code{mc_target_pct} is \code{NULL} for a fixed number of draws).
#'       The certificate itself, when computed, is in
#'       \code{convergence_info$ridge$mc} and
#'       \code{convergence_info$ridge$newton}.}
#'     \item{\code{pilot}}{When a pilot ran: list with \code{n},
#'       \code{m_convergence}, \code{chisq}, and \code{draws}; otherwise
#'       \code{NULL}. After a timing run (\code{convergence_info$n_pilot_source}
#'       is \code{"timing"}), \code{chisq} is \code{NULL} and \code{draws}
#'       are kept for inspection only; the main stage does not use them.}
#'     \item{\code{sweep_history}}{Main-stage sweep history when collected.}
#'   }
#'
#' @family mixedsimfuncs
#' @references
#'   \insertAllCited{}
#' @seealso \code{\link{rGLMM_sweep}}, \code{\link{rLMM_reg}},
#'   \code{\link{rglmerb}}, \code{\link{print_groupef}}.
#'
#'   Vignettes: \code{vignette("Core-30", package = "glmbayesCore")}
#'   (implementation), \code{vignette("Core-29", package = "glmbayesCore")}
#'   (theory).
#' @example inst/examples/Ex_rGLMM_reg.R
#' @name rGLMM_reg
#' @order 1
NULL

#' Shared matrix-level validation for GLMM replicate-chain engines
#'
#' \code{groupef.names} and \code{group_levels} are no longer separate
#' arguments: they are always \code{colnames(D)} and \code{levels(group)}
#' respectively. \code{group_name} must already be resolved by the caller
#' (see \code{\link{.lmebayes_resolve_group_name}}); this function only
#' sanity-checks it. \code{dispprior_list} must not contain \code{P}/
#' \code{Sigma}: the group random-effect prior precision is derived
#' internally from \code{pfamily_list} and injected here.
#' @noRd
.rGLMM_validate_matrix_inputs <- function(
    n,
    y,
    D,
    group,
    W,
    tv_tol,
    group_name,
    family,
    mode_gap_max,
    gap_tol,
    pfamily_list,
    dispprior_list,
    rwt = 0.01,
    rwt_lambda_max = NULL,
    mc_args = .lmebayes_validate_mc_args()
) {
  family <- .two_block_normalize_family(family)
  is_gaussian <- identical(family$family, "gaussian")
  rwt <- .lmebayes_validate_rwt(rwt)
  rwt_lambda_max <- .rGLMM_resolve_rwt_lambda_max(rwt_lambda_max)

  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n[1L])
  if (n < 1L) stop("'n' must be at least 1.", call. = FALSE)

  gap_tol <- .two_block_validate_gap_tol(gap_tol)

  if (!is.null(mode_gap_max)) {
    if (!is.numeric(mode_gap_max) || length(mode_gap_max) != 1L ||
        !is.finite(mode_gap_max) || mode_gap_max <= 0) {
      stop("'mode_gap_max' must be a single positive finite number.",
           call. = FALSE)
    }
  }

  y <- as.vector(y)
  D <- as.matrix(D)
  l2 <- nrow(D)
  if (length(y) != l2) {
    stop("length(y) must equal nrow(D).", call. = FALSE)
  }

  re_names <- colnames(D)
  if (is.null(re_names) || length(re_names) != ncol(D) || anyNA(re_names) ||
      any(!nzchar(re_names)) || anyDuplicated(re_names)) {
    stop(
      "'D' must have unique, non-empty column names (colnames(D)); ",
      "there is no 'groupef.names' argument to override this.",
      call. = FALSE
    )
  }

  if (!is.factor(group)) {
    stop(
      "'group' must be a factor (wrap with factor(group, levels = ...) ",
      "to control level order or supply a fixed superset of levels); ",
      "there is no 'group_levels' argument to override this.",
      call. = FALSE
    )
  }
  group_levels <- levels(group)
  if (length(group_levels) < 1L) {
    stop("'group' must have at least one level.", call. = FALSE)
  }

  if (is.null(group_name) || !nzchar(group_name)) {
    stop(
      "'group_name' could not be derived and was not supplied; ",
      "pass 'group_name' explicitly.",
      call. = FALSE
    )
  }

  if (!is.list(W) || is.data.frame(W)) {
    stop("'W' must be a list of design matrices.", call. = FALSE)
  }
  if (length(W) != length(re_names)) {
    stop("length(W) must equal ncol(D) = ", length(re_names), ".",
         call. = FALSE)
  }
  if (!setequal(names(W), re_names)) {
    stop(
      "names(W) must match colnames(D): ",
      paste(re_names, collapse = ", "), ".", call. = FALSE
    )
  }
  W <- W[re_names]

  pfamily_list <- .two_block_validate_pfamily_list(
    pfamily_list, re_names, J = length(group_levels)
  )
  pf_summary <- .two_block_summarize_pfamily_list(pfamily_list)

  if (!is.null(tv_tol)) {
    if (!is.numeric(tv_tol) || length(tv_tol) != 1L ||
        !is.finite(tv_tol) || tv_tol <= 0 || tv_tol >= 1) {
      stop("'tv_tol' must be a single value in (0, 1).", call. = FALSE)
    }
  }

  if (!is.null(dispprior_list$P) || !is.null(dispprior_list$Sigma)) {
    stop(
      "'dispprior_list' must not contain 'P'/'Sigma'; the group random-effect ",
      "prior precision is derived internally from 'pfamily_list'.",
      call. = FALSE
    )
  }
  dispprior_list$P <- .rLMM_P_from_pfamily_list(pfamily_list, re_names)

  .two_block_validate_block1_prior(dispprior_list, family = family)

  list(
    n              = n,
    y              = y,
    D              = D,
    group          = group,
    W              = W,
    re_names       = re_names,
    group_levels   = group_levels,
    group_name     = group_name,
    family         = family,
    is_gaussian    = is_gaussian,
    dispprior_list = dispprior_list,
    pfamily_list   = pfamily_list,
    pf_summary     = pf_summary,
    ptypes         = pf_summary$ptypes,
    any_non_normal = pf_summary$any_non_normal,
    tv_tol         = tv_tol,
    gap_tol        = gap_tol,
    rwt            = rwt,
    rwt_lambda_max = rwt_lambda_max,
    mc_args        = mc_args
  )
}

#' Main GLMM sampling pipeline entry (ICM, optional pilot, main sweep)
#'
#' Non-Gaussian models whose population components are all \code{dNormal}
#' run both stages on the indexed C++ sweep (\code{.rGLMM_sweep_cpp});
#' anything else stays on \code{rGLMM_sweep}.
#' @noRd
.rGLMM_reg_run <- function(
    inp,
    icm_tol,
    icm_maxit,
    mode_gap_max,
    verbose,
    progbar,
    stage_verbose,
    rate_calibration,
    collect_block1,
    engine_label,
    result_class,
    cl
) {
  use_cpp <- !isTRUE(inp$is_gaussian) && isTRUE(inp$pf_summary$all_dNormal)
  .rGLMM_reg_run_pipeline(
    sweep_fn           = if (use_cpp) .rGLMM_sweep_cpp else rGLMM_sweep,
    draw_engine        = if (use_cpp) "rGLMM_sweep_cpp" else "rGLMM_sweep",
    inp                = inp,
    icm_tol            = icm_tol,
    icm_maxit          = icm_maxit,
    mode_gap_max       = mode_gap_max,
    verbose            = verbose,
    progbar            = progbar,
    stage_verbose      = stage_verbose,
    rate_calibration   = rate_calibration,
    collect_block1     = collect_block1,
    engine_label       = engine_label,
    result_class       = result_class,
    cl                 = cl
  )
}

#' Full GLMM sampling pipeline (same as \code{.rGLMM_reg_run}; reserved for
#' future pilot-policy split)
#' @noRd
.rGLMM_reg_run_with_pilot <- function(
    inp,
    icm_tol,
    icm_maxit,
    mode_gap_max,
    verbose,
    progbar,
    stage_verbose,
    rate_calibration,
    collect_block1,
    engine_label,
    result_class,
    cl
) {
  .rGLMM_reg_run_pipeline(
    inp                = inp,
    icm_tol            = icm_tol,
    icm_maxit          = icm_maxit,
    mode_gap_max       = mode_gap_max,
    verbose            = verbose,
    progbar            = progbar,
    stage_verbose      = stage_verbose,
    rate_calibration   = rate_calibration,
    collect_block1     = collect_block1,
    engine_label       = engine_label,
    result_class       = result_class,
    cl                 = cl
  )
}

#' Shared GLMM replicate-chain pipeline (sweep-outer driver)
#'
#' @param sweep_fn Sweep function. The default is \code{rGLMM_sweep}.
#'   \code{.rGLMM_reg_run_pipeline_indexed} / \code{_cpp} pass the dev
#'   tracked variants of \code{.rGLMM_sweep_indexed} / \code{.rGLMM_sweep_cpp},
#'   whose output adds \code{prior_track}.
#' @param draw_engine Character stored on \code{convergence_info$draw_engine}.
#' @noRd
.rGLMM_reg_run_pipeline <- function(
    inp,
    icm_tol,
    icm_maxit,
    mode_gap_max,
    verbose,
    progbar,
    stage_verbose,
    rate_calibration,
    collect_block1,
    engine_label,
    result_class,
    cl,
    sweep_fn = rGLMM_sweep,
    draw_engine = "rGLMM_sweep"
) {
  n              <- inp$n
  y              <- inp$y
  D              <- inp$D
  group          <- inp$group
  W              <- inp$W
  re_names       <- inp$re_names
  group_levels   <- inp$group_levels
  group_name     <- inp$group_name
  family         <- inp$family
  is_gaussian    <- inp$is_gaussian
  dispprior_list     <- inp$dispprior_list
  pfamily_list   <- inp$pfamily_list
  pf_summary     <- inp$pf_summary
  ptypes         <- inp$ptypes
  any_non_normal <- inp$any_non_normal
  tv_tol         <- inp$tv_tol
  gap_tol        <- inp$gap_tol
  rwt            <- inp$rwt
  rwt_lambda_max <- inp$rwt_lambda_max
  mc_args        <- if (is.null(inp$mc_args)) {
    .lmebayes_validate_mc_args()
  } else {
    inp$mc_args
  }
  n_pilot_arg         <- NULL
  m_convergence_pilot <- NULL

  will_pilot <- .two_block_pilot_will_run(
    is_gaussian, n_pilot_arg, gap_tol, tv_tol,
    any_non_normal = any_non_normal
  )
  run_pilot <- will_pilot
  run_ub    <- will_pilot && !is.null(tv_tol)

  if (run_pilot && is.null(m_convergence_pilot)) {
    m_convergence_pilot <- if (!is.null(tv_tol)) {
      NULL
    } else {
      10L
    }
  }

  ## Prior weights and offset: the Block 1 spec, the ICM, the curvature at
  ## the mode and the certificates all read them from this design.
  n_obs_design <- length(y)
  design <- list(
    y             = y,
    D             = D,
    group         = factor(group, levels = group_levels),
    W             = W,
    groupef.names = re_names,
    group_name    = group_name,
    weights       = rep_len(as.numeric(if (is.null(inp$weights)) 1 else inp$weights),
                            n_obs_design),
    offset        = rep_len(as.numeric(if (is.null(inp$offset)) 0 else inp$offset),
                            n_obs_design)
  )
  plan <- inp$plan
  if (!is.null(plan)) {
    return(.rGLMM_reg_run_topup(
      inp            = inp,
      plan           = plan,
      design         = design,
      sweep_fn       = sweep_fn,
      draw_engine    = draw_engine,
      collect_block1 = collect_block1,
      progbar_use    = isTRUE(progbar) || isTRUE(verbose) ||
        isTRUE(stage_verbose),
      result_class   = result_class,
      cl             = cl
    ))
  }

  icm <- .two_block_icm_at_start(
    design       = design,
    prior_list   = dispprior_list,
    pfamily_list = pfamily_list,
    re_names     = re_names,
    family       = family,
    tol          = icm_tol,
    maxit        = icm_maxit
  )
  fixef_mode <- icm$start
  b_start    <- icm$b_start
  ranef_mode <- b_start
  icm_info   <- icm$icm
  if (isTRUE(verbose)) {
    if (isTRUE(any_non_normal)) {
      icm_what <- "population start at lmer tau^2 plug-in"
    } else if (is_gaussian) {
      icm_what <- "ICM posterior mean"
    } else {
      icm_what <- "ICM posterior mode"
    }
    message(sprintf(
      "  %s: %s (converged: %s, %d iter, delta = %.2e)\n\n",
      engine_label,
      icm_what,
      icm_info$converged,
      icm_info$iterations,
      icm_info$delta
    ))
  }

  sweep_fn_use <- .rGLMM_bind_sweep_fn(sweep_fn, design, re_names,
                                       group_levels, fixef_mode)

  fixef_mode_ref <- fixef_mode
  b_mode_ref     <- b_start
  progbar_use    <- isTRUE(progbar) || isTRUE(verbose) || isTRUE(stage_verbose)

  rate <- .rGLMM_rate_at_mode(
    design       = design,
    dispprior_list   = dispprior_list,
    pfamily_list = pfamily_list,
    family       = family,
    b_mode       = b_start,
    group_levels = group_levels,
    is_gaussian  = is_gaussian,
    rwt          = rwt,
    rwt_lambda_max = rwt_lambda_max
  )
  rwt_requested <- rwt
  if (!is.null(rate$rwt_used) && is.finite(rate$rwt_used)) {
    rwt <- rate$rwt_used
  }
  cap_msg <- .rGLMM_rwt_cap_message(rate$rwt_cap)
  if (!is.null(cap_msg)) message(cap_msg)
  shrink_used <- rate$component_shrinkage_ridge
  shrink_rwt <- rwt
  if (is.null(shrink_used)) {
    shrink_used <- rate$component_shrinkage
    shrink_rwt <- 1
  }
  shrink_txt <- .two_block_shrinkage_text(shrink_used)
  share_tbl <- .rGLMM_rwt_share_table(rate$rwt_grid, tv_tol)
  if (!is.null(share_tbl)) message(share_tbl)

  m_min <- NULL
  if (!is.null(tv_tol)) {
    m_min <- .two_block_cap_inner_sweeps(
      two_block_l_for_tv(rate, tv_tol, method = "theorem3") + 1L
    )
  }

  ## Main-stage sweep count for the ridge model from the joint-mode start
  ## (Corollaries 4.6-4.8, Procedure 4.9).
  ridge <- NULL
  if (!is_gaussian && !is.null(tv_tol)) {
    ridge <- .rGLMM_ridge_sweep_bound(
      design         = design,
      dispprior_list = dispprior_list,
      pfamily_list   = pfamily_list,
      family         = family,
      b_mode         = b_start,
      group_levels   = group_levels,
      rwt            = rwt,
      tv_tol         = tv_tol,
      icm_residual   = icm$residual
    )
  }
  if (!is.null(ridge)) {
    ridge$start_fixef <- fixef_mode
    ridge$start_label <- "ICM point"
  }
  mc_set <- .two_block_mc_certificate_settings(mc_args)
  mc_applies <- !is.null(ridge) && is.finite(ridge$m_convergence) &&
    !isTRUE(any_non_normal) && is.finite(ridge$lambda_star) &&
    ridge$lambda_star > 0 && ridge$lambda_star < 1
  if (mc_args$gradient && !mc_applies && isTRUE(verbose)) {
    message("[plan] 'gradient' / 'newton' ignored: they need a ",
            "non-Gaussian family, all-dNormal population priors, a ",
            "non-NULL tv_tol and a finite ridge sweep count.")
  }
  if (mc_set$method %in% c("compare", "use") && mc_applies) {
    mc_plan <- if (is.null(mc_set$target_pct)) {
      NULL
    } else {
      .rGLMM_mc_plan_M(ridge$lambda_star, ridge$q, tv_tol, mc_set$alpha,
                       mc_set$target_pct, mc_set$M_max)
    }
    mc_M <- if (is.null(mc_plan)) mc_set$M else mc_plan$M
    mc_index_map <- .two_block_index_map(
      design       = design,
      re_names     = re_names,
      group_levels = group_levels,
      fixef_start  = fixef_mode
    )
    mc_batch <- function(fixef, want_V) {
      .rGLMM_mc_certificate(
        design         = design,
        dispprior_list = dispprior_list,
        pfamily_list   = pfamily_list,
        family         = family,
        re_names       = re_names,
        group_levels   = group_levels,
        index_map      = mc_index_map,
        fixef_mode     = fixef_mode,
        b_start        = b_start,
        rwt            = rwt,
        ridge          = ridge,
        M              = mc_M,
        alpha          = mc_set$alpha,
        tv_tol         = tv_tol,
        fixef          = fixef,
        want_V         = want_V,
        want_gap       = want_V
      )
    }
    if (progbar_use) {
      message(sprintf(paste0(
        "[plan] initializing the %s: Monte Carlo sweep certificate with ",
        "%s draws per group (no progress bar for this step)"),
        if (mc_set$newton) "gradient and Newton steps" else "gradient step",
        format(mc_M, big.mark = ",")))
    }
    ridge$mc <- mc_batch(fixef_mode, want_V = TRUE)
    if (!is.null(ridge$mc)) {
      ridge$mc$target_pct <- mc_set$target_pct
      ridge$mc$M_max      <- mc_set$M_max
      ridge$mc$capped     <- if (is.null(mc_plan)) NA else mc_plan$capped
      ridge$mc$m_zero     <- if (is.null(mc_plan)) NA_integer_ else mc_plan$m_zero
      ## Candidates: min(Cor. 4.8, F.4) at the ICM point; after a Newton
      ## step, min(Cor. 4.8 at the ICM point, F.4 at the new point from a
      ## fresh batch). The step is decided from the ICM batch alone, so one
      ## Monte Carlo certificate is used either way and alpha is unchanged.
      cand_D <- ridge$mc$D_min
      cand_m <- ridge$mc$m_min
      cand_start <- fixef_mode
      cand_label <- "ICM point"
      if (mc_set$newton) {
        nt <- .rGLMM_mc_newton_step(ridge$mc, ridge, fixef_mode,
                                    shrink = mc_set$newton_shrink)
        if (nt$step) {
          if (progbar_use) {
            message(sprintf(paste0(
              "[plan] Newton step: certifying the new point with a fresh ",
              "batch (first batch took %.1f s)"), ridge$mc$secs))
          }
          nt$mc <- mc_batch(nt$fixef, want_V = TRUE)
          nt$noise <- sqrt(max(sum(diag(solve(ridge$P0, nt$mc$V))), 0) /
                             mc_M)
          cand_D <- nt$mc$D_min
          cand_m <- nt$mc$m_min
          if (nt$mc$D < ridge$D) {
            cand_start <- nt$fixef
            cand_label <- "Newton point"
          }
          if (nt$mc$g_norm > 3 * nt$noise) {
            warning(sprintf(paste0(
              "Newton step undershot: ||g_hat|| at the new point is %.3g, ",
              "%.1f times its noise level %.3g."),
              nt$mc$g_norm, nt$mc$g_norm / nt$noise, nt$noise),
              call. = FALSE)
          }
        }
        ridge$newton <- nt
      }
      ridge$mc_choice <- list(D = cand_D, m = cand_m, label = cand_label)
      ## Bounds from D_min hold with confidence 1 - alpha over the
      ## certification draws.
      ridge$mc_used <- identical(mc_set$method, "use") && is.finite(cand_m)
      if (ridge$mc_used) {
        ridge$D_cor48 <- ridge$D
        ridge$m_cor48 <- ridge$m_convergence
        ridge$k_cor48 <- ridge$k
        ridge$D <- cand_D
        ridge$m_convergence <- as.integer(cand_m)
        ridge$k <- ridge$m_convergence - 1L
        ridge$start_fixef <- cand_start
        ridge$start_label <- cand_label
      }
      at_newton <- isTRUE(ridge$mc_used) &&
        identical(cand_label, "Newton point")
      ridge$ess_forecast <- .rGLMM_ess_forecast(
        if (at_newton) ridge$newton$mc else ridge$mc, ridge, rwt, n
      )
      if (!is.null(ridge$ess_forecast)) {
        ridge$ess_forecast$start <- if (at_newton) "Newton point" else "ICM point"
        if (progbar_use && .rGLMM_plan_detail()) {
          message(.rGLMM_ess_forecast_message(ridge$ess_forecast))
        }
      }
    }
  }

  p_dim            <- sum(vapply(fixef_mode, length, integer(1L)))
  D_max            <- if (!is.null(mode_gap_max)) sqrt(p_dim) * mode_gap_max else 0
  m_pilot_from_gap <- NULL

  ## With a finite ridge count and no ING components, the main stage starts at
  ## the joint mode with a count certified for that start, so the pilot is
  ## only a timing run:
  ## a few chains of the main sampler, for at most .rGLMM_timing_sweeps()
  ## sweeps, whose draws the main stage does not use.
  timing_only <- run_pilot && !isTRUE(any_non_normal) &&
    !is.null(ridge) && is.finite(ridge$m_convergence)

  if (timing_only) {
    m_convergence_pilot <- .rGLMM_timing_sweeps(ridge$m_convergence)
    pilot_plan <- list(
      n_pilot         = .rGLMM_timing_chains(n),
      n_pilot_source  = "timing",
      m_convergence   = as.integer(ridge$m_convergence),
      m_certificate   = NULL,
      pilot_cost_opt  = NULL,
      n_pilot_gap_tol = NULL
    )
  } else {
    if (run_pilot && is.null(m_convergence_pilot) && !is.null(tv_tol)) {
      erf1_inv_tv <- stats::qnorm((tv_tol + 1) / 2) / sqrt(2)
      c_tol       <- erf1_inv_tv * 2 * sqrt(2)
      m_pilot_from_gap <- .two_block_m_pilot_from_gap(rate, D_max, c_tol, m_min)
      m_convergence_pilot <- m_pilot_from_gap
    }

    pilot_plan <- .two_block_resolve_pilot_plan(
      is_gaussian         = is_gaussian,
      n                   = n,
      n_pilot_arg         = n_pilot_arg,
      gap_tol             = gap_tol,
      tv_tol              = tv_tol,
      m_convergence_user  = NULL,
      m_convergence_pilot = m_convergence_pilot,
      rate                = rate,
      p_dim               = p_dim,
      m_min               = m_min,
      any_non_normal      = any_non_normal
    )
  }
  n_pilot          <- pilot_plan$n_pilot
  m_convergence    <- pilot_plan$m_convergence
  pilot_cost_opt   <- pilot_plan$pilot_cost_opt
  run_pilot        <- n_pilot > 0L
  run_ub           <- run_pilot && !is.null(tv_tol) && !timing_only

  if (is.null(m_min) && !run_pilot) {
    m_convergence <- 10L
  }

  if (is.null(rate_calibration) && !is.null(tv_tol)) {
    rate_calibration <- list(
      lambda_star = rate$lambda_star,
      eigenvalues = rate$eigenvalues,
      m_min       = m_min
    )
  }

  calib_label <- if (is_gaussian) {
    "exact (Gaussian posterior)"
  } else {
    sprintf("approximate (local-Gaussian at mode, %s)", family$family)
  }
  if (isTRUE(any_non_normal)) {
    calib_label <- paste0(
      calib_label,
      "; conservative: non-dNormal RE dispersion (disp_lower plug-in)"
    )
  }

  plan_detail <- .rGLMM_plan_detail()
  if (isTRUE(verbose) && plan_detail && !is.null(tv_tol)) {
    message(sprintf(
      paste0(
        "--- %s: convergence calibration [%s]:\n",
        "    lambda* = %.4f, tv_tol = %g => m_min = %d (mode start), ",
        "main m_convergence = %d ---\n\n"
      ),
      engine_label, calib_label, rate$lambda_star, tv_tol, m_min,
      if (!is.null(ridge) && is.finite(ridge$m_convergence)) {
        as.integer(ridge$m_convergence)
      } else {
        m_convergence
      }
    ))
    if (!is.null(ridge)) {
      m_txt <- if (is.finite(ridge$m_convergence)) {
        as.character(ridge$m_convergence)
      } else {
        "NA"
      }
      lam_txt <- if (is.finite(ridge$lambda_star)) {
        sprintf("%.4f", ridge$lambda_star)
      } else {
        "NA"
      }
      q_txt <- if (is.finite(ridge$q)) {
        as.character(as.integer(ridge$q))
      } else {
        "NA"
      }
      ing_note <- if (isTRUE(any_non_normal)) {
        " (likelihood weights only; tau^2 plug-in unchanged)"
      } else {
        ""
      }
      route_txt <- if (identical(ridge$offset_bound, "sqrtq") ||
                       !is.finite(ridge$g_bar)) {
        "Cor. 4.7 with Prop. F.2 offsets, ICM start"
      } else {
        sprintf("Cor. 4.7/4.8 with Prop. F.3 offsets, ICM start, ||r|| = %.2g",
                ridge$r_norm)
      }
      if (isTRUE(ridge$mc_used)) {
        message(sprintf(
          paste0(
            "--- %s: ridge bound [%s, rwt = %g, main stage]%s:\n",
            "    lambda*_ridge = %s, q = %s, sum q_j = %d, G = %.3g, D = %.3g",
            " => m_cor48 = %d; Prop. F.4 in use (confidence %g, start at ",
            "the %s): D = %.3g => m_ridge = %s ---\n\n"
          ),
          engine_label, route_txt, ridge$rwt, ing_note, lam_txt, q_txt,
          as.integer(ridge$sum_q), ridge$G, ridge$D_cor48,
          as.integer(ridge$m_cor48), 1 - ridge$mc$alpha, ridge$start_label,
          ridge$D, m_txt
        ))
      } else {
        message(sprintf(
          paste0(
            "--- %s: ridge bound [%s, rwt = %g, main stage]%s:\n",
            "    lambda*_ridge = %s, q = %s, sum q_j = %d, G = %.3g, D = %.3g",
            " => m_ridge = %s ---\n\n"
          ),
          engine_label, route_txt, ridge$rwt, ing_note, lam_txt, q_txt,
          as.integer(ridge$sum_q), ridge$G, ridge$D, m_txt
        ))
      }
    }
    if (run_pilot && !is.null(mode_gap_max) && !is.null(m_pilot_from_gap)) {
      message(sprintf(
        paste0(
          "--- %s: pilot sweep calibration [mode_gap_max = %g SD/dim, p = %d, ",
          "D_max = %.4f]:\n    m_min = %d, lambda* = %.4f => ",
          "m_convergence_pilot = %d ---\n\n"
        ),
        engine_label, mode_gap_max, p_dim, D_max, m_min,
        rate$lambda_star, m_convergence_pilot
      ))
    }
    if (run_pilot && timing_only) {
      message(sprintf(
        "--- %s: timing run [%d chains x %d sweeps at the mode; draws not reused] ---\n\n",
        engine_label, n_pilot, m_convergence_pilot
      ))
    }
  }
  if (isTRUE(verbose) && !is.null(tv_tol)) {
    if (run_pilot && !timing_only) {
      .two_block_print_pilot_plan(
        pilot_plan          = pilot_plan,
        n                   = n,
        m_convergence_pilot = m_convergence_pilot,
        rate                = rate,
        tv_tol              = tv_tol,
        p                   = p_dim,
        verbose             = verbose
      )
    }
  }

  method_label <- if (is_gaussian) "exact" else "local_gaussian_mode"
  if (isTRUE(any_non_normal)) {
    method_label <- paste0(method_label, "+disp_lower_bound")
  }

  convergence_info <- list(
    method              = method_label,
    tv_tol              = tv_tol,
    gap_tol             = gap_tol,
    n_pilot             = n_pilot,
    n_pilot_source      = pilot_plan$n_pilot_source,
    n_pilot_gap_tol     = pilot_plan$n_pilot_gap_tol,
    lambda_star         = rate$lambda_star,
    eigenvalues         = rate$eigenvalues,
    m_min               = m_min,
    m_certificate       = pilot_plan$m_certificate,
    m_convergence       = m_convergence,
    m_convergence_pilot = if (run_pilot) m_convergence_pilot else NULL,
    mode_gap_max        = if (run_pilot) mode_gap_max else NULL,
    m_pilot_from_gap    = if (run_pilot) m_pilot_from_gap else NULL,
    pilot_cost_opt      = pilot_cost_opt,
    draw_engine         = draw_engine,
    ridge               = ridge
  )

  m_convergence_used <- m_convergence
  fixef_init         <- fixef_mode
  pilot_res          <- NULL
  pilot_chisq        <- NULL
  pilot_ub           <- NULL
  tau2_start_main    <- .two_block_tau2_start_from_pfamily(pfamily_list, re_names)

  ridge_m_ok <- !is.null(ridge) && is.finite(ridge$m_convergence)
  if (isTRUE(progbar_use)) {
    m_main_plan <- if (ridge_m_ok) as.integer(ridge$m_convergence) else m_convergence
    rate_txt <- if (ridge_m_ok) {
      sprintf("ridge rate %.4f at rwt = %s", ridge$lambda_star,
              .rGLMM_rwt_label(ridge$rwt))
    } else {
      sprintf("rate %.4f", rate$lambda_star)
    }
    may_rise <- if (run_ub && !ridge_m_ok) " (may rise after the pilot)" else ""
    pilot_txt <- if (run_pilot && timing_only) {
      sprintf("timing run %d chains x %d sweeps; ", n_pilot, m_convergence_pilot)
    } else if (run_pilot) {
      sprintf("pilot %d chains x %d sweeps; ", n_pilot, m_convergence_pilot)
    } else {
      ""
    }
    if (ridge_m_ok && !is.null(ridge$mc) && !plan_detail) {
      cert_txt <- if (isTRUE(ridge$mc_used)) {
        sprintf(paste0("TV <= %g with confidence %g, start at the %s; ",
                       "a priori bound %d"),
                tv_tol, 1 - ridge$mc$alpha, ridge$start_label,
                as.integer(ridge$m_cor48))
      } else {
        sprintf(paste0("a priori bound for TV <= %g; Monte Carlo estimate ",
                       "%d at the %s not used"),
                tv_tol, as.integer(ridge$mc_choice$m), ridge$mc_choice$label)
      }
      message(sprintf("[plan] sweeps per chain: %d (%s)",
                      as.integer(ridge$m_convergence), cert_txt))
    }
    message(sprintf("[plan] %smain %d chains x %d sweeps%s; %s",
                    pilot_txt, n, m_main_plan, may_rise, rate_txt))
    if (ridge_m_ok && !is.null(ridge$mc) && plan_detail) {
      mc <- ridge$mc
      rho_r <- ridge$lambda_star
      D_adm <- sqrt(ridge$q / (1 - rho_r))
      m_adm <- .two_block_cap_inner_sweeps(
        .rGLMM_k_from_D(D_adm, rho_r, tv_tol) + 1L
      )
      M_txt <- format(mc$M, big.mark = ",", scientific = FALSE)
      plan_txt <- if (is.null(mc$target_pct)) {
        "fixed"
      } else if (isTRUE(mc$capped)) {
        sprintf("cap; target %g%% not reached, %.1f%% at zero gradient",
                100 * mc$target_pct, 100 * (mc$m_zero / m_adm - 1))
      } else {
        sprintf("for %g%% above best case at zero gradient [cap %s]",
                100 * mc$target_pct,
                format(mc$M_max, big.mark = ",", scientific = FALSE))
      }
      nt <- ridge$newton
      newton_txt <- if (is.null(nt)) {
        ""
      } else if (!nt$step) {
        sprintf(paste0("; Newton step not taken (L = %.3g <= sqrt(2) ",
                       "sigma = %.3g)"), nt$L, sqrt(2) * nt$sigma)
      } else {
        sprintf(paste0("; Newton step (L = %.3g, sigma = %.3g, c = %.3f, ",
                       "%d eigenvalues floored; fresh batch %s) F.4 at the ",
                       "new point m = %d (D = %.4g, ||g_hat|| = %.3g vs ",
                       "noise %.3g)"),
                nt$L, nt$sigma, nt$c, as.integer(nt$n_floored),
                .rGLMM_format_secs(nt$mc$secs), nt$mc$m, nt$mc$D,
                nt$mc$g_norm, nt$noise)
      }
      ch <- ridge$mc_choice
      run_txt <- if (isTRUE(ridge$mc_used)) {
        sprintf(paste0("running min(F.4, Cor. 4.8) m = %d (D = %.4g, ",
                       "start at the %s; Cor. 4.8 alone m = %d, D = %.4g)"),
                as.integer(ridge$m_convergence), ridge$D, ridge$start_label,
                as.integer(ridge$m_cor48), ridge$D_cor48)
      } else {
        sprintf(paste0("min with Cor. 4.8 m = %d (start at the %s); ",
                       "running Cor. 4.8 m = %d (D = %.4g)"),
                as.integer(ch$m), ch$label, as.integer(ridge$m_convergence),
                ridge$D)
      }
      message(sprintf(
        paste0("[plan] sweep counts: best case (admissible start) m = %d ",
               "(D = %.4g); Prop. F.4 Monte Carlo (M = %s %s, alpha = %g; ",
               "%s) m = %d (D = %.4g, ||g_hat|| = %.3g, slack = %.3g; ",
               "TV <= %g with confidence %g); gradient alone (estimate, no ",
               "slack) m = %d%s; %s"),
        m_adm, D_adm, M_txt, plan_txt, mc$alpha,
        .rGLMM_format_secs(mc$secs), mc$m, mc$D, mc$g_norm, mc$slack,
        tv_tol, 1 - mc$alpha, mc$m_grad, newton_txt, run_txt
      ))
    }
  }

  if (run_pilot) {
    pilot_t0 <- proc.time()[["elapsed"]]
    if (isTRUE(verbose) && (plan_detail || !timing_only)) {
      message(sprintf(
        "--- %s [sweep-outer]: pilot stage (%d chains; m_convergence_pilot = %d) ---\n\n",
        engine_label, n_pilot, m_convergence_pilot
      ))
    }

    pilot_raw <- sweep_fn_use(
      n_chains       = n_pilot,
      start_fixef    = fixef_mode,
      inner_sweeps   = m_convergence_pilot,
      design         = design,
      block1_prior   = dispprior_list,
      pfamily_list   = pfamily_list,
      family         = family,
      re_names       = re_names,
      group_levels   = group_levels,
      collect_block1 = collect_block1,
      progbar        = progbar_use,
      stage_label    = "pilot",
      fixef_mode     = fixef_mode_ref,
      b_mode         = b_mode_ref,
      b_start        = b_mode_ref,
      ptypes         = ptypes,
      rwt            = rwt
    )
    pilot_secs <- proc.time()[["elapsed"]] - pilot_t0
    convergence_info$timing <- list(
      pilot = pilot_secs / (n_pilot * m_convergence_pilot)
    )

    if (!timing_only) {
      pilot_chisq <- .two_block_pilot_chisq_test(
        fixef_draws = pilot_raw$fixef_draws,
        re_names    = re_names,
        fixef_mode  = fixef_mode,
        n_pilot     = n_pilot
      )

      if (isTRUE(stage_verbose) || isTRUE(verbose)) {
        message(sprintf(
          "--- %s: pilot vs mode chi-squared test: p = %.4g (df = %d, n_pilot = %d) ---\n\n",
          engine_label,
          pilot_chisq$p_value, pilot_chisq$df, pilot_chisq$n_pilot
        ))
      }

      fixef_init <- .two_block_fixef_colmeans(
        pilot_raw$fixef_draws, re_names, fixef_mode
      )
    }

    if (isTRUE(any_non_normal)) {
      tau2_start_main <- .two_block_tau2_start_from_dispersion_draws(
        pilot_raw$dispersion_fixef_draws, re_names
      )
    }

    if (run_ub) {
      pilot_ub <- .two_block_pilot_ub_from_coefficients(
        pilot_coefficients = pilot_raw$coefficients,
        n_pilot            = n_pilot,
        re_names           = re_names,
        group_levels       = group_levels,
        group_name         = group_name,
        x                  = D,
        group              = group,
        x_hyper            = W,
        prior_list         = dispprior_list,
        pfamily_list       = pfamily_list,
        family             = family,
        tv_tol             = tv_tol,
        dispersion         = dispprior_list$dispersion,
        wt                 = .rGLMM_design_wt(design),
        offset             = .rGLMM_design_offset(design)
      )
      if (pilot_ub$m_min_upper > m_convergence_used) {
        m_convergence_used <- pilot_ub$m_min_upper
      }
      convergence_info$lambda_star_upper <- pilot_ub$rate_upper$lambda_star
      convergence_info$eigenvalues_upper <- pilot_ub$max_eigenvalues
      convergence_info$m_min_upper       <- pilot_ub$m_min_upper
      convergence_info$i_max_rate        <- pilot_ub$i_max_rate
      convergence_info$lambda_star_vec   <- pilot_ub$lambda_star_vec
      convergence_info$m_convergence     <- m_convergence_used
    }

    if (!is.null(ridge) && is.finite(ridge$m_convergence)) {
      m_convergence_used <- as.integer(ridge$m_convergence)
      convergence_info$m_convergence <- m_convergence_used
    }

    est_main_secs <- pilot_secs / (n_pilot * m_convergence_pilot) *
      n * m_convergence_used
    if (isTRUE(progbar_use)) {
      message(sprintf(
        "[plan] %s took %s; main %d chains x %d sweeps, estimated %s",
        if (timing_only) "timing run" else "pilot",
        .rGLMM_format_secs(pilot_secs), n, m_convergence_used,
        .rGLMM_format_secs(est_main_secs)
      ))
    }
    .rGLMM_confirm_long_run(est_main_secs, likely_cause = shrink_txt,
                            cause_rwt = shrink_rwt)
    if (isTRUE(progbar_use) && is.finite(est_main_secs)) {
      t_start <- Sys.time()
      t_end <- t_start + est_main_secs
      end_fmt <- if (format(t_end, "%Y-%m-%d") == format(t_start, "%Y-%m-%d")) {
        "%H:%M:%S"
      } else {
        "%Y-%m-%d %H:%M:%S"
      }
      message(sprintf(
        "[plan] main stage started %s; expected to finish around %s (%s)",
        format(t_start, "%H:%M:%S"), format(t_end, end_fmt),
        .rGLMM_format_secs(est_main_secs)
      ))
    }

    if (isTRUE(stage_verbose) && run_ub) {
      .two_block_print_pilot_stage_diagnostics(
        n_pilot            = n_pilot,
        n_main             = n,
        pilot_ub           = pilot_ub,
        rate_calibration   = rate_calibration,
        m_convergence_used = m_convergence_used
      )
    } else if (isTRUE(verbose) && (plan_detail || !timing_only)) {
      message(sprintf(
        "--- %s [sweep-outer]: pilot complete; main stage (%d chains; m_convergence = %d) ---\n\n",
        engine_label, n, m_convergence_used
      ))
    }

    pilot_res <- .rGLMM_format_v6_out(
      v6_out       = pilot_raw,
      n            = n_pilot,
      re_names     = re_names,
      group_levels = group_levels,
      fixef_mode   = fixef_mode,
      fixef_init   = fixef_mode
    )
    if (!is.null(tv_tol)) {
      pilot_res$sweep_history <- .two_block_attach_tv(
        pilot_res$sweep_history,
        .two_block_tv_by_sweep(
          m_convergence_pilot, rate = rate, D0 = if (timing_only) 0 else D_max^2
        ),
        tv_tol,
        tv_ridge = if (timing_only) {
          .two_block_tv_by_sweep(m_convergence_pilot, ridge = ridge)
        } else {
          NULL
        }
      )
    }
  } else {
    if (!is.null(ridge) && is.finite(ridge$m_convergence)) {
      m_convergence_used <- as.integer(ridge$m_convergence)
      convergence_info$m_convergence <- m_convergence_used
    }
    if (isTRUE(verbose)) {
      message(sprintf(
        "--- %s [sweep-outer]: main stage (%d chains; m_convergence = %d) ---\n\n",
        engine_label, n, m_convergence_used
      ))
    }
  }

  .rGLMM_sample_main(
    inp                = inp,
    design             = design,
    sweep_fn_use       = sweep_fn_use,
    fixef_mode         = fixef_mode,
    b_start            = b_start,
    fixef_init         = .rGLMM_certified_start(ridge, fixef_init,
                                                fixef_mode, any_non_normal),
    ridge              = ridge,
    rate               = rate,
    rwt                = rwt,
    rwt_requested      = rwt_requested,
    m_convergence_used = m_convergence_used,
    tau2_start_main    = tau2_start_main,
    convergence_info   = convergence_info,
    icm_info           = icm_info,
    collect_block1     = collect_block1,
    progbar_use        = progbar_use,
    result_class       = result_class,
    draw_engine        = draw_engine,
    cl                 = cl,
    pilot              = if (run_pilot) list(
      draws = pilot_res,
      n     = n_pilot,
      m     = m_convergence_pilot,
      chisq = pilot_chisq,
      ub    = if (run_ub) pilot_ub else NULL,
      track = pilot_raw$prior_track
    ) else NULL,
    tv_tol_assemble    = if (run_ub) tv_tol else NULL,
    forecast           = ridge$ess_forecast
  )
}

#' Bind the level-name index map to an indexed sweep function
#' @return \code{sweep_fn}, or a wrapper passing \code{index_map}.
#' @noRd
.rGLMM_bind_sweep_fn <- function(sweep_fn, design, re_names, group_levels,
                                 fixef_mode) {
  if (identical(sweep_fn, rGLMM_sweep)) {
    return(sweep_fn)
  }
  index_map <- .two_block_index_map(
    design       = design,
    re_names     = re_names,
    group_levels = group_levels,
    fixef_start  = fixef_mode
  )
  function(...) sweep_fn(..., index_map = index_map)
}

#' Main stage of the GLMM pipeline and the returned fit
#'
#' Runs \code{n} chains from \code{fixef_init} for \code{m_convergence_used}
#' sweeps, builds the ridge importance weights and the sweep history, and
#' assembles the result. Shared by the full pipeline and the top-up path,
#' which supplies the plan of an earlier fit.
#' @param pilot \code{NULL}, or a list with \code{draws}, \code{n}, \code{m},
#'   \code{chisq}, \code{ub} and \code{track} from the pilot stage.
#' @param tv_tol_assemble \code{tv_tol} recorded by the assembler, or
#'   \code{NULL}.
#' @param forecast Pre-run ESS forecast for the ridge report, or \code{NULL}.
#' @param report_ridge Report (and warn on) the ridge distance of these
#'   draws; \code{FALSE} when the caller reports the pooled draws instead.
#' @param stage_label Progress-bar and sweep-history label.
#' @return The assembled \code{rGLMM_reg} result.
#' @noRd
.rGLMM_sample_main <- function(inp, design, sweep_fn_use, fixef_mode, b_start,
                               fixef_init, ridge, rate, rwt, rwt_requested,
                               m_convergence_used, tau2_start_main,
                               convergence_info, icm_info, collect_block1,
                               progbar_use, result_class, draw_engine, cl,
                               pilot = NULL, tv_tol_assemble = NULL,
                               forecast = NULL, report_ridge = TRUE,
                               stage_label = "main") {
  n            <- inp$n
  re_names     <- inp$re_names
  group_levels <- inp$group_levels
  tv_tol       <- inp$tv_tol
  ridge_m_ok   <- !is.null(ridge) && is.finite(ridge$m_convergence)

  main_t0 <- proc.time()[["elapsed"]]
  main_raw <- sweep_fn_use(
    n_chains       = n,
    start_fixef    = fixef_init,
    inner_sweeps   = m_convergence_used,
    design         = design,
    block1_prior   = inp$dispprior_list,
    pfamily_list   = inp$pfamily_list,
    family         = inp$family,
    re_names       = re_names,
    group_levels   = group_levels,
    collect_block1 = collect_block1,
    progbar        = progbar_use,
    stage_label    = stage_label,
    fixef_mode     = fixef_mode,
    b_mode         = b_start,
    b_start        = b_start,
    ptypes         = inp$ptypes,
    tau2_start     = tau2_start_main,
    rwt            = rwt
  )
  main_secs <- proc.time()[["elapsed"]] - main_t0
  convergence_info$timing$main <- main_secs / (n * m_convergence_used)

  ridge_weights <- NULL
  if (!is.null(main_raw$ridge_h)) {
    ridge_weights <- .rGLMM_ridge_distance(main_raw$ridge_h, rwt)
    if (isTRUE(report_ridge)) {
      .rGLMM_report_ridge_distance(ridge_weights, rwt, show = progbar_use,
                                   forecast = forecast)
    }
  }

  main_res <- .rGLMM_format_v6_out(
    v6_out       = main_raw,
    n            = n,
    re_names     = re_names,
    group_levels = group_levels,
    fixef_mode   = fixef_mode,
    fixef_init   = fixef_init
  )
  if (!is.null(tv_tol)) {
    main_res$sweep_history <- .two_block_attach_tv(
      main_res$sweep_history,
      .two_block_tv_by_sweep(m_convergence_used, rate = rate),
      tv_tol,
      tv_ridge = if (ridge_m_ok) {
        .two_block_tv_by_sweep(m_convergence_used, ridge = ridge)
      } else {
        NULL
      }
    )
    if (ridge_m_ok && !is.null(main_res$sweep_history)) {
      main_res$sweep_history$sweep_alt <- .two_block_alt_sweeps(
        ridge,
        start     = fixef_init,
        post_mean = .two_block_fixef_colmeans(
          main_raw$fixef_draws, re_names, fixef_init
        ),
        tv_tol    = tv_tol
      )
    }
  }

  out <- .lmebayes_assemble_reg_result(
    staged              = main_res,
    call                = cl,
    m_convergence       = m_convergence_used,
    convergence_info    = convergence_info,
    pfamily_list        = inp$pfamily_list,
    dispprior_list      = inp$dispprior_list,
    family              = inp$family,
    groupef.mode        = b_start,
    any_non_normal      = inp$pf_summary$any_non_normal,
    design              = design,
    result_class        = result_class,
    parent_class        = "rGLMM_reg",
    draw_engine         = draw_engine,
    icm_info            = icm_info,
    pilot_draws         = pilot$draws,
    n_pilot             = pilot$n,
    m_convergence_pilot = pilot$m,
    pilot_chisq         = pilot$chisq,
    pilot_ub            = pilot$ub,
    tv_tol              = tv_tol_assemble,
    offset              = inp$offset,
    weights             = if (is.null(inp$weights)) 1 else inp$weights
  )
  out$rwt <- rwt
  out$rwt_requested <- rwt_requested
  out$ridge_weights <- ridge_weights
  out <- .lmebayes_attach_mc_args(
    out,
    if (is.null(inp$mc_args)) .lmebayes_validate_mc_args() else inp$mc_args
  )
  if (!is.null(main_raw$prior_track)) {
    out$prior_track <- list(
      pilot = pilot$track,
      main  = main_raw$prior_track
    )
  }
  out
}

#' Plan of an earlier GLMM fit, for a top-up run
#'
#' Collects what the main stage needs from a fit so the ICM mode, the rate
#' and ridge bounds, the Monte Carlo certificate and the timing run are not
#' repeated: the ICM point and group modes, the certified start and sweep
#' count, \code{rwt}, the eigenvalues for the sweep-history bounds and the
#' timing. The certificate covers the start and the sweep count, not the
#' number of chains, so it carries over to further chains unchanged.
#' @param fit An \code{rglmerb} or \code{glmerb} fit.
#' @return A list used by \code{.rGLMM_reg_run_topup}.
#' @noRd
.rGLMM_plan_from_fit <- function(fit) {
  cv <- if (!is.null(fit$convergence)) fit$convergence else fit$convergence_info
  ridge <- cv$ridge
  if (identical(fit$family$family, "gaussian")) {
    stop("A top-up needs a non-Gaussian fit; gaussian() fits have no ",
         "importance weights, so their ESS is n.", call. = FALSE)
  }
  if (isTRUE(fit$prior$any_non_normal)) {
    stop("A top-up is not available for fits with estimated variance ",
         "components (non-dNormal population priors).", call. = FALSE)
  }
  if (is.null(fit$popef) || is.null(fit$ridge_weights) || is.null(ridge) ||
      !is.finite(ridge$m_convergence)) {
    stop("'fit' has no certified ridge sweep count to reuse; a top-up needs ",
         "a simulated fit with ridge importance weights.", call. = FALSE)
  }
  pl <- fit$pilot
  list(
    fixef_mode       = fit$popef.mode,
    b_start          = fit$groupef.mode,
    icm_info         = cv$icm_info,
    ridge            = ridge,
    rate             = structure(
      list(lambda_star = cv$lambda_star, eigenvalues = cv$eigenvalues),
      class = "two_block_rate"
    ),
    rwt              = fit$rwt,
    rwt_requested    = if (is.null(fit$rwt_requested)) fit$rwt else
      fit$rwt_requested,
    convergence_info = cv,
    pilot            = if (is.null(pl)) NULL else list(
      draws = pl$draws, n = pl$n, m = pl$m_convergence, chisq = pl$chisq
    ),
    secs_per_chain_sweep = if (!is.null(cv$timing$main)) cv$timing$main else
      cv$timing$pilot
  )
}

#' Top-up main stage from the plan of an earlier fit
#'
#' Samples \code{inp$n} chains from the certified start of \code{plan} for
#' its sweep count at its \code{rwt}; nothing before the main stage is
#' recomputed. The pilot slot is copied from the earlier fit.
#' @param plan Result of \code{.rGLMM_plan_from_fit}.
#' @return The assembled \code{rGLMM_reg} result for the top-up draws.
#' @noRd
.rGLMM_reg_run_topup <- function(inp, plan, design, sweep_fn, draw_engine,
                                 collect_block1, progbar_use, result_class,
                                 cl) {
  ridge <- plan$ridge
  m <- as.integer(ridge$m_convergence)
  n <- inp$n
  sweep_fn_use <- .rGLMM_bind_sweep_fn(sweep_fn, design, inp$re_names,
                                       inp$group_levels, plan$fixef_mode)
  per <- plan$secs_per_chain_sweep
  est <- if (is.null(per)) NA_real_ else per * n * m
  if (isTRUE(progbar_use)) {
    message(sprintf(
      "[plan] top-up: %d chains x %d sweeps from the %s at rwt = %s%s",
      n, m, ridge$start_label, .rGLMM_rwt_label(plan$rwt),
      if (is.finite(est)) sprintf(", estimated %s", .rGLMM_format_secs(est))
      else ""
    ))
  }
  .rGLMM_confirm_long_run(est)
  forecast <- ridge$ess_forecast
  if (!is.null(forecast)) {
    forecast$n   <- n
    forecast$ess <- n * forecast$ess_frac
  }
  .rGLMM_sample_main(
    inp                = inp,
    design             = design,
    sweep_fn_use       = sweep_fn_use,
    fixef_mode         = plan$fixef_mode,
    b_start            = plan$b_start,
    fixef_init         = if (is.null(ridge$start_fixef)) plan$fixef_mode else
      ridge$start_fixef,
    ridge              = ridge,
    rate               = plan$rate,
    rwt                = plan$rwt,
    rwt_requested      = plan$rwt_requested,
    m_convergence_used = m,
    tau2_start_main    = .two_block_tau2_start_from_pfamily(inp$pfamily_list,
                                                            inp$re_names),
    convergence_info   = plan$convergence_info,
    icm_info           = plan$icm_info,
    collect_block1     = collect_block1,
    progbar_use        = progbar_use,
    result_class       = result_class,
    draw_engine        = draw_engine,
    cl                 = cl,
    pilot              = plan$pilot,
    forecast           = forecast,
    report_ridge       = !isFALSE(plan$report_ridge),
    stage_label        = "topup"
  )
}

#' Cap on \code{lambda*_ridge}; \code{NULL} disables the rwt override
#'
#' Option \code{glmbayesCore.rwt_lambda_max}. \code{.onLoad} sets it to
#' \code{0.99} when it is unset. \code{options(glmbayesCore.rwt_lambda_max
#' = NULL)} removes it, and a missing value turns the override off (in R,
#' storing \code{NULL} with \code{options()} unsets the option, so a default
#' inside \code{getOption()} would turn the override back on).
#' @return A single value in \code{(0, 1)}, or \code{NULL}.
#' @noRd
.rGLMM_rwt_lambda_cap <- function() {
  cap <- getOption("glmbayesCore.rwt_lambda_max")
  if (is.null(cap) || (length(cap) == 1L && is.na(cap))) return(NULL)
  if (!is.numeric(cap) || length(cap) != 1L || !is.finite(cap) ||
      cap <= 0 || cap >= 1) {
    stop("option glmbayesCore.rwt_lambda_max must be NULL or a single ",
         "value in (0, 1).", call. = FALSE)
  }
  as.numeric(cap)
}

#' Resolve the lambda*_ridge cap for one call
#'
#' \code{NULL} reads option \code{glmbayesCore.rwt_lambda_max}. \code{NA}
#' turns the override off. A number in \code{(0, 1)} is the cap for this
#' call and ignores the option.
#' @param rwt_lambda_max \code{NULL}, \code{NA}, or a value in \code{(0, 1)}.
#' @return A single value in \code{(0, 1)}, or \code{NULL} when the override
#'   is off.
#' @noRd
.rGLMM_resolve_rwt_lambda_max <- function(rwt_lambda_max = NULL) {
  if (is.null(rwt_lambda_max)) return(.rGLMM_rwt_lambda_cap())
  if (length(rwt_lambda_max) == 1L && is.na(rwt_lambda_max)) return(NULL)
  if (!is.numeric(rwt_lambda_max) || length(rwt_lambda_max) != 1L ||
      !is.finite(rwt_lambda_max) || rwt_lambda_max <= 0 ||
      rwt_lambda_max >= 1) {
    stop("'rwt_lambda_max' must be NULL, NA, or a single value in (0, 1).",
         call. = FALSE)
  }
  as.numeric(rwt_lambda_max)
}

#' Highest rwt the lambda*_ridge cap may raise the requested weight to
#'
#' Option \code{glmbayesCore.rwt_max}, default \code{0.5}. A requested
#' \code{rwt} above this is never lowered.
#' @return A single value in \code{(0, 1)}.
#' @noRd
.rGLMM_rwt_max <- function() {
  m <- getOption("glmbayesCore.rwt_max", 0.5)
  if (!is.numeric(m) || length(m) != 1L || !is.finite(m) ||
      m <= 0 || m >= 1) {
    stop("option glmbayesCore.rwt_max must be a single value in (0, 1).",
         call. = FALSE)
  }
  as.numeric(m)
}

#' Raise rwt so lambda*_ridge does not exceed \code{cap}
#'
#' \code{lam_at(r)} is lambda*_ridge at ridge weight \code{r} (monotone
#' decreasing). The requested weight is kept when it already meets the cap,
#' and is never lowered. When it does not, the weight is the root of
#' \code{lam_at(r) = cap} on \code{(rwt, rwt_max)}, or \code{rwt_max} when
#' the cap is not reached there. \code{cap} is already resolved: \code{NULL}
#' leaves the requested weight unchanged.
#' @param rwt Requested ridge weight.
#' @param lam_at Function of one weight. Ignored for a Gaussian fit or when
#'   \code{cap} is \code{NULL}.
#' @param lambda_full lambda* at full curvature, used when \code{rwt >= 1}.
#' @param is_gaussian Skip the override.
#' @param cap Resolved cap from \code{.rGLMM_resolve_rwt_lambda_max()}, or
#'   \code{NULL} to keep \code{rwt}.
#' @return List with \code{rwt_requested}, \code{rwt_used},
#'   \code{lambda_requested}, \code{lambda_used}, \code{raised},
#'   \code{reached} and \code{cap}.
#' @noRd
.rGLMM_apply_rwt_lambda_cap <- function(rwt, lam_at = NULL,
                                       lambda_full = NA_real_,
                                       is_gaussian = FALSE,
                                       cap = NULL) {
  info <- list(
    rwt_requested    = rwt,
    rwt_used         = rwt,
    lambda_requested = NA_real_,
    lambda_used      = NA_real_,
    raised           = FALSE,
    reached          = TRUE,
    cap              = NULL
  )
  if (isTRUE(is_gaussian)) return(info)
  info$cap <- cap
  if (is.null(cap)) return(info)

  if (is.numeric(rwt) && length(rwt) == 1L && is.finite(rwt) && rwt >= 1) {
    info$lambda_requested <- lambda_full
    info$lambda_used <- lambda_full
    if (is.finite(lambda_full) && lambda_full > cap) info$reached <- FALSE
    return(info)
  }
  if (!is.function(lam_at)) return(info)

  lam0 <- lam_at(rwt)
  info$lambda_requested <- lam0
  info$lambda_used <- lam0
  if (!is.finite(lam0) || lam0 <= cap) return(info)

  rmax <- .rGLMM_rwt_max()
  if (!is.finite(rmax) || rwt >= rmax) {
    info$reached <- FALSE
    return(info)
  }
  lam_max <- lam_at(rmax)
  if (!is.finite(lam_max) || lam_max > cap) {
    info$rwt_used <- rmax
    info$lambda_used <- lam_max
    info$raised <- TRUE
    info$reached <- FALSE
    return(info)
  }
  lo <- log(rwt)
  hi <- log(rmax)
  if (hi - lo < 1e-8 || abs(lam_max - cap) < 1e-8) {
    root <- rmax
  } else {
    root <- tryCatch(
      exp(stats::uniroot(
        function(lr) lam_at(exp(lr)) - cap,
        interval = c(lo, hi),
        tol = 1e-4
      )$root),
      error = function(e) NA_real_
    )
    if (!is.finite(root)) root <- rmax
  }
  info$rwt_used <- root
  info$lambda_used <- lam_at(root)
  info$raised <- TRUE
  info$reached <- is.finite(info$lambda_used) &&
    info$lambda_used <= cap + 1e-4
  info
}

#' Text for a raised rwt or a missed lambda*_ridge cap
#' @param info Result of \code{.rGLMM_apply_rwt_lambda_cap()}.
#' @return A single string, or \code{NULL} when nothing need be reported.
#' @noRd
.rGLMM_rwt_cap_message <- function(info) {
  if (is.null(info) || is.null(info$cap)) return(NULL)
  if (!isTRUE(info$raised) && !isFALSE(info$reached)) return(NULL)
  cap <- info$cap
  if (isTRUE(info$raised) && isTRUE(info$reached)) {
    sprintf(paste0(
      "[plan] rwt = %g gives lambda*_ridge = %.4f > %g ",
      "(rwt_lambda_max); using rwt = %s ",
      "(lambda*_ridge = %.4f)"),
      info$rwt_requested, info$lambda_requested, cap,
      .rGLMM_rwt_label(info$rwt_used), info$lambda_used)
  } else if (isTRUE(info$raised)) {
    sprintf(paste0(
      "[plan] rwt = %g gives lambda*_ridge = %.4f > %g; using rwt = %s ",
      "(lambda*_ridge = %.4f); cap not reached (glmbayesCore.rwt_max)"),
      info$rwt_requested, info$lambda_requested, cap,
      .rGLMM_rwt_label(info$rwt_used), info$lambda_used)
  } else {
    sprintf(paste0(
      "[plan] rwt = %g still gives lambda*_ridge = %.4f > %g; ",
      "cap not reached (glmbayesCore.rwt_max)"),
      info$rwt_used, info$lambda_used, cap)
  }
}

#' Ridge weights shown in the prior-share table
#'
#' The fixed columns are \code{1}, \code{0.5}, \code{0.1}, \code{0.05} and
#' \code{0.01}, in that order. \code{rwt_use} is appended as the last column
#' only when it is not one of those.
#' @param rwt_use Ridge weight the run uses.
#' @return Numeric vector of column weights.
#' @noRd
.rGLMM_rwt_grid_weights <- function(rwt_use) {
  fixed <- c(1, 0.5, 0.1, 0.05, 0.01)
  if (!is.numeric(rwt_use) || length(rwt_use) != 1L || !is.finite(rwt_use)) {
    return(fixed)
  }
  if (any(abs(fixed - rwt_use) < 1e-6)) fixed else c(fixed, rwt_use)
}

#' Short label for a ridge weight in plan text
#' @param r Numeric weight.
#' @return Character, three significant digits.
#' @noRd
.rGLMM_rwt_label <- function(r) {
  format(signif(r, 3), scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
}

#' Stars for the used column of the prior-share table
#' @param x Prior shares.
#' @return Character vector: \code{""}, \code{"*"}, \code{"**"} or \code{"***"}.
#' @noRd
.rGLMM_rwt_share_stars <- function(x) {
  ifelse(!is.finite(x), "",
         ifelse(x > 0.99, "***",
                ifelse(x > 0.95, "**",
                       ifelse(x >= 0.90, "*", ""))))
}

#' Prior-share table across ridge weights
#'
#' Rows are the random-effect components, then \code{lambda*} and, when
#' \code{tv_tol} is set, the admissible-start sweep count (the count repeated
#' Newton steps converge to). Stars are on the used column only.
#' @param grid \code{rate$rwt_grid} from \code{.rGLMM_rate_at_mode()}.
#' @param tv_tol Total-variation tolerance, or \code{NULL} to omit sweeps.
#' @return One string, or \code{NULL} when \code{grid} is \code{NULL}.
#' @noRd
.rGLMM_rwt_share_table <- function(grid, tv_tol = NULL) {
  if (is.null(grid) || is.null(grid$shares)) return(NULL)
  rw <- grid$rwt
  sh <- grid$shares
  if (is.null(dim(sh))) sh <- matrix(sh, ncol = 1L, dimnames = list(names(sh), NULL))
  lam <- grid$lambda
  n <- length(rw)
  if (n < 1L || ncol(sh) != n) return(NULL)
  used_col <- which.min(abs(rw - grid$used))
  hdr <- vapply(seq_len(n), function(j) {
    lab <- paste0("rwt=", .rGLMM_rwt_label(rw[j]))
    if (j == used_col) paste0(lab, " (used)") else lab
  }, character(1L))
  stars <- matrix("", nrow(sh), n)
  stars[, used_col] <- .rGLMM_rwt_share_stars(sh[, used_col])
  n_body <- nrow(sh) + 1L + if (is.null(tv_tol)) 0L else 1L
  cells <- matrix("", n_body, n)
  for (j in seq_len(n)) {
    for (i in seq_len(nrow(sh))) {
      mark <- stars[i, j]
      cells[i, j] <- sprintf("%.3f%s", sh[i, j],
                             if (nzchar(mark)) paste0(" ", mark) else "")
    }
    cells[nrow(sh) + 1L, j] <- if (is.finite(lam[j])) sprintf("%.4f", lam[j]) else ""
    if (!is.null(tv_tol) && is.finite(lam[j]) && lam[j] > 0 && lam[j] < 1 &&
        is.finite(grid$q) && grid$q >= 1) {
      D <- sqrt(grid$q / (1 - lam[j]))
      m <- .two_block_cap_inner_sweeps(
        .rGLMM_k_from_D(D, lam[j], tv_tol) + 1L
      )
      cells[nrow(sh) + 2L, j] <- format(m, scientific = FALSE, trim = TRUE)
    }
  }
  rows <- c(rownames(sh), "lambda*")
  if (!is.null(tv_tol)) rows <- c(rows, "sweeps (best)")
  w_row <- max(nchar(rows))
  w_col <- pmax(nchar(hdr), apply(cells, 2L, function(z) max(nchar(z))))
  pad <- function(x, w) sprintf("%-*s", w, x)
  line <- function(name, vals) {
    paste(c(sprintf("  %-*s", w_row, name),
            vapply(seq_len(n), function(j) pad(vals[j], w_col[j]), character(1L))),
          collapse = "  ")
  }
  hdr_line <- line("", hdr)
  body <- vapply(seq_along(rows), function(i) line(rows[i], cells[i, ]),
                 character(1L))
  Jtxt <- if (is.null(grid$n_groups) || !is.finite(grid$n_groups)) {
    "the"
  } else {
    grid$n_groups
  }
  head <- sprintf(paste0(
    "[plan] prior share of the group-level estimates (average over %s ",
    "groups; near 1 = the group's own data barely move it)"), Jtxt)
  foot <- sprintf(paste0(
    "  '*' 0.90-0.95, '**' 0.95-0.99, '***' > 0.99 on the used column ",
    "(rwt = %s)."), .rGLMM_rwt_label(rw[used_col]))
  if (!is.null(tv_tol)) {
    foot <- c(
      "  sweeps (best): admissible start, D = sqrt(q / (1 - lambda*)).",
      "  Repeated Newton steps end there. The certified run is somewhat longer.",
      foot)
  }
  paste(c(head, hdr_line, body, foot), collapse = "\n")
}

#' Local-Gaussian rate at the ICM mode
#'
#' Also carries \code{component_shrinkage}, the per-component average prior
#' share of the group-effect estimates at full curvature
#' (\code{.two_block_component_shrinkage()}), and for non-Gaussian families
#' with the used ridge weight below 1, \code{component_shrinkage_ridge}, the
#' same shares at that ridge curvature (comparable to \code{lambda*_ridge}).
#' The used weight may be raised above the requested \code{rwt} by
#' \code{.rGLMM_apply_rwt_lambda_cap()}; \code{rwt_used},
#' \code{rwt_requested} and \code{rwt_cap} record the decision.
#' \code{rwt_grid} holds the prior shares and \code{lambda*} at weights
#' \code{1}, \code{0.5}, \code{0.1}, \code{0.05} and \code{0.01}. The weight
#' used is an extra last column only when it is not one of those.
#' @noRd
.rGLMM_rate_at_mode <- function(
    design,
    dispprior_list,
    pfamily_list,
    family,
    b_mode,
    group_levels,
    is_gaussian,
    rwt = 0.01,
    rwt_lambda_max = NULL
) {
  if (is_gaussian) {
    fam_use <- gaussian()
    w_use   <- NULL
  } else {
    mode_w <- two_block_mode_weights(
      x            = design$D,
      group        = design$group,
      b_mode       = b_mode,
      family       = family,
      wt           = .rGLMM_design_wt(design),
      offset       = .rGLMM_design_offset(design),
      ## Fixed observation-level dispersion (Gamma); NULL for poisson /
      ## binomial, where two_block_mode_weights() uses 1.
      dispersion   = dispprior_list$dispersion,
      group_levels = group_levels,
      y            = design$y
    )
    fam_use <- family
    w_use   <- mode_w$weights
  }
  rate <- two_block_rate_from_pfamily_list(
    x                 = design$D,
    group             = design$group,
    x_hyper           = design$W,
    prior_list_block1 = dispprior_list,
    pfamily_list      = pfamily_list,
    weights           = w_use,
    family            = fam_use,
    group_levels      = group_levels
  )
  rate$component_shrinkage <- .two_block_component_shrinkage(
    x                 = design$D,
    group             = design$group,
    x_hyper           = design$W,
    prior_list_block1 = dispprior_list,
    pfamily_list      = pfamily_list,
    weights           = w_use,
    family            = fam_use,
    group_levels      = group_levels
  )
  lam_at <- if (is_gaussian) {
    NULL
  } else {
    function(r) {
      two_block_rate_from_pfamily_list(
        x                 = design$D,
        group             = design$group,
        x_hyper           = design$W,
        prior_list_block1 = dispprior_list,
        pfamily_list      = pfamily_list,
        weights           = r * w_use,
        family            = fam_use,
        group_levels      = group_levels,
        warn_slow         = FALSE
      )$lambda_star
    }
  }
  cap_info <- .rGLMM_apply_rwt_lambda_cap(
    rwt          = rwt,
    lam_at       = lam_at,
    lambda_full  = rate$lambda_star,
    is_gaussian  = is_gaussian,
    cap          = rwt_lambda_max
  )
  rwt_use <- cap_info$rwt_used
  if (!is_gaussian && is.numeric(rwt_use) && length(rwt_use) == 1L &&
      is.finite(rwt_use) && rwt_use > 0 && rwt_use < 1) {
    rate$component_shrinkage_ridge <- .two_block_component_shrinkage(
      x                 = design$D,
      group             = design$group,
      x_hyper           = design$W,
      prior_list_block1 = dispprior_list,
      pfamily_list      = pfamily_list,
      weights           = rwt_use * w_use,
      family            = fam_use,
      group_levels      = group_levels
    )
    rate$component_shrinkage_rwt <- rwt_use
  }
  if (!is_gaussian && !is.null(w_use)) {
    grid_r <- .rGLMM_rwt_grid_weights(rwt_use)
    shrink_at <- function(r) {
      if (abs(r - 1) < 1e-8) return(rate$component_shrinkage)
      if (!is.null(rate$component_shrinkage_ridge) &&
          abs(r - rwt_use) < 1e-8) {
        return(rate$component_shrinkage_ridge)
      }
      .two_block_component_shrinkage(
        x                 = design$D,
        group             = design$group,
        x_hyper           = design$W,
        prior_list_block1 = dispprior_list,
        pfamily_list      = pfamily_list,
        weights           = r * w_use,
        family            = fam_use,
        group_levels      = group_levels
      )
    }
    lam_of <- function(r) {
      if (abs(r - 1) < 1e-8) return(rate$lambda_star)
      if (is.finite(cap_info$lambda_used) && abs(r - rwt_use) < 1e-8) {
        return(cap_info$lambda_used)
      }
      lam_at(r)
    }
    shares <- do.call(cbind, lapply(grid_r, shrink_at))
    rownames(shares) <- names(rate$component_shrinkage)
    rate$rwt_grid <- list(
      rwt       = grid_r,
      used      = rwt_use,
      shares    = shares,
      lambda    = vapply(grid_r, lam_of, numeric(1)),
      n_groups  = rate$dims$J,
      q         = rate$dims$q
    )
  }
  rate$rwt_used <- rwt_use
  rate$rwt_requested <- cap_info$rwt_requested
  rate$rwt_cap <- cap_info
  rate
}

#' Sweep index from a start at the joint mode of the ridge model
#'
#' Corollary 4.7 bounds the gradient of the log marginal posterior of
#' \eqn{\gamma} at the ICM point by \eqn{\|r\|_{P_0^{-1}} + \bar g}, so
#' \eqn{G = (\|r\| + \bar g) / \sqrt{1 - \rho}}; with \code{g_bar = NULL}
#' this is the Proposition F.2 case \eqn{\bar g = \sqrt{\rho \sum_j q_j}},
#' \eqn{r = 0}. Lemma 4.5 turns \eqn{G} into the starting constant
#' \eqn{D = (G + \sqrt{G^2 + 4p}) / (2\sqrt{1 - \rho})}, and Corollary 4.6
#' with Procedure 4.9 gives
#' \eqn{k = \lceil \log(D / z_\tau) / \log(1/\rho) \rceil}
#' (vignettes Core-29 and Core-29-S02). The group
#' effects of the start must be the conditional modes at its \eqn{\gamma},
#' and the Taylor centres of the ridge. The engine count is \code{k + 1}
#' because the stored group-effect draw lags one block update.
#' @param rho Ridge rate \eqn{\rho^G(\omega C^Q)}.
#' @param p Dimension of \eqn{\gamma}.
#' @param sum_q Total group-effect dimension, \eqn{\sum_j q_j}.
#' @param tau Total-variation tolerance.
#' @param g_bar Aggregated offset bound of Corollary 4.7 (from
#'   \code{.rGLMM_icm_offsets}), or \code{NULL} for Proposition F.2.
#' @param r_norm \eqn{\|r\|_{P_0^{-1}}}, the ICM residual; used with
#'   \code{g_bar}.
#' @return \code{list(k, G, D)}; \code{k} is \code{NA} when \code{rho >= 1}.
#' @noRd
.rGLMM_k_prop56 <- function(rho, p, sum_q, tau, g_bar = NULL, r_norm = 0) {
  if (!is.finite(rho) || !is.finite(p) || p < 1 || !is.finite(sum_q) ||
      rho >= 1) {
    return(list(k = NA_integer_, G = NA_real_, D = NA_real_))
  }
  if (rho <= 0 && is.null(g_bar)) {
    return(list(k = 1L, G = 0, D = sqrt(p)))
  }
  G <- if (is.null(g_bar)) {
    sqrt(rho * sum_q / (1 - rho))
  } else {
    (r_norm + g_bar) / sqrt(1 - rho)
  }
  D <- (G + sqrt(G^2 + 4 * p)) / (2 * sqrt(1 - rho))
  list(k = .rGLMM_k_from_D(D, rho, tau), G = G, D = D)
}

#' Sweep index for a starting constant D (Corollary 4.6)
#'
#' \code{k = max(1, ceiling(log(D / z_tau) / log(1 / rho)))} with
#' \code{z_tau = 2 qnorm((1 + tau) / 2)}.
#' @param D Starting constant.
#' @param rho Rate in \code{(0, 1)}.
#' @param tau Total-variation tolerance.
#' @return Integer \code{k}.
#' @noRd
.rGLMM_k_from_D <- function(D, rho, tau) {
  z <- 2 * stats::qnorm((1 + tau) / 2)
  if (!is.finite(D) || !is.finite(z) || D <= z || rho <= 0) {
    1L
  } else {
    max(1L, as.integer(ceiling(log(D / z) / log(1 / rho))))
  }
}

#' Symmetric matrix power through the eigendecomposition
#' @param M Symmetric positive definite matrix.
#' @param pow Exponent, e.g. \code{-1/2}.
#' @return \code{M^pow}.
#' @noRd
.rGLMM_sym_pow <- function(M, pow) {
  e <- eigen(0.5 * (M + t(M)), symmetric = TRUE)
  e$vectors %*% (pmax(e$values, 0)^pow * t(e$vectors))
}

#' Bound on the per-trial third derivative in eta, for Proposition F.3(b)
#'
#' Logit: \code{sup |p (1 - p) (1 - 2p)| = 1 / (6 sqrt(3))}. Probit:
#' \code{sup |s'|} with \code{s = lambda (eta + lambda)} and
#' \code{lambda = phi / Phi}, the per-trial curvature of the success term
#' (the failure term is its mirror image); \code{s' = lambda - lambda
#' (eta + lambda) (eta + 2 lambda)}. The maximum is located on a grid and
#' refined with \code{optimize}.
#' @param link \code{"logit"} or \code{"probit"}.
#' @return Positive number.
#' @noRd
.rGLMM_td_constant <- function(link) {
  if (identical(link, "logit")) return(1 / (6 * sqrt(3)))
  sp <- function(eta) {
    lam <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE))
    abs(lam - lam * (eta + lam) * (eta + 2 * lam))
  }
  grid <- seq(-10, 10, by = 0.01)
  i <- which.max(sp(grid))
  stats::optimize(sp, grid[i] + c(-0.02, 0.02), maximum = TRUE,
                  tol = 1e-12)$objective
}

#' A priori offsets at the ICM point (Proposition F.3, Corollaries 4.7, 4.8)
#'
#' Bounds \code{b_j >= ||delta_j||_{K_j^lo}} on the offset between the mean
#' and the mode of each group's ridge conditional at the ICM population
#' point, and the aggregate \code{g_bar} of Corollary 4.7. Every group gets
#' \code{sqrt(q)} (Proposition F.2). Binomial logit and probit also satisfy
#' UB and TD (Appendix E.1, E.3), and get the curvature-ratio bound of
#' Proposition F.3(a), converted to the K_lo norm as
#' \code{theta sqrt(q c / c_min)}, and the third-derivative bound of F.3(b);
#' \code{b_j}
#' is the smallest. Unit prior weights are assumed, as in the ICM and the
#' sweeps. The floor is \code{rwt C^Q} (the original floor is 0 for these
#' families with binary data), so \code{K_lo} is the diagonal block of
#' \code{rate$P22}, and the ridge conditional's Hessian at its mode is
#' \code{C^Q + Psi^{-1}}. In F.3(b) the constant
#' \code{L = (1 - rwt) sum_i tbar ||z_i||^2_{K_lo^{-1}} ||z_i||_{A^{-1}}}
#' satisfies the defining inequality of \code{L_j}, and is no larger than
#' its displayed bound.
#' @param rate Ridge rate (\code{two_block_rate} at weights
#'   \code{rwt * mode_w$weights}).
#' @param mode_w \code{two_block_mode_weights} result at the same point.
#' @param design Design list (\code{D}, \code{group}).
#' @param family Family object.
#' @param rwt Ridge weight.
#' @param group_levels Group order of \code{rate}.
#' @return List with per-group \code{b_sqrt}, \code{b_a}, \code{b_b}
#'   (\code{NA} when not available), \code{b}, the two aggregations
#'   \code{g_cs} and \code{g_tri}, and \code{g_bar}, their minimum.
#' @noRd
.rGLMM_icm_offsets <- function(rate, mode_w, design, family, rwt,
                               group_levels) {
  J <- length(group_levels)
  p_re <- rate$dims$p_re
  rho <- rate$lambda_star
  sharp <- identical(family$family, "binomial") &&
    family$link %in% c("logit", "probit")
  wbar <- if (identical(family$link, "logit")) 0.25 else 1
  tbar <- if (sharp) .rGLMM_td_constant(family$link) else NA_real_
  P0_ih <- .rGLMM_sym_pow(rate$P11, -0.5)
  X <- as.matrix(design$D)
  g_chr <- as.character(design$group)
  ## Prior weights (binomial trials): the curvature ceiling and the
  ## third-derivative constant of Proposition F.3 are sums over trials, so
  ## each row counts w_i times.
  wt_all <- .rGLMM_design_wt(design)
  b_sqrt <- rep(sqrt(p_re), J)
  b_a <- b_b <- rep(NA_real_, J)
  nrm <- numeric(J)
  for (j in seq_len(J)) {
    bc <- (j - 1L) * p_re + seq_len(p_re)
    K_lo <- rate$P22[bc, bc, drop = FALSE]
    K_lo_ih <- .rGLMM_sym_pow(K_lo, -0.5)
    A_t <- -rate$P12[, bc, drop = FALSE]
    nrm[j] <- sqrt(max(eigen(crossprod(P0_ih %*% A_t %*% K_lo_ih),
                             symmetric = TRUE, only.values = TRUE)$values, 0))
    if (!sharp) next
    C_Q <- unname(mode_w$B_lik[[group_levels[j]]])
    P_b <- K_lo - rwt * C_Q
    rows_j <- g_chr == group_levels[j]
    Z <- X[rows_j, , drop = FALSE]
    w_j <- wt_all[rows_j]
    C_max <- wbar * crossprod(Z, Z * w_j)
    K_hi <- (1 - rwt) * C_max + rwt * C_Q + P_b
    Mbar <- 0.5 * (K_lo + K_hi)
    Mbar_ih <- .rGLMM_sym_pow(Mbar, -0.5)
    theta <- max(eigen(Mbar_ih %*% (0.5 * (K_hi - K_lo)) %*% Mbar_ih,
                       symmetric = TRUE, only.values = TRUE)$values)
    ## Proposition F.3(a) bounds ||delta||_{Mbar} <= theta sqrt(c q), with c
    ## the largest eigenvalue of K_lo^{-1/2} Mbar K_lo^{-1/2}. The offsets are
    ## aggregated in the K_lo norm, and ||delta||^2_{K_lo} <=
    ## ||delta||^2_{Mbar} / c_min with c_min the smallest eigenvalue of the
    ## same matrix, so b_a = theta sqrt(q c / c_min). For q = 1 this is the
    ## scalar form theta = (k_hi - k_lo) / (k_hi + k_lo).
    ev_c <- eigen(K_lo_ih %*% Mbar %*% K_lo_ih, symmetric = TRUE,
                  only.values = TRUE)$values
    cc <- max(ev_c)
    cc_min <- min(ev_c)
    b_a[j] <- theta * sqrt(cc / cc_min * p_re)
    A_h <- C_Q + P_b
    zK <- rowSums((Z %*% solve(K_lo)) * Z)
    zA <- sqrt(rowSums((Z %*% solve(A_h)) * Z))
    L <- (1 - rwt) * tbar * sum(w_j * zK * zA)
    b_b[j] <- L * p_re / 2
  }
  b <- pmin(b_sqrt, b_a, b_b, na.rm = TRUE)
  g_cs <- sqrt(rho * sum(b^2))
  g_tri <- sum(nrm * b)
  list(b_sqrt = b_sqrt, b_a = b_a, b_b = b_b, b = b,
       g_cs = g_cs, g_tri = g_tri, g_bar = min(g_cs, g_tri))
}

#' Norm of the ICM residual in the P0^{-1} metric
#' @param rate Ridge rate (\code{P11 = P0}, \code{re_names}).
#' @param residual Named list from \code{.two_block_icm_residual}, or
#'   \code{NULL}.
#' @return \code{||r||_{P0^{-1}}}, or 0 when \code{residual} is \code{NULL}.
#' @noRd
.rGLMM_residual_norm <- function(rate, residual) {
  if (is.null(residual)) return(0)
  r <- unlist(residual[rate$re_names], use.names = FALSE)
  if (length(r) != nrow(rate$P11)) {
    stop("ICM residual does not match the dimension of gamma.", call. = FALSE)
  }
  sqrt(max(as.numeric(crossprod(r, solve(rate$P11, r))), 0))
}

#' Chains in the timing run: about 1\% of \code{n}, at least 10, at most \code{n}
#' @noRd
.rGLMM_timing_chains <- function(n) {
  n <- as.integer(n)
  as.integer(min(n, max(10L, n %/% 100L)))
}

#' Sweeps in the timing run: the main-stage count, at most \code{cap}
#'
#' The timing run only measures the cost per chain-sweep, which the main
#' estimate scales by \code{n * m_convergence}; its draws are not reused.
#' @param m Main-stage sweep count.
#' @param cap Largest number of timing sweeps.
#' @return Integer sweep count.
#' @noRd
.rGLMM_timing_sweeps <- function(m, cap = 50L) {
  as.integer(min(as.integer(m), as.integer(cap)))
}

#' Whether to print the full sweep-count derivation during a run
#'
#' Set \code{options(glmbayesCore.plan_detail = TRUE)} to print the
#' convergence calibration, ridge bound and timing-run blocks and the full
#' \code{[plan] sweep counts} line; otherwise one summary line is printed.
#' The same option prints the population-effects, group-level mode and
#' main-stage starting-value tables at the end of \code{rglmerb()}.
#' @return Logical scalar.
#' @noRd
.rGLMM_plan_detail <- function() {
  isTRUE(getOption("glmbayesCore.plan_detail", FALSE))
}

#' Format elapsed seconds as "12.3 s", "4.5 min" or "1.2 h"
#' @noRd
.rGLMM_format_secs <- function(secs) {
  if (!is.finite(secs)) return("NA")
  if (secs < 90) return(sprintf("%.1f s", secs))
  if (secs < 5400) return(sprintf("%.1f min", secs / 60))
  sprintf("%.1f h", secs / 3600)
}

#' Ask before a main run estimated to exceed \code{threshold_secs}
#'
#' Same rule as the glmbayesCore samplers: a 5-minute threshold, a
#' \code{[y/N]} prompt in interactive sessions, and automatic continuation
#' otherwise. Declining stops with an error.
#' @param likely_cause Optional text from \code{.two_block_shrinkage_text()},
#'   shown with the estimate and in the stop message.
#' @param cause_rwt Ridge weight at which \code{likely_cause} prior shares
#'   were computed.
#' @noRd
.rGLMM_confirm_long_run <- function(est_secs, threshold_secs = 300,
                                    likely_cause = NULL, cause_rwt = NULL) {
  if (!is.finite(est_secs) || est_secs <= threshold_secs) {
    return(invisible(TRUE))
  }
  message(sprintf("Estimated main run exceeds %s (%s).",
                  .rGLMM_format_secs(threshold_secs),
                  .rGLMM_format_secs(est_secs)))
  remedy <- "A larger rwt reduces the number of sweeps."
  if (!is.null(likely_cause)) {
    at_txt <- if (is.null(cause_rwt)) {
      ""
    } else {
      sprintf(" (prior share at rwt = %s)", .rGLMM_rwt_label(cause_rwt))
    }
    message("Likely cause: weakly identified group-level effects", at_txt,
            ": ", likely_cause)
    remedy <- paste0(
      "A larger rwt, or dropping or simplifying the flagged random ",
      "effects (", likely_cause, "), reduces the number of sweeps."
    )
  }
  if (!interactive()) {
    message("Non-interactive session: proceeding automatically.")
    return(invisible(TRUE))
  }
  repeat {
    ans <- tolower(trimws(readline("Do you want to continue? [y/N]: ")))
    if (ans %in% c("y", "yes", "1", "continue")) {
      return(invisible(TRUE))
    }
    if (ans %in% c("n", "no", "2", "")) {
      stop("Simulation stopped by user after time estimate. ", remedy,
           call. = FALSE)
    }
    message("Invalid input. Please enter y (continue) or N (stop).")
  }
}

#' Ridge importance weights and the distance to the rwt = 0 posterior
#'
#' Importance weights \code{exp(rwt h)} on the final chain states target the
#' exact posterior (\code{.two_block_ridge_gap}). Pareto k and the smoothed
#' weights come from \code{loo::psis()}; if that fit fails, \code{k_hat} is
#' \code{NA} and \code{psis_log_weights} is \code{NULL}.
#' @param h Ridge gap per chain.
#' @param rwt Ridge weight used.
#' @return List with \code{rwt}, \code{h}, \code{log_weights}
#'   (\code{rwt * h}), \code{weights} (normalized), \code{psis_log_weights}
#'   (Pareto-smoothed, normalized, log scale), \code{tv} (estimated total
#'   variation distance), \code{ess}, \code{n} and \code{k_hat}.
#' @noRd
.rGLMM_ridge_distance <- function(h, rwt) {
  h <- as.numeric(h)
  lw <- rwt * h
  W <- exp(lw - max(lw))
  W <- W / sum(W)
  n <- length(W)
  k_hat <- NA_real_
  lw_psis <- NULL
  ps <- tryCatch(suppressWarnings(loo::psis(lw, r_eff = 1)),
                 error = function(e) NULL)
  if (!is.null(ps)) {
    k_hat <- ps$diagnostics$pareto_k
    lw_psis <- tryCatch(
      as.numeric(stats::weights(ps, log = TRUE, normalize = TRUE)),
      error = function(e) NULL
    )
  }
  list(rwt = rwt, h = h, log_weights = lw, weights = W,
       psis_log_weights = lw_psis,
       tv = 0.5 * sum(abs(W - 1 / n)), ess = 1 / sum(W^2), n = n,
       k_hat = as.numeric(k_hat))
}

#' Report the ridge distance; warn when Pareto k makes it unreliable
#' @param rd Result of \code{.rGLMM_ridge_distance}.
#' @param show Print the summary message.
#' @param forecast Result of \code{.rGLMM_ess_forecast}, or \code{NULL}.
#' @return No return value, called for side effects.
#' @noRd
.rGLMM_report_ridge_distance <- function(rd, rwt, show, forecast = NULL) {
  k <- rd$k_hat
  if (isTRUE(show)) {
    k_txt <- if (is.na(k)) "" else sprintf(", Pareto k %.2f", k)
    note <- if (is.na(k)) {
      "; Pareto k could not be computed, so the reliability is unknown"
    } else if (k >= 0.5 && k < 0.7) {
      "; Pareto k above 0.5, so the estimate is noisy"
    } else {
      ""
    }
    message(sprintf(
      "[ridge] distance to the rwt = 0 posterior: TV ~ %.3g (ESS %.0f of %d%s)%s",
      rd$tv, rd$ess, rd$n, k_txt, note
    ))
    if (!is.null(forecast) && .rGLMM_plan_detail()) {
      message(sprintf(
        "[ridge] pre-run forecast was TV ~ %.3g, ESS ~ %.0f of %d",
        forecast$tv, forecast$ess_frac * rd$n, rd$n
      ))
    }
  }
  if (!is.na(k) && k >= 0.7) {
    warning(sprintf(paste0(
      "Pareto k = %.2f for the ridge importance weights at rwt = %s: the ",
      "estimated distance to the rwt = 0 posterior (TV ~ %.3g) is unreliable ",
      "and the true distance may be substantially larger. Rerun with a ",
      "smaller rwt."), k, .rGLMM_rwt_label(rwt), rd$tv), call. = FALSE)
  }
  invisible(NULL)
}

#' Ridge sweep count at \code{rwt} times the mode curvature.
#'
#' This is the main-stage sweep count for a non-Gaussian model, from a start
#' at the joint (ICM) mode, through \code{.rGLMM_k_prop56}. \code{b_mode} must
#' be the ICM group effects, which are also the ridge Taylor centres. Without
#' ING components the pilot is then a timing run of at most
#' \code{.rGLMM_timing_sweeps()} sweeps; with ING
#' components it stays on the Theorem 3 schedule.
#' @noRd
.rGLMM_ridge_sweep_bound <- function(
    design,
    dispprior_list,
    pfamily_list,
    family,
    b_mode,
    group_levels,
    rwt,
    tv_tol,
    icm_residual = NULL
) {
  mode_w <- two_block_mode_weights(
    x            = design$D,
    group        = design$group,
    b_mode       = b_mode,
    family       = family,
    wt           = .rGLMM_design_wt(design),
    offset       = .rGLMM_design_offset(design),
    dispersion   = dispprior_list$dispersion,
    group_levels = group_levels,
    y            = design$y
  )
  ridge_rate <- function(w) {
    two_block_rate_from_pfamily_list(
      x                 = design$D,
      group             = design$group,
      x_hyper           = design$W,
      prior_list_block1 = dispprior_list,
      pfamily_list      = pfamily_list,
      weights           = rwt * w,
      family            = family,
      group_levels      = group_levels,
      warn_slow         = FALSE
    )
  }
  rate <- ridge_rate(mode_w$weights)
  rho <- rate$lambda_star
  q <- rate$dims$q
  sum_q <- length(group_levels) * ncol(as.matrix(design$D))
  route <- .two_block_offset_bound_method()
  off <- NULL
  r_norm <- 0
  b56 <- if (identical(route, "sqrtq") || !is.finite(rho) || rho >= 1) {
    .rGLMM_k_prop56(rho, q, sum_q, tv_tol)
  } else {
    off <- .rGLMM_icm_offsets(rate, mode_w, design, family, rwt,
                              group_levels)
    r_norm <- .rGLMM_residual_norm(rate, icm_residual)
    .rGLMM_k_prop56(rho, q, sum_q, tv_tol, g_bar = off$g_bar,
                    r_norm = r_norm)
  }
  k <- b56$k
  if (identical(route, "compare") && !is.null(off)) {
    b_old <- .rGLMM_k_prop56(rho, q, sum_q, tv_tol)
    n_a <- sum(!is.na(off$b_a) & off$b == off$b_a)
    n_b <- sum(!is.na(off$b_b) & off$b == off$b_b & off$b != off$b_a,
               na.rm = TRUE)
    message(sprintf(
      paste0("Ridge offsets (glmbayesCore.offset_bound = \"compare\"): ",
             "sharp k = %s (G = %.4g, D = %.4g); sqrt(q) k = %s ",
             "(G = %.4g, D = %.4g). ||r|| = %.3g, g_bar = %.4g ",
             "(Cauchy-Schwarz %.4g, triangle %.4g, sqrt(q) %.4g); ",
             "offset minimum from F.3(a) in %d and F.3(b) in %d of %d ",
             "groups; median b = %.3g."),
      format(k), b56$G, b56$D, format(b_old$k), b_old$G, b_old$D,
      r_norm, off$g_bar, off$g_cs, off$g_tri, sqrt(rho * sum_q),
      n_a, n_b, length(off$b), stats::median(off$b)
    ))
  }
  if (!is.null(mode_w$weights_fisher)) {
    rho_f <- ridge_rate(mode_w$weights_fisher)$lambda_star
    k_f <- .rGLMM_k_prop56(rho_f, q, sum_q, tv_tol)$k
    w_rel <- max(abs(mode_w$weights - mode_w$weights_fisher)) /
      max(abs(mode_w$weights), .Machine$double.xmin)
    message(sprintf(
      paste0("Ridge rate floor (glmbayesCore.mode_weights = \"compare\"): ",
             "observed rho = %.6g, k = %s; Fisher rho = %.6g, k = %s; ",
             "max relative weight difference %.3g."),
      rho, format(k), rho_f, format(k_f), w_rel
    ))
  }
  m <- if (!is.finite(k)) {
    NA_integer_
  } else {
    .two_block_cap_inner_sweeps(k + 1L)
  }
  list(
    rwt           = rwt,
    lambda_star   = rho,
    q             = q,
    sum_q         = sum_q,
    G             = b56$G,
    D             = b56$D,
    k             = k,
    m_convergence = m,
    offset_bound  = route,
    g_bar         = if (is.null(off)) NA_real_ else off$g_bar,
    r_norm        = r_norm,
    b             = if (is.null(off)) NULL else off$b,
    P0            = rate$P11,
    re_names      = rate$re_names
  )
}

#' Certified TV bound at each sweep of a stage
#'
#' The stored group-effect draw lags one block update, so sweep \code{l}
#' carries the bound at \code{l - 1}, matching \code{m = k + 1}. Ridge path:
#' \code{2 * pnorm(D * rho^(l - 1) / 2) - 1} (Corollary 4.6). Otherwise the
#' Theorem 3 bound from \code{rate}; sweep 1 is reported as 1.
#' @param m Sweeps in the stage.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}, or \code{NULL}.
#' @param rate \code{two_block_rate} object used when \code{ridge} is unusable.
#' @param D0 Squared standardized start distance for the Theorem 3 bound.
#' @return \code{list(tv_bound, rho)}, or \code{NULL} when neither bound is
#'   available.
#' @noRd
.two_block_tv_by_sweep <- function(m, ridge = NULL, rate = NULL, D0 = 0) {
  m <- as.integer(m)[1L]
  if (is.na(m) || m < 1L) return(NULL)
  l <- seq_len(m)
  if (!is.null(ridge) && is.finite(ridge$lambda_star) && is.finite(ridge$D) &&
      ridge$lambda_star < 1) {
    rho <- max(ridge$lambda_star, 0)
    tv <- 2 * stats::pnorm(ridge$D * rho^(l - 1L) / 2) - 1
    return(list(tv_bound = pmin(pmax(tv, 0), 1), rho = rho))
  }
  if (is.null(rate) || !inherits(rate, "two_block_rate")) return(NULL)
  tv <- rep(1, m)
  if (m > 1L) {
    tv[-1L] <- two_block_tv_bound(rate, l[-1L] - 1L, method = "theorem3", D0 = D0)
  }
  list(tv_bound = tv, rho = rate$lambda_star)
}

#' Attach per-sweep TV bounds to a sweep history
#'
#' \code{tv} (the local-Gaussian bound at the mode) drives the plots'
#' reference window; the ridge bound, when supplied, is kept alongside for
#' comparison.
#' @param hist \code{two_block_sweep_history} object or \code{NULL}.
#' @param tv Result of \code{.two_block_tv_by_sweep}, or \code{NULL}.
#' @param tv_ridge Same, from the ridge bound, or \code{NULL}.
#' @return \code{hist}, with \code{tv_bound}, \code{tv_tol}, \code{rho} and
#'   \code{tv_source} when \code{tv} is available and the lengths agree, plus
#'   \code{tv_bound_ridge} and \code{rho_ridge} from \code{tv_ridge}.
#' @noRd
.two_block_attach_tv <- function(hist, tv, tv_tol, tv_ridge = NULL) {
  if (is.null(hist) || is.null(tv) || is.null(tv_tol)) return(hist)
  n_sw <- hist$n_sweeps
  if (is.null(n_sw)) n_sw <- length(tv$tv_bound)
  if (length(tv$tv_bound) != n_sw) return(hist)
  hist$tv_bound  <- tv$tv_bound
  hist$tv_tol    <- tv_tol
  hist$rho       <- tv$rho
  hist$tv_source <- "local-Gaussian at mode"
  if (!is.null(tv_ridge) && length(tv_ridge$tv_bound) == n_sw) {
    hist$tv_bound_ridge <- tv_ridge$tv_bound
    hist$rho_ridge      <- tv_ridge$rho
  }
  hist
}

#' Alternative sweep counts for the convergence plots
#'
#' Two counts beside the certified \code{ridge$m_convergence}, at the ridge
#' rate \code{rho} and \code{p = dim(gamma)}. Admissible start (Corollary
#' 4.1(3)): \code{D = sqrt(p / (1 - rho))}, the count for a start known to lie
#' in the admissible set. Centre distance (Corollary 4.6 with the posterior
#' mean, the centre of the admissible set): the cross term vanishes at the
#' mean, so \code{E||draw - start||^2_{P0} = ||start - mean||^2_{P0} +
#' tr(P0 Cov) <= ||start - mean||^2_{P0} + p / (1 - rho)} (Definition 2.14),
#' giving \code{D = sqrt(||start - post_mean||^2_{P0} + p / (1 - rho))}, no
#' larger than the additive form of Theorem 3.1(2). The mean is estimated
#' from the draws, so this count is a diagnostic, not certified.
#' Both use \code{m = k + 1}, as the certified count does.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}.
#' @param start,post_mean Named lists of population effects per component
#'   (the ICM start and the main-stage posterior mean).
#' @param tv_tol Total-variation tolerance.
#' @return List with \code{m_admissible}, \code{m_center}, \code{m_certified},
#'   \code{D_admissible}, \code{D_center}, \code{D_certified},
#'   \code{dist_center}, \code{rho} and \code{p}, or \code{NULL} when the
#'   ridge rate is unusable.
#' @noRd
.two_block_alt_sweeps <- function(ridge, start, post_mean, tv_tol) {
  if (is.null(ridge) || is.null(ridge$P0) || is.null(tv_tol)) return(NULL)
  rho <- ridge$lambda_star
  if (!is.finite(rho) || rho >= 1) return(NULL)
  p <- nrow(ridge$P0)
  d <- unlist(start[ridge$re_names], use.names = FALSE) -
    unlist(post_mean[ridge$re_names], use.names = FALSE)
  if (length(d) != p) return(NULL)
  dist <- sqrt(max(as.numeric(crossprod(d, ridge$P0 %*% d)), 0))
  D_adm <- sqrt(p / (1 - rho))
  D_ctr <- sqrt(dist^2 + D_adm^2)
  m_of <- function(D) {
    .two_block_cap_inner_sweeps(.rGLMM_k_from_D(D, rho, tv_tol) + 1L)
  }
  list(
    m_admissible = m_of(D_adm),
    m_center     = m_of(D_ctr),
    m_certified  = ridge$m_convergence,
    D_admissible = D_adm,
    D_center     = D_ctr,
    D_certified  = ridge$D,
    dist_center  = dist,
    rho          = rho,
    p            = p
  )
}

#' Draws per group for the Monte Carlo certificate from a target percentage
#'
#' Plans \code{M} so that, at zero true gradient, the Proposition F.4 count
#' is at most \code{pct} above the best case (admissible start,
#' \code{D = sqrt(p / (1 - rho))}) with probability about \code{1 - alpha}.
#' The best case allows \code{pct * m_best} extra sweeps, i.e. \code{D} up to
#' \code{r = rho^(-pct m_best)} times larger, which by Lemma 4.5 is a
#' numerator \code{||g_hat|| + slack <= 2 sqrt(p (1 - rho)) sinh(log r)}.
#' The slack is the certificate's \code{sqrt(p rho / (alpha M))}; the noise
#' \code{||g_hat||} uses the normal approximation, its \code{1 - alpha} point
#' being \code{sqrt(p rho / M) sqrt(qchisq(1 - alpha, p) / p)} at the
#' worst-case variance \code{p rho / M}. This only chooses \code{M}; the
#' certificate keeps the Markov slack.
#' @param rho Ridge rate in \code{(0, 1)}.
#' @param p Dimension of \eqn{\gamma}.
#' @param tv_tol Total-variation tolerance.
#' @param alpha Confidence parameter in \code{(0, 1)}.
#' @param pct Target fraction above the best case, in \code{(0, 1)}.
#' @param M_max Cap on \code{M}.
#' @return List with \code{M}, \code{capped} (the cap was binding),
#'   \code{m_best}, and \code{m_zero}, the count at zero gradient with this
#'   \code{M} and the planning noise level.
#' @noRd
.rGLMM_mc_plan_M <- function(rho, p, tv_tol, alpha, pct, M_max) {
  m_of <- function(D) {
    .two_block_cap_inner_sweeps(.rGLMM_k_from_D(D, rho, tv_tol) + 1L)
  }
  a <- sqrt(1 - rho)
  m_best <- m_of(sqrt(p) / a)
  cfac <- 1 / sqrt(alpha) + sqrt(stats::qchisq(1 - alpha, p) / p)
  ln_r <- pct * m_best * log(1 / rho)
  N_tgt <- 2 * sqrt(p) * a * sinh(ln_r)
  M_need <- ceiling(p * rho * cfac^2 / N_tgt^2)
  M <- as.integer(min(M_need, M_max))
  G <- sqrt(p * rho / M) * cfac / a
  D <- (G + sqrt(G^2 + 4 * p)) / (2 * a)
  list(M = M, capped = M_need > M_max, m_best = m_best, m_zero = m_of(D))
}

#' Monte Carlo gradient certificate at the ICM point (Proposition F.4)
#'
#' Draws \code{M} exact samples from each group's ridge conditional at the
#' ICM population point (the prior and weights of the main sweep, one
#' envelope per group) and forms the Tweedie gradient
#' \code{g_hat = -Lambda (c - mu) + sum_i A_i' (beta_bar_i - H_i c)}, which is
#' \code{.two_block_icm_residual} at the sample means. With probability at
#' least \code{1 - alpha} over these draws,
#' \code{G <= (||g_hat||_{P0^-1} + sqrt(p rho / (alpha M))) / sqrt(1 - rho)};
#' \code{D} and the sweep count then follow Lemma 4.5 and Corollary 4.6 as in
#' \code{.rGLMM_k_prop56}. On that event the count certifies
#' \code{TV <= tv_tol}; \code{alpha} is a confidence level, not part of the
#' TV bound. The point is fixed before its batch is drawn, so one batch is
#' valid; a point chosen from another batch needs a fresh one.
#'
#' With \code{want_V}, also returns
#' \code{V_hat = sum_i A_i' Cov_hat_i A_i}, the Monte Carlo covariance of the
#' gamma-score (Appendix F.5), from the per-group sample covariances in the
#' stored \code{b} columns that \code{b_bar} uses; column \code{k} of
#' \code{A_i'} is \code{X_k[i, ] / tau2_k} in gamma_k's rows, as in
#' \code{.two_block_icm_residual}.
#' @param design,dispprior_list,pfamily_list,family,re_names,group_levels As
#'   in \code{rGLMM_reg}'s driver.
#' @param index_map Result of \code{.two_block_index_map()}.
#' @param fixef_mode ICM population point (named list, stored order).
#' @param b_start ICM group modes at \code{fixef_mode}, the ridge centres.
#' @param rwt Ridge weight.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}.
#' @param M Draws per group.
#' @param alpha Confidence parameter in \code{(0, 1)}.
#' @param tv_tol Total-variation tolerance.
#' @param fixef Population point of the batch (same structure as
#'   \code{fixef_mode}); the ridge stays centred at \code{b_start}.
#' @param want_V Also return \code{V_hat}.
#' @param want_gap With \code{want_V} and the ridge on, also return the
#'   ridge-gap moments for \code{.rGLMM_ess_forecast}, from the first
#'   \code{M_gap = min(M, getOption("glmbayesCore.ess_forecast_M", 2000))}
#'   draws of each group: \code{V_within = sum_i Var_hat(d_i)} and
#'   \code{b = sum_i A_i' Cov_hat(beta_i, d_i)}.
#' @return List with \code{M}, \code{alpha}, \code{g} (\code{g_hat}, stacked
#'   in \code{ridge$re_names} order), \code{g_norm}
#'   (\code{||g_hat||_{P0^-1}}), \code{slack} (\code{sqrt(p rho / (alpha M))}),
#'   \code{G}, \code{D}, \code{m}, \code{m_grad} (the count from
#'   \code{||g_hat||} alone, without the slack: a noisy estimate of the
#'   exact-gradient count, not certified), \code{D_min} and \code{m_min} (with
#'   \code{min(D, ridge$D)}), \code{V} (\code{NULL} unless \code{want_V}),
#'   \code{gap} (\code{list(V_within, b, M_gap)}, or \code{NULL}),
#'   \code{fixef} and \code{secs}; \code{NULL} when the ridge rate is
#'   unusable.
#' @noRd
.rGLMM_mc_certificate <- function(design, dispprior_list, pfamily_list,
                                  family, re_names, group_levels, index_map,
                                  fixef_mode, b_start, rwt, ridge, M, alpha,
                                  tv_tol, fixef = fixef_mode, want_V = FALSE,
                                  want_gap = FALSE) {
  rho <- ridge$lambda_star
  if (is.null(ridge$P0) || !is.finite(rho) || rho >= 1 || rho < 0) {
    return(NULL)
  }
  t0 <- proc.time()[["elapsed"]]
  spec <- .two_block_spec(design, dispprior_list, pfamily_list, family,
                          re_names, index_map)
  spec <- .two_block_ridge_attach(spec, b_start, rwt, re_names, group_levels)
  spec$wt1 <- spec$wt1 * (1 - rwt)
  state <- .two_block_init(1L, fixef, b_start, spec, design, re_names,
                           group_levels)
  mu_D <- .two_block_groups_prior_mean(spec, state$fixef, 1L)
  ridge_on <- isTRUE(spec$ridge)
  mu <- if (ridge_on) .two_block_groups_ridge_mean(spec, mu_D) else mu_D
  J <- length(spec$obs_rows)
  coef_bar <- matrix(0, J, ncol(spec$D))
  cov_b <- if (want_V) vector("list", J) else NULL
  want_gap <- isTRUE(want_gap) && want_V && ridge_on &&
    !is.null(spec$ridge_taylor)
  M_gap <- if (want_gap) {
    min(M, as.integer(getOption("glmbayesCore.ess_forecast_M", 2000L)))
  } else 0L
  gap_var <- numeric(J)
  gap_cov <- if (want_gap) vector("list", J) else NULL
  for (j in seq_len(J)) {
    r <- spec$obs_rows[[j]]
    out <- .rNormalGLM_cpp(
      n            = M,
      y            = spec$y[r],
      x            = spec$D[r, , drop = FALSE],
      mu           = mu[, j],
      P            = if (ridge_on) spec$ridge_P[[j]] else spec$P_D,
      offset       = spec$offset1[r],
      wt           = spec$wt1[r],
      dispersion   = spec$disp1,
      f2           = spec$f2,
      f3           = spec$f3,
      start        = mu[, j],
      family       = spec$family,
      link         = spec$link,
      Gridtype     = spec$gridtype,
      n_envopt     = -1L,
      use_parallel = TRUE,
      use_opencl   = FALSE,
      verbose      = FALSE
    )
    draws <- as.matrix(out$coefficients)
    coef_bar[j, ] <- colMeans(draws)
    if (want_V) {
      cov_b[[j]] <- stats::cov(draws[, spec$d_col, drop = FALSE])
    }
    if (want_gap) {
      Bj <- draws[seq_len(M_gap), spec$d_col, drop = FALSE]
      dj <- .two_block_ridge_gap_group(spec, j, Bj)
      gap_var[j] <- stats::var(dj)
      gap_cov[[j]] <- as.numeric(stats::cov(Bj, dj))
    }
  }
  b_bar <- .two_block_groups_place(spec, coef_bar)
  dimnames(b_bar) <- list(group_levels, re_names)
  mpl <- .two_block_measurement_prior_list(
    prior_list_block1 = dispprior_list,
    pfamily_list      = pfamily_list,
    re_names          = re_names,
    x_hyper           = design$W,
    family            = family
  )
  g_hat <- .two_block_icm_residual(design, mpl, fixef, b_bar)
  g <- unlist(g_hat[ridge$re_names], use.names = FALSE)
  if (length(g) != nrow(ridge$P0)) {
    stop("Monte Carlo gradient does not match the dimension of gamma.",
         call. = FALSE)
  }
  V <- NULL
  if (want_V) {
    q_dim <- length(g)
    len <- vapply(ridge$re_names, function(k) length(g_hat[[k]]), integer(1L))
    rows <- split(seq_len(q_dim), rep(seq_along(len), len))
    V <- matrix(0, q_dim, q_dim)
    b_gap <- numeric(q_dim)
    for (j in seq_len(J)) {
      A <- matrix(0, q_dim, length(re_names))
      for (a in seq_along(ridge$re_names)) {
        k <- ridge$re_names[a]
        A[rows[[a]], match(k, re_names)] <-
          design$W[[k]][j, ] / mpl$pop.prior_list[[k]]$dispersion
      }
      V <- V + A %*% cov_b[[j]] %*% t(A)
      if (want_gap) {
        b_gap <- b_gap + as.numeric(A %*% gap_cov[[j]])
      }
    }
    V <- 0.5 * (V + t(V))
  }
  gap <- if (want_gap) {
    list(V_within = sum(gap_var), b = b_gap, M_gap = M_gap)
  } else NULL
  g_norm <- sqrt(max(as.numeric(crossprod(g, solve(ridge$P0, g))), 0))
  p <- if (is.finite(ridge$q)) ridge$q else nrow(ridge$P0)
  slack <- sqrt(p * rho / (alpha * M))
  G <- (g_norm + slack) / sqrt(1 - rho)
  D <- (G + sqrt(G^2 + 4 * p)) / (2 * sqrt(1 - rho))
  D_min <- min(D, ridge$D, na.rm = TRUE)
  m_of <- function(D) {
    .two_block_cap_inner_sweeps(.rGLMM_k_from_D(D, rho, tv_tol) + 1L)
  }
  G_grad <- g_norm / sqrt(1 - rho)
  D_grad <- (G_grad + sqrt(G_grad^2 + 4 * p)) / (2 * sqrt(1 - rho))
  list(
    M      = M,
    alpha  = alpha,
    g      = g,
    g_norm = g_norm,
    slack  = slack,
    G      = G,
    D      = D,
    m      = m_of(D),
    m_grad = m_of(D_grad),
    D_min  = D_min,
    m_min  = m_of(D_min),
    V      = V,
    gap    = gap,
    fixef  = fixef,
    secs   = proc.time()[["elapsed"]] - t0
  )
}

#' One Newton step from the ICM point (Appendix F.5)
#'
#' From the batch at the ICM point: the marginal Hessian
#' \code{H_hat = P0 - V_hat}, floored by clamping the eigenvalues of
#' \code{P0^{-1/2} H_hat P0^{-1/2}} to \code{[1 - rho, 1]} (Lemma A.7(2)),
#' the step \code{Delta = H_hat^{-1} g_hat}, its length
#' \code{L = ||Delta||_{P0}} and noise
#' \code{sigma^2 = tr(P0 H_hat^{-1} V_hat H_hat^{-1}) / M}. The step is taken
#' only when \code{L > sqrt(2) sigma}, scaled by
#' \code{c = max(0, 1 - sigma^2 / L^2)} with \code{shrink}. The decision uses
#' this batch only; the new point needs its own, fresh batch to be
#' certified.
#' @param mc Result of \code{.rGLMM_mc_certificate} with \code{want_V}.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}.
#' @param fixef Population point of \code{mc} (named list, stored order).
#' @param shrink Scale the step by \code{c}.
#' @return List with \code{L}, \code{sigma}, \code{step} (logical), \code{c},
#'   \code{n_floored} (eigenvalues clamped), \code{delta} (the unscaled step,
#'   stacked in \code{ridge$re_names} order) and \code{fixef} (the new point,
#'   or \code{fixef} when no step is taken).
#' @noRd
.rGLMM_mc_newton_step <- function(mc, ridge, fixef, shrink = TRUE) {
  P0 <- ridge$P0
  hs <- .rGLMM_mc_marginal_hessian(mc$V, ridge)
  H_inv <- hs$H_inv
  n_floored <- hs$n_floored
  delta <- as.numeric(H_inv %*% mc$g)
  L <- sqrt(max(as.numeric(crossprod(delta, P0 %*% delta)), 0))
  sigma2 <- max(sum(diag(P0 %*% H_inv %*% mc$V %*% H_inv)) / mc$M, 0)
  sigma <- sqrt(sigma2)
  step <- is.finite(L) && L > sqrt(2) * sigma
  c_step <- if (!step) 0 else if (isTRUE(shrink)) max(0, 1 - sigma2 / L^2) else 1
  fixef_new <- fixef
  if (step) {
    len <- vapply(ridge$re_names, function(k) length(fixef[[k]]), integer(1L))
    rows <- split(seq_along(delta), rep(seq_along(len), len))
    for (a in seq_along(ridge$re_names)) {
      k <- ridge$re_names[a]
      fixef_new[[k]][] <- as.numeric(fixef[[k]]) + c_step * delta[rows[[a]]]
    }
  }
  list(L = L, sigma = sigma, step = step, c = c_step, n_floored = n_floored,
       delta = delta, fixef = fixef_new)
}

#' Floored marginal Hessian of the gamma posterior
#'
#' \code{H_hat = P0 - V_hat}, with the eigenvalues of
#' \code{P0^{-1/2} H_hat P0^{-1/2}} clamped to \code{[1 - rho, 1]}
#' (Lemma A.7(2)).
#' @param V \code{V_hat} from \code{.rGLMM_mc_certificate} with
#'   \code{want_V}.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}.
#' @return List with \code{H}, \code{H_inv} and \code{n_floored}
#'   (eigenvalues clamped).
#' @noRd
.rGLMM_mc_marginal_hessian <- function(V, ridge) {
  P0 <- ridge$P0
  rho <- ridge$lambda_star
  R <- chol(P0)
  Ri <- backsolve(R, diag(nrow(P0)))
  S <- crossprod(Ri, (P0 - V) %*% Ri)
  e <- eigen(0.5 * (S + t(S)), symmetric = TRUE)
  lam <- pmin(pmax(e$values, 1 - rho), 1)
  H <- crossprod(R, e$vectors %*% (lam * t(e$vectors)) %*% R)
  list(H = H, H_inv = solve(H), n_floored = sum(lam != e$values))
}

#' Forecast of the ridge importance-weight ESS before the main stage
#'
#' The weights \code{exp(rwt h)} with \code{h = -S}, \code{S = sum_i d_i}.
#' If \code{S} is about normal under the ridge posterior with variance
#' \code{sigma2}, the weights are lognormal, so
#' \code{ESS / n ~ exp(-rwt^2 sigma2)} and \code{TV ~ rwt sigma / sqrt(2 pi)}.
#' \code{sigma2 = V_within + V_between} by the law of total variance:
#' \code{V_within} from the batch at the start \code{c}, and
#' \code{V_between = b' H_hat^{-1} b}, since
#' \code{d/dgamma E[d_i | gamma] = A_i' Cov(beta_i, d_i | gamma)} for the
#' exponentially tilted conditionals and \code{H_hat^{-1}} approximates the
#' marginal covariance of gamma.
#' @param mc Result of \code{.rGLMM_mc_certificate} with \code{want_V} and
#'   \code{want_gap}, drawn at the main-stage start.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}.
#' @param rwt Ridge weight used by the main stage.
#' @param n Main-stage draw count.
#' @param margin Relative margin on the draw count for \code{ESS = n}.
#' @return List with \code{rwt}, \code{n}, \code{sigma2}, \code{sigma},
#'   \code{V_within}, \code{V_between}, \code{ess_frac}, \code{ess},
#'   \code{tv}, \code{n_for_ess} (draws for an ESS of \code{n}) and
#'   \code{M_gap}; \code{NULL} without the batch moments.
#' @noRd
.rGLMM_ess_forecast <- function(mc, ridge, rwt, n, margin = 0.05) {
  if (is.null(mc) || is.null(mc$gap) || is.null(mc$V)) {
    return(NULL)
  }
  b <- mc$gap$b
  H_inv <- .rGLMM_mc_marginal_hessian(mc$V, ridge)$H_inv
  V_within <- mc$gap$V_within
  V_between <- max(as.numeric(crossprod(b, H_inv %*% b)), 0)
  sigma2 <- V_within + V_between
  ess_frac <- exp(-rwt^2 * sigma2)
  list(
    rwt       = rwt,
    n         = n,
    sigma2    = sigma2,
    sigma     = sqrt(sigma2),
    V_within  = V_within,
    V_between = V_between,
    ess_frac  = ess_frac,
    ess       = n * ess_frac,
    tv        = rwt * sqrt(sigma2) / sqrt(2 * pi),
    n_for_ess = as.integer(ceiling(n * exp(rwt^2 * sigma2) * (1 + margin))),
    M_gap     = mc$gap$M_gap
  )
}

#' One-line report of \code{.rGLMM_ess_forecast}
#' @param fc Result of \code{.rGLMM_ess_forecast}.
#' @return Character string.
#' @noRd
.rGLMM_ess_forecast_message <- function(fc) {
  share <- if (fc$sigma2 > 0) 100 * fc$V_between / fc$sigma2 else 0
  sprintf(paste0(
    "[plan] ridge ESS forecast at rwt = %s (%s): ESS/n ~ %.2f ",
    "(ESS ~ %.0f of %d), TV ~ %.3g; n ~ %d for ESS %d ",
    "(sigma %.3g; between-gamma share %.0f%%)"),
    .rGLMM_rwt_label(fc$rwt), fc$start, fc$ess_frac, fc$ess, fc$n, fc$tv, fc$n_for_ess, fc$n,
    fc$sigma, share)
}

#' Main-stage start that the sweep count was certified for
#'
#' With a finite ridge count and no ING components, the count is certified
#' for \code{ridge$start_fixef} (the ICM point, or the Newton point under
#' \code{newton = TRUE}). Stops if the start was
#' changed from the ICM point by anything else, such as pilot means.
#' @param ridge Result of \code{.rGLMM_ridge_sweep_bound}, or \code{NULL}.
#' @param fixef_init Start the driver would use.
#' @param fixef_mode ICM population point.
#' @param any_non_normal Any ING population component.
#' @return The start to use.
#' @noRd
.rGLMM_certified_start <- function(ridge, fixef_init, fixef_mode,
                                   any_non_normal) {
  if (is.null(ridge) || !is.finite(ridge$m_convergence) ||
      isTRUE(any_non_normal) || is.null(ridge$start_fixef)) {
    return(fixef_init)
  }
  if (!identical(fixef_init, fixef_mode)) {
    stop("main-stage start differs from the ICM point; the sweep count is ",
         "certified only for its own start.", call. = FALSE)
  }
  ridge$start_fixef
}

#' Format v6 batch output for staged \code{fixef.*} naming
#' @noRd
.rGLMM_format_v6_out <- function(
    v6_out,
    n,
    re_names,
    group_levels,
    fixef_mode,
    fixef_init
) {
  x <- list(
    fixef_draws            = v6_out$fixef_draws,
    coefficients           = v6_out$coefficients,
    dispersion_fixef_draws = v6_out$dispersion_fixef_draws,
    iters_fixef_draws      = v6_out$iters_fixef_draws,
    iters_ranef_draws      = v6_out$iters_ranef_draws,
    sweep_history          = v6_out$sweep_history,
    n                      = n
  )
  .two_block_as_staged_names(
    x,
    fixef_mode = fixef_mode,
    fixef_init = fixef_init
  )
}

#' @describeIn rGLMM_reg Known-variance draws. All population components
#'   must be \code{dNormal} (known \eqn{\tau^2_k}). Non-Gaussian fits run
#'   the indexed sweep. A component with estimated variance is rejected.
#' @export
rGLMM_reg_known_vcov <- function(
    n,
    y,
    D,
    group,
    W,
    pfamily_list,
    dispprior_list,
    icm_tol             = 1e-6,
    icm_maxit           = 200L,
    offset              = NULL,
    weights             = 1,
    family              = gaussian(),
    gap_tol             = 0.0196,
    tv_tol              = 0.01,
    mode_gap_max        = 1.0,
    Gridtype            = 2,
    n_envopt            = NULL,
    use_parallel        = TRUE,
    use_opencl          = FALSE,
    verbose             = FALSE,
    progbar             = FALSE,
    stage_verbose       = FALSE,
    rate_calibration    = NULL,
    collect_block1      = TRUE,
    rwt                 = 0.01,
    rwt_lambda_max      = NULL,
    gradient            = FALSE,
    newton              = FALSE,
    mc_alpha            = 0.05,
    mc_target_pct       = 0.01
) {
  cl <- match.call()
  fn_name <- "rGLMM_reg_known_vcov"

  group_name <- .lmebayes_resolve_group_name(
    group, substitute(group), fn_name = fn_name
  )

  inp <- .rGLMM_validate_matrix_inputs(
    n, y, D, group, W, tv_tol,
    group_name, family, mode_gap_max,
    gap_tol, pfamily_list, dispprior_list,
    rwt = rwt,
    rwt_lambda_max = rwt_lambda_max,
    mc_args = .lmebayes_validate_mc_args(gradient, newton, mc_alpha,
                                         mc_target_pct)
  )
  if (!inp$pf_summary$all_dNormal) {
    stop(
      fn_name, "(): all population components must be dNormal(); ",
      "estimated between-group variances are not supported yet.",
      call. = FALSE
    )
  }
  ## Prior weights (binomial trials, Poisson / Gamma likelihood weights; read
  ## as in glm()) and an offset enter every Block 1 likelihood and the
  ## curvature behind the certificates.
  .glmbayes_check_positive_weights(weights, "rGLMM_reg_known_vcov()")
  inp$offset <- offset
  inp$weights <- weights

  .rGLMM_reg_run(
    inp                = inp,
    icm_tol            = icm_tol,
    icm_maxit          = icm_maxit,
    mode_gap_max       = mode_gap_max,
    verbose            = verbose,
    progbar            = progbar,
    stage_verbose      = stage_verbose,
    rate_calibration   = rate_calibration,
    collect_block1     = collect_block1,
    engine_label       = fn_name,
    result_class       = "rGLMM_reg_known_vcov",
    cl                 = cl
  )
}

## Full-length prior weights / offset of a design (unit weights, zero offset
## when absent). The length is the number of rows of D (a design may come
## without y, e.g. in the bound helpers' tests).
#' @noRd
.rGLMM_design_n <- function(design) {
  if (!is.null(design$D)) NROW(design$D) else length(design$y)
}

#' @noRd
.rGLMM_design_wt <- function(design) {
  rep_len(as.numeric(if (is.null(design$weights)) 1 else design$weights),
          .rGLMM_design_n(design))
}

#' @noRd
.rGLMM_design_offset <- function(design) {
  rep_len(as.numeric(if (is.null(design$offset)) 0 else design$offset),
          .rGLMM_design_n(design))
}
