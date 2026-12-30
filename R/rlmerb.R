#' The Bayesian Linear Mixed-Effects Model Distribution
#'
#' \code{rlmerb} draws from the posterior of a Bayesian linear mixed model
#' with a single grouping factor and uncorrelated random effects, given a
#' design from \code{\link{model_setup}} and priors for the population level
#' (\code{pfamily_list}) and the residual variance (\code{dispprior_list}).
#'
#' The returned sample is \code{n} mutually independent draws. When
#' residual dispersion is fixed and every population component is
#' \code{dNormal}, or when residual dispersion is one pooled
#' \code{dGamma()} prior and every population component is \code{dNormal},
#' those draws are exact. Every other route keeps one draw from each
#' replicate chain, taken at that chain's final sweep, where the number of
#' sweeps is calibrated in advance so the final sweep is within
#' \code{tv_tol} of the target posterior. The returned sample is analyzed
#' like an iid sample rather than like an MCMC trace.
#'
#' This is the matrix-level interface. For a formula interface, use
#' \code{lmerb()} in \pkg{lmebayes}. The Poisson/binomial/Gamma counterpart
#' is \code{\link{rglmerb}}, and the non-hierarchical analogue is
#' \code{\link[glmbayesCore]{rlmb}}.
#'
#' @details
#' ## The model being estimated
#'
#' \code{rlmerb} estimates the two-stage Gaussian mixed model in a
#' \emph{centered} (Lindley--Smith) parameterization
#' \insertCite{LindleySmith1972}{glmbayesCore}. For group
#' \eqn{j = 1, \dots, J}:
#' \deqn{y_j \mid \beta_j, \sigma^2_j \sim N(D_j \beta_j,\; \sigma^2_j I_{n_j})
#'   \qquad \textrm{(within group)}}
#' \deqn{\beta_j \mid \gamma, \Psi \sim N(\mathcal{W}_j \gamma,\; \Psi)
#'   \qquad \textrm{(across groups)}}
#'
#' Read the second line as the model for how groups differ: each group's own
#' coefficient vector \eqn{\beta_j} is drawn around a population expectation
#' \eqn{\mathcal{W}_j\gamma}, with \eqn{\Psi} measuring how far groups
#' scatter from it. The estimand is therefore the pair
#' \eqn{(\gamma, \Psi)} at the population level together with all \eqn{J}
#' group vectors \eqn{\beta_j}, and \eqn{\sigma^2} for the residual scale.
#'
#' What distinguishes this from the \pkg{lme4} presentation is that the
#' \emph{full} coefficient \eqn{\beta_j} appears in the likelihood, not a
#' mean-zero deviation. Marginalizing recovers the familiar form with
#' \eqn{X_j = D_j\mathcal{W}_j}, \eqn{Z_j = D_j}, and
#' \eqn{b_j = \beta_j - \mathcal{W}_j\gamma}, so \eqn{\gamma} corresponds to
#' \pkg{lme4}'s fixed effects and \eqn{b_j} to its random effects. The
#' practical consequence is that \code{groupef} holds \eqn{\beta_j} directly
#' (comparable to \code{lme4::coef()}), not \eqn{b_j}.
#'
#' \eqn{\Psi} is diagonal, \eqn{\Psi = \mathrm{diag}(\tau^2_1, \ldots,
#' \tau^2_{p_{re}})}, because \code{\link{model_setup}} accepts only
#' uncorrelated (\code{||}) random-effect terms and a single grouping factor.
#' There is no random-effect correlation parameter to estimate.
#'
#' ## Common effects
#'
#' A fixed effect without a matching random effect (a level-1 covariate
#' without a random slope, or the intercept and group-level terms when there
#' is no random intercept) has one coefficient shared by every group. The
#' design keeps these columns as \code{design$X_common}, and the within-group
#' line becomes
#' \deqn{y_j \mid \beta_j, \alpha, \sigma^2_j \sim
#'   N(X_j\alpha + D_j \beta_j,\; \sigma^2_j I_{n_j}),}
#' with \eqn{\alpha \sim N(\mu_\alpha, \Sigma_\alpha)} from the
#' \code{.commonef} element of \code{pfamily_list}. The model stays jointly
#' Gaussian given the variance components, so the exact routes draw
#' \eqn{\alpha} jointly with \eqn{\gamma}; the draws are in
#' \code{commonef}. The two-block Gibbs route
#' (\code{sim_method = "TWO_BLOCK_GIBBS"}) does not support them yet.
#'
#' ## What you supply
#'
#' Three arguments carry the statistical content; the rest are controls.
#'
#' \describe{
#'   \item{\code{design}}{A \code{\link{model_setup}} object, which fixes
#'     \eqn{y}, \eqn{D_j}, the grouping factor, and the level-2 design
#'     \eqn{\mathcal{W}_j}. It also reports whether the data can identify
#'     the model at all (\code{vignette("Core-20-S01", package = "glmbayesCore")}).}
#'   \item{\code{pfamily_list}}{The prior on the population level, one
#'     component per random-effect coefficient. Every component must be
#'     \code{dNormal}, which treats the between-group variance
#'     \eqn{\tau^2_k} as known. Estimated between-group variances are not
#'     supported yet.}
#'   \item{\code{dispprior_list}}{The prior on the residual variance
#'     \eqn{\sigma^2}: a fixed value (scalar, or one per group) or a single
#'     \code{\link[glmbayesCore]{dGamma}()} to estimate one pooled
#'     \eqn{\sigma^2}. A separate random \eqn{\sigma^2_j} per group (a
#'     \code{\link{dGamma_list}()} prior) is not supported here: no
#'     convergence bound is available for its sampler yet.}
#' }
#'
#' Both priors are normally produced from one
#' \code{\link{Prior_Setup_GLMM}} object, via \code{\link{pfamily_list}()}
#' and \code{ps$group.dispersion}.
#'
#' Those two choices are also what determine which internal engine runs.
#' You never name an engine; it follows from the priors. Because every
#' component must be \code{dNormal} and \eqn{\sigma^2} is either fixed or
#' given one pooled \code{dGamma()} prior, the draws are independent and
#' exact by default; \code{sim_method = "TWO_BLOCK_GIBBS"} runs the two-block
#' Gibbs sampler instead, for fixed \eqn{\sigma^2}. \code{vignette("Core-28", package =
#' "glmbayesCore")} maps those prior choices onto the routes, and
#' \code{vignette("Core-28-S01", package = "glmbayesCore")} covers the exact
#' route.
#'
#' ## What the returned draws are
#'
#' This is the part most likely to differ from other samplers, and it
#' governs how the output should be analyzed.
#'
#' On the iterative routes, \code{rlmerb} runs \code{n}
#' \strong{independent replicate chains} and keeps \strong{one draw from
#' each} --- the state after that chain's final sweep. It does not run one
#' long chain and thin it. Two consequences:
#'
#' \enumerate{
#'   \item \strong{The \code{n} draws are mutually independent.} They are a
#'     genuine iid sample, not an autocorrelated series. Ordinary Monte Carlo
#'     standard errors apply directly; there is no effective sample size to
#'     compute, nothing to thin, and no trace plot or \eqn{\hat{R}}{R-hat} to
#'     inspect on the returned sample.
#'   \item \strong{Each draw comes from a distribution deliberately made
#'     close to the target.} The sweep count \code{m_convergence} is not a
#'     burn-in guess. It is calibrated \emph{before} sampling so that the
#'     distribution reached at the final sweep is within \code{tv_tol} of the
#'     exact posterior in total variation. \code{tv_tol} is a per-draw
#'     guarantee, and it is reported on the fit.
#' }
#'
#' So \code{n} and \code{tv_tol} control different errors and can be set
#' independently: \code{n} controls Monte Carlo noise, \code{tv_tol} controls
#' the residual bias of each draw. To certify the whole \code{n}-draw sample
#' jointly at level \eqn{\alpha}, pass \code{tv_tol = alpha / n}; because
#' cost grows only logarithmically in \eqn{1/}\code{tv_tol}, this typically
#' adds a few sweeps.
#'
#' When every population component is \code{dNormal} and residual
#' dispersion is either fixed or one pooled \code{dGamma()} prior, the
#' draws are exact rather than approximate: \code{m_convergence} is
#' \code{1} and no approximation is involved. The pooled route draws
#' \eqn{\sigma^2} from its marginal posterior on \eqn{(0, \infty)} and does
#' not apply the mixed-model truncation window.
#'
#' How \code{m_convergence} is derived, and what to do when a warning
#' reports strong cross-block coupling, is covered in
#' \code{vignette("Core-28-S02", package = "glmbayesCore")}; the theory is
#' \insertCite{Nygren2020}{glmbayesCore}, reproduced in
#' \code{vignette("Core-27", package = "glmbayesCore")}.
#'
#' ## Point estimates without sampling
#'
#' \code{simulate = FALSE} returns only the posterior mean of
#' \eqn{(\gamma, \beta)} at fixed variance-component plug-ins, computed by
#' iterated conditional modes. No sweeps run and no RNG is consumed, so the
#' result is deterministic and fast --- useful when iterating on model
#' specification. All draw and convergence slots are \code{NULL}. This same
#' quantity is where the replicate chains start when \code{simulate = TRUE},
#' which is why it is always computed.
#'
#' @references
#'   \insertNoCite{Bates2015}{glmbayesCore}
#'   \insertAllCited{}
#' @param n Integer. Number of stored draws. On the iterative routes each
#'   draw is one full pass through \code{m_convergence} inner Gibbs sweeps.
#'   Required when \code{simulate = TRUE}; ignored when
#'   \code{simulate = FALSE}.
#' @param design A \code{model_setup} object (from \code{\link{model_setup}})
#'   supplying \code{y}, \code{D}, \code{group}, \code{W},
#'   \code{group_name}, and \code{groupef.names}.
#' @param pfamily_list Named list of Block~2 \code{pfamily} objects, one per
#'   random-effect coefficient in \code{design$groupef.names} (same as
#'   \code{\link{rLMMNormal_reg}}).
#' @param dispprior_list Block~1 observation-dispersion prior, in the same
#'   shapes accepted by the \code{rLMM*} engines: \code{list(dispersion = )}
#'   for fixed \eqn{\sigma^2} (scalar or per-group vector), or a
#'   \code{\link[glmbayesCore]{dGamma}()} pfamily (pooled ING). A bare
#'   positive numeric scalar/vector is also accepted (treated as fixed
#'   dispersion). A named list of \code{dGamma()} pfamilies (per-group ING,
#'   from \code{\link{dGamma_list}()}) is rejected with an error: no
#'   convergence bound is available for its sampler yet.
#' @param offset,weights Observation offset and prior weights. They are taken
#'   from the design: set them in \code{\link{model_setup}} (or
#'   \code{lmerb()}), so the reference fit, the priors and the
#'   identifiability checks use them too. Explicit values here must match
#'   the design's. As in \code{lmer()}, observation \eqn{i} has variance
#'   \eqn{\sigma^2 / w_i}, and the offset is subtracted from the response.
#'   All routes use them: the exact and two-block routes for a fixed
#'   dispersion, and the exact route for a pooled \code{dGamma()}
#'   dispersion prior (where \eqn{\sigma^2} is drawn from its marginal
#'   posterior, in which observation \eqn{i} counts once, with variance
#'   \eqn{\sigma^2 / w_i}). Zero-weight observations carry no information.
#' @param tv_tol Single numeric in \code{(0, 1)}. Total variation tolerance
#'   used for convergence calibration. Default \code{0.01}.
#'   Inner Gibbs sweeps per stored draw are derived from Theorem~3.
#'   Ignored when \code{simulate = FALSE}.
#' @param gap_tol Legacy mode--mean gap tolerance for the pilot stage.
#'   Currently unused by \code{rlmerb()}: every supported route (fixed or
#'   pooled \code{dGamma()} residual dispersion, all population components
#'   \code{dNormal}) runs without a pilot.
#' @param mode_gap_max Pilot inner-sweep calibration (default \code{1.0}).
#'   Currently unused by \code{rlmerb()}, for the same reason; it applied
#'   to the per-group \code{dGamma_list()} route, which is not supported.
#' @param progbar Logical. Show a text progress bar during sampling.
#'   Default \code{TRUE}. Ignored when \code{simulate = FALSE}.
#' @param verbose Logical. Print the reference-vs-ICM table and the convergence
#'   calibration line. Default \code{TRUE}.
#' @param print_icm_table Logical. When \code{FALSE}, skip the reference-vs-ICM
#'   table. The convergence calibration line from the Core sampler still follows
#'   \code{verbose}. Default \code{TRUE}.
#' @param diag_sweeps Diagnostic flag for routes that run a pilot stage.
#'   When \code{TRUE}, auto-print one combined population chain-mean table per
#'   stage when each stage finishes; \code{sweep_history} is always stored on
#'   the fit. Default \code{FALSE}. Ignored when \code{simulate = FALSE}.
#' @param sim_method Simulation method: \code{"DEFAULT"} or
#'   \code{"TWO_BLOCK_GIBBS"}. Only affects the fixed-dispersion,
#'   known-variance-components route (scalar or per-group fixed
#'   \code{dispprior_list}, all population \code{dNormal()}): \code{"DEFAULT"}
#'   draws directly from the exact multivariate-normal posterior via
#'   \code{\link{rLMMNormal_reg_known_vcov_iid}} (no Gibbs sweeps, no
#'   burn-in); \code{"TWO_BLOCK_GIBBS"} forces two-block Gibbs sampling
#'   (\code{\link{rLMMNormal_reg_known_vcov_two_bg}}) instead. Pooled \code{dGamma()} residual
#'   dispersion with all \code{dNormal} population priors uses the
#'   independent marginal sampler and ignores \code{sim_method}.
#'   Every population component must be \code{dNormal}. Estimated
#'   between-group variances are not supported yet. With common effects
#'   (\code{design$X_common}) only \code{"DEFAULT"} is available.
#'   Ignored when \code{simulate = FALSE}.
#' @param simulate Logical (default \code{TRUE}). When \code{TRUE}, draw
#'   posterior samples. When \code{FALSE}, return point estimates only via
#'   \code{\link{rlmerb_point}} (no MCMC).
#' @param x For \code{print.rlmerb}, an object of class \code{"rlmerb"}.
#' @param digits Number of significant digits to use when printing.
#' @param \ldots Further arguments passed to or from other methods.
#' @return An object of class \code{c("rlmerb", "list")}. Each draw slot holds
#'   one row (or one value) per stored draw. On the iterative routes that
#'   draw is the final sweep of one replicate chain; see the "What the
#'   returned draws are" section above.
#'
#'   \strong{Population level} (\eqn{\gamma}, the analogue of \pkg{lme4}
#'   fixed effects):
#'   \describe{
#'     \item{\code{popef}}{Named list, one entry per random-effect
#'       coefficient. Entry \eqn{k} is an \code{n} \eqn{\times q_k} matrix of
#'       draws, columns named by \code{colnames(design$W[[k]])}.}
#'     \item{\code{popef.means}, \code{popef.mode}}{Named lists in the same
#'       shape: the mean of the draws, and the posterior mode used to start
#'       every chain. \code{popef.init} records the starting values.}
#'   }
#'
#'   \strong{Common effects} (\eqn{\alpha}: coefficients shared by every
#'   group, the columns of \code{design$X_common}; only when the design has
#'   them):
#'   \describe{
#'     \item{\code{commonef}}{\code{n} \eqn{\times p_\alpha} matrix of draws.}
#'     \item{\code{commonef.means}, \code{commonef.mode}}{The mean of the
#'       draws and the exact posterior mean (at \eqn{\sigma^2}'s plug-in
#'       under a pooled \code{dGamma()}).}
#'   }
#'
#'   \strong{Group level} (\eqn{\beta_j}, one vector per group):
#'   \describe{
#'     \item{\code{groupef}}{Data frame in long format with
#'       \code{n} \eqn{\times J} rows: a \code{draw} index, a column named
#'       for the grouping factor, then one column per random-effect
#'       coefficient. These are full coefficients, comparable to
#'       \code{lme4::coef()}, not mean-zero deviations.}
#'     \item{\code{groupef.mode}}{\eqn{J \times p_{re}} matrix of posterior
#'       modes, rows named by group level.}
#'   }
#'
#'   \strong{Variance components}:
#'   \describe{
#'     \item{\code{popef.dispersion}}{\code{n} \eqn{\times p_{re}} matrix of
#'       between-group variance draws \eqn{\tau^2_k}. Constant down a column,
#'       because every population component is \code{dNormal} and the value
#'       was treated as known.
#'       \code{popef.dispersion.mean} is the column mean.}
#'     \item{\code{group.dispersion}}{Residual variance \eqn{\sigma^2}: a
#'       fixed scalar or per-group vector, or draws when a \code{dGamma}
#'       measurement prior was used. \code{group.dispersion.mean} is the
#'       corresponding mean.}
#'   }
#'
#'   \strong{Convergence reporting}:
#'   \describe{
#'     \item{\code{m_convergence}}{Integer sweeps run per chain; \code{1} on
#'       the exact route.}
#'     \item{\code{convergence_info}}{List with \code{method}
#'       (\code{"exact_iid"} when the draws are exact), \code{lambda_star}
#'       and \code{eigenvalues} (the contraction rate behind the sweep
#'       count), \code{draw_engine}, \code{sim_method_used}, and
#'       \code{icm_info} for the mode solve. \code{convergence} is the same
#'       list.}
#'   }
#'
#'   \strong{Inputs echoed back}: \code{design}, \code{family}, \code{n},
#'   \code{call}, \code{pfamily_list}, \code{dispprior_list},
#'   \code{prior.weights}, \code{offset}, plus the packed \code{prior} and
#'   thin \code{Prior} summaries.
#'
#'   When \code{simulate = FALSE}, every draw and convergence slot is
#'   \code{NULL} and only the mode fields are populated.
#' @seealso \code{\link{rglmerb}}, \code{\link{rlmerb_point}},
#'   \code{\link{rLMMNormal_reg_known_vcov}},
#'   \code{\link{rLMMindepNormalGamma_reg_known_vcov}},
#'   \code{\link{Prior_Setup_GLMM}}, \code{\link{print_groupef}},
#'   \code{\link{plot_mean_convergence}}, \code{\link{plot_var_convergence}},
#'   \code{\link[glmbayesCore]{rlmb}}.
#'
#'   Vignettes: \code{vignette("Core-28", package = "glmbayesCore")} and its
#'   subsections (implementation),
#'   \code{vignette("Core-27", package = "glmbayesCore")} (theory).
#' @example inst/examples/Ex_rlmerb.R
#' @rdname rlmerb
#' @order 1
#' @family mixedmodelfuns
#' @export
rlmerb <- function(
    n,
    design,
    pfamily_list,
    dispprior_list,
    offset              = NULL,
    weights             = 1,
    tv_tol        = 0.01,
    progbar         = TRUE,
    verbose         = TRUE,
    print_icm_table = TRUE,
    gap_tol             = 0.0196,
    mode_gap_max        = 1.0,
    diag_sweeps         = FALSE,
    sim_method          = "DEFAULT",
    simulate            = TRUE
) {
  cl <- match.call()

  ## Weights and offset come from the design; explicit arguments must agree.
  ## Which routes use them is checked once the dispersion mode is known
  ## (here below, and in rlmerb_point() for simulate = FALSE).
  .lmebayes_check_explicit_weights_offset(
    design, offset, weights,
    offset_missing  = missing(offset),
    weights_missing = missing(weights),
    where           = "rlmerb()"
  )

  if (!isTRUE(simulate)) {
    out <- rlmerb_point(
      design            = design,
      pfamily_list      = pfamily_list,
      dispprior_list    = dispprior_list,
      offset            = offset,
      weights           = weights,
      verbose           = verbose,
      print_icm_table   = print_icm_table,
      offset_missing    = missing(offset),
      weights_missing   = missing(weights)
    )
    out$call <- cl
    return(out)
  }

  if (length(n) > 1L) n <- length(n)
  n <- as.integer(n[1L])
  if (n < 1L) stop("'n' must be at least 1.", call. = FALSE)

  sim_method <- .rLMM_validate_sim_method(sim_method, fn_name = "rlmerb")

  if (missing(pfamily_list) || is.null(pfamily_list)) {
    stop(
      "'pfamily_list' is required for rlmerb() (named Block~2 pfamily list, ",
      "same as rLMMNormal_reg()).",
      call. = FALSE
    )
  }
  if (missing(dispprior_list)) {
    stop(
      "'dispprior_list' is required for rlmerb(): list(dispersion = ...) for ",
      "fixed sigma^2, or a dGamma()/dGamma_list() measurement prior ",
      "(same as rLMM* engines).",
      call. = FALSE
    )
  }

  prep <- .rlmerb_prepare_prior(
    design          = design,
    pfamily_list    = pfamily_list,
    dispprior_list  = dispprior_list,
    family          = stats::gaussian(),
    fn_name         = "rlmerb",
    offset          = offset,
    weights         = weights,
    offset_missing  = missing(offset),
    weights_missing = missing(weights)
  )
  prior <- prep$prior
  disp_info <- prep$disp_info
  re_names <- prep$re_names
  block1_prior <- prep$block1_prior

  if (identical(disp_info$mode, "gamma_list")) {
    .rLMM_stop_per_group_random_dispersion("rlmerb")
  }

  ## Weights and offset: used by every route of the supported dispersion
  ## modes (exact and two-block for a fixed sigma^2; pooled dGamma()).
  .lmebayes_gate_weights_offset_gaussian(
    design,
    route_ok = disp_info$mode %in% .lmebayes_weights_offset_gaussian_modes(),
    where    = "rlmerb()"
  )

  if (isTRUE(prior$any_non_normal)) {
    stop(
      "rlmerb(): all population components must be dNormal(); ",
      "estimated between-group variances are not supported yet.",
      call. = FALSE
    )
  }

  if (!is.numeric(tv_tol) || length(tv_tol) != 1L ||
      !is.finite(tv_tol) || tv_tol <= 0 || tv_tol >= 1) {
    stop("'tv_tol' must be a single value in (0, 1).", call. = FALSE)
  }

  if (!is.null(mode_gap_max)) {
    if (!is.numeric(mode_gap_max) || length(mode_gap_max) != 1L ||
        !is.finite(mode_gap_max) || mode_gap_max <= 0) {
      stop("'mode_gap_max' must be NULL or a single positive finite number.",
           call. = FALSE)
    }
  }

  out <- .lmebayes_run_lmm_engine(
    n               = n,
    design          = design,
    prior           = prior,
    disp_info       = disp_info,
    tv_tol          = tv_tol,
    progbar         = progbar,
    verbose         = verbose,
    gap_tol             = gap_tol,
    mode_gap_max        = mode_gap_max,
    diag_sweeps         = diag_sweeps,
    sim_method          = sim_method,
    offset              = offset,
    weights             = weights,
    offset_missing      = missing(offset),
    weights_missing     = missing(weights)
  )

  if (isTRUE(print_icm_table)) {
    icm_lbl <- .lmebayes_block2_icm_labels(prior, stats::gaussian())
    .lmebayes_print_icm_fixef_table(
      prior_list = prior$pop.prior_list,
      re_names   = re_names,
      fixef_icm  = out$popef.mode,
      icm_info   = out$convergence_info$icm_info,
      ref_label  = icm_lbl$ref_label,
      icm_label  = icm_lbl$icm_label,
      conv_label = icm_lbl$conv_label,
      header     = "--- rlmerb: population effects ---",
      verbose    = verbose
    )
  }

  out <- .lmebayes_add_popef_summaries(out)
  out$call       <- cl
  out$convergence <- out$convergence_info
  out$prior      <- prior
  out$Prior      <- .rlmerb_thin_Prior(prior, disp_info, block1_prior)
  out$design     <- design

  if (!is.null(out$pilot$n) && out$pilot$n > 0L) {
    .lmebayes_print_fixef_init(
      out$popef.init,
      re_names,
      verbose,
      header = "--- rlmerb: main-stage popef.init (pilot colMeans) ---"
    )
  }

  class(out) <- c("rlmerb", "list")
  out
}

#' @rdname rlmerb
#' @order 2
#' @method print rlmerb
#' @export
#' @return \code{print.rlmerb} returns \code{x} invisibly. It prints the
#'   call and the simulated population coefficients in \code{popef}, one
#'   draw matrix per random-effect component, in the style of
#'   \code{\link{print.rglmb}}. Group draws are displayed with
#'   \code{\link{print_groupef}}. When \code{simulate = FALSE}, it prints
#'   \code{popef.mode}. Posterior means, percentiles, and variance tables
#'   are printed by \code{\link{print.summary.rlmerb}}.
print.rlmerb <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  .lmebayes_print_mixed_sampler(x, digits = digits)
}
