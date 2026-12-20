# -------------------------------------------------------------------------
#  Rcpp interface wrappers for the two-block Gibbs engines and the
#  block ING (rIndepNormalGammaRegBlock*) envelope pipeline.
#  Same conventions as rcpp_wrappers.R: strictly positional, no validation.
# -------------------------------------------------------------------------


# =============================================================================
#  Tier 1b: Two-block batch (Block 1 / Block 2 piecewise; rGLMM_sweep)
#  Callers: two_block_batch_gibbs.R, build_mu_all.R
# =============================================================================

#' @noRd
#' @keywords internal
.two_block_build_mu_all_cpp <- function(x_hyper, fixef, re_names, group_levels) {
  .Call(`_glmbayesCore_two_block_build_mu_all_cpp_export`,
    x_hyper, fixef, re_names, group_levels
  )
}


#' @noRd
#' @keywords internal
.two_block_block2_one_chain_cpp <- function(
    b_i, fixef_rows, tau2_i, iters_i, x_hyper, group_levels,
    pfamily_list, ptypes, re_names
) {
  .Call(`_glmbayesCore_two_block_population_one_chain_cpp_export`,
    b_i, fixef_rows, tau2_i, iters_i, x_hyper, group_levels,
    pfamily_list, ptypes, re_names
  )
}


# =============================================================================
#  Independent-block separable-overbound variants (Ind)
#  See Appendix A of inst/BLOCK_ING_RINDEPNORMALGAMMA_REG.md for the theory.
# =============================================================================


#' Block ING independent-block pipeline: Centering → Build → DispersionBuildInd → SimInd
#' @noRd
#' @keywords internal
.rIndepNormalGammaRegBlockInd_cpp <- function(
    n,
    y,
    x,
    block,
    prior_list,
    prior_lists = NULL,
    offset,
    wt,
    p_re = -1L,
    n_rss_iter = 10L,
    Gridtype = 3L,
    n_envopt = -1L,
    RSS_ML = NA_real_,
    use_parallel = TRUE,
    use_opencl = FALSE,
    progbar = FALSE,
    verbose = FALSE,
    group_levels = character(0),
    re_names = character(0)
) {
  .Call(
    `_glmbayesCore_rIndepNormalGammaRegBlockInd_cpp_export`,
    n, y, x, block, prior_list, prior_lists,
    offset, wt, p_re, n_rss_iter, Gridtype, n_envopt, RSS_ML,
    use_parallel, use_opencl, progbar, verbose,
    group_levels, re_names
  )
}

# -------------------------------------------------------------------------
#  Two-block indexed sweep (groups / population). Strictly positional, no
#  validation; `i` and `k` are 1-based. `spec` is from .two_block_spec().
# -------------------------------------------------------------------------

#' @noRd
#' @keywords internal
.two_block_groups_prior_mean_cpp <- function(spec, fixef, i) {
  .Call(`_glmbayesCore_two_block_groups_prior_mean_cpp_export`, spec, fixef, i)
}

#' @noRd
#' @keywords internal
.two_block_groups_draw_cpp <- function(spec, mu_D) {
  .Call(`_glmbayesCore_two_block_groups_draw_cpp_export`, spec, mu_D)
}

#' @noRd
#' @keywords internal
.two_block_groups_place_cpp <- function(spec, coef) {
  .Call(`_glmbayesCore_two_block_groups_place_cpp_export`, spec, coef)
}

#' @noRd
#' @keywords internal
.two_block_population_response_cpp <- function(spec, b_i, k) {
  .Call(`_glmbayesCore_two_block_population_response_cpp_export`, spec, b_i, k)
}

#' @noRd
#' @keywords internal
.two_block_population_draw_cpp <- function(spec, y_k, k) {
  .Call(`_glmbayesCore_two_block_population_draw_cpp_export`, spec, y_k, k)
}

#' @noRd
#' @keywords internal
.two_block_population_write_cpp <- function(spec, fixef_k, i, k, coef) {
  .Call(`_glmbayesCore_two_block_population_write_cpp_export`, spec, fixef_k, i, k, coef)
}

#' @noRd
#' @keywords internal
.two_block_sweep_cpp <- function(
    spec, b, fixef, iters, iters_ranef,
    inner_sweeps, use_mode = FALSE, progbar = FALSE, stage_label = "",
    rwt = 0, group_major = TRUE, group_check = FALSE, mode_method = 5L,
    setup_method = 1L, warm_method = 0L, hess_method = 0L
) {
  .Call(`_glmbayesCore_two_block_sweep_cpp_export`,
    spec, b, fixef, iters, iters_ranef,
    inner_sweeps, use_mode, progbar, stage_label, as.numeric(rwt),
    isTRUE(group_major), isTRUE(group_check), as.integer(mode_method),
    as.integer(setup_method), as.integer(warm_method),
    as.integer(hess_method)
  )
}
