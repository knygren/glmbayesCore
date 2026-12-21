#' Format v6 sweep-outer batch output for LMM staged \code{fixef.*} naming
#' @noRd
.rLMM_format_sweep_out <- function(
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
