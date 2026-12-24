## Routing table for the matrix engines rlmerb() and known-variance rglmerb() call.
## Estimated between-group variances and per-group random residual dispersion
## (dGamma_list() priors) stay in lmebayesCore.

#' Stop for per-group random residual dispersion
#'
#' Per-group \code{dGamma()} residual-dispersion priors (a
#' \code{dGamma_list()} result) would need a two-block Gibbs sampler that
#' also draws each group's \eqn{\sigma^2_j}. No convergence bound covers that
#' sampler yet, so glmbayesCore does not run it.
#' @noRd
.rLMM_stop_per_group_random_dispersion <- function(fn_name) {
  stop(
    fn_name, "(): per-group random residual dispersion (a dGamma_list() ",
    "prior, one dGamma() per group) is not supported in glmbayesCore: no ",
    "convergence bound is available for its sampler yet. Use a pooled ",
    "dGamma(), a fixed scalar, or a fixed per-group vector of dispersions; ",
    "the per-group dGamma() sampler is available in lmebayesCore.",
    call. = FALSE
  )
}

#' Route key for REG_ROUTE_TABLE lookup
#' @noRd
.lmebayes_reg_route_key <- function(family, disp_mode, any_non_normal) {
  is_gaussian <- is.null(family) || identical(family$family, "gaussian")
  if (isTRUE(any_non_normal)) {
    stop(
      "All population components must be dNormal(); ",
      "estimated between-group variances stay in lmebayesCore.",
      call. = FALSE
    )
  }
  if (identical(disp_mode, "gamma_list")) {
    .rLMM_stop_per_group_random_dispersion("rlmerb")
  }
  if (!is_gaussian) {
    return("glmm_known")
  }
  if (disp_mode %in% c("gamma", "gamma_list")) {
    "lmm_gamma_known"
  } else {
    "lmm_fixed_known"
  }
}

#' Named route metadata (export symbol + pilot / draw labels).
#' @noRd
REG_ROUTE_TABLE <- list(
  lmm_fixed_known = list(
    export            = "rLMMNormal_reg_known_vcov",
    needs_pilot       = FALSE,
    draw_engine_label = "rGLMM_sweep"
  ),
  lmm_gamma_known = list(
    export            = "rLMMindepNormalGamma_reg_known_vcov",
    needs_pilot       = FALSE,
    draw_engine_label = "rGLMM_sweep"
  ),
  glmm_known = list(
    export            = "rGLMM_reg_known_vcov",
    needs_pilot       = FALSE,
    draw_engine_label = "rGLMM_sweep_cpp"
  )
)

#' Resolve a REG_ROUTE_TABLE entry to a callable export
#' @noRd
.lmebayes_reg_route_fn <- function(route_key) {
  entry <- REG_ROUTE_TABLE[[route_key]]
  if (is.null(entry)) {
    stop("Unknown reg route key: ", route_key, call. = FALSE)
  }
  fn <- get(
    entry$export,
    mode     = "function",
    envir    = asNamespace("glmbayesCore"),
    inherits = FALSE
  )
  list(
    export_fn         = fn,
    needs_pilot       = entry$needs_pilot,
    draw_engine_label = entry$draw_engine_label
  )
}
