## Routing table for the matrix engines rlmerb() and known-variance rglmerb() call.
## Estimated between-group variances stay in lmebayesCore.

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
