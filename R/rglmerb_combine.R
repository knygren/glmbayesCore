#' Combine rglmerb fits of the same model
#'
#' Pools the posterior draws of two or more \code{\link{rglmerb}} fits that
#' differ only in the number of draws \code{n}, for example a main run and a
#' later top-up run. The result has exactly the structure of a single fit, so
#' \code{summary()}, \code{print_groupef()} and the other methods apply
#' unchanged.
#'
#' The fits must share the data, family, prior, ridge weight \code{rwt} and
#' \code{tv_tol}. Draws are concatenated in the order given, and the
#' \code{draw} column of \code{groupef} is renumbered \code{1..N}. The ridge
#' importance weights are rebuilt from the pooled ridge gaps, so their ESS,
#' total variation and Pareto k refer to all \code{N} draws. The posterior
#' means are recomputed from the pooled draws. The modes, the certification
#' (\code{m_convergence}, \code{convergence}), the pilot and the sweep
#' history are taken from the first fit.
#'
#' @param ... Two or more \code{rglmerb} fits, or a single list of them.
#' @return An object of class \code{"rglmerb"} with the same components as
#'   the first fit: \code{popef}, \code{groupef} and the other per-draw
#'   components hold all \code{N} draws, \code{n} is \code{N},
#'   \code{popef.means} and the other means are recomputed, and
#'   \code{ridge_weights} (when present) is rebuilt from the pooled ridge
#'   gaps. All other components are those of the first fit.
#' @seealso \code{\link{rglmerb}}, \code{\link{rglmerb_topup}}
#' @noRd
rglmerb_combine <- function(...) {
  fits <- .lmebayes_combine_args(...)
  .lmebayes_combine_check(fits, "design", "rglmerb")
  out <- .lmebayes_combine_draws(fits)
  out$n <- as.integer(nrow(as.matrix(out$popef[[1L]])))
  class(out) <- class(fits[[1L]])
  out
}

#' Fits passed to a combiner, as a list
#' @param ... Fits, or a single unclassed list of fits.
#' @return List of fits, length at least 2.
#' @noRd
.lmebayes_combine_args <- function(...) {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) &&
      identical(class(fits[[1L]]), "list")) {
    fits <- fits[[1L]]
  }
  if (length(fits) < 2L) {
    stop("Supply at least two fits to combine.", call. = FALSE)
  }
  unname(fits)
}

#' Check that fits can be pooled
#'
#' Stops unless every fit has class \code{cls}, stored draws, the same family
#' and link, the same data in \code{setup_field} (\code{y}, \code{D},
#' \code{group}), the same prior, \code{rwt} and \code{tv_tol}, and either
#' all or none carry ridge weights.
#' @param fits List of fits.
#' @param setup_field Name of the design component (\code{"design"} or
#'   \code{"model_setup"}).
#' @param cls Required class.
#' @return \code{invisible(TRUE)}.
#' @noRd
.lmebayes_combine_check <- function(fits, setup_field, cls) {
  f1 <- fits[[1L]]
  same <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))
  for (i in seq_along(fits)) {
    f <- fits[[i]]
    if (!inherits(f, cls)) {
      stop(sprintf("Fit %d is not a '%s' object.", i, cls), call. = FALSE)
    }
    if (is.null(f$popef)) {
      stop(sprintf("Fit %d has no stored draws (simulate = FALSE?).", i),
           call. = FALSE)
    }
    if (i == 1L) next
    fail <- function(what) {
      stop(sprintf(paste0("Fit %d differs from fit 1 in %s; only fits of ",
                          "the same model can be combined."), i, what),
           call. = FALSE)
    }
    if (!identical(class(f), class(f1))) fail("class")
    if (!identical(f$family$family, f1$family$family) ||
        !identical(f$family$link, f1$family$link)) fail("family or link")
    s <- f[[setup_field]]
    s1 <- f1[[setup_field]]
    if (!same(as.numeric(s$y), as.numeric(s1$y)) ||
        !same(as.matrix(s$D), as.matrix(s1$D)) ||
        !identical(as.character(s$group), as.character(s1$group))) {
      fail("data")
    }
    if (!same(f$prior, f1$prior)) fail("prior")
    if (!same(f$rwt, f1$rwt)) fail("rwt")
    if (!same(f$convergence$tv_tol, f1$convergence$tv_tol)) fail("tv_tol")
    if (is.null(f$ridge_weights) != is.null(f1$ridge_weights)) {
      fail("ridge weights (present in one fit only)")
    }
    if (is.null(f$groupef) != is.null(f1$groupef)) {
      fail("stored group-level draws")
    }
  }
  invisible(TRUE)
}

#' Pool the draws of compatible fits
#'
#' Concatenates the per-draw components, renumbers \code{groupef$draw},
#' rebuilds \code{ridge_weights} from the pooled gaps and recomputes the
#' means. Everything else comes from the first fit, so the result has its
#' components in the same order.
#' @param fits List of fits that passed \code{.lmebayes_combine_check}.
#' @return The pooled fit, with the first fit's class.
#' @noRd
.lmebayes_combine_draws <- function(fits) {
  out <- fits[[1L]]
  n_r <- vapply(fits, function(f) nrow(as.matrix(f$popef[[1L]])), integer(1L))
  m_r <- vapply(fits, function(f) {
    m <- f$m_convergence
    if (is.null(m)) NA_real_ else as.numeric(m)
  }, numeric(1L))
  stack <- function(name) {
    parts <- lapply(fits, `[[`, name)
    if (any(vapply(parts, is.null, logical(1L)))) {
      return(out[[name]])
    }
    if (is.matrix(parts[[1L]]) || is.data.frame(parts[[1L]])) {
      do.call(rbind, parts)
    } else {
      unlist(parts, use.names = FALSE)
    }
  }

  out$popef <- stats::setNames(lapply(names(out$popef), function(k) {
    do.call(rbind, lapply(fits, function(f) as.matrix(f$popef[[k]])))
  }), names(out$popef))
  ## Common effects (Gaussian): draws n x p_alpha, stacked like popef.
  if (!is.null(out[["commonef"]])) {
    out[["commonef"]] <- do.call(rbind, lapply(fits, function(f) {
      as.matrix(f[["commonef"]])
    }))
  }
  for (nm in c("popef.dispersion", "popef.iters", "group.dispersion.iters",
               "groupef.iters")) {
    if (!is.null(out[[nm]])) out[nm] <- list(stack(nm))
  }
  if (!is.null(out$groupef)) {
    offs <- c(0L, cumsum(n_r)[-length(n_r)])
    out$groupef <- do.call(rbind, lapply(seq_along(fits), function(i) {
      g <- fits[[i]]$groupef
      g$draw <- as.integer(g$draw) + offs[i]
      g
    }))
    rownames(out$groupef) <- NULL
  }
  if (identical(out$prior$dispersion_mode, "gamma") &&
      !is.null(out$group.dispersion)) {
    out$group.dispersion <- stack("group.dispersion")
    out$group.dispersion.mean <- mean(out$group.dispersion)
  } else if (identical(out$prior$dispersion_mode, "gamma_list") &&
             !is.null(out$group.dispersion)) {
    out$group.dispersion <- stack("group.dispersion")
    out$group.dispersion.mean <- colMeans(out$group.dispersion)
  }
  if (!is.null(out$ridge_weights)) {
    h <- unlist(lapply(fits, function(f) f$ridge_weights$h), use.names = FALSE)
    out$ridge_weights <- .rGLMM_ridge_distance(h, out$rwt)
  }

  if (!is.null(out$popef.means)) {
    out$popef.means <- lapply(out$popef, colMeans)
  }
  if (!is.null(out[["commonef"]])) {
    out$commonef.means <- colMeans(out[["commonef"]])
  }
  if (!is.null(out$popef.dispersion.mean) && !is.null(out$popef.dispersion)) {
    out$popef.dispersion.mean <- colMeans(out$popef.dispersion)
  }
  col_or_mean <- function(x) if (is.matrix(x)) colMeans(x) else mean(x)
  pooled_iters <- function(name, per_run) {
    if (is.null(out[[paste0(name, ".mean")]]) || anyNA(m_r)) {
      return(out[[paste0(name, ".mean")]])
    }
    vals <- lapply(seq_along(fits), function(i) {
      per_run(fits[[i]][[name]]) / m_r[i]
    })
    Reduce(`+`, Map(`*`, vals, n_r)) / sum(n_r)
  }
  for (nm in c("popef.iters", "group.dispersion.iters")) {
    if (!is.null(out[[nm]])) {
      out[paste0(nm, ".mean")] <- list(pooled_iters(nm, col_or_mean))
    }
  }
  if (!is.null(out$groupef.iters)) {
    out["groupef.iters.mean"] <- list(pooled_iters("groupef.iters", mean))
  }
  out
}
