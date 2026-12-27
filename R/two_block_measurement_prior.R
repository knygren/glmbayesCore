#' Build measurement-prior list from matrix-level two-block inputs
#'
#' Converts Block~1 \code{prior_list} and Block~2 \code{pfamily_list} into the
#' \code{measurement_prior_list} structure required by
#' \code{\link{lmerb_posterior_mean}}.
#'
#' @param prior_list_block1 Block~1 prior with \code{P} or \code{Sigma} and,
#'   for Gaussian models, \code{dispersion}.
#' @param pfamily_list Named list of \code{pfamily} objects (validated).
#' @param re_names Random-effect component names.
#' @param x_hyper Named list of hyper design matrices (column names for
#'   Block~2 parameters).
#' @param family Response \code{family} object.
#' @return List with \code{group.dispersion}, \code{group.Sigma}, and
#'   \code{pop.prior_list}.
#' @noRd
.two_block_measurement_prior_list <- function(
    prior_list_block1,
    pfamily_list,
    re_names,
    x_hyper,
    family
) {
  family <- .two_block_normalize_family(family)
  is_gaussian <- identical(family$family, "gaussian")

  if (!is.null(prior_list_block1$Sigma)) {
    group.Sigma <- as.matrix(prior_list_block1$Sigma)
  } else if (!is.null(prior_list_block1$P)) {
    group.Sigma <- solve(as.matrix(prior_list_block1$P))
  } else {
    stop(
      "prior_list must contain 'P' or 'Sigma' for ICM.",
      call. = FALSE
    )
  }

  ## Fixed observation-level dispersion for families that have one
  ## (gaussian, Gamma); NULL for poisson / binomial.
  group.dispersion <- if (family$family %in% c("gaussian", "Gamma")) {
    d <- prior_list_block1$dispersion
    if (is.null(d)) {
      stop(
        "prior_list must contain 'dispersion' for ", family$family, "() ICM.",
        call. = FALSE
      )
    }
    as.numeric(d)
  } else {
    NULL
  }

  prior_list <- stats::setNames(
    vector("list", length(re_names)),
    re_names
  )

  for (k in re_names) {
    pf <- pfamily_list[[k]]
    pl <- pf$prior_list
    par_names <- colnames(x_hyper[[k]])
    if (is.null(par_names) || !length(par_names)) {
      stop(
        "x_hyper[[\"", k, "\"]] must have colnames for ICM.",
        call. = FALSE
      )
    }

    mu_k <- as.numeric(pl$mu)
    if (length(mu_k) != length(par_names)) {
      stop(
        "pfamily_list[[\"", k, "\"]]$prior_list$mu length (", length(mu_k),
        ") must match ncol(x_hyper[[\"", k, "\"]]) (", length(par_names), ").",
        call. = FALSE
      )
    }
    mu_nms <- rownames(pl$mu)
    if (!is.null(mu_nms) && all(nzchar(mu_nms))) {
      if (!setequal(mu_nms, par_names)) {
        stop(
          "Parameter names of pfamily_list[[\"", k,
          "\"]] do not match x_hyper[[\"", k, "\"]] columns.",
          call. = FALSE
        )
      }
      ord <- match(par_names, mu_nms)
      mu_k <- mu_k[ord]
      Sigma_k <- as.matrix(pl$Sigma)[ord, ord, drop = FALSE]
    } else {
      Sigma_k <- as.matrix(pl$Sigma)
    }
    names(mu_k) <- par_names
    dimnames(Sigma_k) <- list(par_names, par_names)

    d_k <- if (identical(pf$pfamily, "dNormal")) {
      pl$dispersion
    } else {
      .two_block_tau2_plug_in_from_pfamily(pf)
    }
    if (is.null(d_k) || !is.numeric(d_k) || length(d_k) != 1L ||
        !is.finite(d_k) || d_k <= 0) {
      stop(
        "pfamily_list[[\"", k, "\"]] must supply a positive plug-in tau^2 ",
        "(dNormal dispersion or ING rate/shape = 1/E[1/tau^2] from the prior spec).",
        call. = FALSE
      )
    }

    prior_list[[k]] <- list(
      mu         = mu_k,
      Sigma      = Sigma_k,
      dispersion = as.numeric(d_k)
    )
  }

  list(
    group.dispersion = group.dispersion,
    group.Sigma      = group.Sigma,
    pop.prior_list   = prior_list
  )
}

#' Iterated conditional means/modes at matrix-level two-block inputs
#'
#' @param design Design list for ICM (\code{y}, \code{D}, \code{group},
#'   \code{W}, \code{groupef.names}).
#' @param prior_list Block~1 prior list.
#' @param pfamily_list Validated Block~2 \code{pfamily_list}.
#' @param re_names Random-effect component names.
#' @param family Response family (default \code{gaussian()}).
#' @param tol,maxit ICM convergence controls.
#' @return List with \code{start}, \code{b_start}, \code{icm} and
#'   \code{residual}. For a non-Gaussian family, unless
#'   \code{glmbayesCore.offset_bound} is \code{"sqrtq"}, \code{b_start}
#'   holds the group modes at \code{start} and \code{residual} the residual
#'   of the gamma-equation of the joint mode at that point.
#' @noRd
.two_block_icm_at_start <- function(
    design,
    prior_list,
    pfamily_list,
    re_names,
    family = gaussian(),
    tol   = 1e-6,
    maxit = 200L
) {
  family <- .two_block_normalize_family(family)
  mpl <- .two_block_measurement_prior_list(
    prior_list_block1 = prior_list,
    pfamily_list      = pfamily_list,
    re_names          = re_names,
    x_hyper           = design$W,
    family            = family
  )

  pm <- if (identical(family$family, "gaussian")) {
    lmerb_posterior_mean(
      design,
      mpl,
      tol   = tol,
      maxit = maxit
    )
  } else {
    glmerb_posterior_mode(
      design,
      family,
      mpl,
      tol   = tol,
      maxit = maxit
    )
  }

  icm <- list(
    converged  = pm$converged,
    iterations = pm$iterations,
    delta      = pm$delta
  )
  b_start <- pm$b_mean
  residual <- NULL
  if (!identical(family$family, "gaussian") &&
      !identical(.two_block_offset_bound_method(), "sqrtq")) {
    b_start <- .two_block_icm_beta_step(design, family, mpl, pm$fixef,
                                        pm$b_mean)
    residual <- .two_block_icm_residual(design, mpl, pm$fixef, b_start)
  }

  list(
    start    = pm$fixef,
    b_start  = b_start,
    icm      = icm,
    residual = residual
  )
}

#' Offset route for the ridge sweep count
#' @return \code{"sharp"} (default), \code{"sqrtq"} or \code{"compare"}, from
#'   option \code{glmbayesCore.offset_bound}.
#' @noRd
.two_block_offset_bound_method <- function() {
  m <- getOption("glmbayesCore.offset_bound", "sharp")
  if (!is.character(m) || length(m) != 1L ||
      !m %in% c("sharp", "sqrtq", "compare")) {
    stop("option glmbayesCore.offset_bound must be \"sharp\", \"sqrtq\" ",
         "or \"compare\".", call. = FALSE)
  }
  m
}

#' Settings of the Monte Carlo certificate
#' @param mc_args Result of \code{.lmebayes_validate_mc_args()}.
#' @return List of certificate settings.
#' @noRd
.two_block_mc_certificate_settings <- function(
    mc_args = .lmebayes_validate_mc_args()) {
  m <- getOption("glmbayesCore.mc_certificate", "off")
  if (!is.character(m) || length(m) != 1L ||
      !m %in% c("off", "compare", "use")) {
    stop("option glmbayesCore.mc_certificate must be \"off\", \"compare\" ",
         "or \"use\".", call. = FALSE)
  }
  if (isTRUE(mc_args$gradient)) {
    m <- "use"
  }
  M <- getOption("glmbayesCore.mc_M", 10000L)
  if (!is.numeric(M) || length(M) != 1L || !is.finite(M) || M < 1 ||
      M != round(M)) {
    stop("option glmbayesCore.mc_M must be a positive integer.", call. = FALSE)
  }
  alpha <- mc_args$mc_alpha
  pct <- mc_args$mc_target_pct
  M_max <- getOption("glmbayesCore.mc_M_max", 1e6)
  if (!is.numeric(M_max) || length(M_max) != 1L || !is.finite(M_max) ||
      M_max < 1 || M_max != round(M_max)) {
    stop("option glmbayesCore.mc_M_max must be a positive integer.",
         call. = FALSE)
  }
  newton <- getOption("glmbayesCore.mc_newton", FALSE)
  if (!is.logical(newton) || length(newton) != 1L || is.na(newton)) {
    stop("option glmbayesCore.mc_newton must be TRUE or FALSE.", call. = FALSE)
  }
  newton <- newton || isTRUE(mc_args$newton)
  if (newton && identical(m, "off")) {
    stop("option glmbayesCore.mc_newton = TRUE needs ",
         "glmbayesCore.mc_certificate = \"compare\" or \"use\".", call. = FALSE)
  }
  shrink <- getOption("glmbayesCore.mc_newton_shrink", TRUE)
  if (!is.logical(shrink) || length(shrink) != 1L || is.na(shrink)) {
    stop("option glmbayesCore.mc_newton_shrink must be TRUE or FALSE.",
         call. = FALSE)
  }
  list(method = m, M = as.integer(M), alpha = as.numeric(alpha),
       target_pct = if (is.null(pct)) NULL else as.numeric(pct),
       M_max = as.integer(M_max), newton = newton, newton_shrink = shrink)
}

#' Group modes at a fixed population point
#' @noRd
.two_block_icm_beta_step <- function(design, family, mpl, fixef, b_mean) {
  group_levels <- rownames(b_mean)
  g_chr <- as.character(design$group)
  mu_all <- as.matrix(build_mu_all(design, fixef)$mu_all)
  disp <- mpl$group.dispersion
  for (jj in seq_along(group_levels)) {
    rows <- which(g_chr == group_levels[jj])
    pf_j <- if (is.null(disp)) {
      dNormal(mu = mu_all[, jj], Sigma = mpl$group.Sigma)
    } else {
      dNormal(mu = mu_all[, jj], Sigma = mpl$group.Sigma,
              dispersion = if (length(disp) > 1L) disp[[jj]] else disp)
    }
    fit_j <- rglmb(
      n       = 1L,
      y       = design$y[rows],
      x       = design$D[rows, , drop = FALSE],
      family  = family,
      pfamily = pf_j,
      offset  = if (is.null(design$offset)) NULL else design$offset[rows],
      weights = if (is.null(design$weights)) 1 else design$weights[rows],
      verbose = FALSE
    )
    b_mean[jj, ] <- fit_j$coef.mode
  }
  b_mean
}

#' Residual of the gamma-equation of the joint mode
#' @noRd
.two_block_icm_residual <- function(design, mpl, fixef, b) {
  re_names <- names(mpl$pop.prior_list)
  stats::setNames(lapply(re_names, function(k) {
    pl <- mpl$pop.prior_list[[k]]
    X_k <- design$W[[k]]
    g_k <- as.numeric(fixef[[k]])
    as.numeric(crossprod(X_k, b[, k] - X_k %*% g_k)) / pl$dispersion -
      as.numeric(solve(pl$Sigma, g_k - pl$mu))
  }), re_names)
}

#' Validate gap tolerance for pilot chain count derivation
#' @noRd
.two_block_validate_gap_tol <- function(gap_tol) {
  if (is.null(gap_tol)) {
    return(invisible(NULL))
  }
  if (!is.numeric(gap_tol) || length(gap_tol) != 1L ||
      !is.finite(gap_tol) || gap_tol <= 0 || gap_tol >= 1) {
    stop("'gap_tol' must be NULL or a single value in (0, 1).", call. = FALSE)
  }
  invisible(as.numeric(gap_tol))
}

