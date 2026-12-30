## Family-specific "quick reject" pre-check for classical GLM MLE existence
## (or, for Gamma, dispersion estimability), evaluated *before* attempting
## the per-group glm() fit.  Returns a single note string, or character(0)
## if the group passes.  @noRd
.lmebayes_glm_estimable_precheck <- function(fam_name, y_j, n_j, p_j) {
  switch(
    fam_name,
    ## all-zero or all-one responses (Bernoulli, or proportions with the
    ## trials as weights): the MLE diverges.  Equal proportions strictly
    ## inside (0, 1) are fine.
    binomial = if (all(y_j == 0) || all(y_j == 1)) "single outcome level",
    poisson  = if (all(y_j == 0)) {
      "all-zero response (MLE diverges under log link)"
    },
    Gamma = {
      if (any(y_j <= 0)) {
        "non-positive response (invalid for Gamma family)"
      } else if (n_j <= p_j) {
        "zero residual degrees of freedom for dispersion (n_j <= p_j)"
      }
    },
    NULL
  )
}

## Families for which a per-group glm() fit is attempted (mean-model MLE
## existence, plus family-specific pre-checks above).
.lmebayes_glm_fit_families <- c("binomial", "poisson", "Gamma")

#' Per-group classical-GLM MLE / dispersion-estimability check for Block-1
#'
#' For \code{binomial}, \code{poisson}, and \code{Gamma} families, fits
#' \code{glm(y ~ D_j - 1, family = family)} on each group with algebraically
#' full-rank \code{D_j} and marks the group estimable when a family-specific
#' pre-check passes (see below) \emph{and} all coefficients and \code{vcov}
#' entries from the fit are finite.  For \code{gaussian}, no fit is
#' attempted -- the coefficient MLE (OLS) always exists given full column
#' rank, but the group-level residual \emph{dispersion} additionally
#' requires strictly more observations than parameters (\code{n_j > p_j});
#' this is checked directly via arithmetic on \code{n_j}/\code{p_j}. Other
#' families return \code{groupef.estimable = groupef.rank} (no check).
#'
#' Family-specific pre-checks (before any fit is attempted):
#' \itemize{
#'   \item \code{binomial}: single outcome level, or a convergent
#'     \code{glm} fit whose fitted probabilities hit the 0/1 boundary
#'     (practical signal of (quasi-)complete separation).
#'   \item \code{poisson}: all-zero response (log-link intercept MLE
#'     diverges to \eqn{-\infty}).
#'   \item \code{Gamma}: non-positive response (invalid domain), or
#'     \code{n_j <= p_j} (no residual degrees of freedom for the
#'     dispersion/shape parameter).
#'   \item \code{gaussian}: \code{n_j <= p_j} (no residual degrees of
#'     freedom for the variance).
#' }
#' @noRd
.lmebayes_block_glm_estimable <- function(y, groups, Z, groupef.rank, family,
                                         weights = NULL, offset = NULL) {
  g_levs <- names(groupef.rank)
  if (is.null(g_levs)) {
    g_levs <- levels(groups)
    names(groupef.rank) <- g_levs
  }

  groupef.estimable <- stats::setNames(rep(FALSE, length(g_levs)), g_levs)
  fam_name <- family$family

  is_fit_family <- fam_name %in% .lmebayes_glm_fit_families
  is_gaussian   <- identical(fam_name, "gaussian")

  if (!is_fit_family && !is_gaussian) {
    groupef.estimable[groupef.rank] <- TRUE
    return(list(
      groupef.estimable = groupef.estimable,
      groupef.glm_check = NULL
    ))
  }

  y <- as.numeric(y)
  w <- if (is.null(weights)) rep(1, length(y)) else as.numeric(weights)
  o <- if (is.null(offset)) rep(0, length(y)) else as.numeric(offset)
  g_chr <- as.character(groups)
  fr_levs <- g_levs[groupef.rank]

  rows_out <- vector("list", length(fr_levs))

  for (ii in seq_along(fr_levs)) {
    lev <- fr_levs[ii]
    ## Observations with zero prior weight carry no information.
    rows <- which(g_chr == lev & w > 0)
    y_j  <- y[rows]
    X_j  <- Z[rows, , drop = FALSE]
    w_j  <- w[rows]
    o_j  <- o[rows]
    n_j  <- length(y_j)
    p_j  <- ncol(X_j)

    estimable <- FALSE
    note      <- character(0)

    if (n_j < 2L) {
      note <- "fewer than 2 observations"
    } else if (is_gaussian) {
      ## OLS coefficient MLE always exists given full column rank; only the
      ## residual degrees of freedom for the dispersion is at issue here --
      ## no fit is attempted.
      if (n_j <= p_j) {
        note <- "zero residual degrees of freedom for dispersion (n_j <= p_j)"
      } else {
        estimable <- TRUE
      }
    } else {
      note <- .lmebayes_glm_estimable_precheck(fam_name, y_j, n_j, p_j)
      if (length(note) == 0L) {
        fit <- tryCatch(
          suppressWarnings(
            stats::glm.fit(
              x       = X_j,
              y       = y_j,
              weights = w_j,
              offset  = o_j,
              family  = family,
              control = stats::glm.control(maxit = 50L)
            )
          ),
          error = function(e) e
        )
        if (inherits(fit, "error")) {
          note <- conditionMessage(fit)
        } else {
          cf <- fit$coefficients
          if (length(cf) != p_j) {
            note <- sprintf(
              "glm returned %d coefficient(s), expected %d",
              length(cf), p_j
            )
          } else if (!isTRUE(fit$rank == p_j)) {
            note <- sprintf("rank-deficient glm fit (rank %d, expected %d)",
                            fit$rank, p_j)
          } else if (any(is.na(cf))) {
            note <- "NA coefficient(s)"
          } else if (any(!is.finite(cf))) {
            note <- "non-finite coefficient(s) (possible separation)"
          } else {
            ## Unscaled covariance from the weighted fit's QR (what
            ## vcov.glm() uses, up to the dispersion scale factor).
            V_ok <- tryCatch({
              V <- chol2inv(fit$qr$qr[seq_len(p_j), seq_len(p_j), drop = FALSE])
              is.matrix(V) && all(is.finite(V))
            }, error = function(e) FALSE)
            if (!isTRUE(V_ok)) {
              note <- "vcov not finite (possible separation)"
            } else if (identical(fam_name, "binomial") &&
                       any(fit$fitted.values < 1e-7 |
                             fit$fitted.values > 1 - 1e-7)) {
              ## glm() can still return finite coef/vcov under
              ## (quasi-)complete separation; boundary fitted
              ## probabilities are the practical MLE-existence signal.
              note <- "possible (quasi-)complete separation (fitted probabilities at boundary)"
            } else {
              estimable <- TRUE
            }
          }
        }
      }
    }

    groupef.estimable[[lev]] <- estimable
    rows_out[[ii]] <- data.frame(
      group     = lev,
      n         = n_j,
      p         = p_j,
      groupef.rank   = TRUE,
      estimable = estimable,
      note      = if (length(note)) paste(note, collapse = "; ") else "",
      stringsAsFactors = FALSE
    )
  }

  groupef.glm_check <- if (length(rows_out)) {
    do.call(rbind, rows_out)
  } else {
    data.frame(
      group = character(0),
      n = integer(0),
      p = integer(0),
      groupef.rank = logical(0),
      estimable = logical(0),
      note = character(0),
      stringsAsFactors = FALSE
    )
  }

  list(groupef.estimable = groupef.estimable, groupef.glm_check = groupef.glm_check)
}

#' Check identifiability and estimability of a single-factor mixed-model design
#'
#' @description
#' Runs the "two-step identifiability assessment" used internally by
#' \code{\link{model_setup}}: a Level~1 (within-group) rank/estimability
#' check on the level-1 design \code{D}, followed by a Level~2 (across-group)
#' rank check on the level-2 design matrices \code{W}, restricted to the
#' Level-1-estimable groups. Takes the same \code{D}/\code{group}/\code{W}
#' matrix inputs (and the same conventions -- see Details) as
#' \samp{rLMM_reg()}/\samp{rGLMM_reg()}, so it can be run directly
#' on hand-built matrices from those matrix-level workflows, or on
#' \code{model_setup()}'s \code{design$D}/\code{design$group}/
#' \code{design$W} directly, without requiring a full \code{lmer}/\code{glmer}
#' reference fit.
#'
#' @details
#' \strong{Level 1 (within-group).} For each group \eqn{j}, the within-group
#' submatrix \eqn{D_j} (\code{D[group == } \eqn{j}\code{, ]}) is checked for
#' full column rank (\code{groupef.rank}). A rank-deficient group has too few
#' distinct observations to estimate all random slopes independently.
#' Algebraically full-rank groups are then additionally checked for
#' estimability (\code{groupef.estimable}, with per-group detail in
#' \code{groupef.glm_check}), with the specific check depending on
#' \code{family}:
#' \itemize{
#'   \item \code{binomial()}, \code{poisson()}, \code{Gamma()}: a classical
#'     \code{glm(y ~ D_j - 1, family)} fit is attempted; a group can be full
#'     column rank yet have no finite MLE under complete or quasi-complete
#'     separation (\code{binomial}), an all-zero count response
#'     (\code{poisson}), or a non-positive response (\code{Gamma}) --
#'     \code{Gamma} groups are additionally required to have \code{n_j > p_j}
#'     so the dispersion/shape parameter is estimable.
#'   \item \code{gaussian()}: no fit is attempted (the OLS coefficient MLE
#'     always exists given full column rank), but the group must still have
#'     \code{n_j > p_j} so the residual variance/dispersion is estimable
#'     (otherwise the group achieves a perfect/saturated fit with zero
#'     residual degrees of freedom).
#'   \item other families: \code{groupef.estimable} is set equal to
#'     \code{groupef.rank} (no additional check yet).
#' }
#'
#' \strong{Level 2 (across-group).} Restricting to the \strong{estimable}
#' groups from Level 1 (\code{groupef.estimable}), each level-2 design matrix
#' \code{W[[k]]} is checked for full column rank (\code{popef.rank}), using
#' only the rows at the estimable positions (row \eqn{j} of \code{W[[k]]}
#' corresponds to \code{levels(group)[j]}, exactly as in
#' \samp{rLMM_reg()}). Rank deficiency at this level means the level-2
#' hyperparameters are not identified by the data, even as the number of
#' estimable groups grows. The scalar \code{popef.rank_ok} is \code{TRUE}
#' only when every \code{popef.rank} entry is \code{TRUE}.
#'
#' \strong{Inputs must already be consistently keyed.} This function does
#' \emph{not} infer or coerce missing names -- it validates them up front and
#' errors immediately on a mismatch, rather than risking a silently wrong
#' match deeper in the rank/estimability computation:
#' \itemize{
#'   \item \code{D} must have unique, non-empty \code{colnames(D)}: these are
#'     the random-effect coefficient names used to key \code{W} (there is no
#'     separate \code{groupef.names} argument to override them, matching
#'     \samp{rLMM_reg()}).
#'   \item \code{group} must be a \code{factor} (not coerced from a character
#'     vector); \code{levels(group)} fixes the row order assumed by
#'     \code{W} (there is no separate \code{group_levels} argument).
#'   \item \code{W} must be a named list, with names matching
#'     \code{colnames(D)} exactly (as sets; no missing, empty, or duplicate
#'     names), and each \code{W[[k]]} must have exactly
#'     \code{length(levels(group))} rows.
#'   \item \code{group_name}, used only for error/verbose messages, must be
#'     resolvable from either the \code{group_name} argument or
#'     \code{attr(group, "group_name")}.
#' }
#'
#' @param y Response vector of length \code{nrow(D)}.
#' @param D Level-1 design matrix (\code{nrow(D) x p_re}); must have unique,
#'   non-empty \code{colnames(D)} (random-effect coefficient names).
#' @param W Named list of group-level design matrices (\code{J x q_k}), one per
#'   column of \code{D}; names must match \code{colnames(D)} exactly.
#' @param group Grouping factor of length \code{nrow(D)} (must be a
#'   \code{factor}); \code{levels(group)} fixes the row order assumed by
#'   \code{W} and names \code{groupef.rank}/\code{groupef.estimable} in the
#'   return value -- there is no separate \code{group_levels} argument.
#'   Unlike \samp{rLMM_reg()}, \code{group_name} is a separate argument
#'   here (see below) rather than derived from \code{group} via
#'   \code{substitute()}.
#' @param family A \code{\link[stats]{family}} object (or a string/function
#'   accepted by \code{\link[stats]{family}}); normalized internally via the
#'   same logic \code{\link{model_setup}} uses. Defaults to \code{gaussian()}.
#' @param group_name Display name of the grouping factor (e.g.
#'   \code{"school_id"}), used only in error and \code{verbose} messages
#'   (not in any computation). Defaults to \code{attr(group, "group_name")}
#'   (the convention already used by \samp{rLMM_reg()}); must be
#'   resolvable to a non-empty string, either this way or by passing it
#'   explicitly. Unlike \samp{rLMM_reg()}, there is no fallback to
#'   \code{substitute(group)} -- this function may be called on matrices that
#'   are not bare variables.
#' @param verbose If \code{TRUE}, emit \code{message()}s summarizing the
#'   Level 1 and Level 2 outcomes. Default \code{FALSE} (silent), so calling
#'   this from \code{\link{model_setup}} introduces no new console output.
#' @param weights Optional non-negative prior weights, one per observation, as
#'   in \code{\link[stats]{glm}} (for binomial models, the number of trials
#'   behind each proportion). Observations with zero weight are left out of
#'   the per-group rank and estimability checks, and the per-group
#'   \code{glm} fits use the weights. \code{NULL} (default) means unit
#'   weights.
#' @param X_common Optional common-effects design (\code{design$X_common}): one
#'   row per observation, the fixed effects without a matching random effect.
#'   When it has columns, the rank conditions of the common effects are
#'   checked on the estimable groups and returned as the \code{commonef.*}
#'   fields.
#' @param offset Optional offset, one per observation, used in the per-group
#'   \code{glm} fits. It does not change whether a maximum-likelihood
#'   estimate exists. \code{NULL} (default) means no offset.
#' @return A list with:
#'   \describe{
#'     \item{\code{groupef.rank}}{Named logical, one entry per group (names
#'       \code{levels(group)}): \code{TRUE} if \eqn{D_j} is full column
#'       rank.}
#'     \item{\code{groupef.estimable}}{Named logical, same names as
#'       \code{groupef.rank}: \code{TRUE} if the group is additionally
#'       estimable (see Details).}
#'     \item{\code{groupef.glm_check}}{Per-group diagnostic data frame for
#'       \code{binomial()}/\code{poisson()}/\code{Gamma()}/\code{gaussian()},
#'       or \code{NULL} for other families.}
#'     \item{\code{popef.rank}}{Named logical, one entry per RE coefficient
#'       (names \code{colnames(D)}): \code{TRUE} if \code{W[[k]]} is full
#'       column rank when restricted to \code{groupef.estimable} groups.}
#'     \item{\code{popef.deficient}}{Negation of \code{popef.rank}.}
#'     \item{\code{popef.rank_ok}}{Scalar \code{TRUE} only when every
#'       \code{popef.rank} entry is \code{TRUE}.}
#'     \item{\code{group_levels}}{\code{levels(group)}, i.e. the exact
#'       names used on \code{groupef.rank}/\code{groupef.estimable}.}
#'     \item{\code{group_name}}{The resolved grouping-factor display name.}
#'     \item{\code{commonef.*}}{Common-effects checks (see \code{X_common}):
#'       \code{commonef.names}, \code{commonef.x_rank_ok} (columns of full
#'       rank on the estimable groups), \code{commonef.rank_ok} (not absorbed
#'       by the group effects), \code{commonef.within_rank},
#'       \code{commonef.col_groups}, and on failure
#'       \code{commonef.null_dirs} and \code{commonef.absorbing_groups}.
#'       Empty, with \code{TRUE} flags, when there are no common effects.}
#'   }
#' @seealso \code{\link{model_setup}},
#'   \samp{rLMM_reg()},
#'   \samp{rGLMM_reg()},
#'   \code{\link{extract_re_hyper_matrices}}
#' @examples
#' set.seed(1)
#' J <- 8L; n_j <- 6L
#' group <- factor(rep(paste0("g", seq_len(J)), each = n_j))
#' x1 <- rnorm(J * n_j)
#' D <- cbind("(Intercept)" = 1, x1 = x1)
#' y <- 1 + x1 + rnorm(J * n_j)
#' W <- list(
#'   "(Intercept)" = matrix(1, J, 1, dimnames = list(NULL, "(Intercept)")),
#'   x1            = matrix(1, J, 1, dimnames = list(NULL, "(Intercept)"))
#' )
#' ident <- check_identifiability(
#'   y = y, D = D, group = group, W = W,
#'   family = gaussian(), group_name = "group"
#' )
#' ident$popef.rank_ok
#' @family mixedsetup
#' @export
check_identifiability <- function(
    y,
    D,
    group,
    W,
    family = gaussian(),
    group_name = attr(group, "group_name"),
    verbose = FALSE,
    weights = NULL,
    offset = NULL,
    X_common = NULL
) {
  family <- .lmebayes_normalize_family(family)

  if (!is.factor(group)) {
    stop(
      "'group' must be a factor (wrap with factor(group, levels = ...) to ",
      "control level order or supply a fixed superset of levels); there is ",
      "no 'group_levels' argument to override this.",
      call. = FALSE
    )
  }
  if (!is.character(group_name) || length(group_name) != 1L ||
      is.na(group_name) || !nzchar(group_name)) {
    stop(
      "'group_name' could not be resolved to a single non-empty string; ",
      "pass it explicitly or set attr(group, 'group_name').",
      call. = FALSE
    )
  }

  D <- as.matrix(D)
  n_obs <- nrow(D)
  if (length(y) != n_obs || length(group) != n_obs) {
    stop(
      sprintf(
        "'y' (length %d), 'D' (%d rows), and 'group' (length %d) must all agree.",
        length(y), n_obs, length(group)
      ),
      call. = FALSE
    )
  }

  if (!is.null(weights) &&
      (length(weights) != n_obs || anyNA(weights) || any(weights < 0))) {
    stop("'weights' must be NULL or a non-negative vector of length nrow(D).",
         call. = FALSE)
  }
  if (!is.null(offset) && (length(offset) != n_obs || anyNA(offset))) {
    stop("'offset' must be NULL or a vector of length nrow(D).", call. = FALSE)
  }
  w_pos <- if (is.null(weights)) rep(TRUE, n_obs) else weights > 0

  re_names <- colnames(D)
  if (is.null(re_names) || length(re_names) != ncol(D) || anyNA(re_names) ||
      any(!nzchar(re_names)) || anyDuplicated(re_names)) {
    stop(
      "'D' must have unique, non-empty column names (colnames(D)); there is ",
      "no 'groupef.names' argument to override this.",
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

  g_levs <- levels(group)
  for (nm in re_names) {
    Wk <- W[[nm]]
    if (!is.matrix(Wk) && !inherits(Wk, "Matrix")) {
      stop(sprintf("W[['%s']] must be a matrix.", nm), call. = FALSE)
    }
    if (nrow(Wk) != length(g_levs)) {
      stop(
        sprintf(
          "W[['%s']] must have exactly one row per level of %s (%d), got %d.",
          nm, group_name, length(g_levs), nrow(Wk)
        ),
        call. = FALSE
      )
    }
  }

  ## Level 1: per-group rank check -- is D_j full column rank for each level?
  p_re  <- ncol(D)
  g_chr <- as.character(group)
  groupef.rank <- vapply(
    g_levs,
    function(lev) {
      ## Zero-weight observations carry no information.
      rows <- which(g_chr == lev & w_pos)
      D_j  <- D[rows, , drop = FALSE]
      nrow(D_j) >= p_re &&
        Matrix::rankMatrix(D_j, method = "qr")[1L] == p_re
    },
    logical(1L)
  )

  if (isTRUE(verbose)) {
    message(sprintf(
      "check_identifiability: Level 1 (rank) -- %d of %d %s full column rank.",
      sum(groupef.rank), length(g_levs), group_name
    ))
  }

  ## Level 1: estimability (classical-glm MLE / residual-df, per family) --
  ## must run before the Level 2 check below, since Level 2 restricts to
  ## *estimable* groups, not merely algebraically full-rank ones.
  glm_est <- .lmebayes_block_glm_estimable(
    y = y, groups = group, Z = D, groupef.rank = groupef.rank, family = family,
    weights = weights, offset = offset
  )
  groupef.estimable <- glm_est$groupef.estimable
  groupef.glm_check <- glm_est$groupef.glm_check

  if (!is.null(groupef.glm_check) && nrow(groupef.glm_check) > 0L &&
      !all(groupef.glm_check$group %in% g_levs)) {
    stop(
      "Internal error: groupef.glm_check$group contains values not in ",
      "levels(", group_name, ").",
      call. = FALSE
    )
  }

  if (isTRUE(verbose)) {
    message(sprintf(
      "check_identifiability: Level 1 (estimability) -- %d of %d full-rank %s are estimable.",
      sum(groupef.estimable[groupef.rank]), sum(groupef.rank), group_name
    ))
  }

  ## Level 2: hyper-design rank check, restricted to Level-1-estimable groups.
  ## Positional, not name-based: row j of W[[k]] corresponds to
  ## levels(group)[j] (the rLMM_reg/rGLMM_reg convention), and
  ## groupef.estimable preserves that same level order.
  estimable_idx <- which(groupef.estimable)
  popef.rank <- vapply(
    re_names,
    function(nm) {
      Wk <- W[[nm]][estimable_idx, , drop = FALSE]
      p  <- ncol(Wk)
      nrow(Wk) >= p && Matrix::rankMatrix(Wk, method = "qr")[1L] == p
    },
    logical(1L)
  )
  popef.deficient <- !popef.rank
  popef.rank_ok <- all(popef.rank)

  if (isTRUE(verbose)) {
    if (isTRUE(popef.rank_ok)) {
      message(sprintf(
        "check_identifiability: Level 2 -- all hyper-design matrices are full rank (%d estimable %s).",
        length(estimable_idx), group_name
      ))
    } else {
      message(sprintf(
        "check_identifiability: Level 2 -- rank-deficient hyper-design matrix(es): %s.",
        paste(names(popef.rank)[popef.deficient], collapse = ", ")
      ))
    }
  }

  ## Common effects (likelihood fixed effects): steps 2 and 3 of
  ## DESIGN_obsef_identifiability.md (rank part), on the estimable groups.
  common <- .lmebayes_commonef_identifiability(
    X_common  = X_common,
    D         = D,
    group     = group,
    estimable = groupef.estimable,
    weights   = weights
  )
  if (isTRUE(verbose) && length(common$commonef.names)) {
    message(sprintf(
      "check_identifiability: common effects (%s) -- %s.",
      paste(common$commonef.names, collapse = ", "),
      if (isTRUE(common$commonef.rank_ok)) "identified" else "NOT identified"
    ))
  }

  c(
    list(
      groupef.rank      = groupef.rank,
      groupef.estimable = groupef.estimable,
      groupef.glm_check = groupef.glm_check,
      popef.rank        = popef.rank,
      popef.deficient   = popef.deficient,
      popef.rank_ok     = popef.rank_ok,
      group_levels      = g_levs,
      group_name        = group_name
    ),
    common
  )
}

#' Identifiability of the common effects (Gaussian rank part)
#'
#' Steps 2 and 3 of \code{DESIGN_obsef_identifiability.md}, on the estimable
#' groups G* (step 1): (2) X_common restricted to G* has full column rank;
#' (3) the joint design \code{cbind(X, blockdiag(D_j))} has full column rank, checked
#' without forming it: with R_j = (I - P_{D_j}) X_j (sqrt(w)-scaled rows), the
#' joint rank is full exactly when the stacked R_j have rank p_common. The
#' stack is reduced group by group to small triangular factors and ranked
#' once (tall-skinny QR), never through sum R_j' R_j.
#' @return A list with \code{commonef.names}, \code{commonef.x_rank_ok}
#'   (step 2), \code{commonef.rank_ok} (step 3), \code{commonef.within_rank}
#'   (rank of R_j per estimable group; \code{NA} otherwise),
#'   \code{commonef.col_groups} (per column, the number of estimable groups
#'   in which it varies after removing the group effects), and on failure
#'   \code{commonef.null_dirs} (unidentified directions, one column each) and
#'   \code{commonef.absorbing_groups} (groups whose effects trade off against
#'   them). With no common effects every field is empty and the rank flags
#'   are \code{TRUE}.
#' @noRd
.lmebayes_commonef_identifiability <- function(X_common, D, group, estimable,
                                               weights = NULL,
                                               tol = sqrt(.Machine$double.eps)) {
  g_levs <- levels(group)
  empty <- list(
    commonef.names            = character(0),
    commonef.x_rank_ok        = TRUE,
    commonef.rank_ok          = TRUE,
    commonef.within_rank      = stats::setNames(rep(NA_integer_, length(g_levs)), g_levs),
    commonef.col_groups       = integer(0),
    commonef.null_dirs        = NULL,
    commonef.absorbing_groups = character(0)
  )
  if (is.null(X_common) || NCOL(X_common) == 0L) return(empty)

  X <- as.matrix(X_common)
  D <- as.matrix(D)
  n <- nrow(D)
  p <- ncol(X)
  q <- ncol(D)
  nms <- colnames(X)
  if (is.null(nms)) nms <- paste0("common", seq_len(p))
  w <- if (is.null(weights)) rep(1, n) else rep_len(as.numeric(weights), n)
  sw <- sqrt(pmax(w, 0))
  g_chr <- as.character(group)
  est_levs <- g_levs[as.logical(estimable)]
  rows_star <- which(g_chr %in% est_levs & w > 0)

  ## Ranks are judged against a fixed scale: the size of X itself on G*
  ## (sqrt(w)-scaled). A residual part R_j that is rounding noise must count
  ## as rank 0, which a tolerance relative to R_j's own largest singular value
  ## would not do.
  X_star <- X[rows_star, , drop = FALSE] * sw[rows_star]
  x_scale <- if (length(X_star)) max(svd(X_star, nu = 0L, nv = 0L)$d, 0) else 0
  rank_of <- function(M, scale = x_scale) {
    if (!length(M) || nrow(M) == 0L || scale <= 0) return(0L)
    s <- svd(M, nu = 0L, nv = 0L)$d
    sum(s > tol * scale * max(dim(M), 1L))
  }

  ## Step 2: X on the observations of G*.
  x_rank_ok <- rank_of(X_star) == p

  ## Step 3: per group, R_j = (I - P_{D_j}) X_j; reduce to its small R factor.
  within_rank <- empty$commonef.within_rank
  col_groups <- stats::setNames(integer(p), nms)
  R_stack <- matrix(0, 0L, p)
  Dj_list <- list()
  for (lev in est_levs) {
    rows <- which(g_chr == lev & w > 0)
    if (!length(rows)) next
    Dj <- D[rows, , drop = FALSE] * sw[rows]
    Xj <- X[rows, , drop = FALSE] * sw[rows]
    qd <- qr(Dj)
    Rj <- Xj - qr.fitted(qd, Xj)
    within_rank[[lev]] <- rank_of(Rj)
    col_groups <- col_groups +
      as.integer(sqrt(colSums(Rj^2)) > tol * x_scale * max(nrow(Rj), 1L))
    small <- if (nrow(Rj) > p) qr.R(qr(Rj))[seq_len(p), , drop = FALSE] else Rj
    R_stack <- rbind(R_stack, small)
    Dj_list[[lev]] <- list(qd = qd, Xj = Xj)
  }
  rank_R <- if (nrow(R_stack)) rank_of(R_stack) else 0L
  rank_ok <- isTRUE(x_rank_ok) && rank_R == p

  null_dirs <- NULL
  absorbing <- character(0)
  if (!rank_ok && nrow(R_stack) > 0L) {
    sv <- svd(R_stack, nu = 0L, nv = p)
    d <- c(sv$d, rep(0, p - length(sv$d)))
    small_dir <- d <= tol * x_scale * max(dim(R_stack))
    if (any(small_dir)) {
      null_dirs <- sv$v[, small_dir, drop = FALSE]
      dimnames(null_dirs) <- list(nms, paste0("dir", seq_len(ncol(null_dirs))))
      for (lev in names(Dj_list)) {
        piece <- Dj_list[[lev]]
        ## b_j = -(D_j' D_j)^{-1} D_j' X_j a: compare D_j b_j with X_j a's size.
        fj <- qr.fitted(piece$qd, piece$Xj %*% null_dirs)
        if (any(sqrt(colSums(fj^2)) > tol * x_scale * max(nrow(fj), 1L))) {
          absorbing <- c(absorbing, lev)
        }
      }
    }
  } else if (!rank_ok) {
    null_dirs <- diag(p)
    dimnames(null_dirs) <- list(nms, paste0("dir", seq_len(p)))
  }

  list(
    commonef.names            = nms,
    commonef.x_rank_ok        = x_rank_ok,
    commonef.rank_ok          = rank_ok,
    commonef.within_rank      = within_rank,
    commonef.col_groups       = col_groups,
    commonef.null_dirs        = null_dirs,
    commonef.absorbing_groups = absorbing
  )
}

#' Message for an unidentified common-effects design (step 2 or step 3).
#' @noRd
.lmebayes_commonef_identifiability_message <- function(design, where) {
  nms <- design$commonef.names
  if (!isTRUE(design$commonef.x_rank_ok)) {
    return(paste0(
      where, ": the common effects (", paste(nms, collapse = ", "),
      ") are collinear on the estimable groups (their columns do not have ",
      "full rank), so they are not identified."
    ))
  }
  nd <- design$commonef.null_dirs
  cols <- if (!is.null(nd)) {
    rownames(nd)[apply(abs(nd) > 1e-6, 1L, any)]
  } else nms
  ab <- design$commonef.absorbing_groups
  ab_txt <- if (length(ab)) {
    shown <- ab[seq_len(min(10L, length(ab)))]
    paste0(" They trade off against the group effects of ",
           paste(shown, collapse = ", "),
           if (length(ab) > 10L) sprintf(", ... (%d groups in all)", length(ab)) else "",
           ".")
  } else ""
  cg <- design$commonef.col_groups
  none_vary <- length(cg) && all(cg[intersect(cols, names(cg))] == 0L)
  what <- if (none_vary) {
    paste0(" do not vary within any group after removing the group effects, ",
           "so they are not identified separately from the group effects.")
  } else {
    dir_txt <- if (!is.null(nd)) {
      a <- nd[, 1L]
      a <- a[abs(a) > 1e-6]
      paste0(" (direction: ", gsub("+ -", "- ", paste(sprintf("%.3g %s", a, names(a)),
                                                  collapse = " + "), fixed = TRUE), ")")
    } else ""
    paste0(" are collinear within groups after removing the group effects",
           dir_txt, ", so they are not identified separately from each other ",
           "and the group effects.")
  }
  paste0(
    where, ": the common effect(s) ", paste(cols, collapse = ", "), what,
    ab_txt, " Give them a random slope, or drop them."
  )
}
