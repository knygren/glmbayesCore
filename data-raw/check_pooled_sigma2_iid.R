## Numerical check for pooled dGamma() residual dispersion.
##
## Uses the sleepstudy model from inst/examples/Ex_rlmerb.R, with priors
## from Prior_Setup_GLMM(), pfamily_list(), and dGamma(). Compares the
## pooled fit with the classical lmer estimates and with the same model
## fit at fixed residual dispersion.
##
## Not run by R CMD check.
##
##   Rscript data-raw/check_pooled_sigma2_iid.R

pkg_root <- if (file.exists("DESCRIPTION")) "." else "C:/Rpackages/glmbayesCore"
if (requireNamespace("devtools", quietly = TRUE)) {
  devtools::load_all(pkg_root, quiet = TRUE)
} else {
  library(glmbayesCore)
}

fail <- function(...) stop(paste0(...), call. = FALSE)

pooled_dgamma <- function(ps) {
  m <- ps$group.ing_prior
  dGamma(
    shape = m$shape,
    rate = m$rate,
    beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
    Inv_Dispersion = TRUE,
    max_disp_perc = m$max_disp_perc,
    disp_lower = m$disp_lower,
    disp_upper = m$disp_upper
  )
}

## Explicit log N(m, sigma^2 I + K) from the calibrated dNormal() priors.
## Components are independent, matching the uncorrelated random-effect model.
mvn_logdens <- function(design, pfamily_list, sigma2) {
  y <- design$y
  D <- design$D
  re_names <- design$groupef.names
  group_levels <- levels(design$group)
  J <- length(group_levels)
  p_re <- length(re_names)
  n <- length(y)

  Z <- matrix(0, n, J * p_re)
  g_chr <- as.character(design$group)
  for (jj in seq_len(J)) {
    obs <- which(g_chr == group_levels[jj])
    cols <- (jj - 1L) * p_re + seq_len(p_re)
    Z[obs, cols] <- D[obs, , drop = FALSE]
  }

  beta_mu <- numeric(J * p_re)
  Cov_beta <- matrix(0, J * p_re, J * p_re)
  for (kk in seq_len(p_re)) {
    k <- re_names[kk]
    Wk <- as.matrix(design$W[[k]])
    if (!is.null(rownames(Wk))) Wk <- Wk[group_levels, , drop = FALSE]
    mu_k <- as.numeric(pfamily_list[[k]]$prior_list$mu)
    Sig_k <- as.matrix(pfamily_list[[k]]$prior_list$Sigma)
    tau2 <- as.numeric(pfamily_list[[k]]$prior_list$dispersion)
    idx <- (seq_len(J) - 1L) * p_re + kk
    beta_mu[idx] <- as.numeric(Wk %*% mu_k)
    Cov_beta[idx, idx] <- Wk %*% Sig_k %*% t(Wk) + diag(tau2, J)
  }

  m <- as.vector(Z %*% beta_mu)
  V <- diag(sigma2, n) + Z %*% Cov_beta %*% t(Z)
  R <- chol(V)
  quad <- sum(backsolve(R, y - m, transpose = TRUE)^2)
  logdet <- 2 * sum(log(diag(R)))
  -0.5 * n * log(2 * pi) - 0.5 * logdet - 0.5 * quad
}

popef_intercept <- function(fit, component) {
  fit$popef[[component]][, "(Intercept)"]
}

## Same data, formula, and prior setup as inst/examples/Ex_rlmerb.R
data(sleepstudy, package = "lme4")
dat <- sleepstudy
dat$Days_c <- dat$Days - mean(dat$Days)
form <- Reaction ~ Days_c + (1 + Days_c || Subject)

design <- model_setup(form, data = dat)
ps <- Prior_Setup_GLMM(form, data = dat, pop.pwt = 0.01)
pf <- pfamily_list(ps)
disp_pf <- pooled_dgamma(ps)

pre <- .lmm_pooled_sigma2_prepare(
  design, pf, ps$group.ing_prior$shape, ps$group.ing_prior$rate
)
sigma2_grid <- as.numeric(ps$group.dispersion) * c(0.5, 1, 1.5, 2)
dens_diff <- vapply(sigma2_grid, function(s2) {
  .lmm_pooled_sigma2_log_lik(pre, s2)$log_lik - mvn_logdens(design, pf, s2)
}, numeric(1L))
cat("marginal max abs diff:", max(abs(dens_diff)), "\n")
if (max(abs(dens_diff)) > 1e-6) {
  fail("pooled marginal log-density disagrees with the explicit MVN density")
}

set.seed(1)
n_draw <- 200L
fit <- rlmerb(
  n = n_draw,
  design = design,
  pfamily_list = pf,
  dispprior_list = disp_pf,
  progbar = FALSE,
  verbose = FALSE,
  print_icm_table = FALSE
)
fit_fixed <- rlmerb(
  n = n_draw,
  design = design,
  pfamily_list = pf,
  dispprior_list = list(dispersion = ps$group.dispersion),
  progbar = FALSE,
  verbose = FALSE,
  print_icm_table = FALSE
)

if (!identical(fit$convergence_info$method, "exact_iid")) {
  fail("pooled fit method is ", fit$convergence_info$method)
}
if (!identical(fit$convergence_info$draw_engine, "lmm_pooled_sigma2_iid")) {
  fail("pooled fit engine is ", fit$convergence_info$draw_engine)
}
if (!identical(as.integer(fit$m_convergence), 1L)) {
  fail("pooled fit m_convergence is ", fit$m_convergence)
}
if (!is.null(fit$pilot)) fail("pooled fit ran a pilot")
if (!is.numeric(fit$group.dispersion) || length(fit$group.dispersion) != n_draw) {
  fail("group.dispersion is not a length-n vector")
}
if (any(!is.finite(fit$group.dispersion)) || any(fit$group.dispersion <= 0)) {
  fail("group.dispersion draws are not positive and finite")
}
win <- disp_pf$prior_list
if (any(fit$group.dispersion == win$disp_lower | fit$group.dispersion == win$disp_upper)) {
  fail("pooled draws landed on the stored truncation bounds")
}

lmer_fixef <- lme4::fixef(design$lmer)
lmer_sigma2 <- stats::sigma(design$lmer)^2
pooled_fixef <- c(
  `(Intercept)` = mean(popef_intercept(fit, "(Intercept)")),
  Days_c = mean(popef_intercept(fit, "Days_c"))
)
fixed_fixef <- c(
  `(Intercept)` = mean(popef_intercept(fit_fixed, "(Intercept)")),
  Days_c = mean(popef_intercept(fit_fixed, "Days_c"))
)

cat("sigma2  pooled:", mean(fit$group.dispersion),
    " lmer:", lmer_sigma2,
    " setup:", as.numeric(ps$group.dispersion), "\n")
cat("fixef pooled:", paste(round(pooled_fixef, 3), collapse = ", "), "\n")
cat("fixef fixed: ", paste(round(fixed_fixef, 3), collapse = ", "), "\n")
cat("fixef lmer:  ", paste(round(lmer_fixef, 3), collapse = ", "), "\n")

if (abs(mean(fit$group.dispersion) - lmer_sigma2) > 0.25 * lmer_sigma2) {
  fail("pooled sigma2 mean is far from the classical lmer residual variance")
}
if (max(abs(pooled_fixef - lmer_fixef)) > 5) {
  fail("pooled coefficient means are far from the classical lmer estimates")
}
if (max(abs(pooled_fixef - fixed_fixef)) > 3) {
  fail("pooled coefficient means are far from the fixed-dispersion fit")
}

## Per-group residual dispersion stays on the sweep sampler.
## Same sleepstudy model, with the per-group setup used in the prior tests.
ps_group <- Prior_Setup_GLMM(
  form,
  data = dat,
  pop.pwt = 0.01,
  dispformula = ~Subject,
  group.alpha_target = NULL
)
fit_g <- rlmerb(
  n = 4L,
  design = design,
  pfamily_list = pfamily_list(ps_group),
  dispprior_list = dGamma_list(ps_group),
  progbar = FALSE,
  verbose = FALSE,
  print_icm_table = FALSE
)
if (identical(fit_g$convergence_info$draw_engine, "lmm_pooled_sigma2_iid")) {
  fail("per-group dispersion was sent to the pooled iid engine")
}
if (!is.matrix(fit_g$group.dispersion)) {
  fail("per-group fit did not return a dispersion matrix")
}
cat(
  "per-group engine:", fit_g$convergence_info$draw_engine,
  " m_convergence:", fit_g$m_convergence, "\n"
)
cat("pooled iid check passed\n")
