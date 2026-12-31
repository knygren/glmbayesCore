## Common effects in the exact Gaussian samplers (round 2 of
## PLAN_likelihood_fixed_effects_gaussian.md). Model, for group j:
##   y_j = o_j + X_j alpha + D_j beta_j + e_j,  e_j ~ N(0, sigma_j^2 W_j^{-1}),
##   beta_j ~ N(mu_j(gamma), Psi),  gamma_k ~ N(mu_k, Sigma_k),
##   alpha ~ N(mu_alpha, Sigma_alpha).
## The checks compare the eliminated system against the joint precision of
## (gamma, alpha, beta_1..beta_J) built directly.

## A small problem: J = 4 groups, n_j = 5, two group effects (intercept and
## x, the intercept's mean moderated by a group-level covariate), two common
## effects, unequal weights and an offset.
ce_small <- function(seed = 1, sigma2 = 0.8, weights = TRUE, offset = TRUE) {
  set.seed(seed)
  J <- 4L; nj <- 5L; n <- J * nj
  g <- factor(rep(paste0("g", 1:J), each = nj))
  x <- stats::rnorm(n)
  z1 <- stats::rnorm(n)
  z2 <- stats::runif(n)
  a <- c(-1, 0.5, 1, 2)
  D <- cbind("(Intercept)" = 1, x = x)
  W <- list(
    "(Intercept)" = cbind("(Intercept)" = 1, a = a),
    x             = cbind("(Intercept)" = rep(1, J))
  )
  rownames(W[[1]]) <- rownames(W[[2]]) <- levels(g)
  X <- cbind(z1 = z1, z2 = z2)
  w <- if (weights) sample(1:3, n, replace = TRUE) else rep(1, n)
  o <- if (offset) 0.3 * x else rep(0, n)
  y <- o + 1 + 0.5 * x + 2 * z1 - z2 + stats::rnorm(n, sd = 0.7)
  design <- list(
    y = y, D = D, group = g, W = W, groupef.names = c("(Intercept)", "x"),
    group_name = "g", weights = w, offset = o, X_common = X
  )
  tau2 <- c("(Intercept)" = 0.6, x = 0.3)
  mpl <- list(
    group.Sigma = diag(tau2, 2, 2, names = TRUE),
    pop.prior_list = list(
      "(Intercept)" = list(mu = c(0.2, -0.1), Sigma = diag(c(4, 2)),
                           dispersion = tau2[[1]]),
      x = list(mu = 0.1, Sigma = matrix(3), dispersion = tau2[[2]])
    ),
    group.dispersion = sigma2,
    commonef.prior = list(mu = c(z1 = 0.5, z2 = -0.5),
                          Sigma = matrix(c(2, 0.3, 0.3, 1), 2,
                                         dimnames = list(c("z1", "z2"), c("z1", "z2"))))
  )
  dimnames(mpl$group.Sigma) <- list(names(tau2), names(tau2))
  list(design = design, mpl = mpl, J = J, n = n)
}

## Joint posterior of (gamma, alpha, beta) built directly.
ce_brute <- function(s) {
  d <- s$design; mpl <- s$mpl
  J <- s$J; re <- d$groupef.names; q <- length(re)
  gl <- levels(d$group)
  P_g <- sum(vapply(re, function(k) ncol(d$W[[k]]), integer(1)))
  pa <- ncol(d$X_common)
  Jq <- J * q
  dim <- P_g + pa + Jq
  ig <- seq_len(P_g); ia <- P_g + seq_len(pa); ib <- P_g + pa + seq_len(Jq)
  ## H: beta_(j,k) mean = W_k[j, ] gamma_k
  H <- matrix(0, Jq, P_g)
  off <- 0L
  for (kk in seq_len(q)) {
    k <- re[kk]; pk <- ncol(d$W[[k]])
    for (j in seq_len(J)) H[(j - 1L) * q + kk, off + seq_len(pk)] <- d$W[[k]][j, ]
    off <- off + pk
  }
  Bd <- matrix(0, s$n, Jq)
  for (j in seq_len(J)) {
    rows <- which(d$group == gl[j])
    Bd[rows, (j - 1L) * q + seq_len(q)] <- d$D[rows, ]
  }
  s2 <- rep_len(mpl$group.dispersion, J)[as.integer(d$group)]
  Lam <- d$weights / s2
  Aobs <- matrix(0, s$n, dim)
  Aobs[, ia] <- d$X_common
  Aobs[, ib] <- Bd
  Q <- crossprod(Aobs, Aobs * Lam)
  l <- as.vector(crossprod(Aobs, Lam * (d$y - d$offset)))
  Psi_inv <- kronecker(diag(J), solve(mpl$group.Sigma))
  G <- matrix(0, Jq, dim); G[, ig] <- -H; G[, ib] <- diag(Jq)
  Q <- Q + crossprod(G, Psi_inv %*% G)
  Pg <- as.matrix(Matrix::bdiag(lapply(re, function(k) solve(mpl$pop.prior_list[[k]]$Sigma))))
  mug <- unlist(lapply(re, function(k) mpl$pop.prior_list[[k]]$mu))
  Q[ig, ig] <- Q[ig, ig] + Pg
  l[ig] <- l[ig] + as.vector(Pg %*% mug)
  Pa <- solve(mpl$commonef.prior$Sigma)
  Q[ia, ia] <- Q[ia, ia] + Pa
  l[ia] <- l[ia] + as.vector(Pa %*% mpl$commonef.prior$mu)
  V <- solve(Q)
  m <- as.vector(V %*% l)
  list(mean = m, cov = V, ig = ig, ia = ia, ib = ib, Bd = Bd, H = H)
}

test_that("the eliminated system gives the exact joint posterior of (gamma, alpha, beta)", {
  for (sig in list(0.8, c(0.5, 0.8, 1.2, 0.9))) {
    s <- ce_small(sigma2 = sig)
    br <- ce_brute(s)
    pm <- lmerb_posterior_mean(s$design, s$mpl)
    cv <- lmerb_posterior_covariance(s$design, s$mpl)
    theta <- c(unlist(pm$fixef), pm$commonef)
    expect_equal(unname(theta), br$mean[c(br$ig, br$ia)], tolerance = 1e-10)
    expect_equal(names(pm$commonef), c("z1", "z2"))
    expect_equal(unname(as.vector(t(pm$b_mean))), br$mean[br$ib], tolerance = 1e-10)
    expect_equal(unname(cv), unname(br$cov[c(br$ig, br$ia), c(br$ig, br$ia)]),
                 tolerance = 1e-10)
    expect_identical(tail(rownames(cv), 2L), c(".commonef | z1", ".commonef | z2"))
  }
})

test_that("without common effects the system is the one used before", {
  s <- ce_small()
  d0 <- s$design; d0$X_common <- NULL
  m0 <- s$mpl; m0$commonef.prior <- NULL
  sys <- .lmerb_posterior_normal_system(d0, m0)
  expect_identical(sys$p_alpha, 0L)
  expect_identical(sys$P_theta, sys$P_total)
  expect_equal(dim(sys$M), c(sys$P_total, sys$P_total))
  ## a prior without the design (or the reverse) is an error
  expect_error(.lmerb_posterior_normal_system(d0, s$mpl), "no common effects")
  expect_error(.lmerb_posterior_normal_system(s$design, m0), "no prior for them")
})

test_that("iid draws match the exact mean and covariance of (gamma, alpha)", {
  s <- ce_small()
  br <- ce_brute(s)
  d <- s$design
  pf <- list(
    "(Intercept)" = dNormal(mu = s$mpl$pop.prior_list[[1]]$mu,
                            Sigma = s$mpl$pop.prior_list[[1]]$Sigma,
                            dispersion = 0.6),
    x = dNormal(mu = 0.1, Sigma = matrix(3), dispersion = 0.3),
    .commonef = dNormal(mu = s$mpl$commonef.prior$mu,
                        Sigma = s$mpl$commonef.prior$Sigma)
  )
  rownames(pf[[1]]$prior_list$mu) <- colnames(d$W[[1]])
  set.seed(42)
  g <- d$group
  fit <- rLMMNormal_reg_known_vcov(
    n = 20000, y = d$y, D = d$D, group = g, W = d$W, pfamily_list = pf,
    dispprior_list = list(dispersion = 0.8), offset = d$offset,
    weights = d$weights, X_common = d$X_common, progbar = FALSE
  )
  draws <- cbind(fit$popef[["(Intercept)"]], fit$popef$x, fit$commonef)
  ex_m <- br$mean[c(br$ig, br$ia)]
  ex_sd <- sqrt(diag(br$cov)[c(br$ig, br$ia)])
  ## Monte Carlo: |mean error| < 4.5 standard errors
  expect_true(all(abs(colMeans(draws) - ex_m) < 4.5 * ex_sd / sqrt(20000)))
  expect_equal(unname(stats::cov(draws)), unname(br$cov[c(br$ig, br$ia), c(br$ig, br$ia)]),
               tolerance = 0.05)
  expect_equal(unname(fit$commonef.mode), br$mean[br$ia], tolerance = 1e-10)
  expect_true(".commonef" %in% names(fit$pfamily_list))
  expect_identical(colnames(fit$commonef), c("z1", "z2"))

  ## the two-block route stops; a .commonef prior without X_common, or
  ## X_common without a prior, is an error
  expect_error(
    rLMMNormal_reg_known_vcov(
      n = 5, y = d$y, D = d$D, group = g, W = d$W, pfamily_list = pf,
      dispprior_list = list(dispersion = 0.8), X_common = d$X_common,
      sim_method = "TWO_BLOCK_GIBBS", progbar = FALSE),
    "not by the two-block Gibbs sampler", fixed = TRUE)
  expect_error(
    rLMMNormal_reg_known_vcov(
      n = 5, y = d$y, D = d$D, group = g, W = d$W, pfamily_list = pf,
      dispprior_list = list(dispersion = 0.8), progbar = FALSE),
    "has a '.commonef' element", fixed = TRUE)
  expect_error(
    rLMMNormal_reg_known_vcov(
      n = 5, y = d$y, D = d$D, group = g, W = d$W, pfamily_list = pf[1:2],
      dispprior_list = list(dispersion = 0.8), X_common = d$X_common,
      progbar = FALSE),
    "no '.commonef' element", fixed = TRUE)
})

test_that("pooled sigma^2: the log marginal equals the Gaussian density of y with everything else integrated out", {
  s <- ce_small()
  d <- s$design
  br <- ce_brute(s)
  pf <- list(
    "(Intercept)" = dNormal(mu = s$mpl$pop.prior_list[[1]]$mu,
                            Sigma = s$mpl$pop.prior_list[[1]]$Sigma, dispersion = 0.6),
    x = dNormal(mu = 0.1, Sigma = matrix(3), dispersion = 0.3)
  )
  rownames(pf[[1]]$prior_list$mu) <- colnames(d$W[[1]])
  pre <- .lmm_pooled_sigma2_prepare(d, pf, shape = 3, rate = 2,
                                    commonef_prior = s$mpl$commonef.prior)
  ## y - o ~ N(X mu_a + Bd H mu_g, s2 W^-1 + Bd (Psi_J + H Sg H') Bd' + X Sa X')
  mug <- unlist(lapply(d$groupef.names, function(k) s$mpl$pop.prior_list[[k]]$mu))
  Sg <- as.matrix(Matrix::bdiag(lapply(d$groupef.names, function(k) s$mpl$pop.prior_list[[k]]$Sigma)))
  Psi_J <- kronecker(diag(s$J), s$mpl$group.Sigma)
  Sb <- Psi_J + br$H %*% Sg %*% t(br$H)
  Sa <- s$mpl$commonef.prior$Sigma
  r <- (d$y - d$offset) - as.vector(d$X_common %*% s$mpl$commonef.prior$mu) -
    as.vector(br$Bd %*% (br$H %*% mug))
  brute <- function(s2) {
    C <- diag(s2 / d$weights) + br$Bd %*% Sb %*% t(br$Bd) + d$X_common %*% Sa %*% t(d$X_common)
    R <- chol(C)
    -sum(log(diag(R))) - 0.5 * sum(backsolve(R, r, transpose = TRUE)^2)
  }
  ll <- function(s2) .lmm_pooled_sigma2_log_lik(pre, s2)$log_lik
  for (pair in list(c(0.4, 0.9), c(0.6, 1.5))) {
    expect_equal(ll(pair[1]) - ll(pair[2]), brute(pair[1]) - brute(pair[2]),
                 tolerance = 1e-8)
  }
  ## the stacked phi1d form (what the sampler uses) agrees up to a constant
  pp <- .lmm_pooled_phi1d_prepare(pre)
  expect_equal(pp$p, s$J * 2L + 2L)
  psi <- log(1 / c(0.3, 0.5, 0.8, 1.2, 2))
  diffs <- vapply(psi, function(t) {
    pp$eval(t)$ell -
      (.lmm_pooled_sigma2_log_lik(pre, exp(-t))$log_lik +
         pre$shape * t - pre$rate * exp(t))
  }, numeric(1))
  expect_lt(diff(range(diffs)), 1e-6)
  ## minimum RSS over the joint design [blockdiag(D_j) | X_common]
  full <- cbind(br$Bd, d$X_common)
  fit <- stats::lm.wfit(full, d$y - d$offset, w = d$weights)
  expect_equal(pre$rss_min, sum(d$weights * fit$residuals^2), tolerance = 1e-10)
})

test_that("weights, offsets and the common-effects design behave as their definitions say", {
  s <- ce_small(weights = TRUE, offset = TRUE)
  d <- s$design
  ## precision weights at a fixed sigma^2 equal replicated rows
  rep_i <- rep(seq_along(d$y), d$weights)
  d_rep <- d
  d_rep$y <- d$y[rep_i]; d_rep$D <- d$D[rep_i, ]; d_rep$group <- d$group[rep_i]
  d_rep$X_common <- d$X_common[rep_i, ]; d_rep$offset <- d$offset[rep_i]
  d_rep$weights <- rep(1, length(rep_i))
  p1 <- lmerb_posterior_mean(d, s$mpl)
  p2 <- lmerb_posterior_mean(d_rep, s$mpl)
  expect_equal(p1$commonef, p2$commonef, tolerance = 1e-10)
  expect_equal(p1$fixef, p2$fixef, tolerance = 1e-10)
  ## an offset equals a shifted response
  d_sh <- d; d_sh$y <- d$y - d$offset; d_sh$offset <- rep(0, length(d$y))
  expect_equal(lmerb_posterior_mean(d_sh, s$mpl)$commonef, p1$commonef, tolerance = 1e-10)
  ## a column held at a value by a tight prior equals that column in the offset
  m_t <- s$mpl
  m_t$commonef.prior$mu[["z2"]] <- -0.7
  m_t$commonef.prior$Sigma <- diag(c(2, 1e-12))
  dimnames(m_t$commonef.prior$Sigma) <- list(c("z1", "z2"), c("z1", "z2"))
  d_o <- d
  d_o$X_common <- d$X_common[, "z1", drop = FALSE]
  d_o$offset <- d$offset - 0.7 * d$X_common[, "z2"]
  m_o <- s$mpl
  m_o$commonef.prior <- list(mu = c(z1 = 0.5), Sigma = matrix(2, dimnames = list("z1", "z1")))
  expect_equal(lmerb_posterior_mean(d, m_t)$commonef[["z1"]],
               lmerb_posterior_mean(d_o, m_o)$commonef[["z1"]], tolerance = 1e-8)
  ## pooled sigma^2 under frequency weights: same log marginal (up to a
  ## constant) as the replicated rows
  pf <- list(
    "(Intercept)" = dNormal(mu = s$mpl$pop.prior_list[[1]]$mu,
                            Sigma = s$mpl$pop.prior_list[[1]]$Sigma, dispersion = 0.6),
    x = dNormal(mu = 0.1, Sigma = matrix(3), dispersion = 0.3)
  )
  rownames(pf[[1]]$prior_list$mu) <- colnames(d$W[[1]])
  d$weight_type <- "frequency"
  pre_f <- .lmm_pooled_sigma2_prepare(d, pf, 3, 2, commonef_prior = s$mpl$commonef.prior)
  pre_r <- .lmm_pooled_sigma2_prepare(d_rep, pf, 3, 2, commonef_prior = s$mpl$commonef.prior)
  dl <- function(pre) .lmm_pooled_sigma2_log_lik(pre, 0.5)$log_lik -
    .lmm_pooled_sigma2_log_lik(pre, 1.1)$log_lik
  expect_equal(dl(pre_f), dl(pre_r), tolerance = 1e-8)
})

test_that("rlmerb(): sleepstudy with Days as a common effect", {
  dat <- lme4::sleepstudy
  f <- Reaction ~ Days + (1 | Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  ref <- lme4::lmer(f, data = dat, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(ref))
  tau2 <- vc$vcov[vc$grp == "Subject"]
  s2 <- stats::sigma(ref)^2
  ## flat priors, variance components at lmer's: the posterior mean of
  ## (gamma, alpha) is the GLS estimate, i.e. lmer's fixef()
  pf <- list(
    "(Intercept)" = dNormal(mu = 0, Sigma = matrix(1e10), dispersion = tau2),
    .commonef     = dNormal(mu = 0, Sigma = matrix(1e10))
  )
  pt <- rlmerb(design = d, pfamily_list = pf, dispprior_list = list(dispersion = s2),
               simulate = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_equal(unname(pt$commonef.mode), unname(lme4::fixef(ref)["Days"]), tolerance = 1e-6)
  expect_equal(unname(pt$popef.mode[["(Intercept)"]]),
               unname(lme4::fixef(ref)["(Intercept)"]), tolerance = 1e-6)

  ## with the Prior_Setup_GLMM() priors: both exact routes run and agree
  ps <- suppressMessages(Prior_Setup_GLMM(f, data = dat))
  pf2 <- pfamily_list(ps)
  set.seed(7)
  fit <- rlmerb(n = 500, design = d, pfamily_list = pf2,
                dispprior_list = list(dispersion = ps$group.dispersion),
                progbar = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_equal(dim(fit$commonef), c(500L, 1L))
  expect_equal(names(fit$commonef.means), "Days")
  m <- ps$group.ing_prior
  pooled <- dGamma(shape = m$shape, rate = m$rate,
                   beta = matrix(0, 1, 1, dimnames = list("(Intercept)", NULL)),
                   Inv_Dispersion = TRUE, disp_lower = m$disp_lower,
                   disp_upper = m$disp_upper)
  fit_g <- rlmerb(n = 500, design = d, pfamily_list = pf2, dispprior_list = pooled,
                  progbar = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_equal(dim(fit_g$commonef), c(500L, 1L))
  expect_lt(abs(fit_g$commonef.means[["Days"]] - fit$commonef.means[["Days"]]), 0.3)
  sm <- summary(fit_g)
  expect_equal(rownames(sm$commonef$coefficients), "Days")
  expect_output(print(sm), "Common effects (same for every group)", fixed = TRUE)
  expect_output(print(fit), "Simulated Common Effects", fixed = TRUE)

  ## two-block route and rglmerb() stop
  expect_error(
    rlmerb(n = 5, design = d, pfamily_list = pf2,
           dispprior_list = list(dispersion = ps$group.dispersion),
           sim_method = "TWO_BLOCK_GIBBS", progbar = FALSE, verbose = FALSE),
    "not by the two-block Gibbs sampler", fixed = TRUE)
  ## a pfamily_list without .commonef is refused
  expect_error(
    rlmerb(n = 5, design = d, pfamily_list = pf2["(Intercept)"],
           dispprior_list = list(dispersion = ps$group.dispersion),
           progbar = FALSE, verbose = FALSE),
    "no '.commonef' element", fixed = TRUE)
})

test_that("no random intercept: the intercept as a common effect", {
  dat <- lme4::sleepstudy
  f <- Reaction ~ Days + (0 + Days | Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  ref <- lme4::lmer(f, data = dat, REML = TRUE)
  vc <- as.data.frame(lme4::VarCorr(ref))
  pf <- list(
    Days      = dNormal(mu = 0, Sigma = matrix(1e10),
                        dispersion = vc$vcov[vc$grp == "Subject"]),
    .commonef = dNormal(mu = 0, Sigma = matrix(1e10))
  )
  pt <- rlmerb(design = d, pfamily_list = pf,
               dispprior_list = list(dispersion = stats::sigma(ref)^2),
               simulate = FALSE, verbose = FALSE, print_icm_table = FALSE)
  expect_equal(unname(pt$commonef.mode), unname(lme4::fixef(ref)["(Intercept)"]),
               tolerance = 1e-6)
  expect_equal(unname(pt$popef.mode$Days), unname(lme4::fixef(ref)["Days"]),
               tolerance = 1e-6)
})

test_that("rglmerb(family = gaussian()) matches rlmerb(), and combining pools the draws", {
  dat <- lme4::sleepstudy
  f <- Reaction ~ Days + (1 | Subject)
  d <- suppressMessages(model_setup(f, data = dat))
  ps <- suppressMessages(Prior_Setup_GLMM(f, data = dat))
  pf <- pfamily_list(ps)
  disp <- list(dispersion = ps$group.dispersion)

  pt_l <- rlmerb(design = d, pfamily_list = pf, dispprior_list = disp,
                 simulate = FALSE, verbose = FALSE, print_icm_table = FALSE)
  pt_g <- suppressMessages(rglmerb(design = d, pfamily_list = pf,
                                   family = stats::gaussian(),
                                   dispprior_list = disp, simulate = FALSE,
                                   verbose = FALSE))
  expect_equal(pt_g$commonef.mode, pt_l$commonef.mode, tolerance = 1e-10)
  expect_null(pt_g[["commonef"]])

  set.seed(21)
  fl <- rlmerb(n = 300, design = d, pfamily_list = pf, dispprior_list = disp,
               progbar = FALSE, verbose = FALSE, print_icm_table = FALSE)
  set.seed(21)
  fg <- suppressMessages(rglmerb(n = 300, design = d, pfamily_list = pf,
                                 family = stats::gaussian(), dispprior_list = disp,
                                 progbar = FALSE, verbose = FALSE))
  expect_equal(fg[["commonef"]], fl[["commonef"]])
  expect_equal(fg$commonef.means, fl$commonef.means)
  expect_equal(fg$commonef.mode, fl$commonef.mode, tolerance = 1e-10)

  set.seed(22)
  fg2 <- suppressMessages(rglmerb(n = 200, design = d, pfamily_list = pf,
                                  family = stats::gaussian(), dispprior_list = disp,
                                  progbar = FALSE, verbose = FALSE))
  cb <- rglmerb_combine(fg, fg2)
  expect_equal(dim(cb[["commonef"]]), c(500L, 1L))
  expect_equal(cb[["commonef"]], rbind(fg[["commonef"]], fg2[["commonef"]]))
  expect_equal(cb$commonef.means, colMeans(rbind(fg[["commonef"]], fg2[["commonef"]])))
})
