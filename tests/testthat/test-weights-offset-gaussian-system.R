## Weights and offset in the exact Gaussian system (.lmerb_posterior_normal_system),
## which backs lmerb_posterior_mean(), rlmerb(simulate = FALSE) and the exact
## iid sampler. Checked against exact identities for Gaussian data:
##   - integer weight w_i  ==  observation i repeated w_i times;
##   - offset o with response y  ==  response y - o with no offset.
## Priors come from Prior_Setup_GLMM() at its defaults on the unweighted data
## and are shared by both sides of each comparison.

## The prior the samplers use: group-effect covariance diag(tau^2_k) from the
## components' own dispersions, as rlmerb() / rLMMNormal_joint_iid() build it
## from pfamily_list(ps). (ps$group.Sigma holds the classical reference-fit
## Psi, a diagnostic; for Gaussian models pop.prior_list[[k]]$dispersion is
## the recalibrated tau^2_k, so the two differ.)
sys_mpl <- function(ps) {
  tau2 <- vapply(ps$pop.prior_list, function(pl) as.numeric(pl$dispersion),
                 numeric(1))
  G <- diag(tau2, nrow = length(tau2))
  dimnames(G) <- list(names(tau2), names(tau2))
  list(group.Sigma      = G,
       pop.prior_list   = ps$pop.prior_list,
       group.dispersion = ps$group.dispersion)
}

sys_setup <- function() {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  ps   <- suppressMessages(Prior_Setup_GLMM(form, data = dat))
  list(dat = dat, form = form, mpl = sys_mpl(ps))
}

expect_same_posterior <- function(a, b, tol = 1e-8) {
  expect_equal(unlist(a$fixef), unlist(b$fixef), tolerance = tol)
  expect_equal(a$b_mean, b$b_mean, tolerance = tol)
}

test_that("integer weights equal replicated observations (posterior mean)", {
  s <- sys_setup()
  set.seed(3)
  w <- sample(1:3, nrow(s$dat), replace = TRUE)

  d_w   <- suppressMessages(model_setup(s$form, data = s$dat, weights = w))
  d_rep <- suppressMessages(model_setup(s$form, data = s$dat[rep(seq_len(nrow(s$dat)), w), ]))

  pm_w   <- lmerb_posterior_mean(d_w,   s$mpl)
  pm_rep <- lmerb_posterior_mean(d_rep, s$mpl)
  expect_same_posterior(pm_w, pm_rep)

  ## and the weights do change the answer
  d_1  <- suppressMessages(model_setup(s$form, data = s$dat))
  pm_1 <- lmerb_posterior_mean(d_1, s$mpl)
  expect_false(isTRUE(all.equal(unlist(pm_w$fixef), unlist(pm_1$fixef))))
})

test_that("an offset equals shifting the response (posterior mean)", {
  s <- sys_setup()
  o <- 10 + 3 * s$dat$Days
  d_o <- suppressMessages(model_setup(s$form, data = s$dat, offset = o))

  dat2 <- s$dat
  dat2$Reaction <- dat2$Reaction - o
  d_sh <- suppressMessages(model_setup(s$form, data = dat2))

  expect_same_posterior(lmerb_posterior_mean(d_o, s$mpl),
                        lmerb_posterior_mean(d_sh, s$mpl))
})

test_that("the exact iid sampler centres on the weighted, offset posterior", {
  s <- sys_setup()
  set.seed(4)
  w <- sample(1:3, nrow(s$dat), replace = TRUE)
  o <- 5 * s$dat$Days
  d <- suppressMessages(model_setup(s$form, data = s$dat, weights = w, offset = o))
  grp <- d$group
  attr(grp, "group_name") <- d$group_name
  pf <- pfamily_list(suppressMessages(Prior_Setup_GLMM(s$form, data = s$dat)))

  fit <- rLMMNormal_joint_iid(
    n = 5, y = d$y, x = d$D, group = grp, x_hyper = d$W,
    prior_list_block1 = list(dispersion = s$mpl$group.dispersion, ddef = FALSE),
    pfamily_list = pf, progbar = FALSE, offset = o, weights = w
  )
  pm <- lmerb_posterior_mean(d, s$mpl)
  expect_equal(unlist(fit$fixef_mean), unlist(pm$fixef), tolerance = 1e-8)
  expect_equal(unname(fit$b_mean), unname(pm$b_mean), tolerance = 1e-8)
})

test_that("Gaussian ICM uses weights and offset like the exact solve", {
  s <- sys_setup()
  set.seed(5)
  w <- sample(1:3, nrow(s$dat), replace = TRUE)
  o <- 5 * s$dat$Days
  d <- suppressMessages(model_setup(s$form, data = s$dat, weights = w, offset = o))
  icm <- glmerb_posterior_mode(d, family = gaussian(),
                               measurement_prior_list = s$mpl)
  pm  <- lmerb_posterior_mean(d, s$mpl)
  expect_equal(unlist(icm$fixef), unlist(pm$fixef), tolerance = 1e-4)
})

test_that("check_identifiability(): a group with too few rows, and binomial proportions", {
  dat  <- lme4::sleepstudy
  form <- Reaction ~ Days + (Days || Subject)
  ## One subject keeps a single row: too few for (1 + Days). Rows are left
  ## out with 'subset' (zero weights now stop; see test-weights-positive.R).
  r308 <- which(dat$Subject == "308")
  keep <- !(seq_len(nrow(dat)) %in% r308[-1])
  d <- suppressMessages(do.call(model_setup, list(form, data = dat, subset = keep)))
  expect_false(d$groupef.rank[["308"]])
  expect_true(all(d$groupef.rank[names(d$groupef.rank) != "308"]))
  w <- rep(1, nrow(dat))
  w[r308[-1]] <- 0
  expect_error(suppressMessages(model_setup(form, data = dat, weights = w)),
               "finite and positive")

  ## Equal proportions strictly inside (0, 1) are estimable; all-zero or
  ## all-one responses are not.
  expect_null(.lmebayes_glm_estimable_precheck("binomial", c(0.3, 0.3), 2L, 1L))
  expect_type(.lmebayes_glm_estimable_precheck("binomial", c(0, 0), 2L, 1L),
              "character")
  expect_type(.lmebayes_glm_estimable_precheck("binomial", c(1, 1), 2L, 1L),
              "character")
})
