## Stage 3: known-variance GLMM engine.
## Run from the package root:
##   Rscript tests/cursor_tests/check-known-vcov-engine.R
##
## Draw equality against a seed is not checked. The C++ samplers do not
## use R seeds.

pkgload::load_all(".", compile = FALSE, quiet = TRUE)

set.seed(1)
J <- 6L
n_per <- 4L
dat <- data.frame(
  group = factor(rep(paste0("g", seq_len(J)), each = n_per))
)
b0 <- stats::setNames(stats::rnorm(J, sd = 0.3), levels(dat$group))
dat$y <- stats::rpois(nrow(dat), lambda = exp(1.2 + b0[as.character(dat$group)]))

design <- model_setup(y ~ (1 | group), data = dat, family = poisson())
re_names <- design$groupef.names
pf_known <- stats::setNames(
  list(dNormal(mu = 0, Sigma = matrix(1, 1, 1), dispersion = 1)),
  re_names
)

fit <- rGLMM_reg_known_vcov(
  n = 4L,
  y = design$y,
  D = design$D,
  group = design$group,
  W = design$W,
  pfamily_list = pf_known,
  dispprior_list = list(),
  family = poisson(),
  progbar = FALSE,
  verbose = FALSE
)

stopifnot(inherits(fit, "rGLMM_reg_known_vcov"))
stopifnot(!is.null(fit$groupef), !is.null(fit$popef))
stopifnot(all(is.finite(unlist(fit$popef))))
stopifnot(identical(fit$convergence_info$draw_engine, "rGLMM_sweep_cpp"))

pf_est <- pf_known
pf_est[[re_names[[1L]]]] <- dIndependent_Normal_Gamma(
  mu = 0,
  Sigma = matrix(1, 1, 1),
  shape = 3,
  rate = 2,
  disp_lower = 0.2,
  disp_upper = 1 / stats::qgamma(0.01, shape = 3, rate = 2)
)
rejected <- tryCatch(
  rGLMM_reg_known_vcov(
    n = 2L,
    y = design$y,
    D = design$D,
    group = design$group,
    W = design$W,
    pfamily_list = pf_est,
    dispprior_list = list(),
    family = poisson(),
    progbar = FALSE,
    verbose = FALSE
  ),
  error = function(e) e
)
stopifnot(inherits(rejected, "error"))
stopifnot(grepl("are not supported yet", conditionMessage(rejected), fixed = TRUE))

cat("known-variance Poisson fit returned draws; estimated variance was rejected\n")
