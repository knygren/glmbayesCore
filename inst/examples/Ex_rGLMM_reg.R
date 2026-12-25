## rGLMM_reg_known_vcov() - matrix-level engine behind rglmerb()
##
## Same data and model as ?rglmerb (and lmebayes ?glmerb): Poisson review
## counts on bayesrules::airbnb_small with a neighborhood random intercept and
## rating_c random slope; walk_c predicts the neighborhood intercepts.  Here
## the matrices from model_setup() are passed to the engine directly.

if (requireNamespace("bayesrules", quietly = TRUE)) {

  data(airbnb_small, package = "bayesrules")
  dat <- airbnb_small
  dat$rating_c <- dat$rating - mean(dat$rating, na.rm = TRUE)
  dat$walk_c   <- dat$walk_score - mean(dat$walk_score, na.rm = TRUE)
  dat <- dat[complete.cases(dat[, c("reviews", "rating_c", "walk_c",
                                    "neighborhood")]), ]
  dat$neighborhood <- droplevels(factor(dat$neighborhood))

  form <- reviews ~ walk_c + rating_c + (1 + rating_c || neighborhood)

  design <- model_setup(form, data = dat, family = poisson())
  ps     <- Prior_Setup_GLMM(form, data = dat, family = poisson(),
                             pop.pwt = 0.01)

  ## Engine inputs: y, the group-level design D (one column per random-effect
  ## coefficient), the grouping factor, and one level-2 design W per column
  ## of D.  design$group carries attr(*, "group_name").
  dim(design$D)
  nlevels(design$group)
  lapply(design$W, colnames)

  \donttest{
  ## Poisson has no observation dispersion, so dispprior_list is empty.
  ## rglmerb() turns on the Monte Carlo sweep certificate (gradient and
  ## Newton steps); the engine's defaults leave it off, so set it here.
  set.seed(1)
  fit <- rGLMM_reg_known_vcov(
    n              = 100L,
    y              = design$y,
    D              = design$D,
    group          = design$group,
    W              = design$W,
    pfamily_list   = pfamily_list(ps),
    dispprior_list = list(),
    family         = poisson(),
    gradient       = TRUE,
    newton         = TRUE,
    verbose        = TRUE
  )

  ## Route tag, certified sweeps per chain, then the first few draws for the
  ## first few groups.
  fit$convergence_info$draw_engine
  fit$m_convergence
  print_groupef(fit, draws = 1:5, groups = 1:3)
  }
}
