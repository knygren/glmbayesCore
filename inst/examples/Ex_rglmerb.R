## rglmerb() - matrix-level Poisson GLMM sampler on bayesrules::airbnb_small
##
## Same data and model as ?glmerb (lmebayes): review counts with a
## neighborhood random intercept and rating_c random slope; walkability
## (walk_c, constant within neighborhood) predicts the neighborhood intercepts.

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

  ## Point estimate only: ICM posterior mode, no sampling.
  pt <- rglmerb(
    design       = design,
    pfamily_list = pfamily_list(ps),
    family       = poisson(),
    simulate     = FALSE,
    verbose      = FALSE
  )
  pt$popef.mode

  \donttest{
  ## Draws: a certified ridge plan sets the number of Gibbs sweeps per chain,
  ## then each stored draw is the last state of an independent chain.
  set.seed(1)
  fit <- rglmerb(
    n            = 100L,
    design       = design,
    pfamily_list = pfamily_list(ps),
    family       = poisson()
  )
  print(fit)
  summary(fit)
  print_groupef(fit, draws = 1:5, groups = 1:3)
  }
}
