## compute_gaussian_prior(): the Gaussian calibration behind Prior_Setup()
## Dobson (1990), p. 9: plant weight data
ctl <- c(4.17, 5.58, 5.18, 6.11, 4.50, 4.61, 5.17, 4.53, 5.33, 5.14)
trt <- c(4.81, 4.17, 4.41, 3.59, 5.87, 3.83, 6.03, 4.89, 4.32, 4.69)
group  <- gl(2, 10, 20, labels = c("Ctl", "Trt"))
weight <- c(ctl, trt)

## Prior_Setup() at its defaults (prior weight pwt = 0.01)
ps <- Prior_Setup(weight ~ group, family = gaussian())

## Rebuild its Gaussian calibration from the same inputs: the design, the
## least-squares coefficients, the prior mean, the dispersion-free prior
## covariance Sigma_0, and the effective sample sizes stored by Prior_Setup().
X    <- as.matrix(ps$x)
Y    <- ps$y
bhat <- coef(lm(weight ~ group))

cal <- compute_gaussian_prior(
  X           = X,
  Y           = Y,
  weights     = rep(1, length(Y)),
  offset      = rep(0, length(Y)),
  n_effective = ps$PriorSettings$n_effective,
  bhat        = bhat,
  mu          = ps$mu,
  Sigma_0     = ps$Sigma_0,
  n_prior     = ps$PriorSettings$n_prior
)

## Same dispersion and Gamma hyperparameters as Prior_Setup()
fields <- c("dispersion", "shape", "shape_ING", "rate", "rate_gamma")
get1 <- function(x, f) if (is.null(x[[f]])) NA_real_ else as.numeric(x[[f]])[1L]
cbind(compute_gaussian_prior = sapply(fields, get1, x = cal),
      Prior_Setup            = sapply(fields, get1, x = ps))
all.equal(unname(cal$Sigma), unname(ps$Sigma))

## Used directly, it calibrates other prior weights: an effective prior
## sample size of 10 (half the 20 observations) instead of the default
cal10 <- compute_gaussian_prior(
  X = X, Y = Y, weights = rep(1, length(Y)), offset = rep(0, length(Y)),
  n_effective = ps$PriorSettings$n_effective, bhat = bhat,
  mu = ps$mu, Sigma_0 = ps$Sigma_0, n_prior = 10
)
c(shape = cal10$shape, rate = cal10$rate, dispersion = cal10$dispersion)
