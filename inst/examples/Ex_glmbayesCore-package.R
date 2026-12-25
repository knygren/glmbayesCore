## Dobson (1990), p. 93: randomized controlled trial (Poisson counts)
counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
outcome <- gl(3, 1, 9)
treatment <- gl(3, 3)
print(d.AD <- data.frame(treatment, outcome, counts))

## Classical glm
glm.D93 <- glm(counts ~ outcome + treatment, family = poisson())

## Bayesian fit with the matrix-level sampler rglmb() (the formula interface
## glmb() is in the glmbayes package).
## Step 1: prior calibrated by Prior_Setup() at its defaults
ps <- Prior_Setup(counts ~ outcome + treatment, family = poisson())

## Step 2: iid posterior draws
set.seed(333)
fit <- rglmb(
  n       = 1000,
  y       = ps$y,
  x       = as.matrix(ps$x),
  family  = poisson(),
  pfamily = dNormal(mu = ps$mu, Sigma = ps$Sigma)
)
summary(fit)

## Posterior means next to the classical estimates
cbind(glm = coef(glm.D93), posterior_mean = colMeans(fit$coefficients))
