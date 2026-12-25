## residuals() and formula(summary()) for an rglmb() fit
## Dobson (1990), p. 93: randomized controlled trial (Poisson counts)
counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
outcome <- gl(3, 1, 9)
treatment <- gl(3, 3)

ps <- Prior_Setup(counts ~ outcome + treatment, family = poisson())

set.seed(333)
fit <- rglmb(
  n       = 1000,
  y       = ps$y,
  x       = as.matrix(ps$x),
  family  = poisson(),
  pfamily = dNormal(mu = ps$mu, Sigma = ps$Sigma)
)

## Deviance residuals: one row per draw, one column per observation
res <- residuals(fit)
dim(res)

## Posterior mean residual per observation, next to the classical glm values
glm.D93 <- glm(counts ~ outcome + treatment, family = poisson())
round(cbind(posterior_mean = colMeans(res),
            glm = residuals(glm.D93, type = "deviance")), 3)

## Model formula of the summary object (in terms of the stored y and x)
formula(summary(fit))
