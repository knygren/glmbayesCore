## Draws from the prior stored in a pfamily object (prior_list)

## Poisson model, dNormal() prior calibrated by Prior_Setup()
## Dobson (1990), p. 93: randomized controlled trial
counts <- c(18, 17, 15, 20, 10, 20, 25, 13, 12)
outcome <- gl(3, 1, 9)
treatment <- gl(3, 3)
ps <- Prior_Setup(counts ~ outcome + treatment, family = poisson())

pf <- dNormal(mu = ps$mu, Sigma = ps$Sigma)
set.seed(1)
draws <- rNormal_prior(1000, pf$prior_list)
head(draws)
round(cbind(prior_mean = as.vector(ps$mu), draws_mean = colMeans(draws)), 3)

## Each pfamily stores its prior simulator as pfun
head(pf$pfun(5, pf$prior_list))

## Gaussian model: the three priors for coefficients and dispersion
## Dobson (1990), p. 9: plant weight data
ctl <- c(4.17, 5.58, 5.18, 6.11, 4.50, 4.61, 5.17, 4.53, 5.33, 5.14)
trt <- c(4.81, 4.17, 4.41, 3.59, 5.87, 3.83, 6.03, 4.89, 4.32, 4.69)
group  <- gl(2, 10, 20, labels = c("Ctl", "Trt"))
weight <- c(ctl, trt)
ps2 <- Prior_Setup(weight ~ group, family = gaussian())

pf_ng <- dNormal_Gamma(ps2$mu, Sigma_0 = ps2$Sigma_0,
                       shape = ps2$shape, rate = ps2$rate)
head(rNormal_Gamma_prior(5, pf_ng$prior_list))

pf_ing <- dIndependent_Normal_Gamma(ps2$mu, ps2$Sigma,
                                    shape = ps2$shape_ING, rate = ps2$rate)
head(rIndependent_Normal_Gamma_prior(5, pf_ing$prior_list))

## dGamma() on the inverse dispersion: draws of the dispersion only
rate_dg <- if (!is.null(ps2$rate_gamma)) ps2$rate_gamma else ps2$rate
pf_g <- dGamma(shape = ps2$shape, rate = rate_dg, beta = ps2$coefficients)
summary(rGamma_prior(1000, pf_g$prior_list)$dispersion)

## Conjugate priors for intercept-only models are set directly, with the
## same values as the glmbayes demos Ex_12_BetaBinomial (Beta(9, 11)) and
## Ex_13_GammaPoisson (Gamma(3, 4)).
pf_beta <- dBeta(shape1 = 9, shape2 = 11,
                 beta = matrix(9 / 20, 1L, 1L, dimnames = list(NULL, "(Intercept)")))
summary(rBeta_prior(1000, pf_beta$prior_list))

pf_gc <- dGamma(shape = 3, rate = 4,
                beta = matrix(3 / 4, 1L, 1L, dimnames = list(NULL, "(Intercept)")),
                Inv_Dispersion = FALSE)
summary(rGamma_Conjugate_prior(1000, pf_gc$prior_list))
