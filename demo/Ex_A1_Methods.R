## Demo: the envelope method behind rglmb(), step by step (menarche data)
##
## Logistic regression of the proportion of Warsaw girls who had reached
## menarche on age (MASS::menarche), with a normal prior on the coefficients.
##
## Part 1 draws from the posterior with rglmb().  Part 2 repeats the same
## computation one step at a time with the functions rglmb() uses
## internally: posterior mode, model standardization, envelope construction
## and accept-reject sampling.  Part 3 compares the two sets of draws.
##
## The step-by-step code follows example("rNormalGLM_std",
## package = "glmbayesCore").
##
##   demo("Ex_A1_Methods", package = "glmbayesCore")

data(menarche, package = "MASS")

summary(menarche)
plot(Menarche / Total ~ Age, data = menarche)

## Design: intercept and age centered at 13
Age2 <- menarche$Age - 13
x <- matrix(1, nrow = length(Age2), ncol = 2)
x[, 2] <- Age2
colnames(x) <- c("(Intercept)", "Age2")

y  <- menarche$Menarche / menarche$Total   # proportions
wt <- menarche$Total                       # binomial totals as weights

## Prior: mean 0 for the intercept (probability 0.5 at age 13); the slope's
## prior mean moves the log-odds from 0.5 to 0.9 over three years.
mu <- matrix(0, nrow = 2, ncol = 1)
mu[2, 1] <- (log(0.9 / 0.1) - log(0.5 / 0.5)) / 3

## Prior variances: two standard deviations for the intercept span
## probabilities 0.1 to 0.9 at age 13; the slope's standard deviation is
## 1.5 times its prior mean.
V1 <- diag(2)
V1[1, 1] <- ((log(0.9 / 0.1) - log(0.5 / 0.5)) / 2)^2
V1[2, 2] <- (3 * mu[2, 1] / 2)^2

n <- 1000

## ---------------------------------------------------------------------------
## Part 1: rglmb()
## ---------------------------------------------------------------------------

out_rglmb <- rglmb(
  n        = n,
  y        = y,
  x        = x,
  family   = binomial(logit),
  pfamily  = dNormal(mu = as.vector(mu), Sigma = V1),
  weights  = wt,
  Gridtype = 3
)
summary(out_rglmb)

## ---------------------------------------------------------------------------
## Part 2: the same computation, step by step
## ---------------------------------------------------------------------------

## Family functions: f2 is the negative log-posterior, f3 its gradient.
famfunc <- glmbfamfunc(binomial(logit))
f2 <- famfunc$f2
f3 <- famfunc$f3

dispersion2 <- 1
offset2 <- rep(0, length(y))
P <- solve(V1)                 # prior precision
wt2 <- wt / dispersion2

## Move the prior mean into the offset, so that the adjusted model has a
## zero prior mean.
alpha <- x %*% as.vector(mu) + offset2
mu2 <- 0 * as.vector(mu)

## Step 1: posterior mode and the precision (Hessian) at the mode.
parin <- rep(0, ncol(x))
opt_out <- optim(parin, f2, f3, y = as.vector(y), x = as.matrix(x),
                 mu = as.vector(mu2), P = as.matrix(P),
                 alpha = as.vector(alpha), wt = as.vector(wt2),
                 method = "BFGS", hessian = TRUE)
bstar <- opt_out$par          # mode of the adjusted model
bstar + as.vector(mu)         # mode of the original model
A1 <- opt_out$hessian

## Step 2: standardize the model, so that the posterior precision at the
## mode is the identity.
Standard_Mod <- glmb_Standardize_Model(
  y = as.vector(y), x = as.matrix(x), P = as.matrix(P),
  bstar = as.matrix(bstar, ncol = 1), A1 = as.matrix(A1)
)
bstar2 <- Standard_Mod$bstar2
A      <- Standard_Mod$A
x2     <- Standard_Mod$x2
mu2    <- Standard_Mod$mu2
P2     <- Standard_Mod$P2
L2Inv  <- Standard_Mod$L2Inv
L3Inv  <- Standard_Mod$L3Inv

## Step 3: build the envelope from likelihood subgradients on a grid
## (Gridtype = 3, as in Part 1).
Env2 <- EnvelopeBuild(
  as.vector(bstar2), as.matrix(A), y, as.matrix(x2),
  as.matrix(mu2, ncol = 1), as.matrix(P2), as.vector(alpha), as.vector(wt2),
  family = "binomial", link = "logit", Gridtype = as.integer(3),
  n = as.integer(n), sortgrid = TRUE
)
Env2

## Step 4: accept-reject sampling from the envelope.  The low-level sampler
## needs exact argument types; rglmb() does these conversions itself.
sim <- rNormalGLM_std(
  n = as.integer(n), y = as.vector(y), x = as.matrix(x2),
  mu = as.matrix(mu2, ncol = 1), P = as.matrix(P2),
  alpha = as.vector(alpha), wt = as.vector(wt2),
  f2 = f2, Envelope = Env2, family = "binomial", link = "logit",
  as.integer(0)
)

## Step 5: undo the standardization and add back the prior mean.
out_steps <- L2Inv %*% L3Inv %*% t(sim$out)
out_steps <- t(out_steps + as.vector(mu))
colnames(out_steps) <- colnames(x)

## ---------------------------------------------------------------------------
## Part 3: compare the two sets of draws
## ---------------------------------------------------------------------------

## Both are iid draws from the same posterior, so means and standard
## deviations should agree up to Monte Carlo error.
draws_rglmb <- out_rglmb$coefficients
compare <- data.frame(
  mean_rglmb = colMeans(draws_rglmb),
  mean_steps = colMeans(out_steps),
  sd_rglmb   = apply(draws_rglmb, 2, sd),
  sd_steps   = apply(out_steps, 2, sd),
  z_diff     = (colMeans(draws_rglmb) - colMeans(out_steps)) /
    sqrt(apply(draws_rglmb, 2, var) / n + apply(out_steps, 2, var) / n)
)
print(round(compare, 4))

## Average number of candidates per accepted draw.
c(rglmb = mean(out_rglmb$iters), steps = mean(sim$draws))
