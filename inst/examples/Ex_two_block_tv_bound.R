## two_block_tv_bound() and two_block_l_for_tv() for a balanced
## random-intercept model, where lambda* has a closed form (see
## ?two_block_rate): lambda* = sigma^2 / (sigma^2 + n_j * tau^2).

J      <- 12L
n_j    <- 8L
sigma2 <- 1.0
tau2   <- 0.5

group   <- factor(rep(seq_len(J), each = n_j))
Z       <- matrix(1, J * n_j, 1L, dimnames = list(NULL, "(Intercept)"))
x_hyper <- list("(Intercept)" = matrix(
  1, J, 1L, dimnames = list(levels(group), "(Intercept)")
))

rate <- two_block_rate(
  x                 = Z,
  group             = group,
  x_hyper           = x_hyper,
  prior_list_block1 = list(Sigma = matrix(tau2), dispersion = sigma2),
  prior_list_block2 = list("(Intercept)" = list(mu = 0, Sigma = matrix(100)))
)
rate$lambda_star

## Total-variation bound after l sweeps from the mode (D0 = 0)
sapply(c(1L, 2L, 5L, 10L), function(l) two_block_tv_bound(rate, l = l))

## The Corollary 1 envelope is looser than the exact Theorem 3 terms
two_block_tv_bound(rate, l = 5L, method = "corollary1")

## Sweeps needed for a total-variation distance of at most 0.01
two_block_l_for_tv(rate, tol = 0.01)
two_block_l_for_tv(rate, tol = 0.01, method = "corollary1")
