## Stage 2: indexed R sweep and compiled sweep on one short Poisson design.
## Run from the package root:
##   Rscript tests/cursor_tests/check-indexed-sweep-r.R
##
## Group draws use the thread-local sampler RNG, so set.seed() does not pin
## them. The shared R stream is checked on the population draw, and the two
## loops are checked exactly when each block keeps its posterior mode.

pkgload::load_all(".", compile = FALSE, quiet = TRUE)

set.seed(1)
J <- 4L
n_per <- 3L
n_chains <- 2L
inner_sweeps <- 2L
re_names <- "(Intercept)"
group_levels <- paste0("g", seq_len(J))
group <- factor(rep(group_levels, each = n_per), levels = group_levels)
y <- rpois(J * n_per, lambda = 4)
D <- matrix(1, nrow = length(y), ncol = 1, dimnames = list(NULL, re_names))
W <- list()
W[[re_names]] <- matrix(
  1,
  nrow = J,
  ncol = 1,
  dimnames = list(group_levels, re_names)
)

design <- list(
  y = y,
  D = D,
  W = W,
  group = group,
  group_name = "group"
)
block1_prior <- list(P = matrix(1, 1, 1), dispersion = 1)
pfamily_list <- list()
pfamily_list[[re_names]] <- dNormal(mu = 0, Sigma = matrix(4, 1, 1))
family <- poisson()
start_fixef <- list()
start_fixef[[re_names]] <- c(`(Intercept)` = log(4))
b_start <- matrix(log(4), nrow = J, ncol = 1, dimnames = list(group_levels, re_names))
index_map <- .two_block_index_map(design, re_names, group_levels, start_fixef)

sweep_args <- list(
  n_chains = n_chains,
  start_fixef = start_fixef,
  inner_sweeps = inner_sweeps,
  design = design,
  block1_prior = block1_prior,
  pfamily_list = pfamily_list,
  family = family,
  re_names = re_names,
  group_levels = group_levels,
  collect_block1 = TRUE,
  progbar = FALSE,
  stage_label = "stage2",
  b_start = b_start,
  rwt = 0,
  index_map = index_map
)

r_out <- do.call(.rGLMM_sweep_indexed, sweep_args)
cpp_out <- do.call(.rGLMM_sweep_cpp, sweep_args)

same_structure <- function(a, b) {
  identical(names(a), names(b)) &&
    identical(dim(a$coefficients), dim(b$coefficients)) &&
    identical(names(a$fixef_draws), names(b$fixef_draws)) &&
    identical(dim(a$fixef_draws[[1L]]), dim(b$fixef_draws[[1L]])) &&
    identical(dim(a$dispersion_fixef_draws), dim(b$dispersion_fixef_draws)) &&
    identical(dim(a$iters_fixef_draws), dim(b$iters_fixef_draws)) &&
    identical(length(a$iters_ranef_draws), length(b$iters_ranef_draws)) &&
    identical(dim(a$mu_all_last), dim(b$mu_all_last)) &&
    inherits(a$sweep_history, "two_block_sweep_history") &&
    inherits(b$sweep_history, "two_block_sweep_history")
}
stopifnot(same_structure(r_out, cpp_out))
stopifnot(identical(dim(r_out$fixef_draws[[1L]]), c(n_chains, 1L)))
stopifnot(nrow(r_out$coefficients) == n_chains * J)
stopifnot(all(is.finite(r_out$fixef_draws[[1L]])), all(is.finite(cpp_out$fixef_draws[[1L]])))

prep <- .two_block_prepare(
  n_chains, start_fixef, design, block1_prior, pfamily_list, family,
  re_names, group_levels, b_start, NULL, NULL, index_map
)
r_mode <- .two_block_sweep_r(prep$spec, prep$state, inner_sweeps, use_mode = TRUE)
cpp_mode <- .two_block_sweep_cpp(
  prep$spec, prep$state$b, prep$state$fixef, prep$state$iters,
  prep$state$iters_ranef, inner_sweeps, TRUE, FALSE, "mode", 0,
  FALSE, FALSE, 5L, 1L, 0L, 0L
)
stopifnot(isTRUE(all.equal(r_mode$b, cpp_mode$b)))
stopifnot(isTRUE(all.equal(r_mode$fixef, cpp_mode$fixef)))

spec <- prep$spec
y_k <- .two_block_population_response(spec, matrix(log(4), J, 1L), 1L)
set.seed(9)
r_pop <- .two_block_population_draw(spec, y_k, 1L)
set.seed(9)
cpp_pop <- .two_block_population_draw_cpp(spec, y_k, 1L)
stopifnot(isTRUE(all.equal(r_pop$coef, cpp_pop$coef)))
stopifnot(isTRUE(all.equal(r_pop$coef_mode, cpp_pop$coef_mode)))

message(
  "indexed R and C++ sweeps share structure; mode loops match; ",
  "population draws match under a fixed seed"
)
