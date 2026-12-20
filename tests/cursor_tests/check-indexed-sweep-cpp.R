## Stage 1: one registered indexed sweep on a small Poisson design.
## Run from the package root:
##   Rscript tests/cursor_tests/check-indexed-sweep-cpp.R

pkgload::load_all(".", compile = FALSE, quiet = TRUE)

set.seed(1)
J <- 4L
n_per <- 3L
n_chains <- 2L
group_levels <- paste0("g", seq_len(J))
group <- factor(rep(group_levels, each = n_per), levels = group_levels)
y <- rpois(J * n_per, lambda = 3)
D <- matrix(1, nrow = length(y), ncol = 1)
W <- matrix(1, nrow = J, ncol = 1)

fam <- glmbfamfunc(poisson())
fam_gauss <- glmbfamfunc(gaussian())

spec <- list(
  y = as.numeric(y),
  D = D,
  offset1 = numeric(length(y)),
  wt1 = rep(1, length(y)),
  obs_rows = lapply(group_levels, function(g) which(group == g)),
  d_col = 1L,
  P_D = matrix(1, 1, 1),
  disp1 = 1,
  W = list(W),
  w_for_group = list(seq_len(J)),
  b_for_wrow = list(seq_len(J)),
  w_col = list(1L),
  mu2 = list(0),
  P2 = list(matrix(0.25, 1, 1)),
  disp2 = 1,
  family = "poisson",
  link = "log",
  gridtype = 2L,
  n_envopt = 1L,
  f2 = fam$f2,
  f3 = fam$f3,
  f2_gauss = fam_gauss$f2,
  f3_gauss = fam_gauss$f3
)

b <- array(0, dim = c(J, 1L, n_chains))
fixef <- list(matrix(0, nrow = n_chains, ncol = 1L))
iters <- matrix(0, nrow = n_chains, ncol = 1L)
iters_ranef <- numeric(n_chains)

out <- two_block_sweep_cpp_export(
  spec, b, fixef, iters, iters_ranef,
  inner_sweeps = 2L,
  use_mode = FALSE,
  progbar = FALSE,
  stage_label = "stage1",
  rwt = 0,
  group_major = TRUE,
  group_check = FALSE,
  mode_method = 5L,
  setup_method = 1L,
  warm_method = 0L,
  hess_method = 0L
)

stopifnot(identical(dim(out$b), c(J, 1L, n_chains)))
stopifnot(is.list(out$fixef), length(out$fixef) == 1L)
stopifnot(identical(dim(out$fixef[[1L]]), c(n_chains, 1L)))
stopifnot(identical(dim(out$iters), c(n_chains, 1L)))
stopifnot(length(out$iters_ranef) == n_chains)
stopifnot(all(is.finite(out$b)), all(is.finite(out$fixef[[1L]])))

message(
  "indexed sweep dimensions: b ",
  paste(dim(out$b), collapse = " x "),
  ", fixef ",
  paste(dim(out$fixef[[1L]]), collapse = " x ")
)
