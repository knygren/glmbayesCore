#' @aliases glmbayesCore
#'
#' @title glmbayesCore: Core C++ Sampling Engine for 'glmbayes'
#'
#' @description
#' Core C++ engine for envelope-based iid GLM/LM samplers, posterior
#' samplers for Bayesian linear and generalized linear mixed models,
#' prior-family routing, and optional OpenCL acceleration. Developer backend
#' for \pkg{glmbayes}. End users should install \pkg{glmbayes} for
#' formula-based modelling and S3 methods.
#'
#' @details
#' Low-level entry points include envelope construction
#' (\code{\link{EnvelopeBuild}}, \code{\link{EnvelopeOrchestrator}}),
#' registered simulation pipelines (\code{\link{rNormalGLM_std}},
#' \code{\link{rIndepNormalGammaReg_std}}), matrix-input samplers
#' (\code{\link{rglmb}}, \code{\link{rlmb}}), and OpenCL kernel loaders.
#' Formula interfaces \code{glmb} and \code{lmb} live in \pkg{glmbayes};
#' \pkg{glmbayesCore} supplies the sampling engine.
#'
#' Mixed models with one grouping factor and known between-group variances
#' are simulated by \code{\link{rlmerb}} and \code{\link{rglmerb}}, after
#' setup with \code{\link{model_setup}} and \code{\link{Prior_Setup_GLMM}}.
#' Gaussian models use exact iid draws where possible; otherwise a two-block
#' Gibbs sampler \insertCite{GelfandEtAl1990}{glmbayesCore} is run for a
#' number of sweeps set by explicit total-variation bounds
#' \insertCite{Nygren2020,Nygren2026}{glmbayesCore}, and for non-Gaussian
#' models Pareto smoothed importance weights
#' \insertCite{VehtariEtAl2024}{glmbayesCore}, computed with \pkg{loo}, carry
#' the draws from the ridge-modified to the true posterior. Model formulas,
#' design matrices and reference fits use \pkg{lme4}
#' \insertCite{BatesEtAl2015}{glmbayesCore}, \pkg{reformulas},
#' \pkg{Matrix} and \pkg{glmmTMB} \insertCite{BrooksEtAl2017}{glmbayesCore}.
#' The derivations are in vignettes \code{Core-27} to \code{Core-30}.
#'
#' IID posterior simulation for non-Gaussian GLMs and several non-conjugate
#' linear-model setups uses the likelihood-subgradient envelope method of
#' \insertCite{Nygren2006}{glmbayesCore}.
#'
#' @section OpenCL startup checks:
#' In interactive sessions, attaching the package with \code{library(glmbayesCore)}
#' may emit a short \code{\link{packageStartupMessage}} when \code{glmbayesCore_has_opencl()}
#' is \code{FALSE} but a GPU or OpenCL stack appears available on the host.
#' Set \code{options(glmbayes.quiet_opencl_startup = TRUE)} to suppress attach
#' notes (recommended for CI and \command{R CMD check}).
#'
#' @seealso \pkg{glmbayes} for the end-user modelling package.
#'
#' @example inst/examples/Ex_glmbayesCore-package.R
#'
#' @references
#' \insertAllCited{}
#'
#' @import stats Rcpp
#' @importFrom Rcpp evalCpp
#' @importFrom MASS mvrnorm
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom utils flush.console
#' @importFrom opencltools has_opencl get_opencl_core_count
#' @importFrom nmathopencl nmathopencl_has_opencl
#' @useDynLib glmbayesCore, .registration = TRUE
"_PACKAGE"
