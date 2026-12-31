#' SA25204162: Robust High-Dimensional Quantile Regression Tools
#'
#' Tools for high-dimensional quantile regression.  The package implements the
#' penalized quantile regression estimator solved by FISTA after convolution
#' smoothing (in pure R and in C++ via Rcpp), BIC selection of the penalty,
#' a two-stage robustification procedure for leverage points, one-step debiased
#' inference based on the nodewise lasso, and a simulator for the designs used
#' in the author's current research.
#'
#' @useDynLib SA25204162, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @keywords internal
"_PACKAGE"
