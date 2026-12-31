#' One-step debiased estimator for penalized quantile regression
#'
#' Computes the one-step debiased estimator and its standard error for a
#' selected set of coordinates, following the procedure in the author's
#' current research.  A row of the precision matrix is estimated by the nodewise lasso
#' (using \pkg{glmnet} with cross-validation), the quantile score is
#' projected, and the density of the errors at zero is estimated by a kernel
#' density estimator at zero.
#'
#' @param X Numeric design matrix of dimension \eqn{n \times p}.
#' @param y Numeric response vector of length \eqn{n}.
#' @param bhat Numeric vector of length \eqn{p}: the penalized (initial)
#'   estimator, for example from \code{\link{qr_bic}}.
#' @param tau Quantile level in (0, 1).
#' @param jset Integer vector of coordinate indices for which debiased
#'   estimates are computed.
#'
#' @return A numeric matrix with one row per coordinate in \code{jset} and
#'   columns \code{j} (coordinate), \code{beta_hat} (initial estimate),
#'   \code{beta_debias} (debiased estimate) and \code{se} (standard error).
#'
#' @details The function requires the suggested package \pkg{glmnet}.
#' @export
#' @examples
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   set.seed(6)
#'   dat <- qr_simulate(n = 80, p = 6, s = 2)
#'   fit <- qr_bic(dat$X, dat$y, tau = 0.5, cvec = c(0.1, 0.2))
#'   qr_debias(dat$X, dat$y, fit$beta, tau = 0.5, jset = dat$idx)
#' }
qr_debias <- function(X, y, bhat, tau = 0.5,
                      jset = seq_len(ncol(X))) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    stop("Package 'glmnet' is required by qr_debias().")
  }
  X <- as.matrix(X)
  y <- as.numeric(y)
  bhat <- as.numeric(bhat)
  n <- nrow(X)
  p <- ncol(X)
  r <- y - as.numeric(X %*% bhat)
  psi <- tau - 1 * (r < 0)
  h <- 1.06 * stats::sd(r) * n^(-1 / 5)
  f0 <- max(mean(stats::dnorm(r / h) / h), 1e-3)
  out <- matrix(NA_real_, length(jset), 4)
  for (k in seq_along(jset)) {
    j <- jset[k]
    ya <- X[, j]
    Xa <- X[, -j, drop = FALSE]
    cv <- glmnet::cv.glmnet(Xa, ya, alpha = 1, standardize = FALSE)
    g <- as.numeric(stats::coef(cv, s = "lambda.min"))[-1]
    res <- ya - as.numeric(Xa %*% g)
    th <- c(1, -g) / mean(res^2)
    thfull <- rep(0, p)
    thfull[c(j, setdiff(seq_len(p), j))] <- th
    zz <- as.numeric(X %*% thfull) * psi
    out[k, ] <- c(j, bhat[j], bhat[j] + mean(zz) / f0,
                  stats::sd(zz) / sqrt(n) / f0)
  }
  colnames(out) <- c("j", "beta_hat", "beta_debias", "se")
  out
}
