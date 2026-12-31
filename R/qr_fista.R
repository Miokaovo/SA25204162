#' Soft-thresholding operator
#'
#' @param z Numeric vector.
#' @param kappa Non-negative threshold.
#'
#' @return Numeric vector with the soft-thresholded values.
#' @keywords internal
#' @noRd
.soft_threshold <- function(z, kappa) {
  sign(z) * pmax(abs(z) - kappa, 0)
}

#' Penalized quantile regression via FISTA
#'
#' Fits an \eqn{\ell_1}-penalized quantile regression by the fast iterative
#' shrinkage-thresholding algorithm (FISTA) after convolution smoothing of the
#' check loss.  This is the estimation method described in the author's
#' current research on high-dimensional robust quantile regression.
#'
#' @param X Numeric design matrix of dimension \eqn{n \times p}.
#' @param y Numeric response vector of length \eqn{n}.
#' @param tau Quantile level in (0, 1).
#' @param lambda Non-negative penalty parameter.
#' @param h Bandwidth of the convolution smoothing.
#' @param iter Maximum number of iterations.
#' @param tol Convergence tolerance: the algorithm stops when the maximum
#'   absolute change in the coefficient vector is smaller than \code{tol}.
#' @param weights Optional non-negative observation weights of length \eqn{n}.
#'
#' @return A numeric vector of length \eqn{p} with the estimated coefficients.
#' @export
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(60 * 5), 60, 5)
#' y <- X[, 1] + rnorm(60)
#' qr_fista(X, y, tau = 0.5, lambda = 0.1)
qr_fista <- function(X, y, tau = 0.5, lambda, h = 0.05, iter = 800L,
                     tol = 1e-4, weights = NULL) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- nrow(X)
  p <- ncol(X)
  if (length(y) != n) stop("'y' must have length nrow(X).")
  if (is.null(weights)) weights <- rep(1, n)
  weights <- as.numeric(weights)
  if (length(weights) != n || any(weights < 0)) {
    stop("'weights' must be a non-negative vector of length nrow(X).")
  }
  sw <- sqrt(weights)
  Xw <- X * sw
  yw <- y * sw
  L <- max(eigen(crossprod(Xw) / n, only.values = TRUE)$values) / (4 * h)
  step <- 1 / L
  b <- rep(0, p)
  z <- b
  t <- 1
  for (it in seq_len(iter)) {
    mu <- as.numeric(Xw %*% z)
    g <- as.numeric(crossprod(Xw, tau - 1 / (1 + exp((mu - yw) / h)))) / n
    bn <- .soft_threshold(z - step * g, step * lambda)
    tn <- (1 + sqrt(1 + 4 * t^2)) / 2
    z <- bn + ((t - 1) / tn) * (bn - b)
    if (max(abs(bn - b)) < tol) {
      b <- bn
      break
    }
    b <- bn
    t <- tn
  }
  b
}

#' Penalized quantile regression with BIC selection of lambda
#'
#' Fits the penalized quantile regression by \code{\link{qr_fista}} along a
#' grid of penalty levels \eqn{\lambda = c_k \lambda_{max}} and selects the
#' value minimizing a quantile-regression BIC.
#'
#' @inheritParams qr_fista
#' @param cvec Numeric vector of candidate fractions of the maximal penalty
#'   \eqn{\lambda_{max}}.
#'
#' @return A list with components \code{beta} (the selected coefficient
#'   vector), \code{lambda} (the selected penalty), \code{lam_max} (the
#'   maximal penalty used to build the grid) and \code{bic} (the BIC value at
#'   the selected penalty).
#' @export
#' @examples
#' set.seed(2)
#' X <- matrix(rnorm(80 * 5), 80, 5)
#' y <- X[, 1] + rnorm(80)
#' fit <- qr_bic(X, y, tau = 0.5, cvec = c(0.1, 0.2))
#' fit$lambda
qr_bic <- function(X, y, tau = 0.5, cvec = c(0.1, 0.2, 0.3, 0.4), h = 0.05,
                   weights = NULL, iter = 800L, tol = 1e-4) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- length(y)
  lam_max <- max(abs(crossprod(X, tau - 1 * (y < 0)))) / n
  best <- NULL
  for (c0 in cvec) {
    lam <- c0 * lam_max
    b <- qr_fista(X, y, tau = tau, lambda = lam, h = h, iter = iter,
                  tol = tol, weights = weights)
    r <- y - as.numeric(X %*% b)
    rho <- ifelse(r < 0, (tau - 1) * r, tau * r)
    bic <- log(mean(rho)) + sum(b != 0) * log(n) / n
    if (is.null(best) || bic < best$bic) {
      best <- list(beta = b, lambda = lam, lam_max = lam_max, bic = bic)
    }
  }
  best
}

#' Simulate data for high-dimensional quantile regression
#'
#' Generates a sparse high-dimensional linear model with AR(1) correlated
#' covariates and optional response contamination or leverage-point
#' contamination, following the simulation designs of the author's current research.
#'
#' @param n Sample size.
#' @param p Number of covariates.
#' @param s Number of non-zero coefficients.
#' @param err Error distribution: \code{"norm"} for standard normal or
#'   \code{"t3"} for a t distribution with 3 degrees of freedom.
#' @param rho Correlation parameter of the AR(1) design.
#' @param contamination Type of contamination: \code{"none"}, \code{"y"}
#'   (response outliers) or \code{"x"} (bad leverage points).
#' @param eps Contamination proportion; ignored when
#'   \code{contamination = "none"}.
#'
#' @return A list with components \code{X} (design matrix), \code{y} (response
#'   vector), \code{beta} (true coefficient vector) and \code{idx} (indices of
#'   the non-zero coefficients).
#' @export
#' @examples
#' set.seed(3)
#' dat <- qr_simulate(n = 50, p = 10, s = 2)
#' str(dat)
qr_simulate <- function(n = 200, p = 100, s = 5, err = c("norm", "t3"),
                        rho = 0.5, contamination = c("none", "y", "x"),
                        eps = 0) {
  err <- match.arg(err)
  contamination <- match.arg(contamination)
  Sigma <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
  X <- matrix(stats::rnorm(n * p), n, p) %*% chol(Sigma)
  beta <- rep(0, p)
  idx <- sample(p, s)
  beta[idx] <- sample(c(-1, 1), s, replace = TRUE) * stats::runif(s, 0.5, 1.5)
  e <- switch(err,
              norm = stats::rnorm(n),
              t3 = stats::rt(n, 3))
  y <- as.numeric(X %*% beta) + e
  if (contamination != "none") {
    m <- stats::rbinom(n, 1, eps) == 1
    if (contamination == "y") {
      y[m] <- y[m] + 3 * stats::rnorm(sum(m))
    }
    if (contamination == "x") {
      X[m, ] <- 5 * X[m, ]
      y[m] <- as.numeric(X[m, ] %*% beta) - 12
    }
  }
  list(X = X, y = y, beta = beta, idx = idx)
}
