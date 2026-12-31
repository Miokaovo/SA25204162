#' Screen observations for leverage points
#'
#' Standardizes each column of \code{X} by its median absolute deviation
#' (MAD) and flags an observation as suspicious when its maximum absolute
#' standardized value exceeds \code{thr}.
#'
#' @param X Numeric design matrix.
#' @param thr Threshold on the maximum absolute MAD-standardized value.
#'
#' @return A list with components \code{frac} (fraction of flagged
#'   observations) and \code{d} (the maximum absolute standardized value for
#'   each observation).
#' @export
#' @examples
#' set.seed(4)
#' X <- matrix(rnorm(100), 20, 5)
#' flag_leverage(X)
flag_leverage <- function(X, thr = 4) {
  X <- as.matrix(X)
  s <- apply(X, 2, stats::mad)
  s[s == 0] <- 1
  d <- apply(abs(sweep(X, 2, s, "/")), 1, max)
  list(frac = mean(d > thr), d = d)
}

#' Two-stage robust penalized quantile regression
#'
#' Implements the two-stage robustification procedure of the author's
#' current research.  If the fraction of suspicious observations flagged by
#' \code{\link{flag_leverage}} exceeds \code{cut}, the function runs a
#' fast-LTS-style search: random subsets are fitted by penalized quantile
#' regression, C-steps retain the observations with the smallest absolute
#' residuals, and the penalty is recalibrated on the clean subset.  Otherwise
#' the ordinary penalized quantile regression with BIC selection is returned.
#'
#' @inheritParams qr_fista
#' @param cut Threshold on the flagged fraction above which trimming is used.
#' @param B Number of random starts of the trimmed search.
#' @param h0 Fraction of the sample used in the initial random subsets.
#' @param hf Fraction of the sample kept after each C-step.
#' @param csteps Number of C-steps.
#' @param cvec Fractions of \eqn{\lambda_{max}} used for the ordinary fit.
#' @param cvec_trim Fractions of \eqn{\lambda_{max}} used in the trimmed
#'   search.
#'
#' @return A numeric vector of length \eqn{p} with the estimated coefficients.
#' @export
#' @examples
#' set.seed(5)
#' dat <- qr_simulate(n = 60, p = 6, s = 2, contamination = "x", eps = 0.1)
#' qr_robust(dat$X, dat$y, tau = 0.5, B = 2, cvec = c(0.1, 0.2),
#'           cvec_trim = c(0.15, 0.3))
qr_robust <- function(X, y, tau = 0.5, cut = 0.03, B = 6L, h0 = 0.5,
                      hf = 0.85, csteps = 2L, cvec = c(0.1, 0.2, 0.3, 0.4),
                      cvec_trim = c(0.15, 0.3), h = 0.05, iter = 600L,
                      tol = 1e-4) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  n <- length(y)
  fit <- function(Xs, ys, cvs) {
    qr_bic(Xs, ys, tau = tau, cvec = cvs, h = h, iter = iter, tol = tol)$beta
  }
  if (flag_leverage(X)$frac <= cut) {
    return(fit(X, y, cvec))
  }
  h0n <- max(1L, floor(h0 * n))
  hn <- max(1L, floor(hf * n))
  best <- NULL
  for (b in seq_len(B)) {
    ii <- sample(seq_len(n), h0n)
    bb <- fit(X[ii, , drop = FALSE], y[ii], cvec_trim)
    for (cs in seq_len(csteps)) {
      r <- y - as.numeric(X %*% bb)
      keep <- order(abs(r))[seq_len(hn)]
      bb <- fit(X[keep, , drop = FALSE], y[keep], cvec_trim)
    }
    r <- y - as.numeric(X %*% bb)
    sc <- mean(sort(r^2)[seq_len(hn)])
    if (is.null(best) || sc < best$sc) {
      best <- list(beta = bb, sc = sc)
    }
  }
  best$beta
}
