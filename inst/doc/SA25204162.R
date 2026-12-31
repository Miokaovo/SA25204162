## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, message = FALSE, warning = FALSE,
                      fig.width = 6, fig.height = 4)

## -----------------------------------------------------------------------------
library(SA25204162)
set.seed(2026)
dat <- qr_simulate(n = 100, p = 20, s = 3)
str(dat, max.level = 1)

## -----------------------------------------------------------------------------
b_r <- qr_fista(dat$X, dat$y, tau = 0.5, lambda = 0.05)
b_cpp <- qr_fista_cpp(dat$X, dat$y, 0.5, 0.05)
max(abs(b_r - b_cpp))
sum(b_r != 0)

## -----------------------------------------------------------------------------
fit <- qr_bic(dat$X, dat$y, tau = 0.5)
fit$lambda
fit$bic
sum(fit$beta != 0)

## -----------------------------------------------------------------------------
set.seed(7)
dclean <- qr_simulate(n = 80, p = 15, s = 3)
dlev <- qr_simulate(n = 80, p = 15, s = 3, contamination = "x", eps = 0.1)
flag_leverage(dlev$X)$frac
l2 <- function(b, bt) sqrt(sum((b - bt)^2))
b0 <- qr_bic(dlev$X, dlev$y, tau = 0.5)$beta
b1 <- qr_robust(dlev$X, dlev$y, tau = 0.5, B = 3, cvec = c(0.1, 0.2),
                cvec_trim = c(0.15, 0.3))
c(plain = l2(b0, dlev$beta), robust = l2(b1, dlev$beta))

## ----eval = requireNamespace("glmnet", quietly = TRUE)------------------------
set.seed(2026)
dat <- qr_simulate(n = 80, p = 6, s = 2)
fit <- qr_bic(dat$X, dat$y, tau = 0.5, cvec = c(0.1, 0.2))
db <- qr_debias(dat$X, dat$y, fit$beta, tau = 0.5, jset = dat$idx)
db

## ----eval = requireNamespace("quantreg", quietly = TRUE) && requireNamespace("microbenchmark", quietly = TRUE)----
set.seed(1)
n <- 200; p <- 20
X <- matrix(rnorm(n * p), n, p)
y <- X[, 1] + rnorm(n)
lam <- 0.05
mb <- microbenchmark::microbenchmark(
  fista = qr_fista(X, y, tau = 0.5, lambda = lam),
  cpp = qr_fista_cpp(X, y, 0.5, lam),
  quantreg = quantreg::rq.fit.lasso(X, y, tau = 0.5,
                                     lambda = rep(2 * n * lam, p)),
  times = 10
)
print(aggregate(time ~ expr, mb, function(z) round(median(z) / 1e6, 2)))

## ----eval = requireNamespace("quantreg", quietly = TRUE)----------------------
bf <- qr_fista(X, y, tau = 0.5, lambda = lam, iter = 5000, tol = 1e-10)
bc <- qr_fista_cpp(X, y, 0.5, lam, iter = 5000, tol = 1e-10)
bl <- as.numeric(quantreg::rq.fit.lasso(X, y, tau = 0.5,
                                        lambda = rep(2 * n * lam, p))$coefficients)
c(fista = max(abs(bf - bl)), cpp = max(abs(bc - bl)))

## ----eval = requireNamespace("quantreg", quietly = TRUE)----------------------
set.seed(3)
R <- 30
e1 <- e2 <- numeric(R)
for (r in seq_len(R)) {
  d <- qr_simulate(n = 100, p = 10, s = 2)
  b1 <- qr_fista(d$X, d$y, tau = 0.5, lambda = 0.05)
  b2 <- as.numeric(quantreg::rq.fit.lasso(d$X, d$y, tau = 0.5,
                                          lambda = rep(2 * nrow(d$X) * 0.05,
                                                       ncol(d$X)))$coefficients)
  e1[r] <- sqrt(sum((b1 - d$beta)^2))
  e2[r] <- sqrt(sum((b2 - d$beta)^2))
}
c(fista = mean(e1), quantreg = mean(e2))

