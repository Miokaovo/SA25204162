test_that("qr_fista and qr_fista_cpp agree", {
  set.seed(1)
  X <- matrix(rnorm(80 * 4), 80, 4)
  y <- X[, 1] + rnorm(80)
  b1 <- qr_fista(X, y, tau = 0.5, lambda = 0.1)
  b2 <- qr_fista_cpp(X, y, 0.5, 0.1)
  expect_equal(as.numeric(b1), as.numeric(b2), tolerance = 1e-6)
})

test_that("qr_bic returns a valid fit", {
  set.seed(2)
  dat <- qr_simulate(n = 60, p = 6, s = 2)
  fit <- qr_bic(dat$X, dat$y, tau = 0.5, cvec = c(0.1, 0.2))
  expect_type(fit, "list")
  expect_length(fit$beta, 6)
  expect_true(is.finite(fit$bic))
  expect_true(fit$lambda > 0)
})

test_that("qr_simulate returns the expected components", {
  set.seed(3)
  dat <- qr_simulate(n = 30, p = 5, s = 2)
  expect_equal(dim(dat$X), c(30, 5))
  expect_length(dat$y, 30)
  expect_length(dat$beta, 5)
  expect_length(dat$idx, 2)
})

test_that("flag_leverage flags the contaminated observations", {
  set.seed(4)
  X <- matrix(rnorm(100 * 4), 100, 4)
  X[1:5, ] <- 8 * X[1:5, ]
  fl <- flag_leverage(X)
  expect_true(fl$frac >= 0.05)
  expect_length(fl$d, 100)
})
