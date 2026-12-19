# Modes with a power of exactly 0 (1-dimensional case). Their center frequency can not be computed (0 / 0), therefore they keep
# the previous one. Closed-form result for a constant signal and init = 1: the first mode starts at frequency 0, where
# the constant is, and equals the signal; all other modes are 0.

is_finite_vmd = function(res) all(is.finite(res$u)) && all(is.finite(Mod(res$u_hat))) && all(is.finite(res$omega))

wave = function(n) {
  set.seed(1)
  cos(2 * pi * 3 * seq_len(n) / n) + 0.1 * stats::rnorm(n)
}


testthat::test_that("the first mode of a constant signal is the signal and the other modes are 0", {
  for (n in c(2, 3, 64, 81, 128)) {
    for (K in 2:3) {
      for (DC in c(FALSE, TRUE)) {
        for (tau in c(0, 0.1)) {
          info = paste0("n = ", n, ", K = ", K, ", DC = ", DC, ", tau = ", tau)
          res = vmd(rep(5, n), 2000, tau, K, DC, 1, 1e-6)
          testthat::expect_true(is_finite_vmd(res), info = info)
          testthat::expect_equal(res$u, cbind(rep(5, n), matrix(0, n, K - 1)), tolerance = 1e-8, info = info)
        }
      }
    }
  }
})


testthat::test_that("the modes of constant signals of all lengths are finite and add up to the signal", {
  bad = NULL
  for (n in 2:300) {
    res = vmd(rep(5, n), 2000, 0, 2, FALSE, 1, 1e-6)
    if (!is_finite_vmd(res) || max(abs(rowSums(res$u) - 5)) > 1e-8) bad = c(bad, n)
  }
  testthat::expect_null(bad)
})


testthat::test_that("a mode with a power of 0 keeps its center frequency", {
  res = vmd(rep(5, 64), 2000, 0, 3, FALSE, 1, 1e-6)
  start = (0.5 / 3) * (0:2)
  for (i in seq_len(nrow(res$omega))) testthat::expect_equal(res$omega[i, ], start, tolerance = 1e-12)

  for (K in 1:2) {                                                      # a signal of zeros: the power of all modes is 0
    for (tol in c(0, 1e-6)) {
      res = vmd(numeric(60), 2000, 0.1, K, FALSE, 1, tol)
      testthat::expect_true(is_finite_vmd(res))
      testthat::expect_true(all(res$u == 0))
      testthat::expect_equal(res$omega[nrow(res$omega), ], (0.5 / K) * (seq_len(K) - 1), tolerance = 1e-12)
    }
  }
})


testthat::test_that("with 'alpha' = 0 the first mode takes the whole signal", {
  for (n in c(60, 61, 64)) {
    x = wave(n)
    for (K in 2:3) {
      res = vmd(x, 0, 0, K, FALSE, 1, 1e-6)
      testthat::expect_true(is_finite_vmd(res))
      testthat::expect_equal(rowSums(res$u), vmd(x, 0, 0, 1, FALSE, 1, 1e-6)$u[, 1], tolerance = 1e-8)
      testthat::expect_lt(max(abs(res$u[, -1])), 1e-8)
    }
  }
})


testthat::test_that("the center frequency is updated for a power just above 0 and kept for a power of 0", {
  x = wave(60)
  start = c(0, 0.25)
  one_iteration = vmd(x, 2000, 0, 2, FALSE, 1, 0)$omega[2, ]
  testthat::expect_gt(min(abs(one_iteration - start)), 1e-4)

  above = vmd(x * 1e-150, 2000, 0, 2, FALSE, 1, 1e-6)                   # the squares are about 1e-300, above 0
  testthat::expect_identical(nrow(above$omega), 2L)
  testthat::expect_equal(above$omega[2, ], one_iteration, tolerance = 1e-8)

  zero = vmd(x * 1e-170, 2000, 0, 2, FALSE, 1, 1e-6)                    # the squares are below the smallest number: 0
  testthat::expect_identical(nrow(zero$omega), 2L)
  testthat::expect_equal(zero$omega[2, ], start, tolerance = 1e-12)
  testthat::expect_true(is_finite_vmd(zero))
})
