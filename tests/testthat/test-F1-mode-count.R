# The number of modes 'K' and the length of the signal at and below their smallest valid values (1-dimensional case).
# 'K' is truncated to a whole number, therefore 0.5 and 0.999 are the same as 0.

signal_of_length = function(n) {
  set.seed(1)
  cos(2 * pi * 3 * seq_len(n) / n) + 0.1 * stats::rnorm(n)
}


testthat::test_that("'K' from 0 to below 1 gives an error in the 1-dimensional case", {
  x = signal_of_length(60)
  for (K in c(0, 0.5, 0.999)) {
    for (init in 0:2) {
      for (DC in c(FALSE, TRUE)) {
        testthat::expect_error(vmd(x, 2000, 0, K, DC, init, 1e-6), info = paste0("K = ", K, ", init = ", init, ", DC = ", DC))
      }
    }
  }
  testthat::expect_error(vmd(x, 2000, 0, 0L, FALSE, 1, 1e-6))
  testthat::expect_error(vmd(x, 2000, 0.1, 0, FALSE, 1, 1e-6))
  testthat::expect_error(vmd(x, 2000, 0, 0, FALSE, 1, 3))               # 'tol' so large that no iteration is done
})


testthat::test_that("the error for 'K' = 0 names the parameter", {
  testthat::expect_error(vmd(signal_of_length(60), 2000, 0, 0, FALSE, 1, 1e-6), "'K' parameter must be at least 1")
})


testthat::test_that("'K' at and just above 1 gives one mode", {
  x = signal_of_length(60)
  one = vmd(x, 2000, 0, 1, FALSE, 1, 1e-6)
  testthat::expect_identical(dim(one$u), c(60L, 1L))
  testthat::expect_identical(dim(one$u_hat), c(60L, 1L))
  testthat::expect_identical(ncol(one$omega), 1L)
  testthat::expect_true(all(is.finite(one$u)) && max(abs(one$u)) > 0.5)
  testthat::expect_identical(vmd(x, 2000, 0, 1L, FALSE, 1, 1e-6), one)
  testthat::expect_identical(vmd(x, 2000, 0, 1.5, FALSE, 1, 1e-6), one)
  testthat::expect_identical(dim(vmd(x, 2000, 0, 2, FALSE, 1, 1e-6)$u), c(60L, 2L))
})


testthat::test_that("a signal with less than 2 values still gives an error", {
  for (K in 1:2) {
    testthat::expect_error(vmd(numeric(0), 2000, 0, K, FALSE, 1, 1e-6))
    testthat::expect_error(vmd(1, 2000, 0, K, FALSE, 1, 1e-6))
    testthat::expect_identical(dim(vmd(c(1, 2), 2000, 0, K, FALSE, 1, 1e-6)$u), c(2L, K))
  }
})
