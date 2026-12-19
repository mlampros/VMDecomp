# Reference for the 2-dimensional case: the authors' Matlab code (inst/Matlab/VMD_2D/VMD_2D.m), written in base R.
# 'omega_start' (a 2 x K matrix) replaces the random start values of init = 1. 'u_diff' and 'omega_diff' of the result
# are the two values which are compared with 'tol' after each iteration, 'change' is the part of each mode in 'u_diff'.

vmd_2d_reference = function(x, alpha, tau, K, DC, init, tol, omega_start = NULL, max_iter = 3000) {

  H = nrow(x)
  shift = function(m) { i = c((ceiling(H / 2) + 1):H, 1:ceiling(H / 2)); m[i, i] }
  unshift = function(m) { i = c((floor(H / 2) + 1):H, 1:floor(H / 2)); m[i, i] }
  to_space = function(m) Re(stats::fft(unshift(m), inverse = TRUE)) / H^2

  freqs_1 = matrix(rep((1:H) / H - 0.5 - 1 / H, each = H), H, H)
  freqs_2 = t(freqs_1)
  f_hat = shift(stats::fft(x))
  mu_hat = matrix(0i, H, H)
  u_hat = u_hat_old = array(0i, c(H, H, K))

  omega = array(0, c(max_iter, 2, K))
  if (init == 0) {
    max_k = K - DC
    for (k in DC + seq_len(max_k)) omega[1, , k] = 0.25 * c(cos(pi * (k - 1) / max_k), sin(pi * (k - 1) / max_k))
  }
  else {
    omega[1, , ] = omega_start
  }

  u_diff = omega_diff = tol + .Machine$double.eps
  all_u_diff = all_omega_diff = change = NULL
  n = 1

  while ((u_diff > tol || omega_diff > tol) && n < max_iter) {
    for (k in seq_len(K)) {
      others = matrix(0i, H, H)
      for (j in setdiff(seq_len(K), k)) others = others + u_hat[, , j]
      mask = sign(freqs_1 * omega[n, 1, k] + freqs_2 * omega[n, 2, k]) + 1
      half = (f_hat - others - mu_hat / 2) * mask / (1 + alpha * ((freqs_1 - omega[n, 1, k])^2 + (freqs_2 - omega[n, 2, k])^2))
      if (k > 1 || !DC) {
        power = Mod(half)^2
        centre = c(sum(freqs_1 * power), sum(freqs_2 * power)) / sum(power)
        omega[n + 1, , k] = if (centre[2] < 0) -centre else centre
      }
      u_hat[, , k] = shift(stats::fft(to_space(half)))
    }
    mu_hat = mu_hat + tau * (apply(u_hat, 1:2, sum) - f_hat)
    n = n + 1
    mode_change = apply(Mod(u_hat - u_hat_old)^2, 3, sum) / H^2
    u_diff = .Machine$double.eps + sum(mode_change)
    omega_diff = .Machine$double.eps + K * sum((omega[n, , ] - omega[n - 1, , ])^2)
    u_hat_old = u_hat
    all_u_diff = c(all_u_diff, u_diff)
    all_omega_diff = c(all_omega_diff, omega_diff)
    change = rbind(change, mode_change)
  }

  u = array(0, c(H, H, K))
  for (k in seq_len(K)) u[, , k] = to_space(u_hat[, , k])
  list(u = u, u_hat = u_hat, omega = omega[seq_len(n), , , drop = FALSE],
       u_diff = all_u_diff, omega_diff = all_omega_diff, change = unname(change))
}

expect_same_vmd_2d = function(x, alpha, tau, K, DC, init, tol, omega_start = NULL, tolerance = 1e-8) {
  res = vmd(x, alpha, tau, K, DC, init, tol)
  ref = vmd_2d_reference(x, alpha, tau, K, DC, init, tol, omega_start)
  info = paste0("size = ", nrow(x), ", tau = ", tau, ", K = ", K, ", DC = ", DC, ", init = ", init, ", tol = ", tol)
  scale = max(abs(x))
  testthat::expect_identical(dim(res$omega), dim(ref$omega), info = info)
  testthat::expect_lt(max(abs(res$u - ref$u)) / scale, tolerance, label = paste("difference of u,", info))
  testthat::expect_lt(max(Mod(res$u_hat - ref$u_hat)) / (scale * length(x)), tolerance, label = paste("difference of u_hat,", info))
  if (identical(dim(res$omega), dim(ref$omega))) {
    testthat::expect_lt(max(abs(res$omega - ref$omega)), tolerance, label = paste("difference of omega,", info))
  }
  invisible(list(res = res, ref = ref))
}

# a disc and two plane waves (n = 32), the second and third mode of which converge at a different speed than the first one

disc_and_waves = function(n) {
  g = expand.grid(y = 1:n, x = 1:n)
  matrix(1 * ((g$x - n / 2)^2 + (g$y - n / 2)^2 < 80 * (n / 32)^2) + cos(2 * pi * (g$x * 5 / 32 + g$y * 3 / 32)) +
           0.5 * cos(2 * pi * (g$x * -4 / 32 + g$y * 9 / 32)), n, n)
}


testthat::test_that("the 2-dimensional case stops only when the change of all modes is at or below 'tol'", {
  both = expect_same_vmd_2d(disc_and_waves(32), 1000, 0, 3, FALSE, 0, 1e-7)
  n_iter = length(both$ref$u_diff)
  testthat::expect_identical(dim(both$res$omega)[1], 142L)
  testthat::expect_lte(both$ref$u_diff[n_iter], 1e-7)
  testthat::expect_gt(both$ref$u_diff[n_iter - 1], 1e-7)

  # the first mode alone is below 'tol' earlier, when another mode still changes by much more than 'tol'
  first_only = which(3 * both$ref$change[, 1] <= 1e-7 & both$ref$omega_diff <= 1e-7)[1]
  testthat::expect_lt(first_only, n_iter)
  testthat::expect_gt(max(both$ref$change[first_only, -1]), 100 * 1e-7)
})


# Only inputs that converge: without convergence the rounding errors grow, and the reference does not reproduce itself
# after a tiny change of the image either (for example size 13 with K = 2).

testthat::test_that("the 2-dimensional modes equal the reference for K, DC, init, tau and odd sizes", {
  for (n in c(9, 12)) {
    x = disc_and_waves(n)
    for (K in 1:4) {
      for (DC in c(FALSE, TRUE)) {
        if (K < 4 || DC) expect_same_vmd_2d(x, 500, 0, K, DC, 0, 1e-4)
      }
    }
    # K = 4 without DC starts exactly on the two diagonals, where the rounding of the compiler decides which half-plane
    # a frequency belongs to: compare the start values only, and the modes with random start values
    angles = pi * (0:3) / 4
    testthat::expect_equal(vmd(x, 500, 0, 4, FALSE, 0, 1e-4)$omega[1, , ], 0.25 * rbind(cos(angles), sin(angles)), tolerance = 1e-12)
    set.seed(2)
    start = vmd(x, 500, 0, 4, FALSE, 1, 1e-4)$omega[1, , ]
    set.seed(2)
    expect_same_vmd_2d(x, 500, 0, 4, FALSE, 1, 1e-4, omega_start = start)
    for (DC in c(FALSE, TRUE)) {
      set.seed(1)
      start = vmd(x, 500, 0, 3, DC, 1, 1e-4)$omega[1, , ]
      set.seed(1)
      expect_same_vmd_2d(x, 500, 0, 3, DC, 1, 1e-4, omega_start = start)
    }
  }
  for (n in c(8, 9, 11)) expect_same_vmd_2d(disc_and_waves(n), 500, 0.1, 2, FALSE, 0, 1e-3)
  set.seed(2)
  expect_same_vmd_2d(matrix(sample(c(1, 2, 2, 5), 64, replace = TRUE), 8, 8), 500, 0, 3, FALSE, 0, 1e-4)
})


testthat::test_that("the number of iterations is right just below and just above the change of the modes", {
  x = disc_and_waves(12)
  path = vmd_2d_reference(x, 500, 0, 3, FALSE, 0, 0, max_iter = 40)
  largest = pmax(path$u_diff, path$omega_diff)
  testthat::expect_true(all(largest[5:14] < 1))                    # for tol >= 2 no iteration is done
  for (m in c(5, 8, 11, 14)) {
    first_at_or_below = function(tol) which(largest <= tol)[1]
    above = largest[m] * (1 + 1e-6)
    below = largest[m] * (1 - 1e-6)
    testthat::expect_identical(dim(vmd(x, 500, 0, 3, FALSE, 0, above)$omega)[1], first_at_or_below(above) + 1L)
    testthat::expect_identical(dim(vmd(x, 500, 0, 3, FALSE, 0, below)$omega)[1], first_at_or_below(below) + 1L)
  }
})


testthat::test_that("the 2-dimensional case is right at the bounds of 'tol'", {
  x = disc_and_waves(8)
  testthat::expect_identical(dim(vmd(x, 500, 0, 2, FALSE, 0, 0)$omega)[1], 3000L)                  # below eps: never converges
  testthat::expect_identical(dim(expect_same_vmd_2d(x * 1e-9, 500, 0, 2, FALSE, 0, 1.9)$res$omega)[1], 2L)     # one iteration
  for (tol in c(2, 3)) {                                                                        # tol + eps == tol: no iteration
    res = vmd(x, 500, 0, 2, FALSE, 0, tol)
    testthat::expect_identical(dim(res$omega)[1], 1L)
    testthat::expect_true(all(res$u == 0))
  }
})


testthat::test_that("missing and infinite values of an image still give an error and the input is not modified", {
  x = disc_and_waves(8)
  for (bad in c(NA, NaN, Inf, -Inf)) {
    testthat::expect_error(vmd(replace(x, 5, bad), 500, 0, 2, FALSE, 0, 1e-4), "missing values")
  }
  before = x + 0
  vmd(x, 500, 0.1, 2, FALSE, 0, 1e-2)
  testthat::expect_identical(x, before)
})


testthat::test_that("the 2-dimensional results do not depend on the number of threads", {
  dll = unclass(getLoadedDLLs()[["VMDecomp"]])$path
  run = function(threads) {
    script = tempfile(fileext = ".R")
    out = tempfile(fileext = ".rds")
    vars = c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "R_LIBS")
    old = Sys.getenv(vars, unset = NA)
    on.exit({
      unlink(c(script, out))
      Sys.unsetenv(vars[is.na(old)])
      if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
    })
    writeLines(c("loadNamespace('Rcpp')",
                 sprintf("dll = dyn.load(%s)", encodeString(dll, quote = "\"")),
                 "set.seed(1); m = matrix(rnorm(400), 20, 20)",
                 "res = .Call(getNativeSymbolInfo('_VMDecomp_vmd_2d', dll), m, 1000, 0, 3, FALSE, 0, 1e-2, FALSE)",
                 sprintf("saveRDS(res, %s)", encodeString(out, quote = "\""))), script)
    Sys.unsetenv("OMP_THREAD_LIMIT")
    Sys.setenv(OMP_NUM_THREADS = threads, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    status = system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)), stdout = FALSE, stderr = FALSE)
    if (status != 0 || !file.exists(out)) stop("the R process with the compiled code failed")
    readRDS(out)
  }
  testthat::expect_identical(run(1), run(4))
})
