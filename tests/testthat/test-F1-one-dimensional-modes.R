
# Reference for the 1-dimensional case: the authors' Matlab code (inst/Matlab/VMD/VMD.m), written in base R,
# with the sum of the other modes computed anew for each mode. 'omega_start' replaces the random start values of init = 2.
# An odd length is mirrored as the package does it (the Matlab code expects an even length).

vmd_1d_reference = function(x, alpha, tau, K, DC, init, tol, omega_start = NULL) {

  n_x = length(x)
  h = n_x %/% 2
  f = c(x[h:1], x[seq_len(2 * h)], x[n_x:(3 * h - n_x + 1)])
  len = 2 * n_x
  freqs = (1:len) / len - 0.5 - 1 / len
  pos = (n_x + 1):len                                        # the frequencies >= 0
  fft_shift = function(v) v[c((ceiling(length(v) / 2) + 1):length(v), 1:ceiling(length(v) / 2))]
  f_hat = fft_shift(stats::fft(f))
  f_hat[1:n_x] = 0

  N = 500
  u_hat = array(0i, c(len, K, 2))                            # [, , 1] = iterate n, [, , 2] = iterate n + 1
  omega = matrix(0, N, K)
  if (init == 1) omega[1, ] = (0.5 / K) * (seq_len(K) - 1)
  if (init == 2) omega[1, ] = omega_start
  if (DC) omega[1, 1] = 0
  lambda = complex(len)
  u_diff = tol + .Machine$double.eps
  n = 1

  while (u_diff > tol && n < N) {
    for (k in seq_len(K)) {
      others = complex(len)
      for (j in seq_len(K)) {
        if (j < k) others = others + u_hat[, j, 2]
        if (j > k) others = others + u_hat[, j, 1]
      }
      u_hat[, k, 2] = (f_hat - others - lambda / 2) / (1 + alpha * (freqs - omega[n, k])^2)
      if (k > 1 || !DC) {
        power = Mod(u_hat[pos, k, 2])^2
        omega[n + 1, k] = sum(freqs[pos] * power) / sum(power)
      }
    }
    lambda = lambda + tau * (rowSums(u_hat[, , 2, drop = FALSE]) - f_hat)
    u_diff = .Machine$double.eps + sum(Mod(u_hat[, , 2] - u_hat[, , 1])^2) / len
    u_hat[, , 1] = u_hat[, , 2]
    n = n + 1
  }

  u = u_spec = NULL
  for (k in seq_len(K)) {
    full = complex(len)
    full[pos] = u_hat[pos, k, 1]
    full[(n_x + 1):2] = Conj(u_hat[pos, k, 1])
    full[1] = Conj(full[len])
    mode = Re(stats::fft(full[c(pos, 1:n_x)], inverse = TRUE)) / len
    mode = mode[(h + 1):(h + n_x)]
    u = cbind(u, mode)
    u_spec = cbind(u_spec, Conj(fft_shift(stats::fft(mode))))
  }
  list(u = unname(u), u_hat = unname(u_spec), omega = omega[seq_len(n), , drop = FALSE])
}

expect_same_vmd = function(x, alpha, tau, K, DC, init, tol, omega_start = NULL, tolerance = 1e-8) {
  res = vmd(x, alpha, tau, K, DC, init, tol)
  ref = vmd_1d_reference(x, alpha, tau, K, DC, init, tol, omega_start)
  info = paste0("n = ", length(x), ", tau = ", tau, ", K = ", K, ", DC = ", DC, ", init = ", init, ", tol = ", tol)
  scale = max(abs(x))
  testthat::expect_identical(dim(res$omega), dim(ref$omega), info = info)
  testthat::expect_lt(max(abs(res$u - ref$u)) / scale, tolerance, label = paste("difference of u,", info))
  testthat::expect_lt(max(Mod(res$u_hat - ref$u_hat)) / (scale * length(x)), tolerance, label = paste("difference of u_hat,", info))
  if (identical(dim(res$omega), dim(ref$omega))) {
    testthat::expect_lt(max(abs(res$omega - ref$omega)), tolerance, label = paste("difference of omega,", info))
  }
  invisible(res)
}

three_cosines = function(n) {
  set.seed(1)
  t = seq_len(n) / n
  cos(2 * pi * 2 * t) + 0.25 * cos(2 * pi * 24 * t) + 0.06 * cos(2 * pi * 60 * t) + 0.05 * stats::rnorm(n)
}

# Runs 'code' in a new R process with the compiled code of the package that is being tested ('dll'), so that the
# number of threads and the peak memory belong to this code only. Returns the value of 'code'.

run_in_new_process = function(code, threads) {
  dll = unclass(getLoadedDLLs()[["VMDecomp"]])$path
  script = tempfile(fileext = ".R")
  out = tempfile(fileext = ".rds")
  vars = c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "R_LIBS")
  old = Sys.getenv(vars, unset = NA)
  on.exit({
    unlink(c(script, out))
    Sys.unsetenv(vars[is.na(old)])
    if (any(!is.na(old))) do.call(Sys.setenv, as.list(old[!is.na(old)]))
  })
  writeLines(c("loadNamespace('Rcpp')",
               sprintf("dll = dyn.load(%s)", encodeString(dll, quote = "\"")),
               "run_1d = getNativeSymbolInfo('_VMDecomp_vmd_1d', dll)",
               "run_2d = getNativeSymbolInfo('_VMDecomp_vmd_2d', dll)",
               "n_threads = function() length(dir('/proc/self/task'))",
               "peak_mb = function() as.numeric(gsub('[^0-9]', '', grep('VmHWM', readLines('/proc/self/status'), value = TRUE))) / 1024",
               code,
               sprintf("saveRDS(result, %s)", encodeString(out, quote = "\""))), script)
  Sys.unsetenv("OMP_THREAD_LIMIT")
  Sys.setenv(OMP_NUM_THREADS = threads, OPENBLAS_NUM_THREADS = 1, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  status = system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)), stdout = FALSE, stderr = FALSE)
  if (status != 0 || !file.exists(out)) stop("the R process with the compiled code failed")
  readRDS(out)
}


testthat::test_that("the 1-dimensional modes equal the reference for tau = 0 and tau > 0", {
  x = three_cosines(200)
  for (tau in c(0, 1e-3, 0.1, 0.5)) {
    for (K in 1:4) expect_same_vmd(x, 2000, tau, K, FALSE, 1, 1e-6)
  }
})


testthat::test_that("the sum of the modes stays close to the signal for tau > 0", {
  data("arrhythmia", package = "VMDecomp", envir = environment())
  x = arrhythmia[["MLII"]][1:1000]
  for (K in 2:3) {
    res = vmd(x, 2000, 0.1, K, FALSE, 1, 1e-6)
    testthat::expect_lt(max(abs(res$u)), 2 * max(abs(x)))
    testthat::expect_lt(sqrt(mean((rowSums(res$u) - x)^2)), 0.1 * stats::sd(x))
  }
})


testthat::test_that("the modes of the last iteration are returned, also after a single iteration", {
  x = three_cosines(200)
  one = expect_same_vmd(x * 1e-6, 2000, 0, 3, FALSE, 1, 1e-6)
  testthat::expect_identical(nrow(one$omega), 2L)
  testthat::expect_gt(max(abs(one$u)), 0.5 * max(abs(x * 1e-6)))

  for (tol in c(1e-2, 1e-4, 1e-9)) expect_same_vmd(x, 2000, 0, 3, FALSE, 1, tol)
})


testthat::test_that("the number of iterations is right at the bounds of 'tol'", {
  x = three_cosines(60)
  testthat::expect_identical(nrow(expect_same_vmd(x, 2000, 0, 2, FALSE, 1, 0)$omega), 500L)           # below eps: never converges
  testthat::expect_identical(nrow(expect_same_vmd(x * 1e-9, 2000, 0, 2, FALSE, 1, 1.9)$omega), 2L)    # tol < 2: one iteration
  for (tol in c(2, 3)) {                                                                             # tol + eps == tol: no iteration
    res = expect_same_vmd(x, 2000, 0, 2, FALSE, 1, tol)
    testthat::expect_identical(nrow(res$omega), 1L)
    testthat::expect_true(all(res$u == 0))
  }
  testthat::expect_error(vmd(x, 2000, 0, 2, FALSE, 1, NA_real_))
})


testthat::test_that("the 1-dimensional modes equal the reference for DC, init, odd lengths, ties and many modes", {
  for (n in c(60, 61)) {
    x = three_cosines(n)
    for (DC in c(FALSE, TRUE)) {
      for (init in 0:1) {
        for (tau in c(0, 0.1)) expect_same_vmd(x, 500, tau, 3, DC, init, 1e-6)
      }
    }
  }
  set.seed(2)
  expect_same_vmd(sample(c(1, 2, 2, 5), 40, replace = TRUE), 500, 0.1, 3, FALSE, 1, 1e-6)
  expect_same_vmd(as.numeric(1:2), 500, 0.1, 2, FALSE, 1, 1e-6)
  for (K in 11:12) expect_same_vmd(three_cosines(12), 500, 0.1, K, FALSE, 1, 1e-6)

  x = three_cosines(60)
  set.seed(3)
  res = vmd(x, 500, 0.1, 3, FALSE, 2, 1e-6)
  set.seed(3)
  expect_same_vmd(x, 500, 0.1, 3, FALSE, 2, 1e-6, omega_start = res$omega[1, ])
})


testthat::test_that("missing and infinite values still give an error and the input is not modified", {
  x = three_cosines(60)
  for (bad in c(NA, NaN, Inf, -Inf)) {
    testthat::expect_error(vmd(replace(x, 5, bad), 2000, 0, 2, FALSE, 1, 1e-6), "missing values")
  }
  before = x + 0
  vmd(x, 2000, 0.1, 2, FALSE, 1, 1e-6)
  testthat::expect_identical(x, before)
})


testthat::test_that("the results do not depend on the number of threads and no thread is started", {
  testthat::skip_if_not(dir.exists("/proc/self/task"))
  code = c("set.seed(1); x = cos(2 * pi * 4 * (1:1000) / 1000) + 0.1 * rnorm(1000); m = matrix(rnorm(400), 20, 20)",
           "before = n_threads()",
           "res = list(.Call(run_1d, x, 2000, 0.1, 3, FALSE, 1, 1e-2, FALSE), .Call(run_2d, m, 1000, 0.1, 2, FALSE, 0, 1e-2, FALSE))",
           "result = list(res = res, started = n_threads() - before)")
  one = run_in_new_process(code, threads = 1)
  several = run_in_new_process(code, threads = 4)
  testthat::expect_identical(one$res, several$res)
  testthat::expect_equal(several$started, 0)
})


testthat::test_that("the iterates of the 1-dimensional case are not all kept in memory", {
  testthat::skip_if_not(file.exists("/proc/self/status"))
  code = c("x = cos(2 * pi * 4 * (1:8000) / 8000)",
           ".Call(run_1d, x[1:10], 2000, 0, 3, FALSE, 1, 1, FALSE)",
           "before = peak_mb()",
           ".Call(run_1d, x, 2000, 0, 3, FALSE, 1, 1, FALSE)",
           "result = peak_mb() - before")
  testthat::expect_lt(run_in_new_process(code, threads = 1), 100)       # all 500 iterates need 488 MB
})
