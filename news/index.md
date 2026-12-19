# Changelog

## VMDecomp 1.0.3

- I fixed the stopping rule of the 2-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) for
  `K` \>= 2: only the first mode was compared with `tol`, now the change
  of all modes is, as in the Matlab code. The number of iterations, and
  with it the results, can change for these inputs.
- I removed the `SystemRequirements` from the DESCRIPTION file.
- I fixed the 1-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) for
  `tau` \> 0 and `K` \>= 2: the Lagrange multiplier had the wrong sign
  for all modes except for the first one, therefore the modes could
  become extremely large. The results change for these inputs.
- The 1-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) now
  returns the modes of the last iteration, as the Matlab code does.
  Before, it returned the modes of the previous iteration (all 0 if the
  algorithm stopped after one iteration). All 1-dimensional results can
  change slightly, and
  [`estimate_k_modes()`](https://mlampros.github.io/VMDecomp/reference/estimate_k_modes.md)
  can be affected too.
- In the 1-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) a mode
  that is exactly 0 (for instance the second mode of a constant signal)
  now keeps its previous center frequency. Before, `omega` contained
  `NaN` for such a mode. Other results do not change because of this.
- The 1-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) now
  gives a clear error if `K` is 0 (or a value between 0 and 1, which is
  truncated to 0). Before, the message was about an index that is out of
  bounds.
- The 1-dimensional
  [`vmd()`](https://mlampros.github.io/VMDecomp/reference/vmd.md) needs
  much less memory and time, because it does not keep the modes of all
  iterations anymore.
- The package does not start OpenMP threads anymore, which slowed down
  small inputs considerably (large images can be somewhat slower).

## VMDecomp 1.0.2

CRAN release: 2025-09-15

- I updated the `Makevars` and `Makevars.win` files by adding
  `-DARMA_USE_CURRENT` (see issue:
  <https://github.com/RcppCore/RcppArmadillo/issues/476>)
- I removed the “CXX_STD = CXX11” from the “Makevars” files, and the
  “\[\[Rcpp::plugins(cpp11)\]\]” from the “vmd.cpp” file due to the
  following NOTE from CRAN, “NOTE Specified C++11: please drop
  specification unless essential” (see also:
  <https://www.tidyverse.org/blog/2023/03/cran-checks-compiled-code/#note-regarding-systemrequirements-c11>)

## VMDecomp 1.0.1

CRAN release: 2022-07-04

- I’ve added the *estimate_K()* function (Correlation Coefficient
  Method) which is based on the paper
  <https://doi.org/10.1155/2020/8304903>

## VMDecomp 1.0.0

CRAN release: 2022-06-09
