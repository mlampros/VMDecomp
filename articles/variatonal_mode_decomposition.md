# Variational Mode Decomposition (VMD)

The **VMDecomp** R package is an *RcppArmadillo* implementation of the
Matlab Code for *Variational Mode Decomposition* (1- and 2-dimensional)
based on the papers,

- “Variational Mode Decomposition” by K. Dragomiretskiy and D. Zosso in
  IEEE Transactions on Signal Processing, vol. 62, no. 3, pp. 531-544,
  Feb.1, 2014, <https://doi.org/10.1109/TSP.2013.2288675>
- “Two-Dimensional Variational Mode Decomposition” by Dragomiretskiy,
  K., Zosso, D. (2015), In: Tai, XC., Bae, E., Chan, T.F., Lysaker, M.
  (eds) Energy Minimization Methods in Computer Vision and Pattern
  Recognition. EMMCVPR 2015. Lecture Notes in Computer Science,
  vol 8932. Springer, <https://dx.doi.org/10.1007/978-3-319-14612-6_15>

The Matlab code is available to download in the Author’s website
(<https://math.montana.edu/dzosso/code/>).

## Example Use Cases

VMD has been used in many scientific areas with true or synthetic data.
I’ll explain the functionality of the *VMDecomp* R package using two
simple use cases.

### Noise Removal (1-Dimensional VMD)

In the Authors’ paper “Variational Mode Decomposition” (page 13 / 16) is
mentioned, *“A ‘clean’ electrocardiogram (ECG) signal can be
reconstructed by summing all but the first and last VMD modes, thus
discarding the low-frequency baseline oscillation and most of the
high-frequency noise.”* I’ll use the *‘arrhythmia’* data (especially the
first column which corresponds to the *modified limb lead II (MLII)*)
for this purpose. This same example appears also online *Matlab
Mathworks* (`https://www.mathworks.com/help/wavelet/ref/vmd.html`).

``` r


require(VMDecomp)
require(glue)

data(arrhythmia)

alpha = 2000       # moderate bandwidth constraint
tau = 0            # noise-tolerance (no strict fidelity enforcement)
K = 9              # 9 modes
DC = FALSE         # no DC part imposed
init = 1           # initialize omegas uniformly
tol = 1e-6

vec_arrhythmia = arrhythmia[['MLII']]

set.seed(1)
arr_vmd = vmd(data = vec_arrhythmia, 
              alpha = alpha,
              tau = tau, 
              K = K, 
              DC = DC,
              init = init, 
              tol = tol,
              verbose = TRUE)

# 1-dimensional VMD starts ...
# --------------------------------
# The 1-dimensional VMD starts ...
# --------------------------------
# Iteration: 10   uDiff: 2.28024
# Iteration: 20   uDiff: 1.05777
# Iteration: 30   uDiff: 0.515047
# Iteration: 40   uDiff: 0.346114
# Iteration: 50   uDiff: 0.277273
# Iteration: 60   uDiff: 0.240478
# Iteration: 70   uDiff: 0.212126
# Iteration: 80   uDiff: 0.20821
# Iteration: 90   uDiff: 0.196179
# ...............
# Iteration: 470   uDiff: 0.00728391
# Iteration: 480   uDiff: 0.00698528
# Iteration: 490   uDiff: 0.00663912
# Iteration: 500   uDiff: 0.00629761
# -----------------------------------------
# The algorithm converged in iteration: 500
# -----------------------------------------
# Elapsed time: 0 hours and 0 minutes and 19 seconds. 


str(arr_vmd)
# List of 3
#  $ u    : num [1:10000, 1:9] -0.0695 -0.0697 -0.0702 -0.0707 -0.0711 ...
#  $ u_hat: cplx [1:10000, 1:9] 0.000659+0i -0.003822+0.000505i -0.001984+0.00085i ...
#  $ omega: num [1:500, 1:9] 0 0.00561 0.00595 0.00596 0.00586 ...


op <- par(mfrow = c(3, K/3))

for (item in K:1) {
  item_mode = glue::glue("IMF {K-item+1}")
  plot(x = arr_vmd$u[, item], type = 'l', main = item_mode, xlab = 'Time', ylab = '')
}
```

![](Imf_multiplot.jpeg)

  

The previous plot shows the intrinsic mode functions (IMF’s). Based on
the Authors’ statement if we exclude the first and last Modes (IMF’s)
we’ll receive a noise-free ECG,

``` r


imfs_noise_free = rowSums(arr_vmd$u[, -c(1,K)])

op <- par(mfrow = c(1,1))

plot(x = vec_arrhythmia, type = 'l', col = "blue", xlab = 'Time', ylab = 'Signal')
lines(x = imfs_noise_free, col = "orange")
legend("topright", 
       legend = c("Original ECG", "Clean ECG"),
       col = c("blue", "orange"), 
       lty = 1:2, 
       cex = 0.8)
```

![](noise_free_ECG.jpeg)

### Synthetic image segmentation (2-Dimensional VMD)

To explain the functionality of the *“vmd()”* R function for
2-dimensional data I’ll load the synthetic image used in section 3.1 of
the Authors’ second paper where it’s mentioned,

*“The synthetic image is a composition of spatially overlapping basic
shapes, more precisely six ellipses and a rectangle, with frequency
patterns varying in both periodicity and direction… The spectrum is
ideal for segmentation due to modes being deliberately both well
isolated and narrow-banded. The resolution of the synthetic image is 256
x 256 and the experiment was run with parameters Alpha = 1000 and K = 5.
This experiment converged in 520 iterations which took 45 seconds on a
standard PC. The algorithm has no problems in accuracy nor timeliness in
segmenting the image into its five constituent sub-images. The first is
the DC component of the image - a solid ellipse and rectangle, while the
four remaining decompositions show clear separation of the patterned
ellipses. Due to the solid pieces having sharp edges, their spectra are
not band limited, and only smoothed versions are recovered.”*

``` r


require(R.matlab)
require(OpenImageR)

pth_texture = system.file('Matlab', 'VMD_2D', 'texture.mat', package = 'VMDecomp')
data = R.matlab::readMat(pth_texture)
data = data$f
dim(data)
# [1] 256 256

alpha = 1000       # bandwidth constraint
tau = 0.25         # Lagrangian multipliers dual ascent time step
K = 5              # number of modes
DC = TRUE          # includes DC part (first mode at DC)
init = 1           # initialize omegas randomly, may need multiple runs!
tol = 1e-7         # tolerance (for convergence)

set.seed(2)
res_2d = vmd(data = data,
             alpha = alpha,
             tau = tau,
             K = K,
             DC = DC,
             init = init,
             tol = tol,
             verbose = TRUE)

# --------------------------------
# The 2-dimensional VMD starts ...
# --------------------------------
# Iteration: 10  uDiff: 10513.1  omegaDiff: 0.00012395
# Iteration: 20  uDiff: 5.92034  omegaDiff: 1.15039e-09
# Iteration: 30  uDiff: 0.506093  omegaDiff: 4.14469e-10
# Iteration: 40  uDiff: 0.0610519  omegaDiff: 1.45234e-10
# Iteration: 50  uDiff: 0.0144379  omegaDiff: 6.399e-11
# Iteration: 60  uDiff: 0.00570377  omegaDiff: 3.33701e-11
# Iteration: 70  uDiff: 0.00273038  omegaDiff: 1.87647e-11
# Iteration: 80  uDiff: 0.00140318  omegaDiff: 1.08343e-11
# Iteration: 90  uDiff: 0.000750211  omegaDiff: 6.30121e-12
# ............
# Iteration: 320  uDiff: 2.35496e-07  omegaDiff: 2.72126e-16
# Iteration: 330  uDiff: 2.04114e-07  omegaDiff: 2.63239e-16
# Iteration: 340  uDiff: 1.77893e-07  omegaDiff: 2.57403e-16
# Iteration: 350  uDiff: 1.5579e-07  omegaDiff: 2.53218e-16
# Iteration: 360  uDiff: 1.37014e-07  omegaDiff: 2.4994e-16
# Iteration: 370  uDiff: 1.20958e-07  omegaDiff: 2.47179e-16
# Iteration: 380  uDiff: 1.0715e-07  omegaDiff: 2.44742e-16
# -----------------------------------------
# The algorithm converged in iteration: 386
# -----------------------------------------
# Elapsed time: 0 hours and 1 minutes and 37 seconds.

end_dims = dim(res_2d$u)[3]
str(res_2d)
# List of 3
#  $ u    : num [1:256, 1:256, 1:5] 3.17e-05 1.80e-05 -3.27e-06 -3.17e-05 -6.32e-05 ...
#  $ u_hat: cplx [1:256, 1:256, 1:5] 0.000921+0i -0.000755-0.000374i 0.000881-0.000359i ...
#  $ omega: num [1:386, 1:2, 1:5] 0 0 0 0 0 0 0 0 0 0 ...
```

  

To the output IMF’s I’ll also include the input image and then I’ll
visualize all images in a multi-plot to verify that each IMF represents
a different shape of the input image,

``` r


res_2d_lst = lapply(1:end_dims, function(x) res_2d$u[,, x])
res_2d_lst = append(res_2d_lst, list(data), after = 0)
str(res_2d_lst)
# List of 6
#  $ : num [1:256, 1:256] 0 0 0 0 0 0 0 0 0 0 ...
#  $ : num [1:256, 1:256] 3.17e-05 1.80e-05 -3.27e-06 -3.17e-05 -6.32e-05 ...
#  $ : num [1:256, 1:256] -4.38e-05 -3.06e-05 -1.21e-05 2.30e-05 5.99e-05 ...
#  $ : num [1:256, 1:256] -3.33e-07 2.63e-06 9.19e-07 2.04e-06 1.49e-07 ...
#  $ : num [1:256, 1:256] 3.54e-06 1.20e-06 2.19e-06 -2.28e-08 5.57e-07 ...
#  $ : num [1:256, 1:256] 6.62e-06 9.17e-06 1.15e-05 8.92e-06 1.49e-06 ...


init_plt = OpenImageR::GaborFeatureExtract$new()
mlt_plt = init_plt$plot_multi_images(list_images = res_2d_lst, 
                                     par_ROWS = 3, 
                                     par_COLS = 2, 
                                     axes = TRUE,
                                     titles = c("Input Image", glue::glue("Imf_{1:end_dims}")))
```

![](multiplot_2D.png)
