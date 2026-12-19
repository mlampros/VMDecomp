
[![R-CMD-check](https://github.com/mlampros/VMDecomp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mlampros/VMDecomp/actions/workflows/R-CMD-check.yaml)
[![docs: passing](https://img.shields.io/badge/docs-passing-success.svg)](https://mlampros.github.io/VMDecomp/reference/index.html)
[![CRAN_Status_Badge](http://www.r-pkg.org/badges/version/VMDecomp)](http://cran.r-project.org/package=VMDecomp)
[![Downloads](http://cranlogs.r-pkg.org/badges/grand-total/VMDecomp?color=blue)](http://www.r-pkg.org/pkg/VMDecomp)
[![](https://img.shields.io/docker/automated/mlampros/vmdecomp.svg)](https://hub.docker.com/r/mlampros/vmdecomp)
[![status](https://tinyverse.netlify.app/badge/VMDecomp)](https://CRAN.R-project.org/package=VMDecomp)


## VMDecomp

<br>

The **VMDecomp** R package is the *RcppArmadillo* implementation of the ["Variational Mode Decomposition" Matlab code](https://math.montana.edu/dzosso/code/) in R. More details on the functionality of VMDecomp can be found in the package [Documentation](https://mlampros.github.io/VMDecomp/reference/index.html), [Vignette](https://mlampros.github.io/VMDecomp/articles/variatonal_mode_decomposition.html) and [blog post](http://mlampros.github.io/2022/06/11/variatonal_mode_decomposition/).

<br>

### Examples:

<br>

**Variational Mode Decomposition** (including residuals)

<br>

```R

require(VMDecomp)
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
              
imfs = data.table::data.table(arr_vmd$u)
colnames(imfs) = glue::glue("IMF_{1:ncol(imfs)}")
imfs$residual = rowSums(imfs) - vec_arrhythmia

round(imfs, digits = 5)

#           IMF_1    IMF_2    IMF_3   IMF_4   IMF_5    IMF_6    IMF_7    IMF_8    IMF_9 residual
#           <num>    <num>    <num>   <num>   <num>    <num>    <num>    <num>    <num>    <num>
#     1: -0.06946  0.07815  0.13349 0.14033 0.10377  0.05635 -0.00111 -0.09664 -0.00696 -0.01209
#     2: -0.06970  0.07749  0.13193 0.13699 0.09925  0.05238 -0.00035 -0.07671 -0.01098 -0.00969
#     3: -0.07015  0.07623  0.12890 0.13049 0.09050  0.04485  0.00114 -0.04077 -0.01492 -0.00373
#     4: -0.07068  0.07452  0.12460 0.12116 0.07815  0.03454  0.00335  0.00410 -0.01298  0.00675
#     5: -0.07109  0.07257  0.11932 0.10950 0.06302  0.02252  0.00616  0.04901 -0.00153  0.01948
#    ---                                                                                        
#  9996: -0.07000 -0.13129 -0.24764 0.18781 0.03458 -0.07385  0.00080  0.03816  0.01363  0.01220
#  9997: -0.06979 -0.13307 -0.25526 0.21203 0.03495 -0.11268  0.05854 -0.00467  0.01418  0.00423
#  9998: -0.06951 -0.13427 -0.26085 0.23095 0.03524 -0.14389  0.10960 -0.04600  0.00801 -0.00571
#  9999: -0.06934 -0.13508 -0.26461 0.24383 0.03532 -0.16584  0.14750 -0.07863 -0.00088 -0.00772
# 10000: -0.06932 -0.13555 -0.26656 0.25029 0.03526 -0.17724  0.16758 -0.09668 -0.00725  0.00053

```

<br>

**Estimation of the K-modes Parameter** (*correlation threshold* of 0.1 and a *minimum K* of 2)

<br>

```R

require(VMDecomp)
data(arrhythmia)

default_vmd_params = list(alpha = 2000,
                          tau = 0,
                          DC = FALSE,
                          init = 1,
                          tol = 1e-6)

res_k = estimate_k_modes(signal_1d = arrhythmia[['MLII']],
                         cor_thresh = 0.1,
                         default_vmd_params = default_vmd_params,
                         min_K = 2,
                         seed = 1,
                         verbose = TRUE)
                         
# VMD based on a K of '2' will be computed ... 
# VMD based on a K of '3' will be computed ... 
# VMD based on a K of '4' will be computed ... 
# VMD based on a K of '5' will be computed ... 
# VMD based on a K of '6' will be computed ... 
# VMD based on a K of '7' will be computed ... 
# VMD based on a K of '8' will be computed ... 
# VMD based on a K of '9' will be computed ... 
# Optimal K parameter: '8'  Pre-specified correlation coefficient threshold: '0.1'
# Elapsed time: 0 hours and 1 minutes and 19 seconds.

res_k
# [1] 8

```

<br>

### Installation:

<br>

To install the package from CRAN use, 

```R
install.packages("VMDecomp")

```
<br>

or download the latest version from Github using the *pak* package,

<br>

```R
pak::pak('mlampros/VMDecomp')

```

<br>

#### **Docker Image**

<br>

**Docker images** of the *VMDecomp* package are available to download from my [dockerhub](https://hub.docker.com/r/mlampros/vmdecomp) account. The images come with *Rstudio* and the *R-development* version (latest) installed. The whole process was tested on Ubuntu 18.04. To **pull** & **run** the image do the following,

<br>

```R

docker pull mlampros/vmdecomp:rstudiodev

docker run -d --name rstudio_dev -e USER=rstudio -e PASSWORD=give_here_your_password --rm -p 8787:8787 mlampros/vmdecomp:rstudiodev

```

<br>

The user can also **bind** a home directory / folder to the image to use its files by specifying the **-v** command,

<br>

```R

docker run -d --name rstudio_dev -e USER=rstudio -e PASSWORD=give_here_your_password --rm -p 8787:8787 -v /home/YOUR_DIR:/home/rstudio/YOUR_DIR mlampros/vmdecomp:rstudiodev


```

<br>

The **USER** defaults to *rstudio* but you have to give your **PASSWORD** of preference (see [rocker-project.org](https://rocker-project.org/) for more information).

<br>

Open your web-browser and depending where the docker image was *build / run* give, 

<br>

**1st. Option** on your personal computer,

<br>

```R
http://0.0.0.0:8787 

```

<br>

**2nd. Option** on a cloud instance, 

<br>

```R
http://Public DNS:8787

```

<br>

to access the Rstudio console in order to give your username and password.

<br>

### **Similar Projects:**

* https://github.com/vrcarva/vmdpy   (*Variational Mode Decomposition in Python*)
* https://github.com/helske/Rlibeemd  (*ensemble empirical mode decomposition (EEMD) and its complete variant (CEEMDAN)*) 

<br>

### **Citation:**

If you use the **VMDecomp** R package in your paper or research please cite both **VMDecomp** and the **original articles / software** `https://CRAN.R-project.org/package=VMDecomp`:

<br>

```R
@Manual{,
  title = {{VMDecomp}: Variational Mode Decomposition using R},
  author = {Lampros Mouselimis},
  year = {2026},
  note = {R package version 1.0.3},
  url = {https://CRAN.R-project.org/package=VMDecomp},
}
```

<br>
