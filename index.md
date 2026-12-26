# sdarr

The sdarr-package provides a R implementation of the algorithm for Slope
Determination by Analysis of Residuals (SDAR) as standardized in [ASTM
E3076-18](https://doi.org/10.1520/E3076-18).  
It allows for automated and objective linear-fitting of mechanical
test-data. See a detailed description of the algorithm in the [NIST
Technical Note 2050 by E. Lucon](https://doi.org/10.6028/NIST.TN.2050)
or in [Graham & Adler (2011)](https://doi.org/10.1520/JTE103038).

The standard algorithm is implemented in
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md). For
very large test records,
[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
accelerates finding the optimum region for the final linear regression
by deterministic sub-sampling.
[`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
finds an estimate for the optimum region by random sub-sampling within
the normalized range of the test-data.

Yield point and hardening of ductile materials can be determined by
Ramberg-Osgood fitting. Data can be evaluated in terms of engineering or
true stress and strain, e.g. to get material parameters for finite
element analysis.

## Installation

You can install the latest release version of sdarr from
[GitHub](https://github.com/soylentOrange/sdarr/releases/) with:

``` r

# install.packages("devtools")
devtools::install_github("soylentOrange/sdarr@*release")
```

You can install the development version of sdarr from
[GitHub](https://github.com/soylentOrange/sdarr/) with:

``` r

# install.packages("devtools")
devtools::install_github("soylentOrange/sdarr")
```

## Examples

### Standard SDAR-algorithm

A basic example of using
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) on a
synthetic data set, which is based on the properties of aluminium (EN
AW-6060-T66). A toe-region and a non-zero intercept are added to make
the test data less boring.

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
analyzes the data and will give a small report as a message. It should
confirm the Young’s-modulus of 69 GPa and an intercept of 10 MPa.

``` r

library(sdarr)

# Synthesize a test record resembling EN AW-6060-T66
Al_6060_T66 <- synthesize_test_data(
  slope = 69000, yield.y = 160,
  ultimate.y = 215, ultimate.x = 0.08,
  offset = 10,
  toe.start.y = 3, toe.end.y = 15,
  toe.start.slope = 13600
)

# Analyze the test record
Al_6060_T66.result <- sdar(Al_6060_T66,
  x = strain, y = stress)
#> Determination of Slope in the Linear Region of a Test Record:
#> SDAR-algorithm
#>   Data Quality Metric: Digital Resolution
#>     x
#>       Relative x-Resolution:   0.333333333333333
#>       % at this resolution:    0
#>       % in zeroth bin:         100
#>       --> pass
#>     y
#>       Relative y-Resolution:   0.333333333333333
#>       % at this resolution:    0.802139037433155
#>       % in zeroth bin:         99.1978609625668
#>       --> pass
#>   Data Quality Metric: Noise
#>     x
#>       Relative x-Noise:        1.10082740397172e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0713471822005224
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.00477988028977647
#>       Number of Points:        43
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00592534913613454
#>       Number of Points:        43
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.83355611892141
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68997.7145046746 MPa
#>       True Intercept:          10.0009198797024 MPa
#>       y-Range:                 24.1469816272966 MPa - 81.0892388451444 MPa
```

![](reference/figures/README-example-sdar-1.png)

### Report

[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
creates a report with all information required by ASTM E3076-18, which
can be printed or written to a file (txt, md, html, pdf, or docx). When
the package [report](https://easystats.github.io/report/) is loaded,
`report()` can be used as well.

``` r

sdar_report(Al_6060_T66.result, specimen = "EN AW-6060-T66 (synthetic)", lab = "My Lab")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-18)
#> 
#> Lab:      My Lab
#> Date:     2026-12-26
#> Specimen: EN AW-6060-T66 (synthetic)
#> 
#> Digital Resolution
#>   Relative x-resolution                 0.33              (<= 1)      PASS
#>   Bin number z (x)                      1
#>   % at this resolution (x)              0.0
#>   % in zeroth bin (x)                   100.0
#>   Relative y-resolution                 0.33              (<= 1)      PASS
#>   Bin number z (y)                      1
#>   % at this resolution (y)              0.8
#>   % in zeroth bin (y)                   99.2
#> 
#> Noise
#>   Relative x-noise                      0.000             (<= 1)      PASS
#>   Relative y-noise                      0.071             (<= 1)      PASS
#> 
#> Curvature
#>   1st Quartile relative residual slope  0.005             (-1 to 1)   PASS
#>   1st Quartile number of points         43                (>= 5)      PASS
#>   4th Quartile relative residual slope  -0.006            (-1 to 1)   PASS
#>   4th Quartile number of points         43                (>= 5)      PASS
#> 
#> Fit Range
#>   Relative fit range                    0.834             (<= 1)      PASS
#> 
#> Slope Determination Results
#>   Final slope                           68998 MPa
#>   True intercept                        10.001 MPa
#>   Lower y bound of fit range            24.147 MPa
#>   Upper y bound of fit range            81.089 MPa
#> 
#> Remarks
#> * All quality metrics passed.
#> * Procedure according to ASTM E3076-18.
#> * The offset point was set to 15 % of the maximum y-value.
#> * Analyzed with R-package sdarr, version 0.9.0.
```

### Yield point and Ramberg-Osgood fitting

[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
finds the yield point and the exponent of the Ramberg-Osgood equation
for tensile and bending tests, see
[`vignette("ramberg_osgood")`](https://soylentorange.github.io/sdarr/articles/ramberg_osgood.md).
Use
[`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
to create synthetic test data from given parameters.

``` r

Al_6060_T66.ro <- fit_ramberg_osgood(Al_6060_T66,
  x = strain, y = stress, verbose = FALSE,
  sdar.result = Al_6060_T66.result)
```

![](reference/figures/README-example-ramberg-osgood-1.png)

``` r


Al_6060_T66.ro$ramberg_osgood[c("yield.y", "exponent", "slope", "intercept")]
#>    yield.y exponent    slope intercept
#> 1 170.0005 13.12663 68997.71  10.00092
```

### Engineering vs. true stress and strain

Test data is typically given in engineering values, whereas finite
element software requires true values. The conversion is only valid for
homogeneous, uniaxial stress, so do not use it for force-displacement
data or bending tests.

``` r

Al_6060_T66.result_true <- sdar(Al_6060_T66,
  x = strain, y = stress, verbose = FALSE, plot = FALSE,
  definition.data = "engineering", definition.fit = "true")

# Young's modulus in terms of true stress and strain
Al_6060_T66.result_true$sdar$finalSlope
#> [1] 69154.1
#> attr(,"label")
#> [1] "MPa"
```

### Deterministic sub-sampling modification of the SDAR-algorithm

[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
evaluates windows on an equidistant grid first and refines the best ones
to single data points. Each of the linear regressions uses all data
within its window.

``` r

Al_6060_T66.result_downsample <- sdar_downsample(Al_6060_T66,
  x = strain, y = stress, verbose = FALSE, plot = FALSE)

Al_6060_T66.result_downsample$sdar$finalSlope
#> [1] 68997.71
#> attr(,"label")
#> [1] "MPa"
```

### Random sub-sampling modification of the SDAR-algorithm

A basic example of
[`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md),
a random sub-sampling modification of the SDAR-algorithm on a synthetic
data set, which is based on the properties of aluminium (EN
AW-6060-T66). A toe-region and a non-zero intercept are added to make
the test data less boring (see above).

[`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
analyzes the data for the optimum size of the fitting region via random
sub-sampling. It will give a small report as a message after finding the
optimum fit. It should confirm the Young’s-modulus of 69 GPa and an
intercept of 10 MPa. As the synthetic data set is noise-free (except for
quantization-noise), only one random sub-sampling run would do.

``` r

# set a random seed
set.seed(50041180)

# Analyze the test record
# (with enforced random sub-sampling)
Al_6060_T66.result_lazy <- sdar_lazy(Al_6060_T66,
  x = strain, y = stress, plot = FALSE, enforce_subsampling = TRUE)
#> Determination of Slope in the Linear Region of a Test Record:
#> Random sub-sampling modification of the SDAR-algorithm
#>   Random sub-sampling information:
#>       50 points of 376 points in the normalized range were used.
#>       0 % of the sub-samples passed the data quality checks.
#>       64 % of the sub-samples passed the fit quality checks.
#>       0 % of the sub-samples passed all quality checks.
#> 
#>   Data Quality Metric: Digital Resolution
#>     x
#>       Relative x-Resolution:   0.333333333333333
#>       % at this resolution:    0
#>       % in zeroth bin:         100
#>       --> pass
#>     y
#>       Relative y-Resolution:   0.333333333333333
#>       % at this resolution:    0.802139037433155
#>       % in zeroth bin:         99.1978609625668
#>       --> pass
#>   Data Quality Metric: Noise
#>     x
#>       Relative x-Noise:        1.10082740397172e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0713471822005224
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.00346858132036419
#>       Number of Points:        43
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00888395904508604
#>       Number of Points:        43
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.833748271092669
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68995.7451713168 MPa
#>       True Intercept:          10.001988910893 MPa
#>       y-Range:                 25.8398950131234 MPa - 82.7690288713911 MPa
```

### Plot Functions

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
[`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
will create diagnostic plots throughout calculations, which will only be
shown when requested (i.e. set `plot = TRUE` for showing a plot of the
final fit, or `plot.all = TRUE` for showing all additional diagnostic
plots). To have a plot drawn later, you can call the provided
plot-function from the results.

Use
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) to
get any of these plots as a
[ggplot2-graphic](https://ggplot2.tidyverse.org/),
e.g. `plotly::ggplotly(autoplot(result))` for an interactive plot. For
full control, tap the environment of the plot-functions, which are
[crated](https://github.com/r-lib/carrier).

``` r

# show plot of final fit using the plot function from the result (see above)
Al_6060_T66.result_lazy$plots$final.fit()
```

![](reference/figures/README-example-plot-fun-1.png)

``` r

# satisfy pipe addiction...
library(magrittr)
# make nice and shiny graphics with ggplot2...
library(ggplot2)

# plot the final fit using ggplot2
Al_6060_T66.result_lazy %>% {
  
  # tap the environment of the crated plot-function
  plot.env <- rlang::fn_env(.$plots$final.fit)

  # get data and labels
  plot.data <- plot.env$plot.data
  plot.main <- plot.env$plot.main
  plot.xlab <- plot.env$plot.xlab
  plot.ylab <- plot.env$plot.ylab
  plot.y.data.max <- plot.data$y.data %>% max()
  plot.y.lowerBound <- plot.env$y.lowerBound
  plot.y.upperBound <- plot.env$y.upperBound

  # create the ggplot2
  plot.data %>% ggplot(aes(x = x.data, y = y.data,
                           color = "Test data\n(EN AW-6060-T66)")) +
    geom_line() +
    geom_line(data = plot.data %>%
                dplyr::filter(y.fit <= plot.y.data.max),
              aes(x = x.data, y = y.fit, color = "fit (sdar_lazy)")) +
    geom_hline(aes(color = "fit range",
                   yintercept = plot.y.lowerBound),
               linetype = "dashed", show.legend = TRUE) +
    geom_hline(aes(color = "fit range",
                   yintercept = plot.y.upperBound),
               linetype = "dashed",show.legend = TRUE) +
    theme_bw() +
    labs(title = plot.main,
         x = plot.xlab,
         y = plot.ylab,
         caption = paste0("Result of the random sub-sampling SDAR-algorithm:",
                          "\n\nFinal Slope: ",
                          round(.$sdar$finalSlope / 1000, 1), " GPa",
                          "\nTrue Intercept: ",
                          round(.$sdar$trueIntercept, 1), " MPa","
                          \n\nFit Range: ",
                          round(plot.y.lowerBound, 1), " MPa - ",
                          round(plot.y.upperBound, 1), " MPa"))
}
```

![](reference/figures/README-example-plot-fun-gg-1.png)

# Citation

Please cite sdarr when you use it for a publication:

> Wendlandt, R. (2026). sdarr: Slope Determination by Analysis of
> Residuals \[Computer software\]. Zenodo.
> <https://doi.org/10.5281/zenodo.25650815>

This DOI represents all versions and resolves to the latest one. Every
version also has its own DOI. Use it to refer to the version used for an
analysis,
e.g. [10.5281/zenodo.25650816](https://doi.org/10.5281/zenodo.25650816)
for version 0.9.0.

# Acknowledgements

The sdarr-package was created for the analysis of mechanical test data
for the project LOBio, which is funded by the German ministry of
education and research (BMBF) under grant number 13XP5174C.
