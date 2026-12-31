# Validation with the ASTM Round Robin Data Sets

Two analytical round robins were conducted by ASTM when developing the
standard \[[1](#references)\]. Eight synthetic data sets were created
from an initial data set, e.g. by adding noise, lowering the resolution,
or reducing the fit range. They were also analyzed in NIST Technical
Note 2050 \[[2](#references)\], using a spreadsheet and the published
version of the standard, and by Kozar \[[3](#references)\], using a
literal implementation of the standard.

The data sets are available for download with
[pySDAR](https://sourceforge.net/projects/pysdar/files/ValidationData/),
an implementation by the Naval Nuclear Laboratory. As no license is
stated, they are not part of this package and this article shows the
results only.

## Evaluation

All data sets are evaluated by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
using the default settings, i.e. according to ASTM E3076-25
\[[4](#references)\]. pySDAR (version 2.0.2) uses the edition of 2018
\[[5](#references)\]. The evaluation is repeated with `edition = "2018"`
to compare the quality metrics.

``` r

evaluate <- function(file) {
  data <- read.csv(file)
  result <- sdar(data, X, Y, verbose = FALSE, plot = FALSE)
  previous <- sdar(data, X, Y, verbose = FALSE, plot = FALSE, edition = "2018")

  # result of the quality checks
  checks <- function(result) {
    resolution <- result$Data_Quality_Metrics$digitalResolution
    noise <- result$Data_Quality_Metrics$Noise
    curvature <- result$Fit_Quality_Metrics$Curvature
    c(
      "x-resolution" = resolution$x$passed.check, "y-resolution" = resolution$y$passed.check,
      "x-noise" = noise$x$passed.check, "y-noise" = noise$y$passed.check,
      "curvature (1st quartile)" = curvature$first_quartile$passed.check,
      "curvature (4th quartile)" = curvature$fourth_quartile$passed.check,
      "fit range" = result$Fit_Quality_Metrics$Fit_range$passed.check
    )
  }
  failed <- function(checks) paste(names(checks)[!checks], collapse = ", ")

  metrics <- previous$Data_Quality_Metrics
  fit <- previous$Fit_Quality_Metrics
  data.frame(
    "slope" = as.numeric(result$sdar$finalSlope),
    "intercept" = as.numeric(result$sdar$trueIntercept),
    "points" = as.numeric(result$sdar$Num.Obs.fit),
    "failed" = failed(checks(result)),
    # quality metrics for the edition of 2018
    "x.resolution" = metrics$digitalResolution$x$Relative_resolution,
    "y.resolution" = metrics$digitalResolution$y$Relative_resolution,
    "x.noise" = metrics$Noise$x$Relative_noise,
    "y.noise" = metrics$Noise$y$Relative_noise,
    "first.quartile" = fit$Curvature$first_quartile$relative_residual_slope,
    "fourth.quartile" = fit$Curvature$fourth_quartile$relative_residual_slope,
    "fit.range" = fit$Fit_range$relative_fit_range,
    "slope.2018" = as.numeric(previous$sdar$finalSlope),
    "failed.2018" = failed(checks(previous))
  )
}

files <- file.path(datafiles, paste0("SDARrr-", 1:8, ".csv"))
results <- do.call(rbind, lapply(files, evaluate))
```

## Results

### Slope

The slopes are given in Table 1. The slopes of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
pySDAR are identical for all of the data sets. The slope does not depend
on the edition of the standard.

| Data set | Description | Round robin (mean) | NIST | Kozar | pySDAR | sdar() | Points in fit range |
|:--:|:---|---:|---:|---:|---:|---:|---:|
| 1 | small amount of noise | 56267.3 | 56264.6 | 56260 | 56264.6 | 56264.6 | 45 |
| 2 | increased initial curvature | 120.911 | 120.835 | 120.8 | 120.835 | 120.835 | 144 |
| 3 | increased sampling rate | 128.603 | 128.472 | 128.5 | 128.472 | 128.472 | 836 |
| 4 | reduced fit range | 97339.3 | 97660.3 | 97470 | 97475.0 | 97475.0 | 40 |
| 5 | y-noise | 55537.7 | 55486.8 | 55490 | 55486.8 | 55486.8 | 57 |
| 6 | low y-resolution | 15589.9 | 15611.2 | 15610 | 15611.2 | 15611.2 | 156 |
| 7 | x-noise and gradual change of slope | 13812.3 | 13804.2 | 13800 | 13804.2 | 13804.2 | 725 |
| 8 | low x-resolution | 15722.8 | 15702.0 | 15720 | 15702.0 | 15702.0 | 152 |

Table 1: Slope for the data sets of the ASTM round robin {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

- **NIST:** the slopes are identical (within the rounding of the
  published values), except for data set 4 with a difference of 0.19%.
  The optimum fit has the minimum number of points, i.e. 20% of the 197
  points in the search range. This is rounded up to 40 by
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  and pySDAR, but seems to be rounded down to 39 by NIST.
- **Kozar:** the slopes agree within the four digits given, including
  data set 4. Only data set 8 differs by 0.11%, while pySDAR and NIST
  agree with
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md).
- **Participants of the round robin:** the mean value differs by up to
  0.14%. An earlier version of the algorithm was used in the round
  robin.

### Quality Metrics

The quality metrics according to the edition of 2018 are given in Table
2. The values of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
pySDAR are identical.

| Data set | Relative x-resolution | Relative y-resolution | Relative x-noise | Relative y-noise | Relative residual slope (1st quartile) | Relative residual slope (4th quartile) | Relative fit range | Failed quality checks of sdar() |
|:--:|---:|---:|---:|---:|---:|---:|---:|:---|
| 1 | 0.333 | 1.000 | 0.214 | 0.694 | -0.269 | 0.034 | 0.530 | none |
| 2 | 1.000 | 5.667 | 0.340 | 0.482 | -0.144 | -0.483 | 0.809 | none |
| 3 | 0.333 | 0.333 | 0.443 | 0.068 | -0.158 | -0.546 | 0.610 | none |
| 4 | 0.333 | 0.333 | 0.255 | 0.692 | -1.082 | -0.963 | 1.087 | curvature (1st quartile), fit range |
| 5 | 1.000 | 15.333 | 0.229 | 2.565 | -1.206 | -1.614 | 0.449 | y-noise, curvature (1st quartile), curvature (4th quartile) |
| 6 | 0.333 | 23.667 | 0.009 | 1.541 | 0.407 | -0.624 | 0.566 | y-resolution, y-noise |
| 7 | 13.000 | 0.333 | 1.989 | 0.221 | 0.894 | -1.522 | 0.616 | x-noise, curvature (4th quartile) |
| 8 | 28.000 | 0.333 | 1.803 | 0.317 | 0.624 | -0.404 | 0.513 | x-resolution, x-noise |

Table 2: Quality metrics (ASTM E3076-18) for the data sets of the ASTM
round robin {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The data sets 1 to 3 pass all of the quality checks. The quality checks
fail for the other data sets, which have a higher level of noise, a low
resolution, or a reduced fit range. The same checks fail for both of the
editions, even though the edition of 2025 uses another metric for the
digital resolution.

The checks of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
pySDAR give the same results, except for the digital resolution of the
data sets 2, 5, and 7. Section 6.5.6 of the edition of 2018 allows two
interpretations: pySDAR rejects these data sets, as the relative
resolution is greater than 1.
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) also
takes the additional condition into account, i.e. more than 25% of the
values in the most frequent bin or in the zeroth bin, which is not met
by these data sets. They are rated as acceptable in Table 3 of NIST
Technical Note 2050 as well, and also pass the check of ASTM E3076-25.

## Conclusion

- **Slope:** the slopes of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  are identical to the slopes of pySDAR for all of the data sets, and to
  the slopes of NIST for all but one data set. The remaining difference
  seems to result from rounding down the minimum number of points, which
  has to be rounded up according to ASTM E3076-25.
- **Quality metrics:** the values are identical to pySDAR. The check of
  the digital resolution differs for three data sets, as the edition of
  2018 allows two interpretations. The edition of 2025 uses another
  metric, which these data sets pass.
- **Limitations of the data:** noise, a low resolution, and a reduced
  fit range are detected by the quality checks for both of the editions.
  Examine the plots of the final fit and the residuals in these cases.

## References

1.  Graham, S. M., & Maciejewski, K. E. (2025). Validation of the SDAR
    Algorithm and ASTM Standard Practice E3076. In: Application of
    Automation Technology and Advanced Analysis Techniques in Fatigue
    and Fracture Testing: 7th Volume (ASTM STP 1654), 22–51. [doi:
    10.1520/STP165420240006](https://doi.org/10.1520/STP165420240006)
2.  Lucon, E. (2019). Use and validation of the slope determination by
    the analysis of residuals (SDAR) algorithm (NIST TN 2050). National
    Institute of Standards and Technology. [doi:
    10.6028/NIST.TN.2050](https://doi.org/10.6028/NIST.TN.2050)
3.  Kozar, R. W. (2025). Efficient Implementation of ASTM E3076-18
    Section 6.6. In: Application of Automation Technology and Advanced
    Analysis Techniques in Fatigue and Fracture Testing: 7th Volume
    (ASTM STP 1654), 85–102. [doi:
    10.1520/STP165420240028](https://doi.org/10.1520/STP165420240028)
4.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-25). (2025). [doi:
    10.1520/E3076-25](https://doi.org/10.1520/E3076-25)
5.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-18). (2018). [doi:
    10.1520/E3076-18](https://doi.org/10.1520/E3076-18)
