# SDAR-Algorithm

Run the SDAR-algorithm as standardized in "ASTM E3076-18". All possible
windows within the search range are evaluated. The linear regressions
are calculated from cumulated sums, so also test data with high
resolution can be analyzed in reasonable time.

## Usage

``` r
sdar(
  data,
  x,
  y,
  verbose = TRUE,
  plot = TRUE,
  ...,
  definition.data = "unspecified",
  definition.fit = definition.data,
  smooth = 0
)
```

## Arguments

- data:

  Data record to analyze. Labels of the data columns will be used as
  units.

- x, y:

  \<[`tidy-select`](https://dplyr.tidyverse.org/reference/dplyr_tidy_select.html)\>
  Columns with x and y within data.

- verbose, plot:

  Give a summarizing report / show a plot of the final fit.

- ...:

  \<[`dynamic-dots`](https://rlang.r-lib.org/reference/dyn-dots.html)\>
  Pass additional parameters:

  - `verbose.all`, `plot.all`: set to `TRUE` to get additional
    diagnostic information during processing data.

  - `Nmin_factor`: minimum size of the fit range as fraction of the
    search range. Defaults to 0.2 as given in ASTM E3076-18.

  - `nu`, `loading`: see
    [`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md).

  - `strain.scale`: factor to get dimensionless strain from x, e.g. 0.01
    when strain is given in percent. Only used for converting data.

- definition.data:

  Definition of stress and strain in the data. One of `"unspecified"`,
  `"engineering"`, or `"true"`.

- definition.fit:

  Definition of stress and strain to be used for the analysis. Defaults
  to the definition of the data.

- smooth:

  Number of points (odd) for smoothing the data when searching for the
  fit range or `"auto"`. Defaults to 0, i.e. no smoothing as given in
  ASTM E3076-18.

## Value

A list containing a data.frame with the results of the final fit, lists
with the quality- and fit-metrics, a list containing the crated
plot-functions, and a list with the settings. See
[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
for creating a report.

## Engineering vs. true stress and strain

The algorithm itself does not depend on the definition of the data, but
the resulting slope does (see
[`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md)).
By default, data is used as is. Set `definition.data` to the definition
of your data to have it reported in the results. Set `definition.fit` to
have the data converted before the analysis, e.g. use
`definition.data = "engineering"` and `definition.fit = "true"` to get a
Young's modulus for finite element analysis from a tensile test. Data
beyond the maximum engineering stress is removed before a conversion.

Do not use the conversion for force-displacement data and bending tests.

## Smoothing

For noisy data, the window with the lowest normalized residual tends to
be too long, as noise hides the beginning of the curvature. Set `smooth`
to have the fit range searched on smoothed data (moving average of x and
y). The final linear regression and all quality metrics always use the
original data. The number of points used for smoothing is given in the
results. Note that smoothing is not part of ASTM E3076-18.

The number of points should be 2 % to 3 % of the points in the search
range, which is used for `smooth = "auto"`. Smoothing over too many
points increases the error of the slope.

## References

Lucon, E. (2019). Use and validation of the slope determination by the
analysis of residuals (SDAR) algorithm (NIST TN 2050; p. NIST TN 2050).
National Institute of Standards and Technology.
[doi:10.6028/NIST.TN.2050](https://doi.org/10.6028/NIST.TN.2050)

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-18). (2018).
[doi:10.1520/E3076-18](https://doi.org/10.1520/E3076-18)

Graham, S., & Adler, M. (2011). Determining the Slope and Quality of Fit
for the Linear Part of a Test Record. Journal of Testing and
Evaluation - J TEST EVAL, 39.
[doi:10.1520/JTE103038](https://doi.org/10.1520/JTE103038)

## See also

[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
for an accelerated variant for very large test records and
[`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
for the random sub-sampling modification of the SDAR-algorithm.

## Examples

``` r
# Synthesize a test record resembling EN AW-6060-T66
# Explicitly set names to "strain" and "stress".

Al_6060_T66 <- synthesize_test_data(
  slope = 69000,
  yield.y = 160,
  ultimate.y = 215,
  ultimate.x = 0.08,
  x.name = "strain",
  y.name = "stress",
  toe.start.y = 3, toe.end.y = 10,
  toe.start.slope = 13600,
  enob.x = 12
)

# use sdar() to analyze the synthetic test record
# will print a report and give a plot of the final fit
result <- sdar(Al_6060_T66, strain, stress)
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
#>       % at this resolution:    9.67741935483871
#>       % in zeroth bin:         82.7956989247312
#>       --> pass
#>   Data Quality Metric: Noise
#>     x
#>       Relative x-Noise:        1.03584802536435e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.279213045843147
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: -0.000897641788074076
#>       Number of Points:        12
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.000216821282279016
#>       Number of Points:        12
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.784076157507573
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68998.6005594121 MPa
#>       True Intercept:          0.000159438904557607 MPa
#>       y-Range:                 9.43569553805774 MPa - 70.0918635170604 MPa


# get Young's modulus for true stress and strain (e.g. for FEA)
result_true <- sdar(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering", definition.fit = "true"
)
result_true$sdar$finalSlope
#> [1] 69145.06
#> attr(,"label")
#> [1] "MPa"
```
