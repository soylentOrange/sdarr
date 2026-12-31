# SDAR Algorithm

Run the SDAR algorithm as standardized in ASTM E3076. All possible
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
  smooth = 0,
  y.min = NULL,
  y.max = NULL,
  edition = "2025"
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
    search range. Defaults to 0.2 as given in ASTM E3076.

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
  ASTM E3076.

- y.min, y.max:

  Limits of y for searching the fit range (in units of y). Points before
  `y.min` is reached and after `y.max` is exceeded are ignored. Defaults
  to `NULL`, i.e. no limits as given in ASTM E3076. The quality metrics
  are always calculated for the complete test record. The limits refer
  to the converted values if `definition.fit` differs from
  `definition.data`.

- edition:

  Edition of the standard, either `"2025"` (ASTM E3076-25, default) or
  `"2018"` (ASTM E3076-18).

## Value

A list containing a data.frame with the results of the final fit, lists
with the quality and fit metrics, a list containing the crated plot
functions, and a list with the settings. See
[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
for creating a report.

## Editions of the standard

By default, the edition ASTM E3076-25 is used. Set `edition = "2018"`
for ASTM E3076-18, e.g. to reproduce previous results. The slope is
found by the same procedure. The editions differ in:

- the digital resolution (6.5), which is given in bits
  (`Resolution_in_bits`) with at least 11 bits required for the edition
  of 2025. The relative resolution is 11 divided by this value. The
  result is limited to 12 bits.

- test records without a knee, e.g. of brittle materials (6.6.1): the
  edition of 2025 gives a result when the linear region extends to the
  maximum of y. An error is given for the edition of 2018.

## Engineering vs. true stress and strain

The algorithm itself does not depend on the definition of the data, but
the resulting slope does (see
[`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md)).
By default, data is used as is, i.e. engineering values are analyzed as
engineering values and true values as true values. Set `definition.data`
to the definition of your data to have it reported in the results. Set
`definition.fit` as well to have the data converted before the analysis.
Data beyond the maximum engineering stress is removed before a
conversion.

Use engineering values to report the results of a tensile test. For
metals, Young's modulus in true values typically differs by less than
0.5%. The linear region of very soft metals might not be found in true
values, as the curve can be nearly straight for a long range after
yielding. The quality checks do not pass in this case.

Force-displacement data and bending tests can be analyzed as well, but
only as is: the conversion between engineering and true values requires
a homogeneous, uniaxial stress, i.e. stress and strain from a tensile
test. Do not set `definition.data` and `definition.fit` in this case.

## Smoothing

For noisy data, the window with the lowest normalized residual tends to
be too long, as noise hides the beginning of the curvature. Set `smooth`
to have the fit range searched on smoothed data (moving average of x and
y). The final linear regression and all quality metrics always use the
original data. The number of points used for smoothing is given in the
results. Note that smoothing is not part of ASTM E3076.

The number of points should be 2% to 3% of the points in the search
range, which is used for `smooth = "auto"`. Smoothing over too many
points increases the error of the slope.

Smoothing is worthwhile for a relative y-noise above approx. 0.3, see
the data quality metrics. The error of the slope is small anyway with
less noise. It might also help if the linear region ends abruptly, see
below.

## Limiting the fit range

There are two reasons for an incorrect fit range, which give a warning
(both were also described by Kozar, 2025):

- **Toe region:** the slope is lower at the start of the test record,
  e.g. due to slack or seating of the specimen. The warning is given if
  the slope increases by more than 1% above the start of the fit range
  (considering its standard error). It might be missing if there are
  only few points in the linear region.

- **Fit range beyond the yield point:** the search range depends on the
  maximum of y. The linear region might be missed if it has too few
  points, ends abruptly (e.g. at an upper yield point), or is followed
  by strong hardening. The warning is given if the fitted line is far
  above the first point of the test record, i.e. by more than 25% of the
  upper bound of the fit range.

Use `y.min` to ignore the toe region and `y.max` to ignore the data
beyond the yield point when searching the fit range. This is not part of
ASTM E3076, so it is given in the remarks of
[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md).
Examine the plot of the final fit to select the limits, and use the same
limits for all specimens of a test series.

Do not remove the toe region from the data instead: the quality metrics
refer to the range from the first point to the tangency point. A small
fit range might pass the check only because a part of the test record is
missing. With `y.min` and `y.max`, the complete test record is used for
the quality metrics.

## References

Lucon, E. (2019). Use and validation of the slope determination by the
analysis of residuals (SDAR) algorithm (NIST Technical Note 2050).
National Institute of Standards and Technology.
[doi:10.6028/NIST.TN.2050](https://doi.org/10.6028/NIST.TN.2050)

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-25). (2025).
[doi:10.1520/E3076-25](https://doi.org/10.1520/E3076-25)

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-18). (2018).
[doi:10.1520/E3076-18](https://doi.org/10.1520/E3076-18)

Graham, S., & Adler, M. (2011). Determining the Slope and Quality of Fit
for the Linear Part of a Test Record. Journal of Testing and Evaluation,
39(2), 260-268.
[doi:10.1520/JTE103038](https://doi.org/10.1520/JTE103038)

Kozar, R. W. (2025). Experiences Using ASTM E3076-18 to Analyze Uniaxial
Tensile Data. In: Application of Automation Technology and Advanced
Analysis Techniques in Fatigue and Fracture Testing: 7th Volume (ASTM
STP 1654), 52-69.
[doi:10.1520/STP165420240022](https://doi.org/10.1520/STP165420240022)

## See also

[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
for an accelerated variant for very large test records.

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
#> SDAR algorithm
#>   Data Quality Metric: Digital Resolution
#>     x
#>       Relative x-Resolution:   0.916666666666667
#>       Resolution (in bits):    12
#>       --> pass
#>     y
#>       Relative y-Resolution:   0.916666666666667
#>       Resolution (in bits):    12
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
#>       Relative Residual Slope: -0.000897641788074078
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


# ignore the toe region when searching the fit range
sdar(Al_6060_T66, strain, stress, y.min = 15, verbose = FALSE, plot = FALSE)$sdar
#>   finalSlope trueIntercept y.lowerBound y.upperBound x.lowerBound x.upperBound
#> 1   68998.06  0.0005670023      16.1811     70.09186 0.0002344322  0.001015873
#>   Num.Obs.fit Num.Obs.normalized passed.check passed.check.data
#> 1          41                 96         TRUE              TRUE
#>   passed.check.fit  definition smooth
#> 1             TRUE unspecified      0

# convert the engineering values and analyze true stress and strain
result_true <- sdar(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering", definition.fit = "true"
)
result_true$sdar$finalSlope
#> [1] 69145.06
#> attr(,"label")
#> [1] "MPa"
```
