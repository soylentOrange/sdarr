# Deterministic Subsampling Variant of the SDAR Algorithm

Run a deterministic subsampling modification of the SDAR algorithm as
standardized in ASTM E3076. The variant is intended for very large test
records (i.e. several thousand points in the search range). As no random
values are used, results are reproducible.

## Usage

``` r
sdar_downsample(
  data,
  x,
  y,
  verbose = TRUE,
  plot = TRUE,
  n.grid = 200,
  ...,
  definition.data = "unspecified",
  definition.fit = definition.data,
  smooth = 0,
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

- n.grid:

  Number of grid points for the limits of the windows.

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

- edition:

  Edition of the standard, either `"2025"` (ASTM E3076-25, default) or
  `"2018"` (ASTM E3076-18).

## Value

A list containing a data.frame with the results of the final fit, lists
with the quality and fit metrics, a list containing the crated plot
functions, and a list with the settings.

## Details

Instead of evaluating all possible windows within the search range, only
windows with limits on an equidistant grid of `n.grid` points are
evaluated in a first step. The best of these windows are then refined to
single data points. Only the limits of the windows are subsampled: each
of the linear regressions uses all points within its window. Hence,
there is neither a loss of information nor aliasing of periodic noise as
there would be when thinning out the data.

All other steps of the algorithm, i.e. truncation, normalization, and
quality metrics, are identical to
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
use all of the data.

Results are identical to
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) when
the optimum window is found. This is not guaranteed: for noisy data
there might be several, almost equally good windows. If the search range
has no more than `n.grid` points, all windows are evaluated.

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
less noise. It might also help if the fit range is found beyond the
yield point, which gives a warning. This might happen if the linear
region ends abruptly, e.g. at an upper yield point. If the linear region
has too few points, repeat the test with a higher sampling rate instead.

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

## See also

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) for
the standard SDAR algorithm.

## Examples

``` r
# Synthesize a test record with a high resolution
Al_6060_T66 <- synthesize_test_data(
  slope = 69000,
  yield.y = 160,
  ultimate.y = 215,
  ultimate.x = 0.08,
  toe.start.y = 3, toe.end.y = 10,
  toe.start.slope = 13600,
  enob.x = 16
)

result <- sdar_downsample(Al_6060_T66, strain, stress)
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
#>       Relative x-Noise:        9.24964272905679e-15
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0200650205782786
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.000420814683548946
#>       Number of Points:        189
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00757213063421966
#>       Number of Points:        189
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.747433774834437
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68996.3032020136 MPa
#>       True Intercept:          0.00156803454286214 MPa
#>       y-Range:                 9.18635170603675 MPa - 72.5984251968504 MPa

```
