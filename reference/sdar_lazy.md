# Random Sub-Sampling Variant of the SDAR-Algorithm

Run a random sub-sampling modification of the SDAR algorithm as
standardized in "ASTM E3076". The lazy variant of the algorithm will use
several random sub-samples of the data to find an estimate for the
fit-range within the data. The final fit uses all data points within
this range.

## Usage

``` r
sdar_lazy(
  data,
  x,
  y,
  verbose = TRUE,
  plot = TRUE,
  n.fit = 5,
  cutoff_probability = 0.5,
  ...,
  definition.data = "unspecified",
  definition.fit = definition.data,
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

- n.fit:

  Repetitions of drawing a random sub-sample from the data in the
  normalized range and finding a fitting range to find an estimate for
  the final fitting range.

- cutoff_probability:

  Cut-off probability for estimating optimum size of sub-sampled data
  range via logistic regression, which is predicting if sub-sampled data
  will pass the quality checks. Given relative to the maximum of the
  predicted probability.

- ...:

  \<[`dynamic-dots`](https://rlang.r-lib.org/reference/dyn-dots.html)\>
  Pass additional parameters. In addition to the ones given in
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md):

  - `enforce_subsampling`: set to `TRUE` to run the random sub-sampling
    algorithm even though it requires more fits than the standard
    SDAR-algorithm.

  - `n.candidates`: number of fits used from each of the sub-samples.
    Defaults to 5.

  - `quality_penalty`: factor to down-weight fits with inferior data-
    and fit-quality metrics. Defaults to 0.1.

- definition.data:

  Definition of stress and strain in the data. One of `"unspecified"`,
  `"engineering"`, or `"true"`.

- definition.fit:

  Definition of stress and strain to be used for the analysis. Defaults
  to the definition of the data.

- edition:

  Edition of the standard, either `"2025"` (ASTM E3076-25, default) or
  `"2018"` (ASTM E3076-18).

## Value

A list containing a data.frame with the results of the final fit, lists
with the quality- and fit-metrics, a list containing the crated
plot-functions, and a list with the settings.

## Details

The variant was introduced, when
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) was
slow for test data with high resolution. This is not the case anymore,
so prefer
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
which always finds the optimum fit range, or
[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
for very large test records.

## Note

As random values are drawn, set a
[`random seed`](https://rdrr.io/r/base/Random.html) beforehand to get
reproducible results.

## Editions of the standard

By default, the edition ASTM E3076-25 is used. Set `edition = "2018"`
for ASTM E3076-18, e.g. to reproduce previous results. The slope is
found by the same procedure. The editions differ in:

- the digital resolution (6.5), which is given in bits
  (`Resolution_in_bits`) with at least 11 bits required for the edition
  of 2025. The relative resolution is 11 divided by this value. The
  result is limited to 12 bits.

- test records without a knee, e.g. of brittle materials (6.6.1): the
  edition of 2025 gives a result, when the linear region extends to the
  maximum of y. An error is given for the edition of 2018.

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

## References

Lucon, E. (2019). Use and validation of the slope determination by the
analysis of residuals (SDAR) algorithm (NIST TN 2050; p. NIST TN 2050).
National Institute of Standards and Technology.
[doi:10.6028/NIST.TN.2050](https://doi.org/10.6028/NIST.TN.2050)

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-25). (2025).
[doi:10.1520/E3076-25](https://doi.org/10.1520/E3076-25)

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-18). (2018).
[doi:10.1520/E3076-18](https://doi.org/10.1520/E3076-18)

Graham, S., & Adler, M. (2011). Determining the Slope and Quality of Fit
for the Linear Part of a Test Record. Journal of Testing and
Evaluation - J TEST EVAL, 39.
[doi:10.1520/JTE103038](https://doi.org/10.1520/JTE103038)

## See also

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) for
the standard SDAR-algorithm.

## Examples

``` r
# Synthesize a test record resembling EN AW-6060-T66.
# Explicitly set names to "strain" and "stress".

Al_6060_T66 <- synthesize_test_data(
  slope = 69000,
  yield.y = 160,
  ultimate.y = 215,
  ultimate.x = 0.08,
  x.name = "strain",
  y.name = "stress",
  toe.start.y = 3, toe.end.y = 10,
  toe.start.slope = 13600
)


# use sdar_lazy() to analyze the (noise-free) synthetic test record
# will print a report and give a plot of the final fit
set.seed(50041180)
result <- sdar_lazy(Al_6060_T66, strain, stress)
#> Determination of Slope in the Linear Region of a Test Record:
#> Random sub-sampling modification of the SDAR-algorithm
#>   Random sub-sampling information:
#>       142 points of 376 points in the normalized range were used.
#>       0 % of the sub-samples passed the data quality checks.
#>       100 % of the sub-samples passed the fit quality checks.
#>       0 % of the sub-samples passed all quality checks.
#>   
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
#>       Relative x-Noise:        1.10082740397172e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0701079707737682
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: -1.10024220557086e-05
#>       Number of Points:        46
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00577614175763814
#>       Number of Points:        46
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.774143835616439
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68997.4361993139 MPa
#>       True Intercept:          0.00112707963151282 MPa
#>       y-Range:                 9.77690288713911 MPa - 71.0892388451444 MPa

```
