# Find Yield Point and Exponent by Ramberg-Osgood Fitting

Fit the Ramberg-Osgood equation in the formulation of Hill to a test
record to get the yield point and the exponent \\n\\. The slope of the
linear region is determined by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
beforehand.

## Usage

``` r
fit_ramberg_osgood(
  data,
  x,
  y,
  verbose = TRUE,
  plot = TRUE,
  offset = 0.002,
  interval = c(0.8, 1.25),
  interval.exponent = interval,
  sdar.result = NULL,
  ...,
  definition.data = "unspecified",
  definition.fit = definition.data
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

- offset:

  Plastic deformation at the yield point. Defaults to 0.002, i.e. 0.2%
  strain. Give in units of x.

- interval:

  Range of plastic deformation used for fitting, given as multiples of
  `offset`.

- interval.exponent:

  Range of plastic deformation used for finding the exponent, given as
  multiples of `offset`. Defaults to `interval`, i.e. yield point and
  exponent are found by the same linear regression.

- sdar.result:

  Result of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) or
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  for the same data.
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  will be run when not given.

- ...:

  \<[`dynamic-dots`](https://rlang.r-lib.org/reference/dyn-dots.html)\>
  Pass additional parameters to
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
  e.g. `nu`, `strain.scale`, `smooth`, `edition`, or `y.min` and `y.max`
  (limits for finding the linear region only).

- definition.data:

  Definition of stress and strain in the data. One of `"unspecified"`,
  `"engineering"`, or `"true"`.

- definition.fit:

  Definition of stress and strain to be used for the analysis. Defaults
  to the definition of the data.

## Value

A list containing

- `ramberg_osgood`: a data.frame with the yield point (`yield.y`), the
  exponent (`exponent`), the constant `K` of the original formulation by
  Ramberg and Osgood, `slope`, `intercept`, `offset`, the yield point by
  the conventional offset method (`yield.y.offset`, the first
  intersection of the data with the shifted elastic line, `NA` when
  there is none), the residual standard deviation of the fit for the
  yield point (`residual.sd`, relative to y), the number of points used
  for the yield point (`Num.Obs.fit`) and for the exponent
  (`Num.Obs.exponent`), and the definition of stress and strain,

- `fun`: the fitted equation as function of y, returning x,

- `plots`: a list containing the crated plot functions,

- `sdar`: the result of the SDAR algorithm.

## Details

The Ramberg-Osgood equation in the formulation of Hill is

\$\$\varepsilon = \frac{\sigma}{E} +
\varepsilon\_{y}\cdot\left(\frac{\sigma}{\sigma\_{y}}\right)^n\$\$

with the slope \\E\\, the yield point \\\sigma\_{y}\\ at a plastic
deformation of \\\varepsilon\_{y}\\ (parameter `offset`), and the
exponent \\n\\. Thus, the logarithm of stress is a linear function of
the logarithm of the plastic deformation:

\$\$\ln(\sigma) = \frac{1}{n}\cdot
\ln\left(\frac{\varepsilon\_{plastic}}{\varepsilon\_{y}}\right) +
\ln(\sigma\_{y})\$\$

Slope and intercept are found by a robust linear regression
([`MASS::rlm()`](https://rdrr.io/pkg/MASS/man/rlm.html)) for all points
with a plastic deformation within `interval * offset`. Data below the
fit range of the linear region and beyond the maximum of y is not used.
Finding the constants by linear regression of logarithmic values was
already suggested by Ramberg and Osgood, see also Gabauer (2000).

The exponent describes the hardening in the vicinity of the yield point
and depends on the range used for fitting, as the Ramberg-Osgood
equation is an approximation. It is also sensitive to noise when the
range is narrow. Use a wider `interval`, e.g. `c(0.5, 2)`, for noisy
data. When the behavior at larger strains is of interest, set
`interval.exponent` only: The yield point is found within `interval` as
before. The exponent is then found by a robust linear regression through
this yield point for all points with a plastic deformation within
`interval.exponent * offset`.

A warning is given when the exponent cannot be determined, i.e. when no
hardening is found or when there are less than five points within the
range. The exponent is `NA` in this case. With less than five points
within `interval`, only the yield point by the conventional offset
method is available.

The intercept of the linear region (e.g. caused by a preload or a toe
region) is considered by shifting the x-values, i.e. y-values are
assumed to be correct. If y-values have an offset instead (e.g. as the
load cell was not tared), subtract it beforehand.

## Tensile and bending tests

For tensile tests, use stress and strain and the default `offset` of
0.002.

For bending tests, force and displacement can be used. Set `offset` to
the displacement at yield, e.g. to 0.002 times the center span as given
in ASTM F382 for four-point bending of metallic bone plates. The results
then describe the structure and are not parameters of the material:
stress is not distributed homogeneously and the linear relation of force
and stress does not hold after the onset of yielding.

## Material model for finite element analysis

Finite element software typically requires a material model in true
stress and strain. Fit engineering values and convert the fitted curve
afterwards:

1.  Fit the Ramberg-Osgood equation to engineering values. Data is
    fitted as is by default. If the data is given in true values, set
    `definition.data = "true"` and `definition.fit = "engineering"` to
    have it converted before the fit.

2.  Calculate points of the fitted curve and convert them by
    [`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md),
    see the examples.

Do not use yield point and exponent from engineering values as
parameters of the curve in true values. A curve with a constant exponent
\\n\\ in engineering values does not have a constant exponent in true
values: its reciprocal is approx. \\1/n\\ plus the plastic strain.

True values can be fitted directly as well (`definition.fit = "true"`).
The resulting curve is nearly the same in the vicinity of the yield
point, but differs at larger strains. The linear region of very soft
metals might not be found in true values.

See
[`vignette("material_parameters", package = "sdarr")`](https://soylentorange.github.io/sdarr/articles/material_parameters.md)
for creating the input for finite element software.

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

## References

Hill, H. N. (1944). Determination of stress-strain relations from
"offset" yield strength values. Technical Note No. 927, National
Advisory Committee For Aeronautics, Washington DC.

Ramberg, W., & Osgood, W. R. (1943). Description of stress-strain curves
by three parameters. Technical Note No. 902, National Advisory Committee
For Aeronautics, Washington DC.

Gabauer, W. (2000). The determination of uncertainties of Ramberg-Osgood
parameters (from a tensile test). UNCERT COP 17, Standards Measurement &
Testing Project No. SMT4-CT97-2165.

Standard Specification and Test Method for Metallic Bone Plates (ASTM
F382-14). (2014).
[doi:10.1520/F0382-14](https://doi.org/10.1520/F0382-14)

## See also

[`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
for creating synthetic data from the parameters of the Ramberg-Osgood
equation.

## Examples

``` r
# Synthesize a test record resembling EN AW-6060-T66
Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08
)

result <- fit_ramberg_osgood(Al_6060_T66, strain, stress)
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
#>       Relative x-Noise:        1.12100445301896e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0426982174918504
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.00128227329645432
#>       Number of Points:        53
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00380557714332621
#>       Number of Points:        53
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.694456928838951
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68999.0838352101 MPa
#>       True Intercept:          0.000240403838029829 MPa
#>       y-Range:                 0 MPa - 70.0796922477015 MPa
#> Ramberg-Osgood fitting:
#>       Yield Point:             159.999704104355 MPa
#>       Exponent n:              12.3484487913002
#>       Points used for fitting: 201
#>       Yield Point (offset):    160.000938649112 MPa


# predict strain from stress
result$fun(c(50, 160, 200))
#> [1] 0.000724645 0.004318914 0.034356378

# points of the curve in true stress and strain for finite element analysis,
# fun(0) is the strain at zero stress, e.g. caused by a preload
stress <- c(50, 100, 150, 160, 180, 200)
engineering_to_true(result$fun(stress) - result$fun(0), stress)
#>        strain    stress
#> 1 0.000724386  50.03623
#> 2 0.001454269 100.14553
#> 3 0.003070646 150.46130
#> 4 0.004309617 160.69103
#> 5 0.011111119 182.01115
#> 6 0.033779380 206.87128

# use a wider range for the exponent only
fit_ramberg_osgood(Al_6060_T66, strain, stress,
  interval.exponent = c(0.5, 10), plot = FALSE
)$ramberg_osgood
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
#>       Relative x-Noise:        1.12100445301896e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.0426982174918504
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.00128227329645432
#>       Number of Points:        53
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00380557714332621
#>       Number of Points:        53
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.694456928838951
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             68999.0838352101 MPa
#>       True Intercept:          0.000240403838029829 MPa
#>       y-Range:                 0 MPa - 70.0796922477015 MPa
#> Ramberg-Osgood fitting:
#>       Yield Point:             159.999704104355 MPa
#>       Exponent n:              12.3498323555434
#>       Points used for fitting: 201
#>       Points used for n:       4014
#>       Yield Point (offset):    160.000938649112 MPa
#>    yield.y exponent            K    slope    intercept offset yield.y.offset
#> 1 159.9997 12.34983 6.909259e+29 68999.08 0.0002404038  0.002       160.0009
#>    residual.sd Num.Obs.fit Num.Obs.exponent  definition
#> 1 3.094998e-05         201             4014 unspecified

# four-point bending test (force and displacement) with a center span of 34 mm
plate <- synthesize_ramberg_osgood(
  slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
  yield.xp = 0.002 * 34, preload = 5,
  x.name = "displacement", y.name = "force", x.unit = "mm", y.unit = "N"
)
fit_ramberg_osgood(plate, displacement, force, offset = 0.002 * 34)$ramberg_osgood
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
#>       Relative x-Noise:        1.12417774469054e-14
#>       --> pass
#>     y
#>       Relative y-Noise:        0.00695581304361902
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.00107860381368307
#>       Number of Points:        799
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: -0.00674809237350285
#>       Number of Points:        799
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.745861148197597
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             48.9973777347548 N/mm
#>       True Intercept:          5.00110723678464 N
#>       y-Range:                 4.99847402795581 N - 74.490020142831 N
#> Ramberg-Osgood fitting:
#>       Yield Point:             131.02122444832 N
#>       Exponent n:              10.6207594349888
#>       Points used for fitting: 322
#>       Yield Point (offset):    131.00173241603 N

#>    yield.y exponent            K    slope intercept offset yield.y.offset
#> 1 131.0212 10.62076 1.975385e-06 48.99738  5.001107  0.068       131.0017
#>    residual.sd Num.Obs.fit Num.Obs.exponent  definition
#> 1 0.0001526186         322              322 unspecified
```
