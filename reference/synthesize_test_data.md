# Synthesize Test Data

Synthesize Test Data by Ramberg-Osgood equation.

## Usage

``` r
synthesize_test_data(
  slope,
  yield.y,
  yield.xp = 0.002,
  ultimate.y,
  ultimate.x,
  offset = 0,
  toe.start.y = 0,
  toe.start.slope = slope,
  toe.end.y = 0,
  enob.x = 14,
  enob.y = 14,
  enob.x_FS = NULL,
  enob.y_FS = NULL,
  enob.x_noise = 0,
  enob.y_noise = 0,
  x.name = "strain",
  y.name = "stress",
  x.unit = NULL,
  y.unit = "MPa",
  n.points = NULL,
  definition.parameters = c("engineering", "true"),
  definition.output = c("engineering", "true"),
  nu = 0.5,
  preload = 0
)
```

## Arguments

- slope:

  Slope in the linear region.

- yield.y:

  y-value at yield point, i.e. at a plastic deformation of `yield.xp`.

- yield.xp:

  Plastic deformation at yield point. Defaults to 0.002.

- ultimate.y:

  Maximum y-value in the post-linear region.

- ultimate.x:

  Maximum x-value in the post-linear region (dimensionless, i.e. not in
  percent, when data is to be converted).

- offset:

  Value of y-offset, i.e. a constant error of the y-values.

- toe.start.y:

  Intersection of toe-region with y-axis (before adding an offset).

- toe.start.slope:

  Initial slope of toe region.

- toe.end.y:

  End of toe region. Without a toe region, when set to 0.

- enob.x:

  Effective number of bits for the synthetic data x-range. Used for
  quantization, i.e. x-values will have `2^enob.x` levels. Will also
  determine the number of points in the returned data, when `n.points`
  is not given.

- enob.y:

  Effective number of bits for the synthetic data y-range. Used for
  quantization, i.e. y-values will have `2^enob.y` levels.

- enob.x_FS, enob.y_FS:

  Deprecated, without any effect. The resolution is solely determined by
  `enob.x` and `enob.y`.

- enob.x_noise, enob.y_noise:

  Add noise to the data. Give the number of bits affected by noise:
  normally distributed noise with a standard deviation of
  `2^enob_noise - 1` quantization levels is added before quantization.

- x.name:

  Name for x-values. Defaults to `"strain"`.

- y.name:

  Name for y-values. Defaults to `"stress"`.

- x.unit:

  Unit for x-values. Can be `NULL`.

- y.unit:

  Unit for y-values. Can be `NULL`. Defaults to `"MPa"`.

- n.points:

  Number of points in the returned data. Defaults to `2^enob.x`.

- definition.parameters:

  Definition of stress and strain for the material parameters, i.e.
  slope, yield, and ultimate values. Either `"engineering"` (e.g. from a
  data sheet) or `"true"` (e.g. from a material model for finite element
  analysis).

- definition.output:

  Definition of stress and strain for the returned data, either
  `"engineering"` or `"true"`.

- nu:

  Poisson's ratio used for converting between both definitions, see
  [`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md).

- preload:

  The recording starts when this y-value is reached, and x is zero at
  this point. Give without `offset`.

## Value

A data.frame with the synthetic data. Units (when provided) are given as
variable labels.

## Details

Use the Ramberg-Osgood equation in the formulation of Hill to create
synthetic data similar to quasi-static mechanical testing. Parameters K
and n of the Ramberg-Osgood equation are calculated from the
yield-strength (typically at 0.2% offset) and a second point in the
post-yield region (e.g. the point of ultimate stress) as proposed by
Hill.

## Note

As random values are drawn, set a
[`random seed`](https://rdrr.io/r/base/Random.html) beforehand to get
reproducible results.

## Measurement model

Sensors measure engineering values. So toe region, noise, offset, and
quantization are applied to engineering values, regardless of the
definitions chosen for parameters and output. Points are equidistant in
(error-free) engineering strain. Noise in x- and y-values is independent
and values are given in the order of recording. Thus, x-values may
decrease between points, when noise is added.

No necking is modeled: `ultimate.x` is the strain at ultimate stress.

## References

Hill, H. N. (1944). Determination of stress-strain relations from
"offset" yield strength values. Aluminum Co of America Pittsburgh Pa.

Ramberg, W., & Osgood, W. R. (1943). Description of Stress-Strain Curves
by Three Parameters; National Advisory Committee for Aeronautics
Technical Note. NACA-TN-902.

## See also

[`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
for creating data with a given exponent.

## Examples

``` r
# Synthesize a test record resembling EN AW-6060-T66
Al_6060_T66 <- synthesize_test_data(
  slope = 69000,
  yield.y = 160,
  ultimate.y = 215,
  ultimate.x = 0.08
)

plot(
  x = Al_6060_T66$strain, y = Al_6060_T66$stress,
  type = "l",
  xlab = "strain", ylab = "stress (in MPa)"
)


# the same material in terms of true stress and strain
Al_6060_T66.true <- synthesize_test_data(
  slope = 69000,
  yield.y = 160,
  ultimate.y = 215,
  ultimate.x = 0.08,
  definition.output = "true"
)
```
