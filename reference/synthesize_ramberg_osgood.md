# Synthesize Test Data from Ramberg-Osgood Parameters

Synthesize Test Data by Ramberg-Osgood equation when the exponent is
known, e.g. from
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md).
See
[`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
for creating data from ultimate stress and strain as given in data
sheets.

## Usage

``` r
synthesize_ramberg_osgood(
  slope,
  yield.y = NULL,
  exponent,
  ultimate.x = NULL,
  ultimate.y = NULL,
  yield.xp = 0.002,
  K = NULL,
  ...
)
```

## Arguments

- slope:

  Slope in the linear region.

- yield.y:

  y-value at the yield point, i.e. at a plastic deformation of
  `yield.xp`.

- exponent:

  Exponent \\n\\ of the Ramberg-Osgood equation (inverse of the strain
  hardening exponent).

- ultimate.x, ultimate.y:

  Maximum of the data. Give either the x- or the y-value.

- yield.xp:

  Plastic deformation at the yield point. Defaults to 0.002.

- K:

  Constant of the original formulation. Can be given instead of
  `yield.y`.

- ...:

  Parameters for simulating the measurement are passed to
  [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md):
  `offset`, `toe.start.y`, `toe.start.slope`, `toe.end.y`, `enob.x`,
  `enob.y`, `enob.x_noise`, `enob.y_noise`, `x.name`, `y.name`,
  `x.unit`, `y.unit`, `n.points`, `definition.parameters`,
  `definition.output`, `nu`, and `preload`.

## Value

A data.frame with the synthetic data. Units (when provided) are given as
variable labels.

## Details

Hill's formulation of the Ramberg-Osgood equation is used:

\$\$\varepsilon = \frac{\sigma}{E} +
\varepsilon\_{y}\cdot\left(\frac{\sigma}{\sigma\_{y}}\right)^n\$\$

The original formulation by Ramberg and Osgood uses the constant \\K\\
instead of a yield point:

\$\$\varepsilon = \frac{\sigma}{E} +
K\cdot\left(\frac{\sigma}{E}\right)^n\$\$

Give either `yield.y` or `K`.

The equation can also be used to create force-displacement data of
bending tests. In this case, `slope` is the stiffness, `yield.y` the
force at yield, and `yield.xp` the plastic displacement at yield, e.g.
0.002 times the center span as given in ASTM F382 for four-point
bending. Definitions of stress and strain do not apply.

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
decrease between points when noise is added.

No necking is modeled: `ultimate.x` is the strain at ultimate stress.

## References

Hill, H. N. (1944). Determination of stress-strain relations from
"offset" yield strength values. Aluminum Co of America Pittsburgh Pa.

Ramberg, W., & Osgood, W. R. (1943). Description of Stress-Strain Curves
by Three Parameters; National Advisory Committee for Aeronautics
Technical Note. NACA-TN-902.

## See also

[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
for getting the parameters from a test record.

## Examples

``` r
# Synthesize a test record resembling EN AW-6060-T66, add some noise
Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08,
  enob.y_noise = 3
)

plot(
  x = Al_6060_T66$strain, y = Al_6060_T66$stress,
  type = "l",
  xlab = "strain", ylab = "stress (in MPa)"
)


# force-displacement data of a four-point bending test (center span: 34 mm)
plate <- synthesize_ramberg_osgood(
  slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
  yield.xp = 0.002 * 34,
  x.name = "displacement", y.name = "force", x.unit = "mm", y.unit = "N"
)
```
