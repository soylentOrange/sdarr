# Convert between Engineering and True Stress and Strain

Engineering stress and strain refer to the initial, true stress and
strain to the current dimensions of the specimen. Material tests are
typically evaluated in engineering values, whereas finite element
software typically requires true values.

## Usage

``` r
engineering_to_true(
  strain,
  stress,
  nu = 0.5,
  loading = c("tension", "compression")
)

true_to_engineering(
  strain,
  stress,
  nu = 0.5,
  loading = c("tension", "compression")
)
```

## Arguments

- strain, stress:

  Numeric vectors of the same length.

- nu:

  Poisson's ratio used for the change of the cross-section. Defaults to
  0.5, i.e. constant volume.

- loading:

  Either `"tension"` or `"compression"`. Give positive values for strain
  and stress in both cases.

## Value

A data.frame with the columns `strain` and `stress`.

## Details

The conversion is only valid for a homogeneous, uniaxial state of stress
in the gauge section. It must not be used

- after the onset of necking, i.e. beyond the maximum engineering stress
  in a tensile test,

- for bending tests (inhomogeneous distribution of stress), or

- for force-displacement data.

Strain must be dimensionless (not in percent) and zero in the unloaded
state.

True strain is `log(1 + strain)`. True stress is
`stress * (1 + strain)^(2 * nu)`, which is the commonly used
`stress * (1 + strain)` for constant volume (`nu = 0.5`). Constant
volume is a good approximation for plastic deformation of metals.
Elastic deformation is not isochoric; using Poisson's ratio of the
material (e.g. 0.33 for aluminium) is more accurate, when only the
elastic region is of interest.

## Note

Both definitions share the same slope at zero strain, but the slope of a
line in engineering values is approx.
`slope * (1 + (1 + 4 * nu) * strain)` in true values. The difference is
thus small for metals (approx. 0.2 % for the Young's modulus of
aluminium), but not for materials with a linear region extending to
larger strains (e.g. polymers).

## Examples

``` r
true <- engineering_to_true(strain = c(0, 0.001, 0.05), stress = c(0, 69, 200))
true
#>         strain  stress
#> 1 0.0000000000   0.000
#> 2 0.0009995003  69.069
#> 3 0.0487901642 210.000
true_to_engineering(true$strain, true$stress)
#>   strain stress
#> 1  0.000      0
#> 2  0.001     69
#> 3  0.050    200
```
