# Material Parameters for Finite Element Analysis

## Introduction

The elastic-plastic behavior of a metal is often given as a table of
stress and strain in finite element analysis (FEA). This vignette shows
how to create this table from a tensile test for Ansys, Abaqus,
CalculiX, code_aster, and Autodesk Inventor Nastran. It uses Young’s
modulus from the SDAR algorithm and the Ramberg-Osgood fit, see the
vignette on the [estimation of the yield
point](https://soylentorange.github.io/sdarr/articles/ramberg_osgood.md).

> **Important:** This requires a *uniaxial and homogeneous* stress,
> i.e. a tensile test up to the maximum force.

The table describes isotropic hardening. It does not consider any
dependence on the direction, the sign of the load, or the strain rate,
as it is found e.g. in bone or polymers.

## Stress-Strain Curve from a Tensile Test

### Ramberg-Osgood Fit

A test record resembling the aluminium alloy EN AW-6060-T66 is used as
an example. The fit is done in engineering values, which refer to the
initial dimensions of the sample.

``` r

library(sdarr)

Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35,
  ultimate.x = 0.08, enob.y_noise = 3
)
result <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering"
)
fit <- lapply(result$ramberg_osgood[c("slope", "yield.y", "exponent")], as.numeric)
```

The curve is used for larger strains as well, so check whether it
describes the whole test record. This is the case for this synthetic
example, but not for many real materials, see
[below](#validity-at-larger-strains).

### True Stress and Strain

For large deformations, FEA programs use true stress and strain, which
refer to the current dimensions. For homogeneous, uniaxial stress and
constant volume, engineering values can be converted via:

\\\sigma\_{true} = \sigma\_{engineering}\cdot(1 +
\varepsilon\_{engineering}) \tag{1}\\

\\\varepsilon\_{true} = \ln(1 + \varepsilon\_{engineering}) \tag{2}\\

The conversion is valid up to the maximum force only, as necking starts
afterwards. Data beyond the maximum is not used for the table.

Young’s modulus has to refer to true values as well. It is found by the
SDAR algorithm after converting the test record:

``` r

true_slope <- function(data) {
  result <- sdar(data, strain, stress,
    verbose = FALSE, plot = FALSE,
    definition.data = "engineering", definition.fit = "true"
  )
  as.numeric(result$sdar$finalSlope)
}
E.true <- true_slope(Al_6060_T66)
```

The strains within the linear region of a metal are small, so the
difference is only 0.2% in this example (69.1 GPa instead of 68.9 GPa).
Use engineering values to report Young’s modulus and yield point of a
tensile test.

### Tabular Data

The points are spaced evenly on the logarithmic scale of the plastic
strain, as the curvature is the highest at the onset of yielding.

``` r

# engineering values, from a plastic strain of 0.001% to the maximum of the test record
plastic.max <- 0.002 * (max(Al_6060_T66$stress) / fit$yield.y)^fit$exponent
plastic <- exp(seq(log(1e-5), log(plastic.max), length.out = 15))
stress <- fit$yield.y * (plastic / 0.002)^(1 / fit$exponent)
strain <- stress / fit$slope + plastic

# true stress and strain, the first point defines the onset of yielding
# slope: Young's modulus for true values
create_table <- function(strain, stress, slope) {
  material <- engineering_to_true(strain, stress)
  material$plastic.strain <- material$strain - material$stress / slope
  material$plastic.strain[1] <- 0
  material$total.strain <- material$plastic.strain + material$stress / slope
  material
}
material <- create_table(strain, stress, E.true)
```

| Plastic strain | Total strain | True stress (in MPa) |
|---------------:|-------------:|---------------------:|
|       0.000000 |     0.001508 |                104.1 |
|       0.000018 |     0.001607 |                109.7 |
|       0.000035 |     0.001708 |                115.5 |
|       0.000067 |     0.001829 |                121.7 |
|       0.000127 |     0.001983 |                128.2 |
|       0.000241 |     0.002197 |                135.1 |
|       0.000457 |     0.002518 |                142.3 |
|       0.000865 |     0.003037 |                150.0 |
|       0.001639 |     0.003929 |                158.1 |
|       0.003102 |     0.005518 |                166.8 |
|       0.005866 |     0.008418 |                176.3 |
|       0.011076 |     0.013779 |                186.7 |
|       0.020864 |     0.023740 |                198.6 |
|       0.039131 |     0.042216 |                213.1 |
|       0.072810 |     0.076172 |                232.2 |

Table 1: Tabular data for multilinear isotropic hardening {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

### Onset of Yielding

All of the programs require the stress at the *onset of yielding*,
i.e. at the end of the linear elastic range (here: 104 MPa). It is not
the yield point at 0.2% offset strain (here: 160 MPa):

- For Ansys, Abaqus, CalculiX, and code_aster, it is just the first line
  of the table.
- Inventor Nastran has an additional input for the initial yield stress.
  The yield strength from a data sheet must not be entered here.

The following plot compares the table to a deliberately incorrect input
(purple line), where the plastic deformation starts at the yield point.
The smooth transition is lost in this case:

![](material_parameters_files/figure-html/onset-plot-1.png)

The table (dots) agrees with the tensile test, while the incorrect input
overestimates the stress by up to 16%.

### Extrapolation

Table 1 ends at the maximum force of the tensile test, i.e. at a plastic
strain of 7.3%. Larger strains may occur in a simulation, e.g. at
notches or contacts. The programs continue the table in different ways:

- Ansys (according to the Ansys Innovation Space),
  [Abaqus](https://ceae-server.colorado.edu/v2016/books/usb/pt05ch23s02abm17.html),
  and CalculiX keep the last stress constant.
- code_aster needs a setting for this: the simulation is stopped, the
  last stress is kept constant, or the last line is extended.
- Inventor Nastran extends the line through the last two points
  according to its
  [documentation](https://help.autodesk.com/cloudhelp/2017/ENU/NSTRN-Reference/files/GUID-B34DA9FD-F3BC-469F-9312-614F6C633FA3.htm).

Both a constant stress and an extended line are assumptions and are not
based on the test record. So check whether the strains of the simulation
exceed the range of the table.

The table can be extended by an additional point at a very large strain
when the same behavior is needed for all of the programs. This is
optional and not used for the examples below:

``` r

last <- material[nrow(material), ]
last$stress <- last$stress + 0.001
last$plastic.strain <- 1
last$total.strain <- last$plastic.strain + last$stress / E.true
material.extended <- rbind(material, last)
```

The stress is nearly constant in this example. It is raised by 0.001
MPa, as Ansys Workbench does not accept equal values. Use a higher
stress for the last point when the simulation does not converge.

## Material Definition in FEA Software

All of the programs in this section expect true stress and true strain.
The simulation has to consider the change of the cross-section, which
has to be switched on for large strains: *Large Deflection* in Ansys,
`NLGEOM` in Abaqus and CalculiX, `GDEF_LOG` in code_aster, and the
parameter `NLTRUESTRESS` in Autodesk Inventor Nastran. Autodesk Fusion
does not provide such an option in version 2707.1.38 (December 2026),
see [appendix](#autodesk-fusion).

The difference between true and engineering stress is about as large as
the strain, i.e. it is negligible at the yield point and amounts to
about 8% at a strain of 8%.

| Program | Strain | Beginning of the table | Definition of the material |
|:---|:---|:---|:---|
| Ansys | plastic | onset of yielding at zero plastic strain | *Multilinear Isotropic Hardening* in Workbench, or the command `TB,PLASTIC` with the option `MISO` |
| Abaqus, CalculiX | plastic | onset of yielding at zero plastic strain | `*PLASTIC` |
| code_aster | total | onset of yielding at a strain of stress / E | `TRACTION` with the behavior `VMIS_ISOT_TRAC` |
| Autodesk Inventor Nastran | total | origin, followed by the onset of yielding at a strain of stress / E | nonlinear material of the type *Plastic* |

Use the same Young’s modulus for the table and for the elastic behavior,
here `E.true`, as it is needed to calculate the plastic strain.
Poisson’s ratio is not available from the test record and has to be
provided. Units are N, mm, and MPa.

### Ansys

In Workbench, the material is defined by *Multilinear Isotropic
Hardening* in the *Engineering Data*. Save plastic strain and true
stress as text file, separated by tabs:

``` r

sprintf("%.6f\t%.3f", material$plastic.strain, material$stress) |>
  writeLines("material.txt")
```

- Import the file by a right click into the empty table (*Import
  Delimited Data*). Select both columns, the tab as delimiter, and the
  units (mm mm^-1 and MPa).
- The decimal separator has to match the language of Workbench,
  e.g. German needs decimal commas. Insert
  `chartr(old = ".", new = ",") |>` before
  [`writeLines()`](https://rdrr.io/r/base/writeLines.html) to create
  them. Otherwise, the decimal points were ignored without any warning
  in our tests, and the values were wrong by orders of magnitude. So
  check the imported values.
- The stress has to increase from line to line. Equal values are marked
  as invalid.
- Switch on *Large Deflection* in the settings of the analysis.

The commands for Mechanical APDL are created by the following lines:

``` r

cat(
  sprintf("MP,EX,1,%.0f", E.true),
  "MP,PRXY,1,0.33",
  sprintf("TB,PLASTIC,1,1,%d,MISO", nrow(material)),
  sprintf("TBPT,DEFI,%.6f,%.3f", material$plastic.strain, material$stress),
  sep = "\n"
)
#> MP,EX,1,69061
#> MP,PRXY,1,0.33
#> TB,PLASTIC,1,1,15,MISO
#> TBPT,DEFI,0.000000,104.112
#> TBPT,DEFI,0.000018,109.674
#> TBPT,DEFI,0.000035,115.535
#> TBPT,DEFI,0.000067,121.711
#> TBPT,DEFI,0.000127,128.221
#> TBPT,DEFI,0.000241,135.088
#> TBPT,DEFI,0.000457,142.337
#> TBPT,DEFI,0.000865,150.006
#> TBPT,DEFI,0.001639,158.146
#> TBPT,DEFI,0.003102,166.845
#> TBPT,DEFI,0.005866,176.253
#> TBPT,DEFI,0.011076,186.650
#> TBPT,DEFI,0.020864,198.572
#> TBPT,DEFI,0.039131,213.062
#> TBPT,DEFI,0.072810,232.176
```

### Abaqus and CalculiX

Abaqus and CalculiX share the same syntax and expect the stress first:

``` r

cat(
  "*MATERIAL, NAME=Al_6060_T66",
  "*ELASTIC", sprintf("%.0f, 0.33", E.true),
  "*PLASTIC", sprintf("%.3f, %.6f", material$stress, material$plastic.strain),
  sep = "\n"
)
#> *MATERIAL, NAME=Al_6060_T66
#> *ELASTIC
#> 69061, 0.33
#> *PLASTIC
#> 104.112, 0.000000
#> 109.674, 0.000018
#> 115.535, 0.000035
#> 121.711, 0.000067
#> 128.221, 0.000127
#> 135.088, 0.000241
#> 142.337, 0.000457
#> 150.006, 0.000865
#> 158.146, 0.001639
#> 166.845, 0.003102
#> 176.253, 0.005866
#> 186.650, 0.011076
#> 198.572, 0.020864
#> 213.062, 0.039131
#> 232.176, 0.072810
```

CalculiX and Abaqus also provide the Ramberg-Osgood equation as material
model (`*DEFORMATION PLASTICITY`). This model was tested with CalculiX
2.24 for the same tensile test: when the load was removed, the element
returned on the loading curve and no permanent deformation was left. So
it behaves like a nonlinear elastic material and is suitable for
increasing loads only. This agrees with the [documentation of
Abaqus](https://docs.software.vt.edu/abaqusv2024/English/SIMACAETHERefMap/simathe-c-deformplast.htm),
which states that there is no criterion for unloading. Use the table
when the load is removed or when the permanent deformation is of
interest.

### code_aster

The table contains the total strain and starts at the onset of yielding,
i.e. without the origin:

``` r

cat(
  "CURVE = DEFI_FONCTION(NOM_PARA='EPSI', NOM_RESU='SIGM',",
  "  PROL_GAUCHE='EXCLU', PROL_DROITE='EXCLU', VALE=(",
  sprintf("  %.8f, %.3f,", material$total.strain, material$stress),
  "))",
  "Al = DEFI_MATERIAU(TRACTION=_F(SIGM=CURVE),",
  sprintf("  ELAS=_F(E=%.0f, NU=0.33))", E.true),
  sep = "\n"
)
#> CURVE = DEFI_FONCTION(NOM_PARA='EPSI', NOM_RESU='SIGM',
#>   PROL_GAUCHE='EXCLU', PROL_DROITE='EXCLU', VALE=(
#>   0.00150754, 104.112,
#>   0.00160651, 109.674,
#>   0.00170798, 115.535,
#>   0.00182904, 121.711,
#>   0.00198337, 128.221,
#>   0.00219672, 135.088,
#>   0.00251755, 142.337,
#>   0.00303736, 150.006,
#>   0.00392884, 158.146,
#>   0.00551781, 166.845,
#>   0.00841774, 176.253,
#>   0.01377878, 186.650,
#>   0.02373968, 198.572,
#>   0.04221611, 213.062,
#>   0.07617182, 232.176,
#> ))
#> Al = DEFI_MATERIAU(TRACTION=_F(SIGM=CURVE),
#>   ELAS=_F(E=69061, NU=0.33))
```

- Set the behavior in `STAT_NON_LINE` by
  `COMPORTEMENT=_F(RELATION='VMIS_ISOT_TRAC', DEFORMATION='GDEF_LOG')`.
- The simulation stops at the end of the table for
  `PROL_DROITE='EXCLU'`, so an extrapolation is not overlooked. Use
  `CONSTANT` or `LINEAIRE` to continue.

### Autodesk Inventor Nastran

Set the parameter
[`NLTRUESTRESS`](https://help.autodesk.com/view/NINCAD/2025/ENU/?guid=GUID-F00AFFC4-EB78-4156-99A9-9B59773B392D)
to `ON` (*Parameters* in the model tree, *Nonlinear Solution Processor
Parameters*). The change of the cross-section is considered in this
case, and the force is correct for both tension and compression, see
[verification](#verification). *Large Displacements* has to be switched
on in the options of the analysis, too.

The type of the material is *Plastic* and the table contains the total
strain. The strain at the onset of yielding [has to
match](https://www.autodesk.com/support/technical/article/caas/sfdcarticles/sfdcarticles/How-to-enter-stress-strain-data-in-Nastran-to-look-like-provided-data.html)
the initial yield stress divided by Young’s modulus. The first two lines
are filled in automatically, when Young’s modulus and the initial yield
stress were entered before:

``` r

rbind(0, material[c("total.strain", "stress")]) |>
  head(4) |>
  print(row.names = FALSE)
#>  total.strain   stress
#>   0.000000000   0.0000
#>   0.001507543 104.1123
#>   0.001606507 109.6742
#>   0.001707982 115.5347
```

Use *Save New Material* to store the table in a material library, as it
can be loaded for other models from there.

## Verification

The input was checked by simulating a tensile and a compression test: a
cube with an edge length of 10 mm was stretched or compressed in one
direction, while it was free to deform in the other directions. The
reference force follows from the true stress and the current
cross-section. For constant volume, it is given by the initial
cross-section (\\A_0\\ = 100 mm²) and the true strain:

\\F\_{tension} = \sigma\_{true}\cdot A_0\cdot e^{-\varepsilon\_{true}}
\tag{3}\\

\\F\_{compression} = \sigma\_{true}\cdot A_0\cdot
e^{\left\|\varepsilon\_{true}\right\|} \tag{4}\\

The true strain follows from eq. (2), where the engineering strain is
negative for compression. The true stress is found from the
Ramberg-Osgood fit for the absolute value of the true strain, i.e. the
same curve is used for tension and compression. The corresponding
engineering stress of the tensile test has to be calculated numerically
from eq. (5):

\\e^{\left\|\varepsilon\_{true}\right\|} - 1 =
\frac{\sigma\_{engineering}}{E} +
0.002\cdot\left(\frac{\sigma\_{engineering}}{\sigma_y}\right)^n
\tag{5}\\

\\\sigma\_{true} = \sigma\_{engineering}\cdot
e^{\left\|\varepsilon\_{true}\right\|} \tag{6}\\

The parameters are those of the fit in engineering values: Young’s
modulus \\E\\ = 68916 MPa, yield point \\\sigma_y\\ = 160.01 MPa, and
exponent \\n\\ = 12.29.

![](material_parameters_files/figure-html/verification-plot-1.png)

The second plot shows the deviation from the reference for all of the
steps of the simulation within the range of Table 1:

![](material_parameters_files/figure-html/deviation-plot-1.png)

The deviation is below 0.5% for the whole range of the table. It is
mainly caused by the table itself, as the stress is interpolated
linearly between the points: CalculiX, code_aster, and Ansys agree with
the force calculated from Table 1 (gray line) within about 0.1%. The
force of Inventor Nastran differs from it by up to 0.6% for large
compressive strains.

CalculiX 2.24, code_aster 18.2.1, Ansys 2027 R1, and Inventor Nastran
2027 were used. The input for Ansys was checked in Workbench and by the
commands for Mechanical APDL. The input for Abaqus follows its
documentation and was not checked by a simulation. It is recommended to
simulate this tensile test for the program used. Reference forces are
given in Table 2 of the [appendix](#autodesk-fusion).

## Validity at Larger Strains

### Limits of the Ramberg-Osgood Equation

The exponent describes the vicinity of the yield point by default. It
should not be used for much larger strains without checking, as the
hardening of many materials cannot be described by a single exponent:

- Based on the yield strength at 0.2% offset strain, the root mean
  square error of the Ramberg-Osgood equation was below 1% of the yield
  strength for 90% of 2357 tensile tests \[[1](#references)\]. So it is
  suitable for small plastic strains.
- The curve deviates by up to about 60% from the test record at larger
  strains for the 10 real tensile tests of the TENSTAND data files, see
  the article on the
  [validation](https://soylentorange.github.io/sdarr/articles/tenstand_validation.html).
  The exponent can also be found from the whole curve using
  `interval.exponent`. This reduces the deviation to less than 30%, but
  the onset of yielding is described less accurately.
- The handbook MMPDS for aerospace materials gives the exponent for the
  range up to the yield point only and uses the test record for larger
  strains \[[2](#references)\].

Fit the engineering values and convert the curve to true values
afterwards, as shown above: the curve fitted in engineering values was
closer to the test record for 8 of the 10 real tensile tests of the
TENSTAND data files (steels, a nickel alloy, and aluminium alloys).

### Combination with the Test Record

Use the Ramberg-Osgood fit up to the yield point, where the plastic
strain is small and hard to measure, and the test record itself above
the yield point. The following example is a synthetic test record with
two stages of hardening, as it is found e.g. for stainless steels
\[[3](#references)\].

``` r

# first stage: Ramberg-Osgood equation up to the yield point of 300 MPa, exponent of 12
# second stage: starts at the yield point with the same tangent, exponent of 4
E <- 200000
stress <- seq(0, 600, by = 1)
strain <- stress / E + 0.002 * (stress / 300)^12
above <- stress > 300
E.yield <- E / (1 + 0.002 * 12 * E / 300)
strain[above] <- 0.002 + 300 / E + (stress[above] - 300) / E.yield +
  0.25 * ((stress[above] - 300) / 300)^4
steel <- data.frame(strain, stress)

steel.result <- fit_ramberg_osgood(steel, strain, stress,
  verbose = FALSE, plot = FALSE, definition.data = "engineering"
)
steel.fit <- lapply(steel.result$ramberg_osgood[c("slope", "yield.y", "exponent", "intercept")],
                    as.numeric)

# below the yield point: Ramberg-Osgood fit
plastic.below <- exp(seq(log(1e-5), log(0.002), length.out = 8))
stress.below <- steel.fit$yield.y * (plastic.below / 0.002)^(1 / steel.fit$exponent)

# above the yield point: test record up to the maximum, the stress must not decrease
# engineering values are used up to here, so the slope of the fit is subtracted
record <- steel[seq_len(which.max(steel$stress)), ]
record$plastic <- record$strain - (record$stress - steel.fit$intercept) / steel.fit$slope
plastic.above <- exp(seq(log(0.002), log(max(record$plastic)), length.out = 11))[-1]
stress.above <- approx(record$plastic, record$stress, plastic.above, ties = max)$y
stress.above <- cummax(pmax(stress.above, steel.fit$yield.y))

plastic <- c(plastic.below, plastic.above)
stress <- c(stress.below, stress.above)

# conversion to true values
steel.E.true <- true_slope(steel)
steel.table <- create_table(stress / steel.fit$slope + plastic, stress, steel.E.true)
```

The plot on the right shows the transition from the fit to the test
record at the yield point (blue dot). It is marked by a frame in the
plot on the left:

![](material_parameters_files/figure-html/combine-plot-1.png)

For noisy test records, smooth the stress above the yield point first,
e.g. with
[`stats::smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html),
as single points are used for the table.

## Conclusion

- **Source of the data:** use a tensile test up to the maximum force.
  Evaluate the test in engineering values and convert the curve to true
  values afterwards.
- **True values:** use true values for the table and for Young’s
  modulus. Consider large deformations in the simulation, i.e. switch on
  *Large Deflection* in Ansys, `NLGEOM` in Abaqus and CalculiX,
  `GDEF_LOG` in code_aster, and both *Large Displacements* and
  `NLTRUESTRESS` in Inventor Nastran.
- **Onset of yielding:** the table starts at the end of the linear
  elastic range and not at the yield point at 0.2% offset strain.
  Otherwise, the stress is overestimated at small plastic strains.
- **Range:** the Ramberg-Osgood fit describes small plastic strains. Use
  the test record above the yield point when the hardening cannot be
  described by a single exponent.
- **Extrapolation:** check whether the strains of the simulation exceed
  the range of the table. The stress beyond the table is an assumption
  and depends on the program.
- **Verification:** simulate a tensile test to check the input for the
  program used.

## Appendix: Limitations of Autodesk Fusion

Autodesk Fusion (version 2707.1.38) calculates the force from the
initial cross-section. The settings are given in the output of the
solver, which is part of the exported file (`.f3d`): large displacements
are switched on (`LGDISP`), while `NLTRUESTRESS` is switched off. This
is the default of Inventor Nastran as well, but no option to change it
was found in Fusion. So neither true nor engineering values are correct
for all types of load, and it is recommended to use Fusion for strains
up to about 1% only.

Table 2 shows the results for the tensile and the compression test
described in the section on the [verification](#verification):

| Load        | Strain | Reference force (in N) | True values | Engineering values |
|:------------|-------:|-----------------------:|------------:|-------------------:|
| tension     |   0.4% |                  15796 |       +0.4% |              -0.1% |
| tension     |   1.0% |                  17802 |       +0.7% |              -0.3% |
| tension     |   2.0% |                  19066 |       +1.8% |              -0.4% |
| tension     |   4.0% |                  20292 |       +4.0% |              -0.3% |
| tension     |   7.2% |                  21343 |       +7.4% |              -0.4% |
| compression |   0.4% |                  15934 |       -0.5% |              -0.9% |
| compression |   1.0% |                  18183 |       -1.4% |              -2.4% |
| compression |   2.0% |                  19890 |       -2.4% |              -4.4% |
| compression |   4.0% |                  22097 |       -4.3% |              -8.3% |
| compression |   7.2% |                  24941 |       -7.8% |             -14.6% |

Table 2: Reference force and deviation of the force simulated by
Autodesk Fusion {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

- **Strains up to about 1%:** the error of the force was below 3% for
  both true and engineering values.
- **Larger strains, tension:** the force is overestimated for true
  values. Engineering values agree with the reference, as they already
  include the decreasing cross-section.
- **Larger strains, compression:** the force is underestimated for both,
  and the error is larger for engineering values.
- **Larger strains, bending:** this was not simulated, but estimated for
  a rectangular cross-section. With a strain of 7.2% at the surface, the
  bending moment is underestimated by about 5% for engineering values,
  while the errors of the tensile and the compressive side nearly cancel
  out for true values.

Inventor Nastran returns the same forces for engineering values when
`NLTRUESTRESS` is switched off (difference below 0.1%). Large rotations,
e.g. of a slender beam, were not tested.

The
[documentation](https://help.autodesk.com/cloudhelp/ENU/Fusion-Simulate/files/SIM-NL-MATERIAL-PROPS-CONCEPT.htm)
prefers true values without considering the type of load. It also
[states](https://help.autodesk.com/cloudhelp/ENU/Fusion-Simulate/files/GUID-FB34EA0E-86C6-4896-9926-23D9636DD996.htm)
that each load increment is solved for the deformed structure, but it
does not tell whether the stress refers to the initial or to the current
cross-section.

### Definition of the Material

The table is the same as for Inventor Nastran, i.e. it contains the
total strain and starts at the origin. It is imported as a csv file
without header:

``` r

write.table(rbind(0, material[c("total.strain", "stress")]), "material.csv",
  sep = ",", dec = ".", row.names = FALSE, col.names = FALSE
)
```

Copy a metal to the favorites, enter Young’s modulus and Poisson’s
ratio, and select the type *Plastic* in the advanced properties. Enter
the first stress of the table (here: 104.1 MPa) as initial yield stress
and import the file there. Assign the material to the study at the end:
the study uses a copy, and later changes of the favorites were not
transferred to this copy in our tests.

## References

1.  Papirno, R. (1982). Goodness-of-fit of the Ramberg-Osgood analytic
    stress-strain curve to tensile test data. Journal of Testing and
    Evaluation, 10(6), 263-268. [doi:
    10.1520/JTE10264J](https://doi.org/10.1520/JTE10264J)
2.  Rice, R. C., Jackson, J. L., Bakuckas, J., & Thompson, S. (2003).
    Metallic Materials Properties Development and Standardization
    (MMPDS). DOT/FAA/AR-MMPDS-01, Federal Aviation Administration,
    Washington, D.C. Section 9.8.4.
3.  Rasmussen, K. J. R. (2003). Full-range stress-strain curves for
    stainless steel alloys. Journal of Constructional Steel Research,
    59(1), 47-61. [doi:
    10.1016/S0143-974X(02)00018-4](https://doi.org/10.1016/S0143-974X%2802%2900018-4)
