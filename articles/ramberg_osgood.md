# Yield Point and Ramberg-Osgood Fitting

## Introduction

The SDAR-algorithm finds the slope of the linear region in a test
record. When testing ductile materials, the yield point and the
hardening behavior are usually of interest as well. This vignette shows
how to get both of them with
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
from tensile tests and four-point bending tests, and how to create
synthetic data from given Ramberg-Osgood parameters with
[`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md).
See the [nomenclature](#nomenclature) for the symbols used.

## Theory

### Ramberg-Osgood Equation

The Ramberg-Osgood equation is a heuristic material model of the stress
(\\\sigma\\) strain (\\\varepsilon\\) characteristics of ductile
materials with a smooth elastic-plastic transition \[[1](#references)\]:

\\\varepsilon = \frac{\sigma}{E} + K\cdot\left(\frac{\sigma}{E}\right)^n
\tag{1}\\

where \\n\\, \\K\\ and \\E\\ (Young’s modulus) are constants that depend
on the material being considered.

An alternative formulation by Hill \[[2](#references)\] implements a
practical approach by using the yield point (\\\sigma_y\\), which is
assumed to be at an offset strain of 0.2%:

\\\varepsilon = \frac{\sigma}{E} +
0.002\cdot\left(\frac{\sigma}{\sigma_y}\right)^n \tag{2}\\

Both formulations are equivalent. Comparing eqs. (1) and (2) gives:

\\K = 0.002\cdot\left(\frac{E}{\sigma_y}\right)^n \tag{3}\\

### Finding Yield Point and Exponent

With Young’s modulus from the SDAR-algorithm, the plastic strain is
known for each of the data points:

\\\varepsilon\_{plastic} = \varepsilon - \frac{\sigma}{E} =
0.002\cdot\left(\frac{\sigma}{\sigma_y}\right)^n \tag{4}\\

Taking the natural logarithm and solving for stress leads to a linear
equation:

\\\ln(\sigma) =
\frac{1}{n}\cdot\ln\left(\frac{\varepsilon\_{plastic}}{0.002}\right) +
\ln(\sigma_y) \tag{5}\\

So a linear regression of \\\ln(\sigma)\\ over
\\\ln(\varepsilon\_{plastic}/0.002)\\ provides both parameters: the
exponent \\n\\ is the inverse of the slope, and the yield point is found
from the intercept (\\\sigma_y=e^{intercept}\\). Ramberg and Osgood
already suggested to find the constants from the straight line in a
log-log plot \[[1](#references)\]. A comparable regression is used in
the UNCERT code of practice on the uncertainties of Ramberg-Osgood
parameters \[[3](#references)\]. Alternatively, the stress at a given
plastic strain can be found directly by nonlinear regression
\[[4](#references)\].

[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
uses a robust linear regression and limits the data to the vicinity of
the yield point. By default, these are the points with a plastic strain
of 80% to 125% of the offset strain (parameter `interval`). The range of
data used has an influence on the results: when fitting a power law to
test records without Lüders strain, Hyun et al. recommend to use only
data shortly after the onset of yielding for the yield strength, but the
whole curve for the exponent \[[5](#references)\]. Consequently, the
exponent provided by
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
describes the hardening in the vicinity of the yield point. When the
behavior at larger strains is of interest, use `interval.exponent` to
set a wider range for the exponent only and check the resulting curve.
The yield point is then still found in its vicinity and the exponent is
given by a robust linear regression through this yield point. See the
article on the [validation with the TENSTAND
datafiles](https://soylentorange.github.io/sdarr/articles/tenstand_validation.html)
for the influence of the range on the results of real tensile tests.

> **Sidenote:** The conventional offset method looks for the
> intersection between the measured data and the elastic line, which is
> shifted by the offset strain. It depends on few data points only and
> is sensitive to noise, e.g. the agreed yield strength for a synthetic
> test record with 1% noise is about 3% above the value without noise
> \[[6](#references)\]. Ramberg-Osgood fitting uses all points in the
> vicinity of the yield point. The result of the offset method is
> provided for comparison (`yield.y.offset`).

## Tensile Test

### Synthetic Test Data

A test record resembling the aluminium alloy EN AW-6060-T66 is created
from the Ramberg-Osgood parameters. Noise is added to the stress data.

``` r

Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35,
  ultimate.x = 0.08, enob.y_noise = 3
)
```

Use
[`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
instead, when the ultimate stress is known (e.g. from a data sheet), but
not the exponent.

### Ramberg-Osgood Fitting

``` r

Al_6060_T66.result <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering"
)
```

The SDAR-algorithm is run beforehand to find the slope of the linear
region. Alternatively, provide the result of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
using the parameter `sdar.result`. The results are given in table 1.

| Parameter                             | Input | Result |
|:--------------------------------------|------:|-------:|
| Slope (in MPa)                        | 69000 |  68916 |
| Yield Point (in MPa)                  |   160 | 160.01 |
| Exponent n                            | 12.35 |  12.29 |
| Yield Point by offset method (in MPa) |   160 | 160.07 |

Table 1: Results for the synthetic tensile test {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

The plot functions provided with the results are
[crated](https://github.com/r-lib/carrier), so you can call them
directly (e.g. `result$plots$final.fit()`), get them as ggplot2-graphics
using
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
or tap their environment to create your own graphic with ggplot2, see
the plots below for the linear regression according to [eq. (5)](#eq-5)
and for the resulting curve.

``` r

plot.env <- rlang::fn_env(Al_6060_T66.result$plots$regression)

# line from the results of the linear regression
plot.fit <- data.frame(x.log = c(-2, 2))
plot.fit$y.log <- log(plot.env$yield.y) + plot.fit$x.log / plot.env$exponent

# show the range next to the yield point only
plot.data <- subset(plot.env$plot.data, abs(x.log) <= 2)

ggplot(plot.data, aes(x = x.log, y = y.log, color = "test record")) +
  geom_line() +
  geom_point(data = plot.env$data.used, aes(color = "used data")) +
  geom_line(data = plot.fit, aes(color = "robust linear regression")) +
  geom_point(data = data.frame(x.log = 0, y.log = log(plot.env$yield.y)),
             aes(color = "yield point")) +
  theme_bw() +
  labs(title = "Yield Point Estimation by Ramberg-Osgood Fitting",
       x = "ln(plastic strain / 0.002)", y = "ln(stress)")
```

``` r

plot.env <- rlang::fn_env(Al_6060_T66.result$plots$final.fit)

# show the beginning of the test record only
plot.data <- subset(plot.env$plot.data, x.data <= 0.02)
plot.fit <- subset(plot.env$data.fit, x.fit <= 0.02)

# elastic line, shifted by the offset
plot.elastic <- data.frame(y.data = c(0, max(plot.data$y.data)))
plot.elastic$x.data <- (plot.elastic$y.data - plot.env$intercept) / plot.env$slope +
  plot.env$offset

ggplot(plot.data, aes(x = x.data, y = y.data, color = "test record")) +
  geom_line() +
  geom_line(data = plot.fit, aes(x = x.fit, y = y.fit, color = "Ramberg-Osgood fit")) +
  geom_line(data = plot.elastic, aes(color = "shifted elastic line"), linetype = "dashed") +
  geom_point(data = data.frame(x.data = plot.env$yield.x, y.data = plot.env$yield.y),
             aes(color = "yield point")) +
  theme_bw() +
  labs(title = "Ramberg-Osgood Fit for the Synthetic Tensile Test",
       x = "strain", y = "stress (in MPa)")
```

### Material Parameters for Finite Element Analysis

Material parameters are typically derived from tensile testing using
engineering stress and strain, which refer to the initial dimensions of
the sample. In finite element analysis (FEA), true stress and strain are
typically used, which refer to the current dimensions. For homogeneous,
uniaxial stress and constant volume, engineering values can be converted
via:

\\\sigma\_{true} = \sigma\_{engineering}\cdot(1 +
\varepsilon\_{engineering}) \tag{6}\\

\\\varepsilon\_{true} = \ln(1 + \varepsilon\_{engineering}) \tag{7}\\

Set `definition.fit = "true"` to get the parameters in terms of true
values:

``` r

Al_6060_T66.true <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering", definition.fit = "true"
)
Al_6060_T66.true$ramberg_osgood[c("slope", "yield.y", "exponent", "definition")]
#>     slope  yield.y exponent definition
#> 1 69060.9 160.8016  11.9727       true
```

To define a multilinear isotropic hardening, a table of plastic strain
vs. true stress is required next to Young’s modulus. It can be created
from the fitted curve in engineering values, see table 2. The points are
spaced evenly on the logarithmic scale of the plastic strain, as the
curvature is the highest at the onset of yielding.

``` r

# results of the fit in engineering values, Young's modulus in terms of true values
fit <- Al_6060_T66.result$ramberg_osgood[c("slope", "yield.y", "exponent")] |>
  lapply(as.numeric)
E.true <- as.numeric(Al_6060_T66.true$ramberg_osgood$slope)

# engineering values, from a plastic strain of 0.001% to the maximum of the test record
plastic.max <- 0.002 * (max(Al_6060_T66$stress) / fit$yield.y)^fit$exponent
plastic <- exp(seq(log(1e-5), log(plastic.max), length.out = 15))
stress <- fit$yield.y * (plastic / 0.002)^(1 / fit$exponent)
strain <- stress / fit$slope + plastic

# true stress and strain, the first point defines the onset of yielding
material <- engineering_to_true(strain, stress)
material$plastic.strain <- material$strain - material$stress / E.true
material$plastic.strain[1] <- 0
material$total.strain <- material$plastic.strain + material$stress / E.true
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

Table 2: Tabular data for multilinear isotropic hardening {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

Most programs expect true stress together with either the plastic or the
total strain (both logarithmic):

| Program | Strain | Beginning of the table | Definition of the material |
|:---|:---|:---|:---|
| Ansys | plastic | onset of yielding at zero plastic strain | `TB,PLASTIC,,,,MISO`, or *Multilinear Isotropic Hardening* in Workbench |
| Abaqus, CalculiX | plastic | onset of yielding at zero plastic strain | `*PLASTIC` |
| Autodesk Inventor Nastran | total | origin, followed by the onset of yielding at a strain of stress / E | nonlinear material of the type *Plastic* |
| Autodesk Fusion | total | origin, followed by the onset of yielding at a strain of stress / E | nonlinear material of the type *Plastic* |

> **Important:** The yield stress required by these programs is the
> *first point of the table*, i.e. the end of the linear elastic range
> (here: 104 MPa). It is not the yield point at 0.2% offset strain
> (here: 160 MPa). Otherwise, the smooth transition from elastic to
> plastic deformation gets lost and the stress is overestimated by up to
> 16% in this example.

The commands for Ansys are created by the following lines. Units are N,
mm, and MPa. Poisson’s ratio is not available from the test record and
has to be provided.

``` r

cat(
  sprintf("MP,EX,1,%.0f", E.true),
  "MP,PRXY,1,0.33",
  sprintf("TB,PLASTIC,1,1,%d,MISO", nrow(material)),
  sprintf("TBPT,DEFI,%.6f,%.1f", material$plastic.strain, material$stress),
  sep = "\n"
)
#> MP,EX,1,69061
#> MP,PRXY,1,0.33
#> TB,PLASTIC,1,1,15,MISO
#> TBPT,DEFI,0.000000,104.1
#> TBPT,DEFI,0.000018,109.7
#> TBPT,DEFI,0.000035,115.5
#> TBPT,DEFI,0.000067,121.7
#> TBPT,DEFI,0.000127,128.2
#> TBPT,DEFI,0.000241,135.1
#> TBPT,DEFI,0.000457,142.3
#> TBPT,DEFI,0.000865,150.0
#> TBPT,DEFI,0.001639,158.1
#> TBPT,DEFI,0.003102,166.8
#> TBPT,DEFI,0.005866,176.3
#> TBPT,DEFI,0.011076,186.7
#> TBPT,DEFI,0.020864,198.6
#> TBPT,DEFI,0.039131,213.1
#> TBPT,DEFI,0.072810,232.2
```

Abaqus and CalculiX share the same syntax and expect the stress first:

``` r

cat(
  "*MATERIAL, NAME=Al_6060_T66",
  "*ELASTIC", sprintf("%.0f, 0.33", E.true),
  "*PLASTIC", sprintf("%.1f, %.6f", material$stress, material$plastic.strain),
  sep = "\n"
)
#> *MATERIAL, NAME=Al_6060_T66
#> *ELASTIC
#> 69061, 0.33
#> *PLASTIC
#> 104.1, 0.000000
#> 109.7, 0.000018
#> 115.5, 0.000035
#> 121.7, 0.000067
#> 128.2, 0.000127
#> 135.1, 0.000241
#> 142.3, 0.000457
#> 150.0, 0.000865
#> 158.1, 0.001639
#> 166.8, 0.003102
#> 176.3, 0.005866
#> 186.7, 0.011076
#> 198.6, 0.020864
#> 213.1, 0.039131
#> 232.2, 0.072810
```

For Inventor Nastran and Fusion, the strain at the onset of yielding
[has to
match](https://www.autodesk.com/support/technical/article/caas/sfdcarticles/sfdcarticles/How-to-enter-stress-strain-data-in-Nastran-to-look-like-provided-data.html)
the initial yield stress divided by Young’s modulus. Enter the first
stress of the table as initial yield stress and use a csv-file or type
in the values:

``` r

rbind(0, material[c("total.strain", "stress")]) |> head(4)
#>   total.strain   stress
#> 1  0.000000000   0.0000
#> 2  0.001507543 104.1123
#> 3  0.001606507 109.6742
#> 4  0.001707982 115.5347
```

The table was checked for CalculiX 2.24 by simulating the tensile test
with a single element: the force deviates by less than 1% from the
Ramberg-Osgood curve in engineering values. The input for the other
programs follows their documentation and was not checked by a
simulation. CalculiX and Abaqus also provide the Ramberg-Osgood equation
as material model (`*DEFORMATION PLASTICITY`). It is not recommended
here, as there is no elastic unloading and therefore no permanent
deformation.

Please note:

- The conversion to true values is valid up to the maximum force only,
  as necking starts afterwards. The table should not exceed the range of
  the test record.
- A single exponent may not describe the whole curve of a real material,
  see [above](#finding-yield-point-and-exponent). Compare the fitted
  curve with the test record, or use the test record itself to create
  the table.
- The table describes isotropic hardening. It does not consider any
  dependence on the direction, the sign of the load, or the strain rate,
  as it is found e.g. in bone or polymers.

> **Sidenote:** The Ramberg-Osgood equation can not describe a curve
> exactly in both, engineering and true values. When fitting true
> values, exponent and yield point depend on the `interval` used for
> fitting.

## Four-Point Bending Test

Force and displacement of a bending test can be used as well. As there
is no homogeneous distribution of stress, the results describe the
behavior of the tested *structure* and are not parameters of the
material. For the same reason, there is no conversion between
engineering and true values.

According to ASTM F382 for metallic bone plates \[[7](#references)\],
the analogue for the 0.2% offset strain is the offset displacement

\\q = 0.002 \cdot a \tag{8}\\

which has to be given as `offset`. Bending structural stiffness and
bending strength are calculated from the slope of the linear region
(\\F/w\\) and the force at the yield point (\\P\\):

\\EI = \frac{h^2(2h+3a)}{12} \cdot \left( \frac{F}{w}\right) \tag{9}\\

\\bending \\ strength = \frac{P h}{2} \tag{10}\\

``` r

# geometry of the test setup (in mm)
center_span <- 34
loading_span <- 32

# synthesize force-displacement data
# (recording starts at a preload of 5 N, where the displacement is set to zero)
plate <- synthesize_ramberg_osgood(
  slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
  yield.xp = 0.002 * center_span, preload = 5, enob.y_noise = 1,
  x.name = "displacement", y.name = "force", x.unit = "mm", y.unit = "N"
)

plate.result <- fit_ramberg_osgood(plate, displacement, force,
  offset = 0.002 * center_span,
  verbose = FALSE, plot = FALSE
)

# bending structural stiffness (in Nm^2) and bending strength (in Nm)
stiffness <- loading_span^2 * (2 * loading_span + 3 * center_span) / 12 *
  as.numeric(plate.result$ramberg_osgood$slope) / 1e6
strength <- as.numeric(plate.result$ramberg_osgood$yield.y) * loading_span / 2 / 1e3
```

- The slope in the linear region is 49.0 N/mm, the bending structural
  stiffness is 0.69 Nm².
- The force at yield is 131.1 N, the bending strength is 2.10 Nm.
- The exponent n is 10.6.

As the recording starts at a preload, the displacement does not start at
zero force. This is considered by the intercept of the linear region
(5.0 N) when calculating the plastic displacement. If the *force* has a
constant error instead, e.g. as the load cell was not tared, it has to
be corrected beforehand.

## Accuracy for Noisy Data

The yield point depends on the slope found by the SDAR-algorithm. For
noisy data, the slope tends to be underestimated, as the fit range
becomes too long. Searching the fit range on smoothed data
(`smooth = "auto"`, see
[`?sdar`](https://soylentorange.github.io/sdarr/reference/sdar.md))
reduces this effect. Table 3 gives the mean deviation from the input
parameters (and the standard deviation) of 20 synthetic tensile tests
each.

| Relative y-noise | smooth | Slope (in %) | Yield Point (in %) | Exponent (in %) |
|:----------------:|:------:|-------------:|-------------------:|----------------:|
|       0.08       |   0    |  0.00 (0.00) |        0.00 (0.00) |     0.04 (0.00) |
|       0.08       |  auto  |  0.00 (0.00) |        0.00 (0.00) |     0.04 (0.00) |
|       0.23       |   0    | -0.08 (0.04) |        0.00 (0.01) |    -0.21 (0.52) |
|       0.23       |  auto  | -0.03 (0.04) |        0.00 (0.01) |    -0.26 (0.50) |
|       0.93       |   0    | -0.34 (0.14) |        0.02 (0.02) |     0.33 (2.30) |
|       0.94       |  auto  | -0.17 (0.13) |        0.01 (0.02) |     0.09 (2.08) |

Table 3: Deviation from the input parameters, mean (SD) {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

A relative noise above 1 indicates excessive noise according to ASTM
E3076.

The default `interval` contains few data points only, so the exponent is
sensitive to noise. Table 4 shows the effect of a wider range for the
highest level of noise. As the synthetic test records follow the
Ramberg-Osgood equation exactly, there is no drawback in using a wide
range here. For real materials, the yield point may be affected by a
wide `interval`, as the equation is an approximation only.

| Range of plastic deformation | Yield Point (in %) | Exponent (in %) |
|:---|---:|---:|
| interval = c(0.8, 1.25) | -0.01 (0.04) | -0.16 (2.27) |
| interval = c(0.5, 2) | 0.00 (0.03) | -0.06 (0.52) |
| interval = c(0.8, 1.25), interval.exponent = c(0.5, 10) | -0.01 (0.04) | -0.09 (0.23) |

Table 4: Deviation from the input parameters for noisy data, mean (SD)
{.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

## Report

[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
creates a report with all information required by ASTM E3076-25
\[[8](#references)\]. The results of the Ramberg-Osgood fitting are
added, when available. Use the parameter `file` to write the report to a
file (txt, md, html, pdf, or docx).

``` r

sdar_report(plate.result, specimen = "Plate 1", lab = "My Lab")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-25)
#> 
#> Lab:      My Lab
#> Date:     2026-12-28
#> Specimen: Plate 1
#> 
#> Digital Resolution
#>   Relative x-resolution                 0.917             (<= 1)      PASS
#>   Relative y-resolution                 0.917             (<= 1)      PASS
#> 
#> Noise
#>   Relative x-noise                      0.000             (<= 1)      PASS
#>   Relative y-noise                      0.026             (<= 1)      PASS
#> 
#> Curvature
#>   1st Quartile relative residual slope  0.003             (-1 to 1)   PASS
#>   1st Quartile number of points         901               (>= 5)      PASS
#>   4th Quartile relative residual slope  -0.020            (-1 to 1)   PASS
#>   4th Quartile number of points         901               (>= 5)      PASS
#> 
#> Fit Range
#>   Relative fit range                    0.664             (<= 1)      PASS
#> 
#> Slope Determination Results
#>   Final slope                           48.992 N/mm
#>   True intercept                        5.0039 N
#>   Lower y bound of fit range            4.9985 N
#>   Upper y bound of fit range            83.408 N
#> 
#> Ramberg-Osgood Fitting
#>   Yield point                           131.06 N
#>   Exponent n                            10.647
#>   Plastic deformation at yield          0.068 mm
#>   Yield point (offset method)           131.02 N
#> 
#> Remarks
#> * All quality metrics passed.
#> * Procedure according to ASTM E3076-25.
#> * The offset point is 15 % of the maximum y-value above the first point
#>   exceeding 5 %.
#> * Analyzed with R-package sdarr, version 0.10.2.
```

## Nomenclature

- \\\varepsilon\\: strain, \\\varepsilon\_{plastic}\\: plastic strain
- \\\sigma\\: stress, \\\sigma_y\\: yield point (at 0.2% offset strain)
- \\E\\: Young’s modulus
- \\K\\, \\n\\: constants of the Ramberg-Osgood equation
- \\a\\: center span, \\h\\: loading span
- \\F\\: total force, \\P\\: force at the yield point
- \\w\\: deflection at the contact points with the loading rollers
- \\q\\: offset displacement
- \\EI\\: bending structural stiffness

## References

1.  Ramberg, W., & Osgood, W. R. (1943). Description of stress-strain
    curves by three parameters. Technical Note No. 902, National
    Advisory Committee For Aeronautics, Washington DC.
    [ntrs.nasa.gov](https://ntrs.nasa.gov/citations/19930081614)
2.  Hill, H. N. (1944). Determination of stress-strain relations from
    “offset” yield strength values. Technical Note No. 927, National
    Advisory Committee For Aeronautics, Washington DC.
    [ntrs.nasa.gov](https://ntrs.nasa.gov/citations/19930081673)
3.  Gabauer, W. (2000). The determination of uncertainties of
    Ramberg-Osgood parameters (from a tensile test). UNCERT COP 17,
    Standards Measurement & Testing Project No. SMT4-CT97-2165.
    [npl.co.uk](https://www.npl.co.uk/getmedia/26e6ebc1-24b0-478d-80c5-4328d2a6b202/cop17.pdf)
4.  Brondino, G., & Vicario, G. (2006). An empirical comparison of
    estimating methods for the Ramberg-Osgood EIV model. Communications
    in Statistics - Simulation and Computation, 35(2), 407-417. [doi:
    10.1080/03610910600591347](https://doi.org/10.1080/03610910600591347)
5.  Hyun, H. C., Lee, J. H., & Lee, H. (2008). Mathematical expressions
    for stress-strain curve of metallic material. Transactions of the
    Korean Society of Mechanical Engineers A, 32(1), 21-28. [doi:
    10.3795/KSME-A.2008.32.1.021](https://doi.org/10.3795/KSME-A.2008.32.1.021)
6.  Matusevich, A. E., Massa, J. C., & Mancini, R. A. (2013).
    Computation and uncertainty evaluation of offset yield strength.
    Journal of Testing and Evaluation, 41(2), 217-230. [doi:
    10.1520/JTE20120100](https://doi.org/10.1520/JTE20120100)
7.  Standard Specification and Test Method for Metallic Bone Plates
    (ASTM F382-14). (2014). [doi:
    10.1520/F0382-14](https://doi.org/10.1520/F0382-14)
8.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-25). (2025). [doi:
    10.1520/E3076-25](https://doi.org/10.1520/E3076-25)
