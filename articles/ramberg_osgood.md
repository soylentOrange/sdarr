# Estimation of the Yield Point

## Introduction

The SDAR algorithm finds the slope of the linear region in a test
record. For ductile materials, the yield point is usually of interest as
well. This vignette shows how to get it with
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
from tensile tests and bending tests. The result is the yield strength
of the material for a tensile test. It has another [meaning for a
bending test](#meaning-of-the-yield-point). Two methods are used:

- **Ramberg-Osgood fitting** (`yield.y` in the results) uses all points
  with a plastic strain of 0.8 to 1.25 times the offset strain by
  default. Thus, it is less sensitive to noise, see [accuracy for noisy
  data](#accuracy-for-noisy-data). It is recommended for test records
  with a smooth transition from elastic to plastic deformation.
- The conventional **offset method** (`yield.y.offset`) uses the
  intersection of the test record with the elastic line shifted by the
  offset. It depends on few data points only and is provided for
  comparison.

Both methods give nearly the same result for test records with little
noise. When they differ, have a look at the plot. For a material with a
pronounced upper and lower yield strength, these values should be given
instead.

Both are additions of this package and not part of ASTM E3076, which is
limited to the slope of the linear region. The slope is not affected by
them. The fit also gives an exponent, which describes the hardening
behavior. It is needed for simulations, see the vignette on [material
parameters for finite element
analysis](https://soylentorange.github.io/sdarr/articles/material_parameters.md).
The symbols are listed in the [nomenclature](#nomenclature).

## Theory

The yield point is the stress at a small plastic strain, which is called
offset strain and is usually set to 0.2%. The offset method finds it at
a single intersection with the test record. The Ramberg-Osgood equation
describes the curve next to the yield point instead, so that many data
points contribute to the result.

### Ramberg-Osgood Equation

The Ramberg-Osgood equation is a heuristic material model of the stress
(\\\sigma\\)-strain (\\\varepsilon\\) characteristics of ductile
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

With Young’s modulus from the SDAR algorithm, the plastic strain is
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
uses a robust linear regression (M-estimation with Huber weights by
[`MASS::rlm()`](https://rdrr.io/pkg/MASS/man/rlm.html)), which reduces
the influence of outliers. The data is limited to the vicinity of the
yield point, i.e. to the points with a plastic strain of 0.8 to 1.25
times the offset strain (default of the parameter `interval`). The range
of data used has an influence on the results: when fitting a power law
to test records without Lüders strain, Hyun et al. recommend to use only
data shortly after the onset of yielding for the yield strength, but the
whole curve for the exponent \[[5](#references)\]. So the exponent
provided by
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
describes the hardening in the vicinity of the yield point.

The offset method uses the first intersection of the test record with
the shifted elastic line. Noise leads to a systematic error, e.g. the
agreed yield strength for a synthetic test record with 1% noise is about
3% above the value without noise \[[6](#references)\].

## Tensile Test

### Synthetic Test Data

A test record resembling the aluminium alloy EN AW-6060-T66 is created
from the Ramberg-Osgood parameters. Noise is added to the stress data.

``` r

library(sdarr)

Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35,
  ultimate.x = 0.08, enob.y_noise = 3
)
```

Use
[`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
instead when the ultimate stress is known (e.g. from a data sheet), but
not the exponent.

### Ramberg-Osgood Fitting

``` r

Al_6060_T66.result <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE,
  definition.data = "engineering"
)
```

The SDAR algorithm is run beforehand to find the slope of the linear
region. Alternatively, provide the result of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
using the parameter `sdar.result`. The results are given in Table 1.

| Parameter                                | Input | Result |
|:-----------------------------------------|------:|-------:|
| Slope (in MPa)                           | 69000 |  68916 |
| Yield point, Ramberg-Osgood fit (in MPa) |   160 | 160.01 |
| Yield point, offset method (in MPa)      |   160 | 160.07 |
| Exponent n                               | 12.35 |  12.29 |

Table 1: Results for the synthetic tensile test {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

The plot functions provided with the results are
[crated](https://github.com/r-lib/carrier), so you can call them
directly (e.g. `Al_6060_T66.result$plots$final.fit()`), get them as
ggplot2 graphics using
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
or tap their environment to create your own graphic with ggplot2. This
is shown for the linear regression according to [eq. (5)](#eq-5):

``` r

library(ggplot2)

plot.env <- rlang::fn_env(Al_6060_T66.result$plots$regression)

# line from the results of the linear regression
plot.fit <- data.frame(x.log = c(-2, 2))
plot.fit$y.log <- log(plot.env$yield.y) + plot.fit$x.log / plot.env$exponent

# show the range next to the yield point only
plot.data <- subset(plot.env$plot.data, abs(x.log) <= 2)

ggplot(plot.data, aes(x = x.log, y = y.log, color = "test record")) +
  geom_line() +
  geom_point(data = plot.env$data.used, aes(color = "used data")) +
  geom_line(data = plot.fit, aes(color = "robust linear regression"), linetype = "dashed") +
  geom_point(data = data.frame(x.log = 0, y.log = log(plot.env$yield.y)),
             aes(color = "yield point"), size = 2) +
  scale_color_manual(name = NULL, values = c(
    "test record" = "red", "used data" = "#E08A1E",
    "robust linear regression" = "black", "yield point" = "blue"
  )) +
  theme_bw() +
  theme(legend.position = "top") +
  labs(x = "ln(plastic strain / 0.002)", y = "ln(stress)")
```

![](ramberg_osgood_files/figure-html/tensile-regression-1.png)

The curve with the best fit is compared to the test record below. The
plot on the right is a detail up to a strain of 1.4%, which is marked by
a frame in the plot on the left. The fit is drawn as a thick line for
the range of data used (0.8 to 1.25 times the offset strain) and as a
dashed line outside of this range. The green band is the fit range of
the slope found by the SDAR algorithm.

![](ramberg_osgood_files/figure-html/tensile-curve-1.png)

## Four-Point Bending Test

### Meaning of the Yield Point

The test record does not show whether it originates from a tensile or a
bending test, and force and displacement of a bending test can be used
in the same way. However, the yield point does not have the same meaning
as in a tensile test: yielding starts at the surface, while the inner
part of the cross-section is still elastic. So the result depends on the
cross-section and is not the yield strength of the material. Standards
use different terms and quantities:

| Standard | Term | Quantity |
|:---|:---|:---|
| ASTM F382 \[[7](#references)\], bone plates | bending strength | bending moment at an offset displacement (in Nm) |
| ISO 9585 \[[8](#references)\], bone plates | proof load, bending strength | load at an offset displacement (in N) and its bending moment (in Nm) |
| ASTM E855 \[[9](#references)\], flat strips for springs | offset yield strength in bending | nominal stress at the surface (in MPa) |
| DIN 743 \[[10](#references)\], calculation of shafts | Biegefließgrenze | nominal stress at the surface (in MPa) |

Please note that the *bending strength* of ASTM F382 and ISO 9585 is the
bending moment at the onset of permanent deformation, i.e. a yield
moment. It is neither a stress nor the maximum moment. It describes the
bone plate, while a stress requires a known and constant cross-section,
i.e. without holes.

The nominal stress at the surface is calculated from the bending moment
\\M\\ and the section modulus \\W\\ as for an elastic beam, e.g. for a
rectangular cross-section with the width \\b\\ and the thickness \\t\\:

\\\sigma\_{bending} = \frac{M}{W} = \frac{6M}{b t^2} \tag{6}\\

It exceeds the actual stress as soon as the surface yields.
Consequently, the offset yield strength in bending is higher than the
yield strength in a tensile test. This is shown by calculating the
bending moment for a rectangular cross-section made of the material from
above:

``` r

E <- 69000
strain <- function(stress) stress / E + 0.002 * (stress / 160)^12.35

# relative distance from the neutral axis, strain at the surface
z <- seq(0, 1, length.out = 1001)
stress <- seq(0, 250, length.out = 5000)
surface <- seq(0, 0.02, length.out = 1000)

# nominal stress at the surface: 6M / (b t^2) = 3 * integral of stress * z
nominal <- sapply(surface, function(strain.surface) {
  y <- approx(strain(stress), stress, strain.surface * z)$y * z
  3 * sum((y[-1] + y[-length(y)]) / 2) * diff(z)[1]
})
beam <- fit_ramberg_osgood(data.frame(strain = surface, stress = nominal), strain, stress,
  verbose = FALSE, plot = FALSE
)
as.numeric(beam$ramberg_osgood$yield.y)
#> [1] 217.5596
```

The offset yield strength in bending is 36% higher than the yield
strength of the material (160 MPa) in this example. A finite element
simulation of the bent strip with CalculiX gives the same result. The
difference depends on the shape of the cross-section and on the
hardening behavior. For the calculation of shafts, DIN 743 uses lower
factors of 1.2 for solid and 1.1 for hollow cross-sections in bending.
So do not use the result as yield strength in a tensile test or in a
finite element analysis. The stress-strain curve of the material can be
found from bending tests, but needs another evaluation
\[[11](#references)\].

### Bone Plate

According to ASTM F382 for metallic bone plates \[[7](#references)\],
the analogue for the 0.2% offset strain is the offset displacement

\\q = 0.002 \cdot a \tag{7}\\

which has to be given as `offset`. Bending structural stiffness and
bending strength, i.e. the bending moment at the yield point, are
calculated from the slope of the linear region (\\F/w\\) and the force
at the yield point (\\P\\):

\\EI = \frac{h^2(2h+3a)}{12} \cdot \left( \frac{F}{w}\right) \tag{8}\\

\\bending \\ strength = \frac{P h}{2} \tag{9}\\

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
- The force at the yield point is 131.1 N, the bending strength is 2.10
  Nm.
- The exponent n is 10.6. It describes the behavior of the plate and is
  not a parameter of the material.

As the recording starts at a preload, the displacement does not start at
zero force. This is considered by the intercept of the linear region
(5.0 N) when calculating the plastic displacement. If the *force* has a
constant error instead, e.g. as the load cell was not tared, it has to
be corrected beforehand.

The plastic displacement at the yield point is only 0.068 mm, so the
shifted elastic line is close to the test record. The detail on the
right shows the range around the yield point, which is marked by a frame
in the plot on the left:

![](ramberg_osgood_files/figure-html/bending-curve-1.png)

## Practical Hints

### Units and Offset

The `offset` is a plastic deformation in units of x. The default is
valid for strains without a unit only:

| Data on the x-axis                 | `offset`             |
|:-----------------------------------|:---------------------|
| strain, e.g. in mm/mm              | 0.002 (default)      |
| strain in %                        | 0.2                  |
| extension in a tensile test        | 0.002 · gauge length |
| displacement in four-point bending | 0.002 · center span  |

The yield point has the unit of y. For a tensile test, divide a *force*
by the original cross-sectional area to get the yield strength.

A wrong offset is easily missed, as the slope and its quality metrics
are not affected and the result still looks reasonable. This is the test
record from above with the strain in %:

``` r

percent <- data.frame(
  strain = 100 * as.numeric(Al_6060_T66$strain), stress = as.numeric(Al_6060_T66$stress)
)
yield_point <- function(...) {
  fit_ramberg_osgood(percent, strain, stress, ..., verbose = FALSE, plot = FALSE) |>
    getElement("ramberg_osgood") |>
    getElement("yield.y") |>
    as.numeric()
}

# default offset of 0.002, i.e. 0.002% here
yield_point()
#> [1] 110.7975

# offset strain of 0.2%
yield_point(offset = 0.2)
#> [1] 160.0061
```

So check the largest value of x: strains above 1 are usually given in %,
or are not a strain but an extension. The yield point also has to be
above the linear region used for the slope (`y.upperBound` in the
results of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)).
Otherwise it is not reliable.

### Range Used for Fitting

- **Test records with little noise:** use the default range
  (`interval = c(0.8, 1.25)`).
- **Noisy test records:** use a wider range,
  e.g. `interval = c(0.5, 2)`. A range that is even wider is not
  recommended for real materials, as the Ramberg-Osgood equation is an
  approximation.

The fitted curve should not be extrapolated far above the range used, as
the hardening of many materials cannot be described by a single
exponent.

### Engineering or True Values

Use engineering values for the yield point of a tensile test, as the
yield strength refers to the initial cross-section. This was compared
for the 10 real tensile tests of the [TENSTAND data
files](https://soylentorange.github.io/sdarr/articles/tenstand_validation.html):

- The yield point in true values is 0.3% to 0.9% higher for 9 of the
  test records, as true stress is higher than engineering stress.
- The linear region is not found in true values for the remaining one, a
  soft aluminium sheet (AA1050, file 42). The true curve is nearly
  straight for a long range after yielding, so the SDAR algorithm finds
  a slope of 2.7 GPa there. The slope is 71.6 GPa in engineering values.

If the yield point is needed in true values, evaluate the engineering
values and convert the result:

``` r

fit <- Al_6060_T66.result$ramberg_osgood
yield <- as.numeric(fit$yield.y)
slope <- as.numeric(fit$slope)
engineering_to_true(strain = yield / slope + 0.002, stress = yield)
#>        strain   stress
#> 1 0.004312445 160.6976
```

For the 9 test records mentioned above, the converted yield point agrees
with the evaluation of true values within 0.15%. This way also works for
the soft aluminium sheet. Young’s modulus can be used without conversion
here, as the strains within the linear region are small: the slope is
only 0.2% higher in true values for this test record. The difference is
larger for alloys with a high yield strength, e.g. 1.8% for synthetic
data resembling Ti-6Al-4V. For finite element analysis, use true values
for Young’s modulus as well, see the vignette on [material
parameters](https://soylentorange.github.io/sdarr/articles/material_parameters.md).

## Accuracy for Noisy Data

The yield point depends on the slope found by the SDAR algorithm. For
noisy data, the slope tends to be underestimated, as the fit range
becomes too long. Searching the fit range on smoothed data
(`smooth = "auto"`, see
[`?sdar`](https://soylentorange.github.io/sdarr/reference/sdar.md))
reduces this effect. Table 2 gives the mean deviation from the input
parameters (and the standard deviation) of 20 synthetic tensile tests
each.

| Relative y-noise | smooth | Slope | Yield point, fit | Yield point, offset method | Exponent |
|:--:|:--:|---:|---:|---:|---:|
| 0.08 | 0 | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.04 (0.00) |
| 0.08 | auto | 0.00 (0.00) | 0.00 (0.00) | 0.00 (0.00) | 0.04 (0.00) |
| 0.23 | 0 | -0.08 (0.04) | 0.00 (0.01) | 0.01 (0.06) | -0.21 (0.52) |
| 0.23 | auto | -0.03 (0.04) | 0.00 (0.01) | 0.01 (0.06) | -0.26 (0.50) |
| 0.93 | 0 | -0.34 (0.14) | 0.02 (0.02) | 0.00 (0.25) | 0.33 (2.30) |
| 0.94 | auto | -0.17 (0.13) | 0.01 (0.02) | -0.01 (0.25) | 0.09 (2.08) |

Table 2: Deviation from the input parameters in %, mean (SD) {.table
.table .table-striped style="margin-left: auto; margin-right: auto;"}

A relative noise above 1 indicates excessive noise according to ASTM
E3076. The mean value of both methods agrees with the input, but the
results of the offset method scatter considerably more than those of the
Ramberg-Osgood fit. See the article on the [validation with the TENSTAND
data
files](https://soylentorange.github.io/sdarr/articles/tenstand_validation.html)
for a comparison with real tensile tests.

The default `interval` contains few data points only, so the exponent is
sensitive to noise. Table 3 shows the effect of a wider range for the
highest level of noise. As the synthetic test records follow the
Ramberg-Osgood equation exactly, there is no drawback in using a wide
range here. For real materials, the yield point may be affected by a
wide `interval`, as the equation is an approximation only.

| Range of plastic deformation | Yield Point (in %) | Exponent (in %) |
|:---|---:|---:|
| interval = c(0.8, 1.25) | -0.01 (0.04) | -0.16 (2.27) |
| interval = c(0.5, 2) | 0.00 (0.03) | -0.06 (0.52) |
| interval = c(0.8, 1.25), interval.exponent = c(0.5, 10) | -0.01 (0.04) | -0.09 (0.23) |

Table 3: Deviation from the input parameters for noisy data, mean (SD)
{.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

## Report

[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
creates a report with all information required by ASTM E3076-25
\[[12](#references)\]. When the result of
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
is given, the report also contains the yield point by both methods and
the exponent. Use the parameter `file` to write the report to a file
(txt, md, html, pdf, or docx). The formats html, pdf, and docx include a
plot of the yield point as well.

``` r

sdar_report(plate.result, specimen = "Plate 1", lab = "My Lab")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-25)
#> 
#> Lab:      My Lab
#> Date:     2027-01-02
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
#> * The offset point is 15% of the maximum y-value above the first point
#>   exceeding 5%.
#> * Analyzed with R package sdarr, version 0.11.0.
```

## Nomenclature

- \\\varepsilon\\: strain, \\\varepsilon\_{plastic}\\: plastic strain
- \\\sigma\\: stress, \\\sigma_y\\: yield point (at 0.2% offset strain)
- \\E\\: Young’s modulus
- \\K\\, \\n\\: constants of the Ramberg-Osgood equation
- \\a\\: center span, \\h\\: loading span
- \\F\\: total force, \\P\\: force at the yield point
- \\M\\: bending moment, \\W\\: section modulus, \\b\\: width, \\t\\:
  thickness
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
8.  Implants for surgery - Determination of bending strength and
    stiffness of bone plates (ISO 9585:1990). (1990).
    [iso.org](https://www.iso.org/standard/17351.html)
9.  Standard Test Methods for Bend Testing of Metallic Flat Materials
    for Spring Applications Involving Static Loading (ASTM E855-21).
    (2021). [doi: 10.1520/E0855-21](https://doi.org/10.1520/E0855-21)
10. Tragfähigkeitsberechnung von Wellen und Achsen - Teil 1: Grundlagen
    (DIN 743-1:2012-12). (2012). DIN Deutsches Institut für Normung,
    Berlin.
11. Mayville, R. A., & Finnie, I. (1982). Uniaxial stress-strain curves
    from a bending test. Experimental Mechanics, 22(6), 197-201. [doi:
    10.1007/BF02326357](https://doi.org/10.1007/BF02326357)
12. Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-25). (2025). [doi:
    10.1520/E3076-25](https://doi.org/10.1520/E3076-25)
