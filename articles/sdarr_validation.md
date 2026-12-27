# Validation against Reference Data Set

The Reference Data Set *E3076-DS1(2018) File 01* mentioned in [ASTM
E3076-18](https://doi.org/10.1520/E3076-18) as *…available for download
from ASTM…* has been used to check the results of this implementation.
The Reference Data Set *E3076-DS1(2018) File 01* was also analyzed as
benchmark in [NIST Technical Note 2050 by E.
Lucon](https://doi.org/10.6028/NIST.TN.2050) with minor differences to
the expected results listed in the standard.

Further data sets are used in [Validation with the ASTM Round Robin Data
Sets](https://soylentorange.github.io/sdarr/articles/round_robin_validation.md)
and [Validation with the TENSTAND
Datafiles](https://soylentorange.github.io/sdarr/articles/tenstand_validation.md).

### Reference Data Set

A plot of the Reference Data Set (after downloading, unpacking and
labeling) for validation of the Slope Determination by Analysis of
Residuals (SDAR) algorithm is given below.

## Validation of the standard SDAR-algorithm (sdar)

``` r

# Run the algorithm, results are compared to ASTM E3076-18
sdar_result <- E3076_DS1_2018 %>%
  sdar(extensometer, force,
    plot = FALSE, edition = "2018")
#> Determination of Slope in the Linear Region of a Test Record:
#> SDAR-algorithm
#>   Data Quality Metric: Digital Resolution
#>     x
#>       Relative x-Resolution:   0.666666666666667
#>       % at this resolution:    15.5963302752294
#>       % in zeroth bin:         6.42201834862385
#>       --> pass
#>     y
#>       Relative y-Resolution:   0.333333333333333
#>       % at this resolution:    4.58715596330275
#>       % in zeroth bin:         90.8256880733945
#>       --> pass
#>   Data Quality Metric: Noise
#>     x
#>       Relative x-Noise:        0.325118923848699
#>       --> pass
#>     y
#>       Relative y-Noise:        0.14437695453926
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.366359693308662
#>       Number of Points:        25
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: 0.205348930211829
#>       Number of Points:        25
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.925620787205303
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             328.108508087124 kN/mm
#>       True Intercept:          -0.0376051859940873 kN
#>       y-Range:                 5.456632 kN - 14.35957 kN
```

Result of the SDAR-algorithm: The final slope is 328.11 kN/mm with a
true intercept of -0.03761 kN. The fit range is 5.457 kN to 14.36 kN.

The report according to chapter 7 of the standard is created with
[`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md).
It corresponds to the example report in appendix X1 of ASTM E3076-18.

``` r

sdar_report(sdar_result, specimen = "File 01")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-18)
#> 
#> Lab:      
#> Date:     2026-12-27
#> Specimen: File 01
#> 
#> Digital Resolution
#>   Relative x-resolution                 0.67              (<= 1)      PASS
#>   Bin number z (x)                      2
#>   % at this resolution (x)              15.6
#>   % in zeroth bin (x)                   6.4
#>   Relative y-resolution                 0.33              (<= 1)      PASS
#>   Bin number z (y)                      1
#>   % at this resolution (y)              4.6
#>   % in zeroth bin (y)                   90.8
#> 
#> Noise
#>   Relative x-noise                      0.325             (<= 1)      PASS
#>   Relative y-noise                      0.144             (<= 1)      PASS
#> 
#> Curvature
#>   1st Quartile relative residual slope  0.366             (-1 to 1)   PASS
#>   1st Quartile number of points         25                (>= 5)      PASS
#>   4th Quartile relative residual slope  0.205             (-1 to 1)   PASS
#>   4th Quartile number of points         25                (>= 5)      PASS
#> 
#> Fit Range
#>   Relative fit range                    0.926             (<= 1)      PASS
#> 
#> Slope Determination Results
#>   Final slope                           328.11 kN/mm
#>   True intercept                        -0.037605 kN
#>   Lower y bound of fit range            5.4566 kN
#>   Upper y bound of fit range            14.36 kN
#> 
#> Remarks
#> * All quality metrics passed.
#> * Procedure according to ASTM E3076-18.
#> * The offset point is 15 % of the maximum y-value above the first point
#>   exceeding 5 %.
#> * Analyzed with R-package sdarr, version 0.10.1.
```

### Validation Result of the standard SDAR-algorithm (sdar)

The results (see the [verbose messages](#link_to_standard_sdar) and
table 1) of the analysis using
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) are
practically identical to the results given in [ASTM
E3076-18](https://doi.org/10.1520/E3076-18) and perfectly match the
results from [NIST Technical Note 2050 by E.
Lucon](https://doi.org/10.6028/NIST.TN.2050) (except for omitting any
rounding). As stated in [NIST Technical Note 2050 by E.
Lucon](https://doi.org/10.6028/NIST.TN.2050) *…The few small
discrepancies are most likely attributable to rounding errors…*.

| Parameter/result                     | ASTM E3076 | Excel spreadsheet |   sdar   |
|:-------------------------------------|:----------:|:-----------------:|:--------:|
| Relative x-resolution                |    0.67    |       0.67        |   0.67   |
| Relative y-resolution                |    0.33    |       0.33        |   0.33   |
| Relative x-noise                     |   0.325    |       0.325       |  0.325   |
| Relative y-noise                     |   0.144    |       0.144       |  0.144   |
| 1st Quartile relative residual slope |   0.366    |       0.366       |  0.366   |
| 4th Quartile relative residual slope |   0.205    |       0.205       |  0.205   |
| Relative Fit Range                   |  0.92565   |      0.92562      | 0.92562  |
| Final Slope (in kN/mm)               |   328.10   |      328.11       |  328.11  |
| True Intercept (in kN)               |  -0.03761  |     -0.03761      | -0.03761 |
| Lower y bound of fit range (in kN)   |   5.457    |       5.457       |  5.457   |
| Upper y bound of fit range (in kN)   |   14.36    |       14.36       |  14.36   |

Table 1: Result comparison for the standard SDAR-algorithm {.table
.table .table-striped style="margin-left: auto; margin-right: auto;"}

### Edition ASTM E3076-25

The current edition [ASTM E3076-25](https://doi.org/10.1520/E3076-25)
uses another metric for the digital resolution. It is given in bits: at
least 11 bits are required, and the relative resolution is 11 divided by
this value. This edition is used by default. All other results for the
Reference Data Set are the same for both of the editions.

``` r

sdar_result.2025 <- E3076_DS1_2018 %>%
  sdar(extensometer, force, verbose = FALSE, plot = FALSE)

sdar_report(sdar_result.2025, specimen = "File 01")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-25)
#> 
#> Lab:      
#> Date:     2026-12-27
#> Specimen: File 01
#> 
#> Digital Resolution
#>   Relative x-resolution                 0.917             (<= 1)      PASS
#>   Relative y-resolution                 0.917             (<= 1)      PASS
#> 
#> Noise
#>   Relative x-noise                      0.325             (<= 1)      PASS
#>   Relative y-noise                      0.144             (<= 1)      PASS
#> 
#> Curvature
#>   1st Quartile relative residual slope  0.366             (-1 to 1)   PASS
#>   1st Quartile number of points         25                (>= 5)      PASS
#>   4th Quartile relative residual slope  0.205             (-1 to 1)   PASS
#>   4th Quartile number of points         25                (>= 5)      PASS
#> 
#> Fit Range
#>   Relative fit range                    0.926             (<= 1)      PASS
#> 
#> Slope Determination Results
#>   Final slope                           328.11 kN/mm
#>   True intercept                        -0.037605 kN
#>   Lower y bound of fit range            5.4566 kN
#>   Upper y bound of fit range            14.36 kN
#> 
#> Remarks
#> * All quality metrics passed.
#> * Procedure according to ASTM E3076-25.
#> * The offset point is 15 % of the maximum y-value above the first point
#>   exceeding 5 %.
#> * Analyzed with R-package sdarr, version 0.10.1.
```

The relative resolution of 0.917 (12 bits) for x and y is identical to
the values given in the standard.

## Validation of the Deterministic Sub-Sampling Modification of the SDAR-algorithm (sdar_downsample)

[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
evaluates only windows with limits on an equidistant grid of `n.grid`
points and refines the best of them to single data points. Each of the
regressions uses all points within its window. As the search range of
the Reference Data Set contains only 220 points, the grid is set to 50
points here. Otherwise, nearly all of the windows would be evaluated.

``` r

# no random seed required, as the algorithm is deterministic
downsample_result <- E3076_DS1_2018 %>%
  sdar_downsample(extensometer, force, plot = FALSE, n.grid = 50, edition = "2018")
#> Determination of Slope in the Linear Region of a Test Record:
#> SDAR-algorithm
#>   Data Quality Metric: Digital Resolution
#>     x
#>       Relative x-Resolution:   0.666666666666667
#>       % at this resolution:    15.5963302752294
#>       % in zeroth bin:         6.42201834862385
#>       --> pass
#>     y
#>       Relative y-Resolution:   0.333333333333333
#>       % at this resolution:    4.58715596330275
#>       % in zeroth bin:         90.8256880733945
#>       --> pass
#>   Data Quality Metric: Noise
#>     x
#>       Relative x-Noise:        0.325118923848699
#>       --> pass
#>     y
#>       Relative y-Noise:        0.14437695453926
#>       --> pass
#>   Fit Quality Metric: Curvature
#>     1st Quartile
#>       Relative Residual Slope: 0.366359693308662
#>       Number of Points:        25
#>       --> pass
#>     4th Quartile
#>       Relative Residual Slope: 0.205348930211829
#>       Number of Points:        25
#>       --> pass
#>   Fit Quality Metric: Fit Range
#>       relative fit range:      0.925620787205303
#>       --> pass
#>   Un-normalized fit
#>       Final Slope:             328.108508087124 kN/mm
#>       True Intercept:          -0.0376051859940873 kN
#>       y-Range:                 5.456632 kN - 14.35957 kN
```

### Validation Result of the Deterministic Sub-Sampling Modification of the SDAR-algorithm (sdar_downsample)

| Parameter/result | ASTM E3076 | Excel spreadsheet | sdar | sdar_downsample |
|:---|:--:|:--:|:--:|:--:|
| Relative x-resolution | 0.67 | 0.67 | 0.67 | 0.67 |
| Relative y-resolution | 0.33 | 0.33 | 0.33 | 0.33 |
| Relative x-noise | 0.325 | 0.325 | 0.325 | 0.325 |
| Relative y-noise | 0.144 | 0.144 | 0.144 | 0.144 |
| 1st Quartile relative residual slope | 0.366 | 0.366 | 0.366 | 0.366 |
| 4th Quartile relative residual slope | 0.205 | 0.205 | 0.205 | 0.205 |
| Relative Fit Range | 0.92565 | 0.92562 | 0.92562 | 0.92562 |
| Final Slope (in kN/mm) | 328.10 | 328.11 | 328.11 | 328.11 |
| True Intercept (in kN) | -0.03761 | -0.03761 | -0.03761 | -0.03761 |
| Lower y bound of fit range (in kN) | 5.457 | 5.457 | 5.457 | 5.457 |
| Upper y bound of fit range (in kN) | 14.36 | 14.36 | 14.36 | 14.36 |

Table 2: Result comparison for the deterministic sub-sampling
SDAR-algorithm {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The fit range found by
[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
is identical to the one found by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md).

## Speed and Accuracy at Higher Resolutions

The Reference Data Set is rather short. To compare speed and accuracy at
higher resolutions, the test record is up-sampled by linear
interpolation and noise is added. The standard deviation of the noise is
the one of the residuals in the final fit of the Reference Data Set. Ten
realizations of the noise are used for each of the resolutions. The
result of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
which evaluates all possible windows, is used as reference for
[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md).

| Resolution (multiple) | Function | Points in search range | Time (in s) | Slope (in kN/mm) | Max. deviation from sdar() (in %) | Identical to sdar() |
|:--:|:---|:--:|:--:|:--:|:--:|:--:|
| 2 | sdar | 443 | 0.019 | 331.41 | 0.000 | 10 of 10 |
| 2 | sdar_downsample | 443 | 0.023 | 331.41 | 0.000 | 10 of 10 |
| 5 | sdar | 1101 | 0.031 | 331.51 | 0.000 | 10 of 10 |
| 5 | sdar_downsample | 1101 | 0.026 | 331.51 | 0.000 | 10 of 10 |
| 10 | sdar | 2214 | 0.089 | 331.55 | 0.000 | 10 of 10 |
| 10 | sdar_downsample | 2214 | 0.025 | 331.55 | 0.000 | 10 of 10 |
| 20 | sdar | 4372 | 0.274 | 331.62 | 0.000 | 10 of 10 |
| 20 | sdar_downsample | 4372 | 0.029 | 331.62 | 0.000 | 10 of 10 |

Table 3: Speed and accuracy for the up-sampled Reference Data Set (mean
of 10 realizations) {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The deterministic sub-sampling found the same fit as
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) for
40 of 40 test records. Its processing time is nearly independent of the
number of points.

## Engineering vs. True Stress and Strain

The algorithm does not depend on the definition of the data, but the
slope does. For finite element analysis, material parameters typically
have to be given in terms of true stress and strain. Synthetic,
noise-free data of aluminium (EN AW-6060-T66) and titanium (grade 1) by
the Ramberg-Osgood equation is used to compare both definitions.

``` r

materials <- list(
  "EN AW-6060-T66" = list(slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08),
  "Titanium grade 1" = list(slope = 105000, yield.y = 170, ultimate.y = 240, ultimate.x = 0.24)
)

slopes <- lapply(names(materials), function(name) {
  data <- do.call(synthesize_test_data,
                  c(materials[[name]], list(enob.x = 16, enob.y = 20)))
  slope <- function(definition) {
    sdar(data, strain, stress, verbose = FALSE, plot = FALSE,
         definition.data = "engineering", definition.fit = definition)$sdar$finalSlope
  }
  data.frame("Material" = name,
             "Input" = materials[[name]]$slope,
             "Engineering" = round(slope("engineering")),
             "True" = round(slope("true")))
}) %>%
  purrr::list_rbind()
```

| Material         | Input  | Engineering | True   |
|------------------|--------|-------------|--------|
| EN AW-6060-T66   | 69000  | 69000       | 69163  |
| Titanium grade 1 | 105000 | 105000      | 105181 |

Table 4: Young’s modulus (in MPa) in terms of engineering and true
values {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

Note that the conversion is only valid for homogeneous, uniaxial stress
up to the onset of necking. It must not be used for force-displacement
data or bending tests.

## Smoothing for Noisy Data

ASTM E3076 selects the window with the lowest normalized residual. For
noisy data, this window tends to be too long, as noise hides the
beginning of the curvature. The slope is underestimated in this case.
Using the parameter `smooth`, the fit range is searched on smoothed data
(moving average of x and y). The final linear regression and all quality
metrics always use the original data, so excessive noise is still
detected. Smoothing is not part of ASTM E3076 and thus is switched off
by default.

| Points in search range | Relative y-noise | Points for smoothing | Mean deviation, smooth = 0 (in %) | Mean deviation, smooth = “auto” (in %) | RMSE, smooth = 0 (in %) | RMSE, smooth = “auto” (in %) |
|:--:|:--:|:--:|:--:|:--:|:--:|:--:|
| 188 | 0.17 | 5 | -0.05 | -0.02 | 0.05 | 0.03 |
| 190 | 0.49 | 5 | -0.20 | -0.07 | 0.23 | 0.14 |
| 190 | 0.95 | 5 | -0.39 | -0.21 | 0.43 | 0.28 |
| 188 | 1.98 | 5 | -0.78 | -0.34 | 0.85 | 0.51 |
| 376 | 0.12 | 9 | -0.04 | -0.01 | 0.05 | 0.02 |
| 377 | 0.47 | 9 | -0.22 | -0.05 | 0.23 | 0.10 |
| 372 | 0.96 | 9 | -0.40 | -0.12 | 0.41 | 0.18 |
| 373 | 1.97 | 9 | -0.75 | -0.21 | 0.78 | 0.30 |
| 752 | 0.10 | 19 | -0.05 | -0.01 | 0.05 | 0.02 |
| 752 | 0.46 | 19 | -0.22 | -0.04 | 0.23 | 0.06 |
| 753 | 0.97 | 19 | -0.44 | -0.10 | 0.45 | 0.14 |
| 746 | 1.94 | 19 | -0.82 | -0.19 | 0.83 | 0.25 |

Table 5: Error of the slope with and without smoothing (synthetic data
with a slope of 69 GPa, 40 test records each) {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

A relative noise above 1 fails the data quality check of ASTM E3076,
whether smoothing is used or not.

## Conclusion

- **Slope and quality metrics:** the results of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  for the Reference Data Set are practically identical to the results
  listed in [ASTM E3076-18](https://doi.org/10.1520/E3076-18), [ASTM
  E3076-25](https://doi.org/10.1520/E3076-25), and in [NIST Technical
  Note 2050 by E. Lucon](https://doi.org/10.6028/NIST.TN.2050). Both of
  the editions give the same slope.
- **Sub-sampling:**
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  finds the same fit as
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  for the Reference Data Set and for 40 of 40 up-sampled test records
  with noise.
- **Noisy data:** the slope is underestimated for noisy data, even for a
  relative noise below the limit of the standard. Searching the fit
  range on smoothed data (`smooth = "auto"`) reduces this error.

A single data set is not sufficient for a validation. The eight data
sets of the ASTM round robin confirm the results, see [Validation with
the ASTM Round Robin Data
Sets](https://soylentorange.github.io/sdarr/articles/round_robin_validation.md).
Test records of real materials are used in [Validation with the TENSTAND
Datafiles](https://soylentorange.github.io/sdarr/articles/tenstand_validation.md).

### Final Remark

Even though the functions within this package have been tested, see the
remark in the LICENSE…

THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
