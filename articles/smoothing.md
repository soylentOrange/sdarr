# Smoothing and Subsampling

[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
determines the slope of the linear region of a test record as given in
ASTM E3076 \[[1](#references)\]: it calculates a linear regression for
every possible fit range and uses the range with the lowest normalized
residual. This works well for data with little noise and a moderate
number of points, but there are two limitations in practice:

- **Noise** hides the beginning of the curvature, so the fit range tends
  to be too long and the slope too low.
- **Large test records** need a long processing time, as the number of
  possible fit ranges scales with the square of the number of points. If
  the regression is calculated from all points of each fit range, the
  processing time even scales with the cube.
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  avoids this by using cumulated sums, see [Speed Benchmarking the SDAR
  Algorithm](https://soylentorange.github.io/sdarr/articles/speed_improvement.md),
  but the quadratic scaling remains.

sdarr provides an option for each of them. With **smoothing**
(`smooth = "auto"`), the fit range is searched on smoothed data. With
**subsampling**
([`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)),
only a part of the possible fit ranges is evaluated. Both options are
not part of ASTM E3076, so
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) does
not use them by default.

This article shows how both options affect the slope and when to use
them. The slope of a real tensile test is not known exactly, so
synthetic test records with a known slope are used.

## Test Records

The test records are not meant to represent certain materials. They were
chosen to cover the properties affecting the algorithm:

- **Sharpness of the knee:** the more gradual the transition from
  elastic to plastic deformation, the more difficult it is to find the
  end of the linear region. It is given by the exponent n of the
  Ramberg-Osgood equation, see Table 1. The exponents of the real
  tensile tests in the TENSTAND data files \[[2](#references)\] range
  from 5 to 80, see [Validation with the TENSTAND Data
  Files](https://soylentorange.github.io/sdarr/articles/tenstand_validation.md).
- **Noise:** a relative y-noise of 0.1, 0.3, 0.6, and 1, which is the
  limit given in ASTM E3076.
- **Number of points:** 100, 300, 1,000, and 3,000 points in the search
  range, i.e. up to the tangency point.

For comparison, the 12 real tensile tests of the TENSTAND data files and
the 8 synthetic data sets of the ASTM round robin \[[3](#references)\]
have 67 to 1,334 points in the search range, see also [Validation with
the ASTM Round Robin Data
Sets](https://soylentorange.github.io/sdarr/articles/round_robin_validation.md).
The relative y-noise is within the limit for 18 of these 20 test
records. The three synthetic TENSTAND files are used as a separate
example, see [below](#example-tenstand-data-files).

| Curve | Slope (in GPa) | Yield strength (in MPa) | Ultimate strength (in MPa) | Strain at the end (in %) | Exponent n |
|:---|:--:|:--:|:--:|:--:|:--:|
| soft | 69 | 40 | 90 | 20 | 6 |
| aluminium | 69 | 160 | 215 | 8 | 12 |
| titanium | 114 | 880 | 950 | 10 | 50 |
| sharp | 200 | 350 | 360 | 3 | 94 |

Table 1: Synthetic test records {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

Every combination is repeated 50 times with different noise, half of the
test records have a toe region. This gives 3,200 test records. The
selection shows the influence of the properties, but not how often such
errors occur in practice.

## Smoothing

Using `smooth`, the fit range is searched on a moving average of the
data. The final linear regression and all quality metrics always use the
original data.

The following plot shows the error of the slope which is not exceeded by
95% of the test records. The maximum depends on single outliers, while
the mean hides that large errors are possible. Each point summarizes 200
test records. Table 2 gives the number of errors above 1%.

![](smoothing_files/figure-html/widths-1.png)

The dashed line shows the 2.5% used for `smooth = "auto"`:

- **Without smoothing**, more points in the search range hardly reduce
  the error, as long as the knee is not very sharp. For the curve
  *aluminium*, it is 0.47% for 100 points and 0.45% for 3,000 points.
- **With smoothing**, the error is reduced to 0.42% and 0.10%,
  respectively. So smoothing is required to benefit from a high sampling
  rate.
- **Too many points** used for smoothing increase the error again.
  Smoothing makes short parts of the test record look straighter than
  they are, so a much too short fit range might be found.
- **The curve *soft*** hardly has a linear region. The error remains
  above 0.57%, whether smoothing is used or not.

Large errors are rare, except for the curve *soft*:

| Curve | Without smoothing | smooth = “auto” (2.5%) | Smoothing with approx. 10% |
|:---|:--:|:--:|:--:|
| soft (n = 6) | 327 | 85 | 75 |
| aluminium (n = 12) | 0 | 1 | 5 |
| titanium (n = 50) | 0 | 0 | 7 |
| sharp (n = 94) | 0 | 0 | 1 |

Table 2: Number of test records with an error of the slope above 1%, out
of 800 for each curve {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The benefit depends on the noise, see Table 3. The relative y-noise is
one of the data quality metrics, so it is given for every test record.

| Relative y-noise | soft (n = 6) | aluminium (n = 12) | titanium (n = 50) | sharp (n = 94) |
|:--:|:--:|:--:|:--:|:--:|
| 0.1 | 0.45 / 0.46 | 0.06 / 0.03 | 0.01 / 0.01 | 0.01 / 0.01 |
| 0.3 | 0.99 / 0.50 | 0.14 / 0.09 | 0.04 / 0.03 | 0.03 / 0.03 |
| 0.6 | 1.86 / 1.16 | 0.34 / 0.13 | 0.08 / 0.06 | 0.07 / 0.06 |
| 1.0 | 2.54 / 1.74 | 0.54 / 0.24 | 0.16 / 0.10 | 0.12 / 0.08 |

Table 3: Error of the slope in % without smoothing / with smooth =
“auto” (95% of the test records, 1,000 points in the search range)
{.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The sharper the knee, the smaller is the benefit of smoothing. Apart
from the curve *soft*, the error is small without smoothing for a
relative y-noise below approx. 0.3 as well, so there is no need to
deviate from the standard. This is a rule of thumb and not a sharp
limit.

### Example: TENSTAND Data Files

The [TENSTAND data
files](https://soylentorange.github.io/sdarr/articles/tenstand_validation.md)
\[[2](#references)\] are provided for the validation of software and
contain a synthetic curve without noise (file 57) and with two levels of
noise (files 61 and 63). The slope is 207.5 GPa without noise. Noise of
the same level was added to file 57, with 100 repetitions each:

| Noise as in file | Relative y-noise | Mean error | Error (95% of the test records) |
|:---|:--:|:--:|:--:|
| 61 (0.5% noise) | 2.7 | -0.27 / -0.04 | 0.77 / 0.58 |
| 63 (1% noise) | 4.9 | -0.70 / -0.20 | 1.69 / 1.04 |

Table 4: Error of the slope in % without smoothing / with smooth =
“auto” for the noise of the TENSTAND data files {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

The slope is too low on average, and most of this mean error is removed
by smoothing. This does not hold for every single test record: the slope
is closer to the true value for 72 of 100 test records with the noise of
file 63. Smoothing does not replace a better measurement, as the noise
exceeds the limit of ASTM E3076 for both files.

The 12 real tensile tests cannot show whether smoothing improves the
slope, as the true slope is not known. When all of them are smoothed,
the slope changes by up to 1.3%. The slope is within the range agreed by
the laboratories for 11 tensile tests without smoothing (all but file
46) and for 9 with smoothing (all but files 10, 13, and 30). According
to the rule of thumb, only files 30, 42, and 50 would be smoothed, as
the relative y-noise is below 0.3 for the others. This gives 10 tensile
tests within the agreed range (all but files 30 and 46). The slope
deviates from this range by less than 0.15% in the other cases.

## Subsampling of Fit Ranges with sdar_downsample()

[`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
evaluates fit ranges with limits on a grid of 200 points and refines the
best ones to single data points. All points within a range are always
used for the linear regression. The slope is identical to the result of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) when
the same range is found. This is not guaranteed: noise causes many local
minima of the residuals, so another range which is almost as good might
be found. Table 5 does not include the test records with 100 points, as
all fit ranges are evaluated for up to 200 points in the search range.

| smooth | Test records | Identical slope | Difference above 0.1% | Largest difference |
|:------:|:------------:|:---------------:|:---------------------:|:------------------:|
|   0    |    2,400     |      99.4%      |           2           |       0.44%        |
| “auto” |    2,400     |      99.8%      |           0           |       0.01%        |

Table 5: Slope found by sdar_downsample() compared to sdar() (300 to
3,000 points in the search range) {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

Smoothing removes most of the local minima, so differences are even less
frequent.

## Fit Range beyond the Yield Point

The search range is found by a tangent from an offset point. This offset
depends on the maximum of the test record, and it is raised as long as
the best fit range reaches the last point of the search range. Thus, the
search range might extend beyond the yield point, so that the fit range
is found in the plastic region. There are three reasons:

- The linear region has **too few points**. Repeat the test with a
  higher sampling rate, as smoothing does not help in this case.
- The linear region **ends abruptly**, e.g. at an upper yield point.
  Smoothing might help: it rounds off the end of the linear region, so
  the best fit range does not reach the last point.
- The linear region is followed by **strong hardening**, i.e. the
  maximum is several times higher than the yield point. This was also
  described by Kozar \[[4](#references)\]. The offset is too high in
  this case. Smoothing does not help, but limiting the search with
  `y.max` does.

These results fail the quality checks. In addition,
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
gives a warning if the fitted line is far above the first point of the
test record. The limit is 25% of the upper bound of the fit range (both
measured from the first point). The slope is at least 25% lower than the
mean slope up to the end of the fit range then. The following example is
a synthetic test record with an upper yield point and a slope of 200
GPa:

![](smoothing_files/figure-html/sudden-1.png)

Without smoothing, the fit range is found beyond the yield point. The
slope is 1.7 GPa and
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
gives this warning:

    #> The fit range is probably beyond the yield point: the fitted line is far above the start
    #> of the test record. Repeat the analysis with y.max = 322, i.e. below this fit range. If
    #> the linear region ends abruptly, smooth = "auto" might help (not part of ASTM E3076).

When the analysis is repeated with a `y.max` of 322, the slope is 200.0
GPa. Using `smooth = "auto"` for the complete test record, the slope is
200.0 GPa.

## Fit Range within the Toe Region

The slope is often lower at the start of the test record, e.g. due to
slack in the load train or seating of the specimen. The SDAR algorithm
usually finds a fit range above a small toe region. This might fail for
a large toe region, as also described by Kozar \[[4](#references)\]. The
following example is a synthetic test record with a slope of 69 GPa,
which is only 40 GPa up to a stress of 50 MPa:

![](smoothing_files/figure-html/toe-1.png)

The fit range (solid) is found within the toe region. The extended line
(dashed) shows that this fit does not describe the test record above:
the slope increases.
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
gives a warning in this case:

    #> The fit range is probably affected by a toe region: the slope of the test record
    #> increases above the start of the fit range. Examine the plot of the final fit. y.min can
    #> be used to ignore the toe region when searching the fit range (not part of ASTM E3076).

Using `y.min = 55`, the fit range is only searched above 55 MPa. The
slope is 68.5 GPa.

Do not remove the first part of the test record instead. The slope is
the same, but the quality metrics are not: ASTM E3076 requires that the
fit range covers at least 40% of the range from the first point to the
tangency point. This share is 35% for `y.min = 55`, but 62% when the
data below 55 MPa are removed. Thus, a fit range might pass the check
only because a part of the test record is missing.

The warning is given if the slope increases by more than 1% above the
start of the fit range. It might be missing if the linear region has
only few points or if the sampling rate changes within the linear
region. Therefore, always examine the plot of the final fit.

## Conclusion

- Use
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  without smoothing by default, as only this is the procedure of ASTM
  E3076.
- Use `y.max` if the fit range is probably beyond the yield point, and
  `y.min` if it is probably affected by a toe region. Both cases give a
  warning. State the limits, as given in the remarks of
  [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md).
- Use `smooth = "auto"` for noisy data, i.e. a relative y-noise above
  approx. 0.3. It might also help if the linear region ends abruptly.
  State that smoothing was used, as given in the remarks of
  [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md).
- Use a high sampling rate in the linear region. A large number of
  points in the complete test is not sufficient.
- Use
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  for several thousand points in the search range, see [Speed
  Benchmarking the SDAR
  Algorithm](https://soylentorange.github.io/sdarr/articles/speed_improvement.md).

The results were calculated with sdarr 0.11.0 and R 4.6.2 using the
script
[smoothing_study.R](https://github.com/soylentOrange/sdarr/blob/main/vignettes/articles/smoothing_study.R).

## References

1.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-25). (2025). [doi:
    10.1520/E3076-25](https://doi.org/10.1520/E3076-25)
2.  Lord, J., Loveday, M., Rides, M., & McEnteggart, I. (2005). TENSTAND
    WP2 Final Report: Digital Tensile Software Evaluation. NPL Report
    DEPC MPE 015, National Physical Laboratory, Teddington.
    [npl.co.uk](https://www.npl.co.uk/products-services/advanced-materials/tensile-testing)
3.  Graham, S. M., & Maciejewski, K. E. (2025). Validation of the SDAR
    Algorithm and ASTM Standard Practice E3076. In: Application of
    Automation Technology and Advanced Analysis Techniques in Fatigue
    and Fracture Testing: 7th Volume (ASTM STP 1654), 22–51. [doi:
    10.1520/STP165420240006](https://doi.org/10.1520/STP165420240006)
4.  Kozar, R. W. (2025). Experiences Using ASTM E3076-18 to Analyze
    Uniaxial Tensile Data. In: Application of Automation Technology and
    Advanced Analysis Techniques in Fatigue and Fracture Testing: 7th
    Volume (ASTM STP 1654), 52–69. [doi:
    10.1520/STP165420240022](https://doi.org/10.1520/STP165420240022)
