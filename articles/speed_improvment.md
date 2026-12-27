# Speed Benchmarking the SDAR-algorithm

## Number of Linear Regressions

The SDAR-algorithm as standardized in [ASTM
E3076-25](https://doi.org/10.1520/E3076-25) considers every possible
linear fit of contiguous data within the search range. With \\N\\ points
in the search range and at least \\N\_{min}\\ points in a fit, the
number of linear regressions is:

\\N\_{fits} = \frac{1}{2}\cdot\left\[(N - N\_{min} + 1)^2 + (N -
N\_{min} + 1)\right\] \tag{1}\\

So the number of linear regressions scales with the square of the number
of points: 15,753 regressions are required for the 220 points of the
Reference Data Set, and 1,282,401 for 2,000 points. This made the
algorithm painfully slow for test data with high resolution.

## Evaluating Windows by Cumulated Sums

The optimum fit is the one with the lowest normalized residual:

\\NormResidual = \frac{\sum\left(y_i - m\cdot x_i -
b\right)^2}{\sum\left(y_i - \bar{y}\right)^2} \tag{2}\\

For a linear regression, eq. (2) is identical to:

\\NormResidual = 1 - \frac{S\_{xy}^2}{S\_{xx}\cdot S\_{yy}} \tag{3}\\

with

\\S\_{xy} = \sum x_i y_i - \frac{1}{n}\sum x_i \sum y_i \tag{4}\\

and \\S\_{xx}\\ and \\S\_{yy}\\ accordingly. Only five sums (\\x\\,
\\y\\, \\x^2\\, \\y^2\\, and \\x\cdot y\\) are required for each of the
windows. When these sums are cumulated once for the complete search
range, the sum for a window from \\i\\ to \\j\\ is just a difference of
two values:

\\\sum\_{k=i}^{j} x_k = C_j - C\_{i-1} \quad\textrm{with}\quad C_j =
\sum\_{k=1}^{j} x_k \tag{5}\\

Hence, the effort for a window does not depend on the number of points
within the window.
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
still evaluates all possible windows as required by the standard. The
final fit is a common linear regression.

Fast implementations of this step were also described by [Kozar
(2025)](https://doi.org/10.1520/STP165420240028). The regressions are
calculated from sums as well, which are updated point by point (as
suggested by S. M. Graham) or cumulated for all windows with the same
first point. The normalized residual is estimated from the sums and
calculated by eq. (2) for promising windows only. With eq. (3), the
exact residual of every window is obtained directly from the sums, so
neither an estimate nor a threshold is required.

Table 1 compares the processing time for finding the optimum fit. The
single loop method, i.e. the fastest of the methods with identical
results, was implemented in Python from the description in the paper.
The Reference Data Set was resampled to different lengths by linear
interpolation. All of the implementations find the same fit.

| Points in search range | Single loop method (Python) | Eq. (3) (Python) | sdar() (R) |
|---:|---:|---:|---:|
| 220 | 7.1 | 1.2 (6x) | 1.1 (6.2x) |
| 800 | 55 | 5.4 (10x) | 8.2 (6.7x) |
| 3,200 | 870 | 35 (25x) | 120 (7.5x) |
| 6,000 | 3,900 | 93 (41x) | 390 (9.8x) |

Table 1: Processing time in ms for finding the optimum fit, speed-up
compared to the single loop method in Python in brackets {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

The speed-up increases with the number of points: the number of windows
with an estimate close to the minimum increases as well, and each of
them has to be evaluated by eq. (2). It also depends on the data,
e.g. on noise. The time for all other steps of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) is
not included here.

## Sub-Sampling Modifications

For very large test records, the number of windows can be reduced:

- [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  evaluates windows with limits on an equidistant grid only and refines
  the best of them to single data points. It is deterministic and uses
  all points for each of the regressions. The method of a constant
  number of increments by [Kozar
  (2025)](https://doi.org/10.1520/STP165420240028) uses a grid as well,
  but without the refinement.
- [`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
  was the first approach to accelerate the algorithm. It estimates the
  fit range from several random sub-samples of the data. As a
  significant speed improvement of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) is
  implemented now, it is kept for compatibility only.

## Benchmark

Synthetic test records resembling tensile testing of aluminium (EN
AW-6060-T66) with a toe region and some minor noise in the stress data
are created in different resolutions. The benchmark is run when creating
this article, using one core. The processing time is given in the plot
and in table 2.

| Points in search range | Number of windows | Function | Time (in s) | Slope (in GPa) | Deviation from sdar() (in %) |
|:--:|---:|:---|:--:|:--:|:--:|
| 95 | 3,003 | sdar() | 0.021 | 68.999 | 0.0000 |
| 95 | 3,003 | sdar_downsample() | 0.021 | 68.999 | 0.0000 |
| 95 | 3,003 | sdar_lazy() | 0.206 | 68.999 | 0.0000 |
| 377 | 45,753 | sdar() | 0.024 | 69.000 | 0.0000 |
| 377 | 45,753 | sdar_downsample() | 0.030 | 69.000 | 0.0000 |
| 377 | 45,753 | sdar_lazy() | 0.442 | 69.000 | -0.0001 |
| 1504 | 725,410 | sdar() | 0.056 | 68.998 | 0.0000 |
| 1504 | 725,410 | sdar_downsample() | 0.034 | 68.998 | 0.0000 |
| 1504 | 725,410 | sdar_lazy() | 0.422 | 68.998 | 0.0008 |
| 5998 | 11,517,600 | sdar() | 0.409 | 68.998 | 0.0000 |
| 5998 | 11,517,600 | sdar_downsample() | 0.056 | 68.998 | 0.0000 |
| 5998 | 11,517,600 | sdar_lazy() | 0.513 | 68.998 | 0.0003 |

Table 2: Processing time and resulting slope {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

## Conclusion

- Use
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) by
  default. It evaluates all windows as required in ASTM E3076.
- Use
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  for test records with several thousand points in the search range.
- To reproduce evaluations made with previous versions, install the
  respective version,
  e.g. `remotes::install_github("soylentOrange/sdarr@v0.7.0")`.
