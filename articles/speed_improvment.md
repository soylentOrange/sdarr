# Speed Benchmarking the SDAR-algorithm

## Number of Linear Regressions

The SDAR-algorithm as standardized in [ASTM
E3076-18](https://doi.org/10.1520/E3076-18) considers every possible
linear fit of contiguous data within the search range. With \\N\\ points
in the search range and at least \\N\_{min}\\ points in a fit, the
number of linear regressions is:

\\N\_{fits} = \frac{1}{2}\cdot\left\[(N - N\_{min} + 1)^2 + (N -
N\_{min} + 1)\right\] \tag{1}\\

So the number of linear regressions scales with the square of the number
of points: 15,753 regressions are required for the 220 points of the
Reference Data Set, and nearly 2 million for 2,000 points. This made the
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

## Sub-Sampling Modifications

For very large test records, the number of windows can be reduced:

- [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  evaluates windows with limits on an equidistant grid only and refines
  the best of them to single data points. It is deterministic and uses
  all points for each of the regressions.
- [`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
  was the first approach to accelerate the algorithm. It estimates the
  fit range from several random sub-samples of the data. As
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) is
  not slow anymore, it is kept for compatibility only.

## Benchmark

Synthetic test records resembling tensile testing of aluminium (EN
AW-6060-T66) with a toe region and some minor noise in the stress data
are created in different resolutions. The benchmark is run when creating
this article, using one core. The processing time is given in Fig. 1 and
table 1.

Fig. 1: Processing time over the number of points in the search range

| Points in search range | Number of windows | Function | Time (in s) | Slope (in GPa) | Deviation from sdar() (in %) |
|:--:|---:|:---|:--:|:--:|:--:|
| 95 | 3,003 | sdar() | 0.025 | 68.999 | 0.0000 |
| 95 | 3,003 | sdar_downsample() | 0.025 | 68.999 | 0.0000 |
| 95 | 3,003 | sdar_lazy() | 0.217 | 68.999 | 0.0000 |
| 377 | 46,056 | sdar() | 0.040 | 68.998 | 0.0000 |
| 377 | 46,056 | sdar_downsample() | 0.030 | 68.998 | 0.0000 |
| 377 | 46,056 | sdar_lazy() | 0.401 | 68.997 | -0.0010 |
| 1501 | 723,003 | sdar() | 0.129 | 68.998 | 0.0000 |
| 1501 | 723,003 | sdar_downsample() | 0.037 | 68.998 | 0.0000 |
| 1501 | 723,003 | sdar_lazy() | 0.437 | 68.999 | 0.0008 |
| 5992 | 11,498,410 | sdar() | 1.101 | 68.998 | 0.0000 |
| 5992 | 11,498,410 | sdar_downsample() | 0.069 | 68.998 | 0.0000 |
| 5992 | 11,498,410 | sdar_lazy() | 0.512 | 68.999 | 0.0012 |

Table 1: Processing time and resulting slope {.table .table
.table-striped style="margin-left: auto; margin-right: auto;"}

## Conclusion

- Use
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) by
  default. It evaluates all windows as required in ASTM E3076-18.
- Use
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  for test records with several thousand points in the search range.
- To reproduce evaluations made with previous versions, install the
  respective version,
  e.g. `remotes::install_github("soylentOrange/sdarr@v0.7.0")`.
