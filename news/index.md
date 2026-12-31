# Changelog

## sdarr 0.11.0

### Breaking changes

- Removed the defunct function `sdar_lazy()`, which only gave an error
  since version 0.10.0. Use
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  instead.
- Removed the parameters `enob.x_FS` and `enob.y_FS` of
  [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md),
  which did not have any effect.
- The pipe `%>%` is no longer exported, as the package uses the native
  pipe `|>` of R now. Load magrittr or dplyr when you use `%>%` in your
  scripts.

### Other changes

- The package magrittr is no longer required. The plot functions in the
  results only need the package graphics, so they also work without
  sdarr and dplyr.
- Added a citation for `citation("sdarr")`.
- Added a warning when the fit range is probably beyond the yield point,
  as the linear region has too few points, ends abruptly (e.g. at an
  upper yield point), or is followed by strong hardening. These results
  already failed the quality checks.
- Added a warning when the fit range is probably affected by a toe
  region, i.e. when the slope of the test record increases above the
  start of the fit range.
- Added the parameters `y.min` and `y.max` to limit the search for the
  fit range, e.g. to ignore a toe region. The quality metrics still
  refer to the complete test record, which is not the case when removing
  the data beforehand. The limits are not part of ASTM E3076 and are
  given in the report.
- Added an article on the influence of smoothing and subsampling on the
  slope.
- Fixed
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  for test records with single points of decreasing x, e.g. at fracture:
  the points were connected in the order of x and not in the order of
  the record.
- Fixed the yield point by the offset method for the rare case that the
  first point used is not the first point beyond the shifted elastic
  line.
- Split the vignette on Ramberg-Osgood fitting: it covers the yield
  point of tensile and bending tests now, the material parameters for
  finite element analysis are given in a vignette of their own.
- Extended the article on the TENSTAND data files by the influence of
  noise on the yield point.
- The vignette on material parameters covers Ansys, Abaqus, CalculiX,
  code_aster, and Autodesk Inventor Nastran. The input was checked by
  simulating a tensile and a compression test (except for Abaqus).
- Clarified in the documentation when to use engineering and true
  values, and how to get a material model in true stress and strain from
  a Ramberg-Osgood fit.
- Unified the spelling in the documentation and in messages. The results
  are not affected.

## sdarr 0.10.2

- Test records with decreasing x-values, e.g. in reversed order, are
  refused with a clear message now. A negative slope could be returned
  before, which failed the quality checks.
- The package labelled is no longer required, which reduces the number
  of packages to install. Units are still read from the attribute
  `label` of the columns, so labels set with labelled can be used as
  before.

## sdarr 0.10.1

- Fixed the fit range for data without noise, e.g. from simulations: the
  residuals were smaller than the round-off of the calculation, so that
  a range shorter than the optimum could be found. The search is
  repeated with a higher accuracy in this case. The slope was not
  affected. Results for measured data do not change.
- An exact line gives no unique optimum. The longest range is used now.
- Added an article on the validation with the ASTM round robin data sets
  and a comparison with pySDAR to the article on the TENSTAND data
  files.

## sdarr 0.10.0

### Breaking changes

- ASTM E3076-25 is used by default now. Set `edition = "2018"` to use
  ASTM E3076-18 as before. The slopes of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  and
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  are the same for both editions. The metric for the digital resolution
  differs, so the quality checks may give another result: the limited
  resolution of noisy data is detected by the edition of 2025 now.
- Removed `sdar_lazy()`, which only gave an estimate for the fit range
  from random subsamples. Use
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  instead, which is faster and gives reproducible results, or
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md).
  Install version 0.9.0 to reproduce previous evaluations.

### New features

- Added the parameter `edition` to
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  and
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md).
  It can also be passed to
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md).
- Edition 2025: the digital resolution is given in bits
  (`Resolution_in_bits`). At least 11 bits are required.
- Edition 2025: test records without a knee can be analyzed, e.g. of
  brittle materials, which fail within the linear region.
- [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
  follows the edition used for the analysis. A remark is given for less
  than 20 points in the fit range, and for a relative resolution above
  1, which passes the check of the edition of 2018.
- [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md):
  set `plots = "extended"` to add the original test record and the
  tangent construction to the report.
- Added a plot of the tangent construction, which is used for truncating
  the test record (`plots$tangency()` and
  `autoplot(result, "tangency")`).
- The plot of the residuals shows the linear regressions for the 1st and
  the 4th quartile. Their slopes are limited by the quality metric for
  the curvature.

### Bug fixes

- [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md):
  a report written to a md file does not contain links to missing plots
  anymore.
- The minimum number of points in the fit range is rounded up now, as
  clarified in ASTM E3076-25. It was rounded down before, e.g. to 39 of
  197 points (19.8%). This only affects results when the optimum fit has
  the minimum number of points, i.e. for test records without a
  sufficient linear region or for ideal curves without any noise.

### Other changes

- The search for the optimum fit is faster, e.g. by a factor of 2 for
  6,000 points in the search range. The results are identical.
- Added the data sets of the ASTM round robin to the article on the
  validation. The slopes of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  are identical to the slopes of pySDAR.
- Added a comparison with the single loop method by Kozar (2025) to the
  article on the processing time.
- The packages purrr and tidyr are not required anymore.

## sdarr 0.9.0

### New features

- Added the parameter `interval.exponent` to
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
  to find the exponent within another range of plastic deformation than
  the yield point. By default, both are found within `interval` as
  before.
- [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
  gives a warning instead of an error when the exponent cannot be
  determined, e.g. for noisy data. The yield point is still given. An
  error is only given when the yield point cannot be determined by the
  offset method either.
- The number of points used for the exponent is given in the results of
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
  (`Num.Obs.exponent`).
- Added an article on the validation with the TENSTAND data files of the
  National Physical Laboratory (NPL).

### Other changes

- Confidence intervals were removed from the results of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md),
  and `sdar_lazy()` (all columns ending with `.conf.low` and
  `.conf.high`). They are not required by ASTM E3076-18 and did not
  consider the uncertainty of the fit range, so they were far too narrow
  to describe the uncertainty of the slope.
- The package stringr is not required anymore.

## sdarr 0.8.0

### Breaking changes

- Results may differ from version 0.7.0 for noisy data, data with
  missing values, and for `sdar_lazy()` in general (see bug fixes).
- `sdar_lazy()` reports the slope and intercept of the final linear
  regression on all data within the estimated fit range (as in the
  printed report) instead of a weighted mean of the subsamples.
- [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md):
  noise in x-values is not compensated by y-values anymore and the order
  of recording is kept, so results differ for `enob.x_noise > 0`. The
  levels of quantization were corrected.
- A warning is given for unknown parameters in `...`.
- Processing on several cores within a single evaluation was removed, as
  it does not pay off anymore. The package furrr is not required
  anymore. Evaluate several test records in parallel instead.
- The benchmark files in the folder rmd were removed.
- Requires R 4.1.0.

### New features

- [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  uses cumulated sums instead of single linear regressions, which is
  faster by orders of magnitude. All possible windows are still
  evaluated.
- Added
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md),
  a deterministic subsampling modification for very large test records.
- Added
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
  to find yield point and exponent of the Ramberg-Osgood equation for
  tensile and bending tests, and
  [`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
  to create test data from these parameters.
- Added
  [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
  to create a report as required by ASTM E3076-18. Also available via
  `report()` of the package report.
- Added
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  to create all plots of the results with ggplot2, e.g. for interactive
  plots using
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
- Added a vignette on Ramberg-Osgood fitting.
- Added
  [`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md)
  and
  [`true_to_engineering()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md).
  All variants of the algorithm can convert the data by setting
  `definition.data` and `definition.fit`. The definition is given in the
  results.
- Added the parameter `smooth` to
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  and
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md).
  The fit range of noisy data can be searched on smoothed data, while
  the final linear regression and all quality metrics use the original
  data. Not part of ASTM E3076-18 and thus switched off by default.
- [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
  got the parameters `n.points`, `definition.parameters`,
  `definition.output`, `nu`, and `preload`.
- Results contain all plot functions and the settings used. Printing a
  result shows the summary only.
- Added tests.

### Bug fixes

- `sdar_lazy()`: the need for raising the offset (6.6.1 in ASTM
  E3076-18) was never detected. Also not detected by
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
  when points were removed from the search range.
- `sdar_lazy()`: confidence intervals of the slope were calculated from
  the standard deviation of the intercept.
- Missing values led to wrong points being used for confidence intervals
  and, for `sdar_lazy()`, for the final fit.
- The tangency point is the global maximum of the slope to the offset
  point (6.2.4) and not the highest peak with two increasing and
  decreasing neighbors.
- The test record is truncated beyond the tangency point only (6.3).
  Noisy points before the tangency point were removed as well.
- The percentage in the zeroth bin was not considered in the check of
  the digital resolution (6.5.6).
- Random subsamples might have contained one point less than requested.
- Warnings on data quality are only given for the final search range.
- Grouped data, data with perfectly constant increments, and columns
  without any variation in parts of the data are handled.
- [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md):
  the initial slope of the toe region is met.

### Deprecated

- `enob.x_FS` and `enob.y_FS` in
  [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
  never had any effect.

## sdarr 0.7.0

- remove denoising features (unstable)
- update documents
- breaking change:
  - renamed sdar.lazy to sdar_lazy (to be in line with usual function
    names)

## sdarr 0.6.1

- Added an article on speed benchmarking.

## sdarr 0.6.0

- Major improvement of speed in sdar.lazy().

## sdarr 0.5.0

- Change of function interfaces for simplicity.
- Improvement of algorithm for synthesizing test data.
- Fixed typos.
- Use tidyverse_style
- Reduced use of global variables to minimum (?)
- Modified (lengthy) example of sdarr() with “donttest”.
- Added an example for using sdarr.lazy().
- Moved the vignette on validation to (web-only) articles.
- Update documentation.
- Added a `NEWS.md` file to track changes to the package.

## sdarr 0.3.1

- Adjust formatting of vignette: Validation

## sdarr 0.3.0

- first working version.
