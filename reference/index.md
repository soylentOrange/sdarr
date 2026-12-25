# Package index

## SDAR-algorithm

Determine the slope in the linear region of a test record.

- [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) :
  SDAR-Algorithm
- [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md)
  : Deterministic Sub-Sampling Variant of the SDAR-Algorithm
- [`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md)
  : Random Sub-Sampling Variant of the SDAR-Algorithm

## Report and plots

- [`sdar_report()`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
  [`print(`*`<sdar_report>`*`)`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
  [`as.data.frame(`*`<sdar_report>`*`)`](https://soylentorange.github.io/sdarr/reference/sdar_report.md)
  : Report the Results of the SDAR-Algorithm
- [`autoplot(`*`<sdarr_result>`*`)`](https://soylentorange.github.io/sdarr/reference/autoplot.sdarr_result.md)
  : Plot Results Using ggplot2

## Yield point and hardening

- [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
  : Find Yield Point and Exponent by Ramberg-Osgood Fitting

## Synthetic test data

- [`synthesize_test_data()`](https://soylentorange.github.io/sdarr/reference/synthesize_test_data.md)
  : Synthesize Test Data
- [`synthesize_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/synthesize_ramberg_osgood.md)
  : Synthesize Test Data from Ramberg-Osgood Parameters

## Definition of stress and strain

- [`engineering_to_true()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md)
  [`true_to_engineering()`](https://soylentorange.github.io/sdarr/reference/engineering_to_true.md)
  : Convert between Engineering and True Stress and Strain
