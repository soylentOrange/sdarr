# Plot Results Using ggplot2

Create the plots provided with the results as ggplot2-graphics, e.g. to
change their appearance or to convert them into interactive plots with
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
The package ggplot2 needs to be installed.

## Usage

``` r
# S3 method for class 'sdarr_result'
autoplot(object, type = "final.fit", ...)
```

## Arguments

- object:

  Result of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md),
  or
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md).

- type:

  The plot to show:

  - `"final.fit"`: test record with the final fit (default),

  - `"residuals"`: residuals of the final fit with linear regressions
    for the 1st and the 4th quartile,

  - `"otr"`: original test record,

  - `"tangency"`: tangent construction for truncating the test record,

  - `"normalized"`: shifted, truncated and normalized test record,

  - `"hist.x"` and `"hist.y"`: histograms for the assessment of the
    digital resolution,

  - `"regression"`: linear regression for the Ramberg-Osgood fit
    (results of
    [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
    only).

- ...:

  Not used.

## Value

A ggplot2-graphic.

## Details

The plots are the same as given by the plot-functions in `plots` of the
results. For
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md),
the plots of the SDAR-algorithm are available as well. Its `final.fit`
is the Ramberg-Osgood fit, use `autoplot(result$sdar)` for the final fit
of the linear region.

There is no `"regression"`, when the yield point is only available by
the offset method.

## Examples

``` r
library(ggplot2)

# Synthesize a test record resembling EN AW-6060-T66
Al_6060_T66 <- synthesize_ramberg_osgood(
  slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08
)
result <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
  verbose = FALSE, plot = FALSE
)

# Ramberg-Osgood fit and residuals of the linear region
autoplot(result)

autoplot(result, "residuals")


# change the appearance
autoplot(result) + labs(title = "EN AW-6060-T66") + theme_classic()


# use plotly::ggplotly(autoplot(result)) for an interactive plot
```
