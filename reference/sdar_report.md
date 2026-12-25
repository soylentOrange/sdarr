# Report the Results of the SDAR-Algorithm

Create a report with all information required by chapter 7 of ASTM
E3076-18: results of all quality metrics and results of the slope
determination. The report can be printed, converted to a data.frame, or
written to a file.

## Usage

``` r
sdar_report(
  result,
  specimen = "",
  lab = "",
  date = Sys.Date(),
  file = NULL,
  overwrite = FALSE
)

# S3 method for class 'sdar_report'
print(x, ...)

# S3 method for class 'sdar_report'
as.data.frame(x, ...)
```

## Arguments

- result:

  Result of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
  [`sdar_downsample()`](https://soylentorange.github.io/sdarr/reference/sdar_downsample.md),
  [`sdar_lazy()`](https://soylentorange.github.io/sdarr/reference/sdar_lazy.md),
  or
  [`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md).

- specimen:

  Identification of the specimen.

- lab:

  Name of the lab performing the analysis.

- date:

  Date of the analysis.

- file:

  Path of a file to write the report to. The format is taken from the
  extension: `txt`, `md`, `html`, `pdf`, or `docx`. All but `txt`
  require the package rmarkdown, `pdf` also requires LaTeX.

- overwrite:

  Set to `TRUE` to overwrite an existing file.

- x:

  Object to be printed or converted.

- ...:

  Not used.

## Value

An object of class `sdar_report`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives a
data.frame with the columns `section`, `parameter`, `value` (numeric),
`unit`, `limit`, and `check`. When `file` is given, the object is
returned invisibly.

## Details

Modifications of the standard procedure (sub-sampling, smoothing, or a
different minimum size of the fit range) are listed as remarks. When a
quality metric has failed, the analyst should examine the plots of the
final fit and the residuals to determine how to proceed (6.9 in ASTM
E3076-18). Both plots are included in the report when writing to a
html-, pdf-, or docx-file.

When the package [report](https://easystats.github.io/report/) is
loaded, `report()` can be used instead of `sdar_report()`.

## References

Standard Practice for Determination of the Slope in the Linear Region of
a Test Record (ASTM E3076-18). (2018).
[doi:10.1520/E3076-18](https://doi.org/10.1520/E3076-18)

## Examples

``` r
Al_6060_T66 <- synthesize_test_data(
  slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08,
  enob.x = 12
)
result <- sdar(Al_6060_T66, strain, stress, verbose = FALSE, plot = FALSE)

sdar_report(result, specimen = "EN AW-6060-T66 (synthetic)", lab = "My Lab")
#> Slope Determination in the Linear Region of a Test Record (ASTM E3076-18)
#> 
#> Lab:      My Lab
#> Date:     2026-12-25
#> Specimen: EN AW-6060-T66 (synthetic)
#> 
#> Digital Resolution
#>   Relative x-resolution                 0.33              (<= 1)      PASS
#>   Bin number z (x)                      1
#>   % at this resolution (x)              0.0
#>   % in zeroth bin (x)                   100.0
#>   Relative y-resolution                 0.33              (<= 1)      PASS
#>   Bin number z (y)                      1
#>   % at this resolution (y)              9.7
#>   % in zeroth bin (y)                   90.3
#> 
#> Noise
#>   Relative x-noise                      0.000             (<= 1)      PASS
#>   Relative y-noise                      0.171             (<= 1)      PASS
#> 
#> Curvature
#>   1st Quartile relative residual slope  -0.000            (-1 to 1)   PASS
#>   1st Quartile number of points         14                (>= 5)      PASS
#>   4th Quartile relative residual slope  -0.003            (-1 to 1)   PASS
#>   4th Quartile number of points         14                (>= 5)      PASS
#> 
#> Fit Range
#>   Relative fit range                    0.696             (<= 1)      PASS
#> 
#> Slope Determination Results
#>   Final slope                           68999 MPa
#>   True intercept                        8.2537e-05 MPa
#>   Lower y bound of fit range            0 MPa
#>   Upper y bound of fit range            70.092 MPa
#> 
#> Remarks
#> * All quality metrics passed.
#> * Procedure according to ASTM E3076-18.
#> * The offset point was set to 15 % of the maximum y-value.
#> * Analyzed with R-package sdarr, version 0.8.0.

# write to a file
path <- tempfile(fileext = ".txt")
sdar_report(result, specimen = "EN AW-6060-T66 (synthetic)", file = path)

# summarize several specimen
as.data.frame(sdar_report(result))[c("parameter", "value", "check")]
#>                               parameter         value check
#> 1                 Relative x-resolution  3.333333e-01  TRUE
#> 2                      Bin number z (x)  1.000000e+00    NA
#> 3              % at this resolution (x)  0.000000e+00    NA
#> 4                   % in zeroth bin (x)  1.000000e+02    NA
#> 5                 Relative y-resolution  3.333333e-01  TRUE
#> 6                      Bin number z (y)  1.000000e+00    NA
#> 7              % at this resolution (y)  9.677419e+00    NA
#> 8                   % in zeroth bin (y)  9.032258e+01    NA
#> 9                      Relative x-noise  1.035848e-14  TRUE
#> 10                     Relative y-noise  1.705589e-01  TRUE
#> 11 1st Quartile relative residual slope -5.382939e-05  TRUE
#> 12        1st Quartile number of points  1.400000e+01  TRUE
#> 13 4th Quartile relative residual slope -3.477379e-03  TRUE
#> 14        4th Quartile number of points  1.400000e+01  TRUE
#> 15                   Relative fit range  6.956750e-01  TRUE
#> 16                          Final slope  6.899871e+04    NA
#> 17                       True intercept  8.253685e-05    NA
#> 18           Lower y bound of fit range  0.000000e+00    NA
#> 19           Upper y bound of fit range  7.009186e+01    NA
```
