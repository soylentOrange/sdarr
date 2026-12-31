# Validation with the TENSTAND Data Files

The EU-funded project TENSTAND provides test records of tensile tests
for the validation of software \[[1](#references)\]. The *Premium
Quality ASCII Datafiles* cover steels, a nickel alloy, aluminium alloys,
and a synthetic curve with different levels of noise. Several
laboratories agreed on the values of Young’s modulus and proof strength
for these files. The values were determined without smoothing and are
mostly given as a range.

The data files are available for download from the [National Physical
Laboratory
(NPL)](https://www.npl.co.uk/products-services/advanced-materials/tensile-testing).
As no license is stated, they are not part of this package and this
article shows the results only.

## Reading the Data Files

A data file consists of a header with name, value, and unit, followed by
time, crosshead displacement, extension, and force. Stress and strain
are calculated from the original cross-sectional area (`So`) and the
gauge length of the extensometer (`Le`) and are thus engineering values.

``` r

read_tenstand <- function(file) {
  lines <- readLines(file, encoding = "latin1", warn = FALSE)
  first <- grep('^"?time"?;', lines, ignore.case = TRUE)[1]

  header <- read.table(
    text = lines[seq_len(first - 1)], sep = ";", fill = TRUE,
    comment.char = "", col.names = c("name", "value", "unit")
  )
  value <- function(x) as.numeric(header$value[header$name == x][1])

  data <- read.table(
    text = lines[-seq_len(first + 1)], sep = ";",
    col.names = c("time", "crosshead", "extension", "force")
  )
  data$strain <- data$extension / value("Le")    # mm/mm
  data$stress <- data$force * 1000 / value("So") # kN -> MPa
  data
}
```

The files give the extension in mm and the force in kN. They can be
evaluated without calculating stress and strain as well, but the units
have to be considered for the yield point: the `offset` is 0.002 times
the gauge length then, e.g. 0.1 mm for the gauge length of 50 mm in file
01. The result is the force at the yield point, which has to be divided
by the original cross-sectional area. The default offset of 0.002 gives
a wrong yield point for an extension. There is no warning on this and
the quality metrics are not affected.

## Evaluation

The slope is determined by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md)
according to ASTM E3076-25 \[[2](#references)\], the yield point (0.2%
proof strength) by
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md).
Only the data next to the yield point is used for the Ramberg-Osgood
fit. The parameter `interval` gives this range as multiples of the
offset strain of 0.2%. For example, the default `c(0.8, 1.25)` selects
all points with a plastic strain between 0.8 · 0.2% = 0.16% and 1.25 ·
0.2% = 0.25%. The following settings are compared:

- **Default range:** `interval = c(0.8, 1.25)` for yield point and
  exponent.
- **Wider range:** `interval = c(0.5, 2)` for yield point and exponent.
- **Exponent only:** the default range for the yield point and
  `interval.exponent = c(0.25, 4)` for the exponent.

The fitted curve is compared to the test record from the yield point up
to the maximum stress. This is done for the default range and for an
exponent from the whole curve, i.e. from 0.8 times the offset strain up
to the maximum stress.

The yield point by the conventional offset method is given for
comparison. The slopes are also compared to
[pySDAR](https://sourceforge.net/projects/pysdar/) (version 2.0.2), an
implementation by the Naval Nuclear Laboratory according to ASTM
E3076-18 \[[3](#references)\]. Files 13 and 53 show an upper and lower
yield point, so there is no agreed proof strength for these two files.
Only their slope is compared.

``` r

evaluate <- function(file) {
  data <- read_tenstand(file)
  linear <- sdar(data, strain, stress,
    verbose = FALSE, plot = FALSE, definition.data = "engineering"
  )
  fit_record <- function(...) {
    fit_ramberg_osgood(data, strain, stress, ...,
      sdar.result = linear, verbose = FALSE, plot = FALSE,
      definition.data = "engineering"
    )
  }
  fit <- function(...) fit_record(...)$ramberg_osgood
  # largest deviation of the stress above the yield point (in percent)
  deviation <- function(result) {
    parameter <- lapply(result$ramberg_osgood, as.vector)
    record <- data[seq_len(which.max(data$stress)), ]
    record <- record[record$stress > parameter$yield.y, ]
    stress <- seq(0, 2 * max(record$stress), length.out = 5000)
    fitted <- approx(result$fun(stress), stress, record$strain, ties = "ordered")$y
    max(abs(fitted / record$stress - 1)) * 100
  }
  default <- fit()
  wide <- fit(interval = c(0.5, 2))
  exponent <- fit(interval.exponent = c(0.25, 4))

  # exponent from the whole curve
  end <- data[which.max(data$stress), ]
  plastic <- end$strain - (end$stress - as.numeric(linear$sdar$trueIntercept)) /
    as.numeric(linear$sdar$finalSlope)
  whole <- fit_record(interval.exponent = c(0.8, plastic / 0.002))

  data.frame(
    "file" = sub(".txt", "", basename(file)),
    "passed" = as.logical(linear$sdar$passed.check),
    "not.met" = with(sdar_report(linear)$table,
                     paste(unique(section[check %in% FALSE]), collapse = ", ")),
    "slope" = as.numeric(linear$sdar$finalSlope) / 1000,
    "offset.method" = as.numeric(default$yield.y.offset),
    "yield" = as.numeric(default$yield.y),
    "yield.wide" = as.numeric(wide$yield.y),
    "n" = as.numeric(default$exponent),
    "n.wide" = as.numeric(wide$exponent),
    "n.separate" = as.numeric(exponent$exponent),
    "n.whole" = as.numeric(whole$ramberg_osgood$exponent),
    "plastic" = 100 * plastic,
    "deviation" = if (is.na(default$exponent)) NA else deviation(fit_record()),
    "deviation.whole" = deviation(whole)
  )
}

files <- list.files(datafiles, pattern = "^[0-9]+\\.txt$", full.names = TRUE)
results <- do.call(rbind, lapply(files, evaluate))
```

Files 57, 61, and 63 contain the same synthetic curve without noise and
with two levels of noise. A single file is not sufficient to assess the
influence of noise. Hence, normally distributed noise of the same level
is added to file 57, with 100 repetitions each. This is also used to
test the smoothing provided by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md),
which is not part of ASTM E3076.

``` r

curve <- read_tenstand(file.path(datafiles, "57.txt"))
yield_points <- function(data, smooth) {
  linear <- sdar(data, strain, stress,
    verbose = FALSE, plot = FALSE, definition.data = "engineering", smooth = smooth
  )
  fit <- function(interval) {
    fit_ramberg_osgood(data, strain, stress,
      interval = interval, sdar.result = linear, verbose = FALSE, plot = FALSE,
      definition.data = "engineering"
    )$ramberg_osgood
  }
  default <- fit(c(0.8, 1.25))
  data.frame(
    "smooth" = as.character(smooth), "slope" = as.numeric(linear$sdar$finalSlope) / 1000,
    "offset.method" = as.numeric(default$yield.y.offset),
    "yield" = as.numeric(default$yield.y),
    "yield.wide" = as.numeric(fit(c(0.5, 2))$yield.y),
    "yield.widest" = as.numeric(fit(c(0.25, 4))$yield.y)
  )
}

set.seed(1)
noise <- do.call(rbind, lapply(c("61", "63"), function(file) {
  level <- sd(read_tenstand(file.path(datafiles, paste0(file, ".txt")))$stress - curve$stress)
  do.call(rbind, lapply(1:100, function(repetition) {
    data <- curve
    data$stress <- data$stress + rnorm(nrow(data), sd = level)
    cbind("file" = file, "level" = level, rbind(yield_points(data, 0), yield_points(data, "auto")))
  }))
}))
```

## Results

### Slope

The slope is within the agreed range for 14 of 15 files, see Table 1.
The largest deviation from the agreed range is 0.08%.

| File | Material | Agreed | sdarr | Issues of test data\* |
|:---|:---|---:|---:|:---|
| 01 | Nimonic 75, CRM 661 | 200.8 - 216.5 | 209.1 | none |
| 06 | Nimonic 75, CRM 661 | 182.7 - 195.8 | 186.9 | resolution |
| 10 | 13% Mn steel | 180.6 - 184.0 | 182.1 | none |
| 13 | S355 structural steel | 221.0 - 228.8 | 227.2 | none |
| 17 | 316L stainless steel | 189.8 - 202.3 | 191.0 | none |
| 22 | Tin coated packaging steel | 198.7 - 207.3 | 200.5 | resolution, fit range |
| 30 | Sheet steel DX56 | 195.0 - 207.4 | 195.2 | resolution, fit range |
| 38 | Aluminium sheet AA5182, hard | 68.1 - 69.3 | 69.2 | fit range |
| 42 | Aluminium sheet AA1050, soft | 68.7 - 72.0 | 71.6 | curvature, fit range |
| 46 | Aluminium sheet AA5182, soft | 68.7 - 70.0 | 70.1 | fit range |
| 50 | Sheet steel DX56 | 162.2 - 165.3 | 163.6 | resolution |
| 53 | Sheet steel ZStE | 198.7 - 208.9 | 204.1 | resolution |
| 57 | Synthetic, no noise | 207.5 - 208.0 | 207.5 | resolution |
| 61 | Synthetic, 0.5% noise | 201.6 - 211.5 | 206.4 | resolution, noise |
| 63 | Synthetic, 1% noise | 203.0 - 211.6 | 204.9 | resolution, noise, curvature |
|  \* Data quality metrics (resolution, noise) and fit quality metrics (curvature, fit range) of ASTM E3076-25 that are not fulfilled |  |  |  |  |

Table 1: Slope of the linear region (in GPa) {.table .table
.table-striped
style="margin-left: auto; margin-right: auto;border-bottom: 0;"}

The last column does not rate the result of the algorithm. It lists the
quality metrics of ASTM E3076 which are not fulfilled: the (digital)
resolution, the noise, the curvature, and the fit range, i.e. the length
of the linear region. They show whether a test record is suitable to
determine the slope according to this standard. 11 of 15 files do not
fulfill all of them, but the slope is within the agreed range for 10 of
these files nevertheless. Please note that the agreed ranges are wide,
as the results of the laboratories differed as well.

pySDAR gives the same slopes for all of the files, and the same files
fulfill all of the requirements. For files 61 and 63, pySDAR also
rejects the digital resolution of the stress, while
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) with
`edition = "2018"` accepts it. The edition of 2018 allows two
interpretations, see the [validation with the round robin data
sets](https://soylentorange.github.io/sdarr/articles/round_robin_validation.md).

### Yield Point

The results are given in Table 2. For the 10 files of real tensile
tests, the yield point deviates from the agreed range by up to 0.02%
using the offset method, 0.06% using Ramberg-Osgood fitting with the
default range, and 0.40% with the wider range.

| File | Material | Agreed | Offset method | Ramberg-Osgood | Ramberg-Osgood, wider range |
|:---|:---|---:|---:|---:|---:|
| 01 | Nimonic 75, CRM 661 | 309.6 - 310.1 | 309.8 | 309.9 | 310.6 |
| 06 | Nimonic 75, CRM 661 | 308.0 - 308.6 | 308.5 | 308.6 | 309.0 |
| 10 | 13% Mn steel | 337.1 - 337.2 | 337.2 | 337.3 | 337.7 |
| 17 | 316L stainless steel | 261.0 - 261.2 | 261.0 | 260.8 | 260.8 |
| 22 | Tin coated packaging steel | 562.5 - 564.6 | 562.4 | 562.2 | 561.6 |
| 30 | Sheet steel DX56 | 162.7 - 162.9 | 162.9 | 162.9 | 163.5 |
| 38 | Aluminium sheet AA5182, hard | 396.4 - 397.1 | 396.5 | 396.4 | 396.3 |
| 42 | Aluminium sheet AA1050, soft | 30.01 - 30.05 | 30.01 | 30.03 | 30.07 |
| 46 | Aluminium sheet AA5182, soft | 134.5 - 134.8 | 134.7 | 134.5 | 134.5 |
| 50 | Sheet steel DX56 | 163.9 - 164.0 | 163.9 | 163.9 | 164.2 |
| 57 | Synthetic, no noise | 434.3 | 434.3 | 434.3 | 434.6 |
| 61 | Synthetic, 0.5% noise | 438.1 - 441.6 | 443.4 | 434.7 | 434.9 |
| 63 | Synthetic, 1% noise | 446.5 - 448.2 | 447.6 | 438.0 | 434.1 |

Table 2: 0.2% proof strength (in MPa) {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The plot shows the deviation from the center of the agreed range, which
is marked by the gray bars. The agreed ranges of the real tensile tests
are narrow, and the differences between the methods are small as well.

![](tenstand_validation_files/figure-html/yield-plot-1.png)

### Influence of Noise on the Yield Point

Files 57, 61, and 63 are based on the same synthetic curve, so the yield
point should be the same: 434.3 MPa as given by file 57 without noise.
The agreed values for the files with noise are higher, i.e. they
describe the influence of the noise on the usual evaluation and not the
curve. The offset method uses the first intersection of the test record
with the shifted elastic line and gives similar values, as a single data
point is sufficient for an intersection. Ramberg-Osgood fitting uses all
points within a range and is less affected. The plot shows the deviation
from the value without noise.

![](tenstand_validation_files/figure-html/noise-plot-1.png)

Table 3 gives the results for 100 repetitions with artificial noise of
the same level as in files 61 and 63. An even wider range of 0.25 to 4
times the offset strain is included here.

| Method and range (relative to the offset strain) | Noise as in file 61 (in %) | Noise as in file 63 (in %) |
|:---|---:|---:|
| Offset method | 0.63 (2.80) | 1.33 (4.39) |
| Ramberg-Osgood, 0.8 - 1.25 (default) | 0.34 (0.83) | 0.71 (2.57) |
| Ramberg-Osgood, 0.5 - 2 | 0.22 (0.49) | 0.42 (1.29) |
| Ramberg-Osgood, 0.25 - 4 | 0.28 (0.67) | 0.37 (0.97) |

Table 3: Error of the yield point, root mean square (largest error)
{.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

- **Ramberg-Osgood fitting** reduces the error to about 54% of the error
  of the offset method for the default range, and to about 31% for the
  wider range of 0.5 to 2 times the offset strain.
- **The even wider range** has little further benefit. It also gives
  larger deviations for the real tensile tests, as a single exponent
  does not describe the curve anymore. So use the default range for test
  records with little noise, and `interval = c(0.5, 2)` for noisy test
  records.
- **Smoothing** (`smooth = "auto"`) has nearly no influence on the yield
  point: the error for the noise of file 63 is 0.69% instead of 0.71%
  for the default range. It is only used for finding the linear region
  and improves the slope: the mean deviation is -0.20% instead of
  -0.70%.

### Exponent

There are no agreed values for the exponent. Table 4 shows its
dependency on the range used for fitting, which is set by `interval` or
by `interval.exponent` for the exponent only. As the Ramberg-Osgood
equation is an approximation, the exponent of real materials may change
considerably with the range. Thus, state the range together with the
exponent.

| File | Material | Default range (0.8 - 1.25) | Wider range (0.5 - 2) | Exponent only (0.25 - 4) |
|:---|:---|---:|---:|---:|
| 01 | Nimonic 75, CRM 661 | 31.3 | 26.5 | 16.3 |
| 06 | Nimonic 75, CRM 661 | 29.9 | 26.7 | 19.0 |
| 10 | 13% Mn steel | 80.3 | 69.1 | 40.6 |
| 17 | 316L stainless steel | 9.4 | 9.8 | 10.2 |
| 22 | Tin coated packaging steel | 13.0 | 11.3 | 9.5 |
| 30 | Sheet steel DX56 | 20.4 | 15.5 | 13.8 |
| 38 | Aluminium sheet AA5182, hard | 27.5 | 26.0 | 24.0 |
| 42 | Aluminium sheet AA1050, soft | 5.2 | 5.3 | 5.5 |
| 46 | Aluminium sheet AA5182, soft | 78.0 | 199.2 | 189.8 |
| 50 | Sheet steel DX56 | 22.6 | 19.4 | 15.1 |
| 57 | Synthetic, no noise | 119.5 | 107.6 | 67.3 |
| 61 | Synthetic, 0.5% noise | n/a | 73.8 | 68.0 |
| 63 | Synthetic, 1% noise | 32.0 | 37.1 | 93.0 |

Table 4: Exponent n for different ranges of plastic strain (relative to
the offset strain) {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The exponent cannot be determined for file 61 using the default range,
as there are only a few points and the noise exceeds the hardening
within this range.
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
gives a warning in this case.

### Curve above the Yield Point

The Ramberg-Osgood fit is often used to extrapolate the curve, e.g. for
finite element analysis. Table 5 gives the largest deviation of the
stress from the test record between the yield point and the maximum. For
the 10 files of real tensile tests, it is 2.5% to 61.4% using the
default range and 2.1% to 27.8% using the exponent from the whole curve.
The deviation is only small when the plastic strain at the maximum is
small as well.

| File | Material | Plastic strain at maximum (in %) | n, default range | Deviation (in %) | n, whole curve | Deviation (in %) |
|:---|:---|---:|---:|---:|---:|---:|
| 01 | Nimonic 75, CRM 661 | 30.8 | 31.3 | 52.4 | 5.6 | 15.9 |
| 06 | Nimonic 75, CRM 661 | 31.4 | 29.9 | 52.0 | 5.6 | 15.2 |
| 10 | 13% Mn steel | 49.8 | 80.3 | 61.4 | 6.4 | 27.8 |
| 17 | 316L stainless steel | 38.3 | 9.4 | 21.8 | 6.6 | 9.1 |
| 22 | Tin coated packaging steel | 0.6 | 13.0 | 2.5 | 13.7 | 2.1 |
| 30 | Sheet steel DX56 | 22.4 | 20.4 | 32.3 | 7.3 | 4.8 |
| 38 | Aluminium sheet AA5182, hard | 4.3 | 27.5 | 7.3 | 56.2 | 3.6 |
| 42 | Aluminium sheet AA1050, soft | 28.6 | 5.2 | 20.2 | 4.4 | 12.2 |
| 46 | Aluminium sheet AA5182, soft | 20.5 | 78.0 | 49.8 | 6.2 | 18.6 |
| 50 | Sheet steel DX56 | 23.9 | 22.6 | 33.7 | 7.4 | 5.1 |
| 57 | Synthetic, no noise | 39.6 | 119.5 | 38.5 | 10.6 | 15.9 |
| 61 | Synthetic, 0.5% noise | 39.2 | n/a | n/a | 10.6 | 18.6 |
| 63 | Synthetic, 1% noise | 37.3 | 32.0 | 32.1 | 10.9 | 20.7 |

Table 5: Largest deviation of the fitted curve from the test record
{.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

A single exponent does not describe the whole curve for most of these
materials. Use the Ramberg-Osgood fit with the default range for the
yield point and for small plastic strains. When larger plastic strains
are of interest, compare the fitted curve with the test record or use
the test record itself. The vignette on [material parameters for finite
element
analysis](https://soylentorange.github.io/sdarr/articles/material_parameters.md)
shows how to combine both.

## Conclusion

- **Slope:** the slope of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) is
  within the agreed range for 14 of 15 files. The largest deviation from
  this range is 0.08%. Only 4 files fulfill all of the requirements of
  ASTM E3076-25 on the test data, so always consider the quality
  metrics. The slopes are identical to the slopes of pySDAR for all of
  the files.
- **Yield point:** the offset method and Ramberg-Osgood fitting give
  similar results for the real tensile tests: they deviate from the
  agreed range by up to 0.02% and 0.06%, respectively. For noisy data,
  Ramberg-Osgood fitting is more accurate: the error is 0.4% with the
  wider range and 0.7% with the default range, compared to 1.3% for the
  offset method (root mean square for the noise of file 63).
- **Exponent:** the exponent depends on the range of plastic strain used
  for fitting. It is only comparable when the same range is used.
- **Curve above the yield point:** a single exponent describes the
  vicinity of the yield point, but not the whole curve. The deviation is
  61.4% in the worst case when the curve is extrapolated up to the
  maximum stress.

## References

1.  Lord, J., Loveday, M., Rides, M., & McEnteggart, I. (2005). TENSTAND
    WP2 Final Report: Digital Tensile Software Evaluation. NPL Report
    DEPC MPE 015, National Physical Laboratory, Teddington.
    [npl.co.uk](https://www.npl.co.uk/products-services/advanced-materials/tensile-testing)
2.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-25). (2025). [doi:
    10.1520/E3076-25](https://doi.org/10.1520/E3076-25)
3.  Standard Practice for Determination of the Slope in the Linear
    Region of a Test Record (ASTM E3076-18). (2018). [doi:
    10.1520/E3076-18](https://doi.org/10.1520/E3076-18)
