# Validation with the TENSTAND Datafiles

The EU-funded project TENSTAND provides test records of tensile tests
for the validation of software \[[1](#references)\]. The *Premium
Quality ASCII Datafiles* cover steels, a nickel alloy, aluminum alloys,
and a synthetic curve with different levels of noise. Several
laboratories agreed on the values of Young’s modulus and proof strength
for these files. The values were determined without smoothing and are
mostly given as a range.

The datafiles are available for download from the [National Physical
Laboratory
(NPL)](https://www.npl.co.uk/products-services/advanced-materials/tensile-testing).
As no license is stated, they are not part of this package and this
article shows the results only.

## Reading the Datafiles

A datafile consists of a header with name, value, and unit, followed by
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

## Evaluation

The slope is determined by
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md). The
yield point (0.2% proof strength) is determined by
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
using

- the default range of plastic strain (`interval = c(0.8, 1.25)`,
  i.e. 0.16% to 0.25%),
- a wider range (`interval = c(0.5, 2)`, i.e. 0.1% to 0.4%), and
- the default range for the yield point and a wide range for the
  exponent only (`interval.exponent = c(0.25, 4)`, i.e. 0.05% to 0.8%).

The yield point by the conventional offset method is given for
comparison. The slopes are also compared to
[pySDAR](https://sourceforge.net/projects/pysdar/) (version 2.0.2), an
implementation by the Naval Nuclear Laboratory according to ASTM
E3076-18 \[[3](#references)\]. Files 13 and 53 show an upper and lower
yield point. As there is no agreed proof strength, only the slope is
compared.

``` r

evaluate <- function(file) {
  data <- read_tenstand(file)
  linear <- sdar(data, strain, stress,
    verbose = FALSE, plot = FALSE, definition.data = "engineering"
  )
  fit <- function(...) {
    fit_ramberg_osgood(data, strain, stress, ...,
      sdar.result = linear, verbose = FALSE, plot = FALSE,
      definition.data = "engineering"
    )$ramberg_osgood
  }
  default <- fit()
  wide <- fit(interval = c(0.5, 2))
  exponent <- fit(interval.exponent = c(0.25, 4))

  data.frame(
    "file" = sub(".txt", "", basename(file)),
    "passed" = as.logical(linear$sdar$passed.check),
    "slope" = as.numeric(linear$sdar$finalSlope) / 1000,
    "offset.method" = as.numeric(default$yield.y.offset),
    "yield" = as.numeric(default$yield.y),
    "yield.wide" = as.numeric(wide$yield.y),
    "n" = as.numeric(default$exponent),
    "n.wide" = as.numeric(wide$exponent),
    "n.separate" = as.numeric(exponent$exponent)
  )
}

files <- list.files(datafiles, pattern = "^[0-9]+\\.txt$", full.names = TRUE)
results <- do.call(rbind, lapply(files, evaluate))
```

## Results

### Slope

The slope is within the agreed range for 14 of 15 files, see table 1.
The largest deviation from the agreed range is 0.08%.

| File | Material | Agreed (in GPa) | pySDAR (in GPa) | sdarr (in GPa) | Quality checks |
|:---|:---|---:|---:|---:|:---|
| 01 | Nimonic 75, CRM 661 | 200.8 - 216.5 | 209.1 | 209.1 | passed |
| 06 | Nimonic 75, CRM 661 | 182.7 - 195.8 | 186.9 | 186.9 | failed |
| 10 | 13% Mn steel | 180.6 - 184.0 | 182.1 | 182.1 | passed |
| 13 | S355 structural steel | 221.0 - 228.8 | 227.2 | 227.2 | passed |
| 17 | 316L stainless steel | 189.8 - 202.3 | 191.0 | 191.0 | passed |
| 22 | Tin coated packaging steel | 198.7 - 207.3 | 200.5 | 200.5 | failed |
| 30 | Sheet steel DX56 | 195.0 - 207.4 | 195.2 | 195.2 | failed |
| 38 | Aluminum sheet AA5182, hard | 68.1 - 69.3 | 69.2 | 69.2 | failed |
| 42 | Aluminum sheet AA1050, soft | 68.7 - 72.0 | 71.6 | 71.6 | failed |
| 46 | Aluminum sheet AA5182, soft | 68.7 - 70.0 | 70.1 | 70.1 | failed |
| 50 | Sheet steel DX56 | 162.2 - 165.3 | 163.6 | 163.6 | failed |
| 53 | Sheet steel ZStE | 198.7 - 208.9 | 204.1 | 204.1 | failed |
| 57 | Synthetic, no noise | 207.5 - 208.0 | 207.5 | 207.5 | failed |
| 61 | Synthetic, 0.5% noise | 201.6 - 211.5 | 206.4 | 206.4 | failed |
| 63 | Synthetic, 1% noise | 203.0 - 211.6 | 204.9 | 204.9 | failed |

Table 1: Slope of the linear region {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

The quality checks of ASTM E3076-25 fail for 11 of 15 files, i.e. the
test records do not fulfill the requirements of this standard for the
determination of the slope. The agreed ranges are wide, as the results
of the laboratories differed as well.

The slopes of
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) and
pySDAR are identical for all of the files, and the same files pass all
of the quality checks. For files 61 and 63, pySDAR also rejects the
digital resolution of the stress, while
[`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) with
`edition = "2018"` accepts it. The edition of 2018 allows two
interpretations, see the [validation with the round robin data
sets](https://soylentorange.github.io/sdarr/articles/round_robin_validation.md).

### Yield Point

The results are given in table 2. For the 10 files of real tensile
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
| 38 | Aluminum sheet AA5182, hard | 396.4 - 397.1 | 396.5 | 396.4 | 396.3 |
| 42 | Aluminum sheet AA1050, soft | 30.01 - 30.05 | 30.01 | 30.03 | 30.07 |
| 46 | Aluminum sheet AA5182, soft | 134.5 - 134.8 | 134.7 | 134.5 | 134.5 |
| 50 | Sheet steel DX56 | 163.9 - 164.0 | 163.9 | 163.9 | 164.2 |
| 57 | Synthetic, no noise | 434.3 | 434.3 | 434.3 | 434.6 |
| 61 | Synthetic, 0.5% noise | 438.1 - 441.6 | 443.4 | 434.7 | 434.9 |
| 63 | Synthetic, 1% noise | 446.5 - 448.2 | 447.6 | 438.0 | 434.1 |

Table 2: 0.2% proof strength (in MPa) {.table .table .table-striped
style="margin-left: auto; margin-right: auto;"}

Files 57, 61, and 63 are based on the same synthetic curve with an
agreed value of 434.3 MPa. The agreed values for the files with noise
are higher. The offset method, i.e. the first intersection of the test
record with the shifted elastic line, gives similar values: a single
data point above the curve is sufficient for an intersection. Hence, the
value of the curve without noise is used for comparison in the plot
below. Ramberg-Osgood fitting uses all points within a range and is less
affected by noise.

> **Sidenote:** There is only one datafile for each level of noise, so
> the deviations for files 61 and 63 are examples and not an estimate of
> the accuracy to be expected.

### Exponent

There are no agreed values for the exponent. Table 3 shows its
dependency on the range used for fitting. As the Ramberg-Osgood equation
is an approximation, the exponent of real materials may change
considerably with the range. Thus, state the range together with the
exponent.

| File | Material | interval = c(0.8, 1.25) | interval = c(0.5, 2) | interval.exponent = c(0.25, 4) |
|:---|:---|---:|---:|---:|
| 01 | Nimonic 75, CRM 661 | 31.3 | 26.5 | 16.3 |
| 06 | Nimonic 75, CRM 661 | 29.9 | 26.7 | 19.0 |
| 10 | 13% Mn steel | 80.3 | 69.1 | 40.6 |
| 17 | 316L stainless steel | 9.4 | 9.8 | 10.2 |
| 22 | Tin coated packaging steel | 13.0 | 11.3 | 9.5 |
| 30 | Sheet steel DX56 | 20.4 | 15.5 | 13.8 |
| 38 | Aluminum sheet AA5182, hard | 27.5 | 26.0 | 24.0 |
| 42 | Aluminum sheet AA1050, soft | 5.2 | 5.3 | 5.5 |
| 46 | Aluminum sheet AA5182, soft | 78.0 | 199.2 | 189.8 |
| 50 | Sheet steel DX56 | 22.6 | 19.4 | 15.1 |
| 57 | Synthetic, no noise | 119.5 | 107.6 | 67.3 |
| 61 | Synthetic, 0.5% noise | n/a | 73.8 | 68.0 |
| 63 | Synthetic, 1% noise | 32.0 | 37.1 | 93.0 |

Table 3: Exponent n for different ranges of plastic strain {.table
.table .table-striped style="margin-left: auto; margin-right: auto;"}

The exponent can not be determined for file 61 using the default range,
as there are only a few points and the noise exceeds the hardening
within this range.
[`fit_ramberg_osgood()`](https://soylentorange.github.io/sdarr/reference/fit_ramberg_osgood.md)
gives a warning in this case.

## Conclusion

- **Slope:** the slope of
  [`sdar()`](https://soylentorange.github.io/sdarr/reference/sdar.md) is
  within the agreed range for 14 of 15 files. The largest deviation from
  this range is 0.08%. However, only 4 files pass all of the quality
  checks of ASTM E3076-25. The other test records do not fulfill the
  requirements of the standard, so always consider the quality checks.
  The slopes are identical to the slopes of pySDAR for all of the files.
- **Yield point:** the offset method and Ramberg-Osgood fitting give
  similar results for the real tensile tests: they deviate from the
  agreed range by up to 0.02% and 0.06%, respectively. For noisy data,
  Ramberg-Osgood fitting is more accurate: it deviates by up to 0.85%
  from the value of the synthetic curve without noise, compared to 3.06%
  for the offset method.
- **Exponent:** the exponent depends on the range of plastic strain used
  for fitting. It is only comparable, when the same range is used.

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
