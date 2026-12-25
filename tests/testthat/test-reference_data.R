# expected values are given in chapter 6 of ASTM E3076-18 and in table 1 of
# NIST TN 2050
expect_reference <- function(result) {
  result$sdar <- unlabel(result$sdar)
  expect_equal(result$sdar$Num.Obs.normalized, 220)
  expect_equal(result$sdar$Num.Obs.fit, 97)
  expect_equal(round(result$sdar$finalSlope, 1), 328.1)
  expect_equal(round(result$sdar$trueIntercept, 5), -0.03761)
  expect_equal(round(result$sdar$y.lowerBound, 3), 5.457)
  expect_equal(round(result$sdar$y.upperBound, 2), 14.36)
  expect_equal(round(result$Data_Quality_Metrics$Noise$x$Relative_noise, 3), 0.325)
  expect_equal(round(result$Data_Quality_Metrics$Noise$y$Relative_noise, 3), 0.144)
  resolution <- result$Data_Quality_Metrics$digitalResolution
  expect_equal(resolution$x$Relative_resolution, 2 / 3)
  expect_equal(resolution$y$Relative_resolution, 1 / 3)
  expect_equal(round(resolution$x$Percent_in_zeroth_bin, 1), 6.4)
  expect_equal(round(resolution$y$Percent_in_zeroth_bin, 1), 90.8)
  curvature <- result$Fit_Quality_Metrics$Curvature
  expect_equal(round(curvature$first_quartile$relative_residual_slope, 3), 0.366)
  expect_equal(round(curvature$fourth_quartile$relative_residual_slope, 3), 0.205)
  expect_equal(curvature$first_quartile$Number_of_points, 25)
  expect_equal(round(result$Fit_Quality_Metrics$Fit_range$relative_fit_range, 4), 0.9256)
  expect_true(result$sdar$passed.check)
}

test_that("sdar() reproduces the Reference Data Set", {
  data <- reference_data()
  expect_no_warning(result <- suppressMessages(sdar(data, extensometer, force, plot = FALSE)))
  expect_reference(result)
})

test_that("sdar_downsample() reproduces the Reference Data Set", {
  data <- reference_data()
  # with a grid coarser than the search range, i.e. not falling back
  for (n.grid in c(50, 100, 200)) {
    expect_reference(quiet(sdar_downsample(data, extensometer, force,
      plot = FALSE, n.grid = n.grid
    )))
  }
})

test_that("sdar_lazy() is close to the Reference Data Set", {
  data <- reference_data()
  set.seed(50041180)
  result <- quiet(sdar_lazy(data, extensometer, force,
    plot = FALSE, enforce_subsampling = TRUE
  ))
  expect_equal(unlabel(result$sdar)$finalSlope, 328.1, tolerance = 0.01)
})

test_that("smoothing hardly affects the low-noise Reference Data Set", {
  data <- reference_data()
  result <- summarized(sdar(data, extensometer, force, plot = FALSE, smooth = 5))
  expect_equal(result$finalSlope, 328.1, tolerance = 0.01)
})

test_that("report matches the example in appendix X1 of ASTM E3076-18", {
  data <- reference_data()
  result <- quiet(sdar(data, extensometer, force, plot = FALSE))
  report <- sdar_report(result, specimen = "File 01")$table
  text <- setNames(report$text, report$parameter)
  expected <- c(
    "Relative x-resolution" = "0.67", "% at this resolution (x)" = "15.6",
    "% in zeroth bin (x)" = "6.4", "Relative y-resolution" = "0.33",
    "% at this resolution (y)" = "4.6", "% in zeroth bin (y)" = "90.8",
    "Relative x-noise" = "0.325", "Relative y-noise" = "0.144",
    "1st Quartile relative residual slope" = "0.366", "1st Quartile number of points" = "25",
    "4th Quartile relative residual slope" = "0.205", "4th Quartile number of points" = "25",
    "Relative fit range" = "0.926"
  )
  expect_equal(text[names(expected)], expected)
  expect_true(all(report$check, na.rm = TRUE))
})
