# test record with a lower slope up to a given stress, e.g. due to seating
seating <- function(end = 50, slope = 40000, seed = 1) {
  set.seed(seed)
  stress <- seq(0, 215, length.out = 1e5)
  strain <- stress / 69000 + 0.002 * (stress / 160)^12.35 +
    (1 / slope - 1 / 69000) * pmin(stress, end)
  data <- data.frame(strain = seq(0, 0.012, length.out = 1500))
  data$stress <- stats::approx(strain, stress, data$strain)$y + stats::rnorm(1500, 0, 0.1)
  data
}

test_that("a toe region within the fit range gives a warning, y.min solves the problem", {
  data <- seating()
  for (algorithm in list(sdar, sdar_downsample)) {
    messages <- testthat::capture_warnings(
      result <- algorithm(data, strain, stress, verbose = FALSE, plot = FALSE)
    )
    expect_match(messages, "affected by a toe region.*y.min", all = FALSE)
    expect_true(result$settings$toe)
    expect_lt(as.numeric(result$sdar$finalSlope), 45000)
    expect_match(format(sdar_report(result)), "affected by a toe region", all = FALSE)

    messages <- testthat::capture_warnings(
      result <- algorithm(data, strain, stress, verbose = FALSE, plot = FALSE, y.min = 55)
    )
    expect_false(any(grepl("toe region", messages)))
    expect_false(result$settings$toe)
    expect_equal(as.numeric(result$sdar$finalSlope), 69000, tolerance = 0.01)
    expect_gte(as.numeric(result$sdar$y.lowerBound), 54)
  }
})

test_that("test records without a toe region do not give a warning", {
  for (seed in 1:5) {
    result <- quiet(sdar(aluminium(enob.y_noise = 6, seed = seed), strain, stress, plot = FALSE))
    expect_false(result$settings$toe)
  }
  # toe region below the fit range
  result <- quiet(sdar(seating(20), strain, stress, plot = FALSE))
  expect_false(result$settings$toe)
})

test_that("quality metrics refer to the complete test record", {
  data <- seating()
  limited <- quiet(sdar(data, strain, stress, plot = FALSE, y.min = 55))
  data.above <- data[which(data$stress >= 55)[1]:nrow(data), ]
  removed <- quiet(sdar(data.above, strain, stress, plot = FALSE))

  # same fit
  columns <- c("finalSlope", "trueIntercept", "y.lowerBound", "y.upperBound", "Num.Obs.fit")
  expect_equal(unlabel(limited$sdar)[columns], unlabel(removed$sdar)[columns])
  # but the fit range is related to the range from the first point
  range <- function(result) result$Fit_Quality_Metrics$Fit_range$relative_fit_range
  expect_gt(range(limited), 1.3 * range(removed))
  expect_gt(limited$sdar$Num.Obs.normalized, removed$sdar$Num.Obs.normalized)

  y <- as.numeric(limited$sdar$y.upperBound) - as.numeric(limited$sdar$y.lowerBound)
  tangent <- environment(limited$plots$tangency)$y.tangent
  expect_equal(range(limited), 0.4 / (y / (tangent - data$stress[1])), tolerance = 1e-6)
})

test_that("limits without an effect do not change the result", {
  data <- aluminium(enob.x = 12)
  expected <- summarized(sdar(data, strain, stress, plot = FALSE))
  result <- sdar(data, strain, stress, plot = FALSE, y.min = -10, y.max = 1000)
  expect_equal(summarized(result), expected)
})

test_that("limits are reported and used by fit_ramberg_osgood()", {
  data <- seating()
  attr(data$stress, "label") <- "MPa"
  expect_message(
    suppressWarnings(sdar(data, strain, stress, plot = FALSE, y.min = 55)),
    "above 55 MPa.*not part of ASTM"
  )
  result <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE, y.min = 55, y.max = 190))
  expect_equal(result$sdar$settings$y.min, 55)
  expect_equal(result$sdar$settings$y.max, 190)
  expect_equal(as.numeric(result$ramberg_osgood$yield.y), 160, tolerance = 0.01)
  report <- paste(sdar_report(result)$remarks, collapse = " ")
  expect_match(report, "searched above 55 MPa and below 190 MPa only", fixed = TRUE)

  expect_equal(environment(result$sdar$plots$final.fit)$y.limits, c("y.min" = 55, "y.max" = 190))
  skip_if_not_installed("ggplot2")
  expect_s3_class(ggplot2::autoplot(result$sdar), "ggplot")
})

test_that("limits refer to the converted values", {
  data <- seating()
  converted <- engineering_to_true(data$strain, data$stress)
  expected <- quiet(sdar(converted, strain, stress, plot = FALSE, y.min = 55))
  result <- quiet(sdar(data, strain, stress,
    plot = FALSE, y.min = 55, definition.data = "engineering", definition.fit = "true"
  ))
  columns <- c("finalSlope", "y.lowerBound", "y.upperBound")
  expect_equal(unlabel(result$sdar)[columns], unlabel(expected$sdar)[columns])
})

test_that("limits are checked", {
  data <- aluminium()
  run <- function(...) quiet(sdar(data, strain, stress, plot = FALSE, ...))
  expect_error(run(y.min = "a"), "y.min must be a single number")
  expect_error(run(y.max = c(1, 2)), "y.max must be a single number")
  expect_error(run(y.min = 100, y.max = 50), "lower than y.max")
  expect_error(run(y.min = 1000), "maximum of y")
  expect_error(run(y.max = -1000), "first value")
  expect_error(run(y.min = 50, y.max = 50.001), "unfit|only")
})
