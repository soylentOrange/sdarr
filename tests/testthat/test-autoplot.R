test_that("autoplot() provides all plots of the results", {
  skip_if_not_installed("ggplot2")
  data <- synthesize_ramberg_osgood(
    slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.03, enob.y = 11
  )
  types <- c("final.fit", "residuals", "otr", "tangency", "normalized", "hist.x", "hist.y")
  results <- list(
    quiet(sdar(data, strain, stress, plot = FALSE)),
    quiet(sdar_downsample(data, strain, stress, plot = FALSE))
  )
  for (result in results) {
    for (type in types) {
      # building finds errors within the layers
      expect_no_warning(built <- ggplot2::ggplot_build(ggplot2::autoplot(result, type)))
      expect_gt(nrow(built$data[[1]]), 0)
    }
  }
  expect_error(ggplot2::autoplot(results[[1]], "regression"), "type must be one of")
  expect_error(ggplot2::autoplot(results[[1]], "nonsense"), "type must be one of")
  expect_error(ggplot2::autoplot(results[[1]], types), "type must be one of")
})

test_that("autoplot() shows the Ramberg-Osgood fit and the plots of the SDAR algorithm", {
  skip_if_not_installed("ggplot2")
  data <- synthesize_ramberg_osgood(
    slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.03
  )
  result <- fit_ramberg_osgood(data, strain, stress, verbose = FALSE, plot = FALSE)

  for (type in c("final.fit", "regression", "residuals", "otr", "tangency", "normalized", "hist.x", "hist.y")) {
    expect_no_warning(ggplot2::ggplot_build(ggplot2::autoplot(result, type)))
  }
  # the yield point is part of the plot
  layers <- ggplot2::ggplot_build(ggplot2::autoplot(result))$data
  yield <- layers[[length(layers)]]
  expect_equal(yield$y, as.numeric(result$ramberg_osgood$yield.y))
  expect_equal(yield$x, as.numeric(result$fun(yield$y)))
  expect_identical(
    ggplot2::autoplot(result)$labels$title, "Ramberg-Osgood Fit and Yield Point"
  )
  expect_identical(
    ggplot2::autoplot(result$sdar)$labels$title, "Final Fit for the Un-Normalized Test Record"
  )
})

test_that("the histograms of autoplot() contain all points", {
  skip_if_not_installed("ggplot2")
  data <- synthesize_ramberg_osgood(
    slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.03, enob.y = 10
  )
  # the resolution is too low for passing all checks
  result <- suppressWarnings(sdar(data, strain, stress, verbose = FALSE, plot = FALSE))
  expected <- length(rlang::fn_env(result$plots$hist.y)$ddy.scaled)
  expect_equal(sum(ggplot2::autoplot(result, "hist.y")$data$count), expected)
})

test_that("autoplot() handles results without an exponent", {
  skip_if_not_installed("ggplot2")
  data <- synthesize_ramberg_osgood(
    slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.03
  )
  fit <- function(...) {
    suppressWarnings(fit_ramberg_osgood(data, strain, stress, verbose = FALSE, plot = FALSE, ...))
  }
  # yield point only
  result <- fit(interval.exponent = c(100, 200))
  for (type in c("final.fit", "regression")) {
    expect_no_warning(built <- ggplot2::ggplot_build(ggplot2::autoplot(result, type)))
    expect_equal(built$data[[length(built$data)]]$x[1], if (type == "regression") 0 else 160 / 69000 + 0.002, tolerance = 0.01)
  }
  # offset method only
  result <- fit(interval = c(1, 1.0001))
  expect_no_warning(ggplot2::ggplot_build(ggplot2::autoplot(result)))
  expect_error(ggplot2::autoplot(result, "regression"), "does not contain")
})

test_that("autoplot() keeps the order of the test record", {
  skip_if_not_installed("ggplot2")
  data <- synthesize_test_data(
    slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08, enob.x = 12
  )
  data <- data.frame("strain" = as.numeric(data$strain), "stress" = as.numeric(data$stress))
  # drop of the stress with a slightly decreasing strain
  drop <- which(data$strain > 0.05)[1]
  data$strain[drop] <- data$strain[drop - 1] - 1e-4
  data$stress[drop] <- 100
  result <- sdar(data, strain, stress, verbose = FALSE, plot = FALSE)
  shown <- ggplot2::ggplot_build(ggplot2::autoplot(result, "otr"))$data[[1]]
  expect_equal(shown$x, data$strain)
  expect_equal(shown$y, data$stress)
})
