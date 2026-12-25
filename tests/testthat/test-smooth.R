test_that("points on a line are not altered by smoothing", {
  # irregular spacing of points
  set.seed(1)
  x <- cumsum(runif(100))
  record <- data.frame(x.data = x, y.data = 3 * x + 2, otr.idx = 1:100)
  smoothed <- smooth_record(record, 15)
  expect_equal(smoothed$y.data, 3 * smoothed$x.data + 2)
  expect_equal(smoothed$otr.idx, record$otr.idx)
  # first and last point are kept
  expect_equal(smoothed[c(1, 100), ], record[c(1, 100), ])
})

test_that("moving average is correct", {
  record <- data.frame(x.data = 1:9, y.data = c(1, 5, 2, 8, 3, 9, 4, 7, 6), otr.idx = 1:9)
  smoothed <- smooth_record(record, 5)$y.data
  expect_equal(smoothed[3:7], as.numeric(stats::filter(record$y.data, rep(1 / 5, 5)))[3:7])
  expect_equal(smoothed[2], mean(record$y.data[1:3]))
  expect_equal(smooth_record(record, 1), record)
})

test_that("smoothing is off by default and reported", {
  data <- aluminium(enob.y_noise = 3)
  default <- summarized(sdar(data, strain, stress, plot = FALSE))
  expect_equal(default$smooth, 0)
  expect_equal(summarized(sdar(data, strain, stress, plot = FALSE, smooth = 0)), default)
  expect_message(
    suppressWarnings(sdar(data, strain, stress, plot = FALSE, smooth = 5)),
    "not part of ASTM"
  )
})

test_that("final fit and quality metrics use the original data", {
  data <- aluminium(enob.x = 14, enob.y_noise = 6)
  for (algorithm in list(sdar, sdar_downsample)) {
    result <- quiet(algorithm(data, strain, stress, plot = FALSE, smooth = 15))
    summary <- unlabel(result$sdar)
    expect_equal(summary$smooth, 15)

    strain <- as.numeric(data$strain)
    stress <- as.numeric(data$stress)
    used <- strain >= summary$x.lowerBound & strain <= summary$x.upperBound
    fit <- lm(stress[used] ~ strain[used])
    expect_equal(summary$finalSlope, coef(fit)[[2]], tolerance = 1e-8)
    expect_equal(summary$finalSlope.conf.low, confint(fit)[2, 1], tolerance = 1e-8)

    # noise is still detected
    expect_gt(result$Data_Quality_Metrics$Noise$y$Relative_noise, 1)
    expect_false(summary$passed.check.data)
  }
})

test_that("smoothing improves the slope for noisy data", {
  deviation <- sapply(1:10, function(seed) {
    data <- aluminium(enob.x = 14, enob.y_noise = 6, seed = seed)
    sapply(c(0, 15), function(smooth) {
      summarized(sdar(data, strain, stress, plot = FALSE, smooth = smooth))$finalSlope / 69000 - 1
    })
  })
  rmse <- sqrt(rowMeans(deviation^2))
  expect_lt(rmse[2], 0.8 * rmse[1])
})

test_that("number of points is selected automatically", {
  for (enob in c(13, 15)) {
    data <- aluminium(enob.x = enob, enob.y_noise = 4)
    samples <- nrow(normalize(data)$data.normalized)
    result <- summarized(sdar(data, strain, stress, plot = FALSE, smooth = "auto"))
    expect_equal(result$smooth %% 2, 1)
    expect_lt(abs(result$smooth - 0.025 * samples), 2)
  }
  # no smoothing for short search ranges
  expect_equal(summarized(sdar(aluminium(enob.x = 11), strain, stress,
    plot = FALSE, smooth = "auto"))$smooth, 0)
  data <- aluminium(enob.x = 14)
  prepared <- data.frame(x.data = as.numeric(data$strain), y.data = as.numeric(data$stress))
  expect_warning(check_smooth(31, prepared), "exceeds 5 %")
  expect_no_warning(check_smooth(9, prepared))
})

test_that("smooth is checked", {
  data <- aluminium()
  for (smooth in list(4, -1, 2.5, NA, "a", c(3, 5))) {
    expect_error(quiet(sdar(data, strain, stress, plot = FALSE, smooth = smooth)), "smooth")
  }
  expect_error(quiet(sdar(data, strain, stress, plot = FALSE, smooth = 99999)), "exceeds")
  expect_warning(
    suppressMessages(sdar_lazy(data, strain, stress, plot = FALSE, smooth = 5)), "smooth"
  )
})
