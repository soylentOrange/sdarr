record <- function(x, y = seq(0, 1, length.out = length(x))) {
  data.frame(x.normalized = x, y.normalized = y, otr.idx = seq_along(x))
}

test_that("noise is the standard deviation of the increments", {
  set.seed(1)
  x <- seq(0, 1, length.out = 200) + rnorm(200, 0, 0.002)
  noise <- check_data_quality.noise(record(x), warn = FALSE)
  expect_equal(noise$x$Relative_noise, sd(diff(x)) / 0.005)
  expect_warning(check_data_quality.noise(record(x * 5)), "noise for x-values")
})

test_that("many points in the zeroth bin fail for z > 3 (6.5.6)", {
  # 60 % of the second differences are zero, others are spread over many bins
  delta <- 2^-12
  steps <- c(rep(5, 200), rep(c(5, 14, 27, 9, 40, 21, 33), length.out = 100))
  x <- cumsum(c(0, steps)) * delta
  resolution <- check_data_quality.resolution(record(x), warn = FALSE)$x
  expect_gt(resolution$Relative_resolution, 1)
  expect_lt(resolution$Percent_at_this_resolution, 25)
  expect_gt(resolution$Percent_in_zeroth_bin, 25)
  expect_false(resolution$passed.check)
})

test_that("zeroth bin is not considered for z <= 3 (6.5.6)", {
  # as for the y-values of the example in ASTM E3076-18
  delta <- 2^-12
  x <- cumsum(c(0, rep(5, 180), rep(c(5, 6), 10))) * delta
  resolution <- check_data_quality.resolution(record(x), warn = FALSE)$x
  expect_equal(resolution$Relative_resolution, 1 / 3)
  expect_gt(resolution$Percent_in_zeroth_bin, 25)
  expect_true(resolution$passed.check)
})

test_that("perfectly equidistant data does not fail", {
  for (edition in c("2018", "2025")) {
    resolution <- check_data_quality.resolution(record((0:64) / 64), warn = FALSE, edition = edition)
    expect_true(resolution$passed.check)
  }
  expect_equal(resolution$x$Resolution_in_bits, 12)
})

test_that("resolution in bits is found for quantized data (edition 2025)", {
  set.seed(1)
  x <- cumsum(runif(500, 0.5, 1.5))
  x <- x / x[500]
  for (bits in c(6, 8, 10, 11, 12, 14)) {
    quantized <- record(round(x * 2^bits) / 2^bits)
    resolution <- check_data_quality.resolution(quantized, warn = FALSE, edition = "2025")$x
    # limited to 12 bits
    expect_equal(resolution$Resolution_in_bits, min(bits, 12))
    expect_equal(resolution$Relative_resolution, 11 / min(bits, 12))
    expect_equal(resolution$passed.check, bits >= 11)
  }
})

test_that("resolution is derived from the distance of non-empty bins (edition 2025)", {
  evaluate <- function(filled) {
    counts <- numeric(max(filled) + 1)
    counts[filled + 1] <- 1
    evaluate_resolution(counts, length(filled), "2025")
  }
  expect_equal(evaluate(c(0, 4, 8, 12, 13))$Distance_of_bins, 4)
  # the smallest distance is used, when several are equally frequent
  expect_equal(evaluate(c(0, 2, 4, 9, 14))$Distance_of_bins, 2)
  # not even a single bit
  expect_equal(evaluate(c(0, 5000))$Relative_resolution, Inf)
  expect_false(evaluate(c(0, 5000))$passed.check)
})

test_that("plot of the residuals shows the regressions used for the check", {
  result <- quiet(sdar(aluminium(enob.x = 13, enob.y_noise = 3), strain, stress, plot = FALSE))
  env <- rlang::fn_env(result$plots$residuals)
  for (quartile in c("first", "fourth")) {
    limit <- if (quartile == "first") env$x.end.first_quartile else env$x.start.fourth_quartile
    data <- env$plot.data
    data <- data[if (quartile == "first") data$x.normalized <= limit else data$x.normalized >= limit, ]
    x <- env$data.trend[[paste0("x.", quartile)]]
    expect_equal(
      env$data.trend[[paste0("y.", quartile)]],
      unname(predict(lm(y.residual ~ x.normalized, data), data.frame(x.normalized = x)))
    )
  }
})
