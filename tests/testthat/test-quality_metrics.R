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
  expect_no_error(check_data_quality.resolution(record((0:64) / 64), warn = FALSE))
})
