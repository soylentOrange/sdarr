lazy <- function(data, ..., seed = 1) {
  set.seed(seed)
  summarized(sdar_lazy(data, strain, stress, plot = FALSE, ...))
}

test_that("results are reproducible and close to the standard algorithm", {
  data <- aluminium(enob.x = 14, enob.y_noise = 1)
  result <- lazy(data, enforce_subsampling = TRUE)
  expect_equal(result$method, "SDAR with random sub-sampling")
  expect_identical(lazy(data, enforce_subsampling = TRUE), result)
  expect_equal(result$finalSlope, 69000, tolerance = 5e-3)
})

test_that("confidence intervals refer to the reported coefficients", {
  result <- lazy(aluminium(enob.y_noise = 2), enforce_subsampling = TRUE)
  slope <- result$finalSlope.conf.high - result$finalSlope.conf.low
  intercept <- result$trueIntercept.conf.high - result$trueIntercept.conf.low
  expect_false(isTRUE(all.equal(slope, intercept)))
  expect_equal((result$finalSlope.conf.high + result$finalSlope.conf.low) / 2, result$finalSlope)
  expect_equal(
    (result$trueIntercept.conf.high + result$trueIntercept.conf.low) / 2,
    result$trueIntercept
  )
})

test_that("fits ending at the tangency point are detected in sub-samples", {
  normalized <- normalize(polygon_curve(2))
  set.seed(1)
  fits <- quiet(find_linear_regressions.subsampled(normalized, 2, 3, 80, 0.2))
  last <- max(normalized$data.normalized$otr.idx)
  expect_true(any(fits$otr.idx.end == last))
  expect_equal(fits$offset_raise_required, fits$otr.idx.end == last)
})

test_that("single sub-sample, missing values, and fallback work", {
  data <- aluminium()
  expect_no_error(lazy(data, n.fit = 1, n.candidates = 1, enforce_subsampling = TRUE))
  data$stress[seq(20, 60, 3)] <- NA
  expect_no_error(lazy(data, enforce_subsampling = TRUE))
  short <- lazy(aluminium(enob.x = 11))
  expect_equal(short$method, "SDAR")
})
