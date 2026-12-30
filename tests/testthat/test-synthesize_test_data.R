test_that("material parameters are met", {
  data <- synthesize_test_data(
    slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08,
    enob.x = 16, enob.y = 20
  )
  strain <- as.numeric(data$strain)
  stress <- as.numeric(data$stress)
  expect_equal(nrow(data), 2^16)
  expect_equal(max(strain), 0.08)
  expect_equal(max(stress), 215)
  expect_equal(approx(strain - stress / 69000, stress, 0.002, ties = mean)$y, 160, tolerance = 1e-5)
  elastic <- stress > 1 & stress < 30
  expect_equal(coef(lm(stress[elastic] ~ strain[elastic]))[[2]], 69000, tolerance = 1e-4)
})

test_that("resolution is given by the effective number of bits", {
  data <- unlabel(aluminium(enob.x = 8, enob.y = 6, n.points = 5000, toe.end.y = 0, toe.start.y = 0))
  expect_equal(nrow(data), 5000)
  expect_length(unique(data$strain), 2^8)
  expect_length(unique(data$stress), 2^6)
  # no missing levels, when number of points and resolution match
  strain <- as.numeric(aluminium(enob.x = 10, toe.end.y = 0, toe.start.y = 0)$strain)
  expect_equal(diff(strain), rep(0.08 / (2^10 - 1), 2^10 - 1))
})

test_that("toe region is as requested", {
  for (slope in c(5000, 13600, 60000)) {
    data <- unlabel(aluminium(enob.x = 18, enob.y = 26, toe.start.slope = slope))
    strain <- as.numeric(data$strain)
    stress <- as.numeric(data$stress)
    expect_equal(stress[1], 3, tolerance = 1e-5)
    expect_equal((stress[2] - stress[1]) / (strain[2] - strain[1]), slope, tolerance = 0.05)
    expect_true(all(diff(stress) >= 0))
    # unchanged beyond the toe region
    plain <- unlabel(aluminium(enob.x = 18, enob.y = 26, toe.end.y = 0, toe.start.y = 0))
    expect_equal(stress[stress > 10.1], as.numeric(plain$stress)[stress > 10.1])
  }
})

test_that("noise has the requested level, is independent, and keeps the order", {
  clean <- unlabel(aluminium(enob.x = 15, enob.y = 20))
  noisy <- unlabel(aluminium(enob.x = 15, enob.y = 20, enob.x_noise = 4))
  resolution <- 0.08 / (2^15 - 1)
  deviation <- as.numeric(noisy$strain) - as.numeric(clean$strain)
  expect_equal(sd(deviation), 15 * resolution, tolerance = 0.03)
  # noise in x must not be compensated by y
  expect_equal(noisy$stress, clean$stress)
  expect_true(any(diff(noisy$strain) < 0))

  noisy <- unlabel(aluminium(enob.x = 15, enob.y = 14, enob.y_noise = 3))
  expect_equal(sd(noisy$stress - clean$stress), 7 * 215 / (2^14 - 1), tolerance = 0.03)
})

test_that("offset does not affect the resolution", {
  for (offset in c(-215, -300, 10)) {
    data <- unlabel(aluminium(offset = offset))
    expect_equal(range(data$stress), c(3, 215) + offset, tolerance = 1e-3)
  }
})

test_that("definitions for parameters and output are respected", {
  engineering <- unlabel(aluminium(enob.x = 12))
  true <- unlabel(aluminium(enob.x = 12, definition.output = "true"))
  converted <- engineering_to_true(engineering$strain, engineering$stress)
  expect_equal(as.numeric(true$strain), converted$strain)
  expect_equal(as.numeric(true$stress), converted$stress)

  data <- aluminium(
    enob.x = 14, enob.y = 20,
    definition.parameters = "true", definition.output = "true"
  )
  result <- summarized(sdar(data, strain, stress, plot = FALSE, definition.data = "true"))
  expect_equal(result$finalSlope, 69000, tolerance = 1e-4)
})

test_that("invalid parameters give informative errors", {
  expect_error(aluminium(ultimate.y = 150), "ultimate.y")
  expect_error(aluminium(ultimate.x = 0.002), "ultimate.x")
  expect_error(aluminium(slope = -1), "positive")
  expect_error(aluminium(toe.start.y = 12), "toe.end.y")
  expect_warning(aluminium(toe.end.y = 0), "toe.start.y is ignored")
  expect_error(aluminium(enob.x_FS = 16), "unused argument")
})

test_that("preload shifts x-values, but not y-values", {
  for (toe in c(0, 10)) {
    plain <- synthesize_test_data(69000, 160,
      ultimate.y = 215, ultimate.x = 0.08,
      enob.x = 16, enob.y = 20, toe.end.y = toe
    )
    data <- synthesize_test_data(69000, 160,
      ultimate.y = 215, ultimate.x = 0.08,
      enob.x = 16, enob.y = 20, toe.end.y = toe, preload = 5
    )
    expect_equal(as.numeric(data$strain[1]), 0)
    expect_equal(as.numeric(data$stress[1]), 5, tolerance = 1e-3)
    expect_equal(max(data$stress), max(plain$stress))
    expect_equal(max(plain$strain) - max(data$strain), 5 / 69000, tolerance = 1e-2)
  }
  expect_error(synthesize_test_data(69000, 160,
    ultimate.y = 215, ultimate.x = 0.08,
    preload = 300
  ), "preload")
})
