values <- function(expr) unlabel(quiet(expr)$ramberg_osgood)

test_that("parameters of an exact curve are found", {
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  exponent <- log((0.08 - 215 / 69000) / 0.002) / log(215 / 160)
  result <- values(fit_ramberg_osgood(data, strain, stress, plot = FALSE))
  expect_equal(result$yield.y, 160, tolerance = 1e-6)
  expect_equal(result$exponent, exponent, tolerance = 1e-6)
  expect_equal(result$slope, 69000, tolerance = 1e-6)
  expect_equal(result$yield.y.offset, 160, tolerance = 1e-4)
  # constant of the original formulation
  expect_equal(result$K * (160 / 69000)^result$exponent, 0.002, tolerance = 1e-4)
})

test_that("intercept (e.g. preload) is considered", {
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  shifted <- data.frame(strain = data$strain - 10 / 69000, stress = data$stress)
  shifted <- shifted[shifted$strain >= 0, ]
  result <- values(fit_ramberg_osgood(shifted, strain, stress, plot = FALSE))
  expect_equal(result$intercept, 10, tolerance = 1e-4)
  expect_equal(result$yield.y, 160, tolerance = 1e-5)
})

test_that("results for true values are close to the offset method", {
  # yield point of a material model created for finite element analysis
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  result <- values(fit_ramberg_osgood(data, strain, stress, plot = FALSE,
    definition.data = "engineering", definition.fit = "true"))
  expect_equal(result$yield.y.offset, 160.784, tolerance = 1e-4)
  expect_equal(result$yield.y, 160.784, tolerance = 1e-3)
  expect_equal(result$definition, "true")
})

test_that("bending test with preload and noise can be recovered", {
  set.seed(1)
  data <- synthesize_ramberg_osgood(
    slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
    yield.xp = 0.068, preload = 5, enob.x = 13, enob.y_noise = 3,
    x.name = "w", y.name = "F", x.unit = "mm", y.unit = "N"
  )
  full <- quiet(fit_ramberg_osgood(data, w, F, plot = FALSE, offset = 0.068))
  result <- unlabel(full$ramberg_osgood)
  expect_equal(result$slope, 49, tolerance = 0.01)
  expect_equal(result$intercept, 5, tolerance = 0.05)
  expect_equal(result$yield.y, 131, tolerance = 0.005)
  expect_equal(result$exponent, 10.6, tolerance = 0.05)
  expect_equal(labelled::var_label(full$ramberg_osgood$yield.y), "N")
  expect_equal(labelled::var_label(full$ramberg_osgood$slope), "N/mm")
})

test_that("fitted function is the inverse of the data", {
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  result <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE))
  expect_equal(result$fun(data$stress), data$strain, tolerance = 1e-5)
})

test_that("result of the SDAR-algorithm can be provided", {
  data <- aluminium(enob.x = 13)
  sdar.result <- quiet(sdar_downsample(data, strain, stress, plot = FALSE))
  given <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE, sdar.result = sdar.result))
  expect_identical(given$sdar, sdar.result)
  expect_equal(unlabel(given$ramberg_osgood), values(fit_ramberg_osgood(data, strain, stress, plot = FALSE)))
  expect_error(
    quiet(fit_ramberg_osgood(data, strain, stress, sdar.result = sdar.result,
      definition.data = "engineering", definition.fit = "true")),
    "unspecified values"
  )
  expect_error(fit_ramberg_osgood(data, strain, stress, sdar.result = list()), "sdar.result")
})

test_that("arguments and unfit data are checked", {
  data <- aluminium()
  expect_error(fit_ramberg_osgood(data, strain, stress, offset = 0), "offset")
  expect_error(fit_ramberg_osgood(data, strain, stress, interval = c(2, 1)), "interval")
  expect_error(quiet(fit_ramberg_osgood(data, strain, stress, offset = 0.5)), "only 0 points")
})

test_that("plots of the fit can be drawn", {
  result <- quiet(fit_ramberg_osgood(aluminium(), strain, stress, plot = FALSE))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (plot.fun in result$plots) expect_no_error(plot.fun())
})

test_that("both generators give the same data for the same material", {
  exponent <- log((0.08 - 215 / 69000) / 0.002) / log(215 / 160)
  set.seed(1)
  expected <- synthesize_test_data(69000, 160, ultimate.y = 215, ultimate.x = 0.08,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5)
  set.seed(1)
  by.y <- synthesize_ramberg_osgood(69000, 160, exponent, ultimate.y = 215,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5)
  expect_equal(by.y, expected)
  set.seed(1)
  by.x <- synthesize_ramberg_osgood(69000, 160, exponent, ultimate.x = 0.08,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5)
  expect_equal(by.x, expected)
  # original formulation
  set.seed(1)
  by.K <- synthesize_ramberg_osgood(69000, exponent = exponent, ultimate.y = 215,
    K = 0.002 * (69000 / 160)^exponent,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5)
  expect_equal(by.K, expected)
})

test_that("defaults of both generators are the same", {
  common <- intersect(names(formals(synthesize_test_data)), names(formals(synthesize_record)))
  common <- setdiff(common, c("slope", "yield.y", "yield.xp", "ultimate.y"))
  expect_equal(formals(synthesize_test_data)[common], formals(synthesize_record)[common])
})

test_that("data may end before the yield point", {
  data <- synthesize_ramberg_osgood(69000, 160, 12, ultimate.y = 100, enob.x = 10)
  expect_equal(max(data$stress), 100)
  expect_lt(max(data$strain), 160 / 69000)
})

test_that("arguments of the generator are checked", {
  expect_error(synthesize_ramberg_osgood(69000, 160, 12), "ultimate")
  expect_error(synthesize_ramberg_osgood(69000, 160, 12, 0.08, 215), "ultimate")
  expect_error(synthesize_ramberg_osgood(69000, exponent = 12, ultimate.x = 0.08), "yield.y or K")
  expect_error(synthesize_ramberg_osgood(69000, 160, 0.5, 0.08), "exponent")
  expect_error(synthesize_ramberg_osgood(69000, 160, 12, 0.08, enob = 3), "Unknown")
})
