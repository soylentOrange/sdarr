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
  result <- values(fit_ramberg_osgood(data, strain, stress,
    plot = FALSE,
    definition.data = "engineering", definition.fit = "true"
  ))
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
  expect_equal(attr(full$ramberg_osgood$yield.y, "label"), "N")
  expect_equal(attr(full$ramberg_osgood$slope, "label"), "N/mm")
})

test_that("fitted function is the inverse of the data", {
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  result <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE))
  expect_equal(result$fun(data$stress), data$strain, tolerance = 1e-5)
})

test_that("result of the SDAR algorithm can be provided", {
  data <- aluminium(enob.x = 13)
  sdar.result <- quiet(sdar_downsample(data, strain, stress, plot = FALSE))
  given <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE, sdar.result = sdar.result))
  expect_identical(given$sdar, sdar.result)
  expect_equal(unlabel(given$ramberg_osgood), values(fit_ramberg_osgood(data, strain, stress, plot = FALSE)))
  expect_error(
    quiet(fit_ramberg_osgood(data, strain, stress,
      sdar.result = sdar.result,
      definition.data = "engineering", definition.fit = "true"
    )),
    "unspecified values"
  )
  expect_error(fit_ramberg_osgood(data, strain, stress, sdar.result = list()), "sdar.result")
})

test_that("arguments and unfit data are checked", {
  data <- aluminium()
  expect_error(fit_ramberg_osgood(data, strain, stress, offset = 0), "offset")
  expect_error(fit_ramberg_osgood(data, strain, stress, interval = c(2, 1)), "interval")
  expect_error(fit_ramberg_osgood(data, strain, stress, interval.exponent = 1), "interval.exponent")
  expect_error(quiet(fit_ramberg_osgood(data, strain, stress, offset = 0.5)), "only 0 points")
})

test_that("exponent can be found within a separate range", {
  data <- ramberg_osgood(69000, 160, 215, 0.08, n = 2000)
  default <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE))
  same <- quiet(fit_ramberg_osgood(data, strain, stress,
    plot = FALSE,
    interval.exponent = c(0.8, 1.25)
  ))
  expect_equal(same$ramberg_osgood, default$ramberg_osgood)

  # both ranges give the parameters of an exact curve
  wide <- values(fit_ramberg_osgood(data, strain, stress,
    plot = FALSE,
    interval.exponent = c(0.5, 10)
  ))
  expect_equal(wide$yield.y, 160, tolerance = 1e-6)
  expect_equal(wide$exponent, default$ramberg_osgood$exponent[1], tolerance = 1e-5, ignore_attr = TRUE)
  expect_gt(wide$Num.Obs.exponent, wide$Num.Obs.fit)

  # hardening changes at a plastic strain of 0.4%: yield point is not affected
  stress <- seq(1, 200, length.out = 4000)
  change <- 160 * 2^(1 / 10)
  plastic <- ifelse(stress < change, 0.002 * (stress / 160)^10, 0.004 * (stress / change)^30)
  data <- data.frame(strain = stress / 69000 + plastic, stress = stress)
  data <- data[data$strain < 0.05, ]
  narrow <- values(fit_ramberg_osgood(data, strain, stress, plot = FALSE))
  separate <- values(fit_ramberg_osgood(data, strain, stress,
    plot = FALSE,
    interval.exponent = c(1, 15)
  ))
  common <- values(fit_ramberg_osgood(data, strain, stress,
    plot = FALSE,
    interval = c(1, 15)
  ))
  expect_equal(narrow$exponent, 10, tolerance = 1e-3)
  expect_identical(separate$yield.y, narrow$yield.y)
  expect_gt(separate$exponent, 15)
  expect_lt(separate$exponent, 30)
  expect_gt(abs(common$yield.y - 160), 10 * abs(separate$yield.y - 160))
})

test_that("a warning is given when the exponent cannot be determined", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())

  # no hardening beyond the yield point, but a peak at the end of the record
  strain <- seq(0, 0.03, length.out = 3000)
  data <- data.frame(strain = strain, stress = pmin(69000 * strain, 160 - 200 * strain))
  data$stress[3000] <- 170
  linear <- suppressWarnings(quiet(sdar(data, strain, stress, plot = FALSE)))
  expect_warning(
    result <- suppressMessages(fit_ramberg_osgood(data, strain, stress,
      plot = FALSE, sdar.result = linear
    )),
    "exponent cannot be determined"
  )
  fit <- unlabel(result$ramberg_osgood)
  expect_equal(fit$yield.y, fit$yield.y.offset, tolerance = 1e-3)
  expect_true(is.na(fit$exponent))
  expect_true(is.na(fit$K))
  expect_named(result$plots, c("final.fit", "regression"))
  for (plot.fun in result$plots) expect_no_error(plot.fun())
  expect_no_error(capture.output(print(sdar_report(result))))

  # the exponent is missing only, when its range is not covered
  expect_warning(
    result <- suppressMessages(fit_ramberg_osgood(aluminium(), strain, stress,
      plot = FALSE, interval.exponent = c(100, 200)
    )),
    "only 0 points"
  )
  expect_equal(as.numeric(result$ramberg_osgood$yield.y), 160, tolerance = 0.01)
})

test_that("yield point by the offset method is given for few points", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  data <- aluminium()
  expect_warning(
    result <- suppressMessages(fit_ramberg_osgood(data, strain, stress,
      plot = TRUE, interval = c(1, 1.0001)
    )),
    "offset method only"
  )
  fit <- unlabel(result$ramberg_osgood)
  expect_true(is.na(fit$yield.y))
  expect_equal(fit$yield.y.offset, 160, tolerance = 0.01)
  expect_named(result$plots, "final.fit")
  expect_no_error(capture.output(print(sdar_report(result))))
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
  expected <- synthesize_test_data(69000, 160,
    ultimate.y = 215, ultimate.x = 0.08,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5
  )
  set.seed(1)
  by.y <- synthesize_ramberg_osgood(69000, 160, exponent,
    ultimate.y = 215,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5
  )
  expect_equal(by.y, expected)
  set.seed(1)
  by.x <- synthesize_ramberg_osgood(69000, 160, exponent,
    ultimate.x = 0.08,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5
  )
  expect_equal(by.x, expected)
  # original formulation
  set.seed(1)
  by.K <- synthesize_ramberg_osgood(69000,
    exponent = exponent, ultimate.y = 215,
    K = 0.002 * (69000 / 160)^exponent,
    enob.x = 12, enob.x_noise = 1, enob.y_noise = 2, offset = 5
  )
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

test_that("true values can be converted to engineering values before the fit", {
  data <- synthesize_ramberg_osgood(
    slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08
  )
  true <- engineering_to_true(data$strain, data$stress)
  fit <- function(data, ...) {
    result <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE, ...))
    vapply(result$ramberg_osgood[c("slope", "yield.y", "exponent")], as.numeric, 0)
  }
  engineering <- fit(data)
  expect_equal(fit(true, definition.data = "true", definition.fit = "engineering"), engineering)
  # the exponent is lower in true values, data is used as is by default
  expect_equal(1 / fit(true)[["exponent"]], 1 / engineering[["exponent"]] + 0.002, tolerance = 0.01)
})

test_that("the offset method does not extrapolate from a point beyond the line", {
  record <- function(x.plastic) data.frame(x.plastic = x.plastic, y.data = c(80, 100, 120))
  # interpolation between two points
  expect_equal(offset_yield(record(c(0, 0.001, 0.003)), 90, 0.002), 110)
  # the first point is below the lower bound of the fit range, i.e. not used
  expect_equal(offset_yield(record(c(0.002, 0.002, 0.003)), 90, 0.002), 100)
  expect_equal(offset_yield(record(c(0.003, 0.003, 0.004)), 90, 0.002), 100)
})
