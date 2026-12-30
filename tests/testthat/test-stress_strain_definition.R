test_that("conversion follows the definitions", {
  true <- engineering_to_true(0.05, 200)
  expect_equal(true$strain, log(1.05))
  expect_equal(true$stress, 200 * 1.05)
  # area for a given Poisson's ratio
  expect_equal(engineering_to_true(0.05, 200, nu = 0.3)$stress, 200 * 1.05^0.6)
  # compression increases the cross-section
  compression <- engineering_to_true(0.05, 200, loading = "compression")
  expect_equal(compression$strain, -log(0.95))
  expect_equal(compression$stress, 200 * 0.95)
})

test_that("conversion is reversible", {
  strain <- seq(0, 0.3, 0.01)
  stress <- 100 * sqrt(strain)
  for (loading in c("tension", "compression")) {
    for (nu in c(0.33, 0.5)) {
      true <- engineering_to_true(strain, stress, nu, loading)
      back <- true_to_engineering(true$strain, true$stress, nu, loading)
      expect_equal(back, data.frame(strain, stress))
    }
  }
})

test_that("arguments of the conversion are checked", {
  expect_error(engineering_to_true(1:2, 1), "same length")
  expect_error(engineering_to_true(1, 1, nu = 0.7), "nu")
  expect_error(engineering_to_true(5, 1, loading = "compression"), "percent")
})

test_that("Young's modulus is found in terms of true values", {
  # expected values from material models created for finite element analysis
  aluminium.exact <- ramberg_osgood(69000, 160, 215, 0.08)
  titanium.exact <- ramberg_osgood(105000, 170, 240, 0.24)
  modulus <- function(data, ...) {
    summarized(sdar(data, strain, stress, plot = FALSE, definition.data = "engineering", ...))
  }
  expect_equal(modulus(aluminium.exact)$finalSlope, 69000, tolerance = 1e-7)
  result <- modulus(aluminium.exact, definition.fit = "true")
  expect_equal(result$finalSlope, 69163.63, tolerance = 1e-5)
  expect_equal(result$definition, "true")
  expect_equal(modulus(titanium.exact, definition.fit = "true")$finalSlope, 105182, tolerance = 1e-5)
})

test_that("strain in percent is handled", {
  data <- ramberg_osgood(69000, 160, 215, 0.08)
  expected <- summarized(sdar(data, strain, stress,
    plot = FALSE,
    definition.data = "engineering", definition.fit = "true"
  ))$finalSlope
  data$strain <- data$strain * 100
  result <- summarized(sdar(data, strain, stress,
    plot = FALSE, strain.scale = 0.01,
    definition.data = "engineering", definition.fit = "true"
  ))$finalSlope
  expect_equal(result * 100, expected)
})

test_that("data after the onset of necking is not converted", {
  data <- ramberg_osgood(69000, 160, 215, 0.08)
  necking <- data.frame(strain = seq(0.081, 0.12, 0.001), stress = seq(214, 150, length.out = 40))
  prepared <- function(data) data.frame(x.data = data$strain, y.data = data$stress)
  convert <- function(data, loading = "tension") {
    convert_definition(prepared(data), "engineering", "true", 0.5, 1, loading)
  }
  expect_equal(convert(rbind(data, necking)), convert(data))
  expect_equal(nrow(convert(rbind(data, necking), "compression")), 290)
})

test_that("unspecified data is never converted", {
  expect_error(
    sdar(aluminium(), strain, stress, definition.fit = "true"),
    "cannot be converted"
  )
})
