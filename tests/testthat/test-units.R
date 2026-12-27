test_that("units are read and set without labelled", {
  data <- set_units(data.frame("x" = 1:3, "y" = 4:6), list("x" = "mm", "y" = "N"))
  expect_equal(get_unit(data$x), "mm")
  expect_null(get_unit(set_units(data, list("x" = NULL))$x))
  expect_null(get_unit(1:3))
})

test_that("units set with labelled are used", {
  skip_if_not_installed("labelled")
  data <- data.frame("x" = 1:3, "y" = 4:6)
  units <- list("x" = "mm", "y" = "N")
  expect_equal(set_units(data, units), labelled::set_variable_labels(data, .labels = units))
  expect_equal(labelled::var_label(set_units(data, units)$y), "N")
})
