test_that("slope and intercept of synthetic data are found", {
  result <- summarized(sdar(aluminium(offset = 10, enob.x = 14), strain, stress, plot = FALSE))
  expect_equal(result$finalSlope, 69000, tolerance = 1e-3)
  expect_equal(result$trueIntercept, 10, tolerance = 5e-3)
  expect_equal(result$definition, "unspecified")
})

test_that("results do not depend on units", {
  data <- aluminium(enob.y_noise = 2)
  expected <- summarized(sdar(data, strain, stress, plot = FALSE))
  scaled <- data.frame(x = as.numeric(data$strain) * 100, y = as.numeric(data$stress) / 1000)
  result <- summarized(sdar(scaled, x, y, plot = FALSE))
  expect_equal(result$finalSlope, expected$finalSlope / 1e5, tolerance = 1e-9)
  expect_equal(result$Num.Obs.fit, expected$Num.Obs.fit)
})

test_that("missing values do not affect the assignment of points", {
  data <- aluminium(enob.x = 14)
  data$stress[seq(10, 68, 2)] <- NA
  data$strain[75] <- Inf
  result <- summarized(sdar(data, strain, stress, plot = FALSE))

  # confidence interval has to be derived from the points of the fit
  used <- as.numeric(data$strain) >= result$x.lowerBound &
    as.numeric(data$strain) <= result$x.upperBound &
    !is.na(data$stress) & is.finite(as.numeric(data$strain))
  fit <- lm(as.numeric(data$stress)[used] ~ as.numeric(data$strain)[used])
  expect_equal(result$finalSlope, coef(fit)[[2]], tolerance = 1e-8)
  expect_equal(
    c(result$finalSlope.conf.low, result$finalSlope.conf.high),
    unname(confint(fit)[2, ]),
    tolerance = 1e-8
  )
  expect_equal(result$Num.Obs.fit, sum(used))
})

test_that("grouped data gives the same result", {
  data <- aluminium()
  data$sample <- 1
  expect_equal(
    summarized(sdar(dplyr::group_by(data, sample), strain, stress, plot = FALSE)),
    summarized(sdar(data, strain, stress, plot = FALSE))
  )
})

test_that("offset is raised until the fit is within the search range (6.6.1)", {
  data <- polygon_curve(2)
  first <- find_linear_regressions(normalize(data))
  expect_true(first$offset_raise_required)
  result <- quiet(sdar(data, x, y, plot = FALSE))
  n <- nrow(rlang::fn_env(result$plots$final.fit)$plot.data)
  expect_gt(n, nrow(normalize(data)$data.normalized))
  expect_lt(result$sdar$x.upperBound, data$x[n])
})

test_that("input is checked", {
  data <- aluminium()
  expect_error(sdar(data, c(strain, stress), stress), "exactly one column")
  data$text <- "a"
  expect_error(sdar(data, text, stress), "numeric")
  expect_warning(
    suppressMessages(sdar(data, strain, stress, plot = FALSE, Nmin_faktor = 0.5)),
    "Nmin_faktor"
  )
  expect_error(sdar(data, strain, stress, Nmin_factor = 2), "Nmin_factor")
  expect_error(sdar(data[1:5, ], strain, stress), "less than 10")
})

test_that("plots and labels are available", {
  data <- aluminium(x.unit = "mm/mm")
  result <- quiet(sdar(data, strain, stress, plot = FALSE))
  expect_named(result$plots, c("final.fit", "otr", "normalized", "hist.x", "hist.y", "residuals"))
  expect_equal(labelled::var_label(result$sdar$finalSlope), "MPa/mm/mm")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (plot.fun in result$plots) expect_no_error(plot.fun())
})
