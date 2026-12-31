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

  # slope has to be derived from the points of the fit
  used <- as.numeric(data$strain) >= result$x.lowerBound &
    as.numeric(data$strain) <= result$x.upperBound &
    !is.na(data$stress) & is.finite(as.numeric(data$strain))
  fit <- lm(as.numeric(data$stress)[used] ~ as.numeric(data$strain)[used])
  expect_equal(result$finalSlope, coef(fit)[[2]], tolerance = 1e-8)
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
  expect_named(result$plots, c("final.fit", "otr", "tangency", "normalized", "hist.x", "hist.y", "residuals"))
  expect_equal(attr(result$sdar$finalSlope, "label"), "MPa/mm/mm")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (plot.fun in result$plots) expect_no_error(plot.fun())
})

test_that("slope does not depend on the edition of the standard", {
  for (seed in 1:3) {
    data <- aluminium(enob.x = 13, enob.y_noise = 3, seed = seed)
    for (algorithm in list(sdar, sdar_downsample)) {
      results <- lapply(c("2018", "2025"), function(edition) {
        summarized(algorithm(data, strain, stress, plot = FALSE, edition = edition))
      })
      columns <- c("finalSlope", "trueIntercept", "y.lowerBound", "y.upperBound")
      expect_equal(results[[1]][columns], results[[2]][columns])
    }
  }
})

test_that("raising the offset ends at the maximum of y (6.6.1 in ASTM E3076-25)", {
  # linear up to the last point, i.e. failure without any plastic deformation
  set.seed(1)
  data <- data.frame(x = seq(0, 0.002, length.out = 200))
  data$y <- 70000 * data$x + rnorm(200, 0, 0.1)
  data$y[200] <- max(data$y) + 0.001
  expect_error(quiet(sdar(data, x, y, plot = FALSE, edition = "2018")), "unfit|No tangency")
  for (algorithm in list(sdar, sdar_downsample)) {
    result <- quiet(algorithm(data, x, y, plot = FALSE))
    expect_equal(as.numeric(result$sdar$finalSlope), 70000, tolerance = 1e-3)
    expect_true(result$settings$ends_at_maximum)
  }
  expect_match(paste(sdar_report(result)$remarks, collapse = " "), "no deviation from the linear")
  # a load drop after the maximum does not change the result
  dropped <- rbind(data, data.frame(x = c(0.00201, 0.00202), y = c(60, 5)))
  expect_error(quiet(sdar(dropped, x, y, plot = FALSE, edition = "2018")), "unfit|No tangency")
  expect_equal(summarized(sdar(dropped, x, y, plot = FALSE)), summarized(sdar(data, x, y, plot = FALSE)))
})

test_that("only known editions are accepted", {
  data <- aluminium()
  expect_error(sdar(data, strain, stress, edition = "2020"), "edition must be")
  expect_error(sdar_downsample(data, strain, stress, edition = c("2018", "2025")), "edition must be")
  expect_equal(
    summarized(sdar(data, strain, stress, plot = FALSE, edition = 2018)),
    summarized(sdar(data, strain, stress, plot = FALSE, edition = "2018"))
  )
  result <- quiet(fit_ramberg_osgood(data, strain, stress, plot = FALSE, edition = "2018"))
  expect_equal(result$sdar$settings$edition, "2018")
})

test_that("a fit range beyond a sudden yield point gives a warning", {
  data <- sudden_yield(1)
  messages <- testthat::capture_warnings(
    result <- sdar(data, strain, stress, verbose = FALSE, plot = FALSE)
  )
  expect_match(messages, "probably beyond the yield point.*smooth = \"auto\" might help \\(not part of", all = FALSE)
  expect_lt(as.numeric(result$sdar$finalSlope), 10000)
  expect_false(as.logical(result$sdar$passed.check))
  expect_true(result$settings$beyond_yield)
  expect_match(format(sdar_report(result)), "is probably beyond the yield", all = FALSE)

  # repeating the analysis with the limit given in the message solves the problem
  limit <- as.numeric(sub(".*y.max = ([0-9.e-]+),.*", "\\1", grep("beyond", messages, value = TRUE)))
  expect_equal(limit, signif(as.numeric(result$sdar$y.lowerBound), 3))
  limited <- quiet(sdar(data, strain, stress, plot = FALSE, y.max = limit))
  expect_equal(as.numeric(limited$sdar$finalSlope), 200000, tolerance = 0.002)
  expect_false(limited$settings$beyond_yield)

  # smoothing solves the problem as given in the message
  messages <- testthat::capture_warnings(
    result <- sdar(data, strain, stress, verbose = FALSE, plot = FALSE, smooth = "auto")
  )
  expect_false(any(grepl("beyond the yield point", messages)))
  expect_equal(as.numeric(result$sdar$finalSlope), 200000, tolerance = 0.002)
  expect_false(result$settings$beyond_yield)
  expect_no_match(format(sdar_report(result)), "is probably beyond the yield")
})

test_that("strong hardening far beyond the yield point gives a warning", {
  set.seed(1)
  stress <- seq(0, 934, length.out = 1e5)
  strain <- stress / 69000 + (pmax(stress - 145, 0) / 1496)^(1 / 0.54)
  data <- data.frame(strain = seq(0, max(strain), length.out = 6000))
  data$stress <- approx(strain, stress, data$strain)$y + rnorm(6000, 0, 0.1)

  for (algorithm in list(sdar, sdar_downsample)) {
    result <- quiet(algorithm(data, strain, stress, plot = FALSE))
    expect_true(result$settings$beyond_yield)
    expect_lt(as.numeric(result$sdar$finalSlope), 0.2 * 69000)

    limit <- as.numeric(result$sdar$y.lowerBound)
    result <- quiet(algorithm(data, strain, stress, plot = FALSE, y.max = limit))
    expect_false(result$settings$beyond_yield)
    expect_equal(as.numeric(result$sdar$finalSlope), 69000, tolerance = 0.005)
  }
})

test_that("a toe region or a preload does not give a warning on the yield point", {
  toe <- aluminium(toe.start.y = 5, toe.end.y = 40, toe.start.slope = 10000)
  expect_false(quiet(sdar(toe, strain, stress, plot = FALSE))$settings$beyond_yield)
  preload <- aluminium()
  preload <- data.frame(strain = as.numeric(preload$strain), stress = as.numeric(preload$stress) + 50)
  expect_false(quiet(sdar(preload, strain, stress, plot = FALSE))$settings$beyond_yield)
})

test_that("too few points in the linear region give a warning", {
  data <- synthesize_test_data(
    slope = 69000, yield.y = 40, ultimate.y = 90, ultimate.x = 0.2, n.points = 400
  )
  messages <- testthat::capture_warnings(
    result <- sdar(data, strain, stress, verbose = FALSE, plot = FALSE, smooth = "auto")
  )
  expect_match(messages, "probably beyond the yield point", all = FALSE)
  expect_true(result$settings$beyond_yield)
  # no warning for a sufficient number of points
  result <- quiet(sdar_downsample(
    synthesize_test_data(
      slope = 69000, yield.y = 40, ultimate.y = 90, ultimate.x = 0.2, n.points = 20000
    ), strain, stress, plot = FALSE
  ))
  expect_false(result$settings$beyond_yield)
})

test_that("a missing fit range due to a sudden yield point gives a hint", {
  data <- sudden_yield(1, drop = 0, hardening = 0)
  expect_error(
    quiet(sdar(data, strain, stress, plot = FALSE)),
    "no optimum fit region.*ends abruptly, smooth = \"auto\" might help \\(not part of"
  )
  result <- quiet(sdar(data, strain, stress, plot = FALSE, smooth = "auto"))
  expect_equal(as.numeric(result$sdar$finalSlope), 200000, tolerance = 0.002)
  # no hint when data is smoothed already
  expect_identical(hint_smoothing(5), "")
})

test_that("the plot functions do not need any packages except graphics", {
  result <- quiet(fit_ramberg_osgood(aluminium(), strain, stress, plot = FALSE))
  plots <- c(result$plots, result$sdar$plots)
  expect_length(plots, 9)
  for (plot.fun in plots) {
    used <- all.names(body(plot.fun))
    expect_true(all(used[which(used %in% c("::", ":::")) + 1] == "graphics"))
    # everything else is either in the environment of the function or part of base R
    expect_identical(parent.env(environment(plot.fun)), baseenv())
  }
})

test_that("unknown parameters give a warning", {
  expect_warning(
    suppressMessages(sdar(aluminium(), strain, stress, plot = FALSE, enforce_subsampling = TRUE)),
    "Unknown parameters"
  )
})
