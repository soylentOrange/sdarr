columns <- c("finalSlope", "trueIntercept", "x.lowerBound", "x.upperBound", "Num.Obs.fit")

test_that("small search ranges are evaluated exactly", {
  data <- aluminium(enob.y_noise = 3)
  exact <- summarized(sdar(data, strain, stress, plot = FALSE))
  sampled <- summarized(sdar_downsample(data, strain, stress, plot = FALSE))
  expect_lte(sampled$Num.Obs.normalized, 200)
  expect_equal(sampled[names(exact)], exact)
  expect_equal(sampled$method, "SDAR with deterministic sub-sampling")
})

test_that("large search ranges give the result of the standard algorithm", {
  for (noise in c(0, 2, 4)) {
    data <- aluminium(enob.x = 16, enob.y_noise = noise, seed = 10 + noise)
    exact <- summarized(sdar(data, strain, stress, plot = FALSE))
    sampled <- summarized(sdar_downsample(data, strain, stress, plot = FALSE))
    expect_gt(sampled$Num.Obs.normalized, 1000)
    # never better than the optimum, and close to it
    expect_equal(sampled$finalSlope, exact$finalSlope, tolerance = 2e-3)
  }
})

test_that("periodic noise does not cause aliasing", {
  # period equals the stride of the grid
  data <- aluminium(enob.x = 16, enob.y = 20)
  samples <- nrow(normalize(data)$data.normalized)
  data$stress <- data$stress + 0.5 * sin(2 * pi * seq_len(nrow(data)) / (samples / 200))
  exact <- summarized(sdar(data, strain, stress, plot = FALSE))
  sampled <- summarized(sdar_downsample(data, strain, stress, plot = FALSE))
  expect_equal(sampled$finalSlope, exact$finalSlope, tolerance = 1e-3)
})

test_that("results are deterministic and do not touch the random seed", {
  data <- aluminium(enob.x = 15, enob.y_noise = 4)
  set.seed(1)
  seed <- .Random.seed
  first <- summarized(sdar_downsample(data, strain, stress, plot = FALSE))
  expect_identical(.Random.seed, seed)
  set.seed(2)
  expect_identical(summarized(sdar_downsample(data, strain, stress, plot = FALSE)), first)
})

test_that("a finer grid never increases the residual beyond the exact optimum", {
  normalized <- normalize(aluminium(enob.x = 15, enob.y_noise = 4))$data.normalized
  x <- normalized$x.normalized
  y <- normalized$y.normalized
  Nmin <- minimum_window(length(x))
  optimum <- search_windows.exact(x, y, Nmin)$residual
  for (n.grid in c(30, 60, 200)) {
    expect_gte(search_windows.grid(x, y, Nmin, n.grid)$residual, optimum - 1e-12)
  }
  expect_equal(search_windows.grid(x, y, Nmin, length(x))$residual, optimum)
})

test_that("offset is raised as in the standard algorithm", {
  data <- polygon_curve(2, n = 2600)
  exact <- summarized(sdar(data, x, y, plot = FALSE))
  sampled <- summarized(sdar_downsample(data, x, y, plot = FALSE))
  expect_equal(sampled$Num.Obs.normalized, exact$Num.Obs.normalized)
})

test_that("n.grid is checked", {
  data <- aluminium()
  expect_error(sdar_downsample(data, strain, stress, n.grid = 5), "n.grid")
  expect_error(sdar_downsample(data, strain, stress, n.grid = "a"), "n.grid")
})

test_that("search scales with the grid, not with the number of points", {
  skip_on_cran()
  n <- 1e5
  set.seed(1)
  x <- seq(0, 1, length.out = n)
  y <- x - 0.2 * x^6 + rnorm(n, 0, 1e-3)
  expect_lt(system.time(search_windows.grid(x, y, 0.2 * n))[["elapsed"]], 10)
})
