test_that("closed-form residuals match linear regressions", {
  set.seed(1)
  x <- sort(runif(60))
  y <- 2 * x + rnorm(60, 0, 0.05) + 100
  windows <- expand.grid(start = c(1, 7, 30), end = c(42, 50, 60))
  expected <- mapply(function(start, end) {
    1 - summary(lm(y[start:end] ~ x[start:end]))$r.squared
  }, windows$start, windows$end)
  expect_equal(
    window_residuals(window_sums(x, y), windows$start, windows$end),
    expected,
    tolerance = 1e-10
  )
})

test_that("exact search finds the global optimum of all windows", {
  set.seed(2)
  x <- seq(0, 1, length.out = 45)
  y <- x - 0.3 * x^4 + rnorm(45, 0, 0.004)
  Nmin <- 10
  brute <- do.call(rbind, lapply(1:(45 - Nmin + 1), function(start) {
    do.call(rbind, lapply((start + Nmin - 1):45, function(end) {
      residual <- 1 - summary(lm(y[start:end] ~ x[start:end]))$r.squared
      data.frame(start, end, residual)
    }))
  }))
  # number of fits as given in ASTM E3076-18, eq. 2
  expect_equal(nrow(brute), 0.5 * ((45 - Nmin + 1)^2 + (45 - Nmin + 1)))

  brute <- brute[order(brute$residual), ]
  found <- search_windows.exact(x, y, Nmin)
  expect_equal(found$start, brute$start[1])
  expect_equal(found$end, brute$end[1])
  expect_equal(found$residual, brute$residual[1], tolerance = 1e-9)
})

test_that("minimum size of windows follows ASTM E3076-18", {
  expect_equal(minimum_window(30), 10)
  expect_equal(minimum_window(220), 44)
  # at least 20 % of the points, but no additional point due to round-off
  expect_equal(minimum_window(197), 40)
  expect_equal(minimum_window(55), 11)
  expect_equal(minimum_window(100, 0.5), 50)
})

test_that("windows without variation are never selected", {
  # e.g. preload is held at the start of the test
  set.seed(4)
  x <- c(rep(0.1, 15), seq(0.1, 1, length.out = 30))
  y <- c(rep(0.3, 15), seq(0.3, 1, length.out = 30) + rnorm(30, 0, 1e-3))
  expect_equal(window_residuals(window_sums(x, y), 1:6, 10:15), rep(Inf, 6))
  found <- search_windows.exact(x, y, 10)
  expect_true(is.finite(found$residual))
  expect_gt(found$end, 15)
})

test_that("search on a grid respects limits and minimum size", {
  set.seed(3)
  x <- seq(0, 1, length.out = 3000)
  y <- x - 0.2 * x^6 + rnorm(3000, 0, 1e-3)
  found <- search_windows.grid(x, y, Nmin = 600, n.grid = 50)
  expect_gte(found$start, 1)
  expect_lte(found$end, 3000)
  expect_gte(found$end - found$start + 1, 600)
})

test_that("optimized search equals the evaluation of all windows", {
  for (seed in 1:40) {
    set.seed(seed)
    n <- sample(20:150, 1)
    x <- cumsum(runif(n)) / n
    y <- switch(seed %% 4 + 1,
      x, # perfectly linear
      x - 0.3 * x^4 + rnorm(n, 0, 0.003),
      round((x - 0.3 * x^3) * 64) / 64, # low resolution
      c(rep(0, n %/% 3), x[(n %/% 3 + 1):n]) # preload is held
    )
    Nmin <- minimum_window(n)
    all <- expand.grid(end = seq_len(n), start = seq_len(n))
    all <- all[all$end - all$start + 1 >= Nmin, c("start", "end")]
    all$residual <- window_residuals(window_sums(x, y), all$start, all$end)
    expect_equal(
      search_windows.exact(x, y, Nmin), all[which.min(all$residual), ],
      tolerance = 1e-15, ignore_attr = TRUE
    )
  }
  # no valid window at all
  expect_equal(nrow(search_windows.exact(1:20, rep(1, 20), 10)), 0)
})

test_that("search is accurate for data without noise", {
  # deviations are given by the limited number of digits only
  x <- seq(0, 1, length.out = 60)
  y <- signif(ifelse(x < 0.6, x, 0.6 + 0.4 * (x - 0.6) / (1 + x)), 7)
  Nmin <- minimum_window(60)
  brute <- expand.grid(end = 1:60, start = 1:60)
  brute <- brute[brute$end - brute$start + 1 >= Nmin, ]
  brute$residual <- mapply(function(start, end) {
    range <- start:end
    fit <- .lm.fit(cbind(1, x[range]), y[range])
    sum(fit$residuals^2) / sum((y[range] - mean(y[range]))^2)
  }, brute$start, brute$end)
  best <- brute[which.min(brute$residual), ]
  expect_lt(best$residual, 1e-12)

  for (n.grid in list(NULL, 40)) {
    found <- search_windows(x, y, Nmin, n.grid)
    expect_equal(found$residual, best$residual, tolerance = if (is.null(n.grid)) 1e-6 else 1)
    if (is.null(n.grid)) expect_equal(c(found$start, found$end), c(best$start, best$end))
  }
})

test_that("longest window is used for an exact line", {
  x <- seq(0, 1, length.out = 500)
  y <- ifelse(x < 0.5, x, 0.5 + 0.4 * (x - 0.5) / (1 + x))
  last <- sum(x < 0.5)
  for (n.grid in list(NULL, 100)) {
    found <- search_windows(x, y, minimum_window(500), n.grid)
    expect_equal(c(found$start, found$end), c(1, last))
  }
})

test_that("second search is only used for data without noise", {
  set.seed(5)
  x <- seq(0, 1, length.out = 100)
  y <- x - 0.3 * x^4 + rnorm(100, 0, 1e-3)
  expect_identical(search_windows(x, y, 20), search_windows.exact(x, y, 20))
})
