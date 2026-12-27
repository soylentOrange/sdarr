test_that("tangency point is the maximum slope to the offset point", {
  data <- aluminium(enob.y_noise = 4)
  result <- normalize(data)
  x <- as.numeric(data$strain) - as.numeric(data$strain)[1]
  y <- as.numeric(data$stress) - as.numeric(data$stress)[1]
  first <- which(y > 0.05 * max(y))[1]
  offset <- y[first] + 0.15 * max(y)
  valid <- which(y > offset)[1]:length(y)
  slope <- (y[valid] - offset) / (x[valid] - x[first])
  expect_equal(result$tangency.point$otr.idx.tangent, valid[which.max(slope)])
})

test_that("all points up to the tangency point are kept", {
  result <- normalize(aluminium(enob.y_noise = 5))
  normalized <- result$data.normalized
  expect_equal(normalized$otr.idx, seq_len(result$tangency.point$otr.idx.tangent))
  expect_equal(normalized$x.normalized[1], 0)
  expect_equal(utils::tail(normalized$x.normalized, 1), 1)
  expect_equal(utils::tail(normalized$y.normalized, 1), 1)
})

test_that("unfit data gives informative errors", {
  linear <- data.frame(x = 0:100, y = 2 * (0:100))
  expect_error(quiet(sdar(linear, x, y, plot = FALSE, edition = "2018")), "No tangency point")
  negative <- data.frame(x = -(0:100), y = -sqrt(0:100))
  expect_error(quiet(sdar(negative, x, y, plot = FALSE)), "positive values")
  expect_error(normalize(aluminium(), raise = 20), "unfit")
})

test_that("plot of the tangent construction uses the coordinates of the test record", {
  data <- aluminium(offset = 10, enob.y_noise = 4)
  for (smooth in c(0, 7)) {
    result <- quiet(sdar(data, strain, stress, plot = FALSE, smooth = smooth))
    env <- rlang::fn_env(result$plots$tangency)
    x <- as.numeric(data$strain)
    y <- as.numeric(data$stress)
    # offset point: 15 % above the first point exceeding 5 % of the maximum
    first <- which(y - y[1] > 0.05 * max(y - y[1]))[1]
    expect_equal(result$settings$raise_offset_times, 0)
    expect_equal(env$x.offset, x[first])
    expect_equal(env$y.offset, y[first] + 0.15 * max(y - y[1]))
    # tangency point is the last point of the truncated test record
    last <- as.numeric(result$sdar$Num.Obs.normalized)
    expect_equal(c(env$x.tangent, env$y.tangent), c(x[last], y[last]))
  }
})
