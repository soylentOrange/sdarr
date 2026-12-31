# run without messages, warnings (on data quality), and plots
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# remove labels (units) to compare plain values
unlabel <- function(data) {
  data[] <- lapply(data, function(value) {
    attributes(value) <- NULL
    value
  })
  data
}

# get the summary of the results as plain values
summarized <- function(expr) unlabel(quiet(expr)$sdar)

# synthetic test record resembling EN AW-6060-T66
aluminium <- function(..., seed = 1) {
  set.seed(seed)
  arguments <- utils::modifyList(list(
    slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08,
    toe.start.y = 3, toe.end.y = 10, toe.start.slope = 13600, enob.x = 12
  ), list(...))
  do.call(synthesize_test_data, arguments)
}

# exact Ramberg-Osgood curve, equidistant in stress
ramberg_osgood <- function(slope, yield, ultimate.y, ultimate.x, n = 250) {
  exponent <- log((ultimate.x - ultimate.y / slope) / 0.002) /
    log(ultimate.y / yield)
  stress <- seq(0, ultimate.y, length.out = n)
  data.frame(
    strain = stress / slope + 0.002 * (stress / yield)^exponent,
    stress = stress
  )
}

# toe, linear region, and knee; best fit might reach the tangency point
polygon_curve <- function(seed, n = 260) {
  set.seed(seed)
  x <- seq(0, 1, length.out = n)
  y <- stats::approx(c(0, 0.25, 0.62, 1), c(0, 0.25, 0.842, 0.937), x)$y
  data.frame(x = x, y = y + stats::rnorm(n, 0, 0.002))
}

# elastic line with 100 points, which ends at an upper yield point (or directly in
# a plateau for drop = 0), and 600 points for the plateau and hardening
sudden_yield <- function(seed, drop = 0.08, hardening = 0.2) {
  set.seed(seed)
  yield <- 350 / 200000
  strain <- c(seq(0, 3 * yield, by = yield / 100), seq(3 * yield, 0.1, length.out = 600)[-1])
  stress <- stats::approx(c(0, 1, 1.1, 60) * yield, 350 * c(0, 1, 1 - drop, 1 - drop), strain)$y +
    350 * hardening * (1 - exp(-pmax(strain - 0.017, 0) / 0.03))
  data.frame(strain = strain, stress = stress + stats::rnorm(length(strain), 0, 0.1))
}

normalize <- function(data, raise = 0) {
  prepared <- data.frame(
    x.data = as.numeric(data[[1]]), y.data = as.numeric(data[[2]]),
    otr.idx = as.numeric(seq_len(nrow(data)))
  )
  normalize_data.execute(prepared,
    raise_offset_times = raise, return_data.normalized = TRUE
  )
}

# Reference Data Set E3076-DS1(2018) File 01 is copyrighted by ASTM and thus not
# included. Set the environment variable SDARR_DS1_CSV to the path of a csv file
# with the columns extensometer and force to run the tests.
reference_data <- function() {
  path <- Sys.getenv("SDARR_DS1_CSV")
  testthat::skip_if(
    !nzchar(path) || !file.exists(path),
    "Reference Data Set E3076-DS1(2018) is not available"
  )
  utils::read.csv(path)
}
