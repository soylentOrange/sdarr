#' @title Synthesize Test Data
#'
#' @description Synthesize Test Data by Ramberg-Osgood equation.
#'
#' @details Use the Ramberg-Osgood equation in the formulation of Hill to create
#'   synthetic data similar to quasi-static mechanical testing. Parameters K and
#'   n of the Ramberg-Osgood equation are calculated from the yield-strength
#'   (typically at 0.2% offset) and a second point in the post-yield region
#'   (e.g. the point of ultimate stress) as proposed by Hill.
#'
#' @note As random values are drawn, set a [`random seed`][base::RNG] beforehand
#'   to get reproducible results.
#'
#' @references Hill, H. N. (1944). Determination of stress-strain relations from
#'   "offset" yield strength values. Aluminum Co of America Pittsburgh Pa.
#'
#' @references Ramberg, W., & Osgood, W. R. (1943). Description of Stress-Strain
#'   Curves by Three Parameters; National Advisory Committee for Aeronautics
#'   Technical Note. NACA-TN-902.
#'
#' @seealso [synthesize_ramberg_osgood()] for creating data with a given exponent.
#'
#' @param slope Slope in the linear region.
#'
#' @param yield.y y-value at yield point, i.e. at a plastic deformation of
#'   `yield.xp`.
#'
#' @param yield.xp Plastic deformation at yield point. Defaults to 0.002.
#'
#' @param ultimate.y Maximum y-value in the post-linear region.
#'
#' @param ultimate.x Maximum x-value in the post-linear region (dimensionless,
#'   i.e. not in percent, when data is to be converted).
#'
#' @param offset Value of y-offset, i.e. a constant error of the y-values.
#'
#' @param preload The recording starts when this y-value is reached, and x is zero
#'   at this point. Give without `offset`.
#'
#' @param toe.start.y Intersection of toe-region with y-axis (before adding an
#'   offset).
#'
#' @param toe.start.slope Initial slope of toe region.
#'
#' @param toe.end.y End of toe region. Without a toe region, when set to 0.
#'
#' @param enob.x Effective number of bits for the synthetic data x-range. Used
#'   for quantization, i.e. x-values will have `2^enob.x` levels. Will also
#'   determine the number of points in the returned data, when `n.points` is not
#'   given.
#'
#' @param enob.y Effective number of bits for the synthetic data y-range. Used
#'   for quantization, i.e. y-values will have `2^enob.y` levels.
#'
#' @param enob.x_FS,enob.y_FS Deprecated, without any effect. The resolution is
#'   solely determined by `enob.x` and `enob.y`.
#'
#' @param enob.x_noise,enob.y_noise Add noise to the data. Give the number of
#'   bits affected by noise: normally distributed noise with a standard
#'   deviation of `2^enob_noise - 1` quantization levels is added before
#'   quantization.
#'
#' @param x.name Name for x-values. Defaults to `"strain"`.
#'
#' @param y.name Name for y-values. Defaults to `"stress"`.
#'
#' @param x.unit Unit for x-values. Can be `NULL`.
#'
#' @param y.unit Unit for y-values. Can be `NULL`. Defaults to `"MPa"`.
#'
#' @param n.points Number of points in the returned data. Defaults to
#'   `2^enob.x`.
#'
#' @param definition.parameters Definition of stress and strain for the material
#'   parameters, i.e. slope, yield, and ultimate values. Either `"engineering"`
#'   (e.g. from a data sheet) or `"true"` (e.g. from a material model for finite
#'   element analysis).
#'
#' @param definition.output Definition of stress and strain for the returned
#'   data, either `"engineering"` or `"true"`.
#'
#' @param nu Poisson's ratio used for converting between both definitions, see
#'   [engineering_to_true()].
#'
#' @section Measurement model:
#'   Sensors measure engineering values. So toe region, noise, offset, and
#'   quantization are applied to engineering values, regardless of the
#'   definitions chosen for parameters and output. Points are equidistant in
#'   (error-free) engineering strain. Noise in x- and y-values is independent and
#'   values are given in the order of recording. Thus, x-values may decrease
#'   between points, when noise is added.
#'
#'   No necking is modeled: `ultimate.x` is the strain at ultimate stress.
#'
#' @returns A data.frame with the synthetic data. Units (when provided) are
#'   given as variable labels.
#'
#' @examples
#' # Synthesize a test record resembling EN AW-6060-T66
#' Al_6060_T66 <- synthesize_test_data(
#'   slope = 69000,
#'   yield.y = 160,
#'   ultimate.y = 215,
#'   ultimate.x = 0.08
#' )
#'
#' plot(
#'   x = Al_6060_T66$strain, y = Al_6060_T66$stress,
#'   type = "l",
#'   xlab = "strain", ylab = "stress (in MPa)"
#' )
#'
#' # the same material in terms of true stress and strain
#' Al_6060_T66.true <- synthesize_test_data(
#'   slope = 69000,
#'   yield.y = 160,
#'   ultimate.y = 215,
#'   ultimate.x = 0.08,
#'   definition.output = "true"
#' )
#'
#' @export
synthesize_test_data <- function(slope, yield.y, yield.xp = 0.002,
                                 ultimate.y, ultimate.x, offset = 0,
                                 toe.start.y = 0, toe.start.slope = slope, toe.end.y = 0,
                                 enob.x = 14, enob.y = 14, enob.x_FS = NULL, enob.y_FS = NULL,
                                 enob.x_noise = 0, enob.y_noise = 0,
                                 x.name = "strain", y.name = "stress",
                                 x.unit = NULL, y.unit = "MPa",
                                 n.points = NULL,
                                 definition.parameters = c("engineering", "true"),
                                 definition.output = c("engineering", "true"),
                                 nu = 0.5, preload = 0) {
  definition.parameters <- match.arg(definition.parameters)
  definition.output <- match.arg(definition.output)

  # check parameters
  if (!is.null(enob.x_FS) || !is.null(enob.y_FS)) {
    warning("enob.x_FS and enob.y_FS are deprecated and do not have any effect.",
      call. = FALSE
    )
  }
  if (any(c(slope, yield.y, yield.xp, ultimate.y, ultimate.x) <= 0)) {
    stop("slope, yield, and ultimate values must be positive.", call. = FALSE)
  }
  if (ultimate.y <= yield.y) {
    stop("ultimate.y must be larger than yield.y.", call. = FALSE)
  }
  if (ultimate.x <= ultimate.y / slope + yield.xp) {
    stop("ultimate.x is too small: plastic strain at ultimate.y must exceed yield.xp.",
      call. = FALSE
    )
  }

  # Ramberg-Osgood coefficient (inverse of strain hardening exponent)
  # from plastic strain at ultimate stress
  ef <- ultimate.x - ultimate.y / slope
  exponent <- log(ef / yield.xp) / log(ultimate.y / yield.y)

  synthesize_record(
    slope = slope, yield.y = yield.y, yield.xp = yield.xp,
    exponent = exponent, ultimate.y = ultimate.y, offset = offset,
    toe.start.y = toe.start.y, toe.start.slope = toe.start.slope,
    toe.end.y = toe.end.y, enob.x = enob.x, enob.y = enob.y,
    enob.x_noise = enob.x_noise, enob.y_noise = enob.y_noise,
    x.name = x.name, y.name = y.name, x.unit = x.unit, y.unit = y.unit,
    n.points = n.points, definition.parameters = definition.parameters,
    definition.output = definition.output, nu = nu, preload = preload
  )
}

#' @title Synthesize Test Data from Ramberg-Osgood Parameters
#'
#' @description Synthesize Test Data by Ramberg-Osgood equation, when the exponent
#'   is known, e.g. from [fit_ramberg_osgood()]. See [synthesize_test_data()] for
#'   creating data from ultimate stress and strain as given in data sheets.
#'
#' @details Hill's formulation of the Ramberg-Osgood equation is used:
#'
#'   \deqn{\varepsilon = \frac{\sigma}{E} +
#'   \varepsilon_{y}\cdot\left(\frac{\sigma}{\sigma_{y}}\right)^n}{
#'   strain = stress/slope + yield.xp * (stress/yield.y)^exponent}
#'
#'   The original formulation by Ramberg and Osgood uses the constant \eqn{K}
#'   instead of a yield point:
#'
#'   \deqn{\varepsilon = \frac{\sigma}{E} +
#'   K\cdot\left(\frac{\sigma}{E}\right)^n}{
#'   strain = stress/slope + K * (stress/slope)^exponent}
#'
#'   Give either `yield.y` or `K`.
#'
#'   The equation can also be used to create force-displacement data of bending
#'   tests. In this case, `slope` is the stiffness, `yield.y` the force at yield,
#'   and `yield.xp` the plastic displacement at yield, e.g. 0.002 times the center
#'   span as given in ASTM F382 for four-point bending. Definitions of stress and
#'   strain do not apply.
#'
#' @inheritSection synthesize_test_data Measurement model
#' @inherit synthesize_test_data references note
#' @inheritParams synthesize_test_data
#'
#' @param exponent Exponent \eqn{n} of the Ramberg-Osgood equation (inverse of the
#'   strain hardening exponent).
#'
#' @param ultimate.x,ultimate.y Maximum of the data. Give either the x- or the
#'   y-value.
#'
#' @param K Constant of the original formulation. Can be given instead of
#'   `yield.y`.
#'
#' @param ... Parameters for simulating the measurement are passed to
#'   [synthesize_test_data()]: `offset`, `toe.start.y`, `toe.start.slope`,
#'   `toe.end.y`, `enob.x`, `enob.y`, `enob.x_noise`, `enob.y_noise`, `x.name`,
#'   `y.name`, `x.unit`, `y.unit`, `n.points`, `definition.parameters`,
#'   `definition.output`, `nu`, and `preload`.
#'
#' @seealso [fit_ramberg_osgood()] for getting the parameters from a test record.
#'
#' @returns A data.frame with the synthetic data. Units (when provided) are
#'   given as variable labels.
#'
#' @examples
#' # Synthesize a test record resembling EN AW-6060-T66, add some noise
#' Al_6060_T66 <- synthesize_ramberg_osgood(
#'   slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08,
#'   enob.y_noise = 3
#' )
#'
#' plot(
#'   x = Al_6060_T66$strain, y = Al_6060_T66$stress,
#'   type = "l",
#'   xlab = "strain", ylab = "stress (in MPa)"
#' )
#'
#' # force-displacement data of a four-point bending test (center span: 34 mm)
#' plate <- synthesize_ramberg_osgood(
#'   slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
#'   yield.xp = 0.002 * 34,
#'   x.name = "displacement", y.name = "force", x.unit = "mm", y.unit = "N"
#' )
#'
#' @export
synthesize_ramberg_osgood <- function(slope, yield.y = NULL, exponent,
                                      ultimate.x = NULL, ultimate.y = NULL,
                                      yield.xp = 0.002, K = NULL, ...) {
  # check parameters
  if (is.null(yield.y) == is.null(K)) {
    stop("Give either yield.y or K.", call. = FALSE)
  }
  if (is.null(ultimate.x) == is.null(ultimate.y)) {
    stop("Give either ultimate.x or ultimate.y.", call. = FALSE)
  }
  if (any(c(slope, yield.y, yield.xp, ultimate.y, ultimate.x, K) <= 0)) {
    stop("slope, yield, and ultimate values must be positive.", call. = FALSE)
  }
  if (exponent <= 1) {
    stop("exponent must be larger than 1.", call. = FALSE)
  }

  # convert from the original formulation
  if (is.null(yield.y)) {
    yield.y <- slope * (yield.xp / K)^(1 / exponent)
  }

  # find y at the end of the data: both the elastic and the plastic part alone
  # would give a larger y-value
  if (is.null(ultimate.y)) {
    upper <- min(slope * ultimate.x, yield.y * (ultimate.x / yield.xp)^(1 / exponent))
    ultimate.y <- stats::uniroot(
      function(y) y / slope + yield.xp * (y / yield.y)^exponent - ultimate.x,
      lower = 0, upper = upper, tol = .Machine$double.eps * upper
    )$root
  }

  # use defaults of synthesize_test_data() for simulating the measurement
  measurement <- list(...)
  available <- setdiff(names(formals(synthesize_record)), c(
    "slope", "yield.y", "yield.xp", "exponent", "ultimate.y"
  ))
  unknown <- setdiff(names(measurement), available)
  if (length(unknown) > 0 || length(measurement) != sum(names(measurement) != "")) {
    stop("Unknown parameters: ", paste(unknown, collapse = ", "), call. = FALSE)
  }

  do.call(synthesize_record, c(list(
    slope = slope, yield.y = yield.y, yield.xp = yield.xp,
    exponent = exponent, ultimate.y = ultimate.y
  ), measurement))
}

#' Synthesize a test record
#'
#' @description
#' Common part of synthesize_test_data() and synthesize_ramberg_osgood(): create
#' the curve and simulate the measurement. Defaults have to be the same as in
#' synthesize_test_data().
#'
#' @noRd
synthesize_record <- function(slope, yield.y, yield.xp, exponent, ultimate.y,
                              offset = 0, toe.start.y = 0,
                              toe.start.slope = slope, toe.end.y = 0,
                              enob.x = 14, enob.y = 14,
                              enob.x_noise = 0, enob.y_noise = 0,
                              x.name = "strain", y.name = "stress",
                              x.unit = NULL, y.unit = "MPa",
                              n.points = NULL,
                              definition.parameters = c("engineering", "true"),
                              definition.output = c("engineering", "true"),
                              nu = 0.5, preload = 0) {
  definition.parameters <- match.arg(definition.parameters)
  definition.output <- match.arg(definition.output)

  if (is.null(n.points)) {
    n.points <- ceiling(2^enob.x)
  }

  # get the ideal material curve and convert to engineering values
  y <- seq(0, ultimate.y, length.out = max(n.points, 2^14))
  curve <- data.frame(
    "strain" = y / slope + yield.xp * (y / yield.y)^exponent,
    "stress" = y
  )
  if (definition.parameters == "true") {
    curve <- true_to_engineering(curve$strain, curve$stress, nu = nu)
  }
  material.sfun <- stats::splinefun(curve$strain, curve$stress,
    method = "monoH.FC"
  )

  # add a toe region by a cubic Hermite spline, starting at x = 0 and merging
  # into the material curve at toe.end.y with a common slope
  toe.end.x <- 0
  toe.sfun <- NULL
  curve.rising <- curve[seq_len(which.max(curve$stress)), ]
  if (toe.end.y > 0) {
    if (toe.start.y >= toe.end.y || toe.end.y >= max(curve$stress)) {
      stop("toe.end.y must be between toe.start.y and the maximum of the data.",
        call. = FALSE
      )
    }
    toe.end.x <- stats::approx(curve.rising$stress, curve.rising$strain, xout = toe.end.y)$y
    toe.sfun <- stats::splinefunH(
      x = c(0, toe.end.x),
      y = c(toe.start.y, toe.end.y),
      m = c(toe.start.slope, material.sfun(toe.end.x, deriv = 1))
    )
  } else if (toe.start.y != 0) {
    warning("toe.start.y is ignored, as toe.end.y is not given.", call. = FALSE)
  }
  record.fun <- function(x) {
    y <- material.sfun(x)
    toe <- x < toe.end.x
    if (any(toe)) y[toe] <- toe.sfun(x[toe])
    y
  }

  # find start of the recording
  x.max <- max(curve$strain)
  x.start <- 0
  if (preload > 0) {
    if (preload >= max(curve$stress)) {
      stop("preload must be smaller than the maximum of the data.", call. = FALSE)
    }
    if (preload > record.fun(0)) {
      x.start <- stats::uniroot(
        function(x) record.fun(x) - preload,
        lower = 0, upper = max(curve.rising$strain),
        tol = .Machine$double.eps * x.max
      )$root
    }
  }

  # equidistant strain
  x <- seq(from = x.start, to = x.max, length.out = n.points)
  y <- record.fun(x)
  toe <- x < toe.end.x
  if (toe.end.y > 0 && x.start < toe.end.x) {
    if (sum(toe) <= 2) {
      warning("Toe-region is not feasible. (Too little data...)", call. = FALSE)
      y <- material.sfun(x)
    } else if (any(diff(y[toe]) < 0)) {
      warning("Toe-region is not monotonic for the given parameters.", call. = FALSE)
    }
  }
  x <- x - x.start
  x.max <- x.max - x.start

  # simulate the measurement: add noise and offset, limit the resolution
  digitize <- function(value, range, enob, enob.noise, offset = 0) {
    resolution <- range / (2^enob - 1)
    value <- value + offset +
      stats::rnorm(length(value), sd = (2^enob.noise - 1) * resolution)
    round(value / resolution) * resolution
  }
  x <- digitize(x, x.max, enob.x, enob.x_noise)
  y <- digitize(y, max(curve$stress), enob.y, enob.y_noise, offset)

  # assemble data, possibly convert to true values
  result <- if (definition.output == "true") {
    engineering_to_true(x, y, nu = nu)
  } else {
    data.frame("strain" = x, "stress" = y)
  }

  # set labels and names
  result %>%
    labelled::set_variable_labels(
      .labels = list("strain" = x.unit, "stress" = y.unit)) %>%
    magrittr::set_names(c(x.name, y.name))
}
