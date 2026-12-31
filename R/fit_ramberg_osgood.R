#' @title Find Yield Point and Exponent by Ramberg-Osgood Fitting
#'
#' @description Fit the Ramberg-Osgood equation in the formulation of Hill to a
#'   test record to get the yield point and the exponent \eqn{n}. The slope of the
#'   linear region is determined by [sdar()] beforehand.
#'
#' @details The Ramberg-Osgood equation in the formulation of Hill is
#'
#'   \deqn{\varepsilon = \frac{\sigma}{E} +
#'   \varepsilon_{y}\cdot\left(\frac{\sigma}{\sigma_{y}}\right)^n}{
#'   strain = stress/E + offset * (stress/yield.y)^n}
#'
#'   with the slope \eqn{E}, the yield point \eqn{\sigma_{y}} at a plastic
#'   deformation of \eqn{\varepsilon_{y}} (parameter `offset`), and the exponent
#'   \eqn{n}. Thus, the logarithm of stress is a linear function of the logarithm
#'   of the plastic deformation:
#'
#'   \deqn{\ln(\sigma) = \frac{1}{n}\cdot
#'   \ln\left(\frac{\varepsilon_{plastic}}{\varepsilon_{y}}\right) +
#'   \ln(\sigma_{y})}{log(stress) = 1/n * log(plastic/offset) + log(yield.y)}
#'
#'   Slope and intercept are found by a robust linear regression ([MASS::rlm()])
#'   for all points with a plastic deformation within `interval * offset`. Data
#'   below the fit range of the linear region and beyond the maximum of y is not
#'   used. Finding the constants by linear regression of logarithmic values was
#'   already suggested by Ramberg and Osgood, see also Gabauer (2000).
#'
#'   The exponent describes the hardening in the vicinity of the yield point and
#'   depends on the range used for fitting, as the Ramberg-Osgood equation is an
#'   approximation. It is also sensitive to noise when the range is narrow. Use a
#'   wider `interval`, e.g. `c(0.5, 2)`, for noisy data. When the behavior at larger
#'   strains is of interest, set `interval.exponent` only: The yield point is found
#'   within `interval` as before. The exponent is then found by a robust linear
#'   regression through this yield point for all points with a plastic deformation
#'   within `interval.exponent * offset`.
#'
#'   A warning is given when the exponent cannot be determined, i.e. when no
#'   hardening is found or when there are less than five points within the range. The
#'   exponent is `NA` in this case. With less than five points within `interval`,
#'   only the yield point by the conventional offset method is available.
#'
#'   The intercept of the linear region (e.g. caused by a preload or a toe region)
#'   is considered by shifting the x-values, i.e. y-values are assumed to be
#'   correct. If y-values have an offset instead (e.g. as the load cell was not
#'   tared), subtract it beforehand.
#'
#' @section Tensile and bending tests:
#'   For tensile tests, use stress and strain and the default `offset` of 0.002.
#'
#'   For bending tests, force and displacement can be used. Set `offset` to the
#'   displacement at yield, e.g. to 0.002 times the center span as given in ASTM
#'   F382 for four-point bending of metallic bone plates. The results then
#'   describe the structure and are not parameters of the material: stress is not
#'   distributed homogeneously and the linear relation of force and stress does
#'   not hold after the onset of yielding.
#'
#' @inheritSection sdar Engineering vs. true stress and strain
#'
#' @section Material model for finite element analysis:
#'   Finite element software typically requires a material model in true stress and
#'   strain. Fit engineering values and convert the fitted curve afterwards:
#'   1. Fit the Ramberg-Osgood equation to engineering values. Data is fitted as is
#'      by default. If the data is given in true values, set
#'      `definition.data = "true"` and `definition.fit = "engineering"` to have it
#'      converted before the fit.
#'   2. Calculate points of the fitted curve and convert them by
#'      [engineering_to_true()], see the examples.
#'
#'   Do not use yield point and exponent from engineering values as parameters of
#'   the curve in true values. A curve with a constant exponent \eqn{n} in
#'   engineering values does not have a constant exponent in true values: its
#'   reciprocal is approx. \eqn{1/n} plus the plastic strain.
#'
#'   True values can be fitted directly as well (`definition.fit = "true"`). The
#'   resulting curve is nearly the same in the vicinity of the yield point, but
#'   differs at larger strains. The linear region of very soft metals might not be
#'   found in true values.
#'
#'   See `vignette("material_parameters", package = "sdarr")` for creating the input
#'   for finite element software.
#'
#' @references Hill, H. N. (1944). Determination of stress-strain relations from
#'   "offset" yield strength values. Technical Note No. 927, National Advisory
#'   Committee For Aeronautics, Washington DC.
#'
#' @references Ramberg, W., & Osgood, W. R. (1943). Description of stress-strain
#'   curves by three parameters. Technical Note No. 902, National Advisory
#'   Committee For Aeronautics, Washington DC.
#'
#' @references Gabauer, W. (2000). The determination of uncertainties of
#'   Ramberg-Osgood parameters (from a tensile test). UNCERT COP 17, Standards
#'   Measurement & Testing Project No. SMT4-CT97-2165.
#'
#' @references Standard Specification and Test Method for Metallic Bone Plates
#'   (ASTM F382-14). (2014). \doi{10.1520/F0382-14}
#'
#' @inheritParams sdar
#'
#' @param offset Plastic deformation at the yield point. Defaults to 0.002, i.e.
#'   0.2% strain. Give in units of x.
#'
#' @param interval Range of plastic deformation used for fitting, given as
#'   multiples of `offset`.
#'
#' @param interval.exponent Range of plastic deformation used for finding the
#'   exponent, given as multiples of `offset`. Defaults to `interval`, i.e. yield
#'   point and exponent are found by the same linear regression.
#'
#' @param sdar.result Result of [sdar()] or [sdar_downsample()]
#'   for the same data. [sdar()] will be run when not given.
#'
#' @param ... <[`dynamic-dots`][rlang::dyn-dots]> Pass additional parameters to
#'   [sdar()], e.g. `nu`, `strain.scale`, `smooth`, `edition`, or `y.min` and `y.max`
#'   (limits for finding the linear region only).
#'
#' @seealso [synthesize_ramberg_osgood()] for creating synthetic data from the
#'   parameters of the Ramberg-Osgood equation.
#'
#' @returns A list containing
#'   * `ramberg_osgood`: a data.frame with the yield point (`yield.y`), the
#'     exponent (`exponent`), the constant `K` of the original formulation by
#'     Ramberg and Osgood, `slope`, `intercept`, `offset`, the yield point by the
#'     conventional offset method (`yield.y.offset`, the first intersection of the
#'     data with the shifted elastic line, `NA` when there is none), the residual
#'     standard deviation of the fit for the yield point (`residual.sd`, relative to
#'     y), the number of points used for the yield point (`Num.Obs.fit`) and for the
#'     exponent (`Num.Obs.exponent`), and the definition of stress and strain,
#'   * `fun`: the fitted equation as function of y, returning x,
#'   * `plots`: a list containing the crated plot functions,
#'   * `sdar`: the result of the SDAR algorithm.
#'
#' @examples
#' # Synthesize a test record resembling EN AW-6060-T66
#' Al_6060_T66 <- synthesize_ramberg_osgood(
#'   slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08
#' )
#'
#' result <- fit_ramberg_osgood(Al_6060_T66, strain, stress)
#'
#' # predict strain from stress
#' result$fun(c(50, 160, 200))
#'
#' # points of the curve in true stress and strain for finite element analysis,
#' # fun(0) is the strain at zero stress, e.g. caused by a preload
#' stress <- c(50, 100, 150, 160, 180, 200)
#' engineering_to_true(result$fun(stress) - result$fun(0), stress)
#'
#' # use a wider range for the exponent only
#' fit_ramberg_osgood(Al_6060_T66, strain, stress,
#'   interval.exponent = c(0.5, 10), plot = FALSE
#' )$ramberg_osgood
#'
#' # four-point bending test (force and displacement) with a center span of 34 mm
#' plate <- synthesize_ramberg_osgood(
#'   slope = 49, yield.y = 131, exponent = 10.6, ultimate.y = 190,
#'   yield.xp = 0.002 * 34, preload = 5,
#'   x.name = "displacement", y.name = "force", x.unit = "mm", y.unit = "N"
#' )
#' fit_ramberg_osgood(plate, displacement, force, offset = 0.002 * 34)$ramberg_osgood
#'
#' @export
fit_ramberg_osgood <- function(data, x, y,
                               verbose = TRUE,
                               plot = TRUE,
                               offset = 0.002,
                               interval = c(0.8, 1.25),
                               interval.exponent = interval,
                               sdar.result = NULL,
                               ...,
                               definition.data = "unspecified",
                               definition.fit = definition.data) {
  if (!is.numeric(offset) || length(offset) != 1 || is.na(offset) || offset <= 0) {
    stop("offset must be a positive number.", call. = FALSE)
  }
  check_interval(interval, "interval")
  check_interval(interval.exponent, "interval.exponent")

  x <- rlang::enquo(x)
  y <- rlang::enquo(y)
  dots <- rlang::list2(...)
  smooth <- if (is.null(dots$smooth)) 0 else dots$smooth
  dots$smooth <- NULL
  edition <- if (is.null(dots$edition)) "2025" else dots$edition
  y.min <- dots$y.min
  y.max <- dots$y.max
  dots[c("edition", "y.min", "y.max")] <- NULL

  # find slope and intercept of the linear region
  if (is.null(sdar.result)) {
    sdar.result <- sdar(data, !!x, !!y,
      verbose = verbose, plot = FALSE, !!!dots,
      definition.data = definition.data, definition.fit = definition.fit,
      smooth = smooth, y.min = y.min, y.max = y.max, edition = edition
    )
  } else if (is.null(sdar.result$sdar$definition)) {
    stop("sdar.result must be a result of sdar() or sdar_downsample().",
      call. = FALSE
    )
  } else if (sdar.result$sdar$definition != definition.fit) {
    stop("sdar.result was determined for ", sdar.result$sdar$definition,
      " values, but definition.fit is ", definition.fit, ".",
      call. = FALSE
    )
  }

  slope <- as.numeric(sdar.result$sdar$finalSlope)
  intercept <- as.numeric(sdar.result$sdar$trueIntercept)
  y.lowerBound <- as.numeric(sdar.result$sdar$y.lowerBound)

  # get data using the same definition
  input <- prepare_input(data, x, y, dots, definition.data, definition.fit,
    verbose = FALSE, plot = plot
  )

  # use data between the linear region and the maximum only, get deformation
  record <- input$prepared_data |>
    utils::head(which.max(input$prepared_data$y.data)) |>
    dplyr::mutate("x.plastic" = .data$x.data - (.data$y.data - intercept) / slope)

  # conventional offset method: first intersection with the shifted elastic line
  yield.y.offset <- offset_yield(record, y.lowerBound, offset)

  # robust linear regression for yield point and exponent
  used <- plastic_range(record, y.lowerBound, offset, interval)
  used.exponent <- plastic_range(record, y.lowerBound, offset, interval.exponent)
  fit <- regress_ramberg_osgood(
    used, used.exponent, identical(interval, interval.exponent)
  )

  if (is.na(fit$yield.y)) {
    reason <- paste0(
      "There are only ", nrow(used), " points with a plastic deformation between ",
      signif(interval[1] * offset, 4), " and ", signif(interval[2] * offset, 4),
      ". Check offset or widen the interval."
    )
    if (is.na(yield.y.offset)) {
      stop("Data is unfit for processing. ", reason, call. = FALSE)
    }
    warning("The yield point is given by the offset method only. ", reason, call. = FALSE)
  } else if (is.na(fit$exponent)) {
    warning("The exponent cannot be determined: ",
      if (nrow(used.exponent) < 5) {
        paste0("only ", nrow(used.exponent), " points")
      } else {
        "no hardening behavior found"
      },
      " for a plastic deformation between ",
      signif(interval.exponent[1] * offset, 4), " and ",
      signif(interval.exponent[2] * offset, 4),
      if (identical(interval, interval.exponent)) {
        ". Widen the interval, e.g. interval = c(0.5, 2) for noisy data."
      } else {
        ". Widen interval.exponent."
      },
      call. = FALSE
    )
  }
  yield.y <- fit$yield.y
  exponent <- fit$exponent

  results <- data.frame(
    "yield.y" = yield.y,
    "exponent" = exponent,
    "K" = offset * (slope / yield.y)^exponent,
    "slope" = slope,
    "intercept" = intercept,
    "offset" = offset,
    "yield.y.offset" = yield.y.offset,
    "residual.sd" = fit$residual.sd,
    "Num.Obs.fit" = nrow(used),
    "Num.Obs.exponent" = nrow(used.exponent),
    "definition" = definition.fit
  ) |>
    set_units(.labels = list(
      "yield.y" = input$otr.info$y$unit,
      "slope" = get_unit(sdar.result$sdar$finalSlope),
      "intercept" = input$otr.info$y$unit,
      "offset" = input$otr.info$x$unit,
      "yield.y.offset" = input$otr.info$y$unit,
      "residual.sd" = "(relative to y)",
      "Num.Obs.fit" = "(points used for fitting)",
      "Num.Obs.exponent" = "(points used for the exponent)"
    ))

  # the fitted equation
  ro.fun <- carrier::crate(
    function(y) {
      sign(y) * offset * (abs(y) / yield.y)^exponent + (y - intercept) / slope
    },
    offset = offset, yield.y = yield.y, exponent = exponent,
    intercept = intercept, slope = slope
  )

  if (verbose) {
    y.unit <- if (is.null(input$otr.info$y$unit)) "" else input$otr.info$y$unit
    message("Ramberg-Osgood fitting:")
    message("      Yield Point:             ", yield.y, " ", y.unit)
    message("      Exponent n:              ", exponent)
    message("      Points used for fitting: ", nrow(used))
    if (!identical(interval, interval.exponent)) {
      message("      Points used for n:       ", nrow(used.exponent))
    }
    message("      Yield Point (offset):    ", yield.y.offset, " ", y.unit, "\n")
  }

  # a point may be used for both, yield point and exponent
  used.all <- record[record$y.data > max(y.lowerBound, 0), ]
  used.all <- used.all[used.all$x.plastic %in% c(used$x.plastic, used.exponent$x.plastic), ]
  plots <- plot_ramberg_osgood(
    record, used.all, results, ro.fun, input$otr.info, c(interval, interval.exponent)
  )
  if (plot) {
    plots$final.fit()
  }

  structure(
    list(
      "ramberg_osgood" = results,
      "fun" = ro.fun,
      "plots" = plots,
      "sdar" = sdar.result
    ),
    class = "sdarr_result"
  )
}

#' Check ranges of plastic deformation given as multiples of the offset
#' @noRd
check_interval <- function(interval, name) {
  if (!is.numeric(interval) || length(interval) != 2 || anyNA(interval) ||
    interval[1] <= 0 || interval[1] >= interval[2]) {
    stop(name, " must give a lower and a larger upper limit.", call. = FALSE)
  }
}

#' Get logarithmic data within a range of plastic deformation
#'
#' @description
#' Only data beyond the lower bound of the linear region is used.
#'
#' @noRd
plastic_range <- function(record, y.lowerBound, offset, interval) {
  record |>
    dplyr::filter(.data$y.data > max(y.lowerBound, 0)) |>
    dplyr::filter(.data$x.plastic > interval[1] * offset) |>
    dplyr::filter(.data$x.plastic <= interval[2] * offset) |>
    dplyr::mutate("x.log" = log(.data$x.plastic / offset)) |>
    dplyr::mutate("y.log" = log(.data$y.data))
}

#' Robust linear regression of the logarithmic data
#'
#' @description
#' The yield point is given by the intercept. The exponent is the reciprocal slope
#' of the same regression or, for a separate range, of a regression through the
#' yield point. Values are NA when they cannot be determined.
#'
#' @noRd
regress_ramberg_osgood <- function(used, used.exponent, same.range) {
  result <- list("yield.y" = NA_real_, "exponent" = NA_real_, "residual.sd" = NA_real_)
  if (nrow(used) < 5) {
    return(result)
  }

  regression <- MASS::rlm(y.log ~ x.log, data = used, maxit = 100)
  y.log.yield <- stats::coef(regression)[[1]]
  result$yield.y <- exp(y.log.yield)
  result$residual.sd <- regression$s
  slope.log <- stats::coef(regression)[[2]]

  if (!same.range) {
    if (nrow(used.exponent) < 5) {
      return(result)
    }
    used.exponent$y.log <- used.exponent$y.log - y.log.yield
    regression <- MASS::rlm(y.log ~ 0 + x.log, data = used.exponent, maxit = 100)
    slope.log <- stats::coef(regression)[[1]]
  }

  # hardening requires an increasing curve with an exponent above 1
  if (is.finite(slope.log) && slope.log > 0 && slope.log < 1) {
    result$exponent <- 1 / slope.log
  }
  result
}

#' Yield point by the offset method
#'
#' @description
#' First intersection of the data (beyond the lower bound of the linear region)
#' with the elastic line shifted by the offset.
#'
#' @noRd
offset_yield <- function(record, y.lowerBound, offset) {
  distance <- record$x.plastic - offset
  valid <- which(record$y.data > y.lowerBound)
  crossing <- valid[distance[valid] >= 0][1]
  if (is.na(crossing) || crossing == 1) {
    return(NA_real_)
  }
  # the previous point is not used and already beyond the line
  if (distance[crossing - 1] >= 0) {
    return(record$y.data[crossing])
  }
  # interpolate between the two points next to the line
  weight <- distance[crossing] / (distance[crossing] - distance[crossing - 1])
  record$y.data[crossing] -
    weight * (record$y.data[crossing] - record$y.data[crossing - 1])
}

#' Create plot functions for Ramberg-Osgood fitting
#'
#' @description
#' Without an exponent, the fitted curve is not shown. Without a linear regression,
#' the yield point by the offset method is shown and there is no plot of the
#' regression.
#'
#' @noRd
plot_ramberg_osgood <- function(record, used, results, ro.fun, otr.info, intervals) {
  label <- function(info) {
    if (is.null(info$unit)) info$name else paste0(info$name, " (", info$unit, ")")
  }
  result <- lapply(
    results[c("yield.y", "exponent", "slope", "intercept", "offset", "yield.y.offset")],
    as.numeric
  )
  has.regression <- !is.na(result$yield.y)
  has.fit <- !is.na(result$exponent)
  yield.y <- if (has.regression) result$yield.y else result$yield.y.offset

  # limit the fitted curve to the range of the data
  data.fit <- data.frame("x.fit" = numeric(0), "y.fit" = numeric(0))
  if (has.fit) {
    y.fit <- seq(0, max(record$y.data), length.out = 200)
    data.fit <- data.frame("x.fit" = ro.fun(y.fit), "y.fit" = y.fit)
    data.fit <- data.fit[data.fit$x.fit <= max(record$x.data), ]
  }

  final.fit <- carrier::crate(
    function(value) {
      plot(
        x = plot.data$x.data, y = plot.data$y.data,
        type = "l", col = "red", lwd = 1.25,
        main = plot.main, xlab = plot.xlab, ylab = plot.ylab,
        ylim = c(0, max(plot.data$y.data))
      )
      graphics::lines(data.fit$x.fit, data.fit$y.fit, col = "darkgrey", lwd = 1.25)
      # elastic line, shifted by the offset
      graphics::abline(a = intercept - slope * offset, b = slope, lty = "dashed")
      graphics::points(yield.x, yield.y, pch = 19)
      shown <- c(TRUE, has.fit, TRUE, TRUE)
      graphics::legend("bottomright",
        legend = c("test record", "Ramberg-Osgood fit", "shifted elastic line", "yield point")[shown],
        col = c("red", "darkgrey", "black", "black")[shown],
        lty = c("solid", "solid", "dashed", NA)[shown], pch = c(NA, NA, NA, 19)[shown], bty = "n"
      )
    },
    plot.data = data.frame("x.data" = record$x.data, "y.data" = record$y.data),
    data.fit = data.fit, has.fit = has.fit,
    slope = result$slope, intercept = result$intercept, offset = result$offset,
    yield.x = (yield.y - result$intercept) / result$slope + result$offset, yield.y = yield.y,
    plot.xlab = label(otr.info$x), plot.ylab = label(otr.info$y),
    plot.main = "Ramberg-Osgood Fit and Yield Point"
  )
  if (!has.regression) {
    return(list("final.fit" = final.fit))
  }

  # all data, which can be given in logarithmic values
  data.log <- record[record$x.plastic > 0 & record$y.data > 0, ]
  height <- if (has.fit) 3 / result$exponent else 0.3
  regression <- carrier::crate(
    function(value) {
      plot(
        x = plot.data$x.log, y = plot.data$y.log,
        type = "l", col = "red", main = plot.main, xlab = plot.xlab, ylab = plot.ylab,
        xlim = plot.xlim, ylim = plot.ylim
      )
      graphics::points(data.used$x.log, data.used$y.log, pch = 20, col = "darkgrey")
      if (has.fit) {
        graphics::abline(a = log(yield.y), b = 1 / exponent)
      }
      graphics::points(0, log(yield.y), pch = 19)
      shown <- c(TRUE, TRUE, has.fit, TRUE)
      graphics::legend("bottomright",
        legend = c("test record", "used data", "robust linear regression", "yield point")[shown],
        col = c("red", "darkgrey", "black", "black")[shown],
        lty = c("solid", NA, "solid", NA)[shown], pch = c(NA, 20, NA, 19)[shown], bty = "n"
      )
    },
    plot.data = data.frame(
      "x.log" = log(data.log$x.plastic / result$offset), "y.log" = log(data.log$y.data)
    ),
    data.used = data.frame(
      "x.log" = log(used$x.plastic / result$offset), "y.log" = log(used$y.data)
    ),
    yield.y = result$yield.y, exponent = result$exponent, has.fit = has.fit,
    plot.xlim = range(-2, 2, 1.2 * log(intervals)),
    plot.ylim = log(result$yield.y) + c(-1, 1) * height,
    plot.xlab = "log(plastic deformation / offset)",
    plot.ylab = paste0("log(", otr.info$y$name, ")"),
    plot.main = "Robust Linear Regression for the Ramberg-Osgood Fit"
  )

  list("final.fit" = final.fit, "regression" = regression)
}
