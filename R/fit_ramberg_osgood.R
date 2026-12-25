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
#'   The exponent describes the hardening in the vicinity of the yield point. Use a
#'   wider `interval`, when the behavior at larger strains is of interest.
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
#'   0.2 % strain. Give in units of x.
#'
#' @param interval Range of plastic deformation used for fitting, given as
#'   multiples of `offset`.
#'
#' @param sdar.result Result of [sdar()], [sdar_downsample()], or [sdar_lazy()]
#'   for the same data. [sdar()] will be run, when not given.
#'
#' @param ... <[`dynamic-dots`][rlang::dyn-dots]> Pass additional parameters to
#'   [sdar()], e.g. `nu`, `strain.scale`, or `smooth`.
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
#'     standard deviation of the fit (`residual.sd`, relative to y), the number of
#'     points used (`Num.Obs.fit`), and the definition of stress and strain,
#'   * `fun`: the fitted equation as function of y, returning x,
#'   * `plots`: a list containing the crated plot-functions,
#'   * `sdar`: the result of the SDAR-algorithm.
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
                               sdar.result = NULL,
                               ...,
                               definition.data = "unspecified",
                               definition.fit = definition.data) {
  if (!is.numeric(offset) || length(offset) != 1 || is.na(offset) || offset <= 0) {
    stop("offset must be a positive number.", call. = FALSE)
  }
  if (!is.numeric(interval) || length(interval) != 2 || anyNA(interval) ||
    interval[1] <= 0 || interval[1] >= interval[2]) {
    stop("interval must give a lower and a larger upper limit.", call. = FALSE)
  }

  x <- rlang::enquo(x)
  y <- rlang::enquo(y)
  dots <- rlang::list2(...)
  smooth <- if (is.null(dots$smooth)) 0 else dots$smooth
  dots$smooth <- NULL

  # find slope and intercept of the linear region
  if (is.null(sdar.result)) {
    sdar.result <- sdar(data, !!x, !!y,
      verbose = verbose, plot = FALSE, !!!dots,
      definition.data = definition.data, definition.fit = definition.fit,
      smooth = smooth
    )
  } else if (is.null(sdar.result$sdar$definition)) {
    stop("sdar.result must be a result of sdar(), sdar_downsample(), or sdar_lazy().",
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
  record <- input$prepared_data %>%
    utils::head(which.max(.$y.data)) %>%
    dplyr::mutate("x.plastic" = .data$x.data - (.data$y.data - intercept) / slope)

  used <- record %>%
    dplyr::filter(.data$y.data > max(y.lowerBound, 0)) %>%
    dplyr::filter(.data$x.plastic > interval[1] * offset) %>%
    dplyr::filter(.data$x.plastic <= interval[2] * offset) %>%
    dplyr::mutate("x.log" = log(.data$x.plastic / offset)) %>%
    dplyr::mutate("y.log" = log(.data$y.data))

  if (nrow(used) < 5) {
    stop("Data is unfit for processing: only ", nrow(used), " points with a ",
      "plastic deformation between ", signif(interval[1] * offset, 4), " and ",
      signif(interval[2] * offset, 4), ". Check offset or widen the interval.",
      call. = FALSE
    )
  }

  # robust linear regression
  regression <- MASS::rlm(y.log ~ x.log, data = used, maxit = 100)
  yield.y <- exp(stats::coef(regression)[[1]])
  exponent <- 1 / stats::coef(regression)[[2]]
  if (!is.finite(exponent) || exponent <= 1) {
    stop("Data can not be described by the Ramberg-Osgood equation: ",
      "no hardening behavior found within the interval.",
      call. = FALSE
    )
  }

  # conventional offset method: first intersection with the shifted elastic line
  yield.y.offset <- offset_yield(record, y.lowerBound, offset)

  results <- data.frame(
    "yield.y" = yield.y,
    "exponent" = exponent,
    "K" = offset * (slope / yield.y)^exponent,
    "slope" = slope,
    "intercept" = intercept,
    "offset" = offset,
    "yield.y.offset" = yield.y.offset,
    "residual.sd" = regression$s,
    "Num.Obs.fit" = nrow(used),
    "definition" = definition.fit
  ) %>%
    labelled::set_variable_labels(.labels = list(
      "yield.y" = input$otr.info$y$unit,
      "slope" = labelled::var_label(sdar.result$sdar$finalSlope),
      "intercept" = input$otr.info$y$unit,
      "offset" = input$otr.info$x$unit,
      "yield.y.offset" = input$otr.info$y$unit,
      "residual.sd" = "(relative to y)",
      "Num.Obs.fit" = "(points used for fitting)"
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
    message("      Yield Point (offset):    ", yield.y.offset, " ", y.unit, "\n")
  }

  plots <- plot_ramberg_osgood(record, used, results, ro.fun, input$otr.info)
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
  # interpolate between the two points next to the line
  weight <- distance[crossing] / (distance[crossing] - distance[crossing - 1])
  record$y.data[crossing] -
    weight * (record$y.data[crossing] - record$y.data[crossing - 1])
}

#' Create plot functions for Ramberg-Osgood fitting
#' @noRd
plot_ramberg_osgood <- function(record, used, results, ro.fun, otr.info) {
  label <- function(info) {
    if (is.null(info$unit)) info$name else paste0(info$name, " (", info$unit, ")")
  }
  result <- lapply(results[c("yield.y", "exponent", "slope", "intercept", "offset")], as.numeric)

  # limit the fitted curve to the range of the data
  y.fit <- seq(0, max(record$y.data), length.out = 200)
  data.fit <- data.frame("x.fit" = ro.fun(y.fit), "y.fit" = y.fit)
  data.fit <- data.fit[data.fit$x.fit <= max(record$x.data), ]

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
      graphics::legend("bottomright",
        legend = c("test record", "Ramberg-Osgood fit", "shifted elastic line", "yield point"),
        col = c("red", "darkgrey", "black", "black"),
        lty = c("solid", "solid", "dashed", NA), pch = c(NA, NA, NA, 19), bty = "n"
      )
    },
    plot.data = data.frame("x.data" = record$x.data, "y.data" = record$y.data),
    data.fit = data.fit,
    slope = result$slope, intercept = result$intercept, offset = result$offset,
    yield.x = ro.fun(result$yield.y), yield.y = result$yield.y,
    plot.xlab = label(otr.info$x), plot.ylab = label(otr.info$y),
    plot.main = "Ramberg-Osgood Fit and Yield Point"
  )

  # all data, which can be given in logarithmic values
  data.log <- record[record$x.plastic > 0 & record$y.data > 0, ]
  regression <- carrier::crate(
    function(value) {
      plot(
        x = plot.data$x.log, y = plot.data$y.log,
        type = "l", col = "red", main = plot.main, xlab = plot.xlab, ylab = plot.ylab,
        xlim = plot.xlim, ylim = plot.ylim
      )
      graphics::points(data.used$x.log, data.used$y.log, pch = 20, col = "darkgrey")
      graphics::abline(a = log(yield.y), b = 1 / exponent)
      graphics::points(0, log(yield.y), pch = 19)
      graphics::legend("bottomright",
        legend = c("test record", "used data", "robust linear regression", "yield point"),
        col = c("red", "darkgrey", "black", "black"),
        lty = c("solid", NA, "solid", NA), pch = c(NA, 20, NA, 19), bty = "n"
      )
    },
    plot.data = data.frame(
      "x.log" = log(data.log$x.plastic / result$offset), "y.log" = log(data.log$y.data)
    ),
    data.used = data.frame("x.log" = used$x.log, "y.log" = used$y.log),
    yield.y = result$yield.y, exponent = result$exponent,
    plot.xlim = c(-2, 2),
    plot.ylim = log(result$yield.y) + c(-3, 3) / result$exponent,
    plot.xlab = "log(plastic deformation / offset)",
    plot.ylab = paste0("log(", otr.info$y$name, ")"),
    plot.main = "Robust Linear Regression for the Ramberg-Osgood Fit"
  )

  list("final.fit" = final.fit, "regression" = regression)
}
