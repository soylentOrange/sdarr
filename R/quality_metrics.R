#' First Data Quality Metric
#'
#' @note Refer to chapter 6.4 in ASTM E3076
#'
#' @description Check for noise and resolution of the normalized data pass the
#' normalized test-data and make sure that x and y are in columns "x.normalized"
#' and "y.normalized"
#'
#' @returns a list with noise metrics for normalized x and y
#'
#' @noRd
check_data_quality.noise <- function(data.normalized,
                                     verbose = FALSE,
                                     warn = TRUE) {
  # calculate noise for x and y (removing the mean does not affect the sd)
  normalized.noise.x <- stats::sd(diff(data.normalized$x.normalized))
  normalized.noise.y <- stats::sd(diff(data.normalized$y.normalized))
  relative.noise.x <- normalized.noise.x / 0.005
  relative.noise.y <- normalized.noise.y / 0.005
  passed.check.noise.x <- ifelse(relative.noise.x <= 1, TRUE, FALSE)
  passed.check.noise.y <- ifelse(relative.noise.y <= 1, TRUE, FALSE)

  # print messages
  if (verbose) {
    message("  Data Quality Metric: Noise")
    message(paste0("      normalized x noise:      ", normalized.noise.x))
    message(paste0("      relative x noise:        ", relative.noise.x))
    message(paste0("      normalized y noise:      ", normalized.noise.y))
    message(paste0("      relative y noise:        ", relative.noise.y, "\n"))
  }


  # Warn in case of excessive noise
  if (warn) {
    if (!passed.check.noise.x) {
      warning(
        paste0(
          "Excessive relative noise for x-values (",
          round(relative.noise.x * 100, 1), " %)\n"
        ),
        call. = FALSE
      )
    }

    if (!passed.check.noise.y) {
      warning(
        paste0(
          "Excessive relative noise for y-values (",
          round(relative.noise.y * 100, 1), " %)\n"
        ),
        call. = FALSE
      )
    }
  }

  # passed all checks for noise?
  passed.check.noise <- passed.check.noise.x && passed.check.noise.y

  # return quality metrics
  list(
    "passed.check" = passed.check.noise,
    "x" = list(
      "Relative_noise" = relative.noise.x,
      "passed.check" = passed.check.noise.x
    ),
    "y" = list(
      "Relative_noise" = relative.noise.y,
      "passed.check" = passed.check.noise.y
    )
  )
}

#' Evaluate the digital resolution of x or y
#'
#' @description
#' Edition 2018 (6.5.4 to 6.5.6): the resolution is the number of the bin with
#' the most values (without the zeroth bin), and should not exceed 3. Otherwise,
#' at most 25 % of the values are allowed in this bin and in the zeroth bin.
#'
#' Edition 2025 (6.5.4 and 6.5.5): the resolution in bits is derived from the most
#' frequent distance of successive non-empty bins, and should be at least 11.
#'
#' @param counts number of values in the bins of the histogram
#' @param samples number of all values
#'
#' @returns a list with the results
#' @noRd
evaluate_resolution <- function(counts, samples, edition = "2018") {
  if (edition == "2018") {
    z <- which.max(utils::tail(counts, -1))
    percent <- counts[c(z + 1, 1)] / samples * 100
    return(list(
      "Relative_resolution" = z / 3,
      "Percent_at_this_resolution" = percent[1],
      "Percent_in_zeroth_bin" = percent[2],
      "passed.check" = z <= 3 || all(percent <= 25)
    ))
  }

  distances <- diff(which(counts > 0))
  # all values are within the same bin, i.e. no limited resolution is visible
  distance <- if (length(distances) == 0) {
    NA_real_
  } else {
    # the smallest distance is used, when several are equally frequent
    as.numeric(which.max(tabulate(distances)))
  }
  bits <- if (is.na(distance)) 12 else 12 - log2(distance)
  list(
    "Relative_resolution" = if (bits > 0) 11 / bits else Inf,
    "Resolution_in_bits" = bits,
    "Distance_of_bins" = distance,
    "passed.check" = bits >= 11
  )
}

#' Second Data Quality Metric
#'
#' @note Refer to chapter 6.5 in ASTM E3076
#'
#' @description Check the digital resolution of the normalized data. Pass the
#' normalized test-data and make sure that x and y are in columns "x.normalized"
#' and "y.normalized"
#'
#' @returns a list with resolution metrics for x and y
#'
#' @noRd
check_data_quality.resolution <- function(data.normalized,
                                          verbose = FALSE,
                                          plot = FALSE,
                                          plotFun = FALSE,
                                          warn = TRUE,
                                          edition = "2018") {
  # The optimum digital resolution, δ (delta.optimal), for the normalized data
  # set is:
  delta.optimal <- 2^-12

  # number of samples after calculation of the second differences (N-2)
  samples <- nrow(data.normalized) - 2

  analyze <- function(axis) {
    # second differences in units of the optimum digital resolution
    values <- abs(diff(data.normalized[[paste0(axis, ".normalized")]],
      differences = 2
    )) / delta.optimal
    breaks <- seq(-.5, max(1, ceiling(max(values))) + 1, 1)
    label <- if (axis == "x") {
      expression(Delta * Delta * x[i] ~ "(binned by " * delta * ")")
    } else {
      expression(Delta * Delta * y[i] ~ "(binned by " * delta * ")")
    }
    histogram <- graphics::hist(values,
      breaks = breaks, plot = plot, xlab = label, warn.unused = FALSE,
      main = paste0("Histogram for assessment of ", axis, "-Resolution")
    )
    list(
      "values" = values, "breaks" = breaks, "label" = label,
      "metric" = evaluate_resolution(histogram$counts, samples, edition)
    )
  }
  x <- analyze("x")
  y <- analyze("y")

  # print messages
  if (verbose) {
    message("  Data Quality Metric: Digital Resolution")
    message(paste0("      Relative x-Resolution:   ", x$metric$Relative_resolution))
    message(paste0("      Relative y-Resolution:   ", y$metric$Relative_resolution, "\n"))
  }

  # Warn in case of insufficient resolution
  if (warn) {
    for (axis in c("x", "y")) {
      metric <- if (axis == "x") x$metric else y$metric
      if (!metric$passed.check) {
        warning("Relative digital resolution of ", axis,
          "-values might be insufficient (",
          round(metric$Relative_resolution * 100, 1), " %)\n",
          call. = FALSE
        )
      }
    }
  }

  # assemble quality metrics
  results <- list(
    "passed.check" = x$metric$passed.check && y$metric$passed.check,
    "x" = x$metric,
    "y" = y$metric
  )

  # add plots if requested
  if (plotFun) {
    hist.x <- carrier::crate(
      function(value) {
        graphics::hist(
          x = ddx.scaled,
          breaks,
          main = plot.main,
          xlab = plot.xlab
        )
      },
      breaks = x$breaks,
      ddx.scaled = x$values,
      plot.main = "Histogram for assessment of x-Resolution",
      plot.xlab = x$label
    )

    hist.y <- carrier::crate(
      function(value) {
        graphics::hist(
          x = ddy.scaled,
          breaks,
          main = plot.main,
          xlab = plot.xlab
        )
      },
      breaks = y$breaks,
      ddy.scaled = y$values,
      plot.main = "Histogram for assessment of y-Resolution",
      plot.xlab = y$label
    )

    results$plots <- list("hist.x" = hist.x, "hist.y" = hist.y)
  }

  # return results
  results
}


#' Data Quality Metrics
#'
#' @note
#' Refer to chapters 6.4 & 6.5 in ASTM E3076
#'
#' @description
#' Check for noise and resolution of the normalized data
#'
#' @noRd
check_data_quality <- function(data.normalized,
                               verbose = FALSE,
                               plot = FALSE,
                               plotFun = FALSE,
                               warn = TRUE,
                               edition = "2018") {
  # get and check data quality metrics
  list(
    "Num.Obs.normalized" = nrow(data.normalized),
    "digitalResolution" = check_data_quality.resolution(data.normalized,
      verbose = verbose,
      plot = plot,
      plotFun = plotFun,
      warn = warn,
      edition = edition
    ),
    "Noise" = check_data_quality.noise(data.normalized,
      verbose = verbose,
      warn = warn
    )
  ) %>%
    {
      results <- .
      list(
        "passed.check" = results[["digitalResolution"]][["passed.check"]] && results[["Noise"]][["passed.check"]]
      ) %>% append(results)
    }
}

# simplified version of check_data_quality, will return only the (boolean)
# result of the checks
check_data_quality.lazy <- function(data.normalized, edition = "2018") {
  # satisfy pipe addiction...
  `%>%` <- magrittr::`%>%`

  # get and check both data quality metrics
  digitalResolution <- check_data_quality.resolution(data.normalized,
    warn = FALSE,
    edition = edition
  )
  Noise <- check_data_quality.noise(data.normalized,
    warn = FALSE
  )

  list(
    "passed.check" = digitalResolution$passed.check && Noise$passed.check,
    "passed.check.resolution.x" = digitalResolution$x$passed.check,
    "passed.check.resolution.y" = digitalResolution$y$passed.check,
    "passed.check.noise.x" = Noise$x$passed.check,
    "passed.check.noise.y" = Noise$y$passed.check
  )
}


#' Fit Quality Metrics
#'
#' @note
#' Refer to chapters 6.7 & 6.8 in ASTM E3076
#'
#' @description
#' Check for curvature in the vicinity of the fit range
#'
#' @noRd
check_fit_quality <- function(data.normalized,
                              fit,
                              verbose = FALSE,
                              plot = FALSE,
                              plotFun = FALSE,
                              warn = TRUE) {
  # shorthands for slope and intercept
  m <- fit[["m"]]
  b <- fit[["b"]]

  # filter data for analysis
  data.filtered <- data.normalized %>%
    dplyr::filter(dplyr::between(
      .data[["otr.idx"]],
      fit[["otr.idx.start"]],
      fit[["otr.idx.end"]]
    )) %>%
    dplyr::mutate("y.residual" = .data[["y.normalized"]] -
      (m * .data[["x.normalized"]] + b))

  # find range of data in normalized x and y
  x.min <- data.filtered$x.normalized %>% min()
  x.max <- data.filtered$x.normalized %>% max()
  x.range <- x.max - x.min
  y.min <- data.filtered$y.normalized %>% min()
  y.max <- data.filtered$y.normalized %>% max()
  y.range <- y.max - y.min

  # check slope of residuals in outer quartiles
  allowable_residual_slope <- m * 0.05

  data.first_quartile <- data.filtered %>%
    dplyr::filter(.data$x.normalized <= (x.min + 0.25 * x.range))

  slope.first_quartile <- stats::.lm.fit(
    cbind(1, data.first_quartile$x.normalized),
    data.first_quartile$y.residual
  )$coefficients[2]

  data.fourth_quartile <- data.filtered %>%
    dplyr::filter(.data$x.normalized >= (x.min + 0.75 * x.range))

  slope.fourth_quartile <- stats::.lm.fit(
    cbind(1, data.fourth_quartile$x.normalized),
    data.fourth_quartile$y.residual
  )$coefficients[2]

  # Assemble first fit quality metrics
  number_of_points.first_quartile <- nrow(data.first_quartile)
  residual_slope.first_quartile <- slope.first_quartile
  relative_residual_slope.first_quartile <- slope.first_quartile / allowable_residual_slope
  check.passed.first_quartile <- ifelse(number_of_points.first_quartile >= 5,
    ifelse(abs(relative_residual_slope.first_quartile) <= 1, TRUE, FALSE),
    FALSE
  )

  number_of_points.fourth_quartile <- nrow(data.fourth_quartile)
  residual_slope.fourth_quartile <- slope.fourth_quartile
  relative_residual_slope.fourth_quartile <- slope.fourth_quartile / allowable_residual_slope
  check.passed.fourth_quartile <- ifelse(number_of_points.fourth_quartile >= 5,
    ifelse(abs(relative_residual_slope.fourth_quartile) <= 1, TRUE, FALSE),
    FALSE
  )

  # Assemble second fit quality metrics
  normalized_y_range <- y.range
  relative_fit_range <- 0.4 / y.range
  check.passed.relative_fit_range <- ifelse(relative_fit_range > 1, FALSE, TRUE)

  # print messages
  if (verbose) {
    message("  Fit Quality Metric: Curvature")
    message("    1st Quartile")
    message(paste0(
      "      Number of Points:         ",
      number_of_points.first_quartile
    ))
    message(paste0(
      "      Residual Slope:           ",
      residual_slope.first_quartile
    ))
    message(paste0(
      "      Allowable Residual Slope: ",
      allowable_residual_slope
    ))
    message(paste0(
      "      Relative Residual Slope:  ",
      relative_residual_slope.first_quartile
    ))
    message("    4th Quartile")
    message(paste0(
      "      Number of Points:         ",
      number_of_points.fourth_quartile
    ))
    message(paste0(
      "      Residual Slope:           ",
      residual_slope.fourth_quartile
    ))
    message(paste0(
      "      Allowable Residual Slope: ",
      allowable_residual_slope
    ))
    message(paste0(
      "      Relative Residual Slope:  ",
      relative_residual_slope.fourth_quartile, "\n"
    ))

    message("  Second Fit Quality Metric")
    message(paste0(
      "      normalized y-range:       ",
      y.min, " - ", y.max
    ))
    message(paste0(
      "      relative fit range:       ",
      relative_fit_range, "\n"
    ))
  }

  # give warning when quality metric checks have failed
  if (warn) {
    if (!(check.passed.first_quartile && check.passed.fourth_quartile)) {
      warning("Excessive curvature found in the vicinity of the fitted range!\n",
        call. = FALSE
      )
    }

    if (!check.passed.relative_fit_range) {
      warning("Unacceptably small linear region!\n",
        call. = FALSE
      )
    }
  }

  # Let's get plotty...
  if (plot || plotFun) {
    # generate function for plotting the residuals over normalized x
    plot.residuals <- carrier::crate(
      function(value) {
        # satisfy pipe addiction...
        `%>%` <- magrittr::`%>%`

        # shorthands
        y.residual.min <- unlist(plot.data$y.residual, TRUE, FALSE) %>% min()
        y.residual.max <- unlist(plot.data$y.residual, TRUE, FALSE) %>% max()
        y.residual.range <- y.residual.max - y.residual.min
        x.min <- unlist(plot.data$x.normalized, TRUE, FALSE) %>% min()
        x.max <- unlist(plot.data$x.normalized, TRUE, FALSE) %>% max()
        x.range <- x.max - x.min

        # generate plot
        plot(
          x = unlist(plot.data$x.normalized, TRUE, FALSE),
          y = unlist(plot.data$y.residual, TRUE, FALSE),
          type = "p",
          main = plot.main,
          xlab = plot.xlab,
          ylab = plot.ylab,
          xlim = c(x.min - 0.05 * x.range, x.max + 0.05 * x.range),
          ylim = c(
            y.residual.min - 0.05 * y.residual.range,
            y.residual.max + 0.1 * y.residual.range
          )
        )

        # add vertical lines, arrows, and text for the 1st and 4th quartiles
        graphics::abline(
          v = c(x.end.first_quartile, x.start.fourth_quartile),
          lty = c("dotdash", "dotdash")
        )
        graphics::arrows(
          x0 = x.end.first_quartile,
          y0 = y.residual.max + 0.05 * y.residual.range,
          x1 = x.min,
          y1 = y.residual.max + 0.05 * y.residual.range,
          length = 0.1
        )
        graphics::text(
          x.min + 0.125 * x.range,
          y.residual.max + 0.1 * y.residual.range,
          "1st Quartile"
        )
        graphics::arrows(
          x0 = x.start.fourth_quartile,
          y0 = y.residual.max + 0.05 * y.residual.range,
          x1 = x.max,
          y1 = y.residual.max + 0.05 * y.residual.range,
          length = 0.1
        )
        graphics::text(
          x.max - 0.125 * x.range,
          y.residual.max + 0.1 * y.residual.range,
          "4th Quartile"
        )
      },
      plot.data = data.frame(
        "x.normalized" = data.filtered$x.normalized %>%
          unlist(TRUE, FALSE),
        "y.residual" = data.filtered$y.residual %>%
          unlist(TRUE, FALSE)
      ),
      plot.x = "x.normalized",
      plot.y = "y.residual",
      plot.xlab = "normalized x",
      plot.ylab = "normalized y residual",
      plot.main = "Residuals for Final Fit Test Record",
      x.end.first_quartile = x.min + 0.25 * x.range,
      x.start.fourth_quartile = x.min + 0.75 * x.range
    )

    # Plot Residuals
    if (plot) {
      plot.residuals()
    }
  }

  # assemble quality metrics. results
  results <- list(
    "passed.check" = check.passed.first_quartile && check.passed.fourth_quartile && check.passed.relative_fit_range,
    "Curvature" = list(
      "first_quartile" = list(
        "relative_residual_slope" = relative_residual_slope.first_quartile,
        "Number_of_points" = number_of_points.first_quartile,
        "passed.check" = check.passed.first_quartile
      ),
      "fourth_quartile" = list(
        "relative_residual_slope" = relative_residual_slope.fourth_quartile,
        "Number_of_points" = number_of_points.fourth_quartile,
        "passed.check" = check.passed.fourth_quartile
      )
    ),
    "Fit_range" = list(
      "relative_fit_range" = relative_fit_range,
      "passed.check" = check.passed.relative_fit_range
    )
  )

  # append plot
  if (plotFun) {
    results <- results %>% append(list("plots" = list(
      "plot.residuals" = plot.residuals
    )))
  }

  # return results
  return(results)
}

#' Fit Quality Metrics
#'
#' @note
#' lazy variant
#'
#' @description
#' check fit quality and only return only the (boolean) result
#'
#' @noRd
check_fit_quality.lazy <- function(data.normalized, fit) {
  fit_quality_metrics <- check_fit_quality(
    data.normalized = data.normalized,
    fit = fit,
    verbose = FALSE,
    plot = FALSE,
    plotFun = FALSE,
    warn = FALSE
  )

  list(
    "passed.check" = fit_quality_metrics$passed.check,
    "fit.quality.passed.first_quartile" = fit_quality_metrics$Curvature$first_quartile$passed.check,
    "fit.quality.passed.fourth_quartile" = fit_quality_metrics$Curvature$fourth_quartile$passed.check,
    "fit.quality.passed.Fit_range" = fit_quality_metrics$Fit_range$passed.check
  )
}
