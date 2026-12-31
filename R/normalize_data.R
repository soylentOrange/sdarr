#' 1st step of SDAR algorithm: offset, truncation, and normalization
#' actual implementation of normalization
#' @noRd
normalize_data.execute <- function(data, otr.info = NULL,
                                   raise_offset_times = 0,
                                   return_data.normalized = FALSE,
                                   otr.idx.tangent = NULL,
                                   offset.point = NULL,
                                   edition = "2018") {
  # find shift for test data
  shift <- list("x.shift" = data$x.data[1], "y.shift" = data$y.data[1])

  # Shift data (6.2.1)
  data.offset <- data |>
    dplyr::mutate("x.data" = .data$x.data - shift$x.shift) |>
    dplyr::mutate("y.data" = .data$y.data - shift$y.shift)

  # find the tangency point, if not given
  idx.tangency <- if (is.null(otr.idx.tangent)) {
    find_tangency_point(
      data.offset$x.data, data.offset$y.data, raise_offset_times, edition
    )
  } else {
    which(data.offset$otr.idx == otr.idx.tangent)
  }

  x.tangent <- data.offset$x.data[idx.tangency]
  y.tangent <- data.offset$y.data[idx.tangency]
  otr.idx.tangency <- data.offset$otr.idx[idx.tangency]

  # assemble results
  offset <- if (is.null(offset.point)) {
    find_offset_point(data.offset$x.data, data.offset$y.data, raise_offset_times)
  } else {
    # found on limited data
    list("x" = offset.point$x - shift$x.shift, "y" = offset.point$y - shift$y.shift)
  }
  results <- list(
    "offset.point" = list("x.offset" = offset$x, "y.offset" = offset$y),
    "tangency.point" = list(
      "x.tangent" = x.tangent,
      "y.tangent" = y.tangent,
      "otr.idx.tangent" = otr.idx.tangency,
      "is.maximum" = y.tangent == max(data.offset$y.data)
    ),
    "shift" = list(
      "x.shift" = shift$x.shift,
      "y.shift" = shift$y.shift
    )
  )

  if (return_data.normalized) {
    # truncate all data beyond the tangency point and normalize (6.3)
    data.normalized <- data.offset |>
      utils::head(idx.tangency) |>
      dplyr::mutate(x.normalized = .data$x.data / x.tangent) |>
      dplyr::mutate(y.normalized = .data$y.data / y.tangent) |>
      dplyr::select(-c("x.data", "y.data"))

    results$data.normalized <- data.normalized
  }

  results
}

#' Find the offset point (chapters 6.2.2 and 6.2.3 in ASTM E3076)
#'
#' @param x.data,y.data shifted data
#'
#' @returns a list with x and y of the offset point (in shifted data)
#' @noRd
find_offset_point <- function(x.data, y.data, raise_offset_times = 0) {
  # find first point exceeding 5% of the maximum (6.2.2)
  y.max <- max(y.data)
  idx.offset <- which(y.data > 0.05 * y.max)[1]

  # find offset point (6.2.3), possibly raised (6.6.1)
  list(
    "x" = x.data[idx.offset],
    "y" = y.data[idx.offset] + (0.15 + 0.05 * raise_offset_times) * y.max
  )
}

#' Check that y increases with x at the beginning of the test record
#'
#' @description
#' The method assumes a linear region early in the test record (chapter 1.1 in ASTM E3076).
#' A negative slope is found for negative x-values or when the data are in reversed order.
#' Only the points between 10% and 30% of the maximum are used, and only up to the
#' maximum, as unloading or failure might follow.
#'
#' @param x.data,y.data shifted data
#' @noRd
check_initial_slope <- function(x.data, y.data) {
  y.max <- max(y.data)
  used <- seq_len(which.max(y.data))
  used <- used[y.data[used] >= 0.1 * y.max & y.data[used] <= 0.3 * y.max]
  if (length(used) > 1 && stats::cov(x.data[used], y.data[used]) < 0) {
    stop("Data is unfit for processing: x-values decrease while y-values increase at the ",
      "beginning of the test record. Check the order of the data points, and use ",
      "positive values for compression tests.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Find the tangency point (chapters 6.2.2 to 6.2.4 in ASTM E3076)
#'
#' @param x.data,y.data shifted data
#' @param edition edition of the standard. The tangency point might be the last
#'   point of the test record for the edition of 2025, as raising the offset ends
#'   at the maximum of y (6.6.1).
#'
#' @returns position of the tangency point
#' @noRd
find_tangency_point <- function(x.data, y.data, raise_offset_times = 0,
                                edition = "2018") {
  y.max <- max(y.data)
  if (y.max <= 0) {
    stop("Data is unfit for processing: y-values do not increase from the first point. ",
      "Use positive values for compression tests.",
      call. = FALSE
    )
  }
  if (raise_offset_times == 0) check_initial_slope(x.data, y.data)
  offset <- find_offset_point(x.data, y.data, raise_offset_times)
  x.offset <- offset$x
  y.offset <- offset$y

  if (y.offset >= y.max) {
    # sdar_execute() adds a hint on smoothing to this error
    stop(errorCondition(
      paste(
        "Data is unfit for processing: no optimum fit region was found",
        "below the last point in the truncated test record."
      ),
      class = "sdarr_no_fit_region"
    ))
  }

  # find tangency point: line to the offset point has the largest slope (6.2.4)
  tangent_slope <- (y.data - y.offset) /
    (x.data - x.offset)
  idx.first <- which(y.data > y.offset)[1]
  tangent_slope[seq_len(idx.first - 1)] <- -Inf
  tangent_slope[x.data <= x.offset] <- -Inf
  idx.tangency <- which.max(tangent_slope)

  # there must be a knee or a local maximum in the test record
  if (edition == "2018" && idx.tangency == length(y.data)) {
    stop("No tangency point identified: the slope of the test record does not ",
      "decrease after the linear region. Use edition = \"2025\" for test records ",
      "without a knee.",
      call. = FALSE
    )
  }

  idx.tangency
}

#' 1st step of SDAR algorithm: offset, truncation, and normalization
#' @noRd
normalize_data <- function(data,
                           otr.info = NULL,
                           raise_offset_times = 0,
                           otr.idx.tangent = NULL,
                           offset.point = NULL,
                           edition = "2018",
                           verbose = FALSE,
                           plot = FALSE,
                           plotFun = FALSE) {
  # normalize and return normalized data (with info and (possibly) plots)
  normalized_data <- normalize_data.execute(
    data = data,
    otr.info = otr.info,
    raise_offset_times = raise_offset_times,
    return_data.normalized = TRUE,
    otr.idx.tangent = otr.idx.tangent,
    offset.point = offset.point,
    edition = edition
  )

  # print messages
  if (verbose) {
    message("Normalize Test Data\n")

    message("  shift")
    message(paste0(
      "      shift x:                 ",
      normalized_data$shift$x.shift
    ))
    message(paste0(
      "      shift y:                 ",
      normalized_data$shift$y.shift
    ))
    message("  tangency point")
    message(paste0(
      "      tangency point x:        ",
      normalized_data$tangency.point$x.tangent
    ))
    message(paste0(
      "      tangency point y:        ",
      normalized_data$tangency.point$y.tangent, "\n"
    ))
  }

  # Let's get plotty...
  if (plot || plotFun) {
    if (!is.null(otr.info)) {
      # paste names and unit for plotting
      x.lab <- otr.info$x$name
      if (!is.null(otr.info$x$unit)) {
        x.lab <- paste0(x.lab, " (", otr.info$x$unit, ")")
      }

      y.lab <- otr.info$y$name
      if (!is.null(otr.info$y$unit)) {
        y.lab <- paste0(y.lab, " (", otr.info$y$unit, ")")
      }
    } else {
      x.lab <- "x"
      y.lab <- "y"
    }


    # create function for plot of Original Test Record
    plot.otr <- carrier::crate(
      function(value) {
        plot(
          x = plot.data$x.data,
          y = plot.data$y.data,
          type = "l",
          col = "red",
          lwd = 1.25,
          main = plot.main,
          xlab = plot.xlab,
          ylab = plot.ylab
        )
      },
      plot.data = data.frame(
        "x.data" = data$x.data,
        "y.data" = data$y.data
      ),
      plot.x = "x.data",
      plot.y = "y.data",
      plot.xlab = x.lab,
      plot.ylab = y.lab,
      plot.main = "Original Test Record"
    )

    # Plot Original Test Record
    if (plot) {
      plot.otr()
    }

    # create function for plot of the Tangent Construction
    offset.point <- normalized_data$offset.point
    tangency.point <- normalized_data$tangency.point
    shift <- normalized_data$shift
    plot.tangency <- carrier::crate(
      function(value) {
        plot(
          x = plot.data$x.data,
          y = plot.data$y.data,
          type = "l",
          col = "red",
          lwd = 1.25,
          main = plot.main,
          xlab = plot.xlab,
          ylab = plot.ylab,
          ylim = c(min(plot.data$y.data), max(plot.data$y.data, y.offset, y.tangent))
        )

        # add the line from the offset point to the tangency point
        graphics::lines(c(x.offset, x.tangent), c(y.offset, y.tangent), lwd = 1.25)
        graphics::points(c(x.offset, x.tangent), c(y.offset, y.tangent),
          pch = c(1, 19)
        )
        graphics::legend("bottomright",
          legend = c("offset point", "tangency point", "tangent line"),
          pch = c(1, 19, NA), lty = c(NA, NA, "solid"), bty = "n"
        )
      },
      # show some data beyond the tangency point
      plot.data = data.frame("x.data" = data$x.data, "y.data" = data$y.data)[
        data$x.data <= shift$x.shift + 1.25 * tangency.point$x.tangent,
      ],
      plot.x = "x.data",
      plot.y = "y.data",
      plot.xlab = x.lab,
      plot.ylab = y.lab,
      plot.main = "Tangent Construction to Truncate the Test Record",
      x.offset = offset.point$x.offset + shift$x.shift,
      y.offset = offset.point$y.offset + shift$y.shift,
      x.tangent = tangency.point$x.tangent + shift$x.shift,
      y.tangent = tangency.point$y.tangent + shift$y.shift
    )

    # Plot Tangent Construction
    if (plot) {
      plot.tangency()
    }

    # create function for plot of Shifted, Truncated and Normalized Test Record
    plot.normalized <- carrier::crate(
      function(value) {
        plot(
          x = plot.data$x.normalized,
          y = plot.data$y.normalized,
          type = "l",
          col = "red",
          lwd = 1.25,
          main = plot.main,
          xlab = plot.xlab,
          ylab = plot.ylab
        )
      },
      plot.data = data.frame(
        "x.normalized" = normalized_data$data.normalized$x.normalized,
        "y.normalized" = normalized_data$data.normalized$y.normalized
      ),
      plot.x = "x.normalized",
      plot.y = "y.normalized",
      plot.xlab = "normalized x",
      plot.ylab = "normalized y",
      plot.main = "Shifted, Truncated and Normalized Test Record"
    )

    # Plot Shifted, Truncated and Normalized Test Record
    if (plot) {
      plot.normalized()
    }
  }

  # assemble results
  results <- normalized_data

  if (plotFun) {
    results$plots <- list(
      "plot.otr" = plot.otr,
      "plot.tangency" = plot.tangency,
      "plot.normalized" = plot.normalized
    )
  }

  # return results
  return(results)
}
