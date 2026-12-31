#' Smooth a test record for finding the fit range
#'
#' @description
#' Centered moving average over points. The same average is applied to x and y,
#' so points on a line remain exactly on this line, regardless of the spacing of
#' the points. The window shrinks symmetrically towards both ends of the record.
#'
#' @param window number of points (odd)
#'
#' @noRd
smooth_record <- function(prepared_data, window) {
  samples <- nrow(prepared_data)
  idx <- seq_len(samples)
  reach <- pmin((window - 1) / 2, idx - 1, samples - idx)

  average <- function(value) {
    center <- mean(value)
    cumulated <- c(0, cumsum(value - center))
    (cumulated[idx + reach + 1] - cumulated[idx - reach]) / (2 * reach + 1) +
      center
  }

  prepared_data$x.data <- average(prepared_data$x.data)
  prepared_data$y.data <- average(prepared_data$y.data)
  prepared_data
}

#' Check the number of points for smoothing
#'
#' @description
#' For "auto", 2.5% of the number of points in the search range are used. In
#' simulations with noisy data, the error of the slope was lowest for 2% to 3%,
#' and might exceed the error without smoothing for more than approx. 8%.
#'
#' @returns number of points
#' @noRd
check_smooth <- function(smooth, prepared_data, edition = "2018") {
  if (identical(smooth, "auto")) {
    smooth <- 2 * floor(0.025 * search_range_size(prepared_data, edition) / 2) + 1
    return(if (smooth < 3) 0 else smooth)
  }

  samples <- nrow(prepared_data)
  if (!is.numeric(smooth) || length(smooth) != 1 || is.na(smooth) ||
    smooth < 0 || smooth != round(smooth)) {
    stop("smooth must be 0 (no smoothing), 'auto', or an odd number of points.",
      call. = FALSE
    )
  }
  if (smooth <= 1) {
    return(0)
  }
  if (smooth %% 2 == 0) {
    stop("smooth must be an odd number of points.", call. = FALSE)
  }
  if (smooth > samples) {
    stop("smooth exceeds the number of points in the test record.", call. = FALSE)
  }
  if (smooth > 0.05 * search_range_size(prepared_data, edition)) {
    warning("smooth exceeds 5% of the points in the search range. ",
      "This might increase the error of the slope, consider using 'auto'.",
      call. = FALSE
    )
  }
  smooth
}

#' Number of points up to the tangency point
#' @noRd
search_range_size <- function(prepared_data, edition = "2018") {
  find_tangency_point(
    prepared_data$x.data - prepared_data$x.data[1],
    prepared_data$y.data - prepared_data$y.data[1],
    edition = edition
  )
}

#' Transfer the fit range found on smoothed or limited data to the original data
#'
#' @description
#' Truncates and normalizes the original data at the tangency point found on the
#' data used for searching and runs the linear regression for the given fit range.
#'
#' @returns a list with normalized data and the fit
#' @noRd
transfer_fit <- function(prepared_data, otr.info, search_normalized, fit,
                         raise_offset_times, limited, verbose, plot, plotFun) {
  normalized_data <- normalize_data(
    data = prepared_data,
    otr.info = otr.info,
    raise_offset_times = raise_offset_times,
    otr.idx.tangent = search_normalized$tangency.point$otr.idx.tangent,
    # the offset point depends on the limits
    offset.point = if (limited) {
      list(
        "x" = search_normalized$offset.point$x.offset + search_normalized$shift$x.shift,
        "y" = search_normalized$offset.point$y.offset + search_normalized$shift$y.shift
      )
    },
    verbose = verbose,
    plot = plot,
    plotFun = plotFun
  )

  data <- normalized_data$data.normalized
  data <- data[data$otr.idx >= fit$otr.idx.start &
    data$otr.idx <= fit$otr.idx.end, ]
  regression <- .lm.fit(cbind(1, data$x.normalized), data$y.normalized)
  fit$m <- regression$coefficients[2]
  fit$b <- regression$coefficients[1]
  fit$norm.residual <- sum(regression$residuals^2) /
    sum((data$y.normalized - mean(data$y.normalized))^2)

  list("normalized_data" = normalized_data, "fit" = fit)
}
