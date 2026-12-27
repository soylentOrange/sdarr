#' 2nd step of SDAR-algorithm: successive linear regressions
#'
#' @note
#' Refer to chapter 6.6 in ASTM E3076
#'
#' @description
#' the actual implementation
#'
#' @returns a list with the optimum fit
#'
#' @noRd
execute_find_linear_regressions <- function(data.normalized,
                                            Nmin_factor = 0.2,
                                            n.grid = NULL) {
  x <- data.normalized$x.normalized
  y <- data.normalized$y.normalized
  samples <- length(x)

  # find minimum size of window for linear regression
  Nmin <- minimum_window(samples, Nmin_factor)
  if (samples < Nmin) {
    stop("Data is unfit for processing: too few points (", samples,
      ") in the normalized data range.",
      call. = FALSE
    )
  }

  # find the window with the lowest normalized residual
  window <- if (is.null(n.grid)) {
    search_windows.exact(x, y, Nmin)
  } else {
    search_windows.grid(x, y, Nmin, n.grid)
  }

  if (nrow(window) == 0) {
    stop("Data is unfit for processing: no fit was found in the normalized data range.",
      call. = FALSE
    )
  }

  # get coefficients and residuals by .lm.fit (numerically more accurate)
  range <- seq.int(window$start, window$end)
  fit <- .lm.fit(cbind(1, x[range]), y[range])
  list(
    "m" = fit$coefficients[2],
    "b" = fit$coefficients[1],
    "otr.idx.start" = data.normalized$otr.idx[window$start],
    "otr.idx.end" = data.normalized$otr.idx[window$end],
    "norm.residual" = sum(fit$residuals^2) / sum((y[range] - mean(y[range]))^2),
    # upper limit is the last point in the truncated test record (6.6.1)
    "offset_raise_required" = window$end == samples
  )
}


#' 2nd step of SDAR-algorithm: successive linear regressions
#'
#' @note
#' Refer to chapter 6.6 in ASTM E3076
#'
#' @description
#' A wrapper for the actual implementation
#'
#' @noRd
find_linear_regressions <- function(normalized_data,
                                    verbose = FALSE,
                                    Nmin_factor = 0.2,
                                    n.grid = NULL) {
  # find optimum fit
  results <- execute_find_linear_regressions(
    data.normalized = normalized_data$data.normalized,
    Nmin_factor = Nmin_factor,
    n.grid = n.grid
  )

  # print messages
  if (verbose) {
    # find minimum size of window for linear regression
    samples <- normalized_data$data.normalized %>% nrow()
    Nmin <- minimum_window(samples, Nmin_factor)

    # find number of required fits
    Nfits <- 0.5 * ((samples - Nmin + 1)^2 + (samples - Nmin + 1))

    message("  linear regressions")
    message(paste0(
      "      total points in the search-range:            ",
      samples
    ))
    message(paste0(
      "      --> minimum number of points for linear-fit: ",
      Nmin
    ))
    message(paste0(
      "      --> total number of possible linear fits:    ",
      Nfits
    ))
    message(paste0(
      "      --> optimum fit found between indices:      ",
      results$otr.idx.start %>% unlist(TRUE, FALSE), " and ",
      results$otr.idx.end %>% unlist(TRUE, FALSE)
    ))
    message(paste0("      m = ", results$m %>% unlist(TRUE, FALSE)))
    message(paste0("      b = ", results$b %>% unlist(TRUE, FALSE)))
    message(paste0(
      "      --> Upper index of the optimum region is ",
      ifelse(results$offset_raise_required %>% unlist(TRUE, FALSE),
        "", "not "
      ),
      "the last point in the truncated test record\n"
    ))
  }

  # return results
  return(results)
}
