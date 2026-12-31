#' Cumulated sums for closed-form linear regressions on arbitrary windows
#'
#' @description
#' Slope, intercept and residual sum of squares of a simple linear regression
#' only depend on the sums of x, y, x^2, y^2 and x*y. With cumulated sums, every
#' contiguous window can be evaluated in constant time, i.e. independent of the
#' number of points within the window. Data is centered beforehand to limit the
#' loss of significant digits.
#'
#' @param line intercept and slope of a straight line close to the data. The
#'   deviations from this line are cumulated as well, so that also very small
#'   residuals of data without noise can be calculated, see search_windows().
#'
#' @noRd
window_sums <- function(x, y, line = NULL) {
  deviation <- if (!is.null(line)) y - line[1] - line[2] * x
  x <- x - mean(x)
  y <- y - mean(y)
  cumulate <- function(value) c(0, cumsum(value))
  sums <- list(
    x = cumulate(x), y = cumulate(y),
    xx = cumulate(x * x), yy = cumulate(y * y), xy = cumulate(x * y)
  )
  if (!is.null(line)) {
    sums$d <- cumulate(deviation)
    sums$dd <- cumulate(deviation * deviation)
    sums$xd <- cumulate(x * deviation)
  }
  sums
}

#' Normalized residuals (eq. 1 in ASTM E3076) for windows
#'
#' @param sums result of window_sums()
#' @param start,end first and last position of the windows (vectorized)
#'
#' @noRd
window_residuals <- function(sums, start, end) {
  n <- end - start + 1
  upper <- end + 1
  s.x <- sums$x[upper] - sums$x[start]
  s.y <- sums$y[upper] - sums$y[start]
  s.xx <- sums$xx[upper] - sums$xx[start] - s.x^2 / n
  s.yy <- sums$yy[upper] - sums$yy[start] - s.y^2 / n

  if (is.null(sums$d)) {
    s.xy <- sums$xy[upper] - sums$xy[start] - s.x * s.y / n
    residual <- 1 - s.xy^2 / (s.xx * s.yy)
  } else {
    # The residuals of a regression do not change when a straight line is
    # subtracted beforehand. This avoids the difference of almost equal numbers.
    s.d <- sums$d[upper] - sums$d[start]
    s.dd <- sums$dd[upper] - sums$dd[start] - s.d^2 / n
    s.xd <- sums$xd[upper] - sums$xd[start] - s.x * s.d / n
    residual <- (s.dd - s.xd^2 / s.xx) / s.yy
    # exact line within the accuracy of floating-point numbers
    residual[residual < 1e-28] <- 0
  }

  # windows without any variation in x or y (e.g. when holding a preload) cannot
  # be fitted: sums of squares are within the round-off of the cumulated sums
  last <- length(sums$xx)
  residual[s.xx <= 1e-12 * sums$xx[last] | s.yy <= 1e-12 * sums$yy[last]] <- Inf
  residual[!is.finite(residual)] <- Inf
  # negative values are round-off
  pmax(residual, 0)
}

#' Slopes and their standard errors for windows
#'
#' @inheritParams window_residuals
#'
#' @returns a list with slopes and standard errors, NA for windows without any
#'   variation in x
#' @noRd
window_slopes <- function(sums, start, end) {
  n <- end - start + 1
  upper <- end + 1
  s.x <- sums$x[upper] - sums$x[start]
  s.y <- sums$y[upper] - sums$y[start]
  s.xx <- sums$xx[upper] - sums$xx[start] - s.x^2 / n
  s.yy <- sums$yy[upper] - sums$yy[start] - s.y^2 / n
  s.xy <- sums$xy[upper] - sums$xy[start] - s.x * s.y / n
  s.xx[s.xx <= 1e-12 * sums$xx[length(sums$xx)]] <- NA

  list(
    "slope" = s.xy / s.xx,
    "error" = sqrt(pmax(s.yy - s.xy^2 / s.xx, 0) / (n - 2) / s.xx)
  )
}

#' Minimum number of points for a linear fit (chapter 6.6 in ASTM E3076)
#'
#' @note rounded up as clarified in the edition of 2025. A tolerance is used
#'   for products like 0.2 * 55, which are slightly larger than an integer.
#'
#' @noRd
minimum_window <- function(samples, Nmin_factor = 0.2) {
  max(ceiling(samples * Nmin_factor - 1e-9), 10)
}

#' Search the window with the lowest normalized residual
#'
#' @description
#' The residuals of data without noise (e.g. from simulations) are smaller than
#' the round-off of the cumulated sums, so that many windows seem to be equally
#' good. In this case, the search is repeated with the deviations from the line
#' found by the first search.
#'
#' @param n.grid number of limits for subsampling, NULL for searching all windows
#'
#' @returns a data.frame with start, end, and residual of the best window
#' @noRd
search_windows <- function(x, y, Nmin, n.grid = NULL) {
  search <- function(...) {
    if (is.null(n.grid)) {
      search_windows.exact(x, y, Nmin, ...)
    } else {
      search_windows.grid(x, y, Nmin, n.grid, ...)
    }
  }

  window <- search()
  if (nrow(window) == 0 || window$residual > 1e-10) {
    return(window)
  }
  range <- seq.int(window$start, window$end)
  search(line = .lm.fit(cbind(1, x[range]), y[range])$coefficients)
}

#' Select the best window
#'
#' @description
#' The longest one is used for windows with the same residual, i.e. for parts of
#' an exact line.
#'
#' @noRd
best_window <- function(windows) {
  windows[order(windows$residual, windows$start - windows$end)[1], ]
}

#' Search all windows
#'
#' @description
#' Same calculation as in window_residuals(), but optimized for speed, as this is
#' the most demanding step of the algorithm: checks of the residuals are reduced
#' and the best window is only stored as single values.
#'
#' @returns a data.frame with start, end, and residual of the best window
#' @noRd
search_windows.exact <- function(x, y, Nmin, line = NULL) {
  samples <- length(x)

  if (!is.null(line)) {
    sums <- window_sums(x, y, line)
    best <- lapply(seq_len(samples - Nmin + 1), function(start) {
      end <- (start + Nmin - 1):samples
      residual <- window_residuals(sums, start, end)
      idx <- max(which(residual == min(residual)))
      c(start, end[idx], residual[idx])
    })
    best <- as.data.frame(do.call(rbind, best))
    names(best) <- c("start", "end", "residual")
    return(best_window(best))
  }

  sums <- window_sums(x, y)
  c.x <- sums$x
  c.y <- sums$y
  c.xx <- sums$xx
  c.yy <- sums$yy
  c.xy <- sums$xy

  # limits for windows without any variation in x or y, see window_residuals()
  limit.xx <- 1e-12 * c.xx[samples + 1]
  limit.yy <- 1e-12 * c.yy[samples + 1]

  best.start <- integer()
  best.end <- integer()
  best.residual <- Inf

  for (start in seq_len(samples - Nmin + 1)) {
    # all windows beginning at start
    upper <- (start + Nmin):(samples + 1)
    n <- upper - start
    s.x <- c.x[upper] - c.x[start]
    s.y <- c.y[upper] - c.y[start]
    s.xx <- c.xx[upper] - c.xx[start] - s.x * s.x / n
    s.yy <- c.yy[upper] - c.yy[start] - s.y * s.y / n
    s.xy <- c.xy[upper] - c.xy[start] - s.x * s.y / n
    residual <- 1 - s.xy * s.xy / (s.xx * s.yy)

    if (min(s.xx) <= limit.xx || min(s.yy) <= limit.yy) {
      residual[s.xx <= limit.xx | s.yy <= limit.yy] <- Inf
    }

    idx <- which.min(residual)
    if (length(idx) > 0 && residual[idx] < 0) {
      # negative values are round-off, use the first one
      idx <- which(residual <= 0)[1]
      residual[idx] <- 0
    }
    if (length(idx) > 0 && residual[idx] < best.residual) {
      best.start <- start
      best.end <- start + Nmin + idx - 2
      best.residual <- residual[idx]
    }
  }

  data.frame(
    start = best.start, end = best.end,
    residual = best.residual[is.finite(best.residual)]
  )
}

#' Search windows on a deterministic grid and refine
#'
#' @description
#' Only the limits of the windows are subsampled (equidistant in index), while
#' each of the regressions uses all points within its window. The best windows
#' on the grid are refined to the full resolution of the data.
#'
#' @returns a data.frame with start, end, and residual of the best window
#' @noRd
search_windows.grid <- function(x, y, Nmin, n.grid = 200, candidates = 5,
                                line = NULL) {
  samples <- length(x)
  if (samples <= n.grid) {
    return(search_windows.exact(x, y, Nmin, line))
  }

  sums <- window_sums(x, y, line)
  grid <- unique(round(seq(1, samples, length.out = n.grid)))
  stride <- max(diff(grid))

  # evaluate all windows with limits on the grid
  windows <- expand.grid(start = grid, end = grid)
  windows <- windows[windows$end - windows$start + 1 >= Nmin, ]
  windows$residual <- window_residuals(sums, windows$start, windows$end)
  windows <- windows[order(windows$residual, windows$start - windows$end), ]

  # select the best windows, which are not direct neighbors of each other
  selected <- windows[0, ]
  while (nrow(windows) > 0 && nrow(selected) < candidates) {
    selected <- rbind(selected, windows[1, ])
    windows <- windows[
      abs(windows$start - windows$start[1]) > stride |
        abs(windows$end - windows$end[1]) > stride,
    ]
  }

  # refine each of the candidates to single points
  refined <- lapply(seq_len(nrow(selected)), function(idx) {
    current <- selected[idx, ]
    reach <- stride
    repeat {
      step <- max(1, ceiling(reach / 25))
      offsets <- seq(-reach, reach, by = step)
      offsets <- unique(c(offsets, 0, reach))
      local <- expand.grid(
        start = current$start + offsets,
        end = current$end + offsets
      )
      local <- local[local$start >= 1 & local$end <= samples &
        local$end - local$start + 1 >= Nmin, ]
      local$residual <- window_residuals(sums, local$start, local$end)
      current <- best_window(local)
      if (step == 1) break
      reach <- step
    }
    current
  })
  best_window(do.call(rbind, refined))
}
