#' Cumulated sums for closed-form linear regressions on arbitrary windows
#'
#' @description
#' Slope, intercept and residual sum of squares of a simple linear regression
#' only depend on the sums of x, y, x^2, y^2 and x*y. With cumulated sums, every
#' contiguous window can be evaluated in constant time, i.e. independent of the
#' number of points within the window. Data is centered beforehand to limit the
#' loss of significant digits.
#'
#' @noRd
window_sums <- function(x, y) {
  x <- x - mean(x)
  y <- y - mean(y)
  cumulate <- function(value) c(0, cumsum(value))
  list(
    x = cumulate(x), y = cumulate(y),
    xx = cumulate(x * x), yy = cumulate(y * y), xy = cumulate(x * y)
  )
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
  s.xy <- sums$xy[upper] - sums$xy[start] - s.x * s.y / n

  residual <- 1 - s.xy^2 / (s.xx * s.yy)

  # windows without any variation in x or y (e.g. when holding a preload) can not
  # be fitted: sums of squares are within the round-off of the cumulated sums
  last <- length(sums$xx)
  residual[s.xx <= 1e-12 * sums$xx[last] | s.yy <= 1e-12 * sums$yy[last]] <- Inf
  residual[!is.finite(residual)] <- Inf
  # negative values are round-off
  pmax(residual, 0)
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

#' Search all windows for the best one
#'
#' @description
#' Same calculation as in window_residuals(), but optimized for speed, as this is
#' the most demanding step of the algorithm: checks of the residuals are reduced
#' and the best window is only stored as single values.
#'
#' @returns a data.frame with start, end, and residual of the best window
#' @noRd
search_windows.best <- function(x, y, Nmin) {
  samples <- length(x)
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

#' Search all windows
#'
#' @returns a data.frame with start, end, and residual of the best windows
#' @noRd
search_windows.exact <- function(x, y, Nmin, candidates = 1) {
  if (candidates == 1) {
    return(search_windows.best(x, y, Nmin))
  }

  samples <- length(x)
  sums <- window_sums(x, y)

  best <- data.frame(start = integer(), end = integer(), residual = numeric())
  threshold <- Inf

  for (start in seq_len(samples - Nmin + 1)) {
    end <- seq.int(start + Nmin - 1, samples)
    residual <- window_residuals(sums, start, end)
    hits <- which(residual < threshold)

    if (length(hits) > 0) {
      if (length(hits) > candidates) {
        hits <- hits[order(residual[hits])[seq_len(candidates)]]
      }
      best <- rbind(best, data.frame(
        start = start, end = end[hits], residual = residual[hits]
      ))
      best <- best[order(best$residual), ]
      if (nrow(best) >= candidates) {
        best <- best[seq_len(candidates), ]
        threshold <- best$residual[candidates]
      }
    }
  }
  best
}

#' Search windows on a deterministic grid and refine
#'
#' @description
#' Only the limits of the windows are sub-sampled (equidistant in index), while
#' each of the regressions uses all points within its window. The best windows
#' on the grid are refined to the full resolution of the data.
#'
#' @returns a data.frame with start, end, and residual of the best window
#' @noRd
search_windows.grid <- function(x, y, Nmin, n.grid = 200, candidates = 5) {
  samples <- length(x)
  if (samples <= n.grid) {
    return(search_windows.exact(x, y, Nmin))
  }

  sums <- window_sums(x, y)
  grid <- unique(round(seq(1, samples, length.out = n.grid)))
  stride <- max(diff(grid))

  # evaluate all windows with limits on the grid
  windows <- expand.grid(start = grid, end = grid)
  windows <- windows[windows$end - windows$start + 1 >= Nmin, ]
  windows$residual <- window_residuals(sums, windows$start, windows$end)
  windows <- windows[order(windows$residual), ]

  # select the best windows, which are not direct neighbors of each other
  selected <- windows[0, ]
  while (nrow(windows) > 0 && nrow(selected) < candidates) {
    selected <- rbind(selected, windows[1, ])
    windows <- windows[
      abs(windows$start - windows$start[1]) > stride |
        abs(windows$end - windows$end[1]) > stride, ]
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
      current <- local[which.min(local$residual), ]
      if (step == 1) break
      reach <- step
    }
    current
  })
  refined <- do.call(rbind, refined)
  refined[which.min(refined$residual), ]
}
