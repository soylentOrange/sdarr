#' Check the limits of y for finding the fit range
#'
#' @returns a list with y.min and y.max, NULL if not given
#' @noRd
check_limits <- function(y.min, y.max, prepared_data) {
  limits <- list("y.min" = y.min, "y.max" = y.max)
  for (name in names(limits)) {
    value <- limits[[name]]
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1 || !is.finite(value))) {
      stop(name, " must be a single number or NULL.", call. = FALSE)
    }
  }
  if (!is.null(y.min) && !is.null(y.max) && y.min >= y.max) {
    stop("y.min must be lower than y.max.", call. = FALSE)
  }
  if (!is.null(y.min) && y.min >= max(prepared_data$y.data)) {
    stop("y.min must be lower than the maximum of y.", call. = FALSE)
  }
  if (!is.null(y.max) && y.max <= prepared_data$y.data[1]) {
    stop("y.max must be higher than the first value of y.", call. = FALSE)
  }

  # labels are not required
  lapply(limits, function(value) if (!is.null(value)) as.numeric(value))
}

#' Limit the test record for finding the fit range
#'
#' @description
#' The record starts at the first point reaching y.min and ends before the first
#' point exceeding y.max. Later points below y.max (e.g. after an upper yield point)
#' are not used.
#'
#' @returns positions of the points
#' @noRd
limited_rows <- function(y, limits) {
  first <- if (is.null(limits$y.min)) 1 else which(y >= limits$y.min)[1]
  last <- length(y)
  if (!is.null(limits$y.max)) {
    above <- which(y > limits$y.max)
    above <- above[above >= first]
    if (length(above) > 0) last <- above[1] - 1
  }
  if (last - first + 1 < 10) {
    stop("Data is unfit for processing: only ", max(0, last - first + 1),
      " points within the limits given by y.min and y.max.",
      call. = FALSE
    )
  }
  seq.int(first, last)
}

#' Describe the limits of y, e.g. "above 40 N and below 120 N"
#' @noRd
describe_limits <- function(settings, unit = NULL) {
  unit <- if (is.null(unit) || !nzchar(unit)) "" else paste0(" ", unit)
  paste(c(
    if (!is.null(settings$y.min)) paste0("above ", format(settings$y.min), unit),
    if (!is.null(settings$y.max)) paste0("below ", format(settings$y.max), unit)
  ), collapse = " and ")
}
