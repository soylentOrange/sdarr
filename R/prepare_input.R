#' Check and prepare data and parameters
#'
#' @description
#' Common to all variants of the SDAR-algorithm.
#'
#' @param x,y quosures
#' @param dots list of additional parameters
#'
#' @returns a list with prepared data, information on the test record and
#'   additional parameters
#'
#' @noRd
prepare_input <- function(data, x, y, dots, definition.data, definition.fit,
                          verbose, plot) {
  # get additional parameters
  parameters <- get_parameters(dots)

  # take care of grouped data, as grouping variables stick to the selection
  data <- dplyr::ungroup(as.data.frame(data))
  x.selected <- dplyr::select(data, !!x)
  y.selected <- dplyr::select(data, !!y)

  if (ncol(x.selected) != 1 || ncol(y.selected) != 1) {
    stop("x and y must each select exactly one column of the data.",
      call. = FALSE
    )
  }
  if (!is.numeric(x.selected[[1]]) || !is.numeric(y.selected[[1]])) {
    stop("x and y must be numeric.", call. = FALSE)
  }

  # assemble information of the original test record
  otr.info <- list(
    "x" = list(
      "name" = names(x.selected),
      "unit" = labelled::var_label(x.selected[[1]])
    ),
    "y" = list(
      "name" = names(y.selected),
      "unit" = labelled::var_label(y.selected[[1]])
    )
  )

  # add an index and remove missing values
  prepared_data <- data.frame(
    "x.data" = as.numeric(x.selected[[1]]),
    "y.data" = as.numeric(y.selected[[1]])
  )
  prepared_data$otr.idx <- as.numeric(seq_len(nrow(prepared_data)))
  prepared_data <- prepared_data[
    is.finite(prepared_data$x.data) & is.finite(prepared_data$y.data), ]
  rownames(prepared_data) <- NULL

  if (nrow(prepared_data) < 10) {
    stop("Data is unfit for processing: less than 10 complete data points.",
      call. = FALSE
    )
  }

  verbose <- verbose || parameters$verbose.all

  # Give a welcome message
  if (verbose) {
    message("Determination of Slope in the Linear Region of a Test Record:")
  }

  # convert between engineering and true values, when requested
  definitions <- c("unspecified", "engineering", "true")
  definition.data <- match.arg(definition.data, definitions)
  definition.fit <- match.arg(definition.fit, definitions)
  prepared_data <- convert_definition(prepared_data,
    from = definition.data,
    to = definition.fit,
    nu = parameters$nu,
    strain.scale = parameters$strain.scale,
    loading = parameters$loading,
    verbose = verbose
  )
  if (verbose && definition.fit != "unspecified") {
    message("  Results refer to ", definition.fit, " stress and strain.\n")
  }

  list(
    "prepared_data" = prepared_data,
    "otr.info" = otr.info,
    "definition" = definition.fit,
    "parameters" = parameters,
    "verbose" = verbose,
    "plot" = plot || parameters$plot.all
  )
}

#' Get additional parameters from dynamic dots
#'
#' @description
#' Fills missing parameters by their defaults and warns about unknown ones.
#'
#' @noRd
get_parameters <- function(dots) {
  defaults <- list(
    "Nmin_factor" = 0.2,
    "verbose.all" = FALSE,
    "plot.all" = FALSE,
    "n.candidates" = 5,
    "quality_penalty" = 0.1,
    "enforce_subsampling" = FALSE,
    "nu" = 0.5,
    "strain.scale" = 1,
    "loading" = "tension",
    # without effect, kept for compatibility
    "plotFun" = TRUE,
    "plotFun.all" = TRUE
  )

  unknown <- setdiff(names(dots), names(defaults))
  if (length(unknown) > 0 || length(dots) != sum(names(dots) != "")) {
    warning("Unknown parameters are ignored: ",
      paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }

  for (name in intersect(names(dots), names(defaults))) {
    value <- dots[[name]]
    if (length(value) != 1 || is.na(value) ||
      !identical(is.logical(value), is.logical(defaults[[name]])) ||
      !identical(is.character(value), is.character(defaults[[name]]))) {
      stop("Parameter ", name, " is invalid.", call. = FALSE)
    }
    defaults[[name]] <- value
  }

  if (defaults$Nmin_factor <= 0 || defaults$Nmin_factor > 1) {
    stop("Nmin_factor must be larger than 0 and must not exceed 1.", call. = FALSE)
  }
  if (!defaults$loading %in% c("tension", "compression")) {
    stop("loading must be either 'tension' or 'compression'.", call. = FALSE)
  }
  defaults
}

#' Final linear regression on un-normalized data
#'
#' @description
#' Provides coefficients and 95 % confidence intervals for all points of the
#' truncated test record within the fit range.
#'
#' @noRd
final_regression <- function(normalized_data, fit) {
  data <- execute_unnormalize.data(
    normalized_data$data.normalized,
    normalized_data$tangency.point,
    normalized_data$shift
  )
  data <- data[data$otr.idx >= fit$otr.idx.start &
    data$otr.idx <= fit$otr.idx.end, ]
  regression <- stats::lm(y.unnormalized ~ x.unnormalized, data = data)

  # noise-free data is not an issue here, so skip the warning on perfect fits
  confint <- suppressWarnings(stats::confint(regression))
  list("n" = nrow(data), "confint" = unname(confint))
}
