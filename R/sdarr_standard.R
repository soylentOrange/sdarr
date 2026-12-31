#' Hint for test records with a sudden end of the linear region
#' @noRd
hint_smoothing <- function(smooth) {
  if (smooth > 0) {
    return("")
  }
  paste(
    " If the linear region ends abruptly, smooth = \"auto\" might help",
    "(not part of ASTM E3076)."
  )
}

#' Check if the fit range is probably beyond the yield point
#'
#' @description
#' The first point of the test record is the origin of the normalized data. A line
#' within the linear region is close to it, or below it in case of a toe region. The
#' distance is given as fraction of the upper bound of the fit range: for a fraction of
#' 0.25, the slope is 25% lower than the slope of the line from the first point to the
#' upper end of the fit range.
#'
#' @noRd
is_beyond_yield <- function(data.normalized, fit, limit = 0.25) {
  y.upperBound <- data.normalized$y.normalized[data.normalized$otr.idx == fit$otr.idx.end]
  fit$b > limit * y.upperBound
}

#' Check if the fit range is probably affected by a toe region
#'
#' @description
#' The slope of a test record does not increase above the start of the linear region.
#' If the fit range contains a part of the toe region, the slope at its start is lower
#' than the slope of a part above. Each part has a third of the points of the fit
#' range. The difference needs to exceed 1% of the final slope, in addition to three
#' times the standard errors of both slopes.
#'
#' @noRd
is_affected_by_toe <- function(data.normalized, fit, limit = 0.01) {
  start <- which(data.normalized$otr.idx == fit$otr.idx.start)
  end <- which(data.normalized$otr.idx == fit$otr.idx.end)
  size <- max(5, round((end - start + 1) / 3))
  samples <- nrow(data.normalized)
  if (start + 2 * size - 1 > samples) {
    return(FALSE)
  }

  first <- c(start, seq.int(start + size, samples - size + 1))
  parts <- window_slopes(
    window_sums(data.normalized$x.normalized, data.normalized$y.normalized),
    first, first + size - 1
  )
  above <- (parts$slope - 3 * parts$error)[-1]
  above <- above[is.finite(above)]
  length(above) > 0 &&
    isTRUE(max(above) - parts$slope[1] - 3 * parts$error[1] > limit * fit$m)
}

#' Run the SDAR algorithm on prepared data
#' @noRd
sdar_execute <- function(prepared_data,
                         otr.info,
                         verbose.all = FALSE,
                         verbose = TRUE,
                         plot.all = FALSE,
                         plot = TRUE,
                         plotFun.all = FALSE,
                         plotFun = FALSE,
                         Nmin_factor = 0.2,
                         n.grid = NULL,
                         definition = "unspecified",
                         smooth = 0,
                         limits = NULL,
                         edition = "2018") {
  # maybe the offset for step 1 needs to be raised later
  raise_offset_times <- 0
  optimum_fit_is_found <- FALSE

  # Give a welcome message
  if (verbose) {
    message("SDAR algorithm\n")
  }

  # fit range might be searched on smoothed data
  search_data <- prepared_data
  if (smooth > 0) {
    search_data <- smooth_record(prepared_data, smooth)
    if (verbose) {
      message(
        "  Fit range is searched on smoothed data (moving average of ", smooth,
        " points).\n  Note: smoothing is not part of ASTM E3076.\n"
      )
    }
  }

  # fit range might be searched within limits of y
  limited <- !is.null(limits$y.min) || !is.null(limits$y.max)
  if (limited) {
    search_data <- search_data[limited_rows(prepared_data$y.data, limits), ]
    if (verbose) {
      message(
        "  Fit range is searched ", describe_limits(limits, otr.info$y$unit),
        ".\n  Note: limits of y are not part of ASTM E3076.\n"
      )
    }
  }

  # do step 1 and get optimum fit
  # repeat until the upper index is not the last point in the optimum region
  while (!optimum_fit_is_found) {
    # do step 1:
    normalized_data <- tryCatch(
      normalize_data(
        data = search_data,
        otr.info = otr.info,
        raise_offset_times = raise_offset_times,
        edition = edition,
        verbose = verbose.all,
        plot = plot.all,
        plotFun = plotFun.all
      ),
      sdarr_no_fit_region = function(error) {
        stop(conditionMessage(error), hint_smoothing(smooth), call. = FALSE)
      }
    )

    # find best fit
    optimum_fit <- find_linear_regressions(
      normalized_data = normalized_data,
      verbose = verbose.all,
      Nmin_factor = Nmin_factor,
      n.grid = n.grid
    )

    # check if the offset needs to be raised, which ends at the maximum of y in
    # the edition of 2025 (6.6.1)
    ends_at_maximum <- edition != "2018" && optimum_fit$offset_raise_required &&
      normalized_data$tangency.point$is.maximum
    optimum_fit_is_found <- !optimum_fit$offset_raise_required || ends_at_maximum

    if (!optimum_fit_is_found) {
      raise_offset_times <- raise_offset_times + 1
    }
  }

  # use the complete original data for the final fit and all of the quality metrics
  if (smooth > 0 || limited) {
    transferred <- transfer_fit(
      prepared_data, otr.info, normalized_data, optimum_fit, raise_offset_times, limited,
      verbose = verbose.all, plot = plot.all, plotFun = plotFun.all
    )
    normalized_data <- transferred$normalized_data
    optimum_fit <- transferred$fit
  }

  # check data quality on the final search range
  data_quality_metrics <- check_data_quality(
    data.normalized = normalized_data$data.normalized,
    verbose = verbose.all,
    plot = plot.all,
    plotFun = plotFun.all,
    edition = edition
  )

  # check fit quality
  fit_quality_metrics <- check_fit_quality(
    data.normalized = normalized_data$data.normalized,
    fit = optimum_fit,
    verbose = verbose.all,
    plot = plot.all,
    plotFun = plotFun.all
  )

  # un-normalize data and summarize
  assembled_results <- assemble_report(
    normalized_data = normalized_data,
    otr.info = otr.info,
    dataQualityMetrics = data_quality_metrics,
    fit = optimum_fit,
    fitQualityMetrics = fit_quality_metrics,
    edition = edition,
    limits = limits,
    verbose = verbose,
    plot = plot,
    plotFun.all = plotFun.all,
    plotFun = plotFun
  )

  # The fit range might be found beyond the yield point, if the linear region has few
  # points only, ends abruptly (e.g. at an upper yield point), or is followed by strong
  # hardening. The fitted line is far above the first point of the record then.
  beyond_yield <- is_beyond_yield(normalized_data$data.normalized, optimum_fit)
  if (beyond_yield) {
    y.limit <- signif(assembled_results$Slope_Determination_Results$y.lowerBound, 3)
    warning("The fit range is probably beyond the yield point: the fitted line is far ",
      "above the start of the test record. Repeat the analysis with y.max = ",
      format(y.limit), ", i.e. below this fit range.", hint_smoothing(smooth),
      call. = FALSE
    )
  }

  # The toe region at the start of the test record has a lower slope, e.g. due to
  # seating of the specimen.
  toe <- !beyond_yield && is_affected_by_toe(normalized_data$data.normalized, optimum_fit)
  if (toe) {
    warning("The fit range is probably affected by a toe region: the slope of the test ",
      "record increases above the start of the fit range. Examine the plot of the ",
      "final fit. y.min can be used to ignore the toe region when searching the fit ",
      "range (not part of ASTM E3076).",
      call. = FALSE
    )
  }

  # get the number of points for the final fit
  points.fit <- sum(dplyr::between(
    normalized_data$data.normalized$otr.idx,
    optimum_fit$otr.idx.start, optimum_fit$otr.idx.end
  ))

  results.labels <- list(
    "finalSlope" = assembled_results$Slope_Determination_Results$finalSlope.unit,
    "trueIntercept" = assembled_results$Slope_Determination_Results$trueIntercept.unit,
    "y.lowerBound" = assembled_results$Slope_Determination_Results$y.unit,
    "y.upperBound" = assembled_results$Slope_Determination_Results$y.unit,
    "x.lowerBound" = assembled_results$Slope_Determination_Results$x.unit,
    "x.upperBound" = assembled_results$Slope_Determination_Results$x.unit,
    "Num.Obs.fit" = "(points in final fit)",
    "Num.Obs.normalized" = "(points in normalized data)",
    "passed.check" = "(all checks)",
    "passed.check.data" = "(data quality checks)",
    "passed.check.fit" = "(fit quality checks)",
    "smooth" = "(points used for smoothing)"
  )

  sdar.results <- data.frame(
    "finalSlope" = assembled_results$Slope_Determination_Results$finalSlope,
    "trueIntercept" = assembled_results$Slope_Determination_Results$trueIntercept,
    "y.lowerBound" = assembled_results$Slope_Determination_Results$y.lowerBound,
    "y.upperBound" = assembled_results$Slope_Determination_Results$y.upperBound,
    "x.lowerBound" = assembled_results$Slope_Determination_Results$x.lowerBound,
    "x.upperBound" = assembled_results$Slope_Determination_Results$x.upperBound,
    "Num.Obs.fit" = points.fit,
    "Num.Obs.normalized" = assembled_results$Data_Quality_Metrics$Num.Obs.normalized,
    "passed.check" = assembled_results$Slope_Determination_Results$passed.check,
    "passed.check.data" = assembled_results$Data_Quality_Metrics$passed.check,
    "passed.check.fit" = assembled_results$Fit_Quality_Metrics$passed.check,
    "definition" = definition,
    "smooth" = smooth
  ) |>
    set_units(.labels = results.labels)

  # return full results
  results <- list(
    "sdar" = sdar.results,
    "Data_Quality_Metrics" = assembled_results$Data_Quality_Metrics,
    "Fit_Quality_Metrics" = assembled_results$Fit_Quality_Metrics
  )

  # append plot
  if (plotFun || plotFun.all) {
    results$plots <- list("final.fit" = assembled_results$plots$plot.fit)
  }

  # append more plots
  if (plotFun.all) {
    results$plots <- c(results$plots, list(
      "otr" = assembled_results$plots$plot.otr,
      "tangency" = assembled_results$plots$plot.tangency,
      "normalized" = assembled_results$plots$plot.normalized,
      "hist.x" = assembled_results$Data_Quality_Metrics$digitalResolution$plots$hist.x,
      "hist.y" = assembled_results$Data_Quality_Metrics$digitalResolution$plots$hist.y,
      "residuals" = assembled_results$Fit_Quality_Metrics$plots$plot.residuals
    ))

    results$Data_Quality_Metrics$digitalResolution$plots <- NULL
    results$Fit_Quality_Metrics$plots <- NULL
  }

  # append settings
  results$settings <- list(
    "Nmin_factor" = Nmin_factor,
    "raise_offset_times" = raise_offset_times,
    "definition" = definition,
    "smooth" = smooth,
    "n.grid" = n.grid,
    "edition" = edition,
    "ends_at_maximum" = ends_at_maximum,
    "beyond_yield" = beyond_yield,
    "toe" = toe,
    "y.min" = limits$y.min,
    "y.max" = limits$y.max,
    "version" = as.character(utils::packageVersion("sdarr"))
  )

  # return results
  structure(results, class = "sdarr_result")
}


#' @title SDAR Algorithm
#'
#' @description Run the SDAR algorithm as standardized in ASTM E3076. All
#'   possible windows within the search range are evaluated. The linear
#'   regressions are calculated from cumulated sums, so also test data with high
#'   resolution can be analyzed in reasonable time.
#'
#' @section Editions of the standard:
#'   By default, the edition ASTM E3076-25 is used. Set `edition = "2018"` for ASTM
#'   E3076-18, e.g. to reproduce previous results. The slope is found by the same
#'   procedure. The editions differ in:
#'   * the digital resolution (6.5), which is given in bits (`Resolution_in_bits`)
#'     with at least 11 bits required for the edition of 2025. The relative
#'     resolution is 11 divided by this value. The result is limited to 12 bits.
#'   * test records without a knee, e.g. of brittle materials (6.6.1): the edition of
#'     2025 gives a result when the linear region extends to the maximum of y. An
#'     error is given for the edition of 2018.
#'
#' @section Engineering vs. true stress and strain:
#'   The algorithm itself does not depend on the definition of the data, but the
#'   resulting slope does (see [engineering_to_true()]). By default, data is used
#'   as is, i.e. engineering values are analyzed as engineering values and true
#'   values as true values. Set `definition.data` to the definition of your data to
#'   have it reported in the results. Set `definition.fit` as well to have the data
#'   converted before the analysis. Data beyond the maximum engineering stress is
#'   removed before a conversion.
#'
#'   Use engineering values to report the results of a tensile test. For metals,
#'   Young's modulus in true values typically differs by less than 0.5%. The
#'   linear region of very soft metals might not be found in true values, as the
#'   curve can be nearly straight for a long range after yielding. The quality
#'   checks do not pass in this case.
#'
#'   Force-displacement data and bending tests can be analyzed as well, but only as
#'   is: the conversion between engineering and true values requires a homogeneous,
#'   uniaxial stress, i.e. stress and strain from a tensile test. Do not set
#'   `definition.data` and `definition.fit` in this case.
#'
#' @section Smoothing:
#'   For noisy data, the window with the lowest normalized residual tends to be
#'   too long, as noise hides the beginning of the curvature. Set `smooth` to have
#'   the fit range searched on smoothed data (moving average of x and y). The final
#'   linear regression and all quality metrics always use the original data. The
#'   number of points used for smoothing is given in the results. Note that
#'   smoothing is not part of ASTM E3076.
#'
#'   The number of points should be 2% to 3% of the points in the search range,
#'   which is used for `smooth = "auto"`. Smoothing over too many points increases
#'   the error of the slope.
#'
#'   Smoothing is worthwhile for a relative y-noise above approx. 0.3, see the data
#'   quality metrics. The error of the slope is small anyway with less noise. It
#'   might also help if the linear region ends abruptly, see below.
#'
#' @section Limiting the fit range:
#'   There are two reasons for an incorrect fit range, which give a warning (both were
#'   also described by Kozar, 2025):
#'   * **Toe region:** the slope is lower at the start of the test record, e.g. due to
#'     slack or seating of the specimen. The warning is given if the slope increases
#'     by more than 1% above the start of the fit range (considering its standard
#'     error). It might be missing if there are only few points in the linear region.
#'   * **Fit range beyond the yield point:** the search range depends on the maximum of
#'     y. The linear region might be missed if it has too few points, ends abruptly
#'     (e.g. at an upper yield point), or is followed by strong hardening. The warning
#'     is given if the fitted line is far above the first point of the test record,
#'     i.e. by more than 25% of the upper bound of the fit range.
#'
#'   Use `y.min` to ignore the toe region and `y.max` to ignore the data beyond the
#'   yield point when searching the fit range. This is not part of ASTM E3076, so it is
#'   given in the remarks of [sdar_report()]. Examine the plot of the final fit to
#'   select the limits, and use the same limits for all specimens of a test series.
#'
#'   Do not remove the toe region from the data instead: the quality metrics refer to
#'   the range from the first point to the tangency point. A small fit range might pass
#'   the check only because a part of the test record is missing. With `y.min` and
#'   `y.max`, the complete test record is used for the quality metrics.
#'
#' @references Lucon, E. (2019). Use and validation of the slope determination
#'   by the analysis of residuals (SDAR) algorithm (NIST Technical Note 2050).
#'   National Institute of Standards and Technology.
#'   \doi{10.6028/NIST.TN.2050}
#'
#' @references Standard Practice for Determination of the Slope in the Linear
#'   Region of a Test Record (ASTM E3076-25). (2025). \doi{10.1520/E3076-25}
#'
#' @references Standard Practice for Determination of the Slope in the Linear
#'   Region of a Test Record (ASTM E3076-18). (2018). \doi{10.1520/E3076-18}
#'
#' @references Graham, S., & Adler, M. (2011). Determining the Slope and Quality
#'   of Fit for the Linear Part of a Test Record. Journal of Testing and
#'   Evaluation, 39(2), 260-268. \doi{10.1520/JTE103038}
#'
#' @references Kozar, R. W. (2025). Experiences Using ASTM E3076-18 to Analyze
#'   Uniaxial Tensile Data. In: Application of Automation Technology and Advanced
#'   Analysis Techniques in Fatigue and Fracture Testing: 7th Volume (ASTM STP
#'   1654), 52-69. \doi{10.1520/STP165420240022}
#'
#' @param data Data record to analyze. Labels of the data columns will be used
#'   as units.
#'
#' @param x,y <[`tidy-select`][dplyr::dplyr_tidy_select]> Columns with x and y
#'   within data.
#'
#' @param verbose,plot Give a summarizing report / show a plot of the final fit.
#'
#' @param ... <[`dynamic-dots`][rlang::dyn-dots]> Pass additional parameters:
#'   * `verbose.all`, `plot.all`: set to `TRUE` to get additional diagnostic
#'     information during processing data.
#'   * `Nmin_factor`: minimum size of the fit range as fraction of the search
#'     range. Defaults to 0.2 as given in ASTM E3076.
#'   * `nu`, `loading`: see [engineering_to_true()].
#'   * `strain.scale`: factor to get dimensionless strain from x, e.g. 0.01 when
#'     strain is given in percent. Only used for converting data.
#'
#' @param definition.data Definition of stress and strain in the data. One of
#'   `"unspecified"`, `"engineering"`, or `"true"`.
#'
#' @param definition.fit Definition of stress and strain to be used for the
#'   analysis. Defaults to the definition of the data.
#'
#' @param smooth Number of points (odd) for smoothing the data when searching for
#'   the fit range or `"auto"`. Defaults to 0, i.e. no smoothing as given in ASTM
#'   E3076.
#'
#' @param y.min,y.max Limits of y for searching the fit range (in units of y). Points
#'   before `y.min` is reached and after `y.max` is exceeded are ignored. Defaults to
#'   `NULL`, i.e. no limits as given in ASTM E3076. The quality metrics are always
#'   calculated for the complete test record. The limits refer to the converted values
#'   if `definition.fit` differs from `definition.data`.
#'
#' @param edition Edition of the standard, either `"2025"` (ASTM E3076-25, default)
#'   or `"2018"` (ASTM E3076-18).
#'
#' @seealso [sdar_downsample()] for an accelerated variant for very large test
#'   records.
#'
#' @examples
#' # Synthesize a test record resembling EN AW-6060-T66
#' # Explicitly set names to "strain" and "stress".
#'
#' Al_6060_T66 <- synthesize_test_data(
#'   slope = 69000,
#'   yield.y = 160,
#'   ultimate.y = 215,
#'   ultimate.x = 0.08,
#'   x.name = "strain",
#'   y.name = "stress",
#'   toe.start.y = 3, toe.end.y = 10,
#'   toe.start.slope = 13600,
#'   enob.x = 12
#' )
#'
#' # use sdar() to analyze the synthetic test record
#' # will print a report and give a plot of the final fit
#' result <- sdar(Al_6060_T66, strain, stress)
#'
#' # ignore the toe region when searching the fit range
#' sdar(Al_6060_T66, strain, stress, y.min = 15, verbose = FALSE, plot = FALSE)$sdar
#'
#' # convert the engineering values and analyze true stress and strain
#' result_true <- sdar(Al_6060_T66, strain, stress,
#'   verbose = FALSE, plot = FALSE,
#'   definition.data = "engineering", definition.fit = "true"
#' )
#' result_true$sdar$finalSlope
#'
#' @returns A list containing a data.frame with the results of the final fit,
#'   lists with the quality and fit metrics, a list containing the crated
#'   plot functions, and a list with the settings. See [sdar_report()] for
#'   creating a report.
#'
#' @export
sdar <- function(data, x, y,
                 verbose = TRUE,
                 plot = TRUE,
                 ...,
                 definition.data = "unspecified",
                 definition.fit = definition.data,
                 smooth = 0,
                 y.min = NULL,
                 y.max = NULL,
                 edition = "2025") {
  edition <- check_edition(edition)
  input <- prepare_input(
    data, rlang::enquo(x), rlang::enquo(y), rlang::list2(...),
    definition.data, definition.fit, verbose, plot
  )

  limits <- check_limits(y.min, y.max, input$prepared_data)
  search_data <- input$prepared_data[limited_rows(input$prepared_data$y.data, limits), ]

  # execute the SDAR algorithm
  sdar_execute(
    prepared_data = input$prepared_data,
    otr.info = input$otr.info,
    verbose.all = input$parameters$verbose.all,
    verbose = input$verbose,
    plot.all = input$parameters$plot.all,
    plot = input$plot,
    plotFun.all = TRUE,
    plotFun = TRUE,
    Nmin_factor = input$parameters$Nmin_factor,
    definition = input$definition,
    smooth = check_smooth(smooth, search_data, edition),
    limits = limits,
    edition = edition
  )
}
