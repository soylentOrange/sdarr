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
                         smooth = 0) {
  # maybe the offset for step 1 needs to be raised later
  raise_offset_times <- 0
  optimum_fit_is_found <- FALSE

  # Give a welcome message
  if (verbose) {
    message("SDAR-algorithm\n")
  }

  # fit range might be searched on smoothed data
  search_data <- prepared_data
  if (smooth > 0) {
    search_data <- smooth_record(prepared_data, smooth)
    if (verbose) {
      message("  Fit range is searched on smoothed data (moving average of ", smooth,
        " points).\n  Note: smoothing is not part of ASTM E3076-18.\n")
    }
  }

  # do step 1 and get optimum fit
  # repeat until the upper index is not the last point in the optimum region
  while (!optimum_fit_is_found) {
    # do step 1:
    normalized_data <- normalize_data(
      data = search_data,
      otr.info = otr.info,
      raise_offset_times = raise_offset_times,
      verbose = verbose.all,
      plot = plot.all,
      plotFun = plotFun.all
    )

    # find best fit
    optimum_fit <- find_linear_regressions(
      normalized_data = normalized_data,
      verbose = verbose.all,
      Nmin_factor = Nmin_factor,
      n.grid = n.grid
    )

    # check if the offset needs to be raised
    optimum_fit_is_found <- !optimum_fit$offset_raise_required

    if (!optimum_fit_is_found) {
      raise_offset_times <- raise_offset_times + 1
    }
  }

  # use original data for the final fit and all of the quality metrics
  if (smooth > 0) {
    transferred <- transfer_fit(
      prepared_data, otr.info, normalized_data, optimum_fit,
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
    plotFun = plotFun.all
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
    verbose = verbose,
    plot = plot,
    plotFun.all = plotFun.all,
    plotFun = plotFun
  )

  # re-do the final fit to find confidence intervals for slope and intercepts
  final.fit <- final_regression(normalized_data, optimum_fit)

  results.labels <- list(
    "finalSlope" = assembled_results$Slope_Determination_Results$finalSlope.unit,
    "finalSlope.conf.low" = assembled_results$Slope_Determination_Results$finalSlope.unit,
    "finalSlope.conf.high" = assembled_results$Slope_Determination_Results$finalSlope.unit,
    "trueIntercept" = assembled_results$Slope_Determination_Results$trueIntercept.unit,
    "trueIntercept.conf.low" = assembled_results$Slope_Determination_Results$trueIntercept.unit,
    "trueIntercept.conf.high" = assembled_results$Slope_Determination_Results$trueIntercept.unit,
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
    "finalSlope.conf.low" = final.fit$confint[2, 1],
    "finalSlope.conf.high" = final.fit$confint[2, 2],
    "trueIntercept" = assembled_results$Slope_Determination_Results$trueIntercept,
    "trueIntercept.conf.low" = final.fit$confint[1, 1],
    "trueIntercept.conf.high" = final.fit$confint[1, 2],
    "y.lowerBound" = assembled_results$Slope_Determination_Results$y.lowerBound,
    "y.upperBound" = assembled_results$Slope_Determination_Results$y.upperBound,
    "x.lowerBound" = assembled_results$Slope_Determination_Results$x.lowerBound,
    "x.upperBound" = assembled_results$Slope_Determination_Results$x.upperBound,
    "Num.Obs.fit" = final.fit$n,
    "Num.Obs.normalized" = assembled_results$Data_Quality_Metrics$Num.Obs.normalized,
    "passed.check" = assembled_results$Slope_Determination_Results$passed.check,
    "passed.check.data" = assembled_results$Data_Quality_Metrics$passed.check,
    "passed.check.fit" = assembled_results$Fit_Quality_Metrics$passed.check,
    "definition" = definition,
    "smooth" = smooth
  ) %>%
    labelled::set_variable_labels(.labels = results.labels)

  # return full results
  results <- list(
    "sdar" = sdar.results,
    "Data_Quality_Metrics" = assembled_results$Data_Quality_Metrics,
    "Fit_Quality_Metrics" = assembled_results$Fit_Quality_Metrics
  )

  # append plot
  if (plotFun || plotFun.all) {
    results <- results %>% append(list("plots" = list(
      "final.fit" = assembled_results$plots$plot.fit
    )))
  }

  # append more plots
  if (plotFun.all) {
    results$plots <- results$plots %>% append(list(
      "otr" = assembled_results$plots$plot.otr,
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
    "lazy" = FALSE,
    "version" = as.character(utils::packageVersion("sdarr"))
  )

  # return results
  structure(results, class = "sdarr_result")
}


#' @title SDAR-Algorithm
#'
#' @description Run the SDAR-algorithm as standardized in "ASTM E3076-18". All
#'   possible windows within the search range are evaluated. The linear
#'   regressions are calculated from cumulated sums, so also test data with high
#'   resolution can be analyzed in reasonable time.
#'
#' @section Engineering vs. true stress and strain:
#'   The algorithm itself does not depend on the definition of the data, but the
#'   resulting slope does (see [engineering_to_true()]). By default, data is used
#'   as is. Set `definition.data` to the definition of your data to have it
#'   reported in the results. Set `definition.fit` to have the data converted
#'   before the analysis, e.g. use `definition.data = "engineering"` and
#'   `definition.fit = "true"` to get a Young's modulus for finite element
#'   analysis from a tensile test. Data beyond the maximum engineering stress is
#'   removed before a conversion.
#'
#'   Do not use the conversion for force-displacement data and bending tests.
#'
#' @section Smoothing:
#'   For noisy data, the window with the lowest normalized residual tends to be
#'   too long, as noise hides the beginning of the curvature. Set `smooth` to have
#'   the fit range searched on smoothed data (moving average of x and y). The final
#'   linear regression and all quality metrics always use the original data. The
#'   number of points used for smoothing is given in the results. Note that
#'   smoothing is not part of ASTM E3076-18.
#'
#'   The number of points should be 2 % to 3 % of the points in the search range,
#'   which is used for `smooth = "auto"`. Smoothing over too many points increases
#'   the error of the slope.
#'
#' @references Lucon, E. (2019). Use and validation of the slope determination
#'   by the analysis of residuals (SDAR) algorithm (NIST TN 2050; p. NIST TN
#'   2050). National Institute of Standards and Technology.
#'   \doi{10.6028/NIST.TN.2050}
#'
#' @references Standard Practice for Determination of the Slope in the Linear
#'   Region of a Test Record (ASTM E3076-18). (2018). \doi{10.1520/E3076-18}
#'
#' @references Graham, S., & Adler, M. (2011). Determining the Slope and Quality
#'   of Fit for the Linear Part of a Test Record. Journal of Testing and
#'   Evaluation - J TEST EVAL, 39. \doi{10.1520/JTE103038}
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
#'     range. Defaults to 0.2 as given in ASTM E3076-18.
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
#'   E3076-18.
#'
#' @seealso [sdar_downsample()] for an accelerated variant for very large test
#'   records and [sdar_lazy()] for the random sub-sampling modification of the
#'   SDAR-algorithm.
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
#' # get Young's modulus for true stress and strain (e.g. for FEA)
#' result_true <- sdar(Al_6060_T66, strain, stress,
#'   verbose = FALSE, plot = FALSE,
#'   definition.data = "engineering", definition.fit = "true"
#' )
#' result_true$sdar$finalSlope
#'
#' @returns A list containing a data.frame with the results of the final fit,
#'   lists with the quality- and fit-metrics, a list containing the crated
#'   plot-functions, and a list with the settings. See [sdar_report()] for
#'   creating a report.
#'
#' @export
sdar <- function(data, x, y,
                 verbose = TRUE,
                 plot = TRUE,
                 ...,
                 definition.data = "unspecified",
                 definition.fit = definition.data,
                 smooth = 0) {
  input <- prepare_input(
    data, rlang::enquo(x), rlang::enquo(y), rlang::list2(...),
    definition.data, definition.fit, verbose, plot
  )

  # execute the SDAR-algorithm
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
    smooth = check_smooth(smooth, input$prepared_data)
  )
}
