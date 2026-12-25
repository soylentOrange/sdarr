#' Run the SDAR algorithm with random sub-sampling
#' @noRd
sdar_execute.lazy <- function(prepared_data,
                              otr.info,
                              normalized_data.hint = NULL,
                              n.fit,
                              n.candidates,
                              optimum.range.size,
                              cutoff_probability,
                              quality_penalty,
                              verbose.all = FALSE,
                              verbose = TRUE,
                              plot.all = FALSE,
                              plot = TRUE,
                              plotFun.all = FALSE,
                              plotFun = FALSE,
                              Nmin_factor = 0.2,
                              definition = "unspecified") {
  # Give a (long) welcome message
  if (verbose) {
    message("Random sub-sampling modification of the SDAR-algorithm\n")
  }

  # maybe the offset for step 1 needs to be raised later
  raise_offset_times <- 0
  optimum_fits_are_found <- FALSE

  # do step 1, check data quality, and get optimum fit
  # repeat until the upper index is not the last point in the optimum region
  while (!optimum_fits_are_found) {
    # step 1, normalize
    if (!is.null(normalized_data.hint)) {
      # use given hint
      normalized_data <- normalized_data.hint
      normalized_data.hint <- NULL
    } else {
      # do the normalization
      normalized_data <- normalize_data(
        data = prepared_data,
        otr.info = otr.info,
        raise_offset_times = raise_offset_times,
        verbose = verbose.all,
        plot = plot.all,
        plotFun = plotFun.all
      )
    }

    # find optimum fits and determine summary of data & fit quality metrics
    optimum_fits <- find_linear_regressions.subsampled(
      normalized_data,
      n.fit,
      n.candidates,
      optimum.range.size,
      Nmin_factor = Nmin_factor) %>%

      # penalize result by data quality metrics
      dplyr::mutate(data.quality.penalty = 1.0) %>%
      dplyr::mutate(data.quality.penalty = dplyr::case_when(
        data.quality.check.passed.check.noise.y == FALSE ~ data.quality.penalty * quality_penalty,
        TRUE ~ data.quality.penalty)) %>%
      dplyr::mutate(data.quality.penalty = dplyr::case_when(
        data.quality.check.passed.check.noise.x == FALSE ~ data.quality.penalty * quality_penalty,
        TRUE ~ data.quality.penalty)) %>%
      dplyr::mutate(data.quality.penalty = dplyr::case_when(
        data.quality.check.passed.check.resolution.y == FALSE ~ data.quality.penalty * quality_penalty,
        TRUE ~ data.quality.penalty)) %>%
      dplyr::mutate(data.quality.penalty = dplyr::case_when(
        data.quality.check.passed.check.resolution.x == FALSE ~ data.quality.penalty * quality_penalty,
        TRUE ~ data.quality.penalty)) %>%
      dplyr::mutate(offset_raise.weighed = dplyr::case_when(
        offset_raise_required ~ -data.quality.penalty,
        TRUE ~ data.quality.penalty))

    # judge by weighed majority decision if an offset raise is required
    if (mean(optimum_fits$offset_raise.weighed) >= 0) {
      optimum_fits_are_found <- TRUE
    }

    # repeat otherwise
    if (!optimum_fits_are_found) {
      raise_offset_times <- raise_offset_times + 1
    }
  }

  # discard fits when offset raise would be required or numerical problem in fitting occurred
  optimum_fits.nrow <- nrow(optimum_fits)
  optimum_fits <- optimum_fits %>%
    dplyr::filter(.data$offset_raise_required == FALSE) %>%
    dplyr::mutate("norm.residual" = dplyr::case_when(
      .data$norm.residual < 10 * .Machine$double.eps ~ 10 * .Machine$double.eps,
      TRUE ~ .data$norm.residual
    ))

  # calculate success rate of quality checks
  passed.check.data <- nrow(optimum_fits %>%
    dplyr::filter(.data$data.quality.check.passed.check == TRUE)) / optimum_fits.nrow
  passed.check.fit <- nrow(optimum_fits %>%
    dplyr::filter(.data$passed.check == TRUE)) / optimum_fits.nrow
  passed.check <- nrow(optimum_fits %>%
    dplyr::filter(.data$data.quality.check.passed.check == TRUE) %>%
    dplyr::filter(.data$passed.check == TRUE)) / optimum_fits.nrow

  # give a message on success rate of data and fit quality checks
  if (verbose) {
    message("  Random sub-sampling information:")

    message(paste0(
      "      ", optimum.range.size,
      " points of ", nrow(normalized_data$data.normalized),
      " points in the normalized range were used."
    ))
    message(paste0("      ", round(passed.check.data * 100, 1), " % of the sub-samples passed the data quality checks."))
    message(paste0("      ", round(passed.check.fit * 100, 1), " % of the sub-samples passed the fit quality checks."))
    message(paste0("      ", round(passed.check * 100, 1), " % of the sub-samples passed all quality checks.\n  "))
  }

  # get numerically stable fits and add weights
  optimum_fits <- optimum_fits %>%
    # penalize by fit quality metrics
    dplyr::mutate("fit.quality.penalty" = 1.0) %>%
    dplyr::mutate("fit.quality.penalty" = dplyr::case_when(
      fit.quality.passed.Fit_range == FALSE ~ .data$fit.quality.penalty * quality_penalty,
      TRUE ~ .data$fit.quality.penalty
    )) %>%
    dplyr::mutate("fit.quality.penalty" = dplyr::case_when(
      .data$fit.quality.passed.fourth_quartile == FALSE ~ .data$fit.quality.penalty * quality_penalty,
      TRUE ~ .data$fit.quality.penalty
    )) %>%
    dplyr::mutate("fit.quality.penalty" = dplyr::case_when(
      .data$fit.quality.passed.first_quartile == FALSE ~ .data$fit.quality.penalty * quality_penalty,
      TRUE ~ .data$fit.quality.penalty
    )) %>%
    dplyr::mutate("quality.penalty" = .data$fit.quality.penalty * .data$data.quality.penalty) %>%
    dplyr::mutate("weight" = .data$quality.penalty / .data$norm.residual) %>%
    dplyr::select(-c(
      "offset_raise_required",
      "data.quality.penalty",
      "fit.quality.penalty",
      "quality.penalty",
      "offset_raise.weighed"
    ))

  # use linear regression to find weighed means of results
  # (otr.idx.start and .end, y and x bounds)
  # will be used for reporting the results
  weighed.results <- optimum_fits %>%
    dplyr::select(c(
      "weight", "otr.idx.start", "otr.idx.end",
      "y.lowerBound", "y.upperBound",
      "x.lowerBound", "x.upperBound"
    )) %>%
    as.list() %>%
    {
      res <- .
      weight <- .[["weight"]]
      res$weight <- NULL
      res %>%
        purrr::map(carrier::crate(function(value) {
          list(
            "value" = value,
            "weight" = weight
          )
        }, weight = weight)) %>%
        purrr::map(carrier::crate(function(value) {
          fit <- stats::lm(value ~ 1,
            data = data.frame(
              "value" = value$value,
              "weights" = value$weight
            ),
            weights = weights
          )
          conf <- if (length(value$value) > 1) {
            stats::confint(fit)
          } else {
            c(NA_real_, NA_real_)
          }
          list(
            "value" = fit$coefficients[[1]],
            "conf.low" = conf[[1]],
            "conf.high" = conf[[2]]
          )
        }))
    } %>%
    as.data.frame() %>%
    {
      value <- .
      new.names <- names(value) %>% stringr::str_replace(stringr::coll(".value"), "")
      value %>% magrittr::set_names(new.names)
    }

  # check data quality on the finally selected range
  data_quality_metrics <- check_data_quality(
    data.normalized = normalized_data$data.normalized,
    verbose = verbose.all,
    plot = plot.all,
    plotFun = plotFun.all
  )

  # linear regression on (complete) normalized data
  # use the closest available points as limits (data might contain gaps)
  otr.idx.available <- normalized_data$data.normalized$otr.idx
  closest_index <- function(value) {
    otr.idx.available[which.min(abs(otr.idx.available - value))]
  }
  optimum.otr.idx.start <- closest_index(weighed.results[[1, "otr.idx.start"]])
  optimum.otr.idx.end <- closest_index(weighed.results[[1, "otr.idx.end"]])
  fit.input <- normalized_data$data.normalized %>%
    dplyr::filter(dplyr::between(
      .data$otr.idx,
      optimum.otr.idx.start,
      optimum.otr.idx.end
      ))

  # use basic .lm.fit
  fit.result <- .lm.fit(
    cbind(1, fit.input$x.normalized),
    fit.input$y.normalized
  )

  optimum_fit <- data.frame(
    "m" = fit.result$coefficients[2],
    "b" = fit.result$coefficients[1],
    "otr.idx.start" = optimum.otr.idx.start,
    "otr.idx.end" = optimum.otr.idx.end
  )

  # check fit quality
  fit_quality_metrics <- check_fit_quality(
    data.normalized = normalized_data$data.normalized,
    fit = optimum_fit,
    verbose = verbose.all,
    plot = plot.all,
    plotFun = plotFun.all
  )

  # find confidence intervals for slope and intercept from the final fit on all
  # of the data within the estimated fit range
  final.fit <- final_regression(normalized_data, optimum_fit)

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

  # get labels for results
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
    "y.lowerBound.conf.low" = assembled_results$Slope_Determination_Results$y.unit,
    "y.upperBound.conf.low" = assembled_results$Slope_Determination_Results$y.unit,
    "x.lowerBound.conf.low" = assembled_results$Slope_Determination_Results$x.unit,
    "x.upperBound.conf.low" = assembled_results$Slope_Determination_Results$x.unit,
    "y.lowerBound.conf.high" = assembled_results$Slope_Determination_Results$y.unit,
    "y.upperBound.conf.high" = assembled_results$Slope_Determination_Results$y.unit,
    "x.lowerBound.conf.high" = assembled_results$Slope_Determination_Results$x.unit,
    "x.upperBound.conf.high" = assembled_results$Slope_Determination_Results$x.unit,
    "Num.Obs.fit" = "(points in final fit)",
    "Num.Obs.subsampled" = "(points in sub-sampled data range)",
    "Num.Obs.normalized" = "(points in normalized data range)",
    "passed.check" = "(all checks)",
    "passed.check.data" = "(data quality checks)",
    "passed.check.fit" = "(fit quality checks)"
  )

  # assemble results
  sdar.results <- data.frame(
    "finalSlope" = assembled_results$Slope_Determination_Results$finalSlope,
    "finalSlope.conf.low" = final.fit$confint[2, 1],
    "finalSlope.conf.high" = final.fit$confint[2, 2],
    "trueIntercept" = assembled_results$Slope_Determination_Results$trueIntercept,
    "trueIntercept.conf.low" = final.fit$confint[1, 1],
    "trueIntercept.conf.high" = final.fit$confint[1, 2],
    "y.lowerBound" = assembled_results$Slope_Determination_Results$y.lowerBound,
    "y.lowerBound.conf.low" = weighed.results[[1, "y.lowerBound.conf.low"]],
    "y.lowerBound.conf.high" = weighed.results[[1, "y.lowerBound.conf.high"]],
    "y.upperBound" = assembled_results$Slope_Determination_Results$y.upperBound,
    "y.upperBound.conf.low" = weighed.results[[1, "y.upperBound.conf.low"]],
    "y.upperBound.conf.high" = weighed.results[[1, "y.upperBound.conf.high"]],
    "x.lowerBound" = assembled_results$Slope_Determination_Results$x.lowerBound,
    "x.lowerBound.conf.low" = weighed.results[[1, "x.lowerBound.conf.low"]],
    "x.lowerBound.conf.high" = weighed.results[[1, "x.lowerBound.conf.high"]],
    "x.upperBound" = assembled_results$Slope_Determination_Results$x.upperBound,
    "x.upperBound.conf.low" = weighed.results[[1, "x.upperBound.conf.low"]],
    "x.upperBound.conf.high" = weighed.results[[1, "x.upperBound.conf.high"]],
    "Num.Obs.fit" = final.fit$n,
    "Num.Obs.subsampled" = optimum.range.size,
    "Num.Obs.normalized" = assembled_results$Data_Quality_Metrics$Num.Obs.normalized,
    "passed.check" = assembled_results$Slope_Determination_Results$passed.check,
    "passed.check.data" = assembled_results$Data_Quality_Metrics$passed.check,
    "passed.check.fit" = assembled_results$Fit_Quality_Metrics$passed.check,
    "definition" = definition,
    "smooth" = 0,
    "method" = "SDAR with random sub-sampling"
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
    "smooth" = 0,
    "n.grid" = NULL,
    "lazy" = TRUE,
    "version" = as.character(utils::packageVersion("sdarr"))
  )

  # return results
  return(results)
}

#' @title Random Sub-Sampling Variant of the SDAR-Algorithm
#'
#' @description Run a random sub-sampling modification of the SDAR algorithm as
#'   standardized in "ASTM E3076-18". The lazy variant of the algorithm will use
#'   several random sub-samples of the data to find an estimate for the fit-range
#'   within the data. The final fit uses all data points within this range.
#'
#' @details The variant was introduced, when [sdar()] was slow for test data with
#'   high resolution. This is not the case anymore, so prefer [sdar()], which
#'   always finds the optimum fit range, or [sdar_downsample()] for very large
#'   test records.
#'
#' @note As random values are drawn, set a [`random seed`][base::RNG] beforehand to
#'   get reproducible results.
#'
#' @inherit sdar references
#' @inheritSection sdar Engineering vs. true stress and strain
#' @inheritParams sdar
#'
#' @param n.fit Repetitions of drawing a random sub-sample from the data in the
#'   normalized range and finding a fitting range to find an estimate for the
#'   final fitting range.
#'
#' @param cutoff_probability Cut-off probability for estimating optimum size of
#'   sub-sampled data range via logistic regression, which is predicting if
#'   sub-sampled data will pass the quality checks. Given relative to the maximum
#'   of the predicted probability.
#'
#' @param ... <[`dynamic-dots`][rlang::dyn-dots]> Pass additional parameters. In
#'   addition to the ones given in [sdar()]:
#'   * `enforce_subsampling`: set to `TRUE` to run the random sub-sampling
#'     algorithm even though it requires more fits than the standard
#'     SDAR-algorithm.
#'   * `n.candidates`: number of fits used from each of the sub-samples.
#'     Defaults to 5.
#'   * `quality_penalty`: factor to down-weight fits with inferior data- and
#'     fit-quality metrics. Defaults to 0.1.
#'
#' @seealso [sdar()] for the standard SDAR-algorithm.
#'
#' @returns A list containing a data.frame with the results of the final fit,
#'   lists with the quality- and fit-metrics, a list containing the crated
#'   plot-functions, and a list with the settings.
#'
#' @examples
#' # Synthesize a test record resembling EN AW-6060-T66.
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
#'   toe.start.slope = 13600
#' )
#'
#'
#' # use sdar_lazy() to analyze the (noise-free) synthetic test record
#' # will print a report and give a plot of the final fit
#' set.seed(50041180)
#' result <- sdar_lazy(Al_6060_T66, strain, stress)
#'
#' @export
sdar_lazy <- function(data, x, y,
                      verbose = TRUE,
                      plot = TRUE,
                      n.fit = 5,
                      cutoff_probability = 0.5,
                      ...,
                      definition.data = "unspecified",
                      definition.fit = definition.data) {
  input <- prepare_input(
    data, rlang::enquo(x), rlang::enquo(y), rlang::list2(...),
    definition.data, definition.fit, verbose, plot
  )

  # normalize data for initial quality check
  normalized_data <- normalize_data(
    data = input$prepared_data,
    otr.info = input$otr.info,
    raise_offset_times = 0,
    verbose = input$parameters$verbose.all,
    plot = input$parameters$plot.all,
    plotFun = TRUE
  )

  # find optimum range for sub-sampling
  optimum_size <- optimum_size_for_subsampling(
    data.normalized = normalized_data$data.normalized,
    cutoff_probability = cutoff_probability,
    verbose = input$parameters$verbose.all,
    plot = input$parameters$plot.all,
    plotFun = TRUE
  )

  # check for viability of sub-sampling-approach
  viability <- subsampling_viability(
    nrow(normalized_data$data.normalized),
    optimum_size$optimum.range.size,
    n.fit = n.fit,
    verbose = FALSE,
    Nmin_factor = input$parameters$Nmin_factor
  )

  # check, whether sub-sampling would save fits
  # and execute standard or lazy variant
  if (!viability$viable) {
    if (input$verbose) {
      message(
        "  lazy algorithm requires more fits than standard SDAR-algorithm:  \n    ",
        viability$Nfits.subsampling, " vs. ", viability$Nfits.plain, " fits."
      )
      if (input$parameters$enforce_subsampling) {
        message("  Anyways, random sub-sampling will be used...\n")
      } else {
        message("  Standard SDAR-algorithm will be used...\n")
      }
    }

    if (!input$parameters$enforce_subsampling) {
      # execute the standard SDAR-algorithm
      result <- sdar_execute(
        prepared_data = input$prepared_data,
        otr.info = input$otr.info,
        verbose.all = input$parameters$verbose.all,
        verbose = input$verbose,
        plot.all = input$parameters$plot.all,
        plot = input$plot,
        plotFun.all = TRUE,
        plotFun = TRUE,
        Nmin_factor = input$parameters$Nmin_factor,
        definition = input$definition
      )
      result$sdar$method <- "SDAR"
      return(result)
    }
  }

  # execute the sub-sampling - SDAR-algorithm
  results <- sdar_execute.lazy(
    prepared_data = input$prepared_data,
    otr.info = input$otr.info,
    normalized_data.hint = normalized_data,
    n.fit = n.fit,
    n.candidates = input$parameters$n.candidates,
    optimum.range.size = optimum_size$optimum.range.size,
    cutoff_probability = cutoff_probability,
    quality_penalty = input$parameters$quality_penalty,
    verbose.all = input$parameters$verbose.all,
    verbose = input$verbose,
    plot.all = input$parameters$plot.all,
    plot = input$plot,
    plotFun.all = TRUE,
    plotFun = TRUE,
    Nmin_factor = input$parameters$Nmin_factor,
    definition = input$definition
  )

  # append plot and settings to the results
  results$plots$glm.optimum_size <- optimum_size$plots$plot.modelpredictions

  # return results
  structure(results, class = "sdarr_result")
}
