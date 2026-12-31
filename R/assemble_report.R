#' report results
#'
#' @note
#' Refer to chapter 7 in ASTM E3076
#'
#' @noRd
assemble_report <- function(normalized_data,
                            otr.info = NULL,
                            dataQualityMetrics,
                            fit,
                            fitQualityMetrics,
                            edition = "2018",
                            limits = NULL,
                            verbose = FALSE,
                            plot = FALSE,
                            plotFun.all = FALSE,
                            plotFun = FALSE) {
  # print messages
  if (verbose) {
    failed <- failed_label(edition)
    message("  Data Quality Metric: Digital Resolution")
    for (axis in c("x", "y")) {
      metric <- dataQualityMetrics$digitalResolution[[axis]]
      message("    ", axis)
      message("      Relative ", axis, "-Resolution:   ", metric$Relative_resolution)
      if (edition == "2018") {
        message("      % at this resolution:    ", metric$Percent_at_this_resolution)
        message("      % in zeroth bin:         ", metric$Percent_in_zeroth_bin)
      } else {
        message("      Resolution (in bits):    ", metric$Resolution_in_bits)
      }
      message(
        "      --> ", ifelse(metric$passed.check, "pass", failed),
        if (axis == "y") "\n"
      )
    }

    message("  Data Quality Metric: Noise")
    message("    x")
    message(paste0(
      "      Relative x-Noise:        ",
      dataQualityMetrics[["Noise"]][["x"]][["Relative_noise"]]
    ))
    message(paste0(
      "      --> ",
      ifelse(dataQualityMetrics[["Noise"]][["x"]][["passed.check"]],
        "pass",
        failed
      )
    ))

    message("    y")
    message(paste0(
      "      Relative y-Noise:        ",
      dataQualityMetrics[["Noise"]][["y"]][["Relative_noise"]]
    ))
    message(paste0(
      "      --> ",
      ifelse(dataQualityMetrics[["Noise"]][["y"]][["passed.check"]],
        "pass",
        failed
      )
    ), "\n")


    message("  Fit Quality Metric: Curvature")
    message("    1st Quartile")
    message(paste0(
      "      Relative Residual Slope: ",
      fitQualityMetrics[["Curvature"]][["first_quartile"]][["relative_residual_slope"]]
    ))
    message(paste0(
      "      Number of Points:        ",
      fitQualityMetrics[["Curvature"]][["first_quartile"]][["Number_of_points"]]
    ))
    message(paste0(
      "      --> ",
      ifelse(fitQualityMetrics[["Curvature"]][["first_quartile"]][["passed.check"]],
        "pass",
        failed
      )
    ))

    message("    4th Quartile")
    message(paste0(
      "      Relative Residual Slope: ",
      fitQualityMetrics[["Curvature"]][["fourth_quartile"]][["relative_residual_slope"]]
    ))
    message(paste0(
      "      Number of Points:        ",
      fitQualityMetrics[["Curvature"]][["fourth_quartile"]][["Number_of_points"]]
    ))
    message(paste0(
      "      --> ",
      ifelse(fitQualityMetrics[["Curvature"]][["fourth_quartile"]][["passed.check"]],
        "pass",
        failed
      )
    ), "\n")

    message("  Fit Quality Metric: Fit Range")
    message(paste0(
      "      relative fit range:      ",
      fitQualityMetrics[["Fit_range"]][["relative_fit_range"]]
    ))
    message(paste0(
      "      --> ",
      ifelse(fitQualityMetrics[["Fit_range"]][["passed.check"]],
        "pass",
        failed
      )
    ), "\n")
  }


  # get values (and possibly print output)
  unnormalized_results <- unnormalize_results(
    normalized_data = normalized_data,
    otr.info = otr.info,
    dataQualityMetrics = dataQualityMetrics,
    fit = fit,
    fitQualityMetrics = fitQualityMetrics,
    verbose = verbose
  )

  # Let's get plotty...
  if (plot || plotFun || plotFun.all) {
    # shorthands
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

    # un-normalize data
    x.tangent <- normalized_data[["tangency.point"]][["x.tangent"]]
    y.tangent <- normalized_data[["tangency.point"]][["y.tangent"]]
    x.shift <- normalized_data[["shift"]][["x.shift"]]
    y.shift <- normalized_data[["shift"]][["y.shift"]]
    y.lowerBound <- unnormalized_results[["y.lowerBound"]]
    y.upperBound <- unnormalized_results[["y.upperBound"]]
    finalSlope <- unnormalized_results[["finalSlope"]]
    trueIntercept <- unnormalized_results[["trueIntercept"]]
    data.normalized.unnormalized <- normalized_data[["data.normalized"]] |>
      dplyr::mutate("x.data" = .data$x.normalized * x.tangent + x.shift) |>
      dplyr::mutate("y.data" = .data$y.normalized * y.tangent + y.shift) |>
      dplyr::mutate("y.fit" = .data$x.data * finalSlope + trueIntercept) |>
      dplyr::select(-c("otr.idx", "x.normalized", "y.normalized"))


    # generate function for plotting the Test Record with fit
    plot.fit <- carrier::crate(
      function(value) {
        # Plot Test Record with fit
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

        # add the fit
        in.range <- plot.data$y.fit <= max(plot.data$y.data) &
          plot.data$y.fit >= min(plot.data$y.data)
        data.fit <- plot.data[in.range, ]
        graphics::lines(data.fit$x.data, data.fit$y.fit,
          type = "l",
          lwd = 1.25,
          col = "darkgrey"
        )

        # indicate fit range
        graphics::abline(
          h = c(y.lowerBound, y.upperBound),
          lty = c("dashed", "dashed")
        )
        graphics::text(min(plot.data$x.data),
          (y.upperBound + y.lowerBound) / 2,
          srt = 90,
          adj = c(0.5, 1),
          "fit range"
        )

        # indicate limits given by y.min and y.max
        if (length(y.limits) > 0) {
          graphics::abline(h = y.limits, lty = "dotted")
          graphics::text(max(plot.data$x.data), y.limits,
            adj = c(1, -0.3), labels = names(y.limits)
          )
        }
      },
      y.limits = unlist(limits),
      plot.data = data.frame(
        "x.data" = data.normalized.unnormalized$x.data,
        "y.data" = data.normalized.unnormalized$y.data,
        "y.fit" = data.normalized.unnormalized$y.fit
      ),
      plot.x = "x.data",
      plot.y = "y.data",
      plot.y.fit = "y.fit",
      plot.xlab = x.lab,
      plot.ylab = y.lab,
      plot.main = "Final Fit for the Un-Normalized Test Record",
      y.lowerBound = y.lowerBound,
      y.upperBound = y.upperBound
    )


    # Plot Residuals
    if (plot) {
      plot.fit()
    }
  }

  # assemble results and report
  results <- list(
    "Data_Quality_Metrics" = dataQualityMetrics,
    "Fit_Quality_Metrics" = fitQualityMetrics,
    "Slope_Determination_Results" = unnormalized_results
  )

  # append plot
  if (plotFun || plotFun.all) {
    results$plots <- list("plot.fit" = plot.fit)
  }

  # append more plots
  if (plotFun.all) {
    results$plots <- c(results$plots, list(
      "plot.otr" = normalized_data$plots$plot.otr,
      "plot.tangency" = normalized_data$plots$plot.tangency,
      "plot.normalized" = normalized_data$plots$plot.normalized
    ))
  }

  # return results
  return(results)
}

#' Label for quality metrics, which are not passed
#'
#' @description
#' "fail" was replaced in the edition of 2025
#'
#' @noRd
failed_label <- function(edition) {
  if (edition == "2018") "fail" else "does not pass"
}
