#' @title Plot Results Using ggplot2
#'
#' @description Create the plots provided with the results as ggplot2 graphics,
#'   e.g. to change their appearance or to convert them into interactive plots
#'   with `plotly::ggplotly()`. The package ggplot2 needs to be installed.
#'
#' @details The plots are the same as given by the plot functions in `plots` of the
#'   results. For `fit_ramberg_osgood()`, the plots of the SDAR algorithm are
#'   available as well. Its `final.fit` is the Ramberg-Osgood fit, use
#'   `autoplot(result$sdar)` for the final fit of the linear region.
#'
#'   There is no `"regression"` when the yield point is only available by the offset
#'   method.
#'
#' @param object Result of [sdar()], [sdar_downsample()], or
#'   [fit_ramberg_osgood()].
#'
#' @param type The plot to show:
#'   * `"final.fit"`: test record with the final fit (default),
#'   * `"residuals"`: residuals of the final fit with linear regressions for the
#'     1st and the 4th quartile,
#'   * `"otr"`: original test record,
#'   * `"tangency"`: tangent construction for truncating the test record,
#'   * `"normalized"`: shifted, truncated and normalized test record,
#'   * `"hist.x"` and `"hist.y"`: histograms for the assessment of the digital
#'     resolution,
#'   * `"regression"`: linear regression for the Ramberg-Osgood fit (results of
#'     [fit_ramberg_osgood()] only).
#'
#' @param ... Not used.
#'
#' @returns A ggplot2 graphic.
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' library(ggplot2)
#'
#' # Synthesize a test record resembling EN AW-6060-T66
#' Al_6060_T66 <- synthesize_ramberg_osgood(
#'   slope = 69000, yield.y = 160, exponent = 12.35, ultimate.x = 0.08
#' )
#' result <- fit_ramberg_osgood(Al_6060_T66, strain, stress,
#'   verbose = FALSE, plot = FALSE
#' )
#'
#' # Ramberg-Osgood fit and residuals of the linear region
#' autoplot(result)
#' autoplot(result, "residuals")
#'
#' # change the appearance
#' autoplot(result) + labs(title = "EN AW-6060-T66") + theme_classic()
#'
#' @exportS3Method ggplot2::autoplot
autoplot.sdarr_result <- function(object, type = "final.fit", ...) {
  rlang::check_installed("ggplot2", reason = "to use `autoplot()`")

  is.ramberg_osgood <- !is.null(object$ramberg_osgood)
  types <- c(
    "final.fit", "residuals", "otr", "tangency", "normalized", "hist.x", "hist.y",
    if (is.ramberg_osgood) "regression"
  )
  if (!is.character(type) || length(type) != 1 || !(type %in% types)) {
    stop("type must be one of ", paste0("\"", types, "\"", collapse = ", "), ".",
      call. = FALSE
    )
  }

  # plots of the SDAR algorithm are found one level below for Ramberg-Osgood fits
  plot.fun <- object$plots[[type]]
  if (is.null(plot.fun) && is.ramberg_osgood) {
    plot.fun <- object$sdar$plots[[type]]
  }
  if (is.null(plot.fun)) {
    stop("The result does not contain the plot \"", type, "\".", call. = FALSE)
  }

  # tap the environment of the crated plot function
  plot.env <- as.list(rlang::fn_env(plot.fun))

  plot.gg <- switch(type,
    "final.fit" = if (is.ramberg_osgood) {
      autoplot_ramberg_osgood(plot.env)
    } else {
      autoplot_final_fit(plot.env)
    },
    "residuals" = autoplot_residuals(plot.env),
    "tangency" = autoplot_tangency(plot.env),
    "regression" = autoplot_regression(plot.env),
    "hist.x" = autoplot_histogram(plot.env, "x"),
    "hist.y" = autoplot_histogram(plot.env, "y"),
    autoplot_record(plot.env)
  )

  plot.gg + ggplot2::theme_bw()
}

#' ggplot2 graphics of the results
#'
#' @description
#' Take the environment of the crated plot function (as list).
#'
#' @noRd
autoplot_final_fit <- function(env) {
  y.range <- range(env$plot.data$y.data)
  data.fit <- env$plot.data[
    env$plot.data$y.fit >= y.range[1] & env$plot.data$y.fit <= y.range[2],
  ]

  ggplot2::ggplot(env$plot.data, ggplot2::aes(x = .data$x.data, y = .data$y.data)) +
    ggplot2::geom_hline(
      yintercept = c(env$y.lowerBound, env$y.upperBound), linetype = "dashed"
    ) +
    # keep the order of the data, x may decrease for single points
    ggplot2::geom_path(ggplot2::aes(color = "test record")) +
    ggplot2::geom_line(ggplot2::aes(y = .data$y.fit, color = "fit"), data = data.fit) +
    ggplot2::annotate("text",
      x = min(env$plot.data$x.data), y = (env$y.lowerBound + env$y.upperBound) / 2,
      label = "fit range", angle = 90
    ) +
    autoplot_limits(env, y.range) +
    autoplot_colors(c("test record" = "red", "fit" = "darkgrey")) +
    autoplot_labels(env)
}

#' Limits given by y.min and y.max, if within the plot
#' @noRd
autoplot_limits <- function(env, y.range) {
  limits <- env$y.limits
  limits <- limits[limits >= y.range[1] & limits <= y.range[2]]
  if (length(limits) == 0) {
    return(NULL)
  }
  list(
    ggplot2::geom_hline(yintercept = unname(limits), linetype = "dotted"),
    ggplot2::annotate("text",
      x = max(env$plot.data$x.data), y = unname(limits), label = names(limits),
      hjust = 1, vjust = -0.4
    )
  )
}

#' @noRd
autoplot_record <- function(env) {
  ggplot2::ggplot(
    env$plot.data,
    ggplot2::aes(x = .data[[env$plot.x]], y = .data[[env$plot.y]])
  ) +
    ggplot2::geom_path(color = "red") +
    autoplot_labels(env)
}

#' @noRd
autoplot_residuals <- function(env) {
  quartiles <- c(env$x.end.first_quartile, env$x.start.fourth_quartile)
  x.range <- range(env$plot.data$x.normalized)
  y.range <- range(env$plot.data$y.residual)

  ggplot2::ggplot(
    env$plot.data,
    ggplot2::aes(x = .data$x.normalized, y = .data$y.residual)
  ) +
    ggplot2::geom_point(shape = 1) +
    ggplot2::geom_vline(xintercept = quartiles, linetype = "dotdash") +
    ggplot2::annotate("text",
      x = (c(x.range[1], x.range[2]) + quartiles) / 2,
      y = y.range[2] + 0.1 * diff(y.range),
      label = c("1st Quartile", "4th Quartile")
    ) +
    ggplot2::geom_line(ggplot2::aes(x = .data$x.first, y = .data$y.first),
      data = env$data.trend, color = "red", linewidth = 1
    ) +
    ggplot2::geom_line(ggplot2::aes(x = .data$x.fourth, y = .data$y.fourth),
      data = env$data.trend, color = "red", linewidth = 1
    ) +
    autoplot_labels(env)
}

#' @noRd
autoplot_tangency <- function(env) {
  data.tangent <- data.frame(
    "x.data" = c(env$x.offset, env$x.tangent),
    "y.data" = c(env$y.offset, env$y.tangent)
  )

  ggplot2::ggplot(env$plot.data, ggplot2::aes(x = .data$x.data, y = .data$y.data)) +
    # keep the order of the data, x may decrease for single points
    ggplot2::geom_path(ggplot2::aes(color = "test record")) +
    ggplot2::geom_line(ggplot2::aes(color = "tangent line"), data = data.tangent) +
    ggplot2::geom_point(ggplot2::aes(color = "offset point"), data = data.tangent[1, ], size = 2) +
    ggplot2::geom_point(ggplot2::aes(color = "tangency point"), data = data.tangent[2, ], size = 2) +
    autoplot_colors(
      c(
        "test record" = "red", "tangent line" = "black",
        "offset point" = "darkgrey", "tangency point" = "blue"
      ),
      linetype = c("solid", "solid", "blank", "blank"), shape = c(NA, NA, 19, 19)
    ) +
    autoplot_labels(env)
}

#' @noRd
autoplot_histogram <- function(env, direction) {
  values <- env[[paste0("dd", direction, ".scaled")]]
  # use the same bins as in the plot function
  bins <- graphics::hist(values, breaks = env$breaks, plot = FALSE)

  ggplot2::ggplot(
    data.frame("bin" = bins$mids, "count" = bins$counts),
    ggplot2::aes(x = .data$bin, y = .data$count)
  ) +
    ggplot2::geom_col(width = 1, fill = "lightgrey", color = "black") +
    ggplot2::labs(
      title = env$plot.main, y = "Frequency",
      x = paste0(
        "difference of successive ", direction, "-increments (in units of the resolution)"
      )
    )
}

#' @noRd
autoplot_ramberg_osgood <- function(env) {
  # elastic line, shifted by the offset
  y.elastic <- c(0, max(env$plot.data$y.data))
  data.elastic <- data.frame(
    "x.data" = (y.elastic - env$intercept) / env$slope + env$offset,
    "y.data" = y.elastic
  )
  # there is no fitted curve without an exponent
  shown <- c(TRUE, env$has.fit, TRUE, TRUE)

  ggplot2::ggplot(env$plot.data, ggplot2::aes(x = .data$x.data, y = .data$y.data)) +
    # keep the order of the data, x may decrease for single points
    ggplot2::geom_path(ggplot2::aes(color = "test record")) +
    ggplot2::geom_line(
      ggplot2::aes(x = .data$x.fit, y = .data$y.fit, color = "Ramberg-Osgood fit"),
      data = env$data.fit
    ) +
    ggplot2::geom_line(ggplot2::aes(color = "shifted elastic line"),
      data = data.elastic, linetype = "dashed"
    ) +
    ggplot2::geom_point(ggplot2::aes(color = "yield point"),
      data = data.frame("x.data" = env$yield.x, "y.data" = env$yield.y), size = 2
    ) +
    autoplot_colors(
      c(
        "test record" = "red", "Ramberg-Osgood fit" = "darkgrey",
        "shifted elastic line" = "black", "yield point" = "blue"
      )[shown],
      linetype = c("solid", "solid", "dashed", "blank")[shown],
      shape = c(NA, NA, NA, 19)[shown]
    ) +
    autoplot_labels(env)
}

#' @noRd
autoplot_regression <- function(env) {
  # limit all lines to the range shown, as ggplotly ignores clipping
  inside <- function(data) {
    data[data$x.log >= env$plot.xlim[1] & data$x.log <= env$plot.xlim[2] &
      data$y.log >= env$plot.ylim[1] & data$y.log <= env$plot.ylim[2], ]
  }
  # there is no line without an exponent
  data.fit <- data.frame("x.log" = if (env$has.fit) env$plot.xlim else numeric(0))
  data.fit$y.log <- log(env$yield.y) + data.fit$x.log / env$exponent
  shown <- c(TRUE, TRUE, env$has.fit, TRUE)

  ggplot2::ggplot(
    inside(env$plot.data),
    ggplot2::aes(x = .data$x.log, y = .data$y.log)
  ) +
    # keep the order of the data, x may decrease for single points
    ggplot2::geom_path(ggplot2::aes(color = "test record")) +
    ggplot2::geom_point(ggplot2::aes(color = "used data"), data = env$data.used, size = 1) +
    ggplot2::geom_line(ggplot2::aes(color = "robust linear regression"), data = data.fit) +
    ggplot2::geom_point(ggplot2::aes(color = "yield point"),
      data = data.frame("x.log" = 0, "y.log" = log(env$yield.y)), size = 2
    ) +
    autoplot_colors(
      c(
        "test record" = "red", "used data" = "darkgrey",
        "robust linear regression" = "black", "yield point" = "blue"
      )[shown],
      linetype = c("solid", "blank", "solid", "blank")[shown],
      shape = c(NA, 19, NA, 19)[shown]
    ) +
    autoplot_labels(env)
}

#' Colors with a legend in the order given
#'
#' @description
#' Set linetype and shape to show either a line or a point in the legend.
#'
#' @noRd
autoplot_colors <- function(colors, ...) {
  ggplot2::scale_color_manual(
    name = NULL, values = colors, breaks = names(colors),
    guide = ggplot2::guide_legend(override.aes = list(...))
  )
}

#' Title and axis labels of the plot function
#' @noRd
autoplot_labels <- function(env) {
  ggplot2::labs(title = env$plot.main, x = env$plot.xlab, y = env$plot.ylab)
}
