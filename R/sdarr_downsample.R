#' @title Deterministic Subsampling Variant of the SDAR Algorithm
#'
#' @description Run a deterministic subsampling modification of the SDAR
#'   algorithm as standardized in ASTM E3076. The variant is intended for
#'   very large test records (i.e. several thousand points in the search range).
#'   As no random values are used, results are reproducible.
#'
#' @details Instead of evaluating all possible windows within the search range,
#'   only windows with limits on an equidistant grid of `n.grid` points are
#'   evaluated in a first step. The best of these windows are then refined to
#'   single data points. Only the limits of the windows are subsampled: each of
#'   the linear regressions uses all points within its window. Hence, there is
#'   neither a loss of information nor aliasing of periodic noise as there would
#'   be when thinning out the data.
#'
#'   All other steps of the algorithm, i.e. truncation, normalization, and quality
#'   metrics, are identical to [sdar()] and use all of the data.
#'
#'   Results are identical to [sdar()] when the optimum window is found. This is
#'   not guaranteed: for noisy data there might be several, almost equally good
#'   windows. If the search range has no more than `n.grid` points, all windows
#'   are evaluated.
#'
#' @inherit sdar references
#' @inheritSection sdar Editions of the standard
#' @inheritSection sdar Engineering vs. true stress and strain
#' @inheritSection sdar Smoothing
#' @inheritSection sdar Limiting the fit range
#' @inheritParams sdar
#'
#' @param n.grid Number of grid points for the limits of the windows.
#'
#' @seealso [sdar()] for the standard SDAR algorithm.
#'
#' @returns A list containing a data.frame with the results of the final fit,
#'   lists with the quality and fit metrics, a list containing the crated
#'   plot functions, and a list with the settings.
#'
#' @examples
#' # Synthesize a test record with a high resolution
#' Al_6060_T66 <- synthesize_test_data(
#'   slope = 69000,
#'   yield.y = 160,
#'   ultimate.y = 215,
#'   ultimate.x = 0.08,
#'   toe.start.y = 3, toe.end.y = 10,
#'   toe.start.slope = 13600,
#'   enob.x = 16
#' )
#'
#' result <- sdar_downsample(Al_6060_T66, strain, stress)
#'
#' @export
sdar_downsample <- function(data, x, y,
                            verbose = TRUE,
                            plot = TRUE,
                            n.grid = 200,
                            ...,
                            definition.data = "unspecified",
                            definition.fit = definition.data,
                            smooth = 0,
                            y.min = NULL,
                            y.max = NULL,
                            edition = "2025") {
  edition <- check_edition(edition)
  if (!is.numeric(n.grid) || length(n.grid) != 1 || is.na(n.grid) || n.grid < 20) {
    stop("n.grid must be a number of at least 20.", call. = FALSE)
  }

  input <- prepare_input(
    data, rlang::enquo(x), rlang::enquo(y), rlang::list2(...),
    definition.data, definition.fit, verbose, plot
  )

  limits <- check_limits(y.min, y.max, input$prepared_data)
  search_data <- input$prepared_data[limited_rows(input$prepared_data$y.data, limits), ]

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
    n.grid = n.grid,
    definition = input$definition,
    smooth = check_smooth(smooth, search_data, edition),
    limits = limits,
    edition = edition
  )
  result$sdar$method <- "SDAR with deterministic subsampling"
  result
}
