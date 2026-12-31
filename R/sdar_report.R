#' @title Report the Results of the SDAR Algorithm
#'
#' @description Create a report with all information required by chapter 7 of ASTM
#'   E3076: results of all quality metrics and results of the slope determination.
#'   The report follows the edition of the standard used for the analysis. The report can be printed, converted to a data.frame, or
#'   written to a file.
#'
#' @details Modifications of the standard procedure (subsampling, smoothing, limits of
#'   y, or a different minimum size of the fit range) are listed as remarks. When a quality
#'   metric does not pass, the analyst should examine the plots of the final fit and
#'   the residuals to determine how to proceed (6.9 in ASTM E3076). Both plots
#'   are included in the report when writing to an html, pdf, or docx file.
#'
#'   When the package
#'   [report](https://easystats.github.io/report/) is loaded, `report()` can be
#'   used instead of `sdar_report()`.
#'
#' @param result Result of [sdar()], [sdar_downsample()], or
#'   [fit_ramberg_osgood()].
#'
#' @param specimen Identification of the specimen.
#'
#' @param lab Name of the lab performing the analysis.
#'
#' @param date Date of the analysis.
#'
#' @param file Path of a file to write the report to. The format is taken from the
#'   extension: `txt`, `md`, `html`, `pdf`, or `docx`. All but `txt` require the
#'   package rmarkdown, `pdf` also requires LaTeX.
#'
#' @param overwrite Set to `TRUE` to overwrite an existing file.
#'
#' @param plots Plots within an html, pdf, or docx file: `"fit"` for the final fit and
#'   the residuals only (default), or `"extended"` to add the original test record with the
#'   final fit and the tangent construction for truncating the test record.
#'
#' @param x Object to be printed or converted.
#'
#' @param ... Not used.
#'
#' @references Standard Practice for Determination of the Slope in the Linear
#'   Region of a Test Record (ASTM E3076-25). (2025). \doi{10.1520/E3076-25}
#'
#' @references Standard Practice for Determination of the Slope in the Linear
#'   Region of a Test Record (ASTM E3076-18). (2018). \doi{10.1520/E3076-18}
#'
#' @returns An object of class `sdar_report`. `as.data.frame()` gives a data.frame
#'   with the columns `section`, `parameter`, `value` (numeric), `unit`, `limit`,
#'   and `check`. When `file` is given, the object is returned invisibly.
#'
#' @examples
#' Al_6060_T66 <- synthesize_test_data(
#'   slope = 69000, yield.y = 160, ultimate.y = 215, ultimate.x = 0.08,
#'   enob.x = 12
#' )
#' result <- sdar(Al_6060_T66, strain, stress, verbose = FALSE, plot = FALSE)
#'
#' sdar_report(result, specimen = "EN AW-6060-T66 (synthetic)", lab = "My Lab")
#'
#' # write to a file
#' path <- tempfile(fileext = ".txt")
#' sdar_report(result, specimen = "EN AW-6060-T66 (synthetic)", file = path)
#' unlink(path)
#'
#' # summarize several specimens
#' as.data.frame(sdar_report(result))[c("parameter", "value", "check")]
#'
#' @export
sdar_report <- function(result, specimen = "", lab = "", date = Sys.Date(),
                        file = NULL, overwrite = FALSE, plots = "fit") {
  if (!is.character(plots) || length(plots) != 1 || !plots %in% c("fit", "extended")) {
    stop("plots must be either \"fit\" or \"extended\".", call. = FALSE)
  }

  # results of fit_ramberg_osgood() contain the result of the SDAR algorithm
  ramberg_osgood <- NULL
  if (!is.null(result$ramberg_osgood)) {
    ramberg_osgood <- result
    result <- result$sdar
  }
  if (!is.data.frame(result$sdar) || is.null(result$settings)) {
    stop("result must be a result of sdar(), sdar_downsample(), ",
      "or fit_ramberg_osgood().",
      call. = FALSE
    )
  }

  report <- structure(
    list(
      "specimen" = specimen,
      "lab" = lab,
      "date" = format(date),
      "edition" = result_edition(result),
      "table" = report_values(result, ramberg_osgood),
      "remarks" = report_remarks(result),
      "passed.check" = as.logical(result$sdar$passed.check),
      "plots" = c(
        result$plots[c("final.fit", "residuals")],
        # results of versions before 0.10.0 do not contain the tangent construction
        if (plots == "extended") result$plots[intersect(c("otr", "tangency"), names(result$plots))],
        list("ramberg_osgood" = ramberg_osgood$plots$final.fit)
      )
    ),
    class = "sdar_report"
  )

  if (is.null(file)) {
    return(report)
  }
  write_report(report, file, overwrite)
  invisible(report)
}

#' Get the edition of the standard used for the analysis
#'
#' @description
#' Results of versions before 0.10.0 do not contain the edition.
#'
#' @noRd
result_edition <- function(result) {
  if (is.null(result$settings$edition)) "2018" else result$settings$edition
}

#' Name of the standard
#' @noRd
standard_name <- function(edition) {
  paste0("ASTM E3076-", substr(edition, 3, 4))
}

#' Collect values for the report
#' @noRd
report_values <- function(result, ramberg_osgood = NULL) {
  line <- function(section, parameter, value, unit = "", limit = "", check = NA,
                   digits = NULL) {
    data.frame(
      "section" = section, "parameter" = parameter, "value" = as.numeric(value),
      "unit" = if (is.null(unit)) "" else unit, "limit" = limit, "check" = check,
      "text" = if (is.null(digits)) {
        format(signif(as.numeric(value), 5), digits = 5)
      } else {
        sprintf(paste0("%.", digits, "f"), as.numeric(value))
      }
    )
  }

  resolution <- result$Data_Quality_Metrics$digitalResolution
  noise <- result$Data_Quality_Metrics$Noise
  curvature <- result$Fit_Quality_Metrics$Curvature
  range <- result$Fit_Quality_Metrics$Fit_range
  slope <- result$sdar
  unit <- function(name) get_unit(slope[[name]])

  axis_resolution <- function(axis) {
    metric <- resolution[[axis]]
    if (result_edition(result) != "2018") {
      return(line("Digital Resolution", paste0("Relative ", axis, "-resolution"),
        metric$Relative_resolution,
        limit = "<= 1", check = metric$passed.check, digits = 3
      ))
    }
    # percentages are only of interest for z > 3 (6.5.6)
    limit <- if (metric$Relative_resolution > 1) "<= 25" else ""
    section <- "Digital Resolution"
    rbind(
      line(section, paste0("Relative ", axis, "-resolution"),
        metric$Relative_resolution,
        limit = "<= 1", check = metric$passed.check, digits = 2
      ),
      line(section, paste0("Bin number z (", axis, ")"),
        round(metric$Relative_resolution * 3),
        digits = 0
      ),
      line(section, paste0("% at this resolution (", axis, ")"),
        metric$Percent_at_this_resolution,
        limit = limit, digits = 1
      ),
      line(section, paste0("% in zeroth bin (", axis, ")"),
        metric$Percent_in_zeroth_bin,
        limit = limit, digits = 1
      )
    )
  }

  outer_quartile <- function(name, label) {
    metric <- curvature[[name]]
    rbind(
      line("Curvature", paste(label, "relative residual slope"),
        metric$relative_residual_slope,
        limit = "-1 to 1", check = abs(metric$relative_residual_slope) <= 1, digits = 3
      ),
      line("Curvature", paste(label, "number of points"), metric$Number_of_points,
        limit = ">= 5", check = metric$Number_of_points >= 5, digits = 0
      )
    )
  }

  values <- rbind(
    axis_resolution("x"),
    axis_resolution("y"),
    line("Noise", "Relative x-noise", noise$x$Relative_noise,
      limit = "<= 1", check = noise$x$passed.check, digits = 3
    ),
    line("Noise", "Relative y-noise", noise$y$Relative_noise,
      limit = "<= 1", check = noise$y$passed.check, digits = 3
    ),
    outer_quartile("first_quartile", "1st Quartile"),
    outer_quartile("fourth_quartile", "4th Quartile"),
    line("Fit Range", "Relative fit range", range$relative_fit_range,
      limit = "<= 1", check = range$passed.check, digits = 3
    ),
    line("Slope Determination Results", "Final slope", slope$finalSlope, unit("finalSlope")),
    line("Slope Determination Results", "True intercept", slope$trueIntercept, unit("trueIntercept")),
    line("Slope Determination Results", "Lower y bound of fit range", slope$y.lowerBound, unit("y.lowerBound")),
    line("Slope Determination Results", "Upper y bound of fit range", slope$y.upperBound, unit("y.upperBound"))
  )

  if (!is.null(ramberg_osgood)) {
    fit <- ramberg_osgood$ramberg_osgood
    section <- "Ramberg-Osgood Fitting"
    unit <- function(name) get_unit(fit[[name]])
    values <- rbind(
      values,
      line(section, "Yield point", fit$yield.y, unit("yield.y")),
      line(section, "Exponent n", fit$exponent),
      line(section, "Plastic deformation at yield", fit$offset, unit("offset")),
      line(section, "Yield point (offset method)", fit$yield.y.offset, unit("yield.y.offset"))
    )
  }
  values
}

#' Collect remarks for the report
#' @noRd
report_remarks <- function(result) {
  settings <- result$settings
  standard <- standard_name(result_edition(result))
  points <- as.numeric(result$sdar$Num.Obs.fit)
  modifications <- c(
    if (!is.null(settings$n.grid)) {
      paste0(
        "windows were evaluated on a grid of ", settings$n.grid,
        " points and refined (deterministic subsampling)"
      )
    },
    # only for results of sdar_lazy() of versions before 0.10.0
    if (isTRUE(settings$lazy)) "fit range was estimated by random subsampling",
    if (settings$smooth > 0) {
      paste0(
        "fit range was searched on smoothed data (moving average of ",
        settings$smooth, " points)"
      )
    },
    if (!is.null(settings$y.min) || !is.null(settings$y.max)) {
      paste0(
        "fit range was searched ",
        describe_limits(settings, get_unit(result$sdar$y.lowerBound)),
        " only, while the quality metrics refer to the complete test record"
      )
    },
    if (settings$Nmin_factor != 0.2) {
      paste0(
        "minimum size of the fit range was ", settings$Nmin_factor * 100,
        "% instead of 20% of the search range"
      )
    }
  )

  # a relative resolution above 1 may be accepted in the edition of 2018 (6.5.6)
  resolution <- result$Data_Quality_Metrics$digitalResolution
  accepted <- Filter(function(axis) {
    result_edition(result) == "2018" && resolution[[axis]]$passed.check &&
      resolution[[axis]]$Relative_resolution > 1
  }, c("x", "y"))

  c(
    if (isTRUE(as.logical(result$sdar$passed.check))) {
      "All quality metrics passed."
    } else {
      paste(
        "At least one quality metric",
        if (result_edition(result) == "2018") "failed." else "does not pass.",
        "Examine the plots of the final fit",
        "and the residuals to determine how to proceed."
      )
    },
    if (length(accepted) > 0) {
      paste0(
        "The relative ", accepted, "-resolution exceeds 1, but passes, as neither bin z ",
        "nor the zeroth bin contains more than 25% of the values (6.5.6)."
      )
    },
    if (points < 20) {
      paste0(
        "There are only ", points, " points in the fit range. ",
        "Examine the plot of the final fit."
      )
    },
    if (isTRUE(settings$ends_at_maximum)) {
      if (is.null(settings$y.max)) {
        paste(
          "The fit range extends to the maximum y-value, i.e. there is no",
          "deviation from the linear region."
        )
      } else {
        "The fit range extends to the upper limit or to the maximum y-value."
      }
    },
    if (isTRUE(settings$beyond_yield)) {
      paste(
        "The fit range is probably beyond the yield point, as the fitted line is far",
        "above the start of the test record. The slope does not describe the linear region."
      )
    },
    if (isTRUE(settings$toe)) {
      paste(
        "The fit range is probably affected by a toe region, as the slope of the test",
        "record increases above the start of the fit range."
      )
    },
    if (length(modifications) > 0) {
      paste0("Modified procedure, not according to ", standard, ": ", modifications, ".")
    } else {
      paste0("Procedure according to ", standard, ".")
    },
    paste0(
      "The offset point is ", 15 + 5 * settings$raise_offset_times,
      "% of the maximum y-value above the first point exceeding 5%",
      if (!is.null(settings$y.min) || !is.null(settings$y.max)) " (within the limits)", "."
    ),
    if (settings$definition != "unspecified") {
      paste0("Results refer to ", settings$definition, " stress and strain.")
    },
    paste0("Analyzed with R package sdarr, version ", settings$version, ".")
  )
}

#' Format the report as lines of text
#'
#' @export
#' @noRd
format.sdar_report <- function(x, ...) {
  table <- x$table
  value <- trimws(paste(trimws(table$text), table$unit))
  check <- ifelse(is.na(table$check), "", ifelse(table$check, "PASS", toupper(failed_label(x$edition))))
  limit <- ifelse(nchar(table$limit) > 0, paste0("(", table$limit, ")"), "")

  width <- max(nchar(table$parameter)) + 2
  lines <- paste0(
    "  ", formatC(table$parameter, width = -width),
    formatC(value, width = -18), formatC(limit, width = -12), check
  )
  sections <- unique(table$section)
  body <- unlist(lapply(sections, function(section) {
    c("", section, sub(" +$", "", lines[table$section == section]))
  }))

  c(
    paste0(
      "Slope Determination in the Linear Region of a Test Record (",
      standard_name(x$edition), ")"
    ),
    "",
    paste("Lab:     ", x$lab),
    paste("Date:    ", x$date),
    paste("Specimen:", x$specimen),
    body,
    "",
    "Remarks",
    unlist(lapply(x$remarks, strwrap, width = 76, initial = "* ", prefix = "  "))
  )
}

#' @rdname sdar_report
#' @export
print.sdar_report <- function(x, ...) {
  cat(format(x), sep = "\n")
  invisible(x)
}

#' @rdname sdar_report
#' @export
as.data.frame.sdar_report <- function(x, ...) {
  x$table[c("section", "parameter", "value", "unit", "limit", "check")]
}

#' Write the report to a file
#' @noRd
write_report <- function(report, file, overwrite) {
  extension <- tolower(tools::file_ext(file))
  formats <- c(
    "md" = "md_document", "html" = "html_document",
    "pdf" = "pdf_document", "docx" = "word_document"
  )
  if (!extension %in% c("txt", names(formats))) {
    stop("file must have the extension txt, md, html, pdf, or docx.", call. = FALSE)
  }
  if (file.exists(file) && !overwrite) {
    stop("file already exists, set overwrite = TRUE to replace it.", call. = FALSE)
  }

  if (extension == "txt") {
    writeLines(enc2utf8(format(report)), file, useBytes = TRUE)
    return(invisible(file))
  }

  if (!requireNamespace("rmarkdown", quietly = TRUE) ||
    !requireNamespace("knitr", quietly = TRUE) || !rmarkdown::pandoc_available()) {
    stop("The packages rmarkdown and knitr, and pandoc are required for ",
      extension, "-files.",
      call. = FALSE
    )
  }

  # render in a temporary directory
  directory <- tempfile("sdar_report")
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  template <- file.path(directory, "report.Rmd")
  file.copy(system.file("rmd", "sdar_report.Rmd", package = "sdarr"), template)
  # Word needs relative column widths, else allow for wide tables
  options <- list(pandoc_args = if (extension == "docx") "--columns=20" else "--columns=200")
  if (extension == "md") options$variant <- "gfm"
  rendered <- rmarkdown::render(template,
    output_format = formats[[extension]], output_options = options,
    params = list("report" = report),
    envir = new.env(parent = globalenv()), quiet = TRUE
  )
  if (!file.copy(rendered, file, overwrite = overwrite)) {
    stop("file could not be written.", call. = FALSE)
  }
  invisible(file)
}

#' Methods for the package report
#'
#' @description
#' Only registered when the package report is loaded.
#'
#' @exportS3Method report::report
#' @noRd
report.sdarr_result <- function(x, ...) {
  sdar_report(x, ...)
}

#' Print results
#'
#' @description
#' Print the summary only, as results contain functions for plotting.
#'
#' @export
#' @noRd
print.sdarr_result <- function(x, ...) {
  if (!is.null(x$ramberg_osgood)) {
    print(x$ramberg_osgood)
  } else {
    print(x$sdar)
  }
  cat("\n# further elements: ", paste(names(x), collapse = ", "),
    "\n# use sdar_report() for a report\n",
    sep = ""
  )
  invisible(x)
}
