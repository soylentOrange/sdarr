report_value <- function(report, parameter) {
  data <- as.data.frame(report)
  data$value[data$parameter == parameter]
}

test_that("report contains all values required by ASTM E3076-18", {
  result <- quiet(sdar(aluminium(), strain, stress, plot = FALSE, edition = "2018"))
  report <- sdar_report(result, specimen = "A 1", lab = "Test Lab", date = as.Date("2026-01-31"))
  data <- as.data.frame(report)
  expect_equal(nrow(data), 19)
  expect_equal(report_value(report, "Final slope"), as.numeric(result$sdar$finalSlope))
  expect_equal(report_value(report, "Upper y bound of fit range"), as.numeric(result$sdar$y.upperBound))
  expect_equal(all(data$check, na.rm = TRUE), as.logical(result$sdar$passed.check))
  text <- format(report)
  for (entry in c("Test Lab", "2026-01-31", "A 1")) {
    expect_true(any(grepl(entry, text, fixed = TRUE)))
  }
  expect_output(print(report), "Slope Determination Results")
})

test_that("modifications of the standard procedure are reported", {
  data <- aluminium(enob.x = 14, enob.y_noise = 2)
  remarks <- function(result) paste(sdar_report(result)$remarks, collapse = " ")
  standard <- remarks(quiet(sdar(data, strain, stress, plot = FALSE)))
  expect_match(standard, "Procedure according to ASTM E3076-25")
  previous <- quiet(sdar(data, strain, stress, plot = FALSE, edition = "2018"))
  expect_match(remarks(previous), "Procedure according to ASTM E3076-18")
  # results of previous versions do not contain the edition
  previous$settings$edition <- NULL
  expect_match(format(sdar_report(previous))[1], "ASTM E3076-18")
  expect_no_match(standard, "not according to")
  modified <- quiet(sdar_downsample(data, strain, stress,
    plot = FALSE, smooth = 5, Nmin_factor = 0.3, definition.data = "true"))
  modified <- remarks(modified)
  for (entry in c("not according to", "grid of 200", "average of 5", "30 %", "true stress")) {
    expect_match(modified, entry)
  }
  set.seed(1)
  expect_match(
    remarks(quiet(sdar_lazy(data, strain, stress, plot = FALSE, enforce_subsampling = TRUE))),
    "random sub-sampling"
  )
})

test_that("failed quality metrics are reported", {
  label <- c("2018" = " FAIL$", "2025" = " DOES NOT PASS$")
  remark <- c("2018" = "failed", "2025" = "does not pass")
  for (edition in names(label)) {
    result <- quiet(sdar(aluminium(enob.x = 14, enob.y_noise = 7), strain, stress,
      plot = FALSE, edition = edition
    ))
    report <- sdar_report(result)
    expect_match(report$remarks[1], remark[[edition]])
    expect_true(any(grepl(label[[edition]], format(report))))
  }
})

test_that("a small number of points in the fit range is reported", {
  remarks <- function(points) {
    data <- data.frame(x = seq(0, 1, length.out = points))
    data$y <- data$x - pmax(data$x - 0.6, 0)
    sdar_report(quiet(sdar(data, x, y, plot = FALSE)))$remarks
  }
  expect_match(paste(remarks(25), collapse = " "), "points in the fit range")
  expect_no_match(paste(remarks(250), collapse = " "), "points in the fit range")
})

test_that("results of Ramberg-Osgood fitting are included", {
  result <- quiet(fit_ramberg_osgood(aluminium(), strain, stress, plot = FALSE))
  report <- sdar_report(result)
  expect_equal(report_value(report, "Yield point"), as.numeric(result$ramberg_osgood$yield.y))
})

test_that("files are written, but never overwritten by accident", {
  report <- quiet(sdar(aluminium(), strain, stress, plot = FALSE))
  path <- tempfile(fileext = ".txt")
  on.exit(unlink(path))
  sdar_report(report, specimen = "A 1", file = path)
  expect_equal(readLines(path), format(sdar_report(report, specimen = "A 1")))
  expect_error(sdar_report(report, file = path), "already exists")
  expect_no_error(sdar_report(report, file = path, overwrite = TRUE))
  expect_error(sdar_report(report, file = "report.xyz"), "extension")
})

test_that("report can be rendered", {
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("knitr")
  skip_if_not(rmarkdown::pandoc_available())
  result <- quiet(fit_ramberg_osgood(aluminium(), strain, stress, plot = FALSE))
  for (extension in c(".md", ".html", ".docx")) {
    path <- tempfile(fileext = extension)
    sdar_report(result, file = path)
    expect_gt(file.size(path), 1000)
    unlink(path)
  }
})

test_that("other objects are rejected", {
  expect_error(sdar_report(list()), "result must be")
})
