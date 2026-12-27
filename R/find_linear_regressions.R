#' 2nd step of SDAR-algorithm: successive linear regressions
#'
#' @note
#' Refer to chapter 6.6 in ASTM E3076
#'
#' @description
#' the actual implementation
#'
#' @returns a list of the best candidates
#'
#' @noRd
execute_find_linear_regressions <- function(data.normalized,
                                            tangency.point = NULL,
                                            shift = NULL,
                                            fit.candidates = 1,
                                            Nmin_factor = 0.2,
                                            n.grid = NULL) {
  # should at least return 1 fit
  fit.candidates <- max(1, fit.candidates)

  x <- data.normalized$x.normalized
  y <- data.normalized$y.normalized
  samples <- length(x)

  # find minimum size of window for linear regression
  Nmin <- minimum_window(samples, Nmin_factor)
  if (samples < Nmin) {
    stop("Data is unfit for processing: too few points (", samples,
      ") in the normalized data range.",
      call. = FALSE
    )
  }

  # find windows with the lowest normalized residuals
  windows <- if (is.null(n.grid)) {
    search_windows.exact(x, y, Nmin, fit.candidates)
  } else {
    search_windows.grid(x, y, Nmin, n.grid)
  }

  # get coefficients and residuals by .lm.fit (numerically more accurate)
  optimum.fits <- lapply(seq_len(nrow(windows)), function(idx) {
    range <- seq.int(windows$start[idx], windows$end[idx])
    fit <- .lm.fit(cbind(1, x[range]), y[range])
    data.frame(
      "m" = fit$coefficients[2],
      "b" = fit$coefficients[1],
      "otr.idx.start" = data.normalized$otr.idx[range[1]],
      "otr.idx.end" = data.normalized$otr.idx[range[length(range)]],
      "norm.residual" = sum(fit$residuals^2) / sum((y[range] - mean(y[range]))^2),
      # upper limit is the last point in the truncated test record (6.6.1)
      "offset_raise_required" = windows$end[idx] == samples
    )
  }) %>% purrr::list_rbind()

  # return simple results
  if (is.null(tangency.point) || is.null(shift)) {
    return(optimum.fits)
  }

  # un-normalize fits
  bounds <- lapply(seq_len(nrow(optimum.fits)), function(idx) {
    execute_unnormalize(
      data.normalized, tangency.point, shift, optimum.fits[idx, ]
    )[c("y.lowerBound", "y.upperBound", "x.lowerBound", "x.upperBound")] %>%
      as.data.frame()
  }) %>% purrr::list_rbind()

  dplyr::bind_cols(optimum.fits, bounds)
}


#' 2nd step of SDAR-algorithm: successive linear regressions
#'
#' @note
#' Refer to chapter 6.6 in ASTM E3076
#'
#' @description
#' A wrapper for the actual implementation
#'
#' @noRd
find_linear_regressions <- function(normalized_data,
                                    verbose = FALSE,
                                    Nmin_factor = 0.2,
                                    n.grid = NULL) {
  # find optimum fit
  optimum.fit <- execute_find_linear_regressions(
    data.normalized = normalized_data$data.normalized,
    fit.candidates = 1,
    Nmin_factor = Nmin_factor,
    n.grid = n.grid
  )

  # Assemble results
  results <- optimum.fit %>%
    utils::head(1) %>%
    as.list()

  # print messages
  if (verbose) {
    # find minimum size of window for linear regression
    samples <- normalized_data$data.normalized %>% nrow()
    Nmin <- minimum_window(samples, Nmin_factor)

    # find number of required fits
    Nfits <- 0.5 * ((samples - Nmin + 1)^2 + (samples - Nmin + 1))

    message("  linear regressions")
    message(paste0(
      "      total points in the search-range:            ",
      samples
    ))
    message(paste0(
      "      --> minimum number of points for linear-fit: ",
      Nmin
    ))
    message(paste0(
      "      --> total number of possible linear fits:    ",
      Nfits
    ))
    message(paste0(
      "      --> optimum fit found between indices:      ",
      results$otr.idx.start %>% unlist(TRUE, FALSE), " and ",
      results$otr.idx.end %>% unlist(TRUE, FALSE)
    ))
    message(paste0("      m = ", results$m %>% unlist(TRUE, FALSE)))
    message(paste0("      b = ", results$b %>% unlist(TRUE, FALSE)))
    message(paste0(
      "      --> Upper index of the optimum region is ",
      ifelse(results$offset_raise_required %>% unlist(TRUE, FALSE),
        "", "not "
      ),
      "the last point in the truncated test record\n"
    ))
  }

  # return results
  return(results)
}

#' 2nd step of SDAR-algorithm: successive linear regressions
#'
#' @note
#' Refer to chapter 6.6 in ASTM E3076
#'
#' @description
#' A wrapper for the actual implementation in a lazy variant
#'
#' @noRd
find_linear_regressions.subsampled <- function(normalized_data,
                                               fit.rep,
                                               fit.candidates,
                                               range.size,
                                               Nmin_factor,
                                               edition = "2018") {
  # do the fitting (several times) on sub-sampled data
  best.fits <- seq.int(fit.rep) %>%
    purrr::map(carrier::crate(
      function(value) {
        # satisfy pipe addiction...
        `%>%` <- magrittr::`%>%`

        # create data.frame with indices of original test record
        c(
          otr.idx[1],
          otr.idx[length(otr.idx)],
          sample(otr.idx[2:(length(otr.idx) - 1)], size = size - 2)
        ) %>%
          sort() %>%
          {
            data.frame("mc.idx" = value, "otr.idx" = .)
          }
      },
      size = range.size,
      otr.idx = normalized_data$data.normalized$otr.idx %>%
        unlist(TRUE, FALSE)
    )) %>%
    purrr::list_rbind() %>%
    tidyr::nest(.by = "mc.idx", .key = "otr.idcs") %>%
    dplyr::mutate("data.quality.check" = purrr::map(.data$otr.idcs,
      carrier::crate(
        function(value) {
          # satisfy pipe addiction...
          `%>%` <- magrittr::`%>%`

          # select data by index
          normalized_data$data.normalized %>%
            dplyr::filter(.data$otr.idx %in% value$otr.idx) %>%
            check_data_quality.lazy(edition) %>%
            as.data.frame()
        },
        normalized_data = normalized_data,
        check_data_quality.lazy = check_data_quality.lazy,
        edition = edition
      )
    )) %>%
    dplyr::mutate("fit" = purrr::map(.data$otr.idcs, carrier::crate(
      function(value) {
        # satisfy pipe addiction...
        `%>%` <- magrittr::`%>%`

        # select data by index
        data.normalized.fits <- data.normalized %>%
          dplyr::filter(.data$otr.idx %in% value$otr.idx)

        # do linear regressions
        fits <- data.normalized.fits %>%
          execute_find_linear_regressions(
            tangency.point = tangency.point,
            shift = shift,
            fit.candidates = fit.candidates,
            Nmin_factor = Nmin_factor
          ) %>%
          split(rownames(.)) %>%
          purrr::map(carrier::crate(
            function(value) {
              # satisfy pipe addiction...
              `%>%` <- magrittr::`%>%`

              fit_quality_metrics <- check_fit_quality.lazy(
                data.normalized.fits, value
              ) %>% as.data.frame()
              value <- value %>%
                dplyr::bind_cols(fit_quality_metrics)
            },
            data.normalized.fits = data.normalized.fits,
            check_fit_quality.lazy = check_fit_quality.lazy
          )) %>%
          purrr::list_rbind()
      },
      data.normalized = normalized_data$data.normalized,
      execute_find_linear_regressions = execute_find_linear_regressions,
      fit.candidates = fit.candidates,
      check_fit_quality.lazy = check_fit_quality.lazy,
      Nmin_factor = Nmin_factor,
      tangency.point = normalized_data$tangency.point,
      shift = normalized_data$shift
    ))) %>%
    dplyr::select(c("mc.idx", "data.quality.check", "fit")) %>%
    tidyr::unnest("fit") %>%
    tidyr::unnest("data.quality.check", names_sep = ".")

  # return best fits
  return(best.fits)
}
