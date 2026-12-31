#' @title Convert between Engineering and True Stress and Strain
#'
#' @description Engineering stress and strain refer to the initial, true stress
#'   and strain to the current dimensions of the specimen. Material tests are
#'   typically evaluated in engineering values, whereas finite element software
#'   typically requires true values.
#'
#' @details The conversion is only valid for a homogeneous, uniaxial state of
#'   stress in the gauge section. It must not be used
#'
#'   * after the onset of necking, i.e. beyond the maximum engineering stress in
#'     a tensile test,
#'   * for bending tests (inhomogeneous distribution of stress), or
#'   * for force-displacement data.
#'
#'   Strain must be dimensionless (not in percent) and zero in the unloaded
#'   state.
#'
#'   True strain is `log(1 + strain)`. True stress is
#'   `stress * (1 + strain)^(2 * nu)`, which is the commonly used
#'   `stress * (1 + strain)` for constant volume (`nu = 0.5`). Constant volume is
#'   a good approximation for plastic deformation of metals. Elastic deformation
#'   is not isochoric; using Poisson's ratio of the material (e.g. 0.33 for
#'   aluminium) is more accurate when only the elastic region is of interest.
#'
#' @note Both definitions share the same slope at zero strain, but the slope of
#'   a line in engineering values is approx. `slope * (1 + (1 + 4 * nu) * strain)`
#'   in true values. The difference is thus small for metals (approx. 0.2% for
#'   the Young's modulus of aluminium), but not for materials with a linear
#'   region extending to larger strains (e.g. polymers).
#'
#' @param strain,stress Numeric vectors of the same length.
#'
#' @param nu Poisson's ratio used for the change of the cross-section. Defaults
#'   to 0.5, i.e. constant volume.
#'
#' @param loading Either `"tension"` or `"compression"`. Give positive values for
#'   strain and stress in both cases.
#'
#' @returns A data.frame with the columns `strain` and `stress`.
#'
#' @examples
#' true <- engineering_to_true(strain = c(0, 0.001, 0.05), stress = c(0, 69, 200))
#' true
#' true_to_engineering(true$strain, true$stress)
#'
#' @export
engineering_to_true <- function(strain, stress, nu = 0.5,
                                loading = c("tension", "compression")) {
  direction <- check_conversion(strain, stress, nu, loading)
  stretch <- 1 + direction * as.numeric(strain)
  if (any(stretch <= 0, na.rm = TRUE)) {
    stop("Engineering strain is out of range. Is it given in percent?",
      call. = FALSE
    )
  }
  data.frame(
    "strain" = direction * log(stretch),
    "stress" = as.numeric(stress) * stretch^(2 * nu)
  )
}

#' @rdname engineering_to_true
#' @export
true_to_engineering <- function(strain, stress, nu = 0.5,
                                loading = c("tension", "compression")) {
  direction <- check_conversion(strain, stress, nu, loading)
  stretch <- exp(direction * as.numeric(strain))
  data.frame(
    "strain" = direction * (stretch - 1),
    "stress" = as.numeric(stress) * stretch^(-2 * nu)
  )
}

#' Check arguments and get the sign of the deformation
#' @noRd
check_conversion <- function(strain, stress, nu, loading) {
  if (!is.numeric(strain) || !is.numeric(stress) ||
    length(strain) != length(stress)) {
    stop("strain and stress must be numeric vectors of the same length.",
      call. = FALSE
    )
  }
  if (!is.numeric(nu) || length(nu) != 1 || is.na(nu) || nu < 0 || nu > 0.5) {
    stop("nu must be a number between 0 and 0.5.", call. = FALSE)
  }
  loading <- match.arg(loading, c("tension", "compression"))
  if (loading == "tension") 1 else -1
}

#' Convert a prepared test record
#'
#' @description
#' Convert data to the requested definition and remove the part of the test
#' record, where a conversion is not valid (i.e. after the onset of necking).
#'
#' @noRd
convert_definition <- function(prepared_data, from, to, nu, strain.scale,
                               loading, verbose = FALSE) {
  if (from == to) {
    return(prepared_data)
  }
  if (from == "unspecified" || to == "unspecified") {
    stop("Set definition.data to 'engineering' or 'true' to have the data converted. ",
      "Note that data other than uniaxial stress and strain ",
      "(e.g. force-displacement or bending) cannot be converted.",
      call. = FALSE
    )
  }

  convert <- if (to == "true") engineering_to_true else true_to_engineering
  converted <- convert(
    prepared_data$x.data * strain.scale, prepared_data$y.data, nu, loading
  )

  # necking starts at the maximum of the engineering stress
  stress.engineering <- if (to == "true") {
    prepared_data$y.data
  } else {
    converted$stress
  }

  prepared_data$x.data <- converted$strain / strain.scale
  prepared_data$y.data <- converted$stress

  if (loading == "tension") {
    idx.necking <- which.max(stress.engineering)
    if (verbose && idx.necking < nrow(prepared_data)) {
      message(
        "  ", nrow(prepared_data) - idx.necking,
        " points beyond the maximum engineering stress were removed, ",
        "as the conversion is not valid after necking.\n"
      )
    }
    prepared_data <- utils::head(prepared_data, idx.necking)
  }
  prepared_data
}
