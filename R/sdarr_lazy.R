#' @title Removed: Random Sub-Sampling Variant of the SDAR-Algorithm
#'
#' @description `sdar_lazy()` was removed in version 0.10.0. It only gave an estimate
#'   for the fit range. Use [sdar_downsample()] instead, which is faster and gives
#'   reproducible results, or [sdar()], which evaluates all possible windows.
#'
#'   To reproduce previous evaluations, install version 0.9.0, e.g. by
#'   `remotes::install_github("soylentOrange/sdarr@v0.9.0")`.
#'
#' @param ... Not used.
#'
#' @returns No value, an error is given.
#'
#' @keywords internal
#' @export
sdar_lazy <- function(...) {
  .Defunct(msg = paste(
    "sdar_lazy() was removed in sdarr 0.10.0. Use sdar_downsample() instead,",
    "which is faster and gives reproducible results, or sdar()."
  ))
}
