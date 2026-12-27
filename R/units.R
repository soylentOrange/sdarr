# Units are stored in the attribute "label" of the columns, which is also used by other
# packages, e.g. labelled and haven.

#' Get the unit of a column
#' @noRd
get_unit <- function(column) attr(column, "label", exact = TRUE)

#' Set the units of columns
#'
#' @param .labels named list with the units, `NULL` removes a unit
#' @noRd
set_units <- function(data, .labels) {
  for (name in names(.labels)) {
    attr(data[[name]], "label") <- .labels[[name]]
  }
  data
}
