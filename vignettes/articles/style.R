# common appearance of tables on the website

# striped table with the caption below, optional footnote
show_table <- function(data, align = NULL, caption = NULL, note = NULL, ...) {
  table <- data |>
    kableExtra::kbl(align = align, caption = caption, ...) |>
    kableExtra::kable_styling(bootstrap_options = c("striped")) |>
    kableExtra::row_spec(0, extra_css = "vertical-align:top;")
  if (is.null(note)) return(table)
  kableExtra::footnote(table, general = note, general_title = "")
}
