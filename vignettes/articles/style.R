# common appearance of plots and tables on the website

# interactive plot using the font of the website
show_plot <- function(plot, dynamicTicks = TRUE) {
  widget <- plotly::ggplotly(plot, dynamicTicks = dynamicTicks, originalData = FALSE) %>%
    plotly::config(displaylogo = FALSE, showSendToCloud = FALSE)

  font <- "var(--bs-body-font-family)"
  set_font <- function(x) {
    if (!is.list(x)) {
      return(x)
    }
    if (is.list(x$font)) x$font$family <- font
    if (is.list(x$tickfont)) x$tickfont$family <- font
    # keep attributes of the elements
    x[] <- lapply(x, set_font)
    x
  }
  widget$x$layout <- set_font(widget$x$layout)

  # plots with several scales or panels: names like "(test record,1)" for each of the panels
  shown <- character()
  for (i in seq_along(widget$x$data)) {
    trace <- widget$x$data[[i]]
    if (is.null(trace$name) || !grepl("^\\(.*,[0-9]+\\)$", trace$name)) next
    name <- sub("^\\((.*),[0-9]+\\)$", "\\1", trace$name)
    trace$name <- trace$legendgroup <- name
    trace$showlegend <- !(name %in% shown)
    shown <- c(shown, name)
    widget$x$data[[i]] <- trace
  }
  widget
}

# striped table with the caption below, optional footnote
show_table <- function(data, align = NULL, caption = NULL, note = NULL, ...) {
  table <- data %>%
    kableExtra::kbl(align = align, caption = caption, ...) %>%
    kableExtra::kable_styling(bootstrap_options = c("striped")) %>%
    kableExtra::row_spec(0, extra_css = "vertical-align:top;")
  if (is.null(note)) return(table)
  kableExtra::footnote(table, general = note, general_title = "")
}
