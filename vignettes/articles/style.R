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
  widget
}

# striped table with the caption below
show_table <- function(data, align = NULL, caption = NULL, ...) {
  data %>%
    kableExtra::kbl(align = align, caption = caption, ...) %>%
    kableExtra::kable_styling(bootstrap_options = c("striped")) %>%
    kableExtra::row_spec(0, extra_css = "vertical-align:top;")
}
