left_join_mayNA <- function(x, y, by = NULL) {
  # capture y's name if it's a symbol; otherwise fall back to a generic name
  y_quo <- rlang::enquo(y)
  y_name <- rlang::quo_get_expr(y_quo)
  if (rlang::is_symbol(y_name)) {
    y_name <- rlang::as_name(y_name)
  } else {
    y_name <- "y"
  }
  
  # ensure x is a data frame; if atomic, give it a reasonable name or generic one
  if (!is.data.frame(x)) {
    x_name <- deparse(substitute(x))
    x <- tibble::tibble(!!x_name := x)
  }
  
  # y is atomic (non-data.frame)
  if (!is.data.frame(y)) {
    if (length(y) == 1L || length(y) == nrow(x)) {
      y_df <- tibble::tibble(!!y_name := y)
      return(dplyr::bind_cols(x, y_df))
    } else {
      rlang::abort("Non-data.frame `y` must be length 1 or nrow(x).")
    }
  }
  
  # y is a data.frame: normal join
  dplyr::left_join(x, y, by = by)
}