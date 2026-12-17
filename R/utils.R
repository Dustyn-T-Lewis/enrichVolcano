# cli conditions with an enrichVolcano class, so callers can catch or silence
# them. `.envir` lets cli's glue see the caller's variables.
ev_abort <- function(message, ..., class = NULL, call = rlang::caller_env(), .envir = rlang::caller_env()) {
  cli::cli_abort(message, ..., class = c(class, "enrichVolcano_error"), call = call, .envir = .envir)
}

ev_warn <- function(message, ..., class = NULL, .envir = rlang::caller_env()) {
  cli::cli_warn(message, ..., class = c(class, "enrichVolcano_warning"), .envir = .envir)
}

ev_inform <- function(message, ..., class = NULL, .envir = rlang::caller_env()) {
  cli::cli_inform(message, ..., class = c(class, "enrichVolcano_message"), .envir = .envir)
}

# Names the missing column of `df` and lists the ones it has. `col_arg` is the
# argument that names the column, when there is one.
ev_abort_missing_column <- function(df, col_name, df_name, col_arg = NULL, call = rlang::caller_env()) {
  numeric_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  hints <- c(
    "i" = "Available columns: {.val {names(df)}}.",
    if (length(numeric_cols)) c("i" = "Numeric columns: {.val {numeric_cols}}."),
    if (!is.null(col_arg)) c("i" = "Pass {.code {col_arg} = \"<name>\"} or rename your column.")
  )
  ev_abort(
    c("Column {.val {col_name}} not found in {.arg {df_name}}.", hints),
    class = "enrichVolcano_column_error",
    call = call
  )
}

require_columns <- function(tbl, cols, df_name = "x", call = rlang::caller_env()) {
  missing <- setdiff(cols, names(tbl))
  if (length(missing) > 0) ev_abort_missing_column(tbl, missing[1], df_name, call = call)
}

# A colour grid cannot read fails only when the plot draws, so check it here.
ev_assert_colour <- function(x, arg, call = rlang::caller_env()) {
  ok <- is.character(x) && length(x) == 1L && !is.na(x) &&
    tryCatch(is.matrix(grDevices::col2rgb(x)), error = function(e) FALSE)
  if (!ok) {
    ev_abort("{.arg {arg}} must be a single colour name or hex code; got {.val {x}}.",
      class = "enrichVolcano_param_error",
      call = call
    )
  }
  invisible(x)
}
