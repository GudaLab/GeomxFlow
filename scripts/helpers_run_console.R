# =============================================================================
# scripts/helpers_run_console.R
#
# Live run log and live progress bar for GeomxFlow.
#
# Every Shiny session gets its own plain-text run log. It records:
#   * navigation between menus, sub-menus and sub-tabs, and every button click
#     (each run* button also lists the parameters set in its sidebar),
#   * the R commands the app runs for an analysis: the pipeline function call
#     and each step inside it ("> " lines), like the RStudio console,
#   * everything the session prints to the R / RStudio console while analyses,
#     observers, outputs (plots, tables) and downloads run: printed output,
#     messages, warnings and errors.
#
# Lines stream to the "Live console" on the Run Log tab while R is still busy
# (Shiny writes custom messages to the websocket immediately) and the whole log
# is included as GeomxFlow_run_log.txt in the bulk download. Console output is
# teed, not redirected, so the RStudio console still shows everything as
# before.
#
# The live progress bar is driven by the same machinery: each analysis step has
# a weight, and inside a step the bar advances as the statements of the
# pipeline function run.
#
# "Cancel running analysis" (Run Log page, as in XeniumFlow): Shiny runs an
# analysis inside one observer and reads no input until it returns, so the
# button calls a session-specific HTTP endpoint instead (registerDataObj).
# The run checks for that request at safe points: every echoed pipeline
# statement, every loop iteration of a pipeline function, every message and
# warning, the start of every step and every file of a bulk export. There the
# run stops, the previous results are kept and the run is marked Cancelled.
# A single long call (one mixed-model fit, one enrichment test) finishes first.
# =============================================================================

.gdsp_console <- new.env(parent = emptyenv())
.gdsp_console$depth <- 0L         # > 0 while a capture is active
.gdsp_console$logger <- NULL      # logger of the active capture
.gdsp_console$tc <- NULL          # text connection receiving stdout
.gdsp_console$buffer <- NULL      # environment holding the captured lines
.gdsp_console$sink_level <- NA_integer_
.gdsp_console$writing <- FALSE
.gdsp_console$fn_depth <- 0L      # nesting depth of instrumented pipeline functions
.gdsp_console$polling <- FALSE    # TRUE while gdsp_cancel_point() lets R answer requests

if (!exists("%||%", mode = "function")) {
  `%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0) y else x
  }
}

gdsp_console_strip_ansi <- function(x) {
  gsub("\033\\[[0-9;]*[A-Za-z]", "", x, perl = TRUE)
}

gdsp_console_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}

# ---------------------------------------------------------------------------
# Logger lifecycle
# ---------------------------------------------------------------------------

gdsp_console_start <- function(session, app_name = "GeomxFlow") {
  log_dir <- file.path(tempdir(), "GeomxFlow_run_logs")
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)

  token <- gsub("[^A-Za-z0-9]", "", as.character(session$token %||% "local"))
  logger <- new.env(parent = emptyenv())
  logger$session <- session
  logger$app_name <- app_name
  logger$started <- Sys.time()
  logger$path <- file.path(
    log_dir,
    sprintf("GeomxFlow_run_log_%s_%s.txt", format(logger$started, "%Y%m%d_%H%M%S"), substr(token, 1, 8))
  )
  logger$pending <- list()
  logger$last_send <- 0
  logger$last_error <- NULL
  gdsp_progress_reset(logger)
  gdsp_cancel_reset(logger)
  file.create(logger$path, showWarnings = FALSE)

  session$userData$gdsp_console <- logger
  session$onSessionEnded(function() {
    unlink(logger$path)
  })
  # URL the "Cancel running analysis" button calls (see gdsp_cancel_request()).
  tryCatch({
    logger$cancel_url <- session$registerDataObj("gdsp_cancel_run", logger, gdsp_cancel_request)
    session$sendCustomMessage("gdsp-cancel-url", list(url = logger$cancel_url))
  }, error = function(e) NULL)

  shiny_version <- tryCatch(as.character(utils::packageVersion("shiny")), error = function(e) "unknown")
  app_root <- getOption("gdsp.davis.app_root", getwd())
  java_home <- getOption("gdsp.davis.java_home", Sys.getenv("JAVA_HOME", unset = ""))
  if (is.null(java_home) || is.na(java_home) || !nzchar(java_home)) {
    java_home <- "not found (Spatial Overlay needs a JDK)"
  }
  gdsp_console_write(
    c(
      sprintf("==================== %s run log ====================", app_name),
      paste("Session started:", format(logger$started, "%Y-%m-%d %H:%M:%S %Z")),
      paste0(R.version.string, " | ", R.version$platform, " | shiny ", shiny_version),
      paste("App folder:", app_root),
      paste("JAVA_HOME:", java_home),
      "Lines starting with '>' are R commands run by the app; indented '>' lines are the",
      "steps inside an analysis function. Printed output, messages, warnings and errors",
      "follow the command that produced them. [Navigation], [Button] and [Download] lines",
      "record what was clicked, with the parameters used for each run.",
      "====================================================================="
    ),
    type = "info",
    logger = logger,
    flush = TRUE
  )
  logger
}

# Logger for the code that is running now: the active capture, otherwise the
# logger of the current Shiny session.
gdsp_console_current <- function() {
  if (!is.null(.gdsp_console$logger)) {
    return(.gdsp_console$logger)
  }
  session <- tryCatch(shiny::getDefaultReactiveDomain(), error = function(e) NULL)
  if (is.null(session)) {
    return(NULL)
  }
  tryCatch(session$userData$gdsp_console, error = function(e) NULL)
}

gdsp_console_session_open <- function(logger) {
  session <- logger$session
  if (is.null(session)) {
    return(FALSE)
  }
  !isTRUE(tryCatch(session$isClosed(), error = function(e) FALSE))
}

# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

gdsp_console_send <- function(logger) {
  if (is.null(logger) || length(logger$pending) == 0) {
    return(invisible(FALSE))
  }
  entries <- logger$pending
  logger$pending <- list()
  logger$last_send <- as.numeric(Sys.time())
  if (!gdsp_console_session_open(logger)) {
    return(invisible(FALSE))
  }

  chunk_size <- 1000L
  for (start in seq(1L, length(entries), by = chunk_size)) {
    chunk <- entries[start:min(length(entries), start + chunk_size - 1L)]
    tryCatch(
      logger$session$sendCustomMessage("gdsp-console-append", list(entries = chunk)),
      error = function(e) NULL
    )
  }
  invisible(TRUE)
}

# type: one of "cmd", "out", "message", "warning", "error", "event", "nav",
# "click", "success", "log", "info". It only controls the colour in the browser.
gdsp_console_write <- function(text, type = "out", logger = gdsp_console_current(), flush = NULL) {
  if (is.null(logger) || isTRUE(.gdsp_console$writing)) {
    return(invisible(FALSE))
  }
  .gdsp_console$writing <- TRUE
  on.exit(.gdsp_console$writing <- FALSE, add = TRUE)

  tryCatch(
    {
      text <- as.character(unlist(text, use.names = FALSE))
      text <- text[!is.na(text)]
      if (length(text) == 0) {
        return(invisible(FALSE))
      }
      # Replace invalid bytes so the string functions below cannot fail.
      text <- iconv(enc2utf8(text), from = "UTF-8", to = "UTF-8", sub = "?")
      text[is.na(text)] <- ""
      lines <- unlist(strsplit(paste(text, collapse = "\n"), "\n", fixed = TRUE), use.names = FALSE)
      if (length(lines) == 0) {
        lines <- ""
      }
      lines <- gdsp_console_strip_ansi(lines)
      lines <- sub("\r+$", "", lines)
      # Progress bars redraw a line with carriage returns; keep the final state.
      lines <- sub("^.*\r", "", lines)

      cat(paste0(lines, "\n"), file = logger$path, append = TRUE, sep = "")

      too_long <- nchar(lines, type = "chars", allowNA = TRUE) > 4000
      too_long[is.na(too_long)] <- FALSE
      browser_lines <- lines
      browser_lines[too_long] <- paste0(substr(lines[too_long], 1, 4000), " ... [line truncated]")
      logger$pending <- c(logger$pending, lapply(browser_lines, function(line) list(t = type, x = line)))

      if (is.null(flush)) {
        recent <- (as.numeric(Sys.time()) - logger$last_send) < 0.1
        flush <- !(type %in% c("out", "message") && recent && length(logger$pending) < 200)
      }
      if (isTRUE(flush)) {
        gdsp_console_send(logger)
      }
      invisible(TRUE)
    },
    error = function(e) invisible(FALSE),
    warning = function(w) invisible(FALSE)
  )
}

# A timestamped line for user actions (navigation, clicks, downloads, steps).
gdsp_console_event <- function(text, type = "event", logger = gdsp_console_current()) {
  text <- as.character(unlist(text, use.names = FALSE))
  if (length(text) == 0) {
    return(invisible(FALSE))
  }
  text[1] <- paste0("[", gdsp_console_timestamp(), "] ", text[1])
  gdsp_console_pump()
  gdsp_console_write(text, type = type, logger = logger, flush = TRUE)
}

# Moves printed output collected by the active capture into the log.
gdsp_console_pump <- function() {
  state <- .gdsp_console
  if (state$depth < 1L || is.null(state$tc) || is.null(state$logger)) {
    return(invisible(FALSE))
  }
  # Only touch the sink stack when our sink is on top (capture.output() or
  # other code may have pushed their own sink above it).
  if (!identical(sink.number(), state$sink_level)) {
    return(invisible(FALSE))
  }
  sink(type = "output")
  close(state$tc)
  lines <- state$buffer$captured
  gdsp_console_open_sink()
  if (length(lines) > 0) {
    gdsp_console_write(lines, type = "out", logger = state$logger, flush = FALSE)
    gdsp_progress_activity(lines[length(lines)], logger = state$logger)
  }
  invisible(TRUE)
}

gdsp_console_open_sink <- function() {
  state <- .gdsp_console
  state$buffer <- new.env(parent = baseenv())
  state$tc <- eval(quote(textConnection("captured", open = "w", local = TRUE)), state$buffer)
  sink(state$tc, split = TRUE, type = "output")
  state$sink_level <- sink.number()
  invisible(TRUE)
}

gdsp_console_close_sink <- function() {
  state <- .gdsp_console
  if (is.null(state$tc)) {
    return(character())
  }
  if (!is.na(state$sink_level)) {
    while (sink.number() >= state$sink_level) {
      sink(type = "output")
    }
  }
  try(close(state$tc), silent = TRUE)
  lines <- state$buffer$captured
  state$tc <- NULL
  state$buffer <- NULL
  state$sink_level <- NA_integer_
  if (is.null(lines)) character() else lines
}

# Writes anything still buffered (call before copying the log file).
gdsp_console_flush <- function(logger = gdsp_console_current()) {
  gdsp_console_pump()
  if (!is.null(logger)) {
    gdsp_console_send(logger)
  }
  invisible(TRUE)
}

gdsp_console_read_log <- function(logger) {
  if (is.null(logger) || !file.exists(logger$path)) {
    return("Run log is empty.")
  }
  gdsp_console_flush(logger)
  lines <- tryCatch(readLines(logger$path, warn = FALSE, encoding = "UTF-8"), error = function(e) character())
  if (length(lines) == 0) "Run log is empty." else paste(lines, collapse = "\n")
}

# ---------------------------------------------------------------------------
# Formatting helpers
# ---------------------------------------------------------------------------

gdsp_console_condition_call <- function(cond) {
  call <- tryCatch(conditionCall(cond), error = function(e) NULL)
  if (is.null(call)) {
    return("")
  }
  text <- tryCatch(paste(deparse(call, width.cutoff = 200L, nlines = 1L), collapse = " "), error = function(e) "")
  if (nchar(text) > 120) {
    text <- paste0(substr(text, 1, 117), "...")
  }
  text
}

gdsp_console_format_condition <- function(cond, kind = "Error") {
  message_text <- sub("\n+$", "", conditionMessage(cond))
  call_text <- gdsp_console_condition_call(cond)
  if (nzchar(call_text)) {
    paste0(kind, " in ", call_text, " : ", message_text)
  } else {
    paste0(kind, ": ", message_text)
  }
}

gdsp_console_format_seconds <- function(start_time) {
  secs <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  if (secs < 60) {
    sprintf("%.1f s", secs)
  } else if (secs < 3600) {
    sprintf("%d min %02d s", as.integer(secs %/% 60), as.integer(round(secs %% 60)))
  } else {
    sprintf("%d h %02d min", as.integer(secs %/% 3600), as.integer(round((secs %% 3600) / 60)))
  }
}

gdsp_console_sensitive <- function(x) {
  grepl("api_key|apikey|password|secret|token", x, ignore.case = TRUE)
}

# Short, readable form of an input value for the log.
gdsp_console_format_value <- function(value) {
  if (is.null(value) || length(value) == 0) {
    return("(none)")
  }
  if (is.data.frame(value)) {
    if ("name" %in% names(value)) {
      sizes <- if ("size" %in% names(value)) {
        vapply(value$size, function(s) {
          if (is.na(s)) "" else sprintf(" (%.1f MB)", as.numeric(s) / 1024^2)
        }, character(1))
      } else {
        rep("", nrow(value))
      }
      return(paste0("uploaded: ", paste0(value$name, sizes, collapse = ", ")))
    }
    return(sprintf("<data.frame %d x %d>", nrow(value), ncol(value)))
  }
  if (is.list(value)) {
    value <- unlist(value, use.names = FALSE)
  }
  if (is.atomic(value)) {
    text <- as.character(value)
    text[is.na(text)] <- "NA"
    text <- paste(text, collapse = ", ")
    if (nchar(text) > 300) {
      text <- paste0(substr(text, 1, 297), "...")
    }
    return(if (nzchar(text)) text else "\"\"")
  }
  sprintf("<%s>", class(value)[1])
}

# "> fun(arg = value, ...)" lines for a pipeline function call. Arguments are
# shown as written in the code (like the console), except values that were
# passed in directly (e.g. via do.call), which are summarised.
gdsp_console_format_call <- function(call) {
  fun_text <- tryCatch(paste(deparse(call[[1]]), collapse = ""), error = function(e) "<function>")
  args <- as.list(call)[-1]
  if (length(args) == 0) {
    return(paste0("> ", fun_text, "()"))
  }
  arg_names <- names(args)
  if (is.null(arg_names)) {
    arg_names <- rep("", length(args))
  }
  parts <- vapply(seq_along(args), function(i) {
    arg_expr <- args[[i]]
    if (identical(arg_expr, quote(expr = ))) {
      value_text <- ""
    } else if (!is.language(arg_expr) && !(is.atomic(arg_expr) && length(arg_expr) <= 25)) {
      value_text <- sprintf("<%s>", class(arg_expr)[1])
    } else {
      value_text <- tryCatch(paste(deparse(arg_expr, width.cutoff = 500L), collapse = " "), error = function(e) "<expr>")
      if (gdsp_console_sensitive(arg_names[i])) {
        value_text <- "\"<hidden>\""
      }
      if (nchar(value_text) > 200) {
        value_text <- paste0(substr(value_text, 1, 197), "...")
      }
    }
    if (nzchar(arg_names[i])) paste0(arg_names[i], " = ", value_text) else value_text
  }, character(1))

  if (length(parts) <= 2 && sum(nchar(parts)) < 80) {
    return(paste0("> ", fun_text, "(", paste(parts, collapse = ", "), ")"))
  }
  c(
    paste0("> ", fun_text, "("),
    paste0("+     ", parts, c(rep(",", length(parts) - 1L), ")"))
  )
}

# Echo text for one statement inside a pipeline function.
gdsp_console_statement_lines <- function(stmt, depth, header = NULL, max_lines = 10L) {
  indent <- strrep("  ", depth)
  lines <- if (!is.null(header)) {
    header
  } else {
    tryCatch(deparse(stmt, width.cutoff = 100L), error = function(e) "<expression>")
  }
  if (length(lines) > max_lines) {
    hidden <- length(lines) - (max_lines - 1L)
    lines <- c(lines[seq_len(max_lines - 1L)], sprintf("    ... (%d more lines)", hidden))
  }
  prefix <- c("> ", rep("+ ", length(lines) - 1L))
  paste0(indent, prefix, lines)
}

# ---------------------------------------------------------------------------
# Capture
# ---------------------------------------------------------------------------

# Evaluates `expr`, teeing printed output to the log and recording messages,
# warnings and errors. Conditions are never muffled, so the RStudio console
# and the app's own error handling behave exactly as before. Nested calls just
# evaluate inside the outer capture.
#   label   - adds a "<label> finished in ..." / "stopped" line
#   call    - echoed as a "> fun(...)" command before running
#   context - prefix for lines from outputs, e.g. "output$qc_plot"
#   quiet   - don't record req()/validate() stops (normal for outputs)
gdsp_capture <- function(expr, label = NULL, call = NULL, context = NULL, quiet = FALSE,
                         logger = gdsp_console_current()) {
  if (is.null(logger)) {
    return(expr)
  }

  start_time <- Sys.time()
  failure <- NULL
  completed <- FALSE
  outermost <- .gdsp_console$depth < 1L
  prefix <- if (is.null(context)) "" else paste0("[", context, "] ")

  if (outermost) {
    .gdsp_console$logger <- logger
    logger$last_error <- NULL
    gdsp_console_open_sink()
  }
  .gdsp_console$depth <- .gdsp_console$depth + 1L

  on.exit({
    gdsp_console_pump()
    .gdsp_console$depth <- .gdsp_console$depth - 1L
    if (outermost) {
      remaining <- gdsp_console_close_sink()
      if (length(remaining) > 0) {
        gdsp_console_write(remaining, type = "out", logger = logger, flush = FALSE)
      }
    }
    if (is.null(failure) && !completed) {
      # left without an error: a cancel request or an interrupt
      failure <- if (isTRUE(logger$cancel_raised)) "cancelled" else "interrupted"
    }
    if (!is.null(label)) {
      if (is.null(failure)) {
        gdsp_console_write(
          sprintf("[%s] %s finished in %s", gdsp_console_timestamp(), label, gdsp_console_format_seconds(start_time)),
          type = "success", logger = logger, flush = TRUE
        )
      } else {
        gdsp_console_write(
          sprintf("[%s] %s stopped after %s (%s)", gdsp_console_timestamp(), label, gdsp_console_format_seconds(start_time), failure),
          type = if (identical(failure, "cancelled")) "warning" else "error", logger = logger, flush = TRUE
        )
      }
    }
    if (outermost) {
      .gdsp_console$depth <- 0L
      .gdsp_console$logger <- NULL
      gdsp_console_send(logger)
    }
  }, add = TRUE)

  if (!is.null(call)) {
    call_lines <- tryCatch(gdsp_console_format_call(call), error = function(e) NULL)
    if (!is.null(call_lines)) {
      gdsp_console_pump()
      gdsp_console_write(call_lines, type = "cmd", logger = logger, flush = TRUE)
      gdsp_progress_activity(call_lines[1], logger = logger)
    }
  }

  if (!outermost) {
    # The outer capture records output, messages and warnings. Errors are
    # logged here too so they appear before this step's "stopped" line.
    result <- withVisible(withCallingHandlers(
      expr,
      error = function(e) {
        failure <<- gdsp_console_log_error(e, logger, quiet = quiet, prefix = prefix)
      }
    ))
    completed <- TRUE
    return(if (result$visible) result$value else invisible(result$value))
  }

  result <- withVisible(withCallingHandlers(
    expr,
    message = function(m) {
      gdsp_console_pump()
      text <- sub("\n+$", "", conditionMessage(m))
      gdsp_console_write(paste0(prefix, text), type = "message", logger = logger)
      gdsp_progress_activity(text, logger = logger)
      gdsp_cancel_point(logger)
    },
    warning = function(w) {
      gdsp_console_pump()
      gdsp_console_write(paste0(prefix, gdsp_console_format_condition(w, "Warning")), type = "warning", logger = logger, flush = TRUE)
      gdsp_cancel_point(logger)
    },
    error = function(e) {
      failure <<- gdsp_console_log_error(e, logger, quiet = quiet, prefix = prefix)
    }
  ))
  completed <- TRUE
  if (result$visible) result$value else invisible(result$value)
}

# Identifies an error so it is logged once even when Shiny or the app re-raise
# it (a re-raised condition can carry extra attributes, so compare the text).
gdsp_console_error_signature <- function(e) {
  paste(class(e)[1], conditionMessage(e), gdsp_console_condition_call(e), sep = "\r")
}

# Records an error once and returns a short reason for the "stopped" line.
gdsp_console_log_error <- function(e, logger, quiet = FALSE, prefix = "") {
  silent <- inherits(e, "shiny.silent.error")
  validation <- inherits(e, c("shiny.custom.error", "validation", "shiny.output.cancel"))
  reason <- if (silent) "required input not available" else if (validation) "validation" else "error"
  if (is.null(logger) || (quiet && (silent || validation))) {
    return(reason)
  }
  signature <- gdsp_console_error_signature(e)
  if (identical(logger$last_error, signature)) {
    return(reason)
  }
  logger$last_error <- signature
  gdsp_console_pump()
  if (silent) {
    gdsp_console_write(
      paste0(prefix, "Note: stopped because a required input or earlier result is not available yet (req())."),
      type = "warning", logger = logger, flush = TRUE
    )
  } else if (validation) {
    gdsp_console_write(paste0(prefix, "Note: ", conditionMessage(e)), type = "warning", logger = logger, flush = TRUE)
  } else {
    gdsp_console_write(paste0(prefix, gdsp_console_format_condition(e, "Error")), type = "error", logger = logger, flush = TRUE)
  }
  reason
}

# Capture used for every observer, output and download of a session.
gdsp_observer_capture <- function(expr) {
  gdsp_capture(expr, quiet = TRUE)
}

# observeEvent()/observe() replacements: same arguments and behaviour, but
# the handler runs inside the session's console capture. Built with quosures
# the same way Shiny builds its own observers.
gdsp_observeEvent <- function(eventExpr, handlerExpr, ...) {
  env <- parent.frame()
  event_q <- rlang::new_quosure(substitute(eventExpr), env = env)
  handler_q <- rlang::new_quosure(as.call(list(gdsp_observer_capture, substitute(handlerExpr))), env = env)
  rlang::inject(shiny::observeEvent(!!event_q, !!handler_q, ...))
}

gdsp_observe <- function(x, ...) {
  env <- parent.frame()
  q <- rlang::new_quosure(as.call(list(gdsp_observer_capture, substitute(x))), env = env)
  rlang::inject(shiny::observe(!!q, ...))
}

# Outputs: every render function assigned to output$... runs inside the
# capture, so plot/table warnings and errors reach the log too.
gdsp_console_wrap_render <- function(value, name) {
  if (!is.function(value) || isTRUE(attr(value, "gdsp_wrapped"))) {
    return(value)
  }
  original <- value
  context <- paste0("output$", name)
  wrapped <- function(...) gdsp_capture(original(...), context = context, quiet = TRUE)
  attributes(wrapped) <- attributes(original)
  attr(wrapped, "gdsp_wrapped") <- TRUE
  wrapped
}

gdsp_console_wrap_output <- function(output) {
  if (!inherits(output, "shinyoutput") || inherits(output, "gdsp_shinyoutput")) {
    return(output)
  }
  class(output) <- c("gdsp_shinyoutput", class(output))
  output
}

gdsp_console_define_output <- function(x, name, value) {
  full_name <- .subset2(x, "ns")(name)
  wrapped <- tryCatch(gdsp_console_wrap_render(value, full_name), error = function(e) value)
  .subset2(x, "impl")$defineOutput(full_name, wrapped, sprintf("output$%s", full_name))
  invisible(x)
}

`$<-.gdsp_shinyoutput` <- function(x, name, value) {
  gdsp_console_define_output(x, name, value)
}

`[[<-.gdsp_shinyoutput` <- function(x, name, value) {
  gdsp_console_define_output(x, name, value)
}

# downloadHandler() replacement that records the download in the run log and
# captures any console output it produces.
gdsp_download_handler <- function(filename, content, ...) {
  shiny::downloadHandler(
    filename = filename,
    content = function(file) {
      download_name <- tryCatch(
        shiny::isolate(if (is.function(filename)) filename() else filename),
        error = function(e) "file"
      )
      logger <- gdsp_console_current()
      gdsp_console_event(paste0("[Download] ", download_name), type = "click", logger = logger)
      gdsp_capture(content(file), context = "download", logger = logger)
    },
    ...
  )
}

# Echo one statement before it runs (used by instrumented functions).
gdsp_console_echo <- function(lines, step = NULL, of = NULL) {
  logger <- gdsp_console_current()
  if (is.null(logger)) {
    return(invisible(NULL))
  }
  gdsp_console_pump()
  gdsp_console_write(lines, type = "cmd", logger = logger, flush = TRUE)
  gdsp_progress_activity(lines[1], logger = logger, send = is.null(step))
  if (!is.null(step) && !is.null(of) && of > 0) {
    gdsp_progress_tick((step - 1) / of, logger = logger)
  }
  gdsp_cancel_point(logger)
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Instrumenting pipeline functions so each step is echoed like the console
# ---------------------------------------------------------------------------

.gdsp_wrapper_calls <- c("tryCatch", "withCallingHandlers", "suppressWarnings", "suppressMessages", "local")

gdsp_console_echo_call <- function(lines, step = NULL, of = NULL) {
  if (is.null(step)) {
    as.call(list(gdsp_console_echo, lines))
  } else {
    as.call(list(gdsp_console_echo, lines, as.integer(step), as.integer(of)))
  }
}

gdsp_instrument_block <- function(stmts, depth, header_lines = NULL, top = FALSE) {
  out <- list(as.name("{"))
  if (!is.null(header_lines)) {
    out <- c(out, list(gdsp_console_echo_call(header_lines)))
  }
  n <- length(stmts)
  for (i in seq_along(stmts)) {
    stmt <- stmts[[i]]
    echo <- if (top) {
      gdsp_console_echo_call(gdsp_instrument_header(stmt, depth), i, n)
    } else {
      gdsp_console_echo_call(gdsp_instrument_header(stmt, depth))
    }
    out <- c(out, list(echo), list(gdsp_instrument_statement(stmt, depth)))
  }
  as.call(out)
}

gdsp_instrument_branch <- function(branch, depth, header_lines = NULL) {
  stmts <- if (is.call(branch) && identical(branch[[1]], as.name("{"))) as.list(branch)[-1] else list(branch)
  gdsp_instrument_block(stmts, depth, header_lines)
}

gdsp_is_wrapper_call <- function(stmt) {
  is.call(stmt) && is.name(stmt[[1]]) && as.character(stmt[[1]]) %in% .gdsp_wrapper_calls &&
    length(stmt) >= 2 && is.call(stmt[[2]]) && identical(stmt[[2]][[1]], as.name("{"))
}

gdsp_is_assignment <- function(stmt) {
  is.call(stmt) && is.name(stmt[[1]]) && as.character(stmt[[1]]) %in% c("<-", "=", "<<-") && length(stmt) == 3
}

# Text echoed before a statement runs.
gdsp_instrument_header <- function(stmt, depth) {
  if (is.call(stmt) && identical(stmt[[1]], as.name("if"))) {
    cond <- paste(deparse(stmt[[2]], width.cutoff = 500L), collapse = " ")
    return(gdsp_console_statement_lines(NULL, depth, header = paste0("if (", cond, ") {")))
  }
  if (gdsp_is_wrapper_call(stmt) ||
      (gdsp_is_assignment(stmt) && gdsp_is_wrapper_call(stmt[[3]]))) {
    first_line <- tryCatch(deparse(stmt, width.cutoff = 100L)[1], error = function(e) "<expression>")
    return(gdsp_console_statement_lines(NULL, depth, header = first_line))
  }
  gdsp_console_statement_lines(stmt, depth)
}

# Statement with its nested blocks instrumented (if/else branches and blocks
# passed to tryCatch()/suppressWarnings()/... are followed step by step;
# loops are echoed once, not on every iteration).
gdsp_instrument_statement <- function(stmt, depth) {
  if (is.call(stmt) && identical(stmt[[1]], as.name("if"))) {
    stmt[[3]] <- gdsp_instrument_branch(stmt[[3]], depth + 1L)
    if (length(stmt) == 4) {
      else_branch <- stmt[[4]]
      if (is.call(else_branch) && identical(else_branch[[1]], as.name("if"))) {
        cond <- paste(deparse(else_branch[[2]], width.cutoff = 500L), collapse = " ")
        header <- gdsp_console_statement_lines(NULL, depth, header = paste0("} else if (", cond, ") {"))
        stmt[[4]] <- as.call(list(
          as.name("{"),
          gdsp_console_echo_call(header),
          gdsp_instrument_statement(else_branch, depth)
        ))
      } else {
        header <- gdsp_console_statement_lines(NULL, depth, header = "} else {")
        stmt[[4]] <- gdsp_instrument_branch(else_branch, depth + 1L, header_lines = header)
      }
    }
    return(stmt)
  }
  if (gdsp_is_wrapper_call(stmt)) {
    stmt[[2]] <- gdsp_instrument_branch(stmt[[2]], depth + 1L)
    return(stmt)
  }
  if (gdsp_is_assignment(stmt) && gdsp_is_wrapper_call(stmt[[3]])) {
    rhs <- stmt[[3]]
    rhs[[2]] <- gdsp_instrument_branch(rhs[[2]], depth + 1L)
    stmt[[3]] <- rhs
    return(stmt)
  }
  stmt
}

# Wrapper that runs the function inside a capture. The original function still
# runs in its own frame under its own name, so "Error in run_qc_pipeline(...)"
# messages and lazy arguments are unchanged. The wrapper keeps the original
# formals so code that inspects formals() (e.g. ensure_staged()) still works.
gdsp_make_capture_wrapper <- function(target, fn_name, formals_from) {
  .gdsp_target <- target
  .gdsp_fn_name <- fn_name
  wrapper <- function() {
    .gdsp_call <- sys.call()
    .gdsp_caller <- parent.frame()
    .gdsp_run_env <- new.env(parent = .gdsp_caller)
    assign(.gdsp_fn_name, .gdsp_target, envir = .gdsp_run_env)
    .gdsp_call[[1]] <- as.name(.gdsp_fn_name)
    gdsp_progress_fn_enter()
    on.exit(gdsp_progress_fn_exit(), add = TRUE)
    gdsp_capture(eval(.gdsp_call, .gdsp_run_env), label = paste0(.gdsp_fn_name, "()"), call = .gdsp_call)
  }
  formals(wrapper) <- formals(formals_from)
  wrapper
}

# Safe points for "Cancel running analysis" inside loops: the body of every
# for / while / repeat loop and of every function written inline in an
# lapply() / sapply() / vapply() / Map() / purrr::map() ... call starts with
# gdsp_cancel_point(). Quoted code and formulas are left alone.
.gdsp_cancel_skip_calls <- c("quote", "bquote", "substitute", "expression", "alist", "~", "on.exit", "deparse")
.gdsp_cancel_apply_calls <- c(
  "lapply", "sapply", "vapply", "mapply", "Map", "Filter", "apply", "tapply", "rapply",
  "future_lapply", "future_sapply", "bplapply", "pblapply", "llply", "ldply", "ddply"
)

gdsp_call_name <- function(x) {
  head <- x[[1]]
  if (is.name(head)) {
    return(as.character(head))
  }
  if (is.call(head) && length(head) == 3L && is.name(head[[1]]) &&
      as.character(head[[1]]) %in% c("::", ":::") && is.name(head[[3]])) {
    return(as.character(head[[3]]))
  }
  ""
}

gdsp_prepend_cancel_point <- function(body) {
  point <- as.call(list(gdsp_cancel_point))
  if (is.call(body) && identical(body[[1]], as.name("{"))) {
    as.call(c(list(as.name("{"), point), as.list(body)[-1]))
  } else {
    as.call(list(as.name("{"), point, body))
  }
}

gdsp_inject_cancel_points <- function(x) {
  if (!is.call(x)) {
    return(x)
  }
  fname <- gdsp_call_name(x)
  if (fname %in% .gdsp_cancel_skip_calls) {
    return(x)
  }
  if (identical(fname, "function")) {
    if (length(x) >= 3L && is.call(x[[3]])) {
      x[[3]] <- gdsp_inject_cancel_points(x[[3]])
    }
    if (length(x) >= 4L) {
      x[[4]] <- NULL  # the source reference no longer matches the body
    }
    return(x)
  }
  loop_body <- switch(fname, "for" = 4L, "while" = 3L, "repeat" = 2L, NA_integer_)
  is_apply <- fname %in% .gdsp_cancel_apply_calls || grepl("^(map|imap|pmap|walk)", fname)
  for (i in seq_along(x)[-1]) {
    if (!is.call(x[[i]])) {
      next
    }
    arg <- gdsp_inject_cancel_points(x[[i]])
    if (is_apply && identical(gdsp_call_name(arg), "function") && length(arg) >= 3L) {
      arg[[3]] <- gdsp_prepend_cancel_point(arg[[3]])
    }
    x[[i]] <- arg
  }
  if (!is.na(loop_body) && length(x) >= loop_body) {
    x[[loop_body]] <- gdsp_prepend_cancel_point(x[[loop_body]])
  }
  x
}

gdsp_instrument_function <- function(fn, fn_name) {
  if (!is.function(fn) || is.primitive(fn) || isTRUE(attr(fn, "gdsp_instrumented"))) {
    return(fn)
  }
  original <- fn
  echoing <- tryCatch(
    {
      fn_body <- body(fn)
      stmts <- if (is.call(fn_body) && identical(fn_body[[1]], as.name("{"))) as.list(fn_body)[-1] else list(fn_body)
      body(fn) <- gdsp_instrument_block(stmts, depth = 1L, top = TRUE)
      fn
    },
    error = function(e) original
  )
  # loops are given their safe points after the echo lines were built, so
  # the echoed commands show the code as written
  echoing <- tryCatch(
    {
      body(echoing) <- gdsp_inject_cancel_points(body(echoing))
      echoing
    },
    error = function(e) echoing
  )
  wrapper <- gdsp_make_capture_wrapper(echoing, fn_name, original)
  attr(wrapper, "gdsp_instrumented") <- TRUE
  attr(wrapper, "gdsp_original") <- original
  wrapper
}

# Pipeline functions whose commands are echoed in the run log.
GDSP_CONSOLE_PIPELINE_FUNCTIONS <- c(
  "stage_uploaded_files",
  "stage_example_files",
  "run_geomx_import",
  "run_qc_pipeline",
  "run_segment_gene_pipeline",
  "run_normalization_pipeline",
  "run_clustering_pipeline",
  "run_differential_pipeline",
  "run_goi_plot_pipeline",
  "run_spatial_overlay_pipeline",
  "run_roi_analysis_pipeline",
  "run_roi_deconvolution_pipeline",
  "run_roi_activity_pipeline",
  "run_pathway_analysis_pipeline",
  "run_gsea_analysis_pipeline",
  "run_gene_ontology_pipeline"
)

gdsp_console_instrument_pipelines <- function(envir, fn_names = GDSP_CONSOLE_PIPELINE_FUNCTIONS) {
  done <- character()
  for (fn_name in fn_names) {
    if (exists(fn_name, envir = envir, inherits = FALSE)) {
      fn <- get(fn_name, envir = envir, inherits = FALSE)
      if (is.function(fn)) {
        assign(fn_name, gdsp_instrument_function(fn, fn_name), envir = envir)
        done <- c(done, fn_name)
      }
    }
  }
  invisible(done)
}

# ---------------------------------------------------------------------------
# Cancel running analysis
# ---------------------------------------------------------------------------
# A run is cancelable while it is inside gdsp_cancelable() (every run* button
# through gdsp_run_with_progress(), and the bulk ZIP). The Run Log button
# calls gdsp_cancel_request() over HTTP; the run checks for it in
# gdsp_cancel_point() and stops there with a "gdsp_cancelled" condition.
# The condition is not an error, so tryCatch(error = ...) fallbacks in the
# analysis code do not swallow it and no error message is shown.

gdsp_cancel_reset <- function(logger) {
  logger$cancel_scope <- 0L
  logger$cancel_requested <- FALSE
  logger$cancel_raised <- FALSE
  logger$cancel_polled <- 0
  invisible(logger)
}

# HTTP handler of the cancel button (session$registerDataObj()). R answers it
# at once when idle, otherwise at the next safe point of the running analysis.
gdsp_cancel_request <- function(data, req) {
  logger <- data
  running <- isTRUE(logger$cancel_scope > 0L)
  if (running && !isTRUE(logger$cancel_requested)) {
    logger$cancel_requested <- TRUE
    gdsp_console_write(
      sprintf(
        "[%s] [Button] Cancel running analysis: the run stops at the next safe point; previous results are kept.",
        gdsp_console_timestamp()
      ),
      type = "click", logger = logger, flush = TRUE
    )
  }
  shiny::httpResponse(
    status = 200L,
    content_type = "application/json",
    content = sprintf('{"running":%s}', if (running) "true" else "false"),
    headers = list("Cache-Control" = "no-store")
  )
}

# Runs `expr` so that "Cancel running analysis" can stop it. On a cancel the
# value is NULL and on_cancel(condition) has been called.
gdsp_cancelable <- function(expr, logger = gdsp_console_current(), on_cancel = NULL) {
  if (is.null(logger)) {
    return(expr)
  }
  if (!isTRUE(logger$cancel_scope > 0L)) {
    logger$cancel_requested <- FALSE
    logger$cancel_raised <- FALSE
  }
  logger$cancel_scope <- (logger$cancel_scope %||% 0L) + 1L
  on.exit({
    logger$cancel_scope <- max(0L, (logger$cancel_scope %||% 1L) - 1L)
    if (logger$cancel_scope == 0L) {
      logger$cancel_requested <- FALSE
      logger$cancel_raised <- FALSE
    }
  }, add = TRUE)
  tryCatch(
    expr,
    gdsp_cancelled = function(cond) {
      if (is.function(on_cancel)) {
        on_cancel(cond)
      }
      invisible(NULL)
    }
  )
}

# Safe point: lets R answer waiting HTTP requests (at most every 0.25 s), so a
# click on "Cancel running analysis" is seen, and stops the run if it was.
gdsp_cancel_point <- function(logger = gdsp_console_current()) {
  if (is.null(logger) || !isTRUE(logger$cancel_scope > 0L) || isTRUE(logger$cancel_raised)) {
    return(invisible(FALSE))
  }
  if (!isTRUE(logger$cancel_requested) && !isTRUE(.gdsp_console$polling)) {
    now <- as.numeric(Sys.time())
    if (now - (logger$cancel_polled %||% 0) >= 0.25) {
      logger$cancel_polled <- now
      .gdsp_console$polling <- TRUE
      on.exit(.gdsp_console$polling <- FALSE, add = TRUE)
      # httpuv hands a request to R in more than one step (headers, then the
      # request itself), so after something ran, wait briefly for the rest.
      tryCatch({
        ran <- later::run_now(0)
        rounds <- 0L
        while (isTRUE(ran) && rounds < 10L && !isTRUE(logger$cancel_requested)) {
          ran <- later::run_now(0.05)
          rounds <- rounds + 1L
        }
      }, error = function(e) NULL)
      .gdsp_console$polling <- FALSE
    }
  }
  if (!isTRUE(logger$cancel_requested)) {
    return(invisible(FALSE))
  }
  logger$cancel_raised <- TRUE
  gdsp_console_pump()
  gdsp_console_write(
    sprintf("[%s] [Run] Cancel request received: stopping the run here.", gdsp_console_timestamp()),
    type = "warning", logger = logger, flush = TRUE
  )
  stop(structure(
    class = c("gdsp_cancelled", "condition"),
    list(message = "Analysis cancelled by the user.", call = NULL)
  ))
}

# ---------------------------------------------------------------------------
# Live progress
# ---------------------------------------------------------------------------
# A run (one click of a run* button) has a plan: the analysis steps that will
# actually compute, each with a weight. The bar fills by step weight; inside a
# step it advances with the statements of the step's pipeline function. The
# bar never moves backwards and stays below 100% until the run finishes.

GDSP_PROGRESS_STEPS <- list(
  staged = list(label = "Stage input files", weight = 4, deps = character()),
  import = list(label = "Load GeoMx data", weight = 10, deps = "staged"),
  qc = list(label = "Quality control", weight = 14, deps = "import"),
  segment = list(label = "Segment gene detection", weight = 8, deps = "qc"),
  norm = list(label = "Normalization", weight = 12, deps = "segment"),
  cluster = list(label = "Clustering", weight = 10, deps = "norm"),
  de = list(label = "Differential analysis", weight = 14, deps = "norm"),
  goi = list(label = "Genes of interest plots", weight = 6, deps = "norm"),
  overlay = list(label = "Spatial overlay", weight = 10, deps = "cluster"),
  roi = list(label = "ROI analysis", weight = 6, deps = c("import", "norm")),
  deconv = list(label = "Cell type deconvolution", weight = 6, deps = "norm"),
  activity = list(label = "Pathway and TF activity", weight = 6, deps = "norm"),
  pathway = list(label = "Pathway analysis", weight = 8, deps = "de"),
  gsea = list(label = "GSEA", weight = 8, deps = "de"),
  go = list(label = "GO enrichment", weight = 8, deps = "de")
)

# Steps that will run for `targets`: the targets themselves plus every upstream
# step that has no cached result yet, in run order.
gdsp_progress_plan <- function(targets, is_cached, steps = GDSP_PROGRESS_STEPS) {
  plan <- character()
  visiting <- character()
  visit <- function(key) {
    if (key %in% plan || key %in% visiting || is.null(steps[[key]])) {
      return(invisible(NULL))
    }
    cached <- isTRUE(tryCatch(is_cached(key), error = function(e) FALSE))
    if (cached && !(key %in% targets)) {
      return(invisible(NULL))
    }
    visiting <<- c(visiting, key)
    for (dep in steps[[key]]$deps) {
      visit(dep)
    }
    plan <<- c(plan, key)
    invisible(NULL)
  }
  for (key in targets) {
    visit(key)
  }
  plan
}

gdsp_progress_reset <- function(logger) {
  p <- new.env(parent = emptyenv())
  p$active <- FALSE
  p$run <- 0L
  p$stack <- list()
  logger$progress <- p
  invisible(p)
}

gdsp_progress_state <- function(logger = gdsp_console_current()) {
  if (is.null(logger) || is.null(logger$progress)) {
    return(NULL)
  }
  logger$progress
}

gdsp_progress_weight <- function(key, steps = GDSP_PROGRESS_STEPS) {
  w <- steps[[key]]$weight
  if (is.null(w)) 5 else w
}

gdsp_progress_label <- function(key, steps = GDSP_PROGRESS_STEPS) {
  steps[[key]]$label %||% key
}

gdsp_progress_start <- function(title, plan, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p)) {
    return(invisible(NULL))
  }
  p$active <- TRUE
  p$run <- p$run + 1L
  p$title <- title
  p$started <- Sys.time()
  p$plan <- plan
  p$total <- sum(vapply(plan, gdsp_progress_weight, numeric(1)))
  p$done <- 0
  p$done_keys <- character()
  p$stack <- list()
  p$step_index <- 0L
  p$step_count <- length(plan)
  p$step_label <- "Starting"
  p$activity <- "Preparing..."
  p$percent <- 0
  p$failed <- FALSE
  p$fail_message <- ""
  p$cancelled <- FALSE
  p$last_sent <- 0
  gdsp_console_event(
    sprintf("[Run] %s started: %d step(s) planned%s", title, length(plan),
            if (length(plan) > 0) paste0(" (", paste(vapply(plan, gdsp_progress_label, character(1)), collapse = " > "), ")") else ""),
    type = "event", logger = logger
  )
  gdsp_progress_send(logger, force = TRUE)
}

gdsp_progress_percent <- function(p) {
  current <- 0
  if (length(p$stack) > 0) {
    top <- p$stack[[length(p$stack)]]
    current <- gdsp_progress_weight(top$key) * top$frac
  }
  pct <- if (p$total > 0) 100 * (p$done + current) / p$total else 0
  pct <- max(min(pct, 99), p$percent)
  p$percent <- pct
  pct
}

gdsp_progress_send <- function(logger, force = FALSE, state = NULL) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || p$run < 1L || !gdsp_console_session_open(logger)) {
    return(invisible(FALSE))
  }
  now <- as.numeric(Sys.time())
  if (!force && now - (p$last_sent %||% 0) < 0.15) {
    return(invisible(FALSE))
  }
  p$last_sent <- now
  if (is.null(state)) {
    state <- if (isTRUE(p$active)) "running" else if (isTRUE(p$cancelled)) "cancelled" else if (isTRUE(p$failed)) "failed" else "completed"
  }
  pct <- if (identical(state, "running")) gdsp_progress_percent(p) else p$percent
  activity <- gsub("[[:space:]]+", " ", trimws(p$activity %||% ""))
  if (nchar(activity) > 240) {
    activity <- paste0(substr(activity, 1, 237), "...")
  }
  # Dashboard hook: Shiny's progress notification follows the same progress.
  hook <- logger$progress_hook
  if (is.function(hook)) {
    tryCatch(
      hook(state = state, percent = round(pct, 1), step = p$step_index, steps = max(p$step_count, p$step_index),
           step_label = p$step_label %||% "", activity = activity, title = p$title %||% ""),
      error = function(e) NULL
    )
  }
  tryCatch(
    logger$session$sendCustomMessage("gdsp-run-progress", list(
      run = p$run,
      state = state,
      title = p$title %||% "",
      percent = round(pct, 1),
      step = p$step_index,
      steps = max(p$step_count, p$step_index),
      step_label = p$step_label %||% "",
      activity = activity,
      elapsed_ms = round(1000 * as.numeric(difftime(Sys.time(), p$started, units = "secs")))
    )),
    error = function(e) NULL
  )
  invisible(TRUE)
}

gdsp_progress_step_begin <- function(key, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  if (!(key %in% p$plan) || key %in% p$done_keys) {
    # A step that was not planned (or runs a second time) extends the run.
    p$total <- p$total + gdsp_progress_weight(key)
    p$step_count <- p$step_count + 1L
  }
  p$step_index <- p$step_index + 1L
  p$stack[[length(p$stack) + 1L]] <- list(key = key, driver = NA_integer_, frac = 0)
  p$step_label <- gdsp_progress_label(key)
  p$activity <- ""
  gdsp_console_event(
    sprintf("[Step %d of %d] %s", p$step_index, max(p$step_count, p$step_index), p$step_label),
    type = "event", logger = logger
  )
  gdsp_progress_send(logger, force = TRUE)
  gdsp_cancel_point(logger)
  invisible(TRUE)
}

gdsp_progress_step_end <- function(key, ok = TRUE, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  n <- length(p$stack)
  if (n > 0 && identical(p$stack[[n]]$key, key)) {
    p$stack[[n]] <- NULL
  }
  if (isTRUE(ok)) {
    p$done <- p$done + gdsp_progress_weight(key)
    p$done_keys <- c(p$done_keys, key)
  }
  if (length(p$stack) > 0) {
    p$step_label <- gdsp_progress_label(p$stack[[length(p$stack)]]$key)
  }
  gdsp_progress_send(logger, force = TRUE)
}

# A planned step whose result was already available (nothing to compute).
gdsp_progress_step_skip <- function(key, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  on_stack <- any(vapply(p$stack, function(f) identical(f$key, key), logical(1)))
  if (key %in% p$plan && !(key %in% p$done_keys) && !on_stack) {
    p$done <- p$done + gdsp_progress_weight(key)
    p$done_keys <- c(p$done_keys, key)
    p$step_count <- max(p$step_index, p$step_count - 1L)
    gdsp_progress_send(logger, force = FALSE)
  }
  invisible(TRUE)
}

# Called when an instrumented pipeline function starts/ends: the outermost one
# running inside the current step drives that step's share of the bar.
gdsp_progress_fn_enter <- function() {
  .gdsp_console$fn_depth <- .gdsp_console$fn_depth + 1L
  p <- gdsp_progress_state()
  n <- if (is.null(p)) 0L else length(p$stack)
  if (n > 0 && isTRUE(p$active) && is.na(p$stack[[n]]$driver)) {
    p$stack[[n]]$driver <- .gdsp_console$fn_depth
  }
  invisible(NULL)
}

gdsp_progress_fn_exit <- function() {
  p <- gdsp_progress_state()
  n <- if (is.null(p)) 0L else length(p$stack)
  if (n > 0 && identical(p$stack[[n]]$driver, .gdsp_console$fn_depth)) {
    p$stack[[n]]$driver <- NA_integer_
    p$stack[[n]]$frac <- 1
  }
  .gdsp_console$fn_depth <- max(0L, .gdsp_console$fn_depth - 1L)
  invisible(NULL)
}

gdsp_progress_tick <- function(fraction, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  n <- if (is.null(p)) 0L else length(p$stack)
  if (n == 0 || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  if (identical(p$stack[[n]]$driver, .gdsp_console$fn_depth)) {
    p$stack[[n]]$frac <- max(p$stack[[n]]$frac, min(max(fraction, 0), 1))
  }
  gdsp_progress_send(logger, force = TRUE)
}

gdsp_progress_activity <- function(text, logger = gdsp_console_current(), send = TRUE) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  text <- as.character(text %||% "")
  text <- text[!is.na(text) & nzchar(trimws(text))]
  if (length(text) == 0) {
    return(invisible(FALSE))
  }
  p$activity <- trimws(text[1])
  if (isTRUE(send)) {
    gdsp_progress_send(logger, force = FALSE)
  }
  invisible(TRUE)
}

gdsp_progress_fail <- function(message, logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  p$failed <- TRUE
  p$fail_message <- message
  invisible(TRUE)
}

# The run was stopped with "Cancel running analysis".
gdsp_progress_cancel <- function(logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  p$cancelled <- TRUE
  invisible(TRUE)
}

gdsp_progress_finish <- function(logger = gdsp_console_current()) {
  p <- gdsp_progress_state(logger)
  if (is.null(p) || !isTRUE(p$active)) {
    return(invisible(FALSE))
  }
  gdsp_progress_percent(p)
  p$active <- FALSE
  p$stack <- list()
  elapsed <- gdsp_console_format_seconds(p$started)
  if (isTRUE(p$cancelled)) {
    p$activity <- "Cancelled by the user; previous results are kept."
    p$step_label <- sprintf("Stopped after %s", elapsed)
    gdsp_console_write(
      sprintf("[%s] [Run] %s cancelled after %s; previous results are kept.", gdsp_console_timestamp(), p$title, elapsed),
      type = "warning", logger = logger, flush = TRUE
    )
  } else if (isTRUE(p$failed)) {
    p$activity <- p$fail_message
    p$step_label <- sprintf("Stopped after %s", elapsed)
    gdsp_console_write(
      sprintf("[%s] [Run] %s failed after %s: %s", gdsp_console_timestamp(), p$title, elapsed, p$fail_message),
      type = "error", logger = logger, flush = TRUE
    )
  } else {
    p$percent <- 100
    p$step_index <- max(p$step_index, p$step_count)
    p$activity <- sprintf("Finished in %s", elapsed)
    p$step_label <- "All steps finished"
    gdsp_console_write(
      sprintf("[%s] [Run] %s finished in %s", gdsp_console_timestamp(), p$title, elapsed),
      type = "success", logger = logger, flush = TRUE
    )
  }
  gdsp_progress_send(logger, force = TRUE)
}

# Runs one analysis (a run* button) with live progress and console capture.
# "Cancel running analysis" stops it at the next safe point (the value is
# then NULL and the progress state is "cancelled").
gdsp_run_with_progress <- function(title, plan, expr, logger = gdsp_console_current()) {
  gdsp_progress_start(title, plan, logger = logger)
  on.exit(gdsp_progress_finish(logger = logger), add = TRUE)
  gdsp_cancelable(
    withCallingHandlers(
      gdsp_capture(expr, logger = logger),
      error = function(e) {
        if (!inherits(e, "shiny.silent.error")) {
          gdsp_progress_fail(conditionMessage(e), logger = logger)
        }
      }
    ),
    logger = logger,
    on_cancel = function(cond) gdsp_progress_cancel(logger = logger)
  )
}

# Wraps a run_*_step() function so its start and end move the progress bar.
# `is_cached()` reports whether the step's result already exists (the step
# then returns immediately).
gdsp_progress_track_step <- function(key, fn, is_cached) {
  force(key)
  force(fn)
  force(is_cached)
  function(...) {
    logger <- gdsp_console_current()
    p <- gdsp_progress_state(logger)
    if (is.null(p) || !isTRUE(p$active)) {
      return(fn(...))
    }
    if (isTRUE(tryCatch(is_cached(), error = function(e) FALSE))) {
      gdsp_progress_step_skip(key, logger = logger)
      return(fn(...))
    }
    gdsp_progress_step_begin(key, logger = logger)
    ok <- FALSE
    on.exit(gdsp_progress_step_end(key, ok = ok, logger = logger), add = TRUE)
    result <- fn(...)
    ok <- TRUE
    result
  }
}

# ---------------------------------------------------------------------------
# Navigation and button logging
# ---------------------------------------------------------------------------

# Index of the inputs and buttons declared in ui.R: id, label, kind ("button"
# or "input") and where they sit ("Analysis > QC"). Sidebar controls shown with
# conditionalPanel(condition = "input.analysis_tabs == 'QC'") belong to that
# analysis tab. Built from the parsed UI code, so multi-line calls are handled.
gdsp_ui_index <- function(ui_path = "ui.R") {
  # Parsed once per ui.R version and shared by all sessions.
  stamp <- paste(ui_path, tryCatch(as.character(file.info(ui_path)$mtime), error = function(e) ""))
  if (identical(.gdsp_console$ui_index_stamp, stamp) && !is.null(.gdsp_console$ui_index)) {
    return(.gdsp_console$ui_index)
  }
  index <- gdsp_ui_index_build(ui_path)
  .gdsp_console$ui_index <- index
  .gdsp_console$ui_index_stamp <- stamp
  index
}

gdsp_ui_index_build <- function(ui_path) {
  empty <- data.frame(id = character(), label = character(), kind = character(), tab = character(), stringsAsFactors = FALSE)
  exprs <- tryCatch(parse(ui_path, keep.source = FALSE, encoding = "UTF-8"), error = function(e) NULL)
  if (is.null(exprs)) {
    return(empty)
  }
  button_funs <- c("actionButton", "actionBttn", "actionLink")
  input_funs <- c(
    "selectInput", "selectizeInput", "numericInput", "textInput", "textAreaInput", "passwordInput",
    "fileInput", "sliderInput", "checkboxInput", "checkboxGroupInput", "radioButtons",
    "dateInput", "dateRangeInput", "pickerInput", "switchInput", "materialSwitch",
    "prettyCheckbox", "prettySwitch", "radioGroupButtons", "awesomeRadio", "awesomeCheckbox"
  )
  rows <- list()

  string_arg <- function(args, name, position) {
    arg_names <- names(args)
    if (is.null(arg_names)) {
      arg_names <- rep("", length(args))
    }
    value <- NULL
    if (name %in% arg_names) {
      value <- args[[which(arg_names == name)[1]]]
    } else {
      unnamed <- which(arg_names == "")
      if (length(unnamed) >= position) {
        value <- args[[unnamed[position]]]
      }
    }
    text_tags <- c("h1", "h2", "h3", "h4", "h5", "h6", "strong", "b", "em", "span", "p", "HTML")
    if (is.call(value) && length(value) >= 2 && is.character(value[[2]])) {
      head_name <- if (is.name(value[[1]])) as.character(value[[1]]) else if (is.call(value[[1]]) && length(value[[1]]) == 3) as.character(value[[1]][[3]]) else ""
      if (head_name %in% text_tags) {
        value <- value[[2]]
      }
    }
    if (is.character(value) && length(value) == 1) value else NULL
  }

  walk <- function(x, path) {
    if (!is.call(x)) {
      return(invisible(NULL))
    }
    head <- x[[1]]
    fun_name <- if (is.name(head)) {
      as.character(head)
    } else if (is.call(head) && length(head) == 3 && as.character(head[[1]]) %in% c("::", ":::")) {
      as.character(head[[3]])
    } else {
      ""
    }
    args <- as.list(x)[-1]
    present <- vapply(seq_along(args), function(i) !identical(args[[i]], quote(expr = )), logical(1))
    args <- args[present]

    if (identical(fun_name, "tabPanel")) {
      title <- string_arg(args, "title", 1)
      if (!is.null(title)) {
        path <- c(path, title)
      }
    }
    # Sidebar pages of the dashboard: tabItem(tabName = ...) and
    # gdsp_analysis_page("<tab>", ...) add "Group > Page" to the path.
    if (fun_name %in% c("tabItem", "gdsp_analysis_page")) {
      tab_name <- if (identical(fun_name, "tabItem")) string_arg(args, "tabName", 1) else string_arg(args, "tab", 1)
      if (!is.null(tab_name)) {
        parts <- tryCatch(gdsp_tab_path_parts(tab_name), error = function(e) tab_name)
        path <- c(path, parts)
      }
    }
    if (identical(fun_name, "conditionalPanel")) {
      condition <- string_arg(args, "condition", 1)
      if (!is.null(condition)) {
        m <- regmatches(condition, regexec("input\\.analysis_tabs\\s*==\\s*['\"]([^'\"]+)['\"]", condition))[[1]]
        if (length(m) == 2) {
          path <- c(path, m[2])
        }
      }
    }
    if (fun_name %in% c(button_funs, input_funs)) {
      id <- string_arg(args, "inputId", 1)
      if (!is.null(id)) {
        label <- string_arg(args, "label", 2)
        rows[[length(rows) + 1]] <<- data.frame(
          id = id,
          label = if (is.null(label) || !nzchar(label)) id else label,
          kind = if (fun_name %in% button_funs) "button" else "input",
          tab = paste(path, collapse = " > "),
          stringsAsFactors = FALSE
        )
      }
    }
    for (arg in args) {
      walk(arg, path)
    }
    invisible(NULL)
  }

  for (expr in exprs) {
    walk(expr, character())
  }
  if (length(rows) == 0) {
    return(empty)
  }
  index <- do.call(rbind, rows)
  index[!duplicated(index$id), , drop = FALSE]
}

# Logs navigation between tabs (sent by the browser) and every button click.
# Clicks on analysis buttons also list the parameters set on the same tab.
# The high priority logs the click before the analysis starts printing.
#   dynamic_inputs: named list tab -> regex of input ids created by renderUI
gdsp_console_attach_ui_logging <- function(input, session, logger, ui_path = "ui.R",
                                           analysis_buttons = "^(run_|load_data$)",
                                           dynamic_inputs = list()) {
  index <- tryCatch(gdsp_ui_index(ui_path), error = function(e) NULL)
  if (is.null(index)) {
    index <- gdsp_ui_index(character())
  }

  shiny::observeEvent(input$gdsp_nav_event, {
    path <- unlist(input$gdsp_nav_event$path, use.names = FALSE)
    path <- path[!is.na(path) & nzchar(path)]
    if (length(path) > 0) {
      gdsp_console_event(paste0("[Navigation] ", paste(path, collapse = " > ")), type = "nav", logger = logger)
    }
  }, ignoreInit = TRUE, priority = 1000)

  buttons <- index[index$kind == "button", , drop = FALSE]
  inputs <- index[index$kind == "input", , drop = FALSE]
  lapply(seq_len(nrow(buttons)), function(i) {
    button_id <- buttons$id[i]
    button_label <- buttons$label[i]
    button_tab <- buttons$tab[i]
    tab_inputs <- inputs[inputs$tab == button_tab, , drop = FALSE]
    dynamic_pattern <- dynamic_inputs[[button_tab]]
    shiny::observeEvent(input[[button_id]], {
      gdsp_console_event(
        sprintf('[Button] "%s" clicked (%s)  (%s)', button_label, button_id, if (nzchar(button_tab)) button_tab else "page"),
        type = "click",
        logger = logger
      )
      if (!grepl(analysis_buttons, button_id)) {
        return(invisible(NULL))
      }
      ids <- tab_inputs$id
      labels <- tab_inputs$label
      if (!is.null(dynamic_pattern)) {
        extra <- setdiff(grep(dynamic_pattern, names(input), value = TRUE), ids)
        ids <- c(ids, sort(extra))
        labels <- c(labels, sort(extra))
      }
      keep <- !gdsp_console_sensitive(ids)
      ids <- ids[keep]
      labels <- labels[keep]
      if (length(ids) == 0) {
        return(invisible(NULL))
      }
      values <- vapply(ids, function(id) gdsp_console_format_value(input[[id]]), character(1))
      gdsp_console_write(
        c("    Parameters:", paste0("      ", labels, " [", ids, "]: ", values)),
        type = "event",
        logger = logger,
        flush = TRUE
      )
    }, ignoreInit = TRUE, priority = 1000)
  })
  invisible(index)
}

# ---------------------------------------------------------------------------
# UI pieces
# ---------------------------------------------------------------------------

# Progress bar of the Run Log page (VisiumFlow style: a Bootstrap progress bar
# with the percentage inside it). It is filled live by the "gdsp-run-progress"
# messages, together with the Current Run / Running status fields of the Run
# Log page (see gdsp_runlog_page() in helpers_dashboard.R). While a step runs,
# the server also shows Shiny's own progress notification in the bottom-right
# corner, like VisiumFlow. The arguments are kept for older callers.
gdsp_run_progress_ui <- function(show_log_link = FALSE, floating = FALSE) {
  shiny::div(
    class = "gdsp-run-progress",
    `data-state` = "idle",
    role = "status",
    `aria-live` = "polite",
    shiny::div(
      class = "progress gdsp-rp-track",
      shiny::div(
        class = "progress-bar progress-bar-info gdsp-rp-bar",
        role = "progressbar",
        `aria-valuemin` = "0",
        `aria-valuemax` = "100",
        `aria-valuenow` = "0",
        style = "width: 0%; min-width: 3em;",
        "0%"
      )
    )
  )
}

# "Cancel running analysis" button of the Run Log page (as XeniumFlow: red,
# bordered, stop icon). Enabled only while a run is going. It is a plain
# button, not a Shiny input, because Shiny reads no input while an analysis
# runs; the click calls the session's cancel URL (gdsp_cancel_request()).
gdsp_cancel_run_button <- function() {
  shiny::div(
    class = "gdsp-cancel-row",
    shiny::tags$button(
      id = "gdsp_cancel_run",
      type = "button",
      class = "bttn bttn-bordered bttn-sm bttn-danger bttn-no-outline gdsp-cancel-run",
      disabled = NA,
      title = "Stops the running analysis at the next safe point. Results from earlier runs are kept.",
      shiny::icon("stop"),
      shiny::tags$span(class = "gdsp-cancel-label", "Cancel running analysis")
    ),
    shiny::tags$span(class = "gdsp-cancel-note", "")
  )
}

# Live console of the Run Log page (VisiumFlow look: light background,
# coloured lines, toolbar with auto-scroll, wrap, filter, clear and download).
gdsp_run_log_console_ui <- function(download_id = "run_log_download") {
  shiny::tagList(
    shiny::tags$p(
      class = "gdsp-console-note",
      "Everything this session does, as it happens: menu and page changes, button clicks with the parameters used, ",
      "the R commands each analysis runs, and the output, messages, warnings and errors shown in the R/RStudio console. ",
      "The full log is included as GeomxFlow_run_log.txt in the Run Log folder of the Bulk Downloads ZIP."
    ),
    shiny::div(
      class = "gdsp-console-toolbar",
      shiny::tags$label(shiny::tags$input(type = "checkbox", class = "gdsp-console-follow", checked = NA), "Auto-scroll"),
      shiny::tags$label(shiny::tags$input(type = "checkbox", class = "gdsp-console-wrap", checked = NA), "Wrap long lines"),
      shiny::tags$select(
        class = "form-control input-sm gdsp-console-filter",
        `aria-label` = "Show lines",
        shiny::tags$option(value = "all", "Show everything"),
        shiny::tags$option(value = "actions", "Clicks, navigation and status"),
        shiny::tags$option(value = "commands", "Commands only"),
        shiny::tags$option(value = "issues", "Warnings and errors")
      ),
      shiny::tags$button(
        type = "button",
        class = "btn btn-default btn-sm gdsp-console-clear",
        title = "Clears the screen only; the downloaded log keeps every line.",
        shiny::icon("eraser"), "Clear screen"
      ),
      shiny::downloadButton(download_id, "Download log (.txt)", class = "btn-sm"),
      shiny::tags$span(class = "gdsp-console-count", "0 lines")
    ),
    shiny::div(
      class = "gdsp-console-legend",
      shiny::tags$span(class = "cl-cmd", "Command"),
      shiny::tags$span(class = "cl-out", "Output"),
      shiny::tags$span(class = "cl-message", "Message"),
      shiny::tags$span(class = "cl-warning", "Warning"),
      shiny::tags$span(class = "cl-error", "Error"),
      shiny::tags$span(class = "cl-click", "Button / download"),
      shiny::tags$span(class = "cl-nav", "Navigation"),
      shiny::tags$span(class = "cl-event", "Run status"),
      shiny::tags$span(class = "cl-log", "Workflow log")
    ),
    shiny::div(id = "gdsp_live_console", class = "gdsp-console", role = "log", tabindex = "0")
  )
}

gdsp_console_head_tags <- function() {
  css <- r"---(
    .gdsp-rp-track.progress { margin-bottom: 14px; }
    .gdsp-rp-bar { transition: width 0.4s ease; }
    .gdsp-cancel-row { margin-top: 4px; display: flex; flex-wrap: wrap; align-items: center; gap: 6px 12px; }
    .gdsp-cancel-run[disabled] { opacity: 0.55; cursor: not-allowed; }
    .gdsp-cancel-note { color: #8a5a00; font-size: 12.5px; }
    .gdsp-console-note { color: #555555; margin-bottom: 8px; }
    .gdsp-console-toolbar { display: flex; flex-wrap: wrap; align-items: center; gap: 8px 16px; margin-bottom: 8px; }
    .gdsp-console-toolbar label { font-weight: normal; margin: 0; cursor: pointer; }
    .gdsp-console-toolbar input[type='checkbox'] { margin: 0 4px 0 0; vertical-align: -1px; }
    .gdsp-console-toolbar select { width: auto; display: inline-block; }
    .gdsp-console-toolbar .shiny-download-link { width: auto; margin-bottom: 0; }
    .gdsp-console-toolbar .gdsp-console-count { color: #6e7781; font-size: 12px; margin-left: auto; }
    .gdsp-console-legend { font-size: 12px; color: #555555; margin-bottom: 6px; }
    .gdsp-console-legend span { margin-right: 14px; white-space: nowrap; }
    .gdsp-console-legend span::before {
      content: ''; display: inline-block; width: 9px; height: 9px; border-radius: 2px;
      margin-right: 5px; vertical-align: 0; background: currentColor;
    }
    .gdsp-console {
      height: 520px; overflow: auto; margin: 0;
      background: #fbfbfb; color: #1f1f1f;
      border: 1px solid #d0d7de; border-radius: 4px; padding: 8px 12px;
      font-family: Consolas, 'Lucida Console', Menlo, Monaco, 'Courier New', monospace;
      font-size: 12.5px; line-height: 1.45;
      white-space: pre-wrap; word-break: break-word; overflow-wrap: anywhere;
    }
    .gdsp-console.nowrap { white-space: pre; word-break: normal; overflow-wrap: normal; }
    .gdsp-console:focus { outline: 2px solid #3c8dbc; outline-offset: 1px; }
    .gdsp-console .cl { min-height: 1.45em; }
    .gdsp-console .cl-cmd, .gdsp-console-legend .cl-cmd { color: #0451a5; }
    .gdsp-console .cl-out, .gdsp-console-legend .cl-out { color: #1f1f1f; }
    .gdsp-console .cl-message, .gdsp-console-legend .cl-message { color: #a3420b; }
    .gdsp-console .cl-warning, .gdsp-console-legend .cl-warning { color: #8a5a00; }
    .gdsp-console .cl-error, .gdsp-console-legend .cl-error { color: #c62828; font-weight: 600; }
    .gdsp-console .cl-error { background: #fdecea; }
    .gdsp-console .cl-success { color: #1a7f37; }
    .gdsp-console .cl-click, .gdsp-console-legend .cl-click { color: #1a7f37; font-weight: 600; }
    .gdsp-console .cl-nav, .gdsp-console-legend .cl-nav { color: #6f42c1; }
    .gdsp-console .cl-event, .gdsp-console-legend .cl-event { color: #57606a; }
    .gdsp-console .cl-log, .gdsp-console-legend .cl-log { color: #00796b; }
    .gdsp-console .cl-info { color: #6e7781; font-style: italic; }
    .gdsp-console.filter-actions .cl:not(.cl-click):not(.cl-nav):not(.cl-event):not(.cl-success):not(.cl-error):not(.cl-log) { display: none; }
    .gdsp-console.filter-commands .cl:not(.cl-cmd):not(.cl-click) { display: none; }
    .gdsp-console.filter-issues .cl:not(.cl-warning):not(.cl-error) { display: none; }
  )---"

  js <- r"---(
    (function() {
      var MAX_LINES = 20000;
      var progressTimer = null;
      var progressClientStart = null;
      var progressRun = null;
      var progressState = 'idle';
      var detailStep = '';
      var detailActivity = '';
      var detailElapsed = '';
      var cancelUrl = null;
      var cancelPending = false;

      // ---------------- live console ----------------
      function consoleBox() { return document.getElementById('gdsp_live_console'); }
      function followOn() {
        var el = document.querySelector('.gdsp-console-follow');
        return !el || el.checked;
      }
      function nearBottom(el) {
        return el.clientHeight === 0 || el.scrollHeight - el.scrollTop - el.clientHeight < 40;
      }
      function scrollToEnd() {
        var el = consoleBox();
        if (el && followOn()) { el.scrollTop = el.scrollHeight; }
      }
      function updateCount() {
        var el = consoleBox();
        var counter = document.querySelector('.gdsp-console-count');
        if (el && counter) { counter.textContent = el.childElementCount.toLocaleString() + ' lines'; }
      }
      function appendEntries(msg) {
        var el = consoleBox();
        if (!el || !msg || !msg.entries) { return; }
        var follow = nearBottom(el);
        var frag = document.createDocumentFragment();
        for (var i = 0; i < msg.entries.length; i++) {
          var entry = msg.entries[i];
          var line = document.createElement('div');
          line.className = 'cl cl-' + (entry.t || 'out');
          line.textContent = entry.x;
          frag.appendChild(line);
        }
        el.appendChild(frag);
        var extra = el.childElementCount - MAX_LINES;
        while (extra-- > 0) { el.removeChild(el.firstChild); }
        updateCount();
        if (follow || followOn()) { scrollToEnd(); }
      }

      // ---------------- live progress (Run Log page) ----------------
      function formatElapsed(ms) {
        var s = Math.max(0, Math.floor(ms / 1000));
        var h = Math.floor(s / 3600), m = Math.floor((s % 3600) / 60), sec = s % 60;
        var pad = function(n) { return (n < 10 ? '0' : '') + n; };
        return (h > 0 ? h + ':' + pad(m) : m) + ':' + pad(sec);
      }
      function setField(id, value) {
        if (value === undefined || value === null) { return; }
        var el = document.getElementById(id);
        if (el) { el.textContent = String(value); }
      }
      function renderDetail() {
        var parts = [];
        if (detailStep) { parts.push(detailStep); }
        if (detailActivity) { parts.push(detailActivity); }
        if (detailElapsed) { parts.push(detailElapsed); }
        setField('gdsp_rl_detail', parts.length ? parts.join('\n') : 'No analysis is currently running.');
      }
      function setElapsed(ms) {
        detailElapsed = 'Elapsed ' + formatElapsed(ms);
        renderDetail();
      }
      function sidebarRunLogLink() {
        return $('.sidebar-menu a[data-value="run_log"]').first();
      }
      function runLogBadge(state, percent) {
        var link = sidebarRunLogLink();
        if (!link.length) { return; }
        var badge = link.find('.gdsp-runlog-badge');
        if (!badge.length) {
          badge = $('<span class="gdsp-runlog-badge" aria-hidden="true"></span>');
          var holder = link.children('span').first();
          (holder.length ? holder : link).append(badge);
        }
        badge.removeClass('done failed');
        if (state === 'running') { badge.text(Math.floor(percent) + '%'); }
        else if (state === 'completed') { badge.addClass('done').text('done'); }
        else if (state === 'cancelled') { badge.addClass('failed').text('stopped'); }
        else if (state === 'failed') { badge.addClass('failed').text('failed'); }
        badge.show();
      }

      // ---------------- cancel running analysis ----------------
      function setCancelButton(running) {
        var btn = $('#gdsp_cancel_run');
        if (!btn.length) { return; }
        if (!running) { cancelPending = false; }
        btn.prop('disabled', !running || cancelPending || !cancelUrl);
        btn.find('.gdsp-cancel-label').text(cancelPending ? 'Cancelling...' : 'Cancel running analysis');
        if (!running) { $('.gdsp-cancel-note').text(''); }
      }
      function requestCancel() {
        if (!cancelUrl || progressState !== 'running' || cancelPending) { return; }
        cancelPending = true;
        setCancelButton(true);
        $('.gdsp-cancel-note').text('Cancel requested: the run stops at the next safe point (a single long calculation finishes first). Previous results are kept.');
        var url = cancelUrl + (cancelUrl.indexOf('?') === -1 ? '?' : '&') + 't=' + Date.now();
        var done = function() {};
        var failed = function() {
          cancelPending = false;
          setCancelButton(progressState === 'running');
          $('.gdsp-cancel-note').text('The cancel request could not be sent; try again.');
        };
        if (window.fetch) {
          window.fetch(url, { method: 'POST', cache: 'no-store', credentials: 'same-origin' })
            .then(function(r) { if (!r.ok) { failed(); } else { done(); } }, failed);
        } else {
          $.ajax({ url: url, type: 'POST', cache: false, success: done, error: failed });
        }
      }
      function updateProgress(msg) {
        var panels = $('.gdsp-run-progress');
        var state = msg.state || 'running';
        var percent = Math.max(0, Math.min(100, Number(msg.percent) || 0));
        if (msg.run !== progressRun) { progressRun = msg.run; }
        progressState = state;
        panels.attr('data-state', state);
        var bar = panels.find('.gdsp-rp-bar');
        bar.removeClass('progress-bar-info progress-bar-success progress-bar-danger progress-bar-striped active');
        if (state === 'running') { bar.addClass('progress-bar-striped active'); }
        else if (state === 'completed') { bar.addClass('progress-bar-success'); }
        else if (state === 'failed' || state === 'cancelled') { bar.addClass('progress-bar-danger'); }
        else { bar.addClass('progress-bar-info'); }
        bar.css('width', percent + '%').attr('aria-valuenow', Math.floor(percent)).text(Math.floor(percent) + '%');
        setCancelButton(state === 'running');

        setField('gdsp_rl_status', state === 'running' ? 'Running' : (state === 'completed' ? 'Completed' :
          (state === 'cancelled' ? 'Cancelled' : (state === 'failed' ? 'Failed' : 'Idle'))));
        if (msg.title) { setField('gdsp_rl_action', msg.title); }
        var stepText = msg.step_label || '';
        if (state === 'running' && msg.steps > 0 && msg.step > 0) {
          stepText = 'Step ' + msg.step + ' of ' + msg.steps + ': ' + stepText;
        }
        detailStep = stepText;
        detailActivity = msg.activity || '';
        runLogBadge(state, percent);

        if (state === 'running') {
          progressClientStart = Date.now() - (Number(msg.elapsed_ms) || 0);
          setElapsed(Number(msg.elapsed_ms) || 0);
          if (progressTimer === null) {
            progressTimer = window.setInterval(function() {
              if (progressClientStart !== null) { setElapsed(Date.now() - progressClientStart); }
            }, 1000);
          }
        } else {
          if (progressTimer !== null) { window.clearInterval(progressTimer); progressTimer = null; }
          progressClientStart = null;
          setElapsed(Number(msg.elapsed_ms) || 0);
        }
      }
      // Section / action / start and finish times / parameters of the run
      function updateRunMeta(msg) {
        if (!msg) { return; }
        setField('gdsp_rl_section', msg.section);
        setField('gdsp_rl_action', msg.action);
        setField('gdsp_rl_status', msg.status);
        setField('gdsp_rl_started', msg.started);
        setField('gdsp_rl_finished', msg.finished);
        setField('gdsp_rl_params', msg.params);
      }

      // ---------------- navigation logging ----------------
      function tabLabel(link) {
        var clone = link.clone();
        clone.find('.gdsp-runlog-badge, .pull-right-container').remove();
        var text = $.trim(clone.text());
        if (link.closest('.sidebar-menu').length) { return text || $.trim(link.attr('data-value') || ''); }
        return $.trim(link.attr('data-value') || text);
      }
      function tabPath(link) {
        var path = [tabLabel(link)];
        if (link.closest('.sidebar-menu').length) {
          var tree = link.closest('.treeview-menu').closest('li');
          if (tree.length) {
            var group = $.trim(tree.children('a').first().children('span').first().text());
            if (group) { path.unshift(group); }
          }
          return path;
        }
        var pane = link.closest('.tab-pane');
        var guard = 0;
        while (pane.length && guard++ < 12) {
          var id = pane.attr('id');
          if (id) {
            var parentLink = $('a[data-toggle="tab"][href="#' + id + '"], a[data-bs-toggle="tab"][href="#' + id + '"]').first();
            if (parentLink.length) { path.unshift(tabLabel(parentLink)); }
          }
          pane = pane.parent().closest('.tab-pane');
        }
        return path;
      }

      function register() {
        if (!(window.Shiny && typeof window.Shiny.addCustomMessageHandler === 'function')) {
          window.setTimeout(register, 100);
          return;
        }
        window.Shiny.addCustomMessageHandler('gdsp-console-append', appendEntries);
        window.Shiny.addCustomMessageHandler('gdsp-run-progress', updateProgress);
        window.Shiny.addCustomMessageHandler('gdsp-run-meta', updateRunMeta);
        window.Shiny.addCustomMessageHandler('gdsp-cancel-url', function(m) {
          cancelUrl = (m && m.url) ? m.url : null;
          setCancelButton(progressState === 'running');
        });
      }
      register();
      $(document).on('click', '#gdsp_cancel_run', requestCancel);

      $(document).on('shown.bs.tab', 'a[data-toggle="tab"], a[data-bs-toggle="tab"]', function(e) {
        var link = $(e.target);
        var isRunLog = link.attr('data-value') === 'run_log' || tabLabel(link) === 'Run Log';
        if (isRunLog) { window.setTimeout(scrollToEnd, 50); }
        if (window.Shiny && typeof window.Shiny.setInputValue === 'function') {
          window.Shiny.setInputValue('gdsp_nav_event', { path: tabPath(link), nonce: Date.now() }, { priority: 'event' });
        }
      });
      $(document).on('change', '.gdsp-console-follow', scrollToEnd);
      $(document).on('change', '.gdsp-console-wrap', function() {
        $('#gdsp_live_console').toggleClass('nowrap', !this.checked);
      });
      $(document).on('change', '.gdsp-console-filter', function() {
        var el = $('#gdsp_live_console');
        el.removeClass('filter-actions filter-commands filter-issues');
        if (this.value !== 'all') { el.addClass('filter-' + this.value); }
        scrollToEnd();
      });
      $(document).on('click', '.gdsp-console-clear', function() {
        var el = consoleBox();
        if (el) { el.innerHTML = ''; updateCount(); }
      });
    })();
  )---"

  shiny::tagList(
    shiny::tags$style(shiny::HTML(css)),
    shiny::tags$script(shiny::HTML(js))
  )
}
