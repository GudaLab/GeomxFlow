# =============================================================================
# scripts/server_dashboard.R  (GeomxFlow)
# Server logic of the VisiumFlow-style dashboard:
#   * sidebar navigation (Home buttons, keeping input$analysis_tabs in step
#     with the open page so the older tab-based code keeps working)
#   * "Download as csv" and "Download plot" on every results box
#   * Run Log page: Current Run / Progress fields, Shiny progress
#     notification, the Run History table and "Cancel running analysis"
#     (a cancelled run keeps the previous results)
#   * Bulk Downloads page (as XeniumFlow and TetonFlow): prepare-then-download
#     results ZIP with progress, the Included Analysis Sections table, the
#     processed GeoMx object (.rds) and the export inventory
#   * Session Info download
# Sourced at the end of server() in server.R with local = TRUE, so it shares
# input/output/session, rv and the helper functions defined in server.R.
# =============================================================================

# ---------------------------------------------------------------------------
# Navigation
# ---------------------------------------------------------------------------
gdsp_select_page <- function(tab) {
  if (is.character(tab) && length(tab) == 1L && !is.na(tab) && nzchar(tab)) {
    shinydashboard::updateTabItems(session, "menu_tabs", selected = tab)
  }
  invisible(tab)
}

# input$analysis_tabs = title of the open analysis step ("" on other pages),
# exactly what the old Analysis tabset used to report.
observeEvent(input$menu_tabs, {
  session$sendCustomMessage("gdsp_set_input", list(id = "analysis_tabs", value = gdsp_legacy_for_tab(input$menu_tabs)))
}, ignoreInit = FALSE, priority = 200)

observeEvent(input$home_go_start, gdsp_select_page("setup"), ignoreInit = TRUE)
observeEvent(input$home_go_manual, gdsp_select_page("manual"), ignoreInit = TRUE)
observeEvent(input$home_go_example, {
  shiny::updateRadioButtons(session, "setup_data_source", selected = "example")
  gdsp_select_page("setup")
}, ignoreInit = TRUE)
observeEvent(input$home_go_spatial, {
  if (is.null(rv$import)) {
    gdsp_select_page("setup")
    shiny::showNotification("Load the GeoMx data on the Data Upload page first; the Spatial Analysis pages open after that.", type = "message")
  } else {
    gdsp_select_page(if (isTRUE(overlay_step_available())) "overlay" else "roi")
  }
}, ignoreInit = TRUE)

# ---------------------------------------------------------------------------
# Run History (Run Log page) and live run details
# ---------------------------------------------------------------------------
gdsp_run_history <- shiny::reactiveValues(
  entries = data.frame(
    run_id = character(), started_at = character(), finished_at = character(), section = character(),
    action = character(), status = character(), parameters = character(), message = character(),
    stringsAsFactors = FALSE
  )
)
gdsp_run_store <- new.env(parent = emptyenv())
gdsp_run_store$counter <- 0L
gdsp_run_store$params <- character()

gdsp_run_now <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

gdsp_history_add <- function(section, action, status = "Running", parameters = "", message = "Run started.") {
  gdsp_run_store$counter <- gdsp_run_store$counter + 1L
  run_id <- sprintf("run_%03d", gdsp_run_store$counter)
  entry <- data.frame(
    run_id = run_id, started_at = gdsp_run_now(), finished_at = "", section = section, action = action,
    status = status, parameters = parameters, message = message, stringsAsFactors = FALSE
  )
  gdsp_run_history$entries <- rbind(entry, shiny::isolate(gdsp_run_history$entries))
  run_id
}

gdsp_history_update <- function(run_id, status, message = NULL, parameters = NULL) {
  entries <- shiny::isolate(gdsp_run_history$entries)
  idx <- match(run_id, entries$run_id)
  if (is.na(idx)) return(invisible(NULL))
  entries$status[idx] <- status
  entries$finished_at[idx] <- gdsp_run_now()
  if (!is.null(message)) entries$message[idx] <- message
  if (!is.null(parameters) && nzchar(parameters)) entries$parameters[idx] <- parameters
  gdsp_run_history$entries <- entries
  invisible(entries[idx, , drop = FALSE])
}

gdsp_send_run_meta <- function(...) {
  meta <- list(...)
  meta <- meta[!vapply(meta, is.null, logical(1))]
  tryCatch(session$sendCustomMessage("gdsp-run-meta", meta), error = function(e) NULL)
  invisible(NULL)
}

# Sidebar group of the step a run button produces
# Page of a run, named as in the sidebar menu (Run History "Section" and the
# bottom-right progress message "<Page> - <Action>", as in XeniumFlow).
gdsp_run_section <- function(targets) {
  targets <- as.character(targets %||% character())
  if (length(targets) > 1L) return("Full Workflow")
  tab <- c(import = "setup", qc = "qc", segment = "segment", norm = "norm", cluster = "cluster", de = "de",
           goi = "goi", overlay = "overlay", roi = "roi", deconv = "deconv", activity = "activity",
           pathway = "pathway", gsea = "gsea", go = "go")[targets[1]]
  if (is.na(tab)) return("GeoMx Analysis")
  label <- GDSP_TAB_MAP$label[match(tab, GDSP_TAB_MAP$tab)]
  if (is.na(label) || !nzchar(label)) "GeoMx Analysis" else label
}

# The parameters each step logs are also shown live under "Latest selected
# parameters" and kept with the run in the Run History.
gdsp_base_append_param_log <- append_param_log
append_param_log <- function(label, params) {
  out <- gdsp_base_append_param_log(label, params)
  params <- params %||% list()
  block <- if (length(params) == 0) {
    paste0(label, ": no parameters")
  } else {
    values <- vapply(names(params), function(nm) format_log_value(params[[nm]]), character(1))
    paste0(label, ":\n", paste0("  ", names(params), " = ", values, collapse = "\n"))
  }
  gdsp_run_store$params <- c(gdsp_run_store$params, block)
  gdsp_send_run_meta(params = paste(gdsp_run_store$params, collapse = "\n"))
  invisible(out)
}

# Results a run may clear before recomputing them (Spatial overlay, ROI, the
# full workflow). When the run is cancelled, every one of them that was set
# before the run and is empty now is put back: previous results are kept.
GDSP_RUN_RESULT_KEYS <- c(
  "staged", "import", "qc", "segment", "norm", "cluster", "de", "goi", "overlay", "roi",
  "deconv", "activity", "pathway", "gsea", "go", "pathway_params_used", "gsea_params_used", "go_params_used"
)

gdsp_restore_after_cancel <- function(snapshot) {
  restored <- character()
  for (key in names(snapshot)) {
    if (!is.null(snapshot[[key]]) && is.null(shiny::isolate(rv[[key]]))) {
      rv[[key]] <- snapshot[[key]]
      restored <- c(restored, key)
    }
  }
  if (length(restored)) {
    tryCatch(rebuild_registries(), error = function(e) NULL)
  }
  invisible(restored)
}

# Every run* button goes through with_live_console(). This wrapper adds the
# Run History entry, the Current Run fields and Shiny's progress notification
# (bottom-right corner, as in VisiumFlow), which follows the live progress.
# "Cancel running analysis" (Run Log page) ends the run as Cancelled.
gdsp_base_with_live_console <- with_live_console
with_live_console <- function(title, targets, expr) {
  section <- gdsp_run_section(targets)
  gdsp_run_store$params <- character()
  snapshot <- shiny::isolate(stats::setNames(lapply(GDSP_RUN_RESULT_KEYS, function(key) rv[[key]]), GDSP_RUN_RESULT_KEYS))
  run_id <- gdsp_history_add(section, title)
  gdsp_send_run_meta(
    section = section, action = title, status = "Running", started = gdsp_run_now(), finished = "",
    params = "No parameters captured yet."
  )

  notice <- tryCatch({
    p <- shiny::Progress$new(session, min = 0, max = 100)
    p$set(message = paste(section, title, sep = " - "), detail = "Initializing analysis...", value = 0)
    p
  }, error = function(e) NULL)

  run_console$progress_hook <- function(state, percent, step, steps, step_label, activity, title) {
    if (is.null(notice)) return(invisible(NULL))
    detail <- step_label %||% ""
    if (identical(state, "running") && isTRUE(steps > 0) && isTRUE(step > 0)) {
      detail <- sprintf("Step %d of %d: %s", step, steps, detail)
    }
    if (nzchar(activity %||% "")) {
      detail <- paste0(detail, " | ", activity)
    }
    if (nchar(detail) > 160) detail <- paste0(substr(detail, 1, 157), "...")
    tryCatch(notice$set(value = percent, detail = detail), error = function(e) NULL)
    invisible(NULL)
  }

  on.exit({
    run_console$progress_hook <- NULL
    if (!is.null(notice)) tryCatch(notice$close(), error = function(e) NULL)
    p <- gdsp_progress_state(run_console)
    cancelled <- isTRUE(p$cancelled)
    failed <- !cancelled && isTRUE(p$failed)
    status <- if (cancelled) "Cancelled" else if (failed) "Failed" else "Completed"
    message_text <- if (cancelled) {
      "Cancelled by the user; previous results are kept."
    } else if (failed) {
      p$fail_message %||% "Run failed."
    } else {
      "Completed successfully."
    }
    if (cancelled) {
      restored <- gdsp_restore_after_cancel(snapshot)
      if (length(restored)) {
        append_log(paste0(title, " cancelled; previous results restored: ", paste(restored, collapse = ", "), "."))
      } else {
        append_log(paste0(title, " cancelled by the user; previous results are kept."))
      }
      tryCatch(
        shiny::showNotification(paste(title, "was cancelled. Previous results are kept."), type = "warning", duration = 8),
        error = function(e) NULL
      )
    }
    params_text <- paste(gdsp_run_store$params, collapse = "\n")
    gdsp_history_update(run_id, status, message_text, if (nzchar(params_text)) params_text else "No parameters logged.")
    gdsp_send_run_meta(status = status, finished = gdsp_run_now())
    gdsp_release_after_run(snapshot)
  }, add = TRUE)

  gdsp_base_with_live_console(title, targets, expr)
}

# Memory (scripts/davis_common.R): the new results let go of what only their
# figures kept (the local variables of the pipeline that drew them), then the
# memory of the run goes back to the system (garbage collection, then on Linux
# malloc_trim) and the Run Log says how much this R session now uses.
gdsp_server_env <- environment()
gdsp_release_after_run <- function(snapshot) {
  if (!exists("davis_release_memory", mode = "function")) return(invisible(FALSE))
  for (key in GDSP_RUN_RESULT_KEYS) {
    value <- shiny::isolate(rv[[key]])
    if (!is.null(value) && !identical(value, snapshot[[key]])) {
      try(davis_drop_hidden_copies(value, keep_envs = list(gdsp_server_env)), silent = TRUE)
    }
  }
  later::later(function() {
    if (isTRUE(tryCatch(session$isClosed(), error = function(e) FALSE))) return(invisible())
    davis_release_memory(log = function(text) {
      gdsp_console_event(paste("[Memory]", text), type = "info", logger = run_console)
    })
  }, 2)
  invisible(TRUE)
}
if (exists("davis_release_on_session_end", mode = "function")) davis_release_on_session_end(session)

gdsp_selected_history_entry <- shiny::reactive({
  entries <- gdsp_run_history$entries
  if (!nrow(entries)) return(NULL)
  selected <- input$run_history_table_rows_selected
  if (length(selected)) entries[selected[1], , drop = FALSE] else entries[1, , drop = FALSE]
})

output$run_history_table <- DT::renderDT({
  entries <- gdsp_run_history$entries[, c("run_id", "started_at", "finished_at", "section", "action", "status", "message"), drop = FALSE]
  DT::datatable(entries, rownames = FALSE, selection = "single", options = list(scrollX = TRUE, pageLength = 10))
})

output$run_history_selected_params <- shiny::renderText({
  entry <- gdsp_selected_history_entry()
  if (is.null(entry)) "No run has been logged yet." else entry$parameters[[1]]
})

output$run_history_selected_message <- shiny::renderText({
  entry <- gdsp_selected_history_entry()
  if (is.null(entry)) "No run has been logged yet." else entry$message[[1]]
})

output$download_run_history <- gdsp_download_handler(
  filename = function() paste0("GeomxFlow_run_log_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".csv"),
  content = function(file) utils::write.csv(shiny::isolate(gdsp_run_history$entries), file, row.names = FALSE)
)

# ---------------------------------------------------------------------------
# Tables and figures of every page: "Download as csv" / "Download plot"
# ---------------------------------------------------------------------------
gdsp_clamp <- function(x, lo, hi, default) {
  x <- suppressWarnings(as.numeric(x %||% default))
  if (!length(x) || !is.finite(x[1])) x <- default
  max(lo, min(hi, x[1]))
}

gdsp_result_sources <- list(
  setup = list(tables = function() rv$import$tables, plots = NULL),
  qc = list(tables = function() rv$qc$tables, plots = function() rv$qc$plots),
  segment = list(tables = function() rv$segment$tables, plots = function() rv$segment$plots),
  norm = list(tables = function() rv$norm$tables, plots = function() rv$norm$plots),
  cluster = list(tables = function() rv$cluster$tables, plots = function() rv$cluster$plots),
  de = list(tables = function() rv$de$tables, plots = function() rv$de$plots),
  goi = list(tables = function() rv$goi$tables, plots = function() rv$goi$plots),
  overlay = list(tables = function() rv$overlay$tables, plots = function() filtered_overlay_plots(rv$overlay$plots)),
  roi = list(tables = function() rv$roi$tables, plots = function() rv$roi$plots),
  deconv = list(tables = function() rv$deconv$tables, plots = function() rv$deconv$plots),
  activity = list(tables = function() rv$activity$tables, plots = function() rv$activity$plots),
  pathway = list(tables = function() rv$pathway$tables, plots = NULL),
  gsea = list(tables = function() rv$gsea$tables, plots = NULL),
  go = list(tables = function() rv$go$tables, plots = NULL)
)

# CSV download of one table
gdsp_wire_table_download <- function(download_id, get_table, get_name) {
  output[[download_id]] <- gdsp_download_handler(
    filename = function() {
      paste0(safe_file_stem(get_name() %||% "table", max_chars = 55L, fallback = "table"), ".csv")
    },
    content = function(file) {
      df <- get_table()
      if (is.null(df)) {
        stop("No table is available for download yet. Run this step first.", call. = FALSE)
      }
      nm <- get_name() %||% ""
      utils::write.csv(df, file, row.names = isTRUE(table_uses_rownames(nm)))
    }
  )
}

# "Download plot": dialog with height, width, resolution and format, then the file
gdsp_wire_plot_download <- function(key, get_entry, get_name, button_id = paste0("download_", key, "_plot")) {
  dl_id <- paste0(key, "_plot_downloadoutput")
  observeEvent(input[[button_id]], {
    entry <- get_entry()
    if (is.null(entry)) {
      shiny::showNotification("No figure is available for download yet. Run this step first.", type = "warning")
      return(invisible(NULL))
    }
    shiny::showModal(shiny::modalDialog(
      title = shiny::strong(paste("Download", get_name() %||% "plot")),
      shiny::numericInput(paste0(key, "_plot_height"), label = shiny::h5("Figure height (up to 49 inches)"), value = entry$height %||% 6, min = 1, max = 49, width = "300px"),
      shiny::numericInput(paste0(key, "_plot_width"), label = shiny::h5("Figure width (up to 49 inches)"), value = entry$width %||% 8, min = 1, max = 49, width = "300px"),
      shiny::numericInput(paste0(key, "_plot_dpi"), label = shiny::h5("Figure resolution (dpi: 72 to 600)"), value = 300, min = 72, max = 600, width = "300px"),
      shiny::selectInput(paste0(key, "_plot_type"), label = "Image format", choices = IMAGE_FORMAT_CHOICES, selected = ".jpg", width = "300px"),
      shinyWidgets::downloadBttn(dl_id, "Download", style = "unite", color = "primary"),
      size = "s",
      easyClose = TRUE
    ))
  }, ignoreInit = TRUE)

  output[[dl_id]] <- gdsp_download_handler(
    filename = function() {
      paste0(safe_file_stem(get_name() %||% "figure", max_chars = 90L, fallback = "figure"), input[[paste0(key, "_plot_type")]] %||% ".jpg")
    },
    content = function(file) {
      entry <- get_entry()
      if (is.null(entry)) {
        stop("No figure is available for download yet. Run this step first.", call. = FALSE)
      }
      save_plot_entry(
        plot_entry = entry,
        filename = file,
        ext = input[[paste0(key, "_plot_type")]] %||% ".jpg",
        width = gdsp_clamp(input[[paste0(key, "_plot_width")]], 1, 49, entry$width %||% 8),
        height = gdsp_clamp(input[[paste0(key, "_plot_height")]], 1, 49, entry$height %||% 6),
        res = gdsp_clamp(input[[paste0(key, "_plot_dpi")]], 72, 600, 300)
      )
    }
  )
}

invisible(lapply(names(gdsp_result_sources), function(key) {
  src <- gdsp_result_sources[[key]]
  table_name <- function() first_or_current(input[[paste0(key, "_table_choice")]], names(src$tables() %||% list()))
  gdsp_wire_table_download(
    paste0("download_", key, "_table"),
    get_table = function() {
      nm <- table_name()
      if (length(nm) == 0) NULL else (src$tables() %||% list())[[nm]]
    },
    get_name = table_name
  )
  if (is.function(src$plots)) {
    plot_name <- function() first_or_current(input[[paste0(key, "_plot_choice")]], names(src$plots() %||% list()))
    gdsp_wire_plot_download(
      key,
      get_entry = function() {
        nm <- plot_name()
        if (length(nm) == 0) NULL else (src$plots() %||% list())[[nm]]
      },
      get_name = plot_name
    )
  }
}))

# Setup page: annotation preview, Sankey plot and Sankey counts
gdsp_wire_table_download("download_annotation_preview", function() rv$annotation_preview, function() "Annotation Preview")
gdsp_wire_table_download("download_sankey_table", function() rv$sankey$table, function() "Sankey Counts")
gdsp_wire_plot_download("sankey", function() rv$sankey$plot, function() "Annotation Sankey")

# ---------------------------------------------------------------------------
# Bulk Downloads page (laid out as XeniumFlow and TetonFlow)
#   * "Download completed results ZIP" prepares the ZIP with live progress
#     (this page, the Run Log and the bottom-right notification); the hidden
#     "Download ZIP" link is then shown and clicked, so the browser download
#     starts by itself. "Cancel running analysis" on the Run Log page stops it.
#   * "Prepare and download .rds object": the processed GeoMx object.
#   * A prepared file is dropped when a result or the image settings change.
# ---------------------------------------------------------------------------
gdsp_bulk_store <- new.env(parent = emptyenv())
gdsp_bulk_store$run_id <- NULL
gdsp_bulk_store$notice <- NULL
gdsp_bulk_store$started <- NULL
gdsp_bulk_store$last_pct <- 0
gdsp_bulk_store$busy <- FALSE
gdsp_bulk_store$zip <- NULL      # prepared results ZIP
gdsp_bulk_store$object <- NULL   # prepared .rds object
gdsp_bulk_store$items_total <- 0L
gdsp_bulk_store$items_done <- 0L
gdsp_bulk_store$section <- ""
gdsp_bulk_store$dir <- file.path(
  tempdir(),
  paste0("GeomxFlow_downloads_", substr(gsub("[^A-Za-z0-9]", "", as.character(session$token %||% "local")), 1, 12))
)
dir.create(gdsp_bulk_store$dir, recursive = TRUE, showWarnings = FALSE)
session$onSessionEnded(function() unlink(gdsp_bulk_store$dir, recursive = TRUE, force = TRUE))
gdsp_bulk_notes <- shiny::reactiveValues(zip = NULL, object = NULL)

gdsp_bulk_zip_name <- function() paste0("GeomxFlow_results_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip")

gdsp_format_size <- function(path) {
  size <- suppressWarnings(file.info(path)$size)
  if (!length(size) || !is.finite(size)) return("size unknown")
  if (size >= 1024^3) sprintf("%.2f GB", size / 1024^3) else if (size >= 1024^2) sprintf("%.1f MB", size / 1024^2) else sprintf("%.0f kB", max(1, size / 1024))
}

# Shows / hides the hidden download link of a prepared file and, once it is
# ready, clicks it so the browser download starts (www JS in helpers_dashboard.R).
gdsp_bulk_download_link <- function(id, show = TRUE, click = FALSE) {
  tryCatch(
    session$sendCustomMessage("gdsp-download-link", list(id = id, show = isTRUE(show), click = isTRUE(click))),
    error = function(e) NULL
  )
  invisible(NULL)
}

gdsp_bulk_invalidate <- function(what = c("zip", "object")) {
  for (w in what) {
    f <- gdsp_bulk_store[[w]]
    if (!is.null(f) && file.exists(f)) unlink(f, force = TRUE)
    gdsp_bulk_store[[w]] <- NULL
    gdsp_bulk_notes[[w]] <- NULL
  }
  if ("zip" %in% what) gdsp_bulk_download_link("download_all_results", show = FALSE)
  if ("object" %in% what) gdsp_bulk_download_link("download_object", show = FALSE)
  invisible(NULL)
}

# The bulk ZIP reports its progress through set_bulk_download_progress(); this
# wrapper also feeds the Run Log (Current Run, progress bar, Run History) and
# Shiny's progress notification.
gdsp_base_set_bulk_download_progress <- set_bulk_download_progress
set_bulk_download_progress <- function(active = FALSE, percent = 0, text = "", complete = FALSE, error = FALSE, cancelled = FALSE) {
  gdsp_base_set_bulk_download_progress(active = active, percent = percent, text = text, complete = complete, error = error, cancelled = cancelled)
  pct <- gdsp_clamp(percent, 0, 100, 0)
  action <- "Download completed tables and figures"

  if (isTRUE(active) && is.null(gdsp_bulk_store$run_id)) {
    params_text <- paste0(
      "image_format = ", shiny::isolate(input$bulk_image_format %||% ".jpg"),
      "\nimage_dpi = ", shiny::isolate(input$bulk_image_dpi %||% 300)
    )
    gdsp_bulk_store$run_id <- gdsp_history_add("Bulk Download", action, parameters = params_text, message = "Preparing bulk ZIP download.")
    gdsp_bulk_store$started <- Sys.time()
    gdsp_send_run_meta(section = "Bulk Download", action = action, status = "Running", started = gdsp_run_now(), finished = "", params = params_text)
    gdsp_bulk_store$notice <- tryCatch({
      p <- shiny::Progress$new(session, min = 0, max = 100)
      p$set(message = "Bulk Downloads - Prepare results ZIP", detail = "Preparing bulk download workspace...", value = 0)
      p
    }, error = function(e) NULL)
  }
  if (isTRUE(active)) gdsp_bulk_store$last_pct <- pct

  if (!is.null(gdsp_bulk_store$run_id)) {
    state <- if (isTRUE(cancelled)) "cancelled" else if (isTRUE(error)) "failed" else if (isTRUE(complete)) "completed" else "running"
    elapsed <- round(1000 * as.numeric(difftime(Sys.time(), gdsp_bulk_store$started %||% Sys.time(), units = "secs")))
    tryCatch(session$sendCustomMessage("gdsp-run-progress", list(
      run = gdsp_bulk_store$run_id, state = state, title = action,
      percent = if (identical(state, "completed")) 100 else pct,
      step = 0, steps = 0, step_label = text %||% "", activity = "", elapsed_ms = elapsed
    )), error = function(e) NULL)
    if (!is.null(gdsp_bulk_store$notice)) {
      tryCatch(gdsp_bulk_store$notice$set(value = pct, detail = text %||% ""), error = function(e) NULL)
    }
  }

  if ((isTRUE(complete) || isTRUE(error) || isTRUE(cancelled)) && !is.null(gdsp_bulk_store$run_id)) {
    status <- if (isTRUE(cancelled)) "Cancelled" else if (isTRUE(error)) "Failed" else "Completed"
    gdsp_history_update(gdsp_bulk_store$run_id, status, text)
    gdsp_send_run_meta(status = status, finished = gdsp_run_now())
    if (!is.null(gdsp_bulk_store$notice)) tryCatch(gdsp_bulk_store$notice$close(), error = function(e) NULL)
    gdsp_bulk_store$run_id <- NULL
    gdsp_bulk_store$notice <- NULL
    gdsp_bulk_store$started <- NULL
  }
  invisible(NULL)
}

# Progress while the ZIP is written (write_grouped_results_bundle()): per tab,
# and per file inside a tab. Every file is also a "Cancel running analysis"
# safe point.
gdsp_bulk_section_progress <- function(i, n, name) {
  n <- max(1L, as.integer(n))
  if (i > n) {
    set_bulk_download_progress(active = TRUE, percent = 92, text = "Compressing ZIP file...")
  } else {
    gdsp_bulk_store$section <- sprintf("%s (%d of %d)", name, i, n)
    done <- gdsp_bulk_store$items_done
    total <- max(1L, gdsp_bulk_store$items_total)
    set_bulk_download_progress(
      active = TRUE,
      percent = 10 + 80 * min(1, done / total),
      text = sprintf("Exporting %s...", gdsp_bulk_store$section)
    )
  }
  gdsp_cancel_point(run_console)
}

gdsp_bulk_item_done <- function() {
  gdsp_bulk_store$items_done <- gdsp_bulk_store$items_done + 1L
  done <- gdsp_bulk_store$items_done
  total <- max(1L, gdsp_bulk_store$items_total)
  set_bulk_download_progress(
    active = TRUE,
    percent = 10 + 80 * min(1, done / total),
    text = sprintf("Exporting %s: file %d of %d...", gdsp_bulk_store$section, done, total)
  )
  gdsp_cancel_point(run_console)
}

gdsp_history_csv_text <- function() {
  entries <- shiny::isolate(gdsp_run_history$entries)
  paste(utils::capture.output(utils::write.csv(entries, row.names = FALSE)), collapse = "\n")
}

# What each tab contributes to the ZIP (names only: nothing is drawn here).
gdsp_bulk_contents <- shiny::reactive({
  input$refresh_bulk_download_table
  input$bulk_all_styles
  nms <- function(x) names(x %||% list()) %||% character()
  lab <- function(tab) GDSP_TAB_MAP$label[match(tab, GDSP_TAB_MAP$tab)]
  setup_tables <- unique(c(
    if (!is.null(rv$annotation_preview)) "Annotation Preview",
    if (!is.null(rv$sankey)) "Sankey Counts",
    nms(rv$import$tables)
  ))
  setup_plots <- unique(c(if (!is.null(rv$sankey)) "Annotation Sankey", nms(rv$import$plots)))
  out <- list()
  out[[lab("setup")]] <- list(tables = setup_tables, figures = setup_plots)
  for (key in c("qc", "segment", "norm", "cluster", "de", "goi")) {
    out[[lab(key)]] <- list(tables = nms(rv[[key]]$tables), figures = nms(rv[[key]]$plots))
  }
  out[[lab("overlay")]] <- list(tables = nms(rv$overlay$tables), figures = nms(filtered_overlay_plots(rv$overlay$plots)))
  for (key in c("roi", "deconv")) {
    out[[lab(key)]] <- list(tables = nms(rv[[key]]$tables), figures = nms(rv[[key]]$plots))
  }
  for (key in c("go", "gsea", "pathway")) {
    out[[lab(key)]] <- list(tables = nms(rv[[key]]$tables),
                            figures = c(nms(rv[[key]]$plots), gdsp_enrich_bulk_names(key)))
  }
  out[[lab("activity")]] <- list(tables = nms(rv$activity$tables), figures = nms(rv$activity$plots))
  out[["Run Log"]] <- list(files = c("run-log.csv", "workflow-log.txt"))
  out[["Session Info"]] <- list(files = "session-info.txt")
  out
})

# Included Analysis Sections: one row per tab, with its ZIP folder.
gdsp_bulk_summary_rows <- shiny::reactive({
  contents <- gdsp_bulk_contents()
  folders <- gdsp_bundle_folder_names(names(contents))
  overlay_ok <- isTRUE(tryCatch(overlay_step_available(), error = function(e) FALSE))
  rows <- lapply(names(contents), function(nm) {
    x <- contents[[nm]]
    n_tab <- length(x$tables)
    n_fig <- length(x$figures)
    always <- nm %in% c("Run Log", "Session Info")
    status <- if (always) {
      "Always included"
    } else if (n_tab + n_fig > 0) {
      "Results available"
    } else if (identical(nm, GDSP_TAB_MAP$label[GDSP_TAB_MAP$tab == "overlay"]) && !overlay_ok) {
      "Unavailable (no OME-TIFF image)"
    } else {
      "Not run yet"
    }
    data.frame(
      Section = nm, Folder = unname(folders[[nm]]), Status = status,
      Tables = if (identical(nm, "Run Log")) 1L else n_tab, Figures = n_fig,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
})

output$bulk_download_summary <- shiny::renderText({
  rows <- gdsp_bulk_summary_rows()
  done <- rows[rows$Status == "Results available", , drop = FALSE]
  if (!nrow(done)) {
    return("No completed analyses are available for bulk download yet.\nThe ZIP always includes EXPORT_LOG.txt, RUN_REPORT.txt, CONSOLE_LOG.txt, Run Log/run-log.csv and Session Info/session-info.txt.")
  }
  paste0(
    nrow(done), " section(s) with results: ", sum(done$Tables), " table(s) and ",
    sum(done$Figures), " figure(s) in the selected image format.",
    "\nThe ZIP also includes EXPORT_LOG.txt, RUN_REPORT.txt (the settings each step ran with), CONSOLE_LOG.txt, Run Log/run-log.csv and Session Info/session-info.txt."
  )
})

output$bulk_download_table <- DT::renderDT({
  DT::datatable(
    gdsp_bulk_summary_rows(),
    rownames = FALSE,
    selection = "none",
    options = list(scrollX = TRUE, pageLength = 25, lengthMenu = c(10, 25, 50), dom = "lfrtip")
  )
})

output$export_inventory <- shiny::renderText({
  contents <- gdsp_bulk_contents()
  folders <- gdsp_bundle_folder_names(names(contents))
  lines <- unlist(lapply(names(contents), function(nm) {
    x <- contents[[nm]]
    head <- sprintf("%s  (folder %s)", nm, folders[[nm]])
    if (length(x$files)) {
      return(c(head, paste0("  Files: ", paste(x$files, collapse = ", ")), ""))
    }
    if (!length(x$tables) && !length(x$figures)) {
      return(c(head, "  Not run yet", ""))
    }
    c(
      head,
      sprintf("  Tables (%d): %s", length(x$tables), if (length(x$tables)) paste(x$tables, collapse = ", ") else "none"),
      sprintf("  Figures (%d): %s", length(x$figures), if (length(x$figures)) paste(x$figures, collapse = ", ") else "none"),
      ""
    )
  }), use.names = FALSE)
  paste(c("Root of the ZIP: EXPORT_LOG.txt (every file written, not run or failed), RUN_REPORT.txt (the settings each step ran with), CONSOLE_LOG.txt (the live console)", "", lines), collapse = "\n")
})

output$bulk_zip_note <- shiny::renderUI({
  note <- gdsp_bulk_notes$zip
  if (is.null(note)) return(NULL)
  shiny::div(class = "gdsp-prepared-note", shiny::icon("circle-check"), note)
})

output$object_note <- shiny::renderUI({
  note <- gdsp_bulk_notes$object
  if (is.null(note)) return(NULL)
  shiny::div(class = "gdsp-prepared-note", shiny::icon("circle-check"), note)
})

# A prepared file no longer matches once a result or the image settings change.
observeEvent(list(
  rv$import, rv$qc, rv$segment, rv$norm, rv$cluster, rv$de, rv$goi, rv$overlay,
  rv$roi, rv$pathway, rv$gsea, rv$go, rv$annotation_preview, rv$sankey
), {
  if (!isTRUE(gdsp_bulk_store$busy)) gdsp_bulk_invalidate(c("zip", "object"))
}, ignoreInit = TRUE, ignoreNULL = FALSE, priority = 5)

observeEvent(list(input$bulk_image_format, input$bulk_image_dpi), {
  if (!isTRUE(gdsp_bulk_store$busy)) gdsp_bulk_invalidate("zip")
}, ignoreInit = TRUE, priority = 5)

# "Download completed results ZIP": prepare, then start the download.
observeEvent(input$prepare_bulk, {
  if (isTRUE(gdsp_bulk_store$busy)) return(invisible(NULL))
  gdsp_bulk_invalidate("zip")
  if (length(rv$tables) == 0 && length(rv$plots) == 0) {
    set_bulk_download_progress(
      active = FALSE, percent = 0, error = TRUE,
      text = "No analysis results are available for bulk download yet. Run at least one analysis step first."
    )
    shiny::showNotification("No analysis results are available for bulk download yet.", type = "warning")
    return(invisible(NULL))
  }

  image_ext <- input$bulk_image_format %||% ".jpg"
  image_res <- gdsp_clamp(input$bulk_image_dpi, 72, 600, 300)
  path <- file.path(gdsp_bulk_store$dir, gdsp_bulk_zip_name())
  gdsp_bulk_store$busy <- TRUE
  on.exit(gdsp_bulk_store$busy <- FALSE, add = TRUE)
  cancelled <- FALSE

  set_bulk_download_progress(active = TRUE, percent = 3, text = "Collecting completed tables and figures...")
  result <- tryCatch(
    gdsp_cancelable({
      sections <- collect_bulk_sections()
      gdsp_bulk_store$items_total <- sum(vapply(sections, function(x) {
        length(x$tables %||% list()) + length(x$plots %||% list())
      }, numeric(1)))
      gdsp_bulk_store$items_done <- 0L
      set_bulk_download_progress(active = TRUE, percent = 8, text = "Exporting tables and figures by tab...")
      write_grouped_results_bundle(
        bundle_file = path,
        sections = sections,
        image_ext = image_ext,
        image_res = image_res,
        rowname_fn = table_uses_rownames,
        progress_fn = gdsp_bulk_section_progress,
        item_fn = gdsp_bulk_item_done,
        extras_fn = write_bulk_zip_extras,
        log_header = c(
          "GeomxFlow bulk results export",
          paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
          paste0("Figures: ", toupper(sub("^\\.", "", image_ext)), " at ", image_res, " dpi (each figure keeps its saved width and height)"),
          "Tables: CSV"
        )
      )
      if (!file.exists(path) || !isTRUE(file.info(path)$size > 0)) {
        stop("The ZIP file could not be written.", call. = FALSE)
      }
      TRUE
    }, logger = run_console, on_cancel = function(cond) cancelled <<- TRUE),
    error = function(e) e
  )

  if (isTRUE(cancelled)) {
    unlink(path, force = TRUE)
    set_bulk_download_progress(
      active = FALSE, percent = gdsp_bulk_store$last_pct, cancelled = TRUE,
      text = "Bulk download cancelled by the user; no ZIP was written. Previous results are kept."
    )
    append_log("Bulk download cancelled by the user.")
    shiny::showNotification("The bulk download was cancelled.", type = "warning", duration = 8)
  } else if (inherits(result, "error")) {
    unlink(path, force = TRUE)
    gdsp_console_log_error(result, run_console)
    set_bulk_download_progress(active = FALSE, percent = 0, error = TRUE, text = paste("Bulk download failed:", conditionMessage(result)))
    append_log(paste0("Bulk download failed: ", conditionMessage(result)))
    shiny::showNotification(paste("Bulk download failed:", conditionMessage(result)), type = "error", duration = NULL)
  } else {
    gdsp_bulk_store$zip <- path
    size <- gdsp_format_size(path)
    gdsp_bulk_notes$zip <- paste0(basename(path), " is ready (", size, "). If the download did not start, press Download ZIP.")
    set_bulk_download_progress(
      active = FALSE, percent = 100, complete = TRUE,
      text = paste0("Bulk ZIP ready (", size, "): the download has started. If it did not, press Download ZIP.")
    )
    append_log(paste0("Bulk ZIP prepared: ", basename(path), " (", size, ")."))
    gdsp_bulk_download_link("download_all_results", show = TRUE, click = TRUE)
  }
}, ignoreInit = TRUE)

output$download_all_results <- gdsp_download_handler(
  filename = function() basename(gdsp_bulk_store$zip %||% gdsp_bulk_zip_name()),
  content = function(file) {
    path <- gdsp_bulk_store$zip
    if (is.null(path) || !file.exists(path)) {
      stop("The prepared ZIP is no longer available. Press Download completed results ZIP again.", call. = FALSE)
    }
    if (!file.copy(path, file, overwrite = TRUE)) stop("Could not copy the prepared ZIP.", call. = FALSE)
  },
  contentType = "application/zip"
)

# Processed GeoMx object: the most processed NanoStringGeoMxSet of the session.
gdsp_processed_object <- function() {
  candidates <- list(
    list(stage = "clustering", label = "after clustering (normalized values; PCA, UMAP and t-SNE in the AOI annotations)", data = rv$cluster$data),
    list(stage = "normalization", label = "after normalization", data = rv$norm$data),
    list(stage = "segment", label = "after segment gene detection (gene-level, filtered)", data = rv$segment$aggregated_data),
    list(stage = "qc", label = "after QC", data = rv$qc$data),
    list(stage = "import", label = "as imported", data = rv$import$data)
  )
  for (cand in candidates) {
    if (!is.null(cand$data)) return(cand)
  }
  NULL
}

observeEvent(input$prepare_object, {
  if (isTRUE(gdsp_bulk_store$busy)) return(invisible(NULL))
  gdsp_bulk_invalidate("object")
  obj <- gdsp_processed_object()
  if (is.null(obj)) {
    shiny::showNotification("Load the GeoMx data first (Data Upload); the processed object is available after that.", type = "warning")
    return(invisible(NULL))
  }
  gdsp_bulk_store$busy <- TRUE
  on.exit(gdsp_bulk_store$busy <- FALSE, add = TRUE)
  path <- file.path(gdsp_bulk_store$dir, paste0("GeomxFlow_GeoMx_object_", obj$stage, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".rds"))
  action <- "Prepare processed GeoMx object (.rds)"
  run_id <- gdsp_history_add("Bulk Download", action, parameters = paste0("stage = ", obj$stage), message = "Saving the processed GeoMx object.")
  gdsp_send_run_meta(section = "Bulk Download", action = action, status = "Running", started = gdsp_run_now(), finished = "", params = paste0("stage = ", obj$stage))
  shiny::showNotification("Preparing the processed GeoMx object (.rds)...", id = "gdsp_object_notice", duration = NULL, type = "message")
  on.exit(shiny::removeNotification("gdsp_object_notice"), add = TRUE)
  result <- tryCatch({
    saveRDS(obj$data, path)
    if (!file.exists(path) || !isTRUE(file.info(path)$size > 0)) stop("The object could not be saved.", call. = FALSE)
    TRUE
  }, error = function(e) e)
  if (inherits(result, "error")) {
    unlink(path, force = TRUE)
    gdsp_console_log_error(result, run_console)
    gdsp_history_update(run_id, "Failed", paste("Saving the object failed:", conditionMessage(result)))
    gdsp_send_run_meta(status = "Failed", finished = gdsp_run_now())
    shiny::showNotification(paste("Saving the object failed:", conditionMessage(result)), type = "error", duration = NULL)
    return(invisible(NULL))
  }
  size <- gdsp_format_size(path)
  gdsp_bulk_store$object <- path
  gdsp_bulk_notes$object <- paste0(basename(path), " (", size, "): NanoStringGeoMxSet ", obj$label, ".")
  gdsp_history_update(run_id, "Completed", paste0("Object ready: ", basename(path), " (", size, ")."))
  gdsp_send_run_meta(status = "Completed", finished = gdsp_run_now())
  append_log(paste0("Processed GeoMx object prepared: ", basename(path), " (", size, ")."))
  gdsp_bulk_download_link("download_object", show = TRUE, click = TRUE)
}, ignoreInit = TRUE)

output$download_object <- gdsp_download_handler(
  filename = function() basename(gdsp_bulk_store$object %||% "GeomxFlow_GeoMx_object.rds"),
  content = function(file) {
    path <- gdsp_bulk_store$object
    if (is.null(path) || !file.exists(path)) {
      stop("The prepared object is no longer available. Press Prepare and download .rds object again.", call. = FALSE)
    }
    if (!file.copy(path, file, overwrite = TRUE)) stop("Could not copy the prepared object.", call. = FALSE)
  },
  contentType = "application/octet-stream"
)

# The hidden download links are clicked from the server once their file is
# ready, so their URLs must be sent even while they are hidden.
shiny::outputOptions(output, "download_all_results", suspendWhenHidden = FALSE)
shiny::outputOptions(output, "download_object", suspendWhenHidden = FALSE)

# ---------------------------------------------------------------------------
# Session Info download
# ---------------------------------------------------------------------------
output$download_sess <- gdsp_download_handler(
  filename = function() paste0("GeomxFlow_session-info_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".txt"),
  content = function(file) writeLines(utils::capture.output(utils::sessionInfo()), con = file, useBytes = TRUE),
  contentType = "text/plain"
)
