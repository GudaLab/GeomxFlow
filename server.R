server <- function(input, output, session) {
  # 24 hours without activity: the session closes and the page says why
  # (scripts/davis_common.R)
  davis_idle_timeout_server(session, app = "GeomxFlow", hours = 24)
  initial_session_dir <- create_session_workspace()
  owned_session_dirs <- initial_session_dir
  rv <- shiny::reactiveValues(
    session_dir = initial_session_dir,
    staged = NULL,
    annotation_preview = NULL,
    full_annotation = NULL,
    sankey = NULL,
    import = NULL,
    qc = NULL,
    segment = NULL,
    norm = NULL,
    cluster = NULL,
    de = NULL,
    goi = NULL,
    overlay = NULL,
    roi = NULL,
    pathway = NULL,
    gsea = NULL,
    go = NULL,
    pathway_params_used = NULL,
    gsea_params_used = NULL,
    go_params_used = NULL,
    detected_organism = NULL,
    example_ome_status = NULL,
    tables = list(),
    plots = list(),
    log = character(),
    analysis_error = NULL,
    goi_programmatic_text = NULL
  )
  view_count <- shiny::reactiveVal(0L)
  # Step-by-step sidebar (scripts/davis_common.R): a page unlocks when the
  # result it needs exists (GDSP_TAB_NEEDS, scripts/helpers_dashboard.R)
  davis_lock_server(session,
    ready = lapply(stats::setNames(nm = names(GDSP_TAB_NEEDS)), function(tab) {
      need <- GDSP_TAB_NEEDS[[tab]]
      function() !is.null(rv[[need]])
    }),
    input_id = "menu_tabs", home = "setup", labels = stats::setNames(GDSP_TAB_MAP$label, GDSP_TAB_MAP$tab))

  rotate_session_workspace <- function() {
    previous <- shiny::isolate(rv$session_dir)
    replacement <- create_session_workspace()
    owned_session_dirs <<- unique(c(owned_session_dirs, replacement))
    rv$session_dir <- replacement
    if (is.character(previous) && length(previous) == 1L && nzchar(previous)) {
      cleanup_session_workspace(previous)
    }
    replacement
  }

  session$onSessionEnded(function() {
    invisible(lapply(unique(owned_session_dirs), cleanup_session_workspace))
  })

  # Live run log ---------------------------------------------------------------
  # Everything this session does is recorded in a per-session run log (see
  # scripts/helpers_run_console.R): navigation between menus, sub-menus and
  # sub-tabs, button clicks with their parameters, the R commands each analysis
  # runs, and everything printed to the R/RStudio console by analyses,
  # observers, outputs and downloads. Lines stream to the Live console on the
  # Run Log tab while R is busy, the live progress bar follows each run, and the
  # log is saved as GeomxFlow_run_log.txt in the bulk download.
  run_console <- gdsp_console_start(session)
  output <- gdsp_console_wrap_output(output)
  observeEvent <- gdsp_observeEvent
  observe <- gdsp_observe
  gdsp_console_event("[Navigation] App opened (GeomxFlow)", type = "nav", logger = run_console)
  gdsp_console_attach_ui_logging(
    input,
    session,
    run_console,
    ui_path = file.path(getOption("gdsp.davis.app_root", "."), "ui.R"),
    dynamic_inputs = stats::setNames(
      list("^(ome_files|overlay_example_ome_mode)$", "^overlay_map_"),
      c(gdsp_tab_path("setup"), gdsp_tab_path("overlay"))
    )
  )

  # Runs one analysis button with the live progress bar and console capture.
  # `targets` are the steps the button produces; the progress plan adds every
  # upstream step that has no result yet.
  with_live_console <- function(title, targets, expr) {
    plan <- tryCatch(
      gdsp_progress_plan(targets, is_cached = function(key) !is.null(shiny::isolate(rv[[key]]))),
      error = function(e) targets
    )
    gdsp_run_with_progress(title, plan, expr, logger = run_console)
  }

  output$run_log_download <- gdsp_download_handler(
    filename = function() {
      paste0("GeomxFlow_run_log_", format(Sys.time(), "%Y-%m-%d_%H-%M-%S"), ".txt")
    },
    content = function(file) {
      writeLines(gdsp_console_read_log(run_console), file, useBytes = TRUE)
    },
    contentType = "text/plain"
  )

  append_log <- function(...) {
    msg <- paste(..., collapse = "")
    rv$log <- c(rv$log, paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", msg))
    gdsp_console_event(paste0("[GeomxFlow] ", msg), type = "log", logger = run_console)
  }

  format_log_value <- function(x) {
    if (is.null(x) || length(x) == 0) {
      return("None")
    }
    if (is.list(x) && !is.data.frame(x)) {
      x <- unlist(x, recursive = TRUE, use.names = FALSE)
    }
    if (length(x) == 0) {
      return("None")
    }
    x <- as.character(x)
    x[is.na(x) | !nzchar(x)] <- "NA"
    paste(x, collapse = ", ")
  }

  normalize_analysis_params <- function(params) {
    params <- params %||% list()
    if (length(params) == 0) {
      return(character())
    }

    stats::setNames(vapply(names(params), function(nm) {
      format_log_value(params[[nm]])
    }, character(1)), names(params))
  }

  analysis_params_match <- function(current, stored) {
    identical(
      normalize_analysis_params(current),
      normalize_analysis_params(stored)
    )
  }

  append_param_log <- function(label, params) {
    params <- params %||% list()
    if (length(params) == 0) {
      append_log(label, " parameters: None")
      return(invisible(NULL))
    }

    items <- vapply(names(params), function(nm) {
      paste0(nm, "=", format_log_value(params[[nm]]))
    }, character(1))
    append_log(label, " parameters: ", paste(items, collapse = "; "))
    invisible(NULL)
  }

  resolve_app_state_dir <- function() {
    helper <- get0("app_state_dir", mode = "function", inherits = TRUE)
    if (is.function(helper)) {
      out <- tryCatch(helper(), error = function(e) "")
      if (is.character(out) && length(out) == 1L && nzchar(out)) {
        return(out)
      }
    }

    app_root <- get0("APP_ROOT", inherits = TRUE)
    if (!is.character(app_root) || length(app_root) != 1L || !nzchar(app_root)) {
      app_root <- getOption("gdsp.davis.app_root", default = getwd())
    }

    preferred <- file.path(app_root, ".gdsp_davis_state")
    fallback <- tryCatch(
      tools::R_user_dir("GDSP-DAVis", which = "data"),
      error = function(e) file.path(tempdir(), "GeomxFlow_state")
    )

    candidates <- unique(c(preferred, fallback, file.path(tempdir(), "GeomxFlow_state")))
    for (path in candidates) {
      ok <- tryCatch({
        dir.create(path, recursive = TRUE, showWarnings = FALSE)
        if (!dir.exists(path)) {
          return(FALSE)
        }

        probe <- file.path(path, paste0(".write_test_", Sys.getpid()))
        created <- isTRUE(file.create(probe))
        if (file.exists(probe)) {
          unlink(probe, force = TRUE)
        }
        created
      }, warning = function(w) FALSE, error = function(e) FALSE)

      if (isTRUE(ok)) {
        return(normalizePath(path, winslash = "/", mustWork = FALSE))
      }
    }

    normalizePath(tempdir(), winslash = "/", mustWork = FALSE)
  }

  view_count_file <- file.path(resolve_app_state_dir(), "view_count.rds")

  read_view_count <- function() {
    if (!file.exists(view_count_file)) {
      return(0L)
    }
    out <- tryCatch(readRDS(view_count_file), error = function(e) 0L)
    as.integer(out %||% 0L)
  }

  increment_view_count <- function() {
    ensure_dir(dirname(view_count_file))
    new_count <- read_view_count() + 1L
    tryCatch(saveRDS(new_count, view_count_file), error = function(e) NULL)
    new_count
  }

  view_count(increment_view_count())

  setup_data_source <- function() {
    input$setup_data_source %||% "upload"
  }

  selected_example_dataset_id <- function() {
    input$example_dataset_id %||% DEFAULT_EXAMPLE_DATASET_ID
  }

  current_example_config <- function() {
    example_data_config(selected_example_dataset_id())
  }

  current_example_has_ome <- function() {
    cfg <- current_example_config()
    source_fn <- get0("example_ome_download_sources", mode = "function", inherits = TRUE)
    source_count <- if (is.function(source_fn)) {
      length(source_fn(cfg))
    } else {
      length(c(cfg$ome_direct_url_candidates %||% character(), cfg$ome_url_candidates %||% character()))
    }
    nzchar(cfg$ome_dest_name %||% "") && source_count > 0
  }

  current_example_requires_ome <- function() {
    isTRUE(current_example_config()$image_required_before_analysis)
  }

  # The example OME-TIFF is always used when the example has one: it is taken
  # from www/example/<example folder>, or downloaded automatically first.
  current_example_ome_enabled <- function() {
    current_example_has_ome()
  }

  example_folder_label <- function(cfg = current_example_config()) {
    file.path("www", "example", basename(cfg$example_dir %||% ""))
  }

  set_example_ome_status <- function(state = "idle", message = "", percent = NA_real_) {
    if (is.finite(percent)) {
      percent <- max(min(as.numeric(percent), 1), 0)
    } else {
      percent <- NA_real_
    }

    rv$example_ome_status <- list(
      state = state %||% "idle",
      message = message %||% "",
      percent = percent
    )
    invisible(rv$example_ome_status)
  }

  local_example_ome_path <- function() {
    finder <- get0("current_example_ome_path", mode = "function", inherits = TRUE)
    if (!is.function(finder)) {
      return(character())
    }

    out <- tryCatch(as.character(finder(selected_example_dataset_id())), error = function(e) character())
    out <- out[nzchar(out) & file.exists(out)]
    unique(out)
  }

  overlay_available_paths <- function() {
    staged_paths <- as.character(rv$staged$ome_paths %||% character())
    staged_paths <- staged_paths[nzchar(staged_paths) & file.exists(staged_paths)]
    if (length(staged_paths) > 0) {
      return(unique(staged_paths))
    }

    if (identical(setup_data_source(), "example")) {
      if (!current_example_ome_enabled()) {
        return(character())
      }
      return(local_example_ome_path())
    }

    ome_info <- input$ome_files
    if (!is.data.frame(ome_info) || nrow(ome_info) == 0) {
      return(character())
    }

    upload_paths <- as.character(ome_info$datapath %||% character())
    upload_paths <- upload_paths[nzchar(upload_paths) & file.exists(upload_paths)]
    unique(upload_paths)
  }

  sync_example_ome_status <- function() {
    if (!identical(setup_data_source(), "example")) {
      return(set_example_ome_status())
    }

    if (!current_example_has_ome()) {
      return(set_example_ome_status("skipped", "This public example does not include an OME-TIFF; expression analyses remain available."))
    }

    if (!current_example_ome_enabled()) {
      return(set_example_ome_status("skipped", "Example OME-TIFF is disabled for this run."))
    }

    cfg <- current_example_config()
    existing <- local_example_ome_path()
    if (length(existing) > 0) {
      return(
        set_example_ome_status(
          "ready",
          paste0(
            "Example OME-TIFF found in ", example_folder_label(cfg), ": ", basename(existing[1]),
            ". Load data starts the analysis with it."
          ),
          1
        )
      )
    }

    expected_size <- suppressWarnings(as.numeric(cfg$ome_expected_size %||% NA_real_)[1])
    size_text <- if (is.finite(expected_size) && expected_size > 0) paste0(" (", format_file_size(expected_size), ")") else ""
    set_example_ome_status(
      "pending",
      paste0(
        "Example OME-TIFF not found in ", example_folder_label(cfg), ". When you click Load data, ",
        cfg$ome_dest_name, size_text, " is downloaded automatically from ", preferred_example_ome_url(cfg),
        " and the analysis then starts."
      )
    )
  }

  # Example OME-TIFF before an analysis (Load data): the
  # copy in www/example/<example folder> is used when it is there and passes
  # its check; otherwise it is downloaded (Gudalab-Rtools server first) and the
  # analysis then continues. Progress shows in a notification and in the Run Log.
  ensure_example_ome_available <- function(show_progress = TRUE) {
    if (!identical(setup_data_source(), "example")) {
      return(character())
    }
    if (!current_example_has_ome()) {
      set_example_ome_status("skipped", "This public example does not include an OME-TIFF.")
      return(character())
    }

    ensure_fn <- get0("ensure_example_ome_paths", mode = "function", inherits = TRUE)
    if (!is.function(ensure_fn)) {
      stop("The example OME-TIFF helper is not available.", call. = FALSE)
    }

    cfg <- current_example_config()
    folder <- example_folder_label(cfg)
    found_locally <- length(local_example_ome_path()) > 0
    first_message <- if (found_locally) {
      paste0("Checking the example OME-TIFF in ", folder)
    } else {
      paste0("Example OME-TIFF not found in ", folder, "; downloading it from ", preferred_example_ome_url(cfg))
    }
    append_log(first_message)

    progress_obj <- NULL
    if (isTRUE(show_progress)) {
      progress_obj <- shiny::Progress$new(session, min = 0, max = 1)
      progress_obj$set(message = "Preparing example OME-TIFF", value = 0, detail = first_message)
    }
    on.exit({
      if (!is.null(progress_obj)) {
        progress_obj$close()
      }
    }, add = TRUE)

    # the same text appears under "Running status" on the Run Log page
    report_activity <- function(text) {
      tryCatch(gdsp_progress_activity(text, logger = run_console), error = function(e) NULL)
      invisible(NULL)
    }

    set_example_ome_status(if (found_locally) "checking" else "downloading", first_message, if (found_locally) NA_real_ else 0)
    report_activity(first_message)

    path <- tryCatch(
      ensure_fn(
        progress_callback = function(fraction, downloaded_bytes, total_bytes) {
          progress_value <- if (is.finite(fraction)) {
            max(min(as.numeric(fraction), 1), 0)
          } else {
            NA_real_
          }
          detail <- if (is.finite(total_bytes) && total_bytes > 0) {
            paste0(
              format_file_size(downloaded_bytes), " / ",
              format_file_size(total_bytes), " (",
              round((downloaded_bytes / total_bytes) * 100), "%)"
            )
          } else if (is.finite(downloaded_bytes) && downloaded_bytes > 0) {
            paste0(format_file_size(downloaded_bytes), " downloaded")
          } else {
            "Starting download"
          }

          if (!is.null(progress_obj)) {
            progress_obj$set(
              message = "Downloading example OME-TIFF",
              value = if (is.finite(progress_value)) progress_value else 0,
              detail = detail
            )
          }

          label <- if (is.finite(progress_value)) {
            paste0("Downloading example OME-TIFF: ", round(progress_value * 100), "%")
          } else {
            "Downloading example OME-TIFF"
          }
          set_example_ome_status("downloading", label, progress_value)
          report_activity(paste0(label, " (", detail, ")"))
        },
        status_callback = function(message) {
          message <- message %||% "Preparing the example OME-TIFF"
          if (!is.null(progress_obj)) {
            progress_obj$set(message = "Preparing example OME-TIFF", detail = message)
          }
          set_example_ome_status(
            if (found_locally) "checking" else "downloading",
            message,
            rv$example_ome_status$percent %||% NA_real_
          )
          report_activity(message)
        },
        dataset_id = selected_example_dataset_id()
      ),
      error = function(e) {
        set_example_ome_status("error", conditionMessage(e))
        stop(e)
      }
    )

    ome_source <- attr(path, "ome_source") %||% "local"
    if (identical(ome_source, "local")) {
      append_log(paste0("Example OME-TIFF found in ", folder, ": ", basename(path[1]), ". Starting the analysis."))
      status_text <- paste0("Example OME-TIFF ready (found in ", folder, "): ", basename(path[1]))
    } else {
      append_log(paste0("Example OME-TIFF downloaded from ", ome_source, " to ", folder, ". Starting the analysis."))
      status_text <- paste0("Example OME-TIFF ready (downloaded to ", folder, "): ", basename(path[1]))
    }
    set_example_ome_status("ready", status_text, 1)
    as.character(path)
  }

  overlay_step_available <- function() {
    length(overlay_available_paths()) > 0
  }

  # Genes used when the GOI boxes are left empty. Each built-in example can
  # name its own list (for example human lung genes for the COVID-19 example).
  segment_default_goi <- function() {
    if (identical(setup_data_source(), "example")) {
      fn <- get0("default_example_plot_goi", mode = "function", inherits = TRUE)
      if (is.function(fn)) {
        out <- tryCatch(as.character(fn(selected_example_dataset_id())), error = function(e) character())
        out <- out[!is.na(out) & nzchar(out)]
        if (length(out) > 0) {
          return(out)
        }
      }
    }
    default_segment_goi()
  }

  default_example_goi <- function() {
    current_segment_goi <- tryCatch(current_segment_params()$goi, error = function(e) character())
    current_segment_goi <- as.character(current_segment_goi %||% character())
    current_segment_goi <- unique(current_segment_goi[nzchar(current_segment_goi)])
    if (length(current_segment_goi) > 0) {
      return(current_segment_goi)
    }

    fn <- get0("default_example_plot_goi", mode = "function", inherits = TRUE)
    if (is.function(fn)) {
      out <- tryCatch(as.character(fn(selected_example_dataset_id())), error = function(e) character())
      out <- out[nzchar(out)]
      if (length(out) > 0) {
        return(out)
      }
    }

    c("Sanbr", "Bbln", "Eola1")
  }

  example_goi_text <- function() {
    paste(default_example_goi(), collapse = "\n")
  }

  update_goi_plot_text <- function(value = "") {
    if (length(value) > 1) {
      value <- paste(value, collapse = "\n")
    }
    value <- as.character(value %||% "")[1]
    current_value <- isolate(input$goi_plot_text %||% "")
    if (identical(current_value, value)) {
      rv$goi_programmatic_text <- NULL
      return(invisible(value))
    }

    rv$goi_programmatic_text <- value
    shiny::updateTextAreaInput(session, "goi_plot_text", value = value)
    invisible(value)
  }

  observeEvent(input$setup_data_source, {
    if (identical(setup_data_source(), "example")) {
      update_goi_plot_text("")
    } else if (identical(input$goi_plot_text %||% "", example_goi_text())) {
      update_goi_plot_text("")
    }
  }, ignoreInit = FALSE)

  observeEvent(list(input$setup_data_source, input$example_dataset_id, input$overlay_example_ome_mode), {
    sync_example_ome_status()
  }, ignoreInit = FALSE)

  output$example_dataset_info_ui <- shiny::renderUI({
    if (!identical(setup_data_source(), "example")) {
      return(NULL)
    }
    cfg <- current_example_config()
    source_link <- if (!is.null(cfg$source_url) && nzchar(cfg$source_url)) {
      source_link_text <- cfg$source_link_text %||%
        if (!is.null(cfg$accession) && !is.na(cfg$accession) && nzchar(cfg$accession)) {
          paste0("View ", cfg$accession, " at its public repository")
        } else {
          "View the public dataset source"
        }
      shiny::tags$p(
        shiny::tags$a(
          source_link_text,
          href = cfg$source_url,
          target = "_blank",
          rel = "noopener noreferrer"
        )
      )
    } else {
      NULL
    }
    shiny::tagList(shiny::helpText(cfg$description %||% "Built-in example dataset."), source_link)
  })

  output$overlay_source_ui <- shiny::renderUI({
    if (identical(setup_data_source(), "example")) {
      cfg <- current_example_config()
      if (!current_example_has_ome()) {
        return(shiny::helpText("No OME-TIFF is distributed with this public example; the Spatial Overlay step will be skipped."))
      }
      return(
        shiny::tagList(
          shiny::helpText(
            cfg$ome_download_note %||%
              "GeomxFlow first looks for the example OME-TIFF in its www/example folder. If it is missing, Load data downloads it from the Gudalab-Rtools server, show the download progress, and then start the analysis."
          ),
          shiny::tags$label("Example OME-TIFF"),
          shiny::uiOutput("example_ome_status_ui")
        )
      )
    }

    shiny::fileInput(
      "ome_files",
      "OME-TIFF file(s) [optional]",
      multiple = TRUE,
      accept = c(".ome.tiff", ".ome.tif", ".tiff", ".tif")
    )
  })
  shiny::outputOptions(output, "overlay_source_ui", suspendWhenHidden = FALSE)

  output$example_ome_status_ui <- shiny::renderUI({
    if (!identical(setup_data_source(), "example")) {
      return(NULL)
    }

    status <- rv$example_ome_status %||% list()
    message <- status$message %||% ""
    if (!nzchar(message)) {
      return(NULL)
    }

    status_class <- switch(
      status$state %||% "pending",
      ready = "text-success",
      error = "text-danger",
      skipped = "text-muted",
      "text-info"
    )
    percent <- suppressWarnings(as.numeric(status$percent))
    progress_bar <- if (is.finite(percent) && percent >= 0 && percent < 1) {
      shiny::tags$div(
        class = "progress",
        style = "margin-bottom: 8px;",
        shiny::tags$div(
          class = "progress-bar progress-bar-info active",
          role = "progressbar",
          `aria-valuenow` = round(percent * 100),
          `aria-valuemin` = "0",
          `aria-valuemax` = "100",
          style = paste0("width: ", round(percent * 100), "%;"),
          paste0(round(percent * 100), "%")
        )
      )
    } else {
      NULL
    }

    shiny::tags$div(
      style = "margin-top: 8px;",
      shiny::tags$p(
        class = status_class,
        style = "font-weight: 600; margin-bottom: 6px;",
        message
      ),
      progress_bar
    )
  })
  shiny::outputOptions(output, "example_ome_status_ui", suspendWhenHidden = FALSE)

  output$overlay_uploaded_mapping_ui <- shiny::renderUI({
    if (!identical(setup_data_source(), "upload")) {
      return(NULL)
    }

    slides <- overlay_slide_ids()
    ome_names <- overlay_uploaded_files()
    if (length(slides) == 0 || length(ome_names) == 0) {
      return(NULL)
    }

    shiny::tagList(
      shiny::tags$div(
        style = "margin-bottom: 10px; font-weight: 600;",
        "Slide to OME-TIFF mapping"
      ),
      lapply(slides, function(slide_i) {
        input_id <- overlay_mapping_input_id(slide_i)
        shiny::selectizeInput(
          input_id,
          label = paste0(slide_i, " image file(s)"),
          choices = ome_names,
          selected = isolate(input[[input_id]] %||% default_overlay_map_selection(slide_i, ome_names)),
          multiple = TRUE,
          options = list(
            placeholder = "Auto-detect (leave empty)",
            plugins = list("remove_button")
          )
        )
      })
    )
  })
  shiny::outputOptions(output, "overlay_uploaded_mapping_ui", suspendWhenHidden = FALSE)

  set_analysis_tab_disabled <- function(labels, disabled = FALSE) {
    session$sendCustomMessage(
      "gdsp-disable-analysis-tabs",
      list(
        disabled = isTRUE(disabled),
        labels = as.character(labels %||% character())
      )
    )
    invisible(NULL)
  }

  set_analysis_tab_hidden <- function(labels, hidden = FALSE) {
    session$sendCustomMessage(
      "gdsp-hide-analysis-tabs",
      list(
        hidden = isTRUE(hidden),
        labels = as.character(labels %||% character())
      )
    )
    invisible(NULL)
  }

  set_bulk_download_progress <- function(active = FALSE, percent = 0, text = "", complete = FALSE, error = FALSE, cancelled = FALSE) {
    pct <- suppressWarnings(as.numeric(percent %||% 0))
    if (!is.finite(pct)) {
      pct <- 0
    }

    session$sendCustomMessage(
      "gdsp-bulk-download-progress",
      list(
        active = isTRUE(active),
        percent = max(0, min(100, pct)),
        text = as.character(text %||% ""),
        complete = isTRUE(complete),
        error = isTRUE(error),
        cancelled = isTRUE(cancelled)
      )
    )
    invisible(NULL)
  }

  sync_analysis_tab_state <- function() {
    analysis_tabs <- c(
      "Setup",
      "QC",
      "Segment Gene Detection",
      "Normalization",
      "Clustering",
      "Differential Analysis",
      "Plotting Genes of Interest",
      "Spatial Overlay",
      "ROI Analysis",
      "Cell Type Deconvolution",
      "Pathway and TF Activity",
      "Pathway Analysis",
      "GSEA Analysis",
      "Gene Ontology"
    )
    preload_disabled <- setdiff(analysis_tabs, "Setup")
    disabled_tabs <- character()

    if (is.null(rv$import)) {
      disabled_tabs <- preload_disabled
    }

    if ("Spatial Overlay" %in% disabled_tabs || !overlay_step_available()) {
      disabled_tabs <- union(disabled_tabs, "Spatial Overlay")
    }

    set_analysis_tab_disabled(analysis_tabs, disabled = FALSE)
    set_analysis_tab_hidden("Spatial Overlay", hidden = !overlay_step_available())
    if (length(disabled_tabs) > 0) {
      set_analysis_tab_disabled(disabled_tabs, disabled = TRUE)
    }

    if ((input$analysis_tabs %||% "Setup") %in% disabled_tabs) {
      gdsp_select_legacy_page(session, "Setup")
    }

    invisible(disabled_tabs)
  }

  observeEvent(input$idle_timeout_triggered, {
    append_log("The application was idle for 24 hours, so it was reloaded.")
    shiny::showNotification(
      "The application was idle for 24 hours, so it was reloaded. Please restart the analysis.",
      type = "error",
      duration = NULL
    )
  }, ignoreInit = TRUE)

  current_annotation_source <- function() {
    if (identical(setup_data_source(), "example")) {
      cfg <- current_example_config()
      if (!file.exists(cfg$annotation_file)) {
        return(NULL)
      }
      return(list(path = cfg$annotation_file, name = basename(cfg$annotation_file), mode = "example"))
    }

    if (is.null(input$annotation_file)) {
      return(NULL)
    }

    list(path = input$annotation_file$datapath, name = input$annotation_file$name, mode = "upload")
  }

  first_or_current <- function(current, choices) {
    choices <- choices %||% character()
    if (length(choices) == 0) {
      return(character())
    }
    if (!is.null(current) && current %in% choices) {
      return(current)
    }
    choices[1]
  }

  compact_choice_labels <- function(values, max_chars = 90) {
    values <- values %||% character()
    if (length(values) == 0) {
      return(character())
    }

    labels <- ifelse(
      nchar(values) > max_chars,
      paste0(substr(values, 1, max_chars - 3), "..."),
      values
    )
    stats::setNames(values, make.unique(labels))
  }

  table_uses_rownames <- function(choice) {
    isTRUE(grepl("Flags$", choice %||% ""))
  }

  datatable_view <- function(df, rownames = FALSE) {
    DT::datatable(
      df,
      rownames = rownames,
      selection = "none",
      # filter = "none" removes the per-column search boxes. The single search
      # box above the table comes from the default DT dom ("lfrtip"), so no
      # further option is needed here.
      filter = "none",
      options = default_dt_options
    )
  }

  render_selected_table <- function(data_list, choice, empty_message) {
    shiny::validate(shiny::need(!is.null(data_list), empty_message))
    selected <- first_or_current(choice, names(data_list))
    shiny::validate(shiny::need(length(selected) > 0, "No table is available yet."))
    datatable_view(data_list[[selected]], rownames = table_uses_rownames(selected))
  }

  draw_selected_plot <- function(plot_list, choice, empty_message) {
    shiny::validate(shiny::need(!is.null(plot_list), empty_message))
    selected <- first_or_current(choice, names(plot_list))
    shiny::validate(shiny::need(length(selected) > 0, "No plot is available yet."))
    plot_list[[selected]]$draw()
  }

  # Which overlay plots are produced is now decided by the colour-by columns the
  # user selects in the Spatial Overlay sidebar. This used to discard everything
  # except the "(Segment)" plot whenever an example dataset was loaded, which
  # silently hid the Group and combined plots the pipeline had already built.
  filtered_overlay_plots <- function(plot_list) {
    plot_list %||% list()
  }

  rebuild_registries <- function() {
    tables <- list()
    plots <- list()

    if (!is.null(rv$annotation_preview)) {
      tables[["Annotation Preview"]] <- rv$annotation_preview
    }
    if (!is.null(rv$sankey)) {
      tables[["Sankey Counts"]] <- rv$sankey$table
      plots[["Annotation Sankey"]] <- rv$sankey$plot
    }
    if (!is.null(rv$import)) {
      tables <- merge_named_list(tables, rv$import$tables)
    }
    if (!is.null(rv$qc)) {
      tables <- merge_named_list(tables, rv$qc$tables)
      plots <- merge_named_list(plots, rv$qc$plots)
    }
    if (!is.null(rv$segment)) {
      tables <- merge_named_list(tables, rv$segment$tables)
      plots <- merge_named_list(plots, rv$segment$plots)
    }
    if (!is.null(rv$norm)) {
      tables <- merge_named_list(tables, rv$norm$tables)
      plots <- merge_named_list(plots, rv$norm$plots)
    }
    if (!is.null(rv$cluster)) {
      tables <- merge_named_list(tables, rv$cluster$tables)
      plots <- merge_named_list(plots, rv$cluster$plots)
    }
    if (!is.null(rv$de)) {
      tables <- merge_named_list(tables, rv$de$tables)
      plots <- merge_named_list(plots, rv$de$plots)
    }
    if (!is.null(rv$goi)) {
      tables <- merge_named_list(tables, rv$goi$tables)
      plots <- merge_named_list(plots, rv$goi$plots)
    }
    if (isTRUE(overlay_step_available()) && !is.null(rv$overlay)) {
      tables <- merge_named_list(tables, rv$overlay$tables)
      plots <- merge_named_list(plots, filtered_overlay_plots(rv$overlay$plots))
    }
    if (!is.null(rv$roi)) {
      tables <- merge_named_list(tables, rv$roi$tables)
      plots <- merge_named_list(plots, rv$roi$plots)
    }
    for (key in c("deconv", "activity")) {
      if (!is.null(rv[[key]])) {
        tables <- merge_named_list(tables, rv[[key]]$tables)
        plots <- merge_named_list(plots, rv[[key]]$plots)
      }
    }
    if (!is.null(rv$pathway)) {
      tables <- merge_named_list(tables, rv$pathway$tables)
      plots <- merge_named_list(plots, rv$pathway$plots)
    }
    if (!is.null(rv$gsea)) {
      tables <- merge_named_list(tables, rv$gsea$tables)
      plots <- merge_named_list(plots, rv$gsea$plots)
    }
    if (!is.null(rv$go)) {
      tables <- merge_named_list(tables, rv$go$tables)
      plots <- merge_named_list(plots, rv$go$plots)
    }

    rv$tables <- tables
    rv$plots <- plots
  }

  analysis_tab_for_label <- function(label) {
    label_key <- tolower(clean_text(label %||% ""))
    tab_map <- c(
      "setup" = "Setup",
      "load data" = "Setup",
      "annotation workbook preview" = "Setup",
      "annotation sheet preview" = "Setup",
      "sankey plot" = "Setup",
      "qc" = "QC",
      "segment gene detection" = "Segment Gene Detection",
      "normalization" = "Normalization",
      "clustering" = "Clustering",
      "differential analysis" = "Differential Analysis",
      "goi plotting" = "Plotting Genes of Interest",
      "spatial overlay" = "Spatial Overlay",
      "roi analysis" = "ROI Analysis",
      "pathway analysis" = "Pathway Analysis",
      "gsea analysis" = "GSEA Analysis",
      "gene ontology" = "Gene Ontology"
    )
    unname(tab_map[[label_key]] %||% "")
  }

  set_analysis_error <- function(label, message, step_by_step = FALSE, tab_override = NULL) {
    tab_name <- tab_override %||% analysis_tab_for_label(label)
    rv$analysis_error <- list(
      label = label,
      message = message,
      tab = tab_name,
      step_by_step = isTRUE(step_by_step)
    )
    if (is.character(tab_name) && length(tab_name) == 1L && nzchar(tab_name)) {
      gdsp_select_legacy_page(session, tab_name)
    }
    invisible(rv$analysis_error)
  }

  clear_analysis_error <- function(tab = NULL) {
    if (is.null(rv$analysis_error)) {
      return(invisible(NULL))
    }
    if (is.null(tab) || identical(rv$analysis_error$tab %||% "", tab)) {
      rv$analysis_error <- NULL
    }
    invisible(NULL)
  }

  clear_analysis_results <- function(clear_annotation = FALSE) {
    rv$staged <- NULL
    rv$import <- NULL
    rv$qc <- NULL
    rv$segment <- NULL
    rv$norm <- NULL
    rv$cluster <- NULL
    rv$de <- NULL
    rv$goi <- NULL
    rv$overlay <- NULL
    rv$roi <- NULL
    rv$deconv <- NULL
    rv$activity <- NULL
    rv$pathway <- NULL
    rv$gsea <- NULL
    rv$go <- NULL
    rv$pathway_params_used <- NULL
    rv$gsea_params_used <- NULL
    rv$go_params_used <- NULL
    rv$detected_organism <- NULL
    if (isTRUE(clear_annotation)) {
      rv$annotation_preview <- NULL
      rv$full_annotation <- NULL
      rv$sankey <- NULL
    }
    rv$analysis_error <- NULL
    rebuild_registries()
  }

  stage_error <- function(label, e, step_by_step = FALSE, tab_override = NULL) {
    message_text <- conditionMessage(e)
    gdsp_console_log_error(e, run_console)
    gdsp_progress_fail(paste(label, "failed:", message_text), logger = run_console)
    append_log(label, " failed: ", message_text)
    set_analysis_error(label, message_text, step_by_step = step_by_step, tab_override = tab_override)
    shiny::showNotification(
      paste(label, "failed:", message_text),
      type = "error",
      duration = NULL
    )
    NULL
  }

  stop_full_workflow_at <- function(label, e, tab_override = NULL) {
    stage_error(label, e, step_by_step = TRUE, tab_override = tab_override)
    workflow_error <- simpleError(paste(label, "failed:", conditionMessage(e)))
    class(workflow_error) <- c("full_workflow_stage_error", class(workflow_error))
    stop(workflow_error)
  }

  set_full_workflow_tab_lock <- function(locked = FALSE) {
    session$sendCustomMessage(
      "gdsp-lock-analysis-tabs",
      list(
        locked = isTRUE(locked),
        labels = c(
          "QC",
          "Segment Gene Detection",
          "Normalization",
          "Clustering",
          "Differential Analysis",
          "Plotting Genes of Interest",
          "Spatial Overlay",
          "ROI Analysis",
          "Cell Type Deconvolution",
          "Pathway and TF Activity",
          "Pathway Analysis",
          "GSEA Analysis",
          "Gene Ontology"
        )
      )
    )
    invisible(NULL)
  }

  run_full_workflow_stage <- function(label, detail, progress, expr, tab_override = NULL) {
    gdsp_console_event(paste0("[Full workflow] ", label, " (", detail, ")"), type = "event", logger = run_console)
    tryCatch(
      force(expr),
      error = function(e) stop_full_workflow_at(label, e, tab_override = tab_override)
    )
  }

  current_import_config <- function() {
    if (is.null(input$pheno_sheet) || !nzchar(input$pheno_sheet)) {
      stop("Please choose the annotation sheet.", call. = FALSE)
    }
    if (is.null(input$pheno_dcc_col) || !nzchar(input$pheno_dcc_col)) {
      stop("Please choose the sample ID column.", call. = FALSE)
    }
    if (length(input$protocol_cols %||% character()) == 0) {
      stop("Please choose at least one protocol data column.", call. = FALSE)
    }
    if (length(input$experiment_cols %||% character()) == 0) {
      stop("Please choose at least one experiment data column.", call. = FALSE)
    }

    list(
      sheet = input$pheno_sheet,
      phenoDataDccColName = input$pheno_dcc_col,
      protocolDataColNames = input$protocol_cols,
      experimentDataColNames = input$experiment_cols
    )
  }

  current_meta_config <- function() {
    for (nm in c("analysis_slide_col", "analysis_group_col", "analysis_segment_col")) {
      if (is.null(input[[nm]]) || !nzchar(input[[nm]])) {
        stop("Please choose the slide, group, and segment columns.", call. = FALSE)
      }
    }

    list(
      slide_col = input$analysis_slide_col,
      group_col = input$analysis_group_col,
      segment_col = input$analysis_segment_col
    )
  }

  current_qc_params <- function() {
    list(
      minSegmentReads = as.numeric(input$qc_minSegmentReads),
      percentTrimmed = as.numeric(input$qc_percentTrimmed),
      percentStitched = as.numeric(input$qc_percentStitched),
      percentAligned = as.numeric(input$qc_percentAligned),
      percentSaturation = as.numeric(input$qc_percentSaturation),
      minNegativeCount = as.numeric(input$qc_minNegativeCount),
      maxNTCCount = as.numeric(input$qc_maxNTCCount),
      minNuclei = as.numeric(input$qc_minNuclei),
      minArea = as.numeric(input$qc_minArea)
    )
  }

  use_passed_samples_only <- function() {
    identical(input$qc_sample_scope %||% "pass_only", "pass_only")
  }

  norm_log_elt_name <- function(to_elt) {
    to_elt <- to_elt %||% "q_norm"
    if (identical(to_elt, "q_norm")) {
      return("log_q")
    }
    if (identical(to_elt, "neg_norm")) {
      return("log_neg")
    }
    paste0("log_", safe_name(to_elt))
  }

  current_segment_params <- function() {
    list(
      cutoff = as.numeric(input$segment_cutoff %||% 2),
      minLOQ = as.numeric(input$segment_minLOQ %||% 2),
      goi = parse_segment_goi(input$segment_goi_text %||% "", default_genes = segment_default_goi())
    )
  }

  current_norm_params <- function() {
    method <- input$norm_method %||% "quant"
    to_elt <- input$norm_to_elt %||% "q_norm"
    correction_method <- tolower(clean_text(input$batch_correction_method %||% "none"))
    list(
      ann_of_interest = input$norm_annotation_col %||% "Segment",
      norm_method = method,
      desired_quantile = as.numeric(input$norm_desired_quantile %||% 0.75),
      from_elt = input$norm_from_elt %||% "exprs",
      to_elt = to_elt,
      log_elt = norm_log_elt_name(to_elt),
      batch_correction_method = correction_method,
      batch_col = input$batch_correction_col %||% "slide_id",
      preserve_cols = input$batch_preserve_cols %||% character(),
      ruv4_k = as.integer(input$batch_ruv4_k %||% 1),
      ruv4_ncg = as.integer(input$batch_ruv4_ncg %||% 200)
    )
  }

  current_cluster_params <- function() {
    tsne_raw <- as.numeric(input$cluster_tsne_perplexity %||% 0)
    list(
      input_elt = input$cluster_input_elt %||% "q_norm",
      log_elt = input$cluster_log_elt %||% "log_q",
      umap_seed = as.numeric(input$cluster_umap_seed %||% 42),
      tsne_perplexity = if (is.finite(tsne_raw) && tsne_raw > 0) tsne_raw else NULL,
      variable_quantile = as.numeric(input$cluster_variable_quantile %||% 0.8),
      max_pcs = as.numeric(input$cluster_max_pcs %||% 30),
      run_tsne = isTRUE(input$cluster_run_tsne %||% TRUE)
    )
  }

  de_compare_col_from_mode <- function(de_mode = "group_mixed") {
    if (de_mode %in% c("group", "group_mixed", "group_pairwise")) {
      return("group")
    }
    if (de_mode %in% c("Segment", "Segment_mixed", "Segment_pairwise")) {
      return("Segment")
    }
    "group"
  }

  de_method_from_mode <- function(de_mode = "group_mixed") {
    if (de_mode %in% c("group_pairwise", "Segment_pairwise")) {
      return("pairwise")
    }
    "mixed"
  }

  current_de_params <- function() {
    de_mode <- input$de_group_var %||% DEFAULT_DE_MODE
    meta_cfg <- tryCatch(current_meta_config(), error = function(e) NULL)
    # Comparing group against itself is meaningless, so a dataset that maps both
    # roles onto the same column always falls back to the segment comparison.
    if (identical(de_mode, "group_mixed") &&
        !is.null(meta_cfg) &&
        identical(meta_cfg$group_col %||% "", meta_cfg$segment_col %||% "")) {
      de_mode <- "Segment_mixed"
    }
    compare_col <- de_compare_col_from_mode(de_mode)
    de_method <- de_method_from_mode(de_mode)
    list(
      de_mode = de_mode,
      de_method = de_method,
      compare_col = compare_col,
      filter_groups = if (identical(compare_col, "Segment")) input$de_filter_groups %||% character() else character(),
      filter_segments = if (identical(compare_col, "group")) input$de_filter_segments %||% character() else character(),
      pairwise_contrasts = if (identical(de_method, "pairwise")) input$de_pairwise_contrasts %||% character() else character(),
      random_effect_col = input$de_random_effect_col %||% "slide_id",
      significance_metric = input$de_significance_metric %||% "fdr",
      lfc_cut = as.numeric(input$de_lfc_cut %||% 0.5),
      p_cut = as.numeric(input$de_p_cut %||% 0.05),
      fdr_cut = as.numeric(input$de_fdr_cut %||% 0.05),
      top_n_labels = as.numeric(input$de_top_n_labels %||% 50),
      de_heatmap_cladogram = isTRUE(input$de_heatmap_cladogram %||% TRUE),
      de_heatmap_annotation_cols = {
        cols <- unique(as.character(input$de_heatmap_annotation_cols %||% c("Segment", "group", "slide_id")))
        cols <- cols[!is.na(cols) & nzchar(cols) & cols %in% c("Segment", "group", "slide_id")]
        if (length(cols) == 0) c("Segment", "group", "slide_id") else cols
      }
    )
  }

  sanitize_probability <- function(value, default = 1) {
    value <- suppressWarnings(as.numeric(value))
    if (!is.finite(value)) {
      value <- default
    }
    min(max(value, 0), 1)
  }

  sanitize_positive_count <- function(value, default, min_value = 1) {
    value <- suppressWarnings(as.numeric(value))
    if (!is.finite(value)) {
      value <- default
    }
    max(min_value, value)
  }

  sanitize_gene_set_bounds <- function(min_size, max_size, default_min = 5, default_max = 500, min_floor = 5) {
    min_size <- sanitize_positive_count(min_size, default_min, min_value = min_floor)
    max_size <- sanitize_positive_count(max_size, default_max, min_value = min_floor)
    if (max_size < min_size) {
      max_size <- min_size
    }
    list(min_size = min_size, max_size = max_size)
  }

  available_de_comparison_choices_from_table <- function(de_tbl) {
    de_tbl <- de_tbl %||% data.frame()
    if (!is.data.frame(de_tbl) || nrow(de_tbl) == 0 || !all(c("Subset", "Contrast") %in% colnames(de_tbl))) {
      return(character())
    }

    choice_df <- unique(data.frame(
      Subset = clean_text(de_tbl$Subset),
      Contrast = clean_text(de_tbl$Contrast),
      stringsAsFactors = FALSE
    ))
    choice_df <- choice_df[
      !is.na(choice_df$Subset) & nzchar(choice_df$Subset) &
        !is.na(choice_df$Contrast) & nzchar(choice_df$Contrast),
      , drop = FALSE
    ]
    if (nrow(choice_df) == 0) {
      return(character())
    }

    vapply(seq_len(nrow(choice_df)), function(i) pathway_choice_label(choice_df$Subset[i], choice_df$Contrast[i]), character(1))
  }

  first_de_comparison_choice_from_table <- function(de_tbl) {
    choices <- available_de_comparison_choices_from_table(de_tbl)
    if (length(choices) == 0) {
      return("")
    }
    choices[1]
  }

  available_de_comparison_choices <- function(table_name = "DE Results") {
    available_de_comparison_choices_from_table(rv$de$tables[[table_name]] %||% data.frame())
  }

  first_de_comparison_choice <- function(table_name = "DE Results") {
    first_de_comparison_choice_from_table(rv$de$tables[[table_name]] %||% data.frame())
  }

  de_table_names_for_base <- function(base_name) {
    if (is.null(rv$de) || length(rv$de$tables %||% list()) == 0) {
      return(character())
    }
    {
      table_names <- names(rv$de$tables) %||% character()
      table_names[startsWith(table_names, paste0(base_name, ": "))]
    }
  }

  get_de_table_for_comparison <- function(base_name = "DE Results", comparison_label = "") {
    if (is.null(rv$de) || length(rv$de$tables %||% list()) == 0) {
      return(data.frame())
    }

    comparison_label <- clean_text(comparison_label %||% "")
    specific_name <- if (nzchar(comparison_label)) paste0(base_name, ": ", comparison_label) else ""
    if (nzchar(specific_name)) {
      specific_tbl <- rv$de$tables[[specific_name]]
      if (is.data.frame(specific_tbl) && nrow(specific_tbl) > 0) {
        return(specific_tbl)
      }
    }

    base_tbl <- rv$de$tables[[base_name]] %||% data.frame()
    if (is.data.frame(base_tbl) && nrow(base_tbl) > 0) {
      if (nzchar(comparison_label) && all(c("Subset", "Contrast") %in% colnames(base_tbl))) {
        choice_parts <- strsplit(comparison_label, " \\| ", perl = TRUE)[[1]]
        if (length(choice_parts) >= 2) {
          subset_sel <- clean_text(choice_parts[1])
          contrast_sel <- clean_text(paste(choice_parts[-1], collapse = " | "))
          filtered_tbl <- base_tbl[
            clean_text(base_tbl$Subset) == subset_sel & clean_text(base_tbl$Contrast) == contrast_sel,
            , drop = FALSE
          ]
          if (nrow(filtered_tbl) > 0) {
            return(filtered_tbl)
          }
        }
      }
      return(base_tbl)
    }

    specific_names <- de_table_names_for_base(base_name)
    for (nm in specific_names) {
      tbl_i <- rv$de$tables[[nm]]
      if (is.data.frame(tbl_i) && nrow(tbl_i) > 0) {
        return(tbl_i)
      }
    }

    data.frame()
  }

  first_de_comparison_choice_from_tables <- function(base_name = "DE Results") {
    tbl <- get_de_table_for_comparison(base_name = base_name, comparison_label = "")
    choice <- first_de_comparison_choice_from_table(tbl)
    if (nzchar(choice)) {
      return(choice)
    }

    specific_names <- de_table_names_for_base(base_name)
    if (length(specific_names) == 0) {
      return("")
    }
    sub(paste0("^", base_name, ": "), "", specific_names[1])
  }

  current_pathway_params <- function() {
    gs_bounds <- sanitize_gene_set_bounds(
      min_size = input$pathway_gsea_min_gs_size %||% 5,
      max_size = input$pathway_gsea_max_gs_size %||% 500,
      default_min = 5,
      default_max = 500,
      min_floor = 5
    )

    list(
      comparison_label = clean_text(input$pathway_input_choice %||% first_de_comparison_choice_from_tables("DE Significant Results")),
      organism = selected_analysis_organism(input$pathway_organism, rv$detected_organism),
      show_terms = sanitize_positive_count(input$pathway_show_terms %||% 25, default = 25, min_value = 1),
      show_emap_terms = sanitize_positive_count(input$pathway_show_emap_terms %||% 15, default = 15, min_value = 1),
      show_cnet_terms = sanitize_positive_count(input$pathway_show_cnet_terms %||% 15, default = 15, min_value = 1),
      max_genes_per_term = sanitize_positive_count(input$pathway_max_genes_per_term %||% 25, default = 25, min_value = 1),
      min_mapped_gsea = sanitize_positive_count(input$pathway_min_mapped_gsea %||% 10, default = 10, min_value = 1),
      min_mapped_ora = sanitize_positive_count(input$pathway_min_mapped_ora %||% 10, default = 10, min_value = 1),
      gsea_pvalue_cutoff = sanitize_probability(input$pathway_gsea_pvalue_cutoff %||% 1, default = 1),
      ora_pvalue_cutoff = sanitize_probability(input$pathway_ora_pvalue_cutoff %||% 1, default = 1),
      gsea_min_gs_size = gs_bounds$min_size,
      gsea_max_gs_size = gs_bounds$max_size,
      use_emapplot = isTRUE(input$pathway_use_emapplot %||% TRUE),
      kegg_source = if (identical(input$pathway_kegg_source, "online")) "online" else "msigdb"
    )
  }

  current_gsea_params <- function() {
    gs_bounds <- sanitize_gene_set_bounds(
      min_size = input$gsea_min_gs_size %||% 5,
      max_size = input$gsea_max_gs_size %||% 50,
      default_min = 5,
      default_max = 50,
      min_floor = 5
    )

    list(
      comparison_label = clean_text(input$gsea_input_choice %||% first_de_comparison_choice_from_tables("DE Results")),
      organism = selected_analysis_organism(input$gsea_organism, rv$detected_organism),
      category = input$gsea_category %||% "H",
      score_type = input$gsea_score_type %||% "std",
      min_gs_size = gs_bounds$min_size,
      max_gs_size = gs_bounds$max_size,
      n_perm = sanitize_positive_count(input$gsea_n_perm %||% 100, default = 100, min_value = 10),
      show_terms = sanitize_positive_count(input$gsea_show_terms %||% 10, default = 10, min_value = 1)
    )
  }

  current_go_params <- function() {
    gs_bounds <- sanitize_gene_set_bounds(
      min_size = input$go_min_gs_size %||% 5,
      max_size = input$go_max_gs_size %||% 500,
      default_min = 5,
      default_max = 500,
      min_floor = 5
    )

    list(
      comparison_label = clean_text(input$go_input_choice %||% first_de_comparison_choice_from_tables("DE Significant Results")),
      organism = selected_analysis_organism(input$go_organism, rv$detected_organism),
      ontology = input$go_ontology %||% "ALL",
      p_adjust_method = input$go_p_adjust_method %||% "BH",
      show_terms = sanitize_positive_count(input$go_show_terms %||% 25, default = 25, min_value = 1),
      show_emap_terms = sanitize_positive_count(input$go_show_emap_terms %||% 15, default = 15, min_value = 1),
      show_cnet_terms = sanitize_positive_count(input$go_show_cnet_terms %||% 15, default = 15, min_value = 1),
      max_genes_per_term = sanitize_positive_count(input$go_max_genes_per_term %||% 25, default = 25, min_value = 1),
      pvalue_cutoff = sanitize_probability(input$go_pvalue_cutoff %||% 0.05, default = 0.05),
      qvalue_cutoff = sanitize_probability(input$go_qvalue_cutoff %||% 0.2, default = 0.2),
      min_gs_size = gs_bounds$min_size,
      max_gs_size = gs_bounds$max_size,
      use_emapplot = isTRUE(input$go_use_emapplot %||% TRUE)
    )
  }

  selected_analysis_organism <- function(input_value = NULL, detected_value = NULL, default = "human") {
    input_value <- clean_text(input_value %||% "")
    if (!is.na(input_value) && input_value %in% c("human", "mouse")) {
      return(input_value)
    }

    detected_value <- clean_text(detected_value %||% "")
    if (!is.na(detected_value) && detected_value %in% c("human", "mouse")) {
      return(detected_value)
    }

    default
  }

  overlay_mapping_input_id <- function(slide_id) {
    paste0("overlay_map_", gsub("[^A-Za-z0-9]+", "_", clean_text(slide_id)))
  }

  overlay_uploaded_files <- function() {
    if (!identical(setup_data_source(), "upload")) {
      return(character())
    }
    ome_info <- input$ome_files
    if (!is.data.frame(ome_info) || nrow(ome_info) == 0) {
      return(character())
    }
    as.character(ome_info$name)
  }

  overlay_slide_ids <- function() {
    meta_df <- rv$import$metadata %||% data.frame()
    if (!is.data.frame(meta_df) || nrow(meta_df) == 0 || !"slide_id" %in% colnames(meta_df)) {
      return(character())
    }
    slides <- unique(clean_text(meta_df$slide_id))
    slides <- slides[!is.na(slides) & nzchar(slides)]
    slides <- setdiff(slides, "No Template Control")
    slides
  }

  default_overlay_map_selection <- function(slide_id, ome_names) {
    ome_names <- as.character(ome_names %||% character())
    if (length(ome_names) == 0) {
      return(character())
    }
    slide_key <- canon(slide_id)
    ome_key <- canon(strip_tiff_suffix(ome_names))
    hits <- ome_names[ome_key == slide_key]
    if (length(hits) == 0) {
      hits <- ome_names[grepl(slide_key, ome_key, fixed = TRUE)]
    }
    unique(hits[!is.na(hits) & nzchar(hits)])
  }

  overlay_manual_mapping <- function() {
    slides <- overlay_slide_ids()
    ome_names <- overlay_uploaded_files()
    if (length(slides) == 0 || length(ome_names) == 0) {
      return(list())
    }

    vals <- lapply(slides, function(slide_i) {
      selected <- input[[overlay_mapping_input_id(slide_i)]] %||% default_overlay_map_selection(slide_i, ome_names)
      selected <- clean_text(as.character(selected %||% character()))
      unique(selected[!is.na(selected) & nzchar(selected)])
    })
    names(vals) <- slides
    Filter(function(x) length(x) > 0, vals)
  }

  current_overlay_params <- function() {

    list(
      hi_res = isTRUE(input$overlay_hi_res %||% FALSE),
      preferred_res = as.integer(input$overlay_preferred_res %||% 6L),
      scale_bar_width = as.numeric(input$overlay_scale_bar_width %||% 0.5),
      text_distance = as.numeric(input$overlay_text_distance %||% 130),
      # utils::head guards against a stale client sending more than maxItems.
      color_by = utils::head(as.character(input$overlay_color_by %||% character()), 2L),
      manual_ometiff_map = as.list(overlay_manual_mapping())
    )
  }

  top_de_gene_table <- function(n = 5L) {
    de_tbl <- get_de_table_for_comparison(base_name = "DE Significant Results", comparison_label = first_de_comparison_choice_from_tables("DE Significant Results"))
    if (!is.data.frame(de_tbl) || nrow(de_tbl) == 0) {
      de_tbl <- get_de_table_for_comparison(base_name = "DE Results", comparison_label = first_de_comparison_choice_from_tables("DE Results"))
    }
    if (!is.data.frame(de_tbl) || nrow(de_tbl) == 0) {
      return(data.frame())
    }

    gene_col <- c("Gene", "gene", "SYMBOL", "Symbol")[c("Gene", "gene", "SYMBOL", "Symbol") %in% colnames(de_tbl)][1]
    if (is.na(gene_col) || is.null(gene_col)) {
      return(data.frame())
    }

    estimate_col <- c("Estimate", "logFC", "estimate")[c("Estimate", "logFC", "estimate") %in% colnames(de_tbl)][1]
    metric_col <- c("FDR", "Pr(>|t|)", "P.Value", "pvalue")[c("FDR", "Pr(>|t|)", "P.Value", "pvalue") %in% colnames(de_tbl)][1]
    subset_cols <- intersect(c("Subset", "Contrast"), colnames(de_tbl))

    de_top <- de_tbl
    de_top[[gene_col]] <- clean_text(de_top[[gene_col]])
    de_top <- de_top[!is.na(de_top[[gene_col]]) & nzchar(de_top[[gene_col]]), , drop = FALSE]
    if (nrow(de_top) == 0) {
      return(data.frame())
    }

    if (!is.null(estimate_col) && !is.na(estimate_col)) {
      de_top$..abs_estimate <- abs(suppressWarnings(as.numeric(de_top[[estimate_col]])))
    } else {
      de_top$..abs_estimate <- 0
    }

    if (!is.null(metric_col) && !is.na(metric_col)) {
      de_top$..metric_value <- suppressWarnings(as.numeric(de_top[[metric_col]]))
    } else {
      de_top$..metric_value <- Inf
    }

    pval_col <- c("Pr(>|t|)", "P.Value", "pvalue")[c("Pr(>|t|)", "P.Value", "pvalue") %in% colnames(de_top)][1]
    if (!is.null(pval_col) && !is.na(pval_col)) {
      de_top$..p_value <- suppressWarnings(as.numeric(de_top[[pval_col]]))
    } else {
      de_top$..p_value <- Inf
    }

    de_top <- de_top |>
      dplyr::arrange(..metric_value, dplyr::desc(..abs_estimate), ..p_value)
    de_top <- de_top[!duplicated(de_top[[gene_col]]), , drop = FALSE]
    de_top <- utils::head(de_top, as.integer(n %||% 5L))

    out_cols <- c(gene_col, subset_cols, intersect(c(estimate_col, "FDR", "Pr(>|t|)", "P.Value", "pvalue"), colnames(de_top)))
    out_cols <- out_cols[!is.na(out_cols) & nzchar(out_cols)]
    out <- de_top[, unique(out_cols), drop = FALSE]
    names(out)[names(out) == gene_col] <- "Gene"
    out$Rank <- seq_len(nrow(out))
    out[, c("Rank", setdiff(colnames(out), "Rank")), drop = FALSE]
  }

  top_de_genes <- function(n = 5L) {
    top_tbl <- top_de_gene_table(n = n)
    if (!is.data.frame(top_tbl) || nrow(top_tbl) == 0 || !("Gene" %in% colnames(top_tbl))) {
      return(character())
    }
    unique(clean_text(top_tbl$Gene))
  }

  sync_goi_text_from_de <- function(force = FALSE) {
    top_genes <- top_de_genes(n = 5L)
    current_text <- clean_text(input$goi_plot_text %||% "")
    if (length(top_genes) > 0 && (isTRUE(force) || !nzchar(current_text))) {
      update_goi_plot_text(paste(top_genes, collapse = "\n"))
      append_log("GOI plotting input updated from the top 5 significant DE genes: ", paste(top_genes, collapse = ", "))
    }
    invisible(top_genes)
  }

  current_goi_params <- function(goi_override = NULL) {
    if (!is.null(goi_override) && length(goi_override) > 0) {
      genes <- unique(clean_text(goi_override))
      genes <- genes[!is.na(genes) & nzchar(genes)]
    } else {
      raw_text <- input$goi_plot_text %||% ""
      if (!nzchar(trimws(raw_text))) {
        top_genes <- top_de_genes(n = 5L)
        if (length(top_genes) > 0) {
          genes <- top_genes
        } else {
          genes <- parse_segment_goi(input$segment_goi_text %||% "", default_genes = segment_default_goi())
        }
      } else {
        genes <- parse_segment_goi(raw_text)
      }
    }

    list(
      genes = genes,
      violin_group_col = input$goi_violin_group_col %||% "Segment",
      violin_facet_col = input$goi_violin_facet_col %||% "None",
      scatter_group_col = input$goi_scatter_group_col %||% "group",
      scatter_facet_col = input$goi_scatter_facet_col %||% "None"
    )
  }

  current_setup_log_params <- function() {
    annotation_src <- current_annotation_source()
    if (identical(setup_data_source(), "example")) {
      cfg <- current_example_config()
      example_ome_files <- character()
      example_ome_enabled <- current_example_ome_enabled()
      if (isTRUE(example_ome_enabled)) {
        example_ome_files <- basename(local_example_ome_path())
      }
      return(list(
        input_source = "Load Example Data",
        example_dataset = cfg$label,
        accession = cfg$accession %||% NA_character_,
        dcc_zip = basename(cfg$dcc_zip),
        pkc_file = basename(cfg$pkc_file),
        annotation_file = basename(cfg$annotation_file),
        example_ome_mode = if (isTRUE(example_ome_enabled)) "Use the www/example copy; download from gudalab-rtools.net if missing" else "This example has no OME-TIFF",
        example_ome_files = if (isTRUE(example_ome_enabled)) {
          if (length(example_ome_files) > 0) example_ome_files else "Not found locally; downloaded before the analysis starts"
        } else {
          character()
        },
        pheno_sheet = input$pheno_sheet %||% "None",
        pheno_dcc_col = input$pheno_dcc_col %||% "None",
        protocol_cols = input$protocol_cols %||% character(),
        experiment_cols = input$experiment_cols %||% character(),
        analysis_slide_col = input$analysis_slide_col %||% "None",
        analysis_group_col = input$analysis_group_col %||% "None",
        analysis_segment_col = input$analysis_segment_col %||% "None",
        sankey_cols = input$sankey_cols %||% character()
      ))
    }

    list(
      input_source = "Upload Files",
      dcc_zip = input$dcc_zip$name %||% "None",
      pkc_file = input$pkc_file$name %||% "None",
      annotation_file = annotation_src$name %||% "None",
      ome_files = input$ome_files$name %||% character(),
      pheno_sheet = input$pheno_sheet %||% "None",
      pheno_dcc_col = input$pheno_dcc_col %||% "None",
      protocol_cols = input$protocol_cols %||% character(),
      experiment_cols = input$experiment_cols %||% character(),
      analysis_slide_col = input$analysis_slide_col %||% "None",
      analysis_group_col = input$analysis_group_col %||% "None",
      analysis_segment_col = input$analysis_segment_col %||% "None",
      sankey_cols = input$sankey_cols %||% character()
    )
  }

  current_qc_log_params <- function() {
    c(
      list(sample_scope = if (use_passed_samples_only()) "Use only QC-passed samples" else "Use all samples"),
      current_qc_params()
    )
  }

  current_segment_log_params <- function() {
    params <- current_segment_params()
    list(
      cutoff = params$cutoff,
      minLOQ = params$minLOQ,
      goi = params$goi
    )
  }

  ensure_staged <- function() {
    if (!is.null(rv$staged)) {
      return(rv$staged)
    }

    rv$staged <- if (identical(setup_data_source(), "example")) {
      include_example_ome <- current_example_ome_enabled()
      example_ome_paths <- if (isTRUE(include_example_ome)) {
        ensure_example_ome_available(show_progress = TRUE)
      } else {
        character()
      }
      stage_example_args <- list(session_dir = rv$session_dir, dataset_id = selected_example_dataset_id())
      stage_example_fn <- get0("stage_example_files", mode = "function", inherits = TRUE)
      if (!is.function(stage_example_fn)) {
        stop("The example data staging helper is not available.", call. = FALSE)
      }

      fn_formals <- tryCatch(names(formals(stage_example_fn)), error = function(e) character())
      if ("include_ome" %in% fn_formals) {
        stage_example_args$include_ome <- isTRUE(include_example_ome)
      }
      if ("ome_source_paths" %in% fn_formals) {
        stage_example_args$ome_source_paths <- example_ome_paths
      }

      do.call(stage_example_fn, stage_example_args)
    } else {
      stage_uploaded_files(
        dcc_zip = input$dcc_zip,
        pkc_file = input$pkc_file,
        annotation_file = input$annotation_file,
        ome_files = input$ome_files,
        session_dir = rv$session_dir
      )
    }
    rv$staged
  }

  run_import_step <- function() {
    if (!is.null(rv$import)) {
      return(rv$import)
    }

    append_param_log("Load data", current_setup_log_params())
    rv$import <- run_geomx_import(
      staged = ensure_staged(),
      import_config = current_import_config(),
      meta_config = current_meta_config()
    )
    imported_organism <- clean_text(rv$import$detected_organism %||% "unknown")
    rv$detected_organism <- if (imported_organism %in% c("human", "mouse")) imported_organism else NULL
    clear_analysis_error("Setup")
    append_log(
      "Import completed: ",
      ncol(rv$import$data),
      " AOIs and ",
      nrow(rv$import$data),
      " features. Organism detected from PKC: ",
      imported_organism,
      "."
    )
    rebuild_registries()
    rv$import
  }

  run_qc_step <- function() {
    if (!is.null(rv$qc)) {
      return(rv$qc)
    }

    append_param_log("QC", current_qc_log_params())
    rv$qc <- run_qc_pipeline(
      demoData = run_import_step()$data,
      fill_by = "Segment",
      filter_pass_only = use_passed_samples_only(),
      qc_params = current_qc_params()
    )
    clear_analysis_error("QC")
    append_log(
      "QC completed: ",
      ncol(rv$qc$data),
      " AOIs and ",
      nrow(rv$qc$data),
      " features remain after filtering."
    )
    rebuild_registries()
    rv$qc
  }

  run_norm_step <- function() {
    if (!is.null(rv$norm)) {
      return(rv$norm)
    }

    norm_params <- current_norm_params()
    append_param_log("Normalization", norm_params)
    rv$norm <- run_normalization_pipeline(
      demoData = run_segment_step()$aggregated_data,
      ann_of_interest = norm_params$ann_of_interest,
      norm_method = norm_params$norm_method,
      desired_quantile = norm_params$desired_quantile,
      from_elt = norm_params$from_elt,
      to_elt = norm_params$to_elt,
      log_elt = norm_params$log_elt,
      batch_correction_method = norm_params$batch_correction_method,
      batch_col = norm_params$batch_col,
      preserve_cols = norm_params$preserve_cols,
      ruv4_k = norm_params$ruv4_k,
      ruv4_ncg = norm_params$ruv4_ncg
    )
    clear_analysis_error("Normalization")
    append_log(
      "Normalization completed: ",
      ncol(rv$norm$data),
      " AOIs and ",
      nrow(rv$norm$data),
      " normalized features."
    )
    rebuild_registries()
    rv$norm
  }

  run_segment_step <- function() {
    if (!is.null(rv$segment)) {
      return(rv$segment)
    }

    seg_params <- current_segment_params()
    append_param_log("Segment Gene Detection", current_segment_log_params())
    rv$segment <- run_segment_gene_pipeline(
      demoData = run_qc_step()$data,
      cutoff = seg_params$cutoff,
      minLOQ = seg_params$minLOQ,
      goi = seg_params$goi
    )
    clear_analysis_error("Segment Gene Detection")
    append_log("Segment Gene Detection completed.")
    rebuild_registries()
    rv$segment
  }

  run_cluster_step <- function() {
    if (!is.null(rv$cluster)) {
      return(rv$cluster)
    }

    cluster_params <- current_cluster_params()
    append_param_log("Clustering", cluster_params)
    rv$cluster <- run_clustering_pipeline(
      target_demoData = run_norm_step()$data,
      input_elt = cluster_params$input_elt,
      log_elt = cluster_params$log_elt,
      umap_seed = cluster_params$umap_seed,
      tsne_perplexity = cluster_params$tsne_perplexity,
      variable_quantile = cluster_params$variable_quantile,
      max_pcs = cluster_params$max_pcs,
      run_tsne = cluster_params$run_tsne
    )
    clear_analysis_error("Clustering")
    append_log("Clustering completed.")
    rebuild_registries()
    rv$cluster
  }

  run_de_step <- function() {
    if (!is.null(rv$de)) {
      return(rv$de)
    }

    de_params <- current_de_params()
    norm_params <- current_norm_params()
    append_param_log(
      "Differential analysis",
      c(
        de_params,
        list(norm_elt = norm_params$to_elt, log_elt = norm_params$log_elt)
      )
    )
    rv$de <- run_differential_pipeline(
      run_norm_step()$data,
      de_mode = de_params$de_mode,
      filter_groups = de_params$filter_groups,
      filter_segments = de_params$filter_segments,
      pairwise_contrasts = de_params$pairwise_contrasts,
      group_label = current_meta_config()$group_col,
      segment_label = current_meta_config()$segment_col,
      norm_elt = norm_params$to_elt,
      log_elt = norm_params$log_elt,
      random_effect_col = de_params$random_effect_col,
      significance_metric = de_params$significance_metric,
      lfc_cut = de_params$lfc_cut,
      p_cut = de_params$p_cut,
      fdr_cut = de_params$fdr_cut,
      top_n_labels = de_params$top_n_labels,
      de_heatmap_cladogram = de_params$de_heatmap_cladogram,
      de_heatmap_annotation_cols = de_params$de_heatmap_annotation_cols
    )
    rv$pathway <- NULL
    rv$gsea <- NULL
    rv$go <- NULL
    rv$pathway_params_used <- NULL
    rv$gsea_params_used <- NULL
    rv$go_params_used <- NULL
    if (length(rv$de$notes %||% character()) > 0) {
      for (note in unique(rv$de$notes)) {
        append_log(note)
      }
    }
    clear_analysis_error("Differential Analysis")
    append_log("Differential analysis completed.")
    rebuild_registries()
    rv$de
  }

  run_goi_step <- function(goi_override = NULL) {
    if (!is.null(rv$goi)) {
      return(rv$goi)
    }

    goi_params <- current_goi_params(goi_override = goi_override)
    norm_params <- current_norm_params()
    append_param_log(
      "GOI plotting",
      c(
        goi_params,
        list(norm_elt = norm_params$to_elt)
      )
    )
    rv$goi <- run_goi_plot_pipeline(
      target_demoData = run_norm_step()$data,
      goi = goi_params$genes,
      elt = norm_params$to_elt,
      violin_group_col = goi_params$violin_group_col,
      violin_facet_col = goi_params$violin_facet_col,
      scatter_group_col = goi_params$scatter_group_col,
      scatter_facet_col = goi_params$scatter_facet_col
    )
    top_de_tbl <- top_de_gene_table(n = 5L)
    if (is.data.frame(top_de_tbl) && nrow(top_de_tbl) > 0) {
      rv$goi$tables[["Top 5 Significant DE Genes"]] <- top_de_tbl
    }
    clear_analysis_error("Plotting Genes of Interest")
    append_log("Plotting Genes of Interest completed.")
    rebuild_registries()
    rv$goi
  }

  run_goi_full_workflow_step <- function(primary_goi = character(), fallback_goi = character()) {
    primary_goi <- unique(clean_text(primary_goi %||% character()))
    primary_goi <- primary_goi[!is.na(primary_goi) & nzchar(primary_goi)]
    fallback_goi <- unique(clean_text(fallback_goi %||% character()))
    fallback_goi <- fallback_goi[!is.na(fallback_goi) & nzchar(fallback_goi)]

    rv$goi <- NULL
    rebuild_registries()
    result <- run_goi_step(goi_override = primary_goi)

    if (length(result$plots %||% list()) > 0 || length(fallback_goi) == 0) {
      return(result)
    }

    if (identical(sort(primary_goi), sort(fallback_goi))) {
      return(result)
    }

    append_log(
      "GOI plotting produced no plots with the primary full-workflow genes. Retrying with fallback GOI list: ",
      paste(fallback_goi, collapse = ", ")
    )
    update_goi_plot_text(paste(fallback_goi, collapse = "\n"))
    rv$goi <- NULL
    rebuild_registries()
    run_goi_step(goi_override = fallback_goi)
  }

  run_overlay_step <- function() {
    if (!is.null(rv$overlay)) {
      return(rv$overlay)
    }

    staged <- ensure_staged()
    if (length(staged$ome_paths) == 0) {
      stop("Upload one or more OME-TIFF files to run the spatial overlay step.", call. = FALSE)
    }

    overlay_params <- current_overlay_params()
    append_param_log(
      "Spatial overlay",
      c(
        overlay_params,
        list(ome_files = basename(staged$ome_paths))
      )
    )
    rv$overlay <- run_spatial_overlay_pipeline(
      run_cluster_step()$data,
      staged$ome_paths,
      hi_res = overlay_params$hi_res,
      preferred_res = overlay_params$preferred_res,
      scale_bar_width = overlay_params$scale_bar_width,
      text_distance = overlay_params$text_distance,
      manual_ometiff_map = overlay_manual_mapping(),
      color_by = overlay_params$color_by
    )
    clear_analysis_error("Spatial Overlay")
    append_log("Spatial overlay step completed.")
    rebuild_registries()
    rv$overlay
  }

  parse_gene_text <- function(text) {
    text <- paste(text %||% "", collapse = "\n")
    genes <- unlist(strsplit(gsub("[\r\n;]+", ",", text), ",", fixed = TRUE), use.names = FALSE)
    genes <- unique(clean_text(genes))
    genes[!is.na(genes) & nzchar(genes)]
  }

  none_to_empty <- function(x) {
    x <- as.character(x %||% "")[1]
    if (is.na(x) || identical(x, "None")) "" else x
  }

  current_roi_params <- function() {
    list(
      section_col = none_to_empty(input$roi_section_col),
      x_col = none_to_empty(input$roi_x_col),
      y_col = none_to_empty(input$roi_y_col),
      label_col = none_to_empty(input$roi_label_col),
      type_col = "Segment",
      group_col = "group",
      type_base = none_to_empty(input$roi_type_base),
      cpn_cutoff = as.numeric(input$roi_cpn_cutoff %||% 500),
      feature_genes = parse_gene_text(input$roi_feature_genes),
      feature_sections = as.character(input$roi_feature_sections %||% character()),
      subset_col = none_to_empty(input$roi_subset_col),
      subset_values = as.character(input$roi_subset_values %||% character()),
      contrast_col = none_to_empty(input$roi_contrast_col),
      contrast_a = none_to_empty(input$roi_contrast_a),
      contrast_b = none_to_empty(input$roi_contrast_b),
      contrast_genes = parse_gene_text(input$roi_contrast_genes),
      lfc_cut = as.numeric(input$roi_lfc_cut %||% 1),
      fdr_cut = as.numeric(input$roi_fdr_cut %||% 0.05),
      norm_elt = current_norm_params()$to_elt
    )
  }

  run_roi_step <- function() {
    if (!is.null(rv$roi)) {
      return(rv$roi)
    }
    roi_params <- current_roi_params()
    append_param_log("ROI analysis", roi_params)
    rv$roi <- run_roi_analysis_pipeline(
      norm_object = run_norm_step()$data,
      raw_object = run_import_step()$data,
      params = roi_params
    )
    for (note in unique(rv$roi$notes %||% character())) {
      append_log("ROI analysis: ", note)
    }
    clear_analysis_error("ROI Analysis")
    append_log("ROI analysis completed: ", length(rv$roi$plots), " figures and ", length(rv$roi$tables), " tables.")
    rebuild_registries()
    rv$roi
  }

  roi_column_levels <- function(col) {
    meta_df <- rv$import$metadata %||% data.frame()
    col <- none_to_empty(col)
    if (!nzchar(col) || !(col %in% colnames(meta_df))) {
      return(character())
    }
    sort(unique(stats::na.omit(clean_text(as.character(meta_df[[col]])))))
  }

  roi_example_default <- function(name) {
    if (!identical(setup_data_source(), "example")) {
      return(NULL)
    }
    current_example_config()$analysis_defaults[[name]]
  }

  observeEvent(list(rv$import, input$roi_section_col), {
    levels_i <- roi_column_levels(input$roi_section_col)
    current <- intersect(isolate(input$roi_feature_sections %||% character()), levels_i)
    if (length(current) == 0) {
      current <- intersect(as.character(roi_example_default("roi_feature_sections") %||% character()), levels_i)
    }
    shiny::updateSelectizeInput(session, "roi_feature_sections", choices = levels_i, selected = current, server = FALSE)
  }, ignoreInit = FALSE)

  observeEvent(list(rv$import, input$roi_subset_col), {
    levels_i <- roi_column_levels(input$roi_subset_col)
    current <- intersect(isolate(input$roi_subset_values %||% character()), levels_i)
    if (length(current) == 0) {
      current <- intersect(as.character(roi_example_default("roi_subset_values") %||% character()), levels_i)
    }
    shiny::updateSelectizeInput(session, "roi_subset_values", choices = levels_i, selected = current, server = FALSE)
  }, ignoreInit = FALSE)

  observeEvent(list(rv$import, input$roi_contrast_col), {
    levels_i <- roi_column_levels(input$roi_contrast_col)
    pick_level <- function(input_id, default_name, position) {
      current <- isolate(input[[input_id]] %||% "")
      if (current %in% levels_i) {
        return(current)
      }
      ex <- as.character(roi_example_default(default_name) %||% "")[1]
      if (!is.na(ex) && ex %in% levels_i) {
        return(ex)
      }
      if (length(levels_i) >= position) levels_i[position] else if (length(levels_i) > 0) levels_i[1] else character()
    }
    shiny::updateSelectInput(session, "roi_contrast_a", choices = levels_i, selected = pick_level("roi_contrast_a", "roi_contrast_a", 2L))
    shiny::updateSelectInput(session, "roi_contrast_b", choices = levels_i, selected = pick_level("roi_contrast_b", "roi_contrast_b", 1L))
  }, ignoreInit = FALSE)

  observeEvent(input$run_roi, with_live_console("Run ROI analysis", "roi", {
    tryCatch({
      run_norm_step()
      rv$roi <- NULL
      run_roi_step()
      shiny::showNotification("ROI analysis (VoltRon) completed.", type = "message")
    }, error = function(e) {
      stage_error("ROI analysis", e)
    })
  }), ignoreInit = TRUE)

  run_pathway_step <- function(comparison_override = NULL, organism_override = NULL) {
    if (!is.null(rv$pathway)) {
      return(rv$pathway)
    }

    pathway_params <- current_pathway_params()
    if (!is.null(comparison_override) && nzchar(comparison_override)) {
      pathway_params$comparison_label <- comparison_override
    }
    if (!is.null(organism_override) && nzchar(organism_override)) {
      pathway_params$organism <- organism_override
    }
    run_de_step()
    if (!nzchar(pathway_params$comparison_label)) {
      pathway_params$comparison_label <- first_de_comparison_choice_from_tables("DE Significant Results")
    }
    de_sig <- get_de_table_for_comparison("DE Significant Results", pathway_params$comparison_label)
    de_ranked <- get_de_table_for_comparison("DE Results", pathway_params$comparison_label)
    append_param_log("Pathway analysis", pathway_params)
    rv$pathway <- run_pathway_analysis_pipeline(
      significant_de = de_sig,
      ranked_de = de_ranked,
      comparison_label = pathway_params$comparison_label,
      organism = pathway_params$organism,
      show_terms = pathway_params$show_terms,
      show_emap_terms = pathway_params$show_emap_terms,
      show_cnet_terms = pathway_params$show_cnet_terms,
      max_genes_per_term = pathway_params$max_genes_per_term,
      min_mapped_gsea = pathway_params$min_mapped_gsea,
      min_mapped_ora = pathway_params$min_mapped_ora,
      gsea_pvalue_cutoff = pathway_params$gsea_pvalue_cutoff,
      ora_pvalue_cutoff = pathway_params$ora_pvalue_cutoff,
      gsea_min_gs_size = pathway_params$gsea_min_gs_size,
      gsea_max_gs_size = pathway_params$gsea_max_gs_size,
      use_emapplot = pathway_params$use_emapplot,
      kegg_source = pathway_params$kegg_source
    )
    rv$pathway_params_used <- pathway_params
    clear_analysis_error("Pathway Analysis")
    append_log("Pathway analysis completed.")
    rebuild_registries()
    rv$pathway
  }


  run_gsea_step <- function(comparison_override = NULL, organism_override = NULL) {
    if (!is.null(rv$gsea)) {
      return(rv$gsea)
    }

    gsea_params <- current_gsea_params()
    if (!is.null(comparison_override) && nzchar(comparison_override)) {
      gsea_params$comparison_label <- comparison_override
    }
    if (!is.null(organism_override) && nzchar(organism_override)) {
      gsea_params$organism <- organism_override
    }
    run_de_step()
    if (!nzchar(gsea_params$comparison_label)) {
      gsea_params$comparison_label <- first_de_comparison_choice_from_tables("DE Results")
    }
    de_tbl <- get_de_table_for_comparison("DE Results", gsea_params$comparison_label)
    append_param_log("GSEA analysis", gsea_params)
    rv$gsea <- run_gsea_analysis_pipeline(
      de_results = de_tbl,
      comparison_label = gsea_params$comparison_label,
      organism = gsea_params$organism,
      category = gsea_params$category,
      score_type = gsea_params$score_type,
      min_gs_size = gsea_params$min_gs_size,
      max_gs_size = gsea_params$max_gs_size,
      n_perm = gsea_params$n_perm,
      show_terms = gsea_params$show_terms
    )
    rv$gsea_params_used <- gsea_params
    clear_analysis_error("GSEA Analysis")
    append_log("GSEA analysis completed.")
    rebuild_registries()
    rv$gsea
  }

  run_go_step <- function(comparison_override = NULL, organism_override = NULL, ontology_override = NULL) {
    if (!is.null(rv$go)) {
      return(rv$go)
    }

    go_params <- current_go_params()
    if (!is.null(comparison_override) && nzchar(comparison_override)) {
      go_params$comparison_label <- comparison_override
    }
    if (!is.null(organism_override) && nzchar(organism_override)) {
      go_params$organism <- organism_override
    }
    if (!is.null(ontology_override) && nzchar(ontology_override)) {
      go_params$ontology <- ontology_override
    }

    run_de_step()
    if (!nzchar(go_params$comparison_label)) {
      go_params$comparison_label <- first_de_comparison_choice_from_tables("DE Significant Results")
    }
    de_sig <- get_de_table_for_comparison("DE Significant Results", go_params$comparison_label)
    append_param_log("Gene Ontology", go_params)
    rv$go <- run_gene_ontology_pipeline(
      significant_de = de_sig,
      comparison_label = go_params$comparison_label,
      organism = go_params$organism,
      ontology = go_params$ontology,
      p_adjust_method = go_params$p_adjust_method,
      show_terms = go_params$show_terms,
      show_emap_terms = go_params$show_emap_terms,
      show_cnet_terms = go_params$show_cnet_terms,
      max_genes_per_term = go_params$max_genes_per_term,
      pvalue_cutoff = go_params$pvalue_cutoff,
      qvalue_cutoff = go_params$qvalue_cutoff,
      min_gs_size = go_params$min_gs_size,
      max_gs_size = go_params$max_gs_size,
      use_emapplot = go_params$use_emapplot
    )
    rv$go_params_used <- go_params
    clear_analysis_error("Gene Ontology")
    append_log("Gene Ontology analysis completed.")
    rebuild_registries()
    rv$go
  }

  observeEvent(
    list(input$setup_data_source, input$example_dataset_id, input$dcc_zip, input$pkc_file, input$annotation_file),
    {
      rotate_session_workspace()
      clear_analysis_results(clear_annotation = TRUE)
      append_log("Setup input source or primary files updated. Previous analysis results were cleared.")
    },
    ignoreInit = TRUE
  )

  observeEvent(input$ome_files, {
    rotate_session_workspace()
    rv$staged <- NULL
    rv$overlay <- NULL
    rebuild_registries()
    append_log("OME-TIFF files updated. Spatial overlay results were cleared.")
  }, ignoreInit = TRUE)

  observeEvent(input$overlay_example_ome_mode, {
    if (identical(setup_data_source(), "example")) {
      rotate_session_workspace()
      rv$staged <- NULL
      rv$overlay <- NULL
      rebuild_registries()
      append_log("Example OME-TIFF mode updated. Spatial overlay results were cleared.")
      sync_example_ome_status()
    }
  }, ignoreInit = TRUE)

  observe({
    input$setup_data_source
    input$example_dataset_id
    input$ome_files
    input$overlay_example_ome_mode
    rv$import
    rv$staged
    sync_analysis_tab_state()
  })

  observeEvent(
    list(input$overlay_hi_res, input$overlay_preferred_res, input$overlay_scale_bar_width, input$overlay_text_distance, overlay_manual_mapping()),
    {
      if (!is.null(rv$overlay)) {
        rv$overlay <- NULL
        rebuild_registries()
        append_log("Spatial-overlay parameters changed. Overlay results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(list(input$setup_data_source, input$example_dataset_id, input$annotation_file), {
    annotation_src <- current_annotation_source()
    if (is.null(annotation_src)) {
      shiny::updateSelectInput(session, "pheno_sheet", choices = character(), selected = character())
      rv$annotation_preview <- NULL
      rv$full_annotation <- NULL
      rv$sankey <- NULL
      rebuild_registries()
      return()
    }

    tryCatch({
      sheets <- get_excel_sheets(annotation_src$path)
      preferred_sheet <- if (identical(setup_data_source(), "example")) {
        current_example_config()$defaults$pheno_sheet %||% NULL
      } else {
        NULL
      }
      selected_sheet <- default_annotation_sheet(
        sheets = sheets,
        preferred = preferred_sheet,
        current = isolate(input$pheno_sheet)
      )
      shiny::updateSelectInput(
        session,
        "pheno_sheet",
        choices = sheets,
        selected = selected_sheet
      )
      append_log("Annotation workbook loaded: ", annotation_src$name)
    }, error = function(e) {
      stage_error("Annotation workbook preview", e)
    })
  }, ignoreInit = FALSE)

  observeEvent(
    list(input$setup_data_source, input$example_dataset_id, input$annotation_file, input$pheno_sheet),
    {
      annotation_src <- current_annotation_source()
      if (is.null(annotation_src)) {
        return()
      }

      tryCatch({
        sheets <- get_excel_sheets(annotation_src$path)
        example_defaults <- if (identical(setup_data_source(), "example")) current_example_config()$defaults else list()
        selected_sheet <- default_annotation_sheet(
          sheets = sheets,
          preferred = example_defaults$pheno_sheet %||% NULL,
          current = input$pheno_sheet
        )
        if (length(selected_sheet) == 0) {
          stop("The annotation workbook does not contain a readable worksheet.", call. = FALSE)
        }
        if (!identical(input$pheno_sheet %||% "", selected_sheet)) {
          shiny::updateSelectInput(session, "pheno_sheet", choices = sheets, selected = selected_sheet)
        }

        preview_df <- read_annotation_sheet(annotation_src$path, selected_sheet, n_max = 200)
        full_df <- read_annotation_sheet(annotation_src$path, selected_sheet)
        rv$annotation_preview <- preview_df
        rv$full_annotation <- full_df

        cols <- names(preview_df)
        selected_columns <- annotation_column_selections(cols, example_defaults)
        shiny::updateSelectInput(
          session,
          "pheno_dcc_col",
          choices = cols,
          selected = selected_columns$pheno_dcc_col
        )
        shiny::updateSelectizeInput(
          session,
          "protocol_cols",
          choices = cols,
          selected = selected_columns$protocol_cols,
          server = TRUE
        )
        shiny::updateSelectizeInput(
          session,
          "experiment_cols",
          choices = cols,
          selected = selected_columns$experiment_cols,
          server = TRUE
        )
        shiny::updateSelectInput(
          session,
          "analysis_slide_col",
          choices = cols,
          selected = selected_columns$analysis_slide_col
        )
        shiny::updateSelectInput(
          session,
          "analysis_group_col",
          choices = cols,
          selected = selected_columns$analysis_group_col
        )
        shiny::updateSelectInput(
          session,
          "analysis_segment_col",
          choices = cols,
          selected = selected_columns$analysis_segment_col
        )
        shiny::updateSelectizeInput(
          session,
          "sankey_cols",
          choices = cols,
          selected = selected_columns$sankey_cols,
          server = TRUE
        )

        rebuild_registries()
      }, error = function(e) {
        stage_error("Annotation sheet preview", e)
      })
    },
    ignoreInit = FALSE
  )

  observeEvent(
    list(
      input$pheno_sheet,
      input$pheno_dcc_col,
      input$protocol_cols,
      input$experiment_cols,
      input$analysis_slide_col,
      input$analysis_group_col,
      input$analysis_segment_col
    ),
    {
      if (!is.null(rv$staged) || !is.null(rv$import) || !is.null(rv$qc) || !is.null(rv$segment) || !is.null(rv$norm) || !is.null(rv$cluster) || !is.null(rv$de) || !is.null(rv$goi) || !is.null(rv$overlay) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        clear_analysis_results(clear_annotation = FALSE)
        append_log("Setup settings changed. Loaded data and downstream analysis results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$qc_sample_scope,
      input$qc_minSegmentReads,
      input$qc_percentTrimmed,
      input$qc_percentStitched,
      input$qc_percentAligned,
      input$qc_percentSaturation,
      input$qc_minNegativeCount,
      input$qc_maxNTCCount,
      input$qc_minNuclei,
      input$qc_minArea
    ),
    {
      if (!is.null(rv$qc) || !is.null(rv$segment) || !is.null(rv$norm) || !is.null(rv$cluster) || !is.null(rv$de) || !is.null(rv$goi) || !is.null(rv$overlay) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        rv$qc <- NULL
        rv$segment <- NULL
        rv$norm <- NULL
        rv$cluster <- NULL
        rv$de <- NULL
        rv$goi <- NULL
        rv$overlay <- NULL
        rv$roi <- NULL
        rv$pathway <- NULL
        rv$gsea <- NULL
        rv$go <- NULL
        rv$pathway_params_used <- NULL
        rv$gsea_params_used <- NULL
        rv$go_params_used <- NULL
        rv$analysis_error <- NULL
        rebuild_registries()
        append_log("QC parameters changed. Loaded data was kept, and QC plus downstream results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(input$segment_cutoff, input$segment_minLOQ, input$segment_goi_text),
    {
      if (!is.null(rv$segment) || !is.null(rv$norm) || !is.null(rv$cluster) || !is.null(rv$de) || !is.null(rv$goi) || !is.null(rv$overlay) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        rv$segment <- NULL
        rv$norm <- NULL
        rv$cluster <- NULL
        rv$de <- NULL
        rv$goi <- NULL
        rv$overlay <- NULL
        rv$roi <- NULL
        rv$pathway <- NULL
        rv$gsea <- NULL
        rv$go <- NULL
        rebuild_registries()
        append_log("Segment-gene parameters changed. Downstream results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$norm_method,
      input$norm_annotation_col,
      input$norm_desired_quantile,
      input$norm_from_elt,
      input$norm_to_elt,
      input$batch_correction_method,
      input$batch_correction_col,
      input$batch_preserve_cols,
      input$batch_ruv4_k,
      input$batch_ruv4_ncg
    ),
    {
      if (!is.null(rv$norm) || !is.null(rv$cluster) || !is.null(rv$de) || !is.null(rv$goi) || !is.null(rv$overlay) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        rv$norm <- NULL
        rv$cluster <- NULL
        rv$de <- NULL
        rv$goi <- NULL
        rv$overlay <- NULL
        rv$roi <- NULL
        rv$pathway <- NULL
        rv$gsea <- NULL
        rv$go <- NULL
        rebuild_registries()
        append_log("Normalization parameters changed. Downstream results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$cluster_umap_seed,
      input$cluster_input_elt,
      input$cluster_log_elt,
      input$cluster_tsne_perplexity,
      input$cluster_variable_quantile,
      input$cluster_max_pcs,
      input$cluster_run_tsne
    ),
    {
      if (!is.null(rv$cluster) || !is.null(rv$de) || !is.null(rv$goi) || !is.null(rv$overlay) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        rv$cluster <- NULL
        rv$de <- NULL
        rv$goi <- NULL
        rv$overlay <- NULL
        rv$roi <- NULL
        rv$pathway <- NULL
        rv$gsea <- NULL
        rv$go <- NULL
        rebuild_registries()
        append_log("Clustering parameters changed. Downstream results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$goi_plot_text,
      input$goi_violin_group_col,
      input$goi_violin_facet_col,
      input$goi_scatter_group_col,
      input$goi_scatter_facet_col
    ),
    {
      current_goi_text <- input$goi_plot_text %||% ""
      if (!is.null(rv$goi_programmatic_text) && identical(current_goi_text, rv$goi_programmatic_text)) {
        rv$goi_programmatic_text <- NULL
        return()
      }
      rv$goi_programmatic_text <- NULL

      if (!is.null(rv$goi)) {
        rv$goi <- NULL
        rebuild_registries()
        append_log("GOI plotting parameters changed. GOI plots were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$de_group_var,
      input$de_filter_groups,
      input$de_filter_segments,
      input$de_pairwise_contrasts,
      input$de_significance_metric,
      input$de_lfc_cut,
      input$de_p_cut,
      input$de_fdr_cut,
      input$de_top_n_labels,
      input$de_heatmap_cladogram,
      input$de_heatmap_annotation_cols,
      input$de_random_effect_col
    ),
    {
      if (!is.null(rv$de) || !is.null(rv$pathway) || !is.null(rv$gsea) || !is.null(rv$go)) {
        rv$de <- NULL
        rv$pathway <- NULL
        rv$gsea <- NULL
        rv$go <- NULL
        rv$pathway_params_used <- NULL
        rv$gsea_params_used <- NULL
        rv$go_params_used <- NULL
        rebuild_registries()
        append_log("Differential-analysis parameters changed. DE results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$roi_section_col, input$roi_x_col, input$roi_y_col, input$roi_label_col,
      input$roi_type_base, input$roi_cpn_cutoff, input$roi_feature_genes, input$roi_feature_sections,
      input$roi_subset_col, input$roi_subset_values, input$roi_contrast_col, input$roi_contrast_a,
      input$roi_contrast_b, input$roi_contrast_genes, input$roi_lfc_cut, input$roi_fdr_cut
    ),
    {
      if (!is.null(rv$roi)) {
        rv$roi <- NULL
        rebuild_registries()
        append_log("ROI analysis parameters changed. ROI analysis results were cleared; press Run ROI analysis to update them.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(rv$import, {
    meta_df <- rv$import$metadata %||% data.frame()
    group_choices <- character()
    segment_choices <- character()
    meta_cfg <- rv$import$config$meta %||% list()
    group_label <- meta_cfg$group_col %||% "group"
    segment_label <- meta_cfg$segment_col %||% "Segment"
    annotation_choices <- colnames(meta_df)
    if (length(annotation_choices) > 0) {
      is_example <- identical(setup_data_source(), "example")
      panel_defaults <- if (is_example) current_example_config()$analysis_defaults %||% list() else list()
      prefer_panel_value <- function(default_value, current_value, fallback) {
        if (is_example) {
          c(default_value %||% character(), fallback)
        } else {
          c(current_value %||% character(), default_value %||% character(), fallback)
        }
      }

      shiny::updateSelectInput(
        session,
        "norm_annotation_col",
        choices = annotation_choices,
        selected = default_selected(
          annotation_choices,
          prefer_panel_value(panel_defaults$norm_annotation_col, isolate(input$norm_annotation_col), c("Segment", "group", "slide_id")),
          multiple = FALSE
        )
      )
      shiny::updateSelectInput(
        session,
        "batch_correction_col",
        choices = annotation_choices,
        selected = default_selected(
          annotation_choices,
          prefer_panel_value(panel_defaults$batch_correction_col, isolate(input$batch_correction_col), c("slide_id", "SlideName", "slide")),
          multiple = FALSE
        )
      )
      shiny::updateSelectizeInput(
        session,
        "batch_preserve_cols",
        choices = annotation_choices,
        selected = default_selected(
          annotation_choices,
          prefer_panel_value(panel_defaults$batch_preserve_cols, isolate(input$batch_preserve_cols), c("group", "Segment")),
          multiple = TRUE
        ),
        server = TRUE
      )
      shiny::updateSelectizeInput(
        session,
        "de_heatmap_annotation_cols",
        choices = annotation_choices,
        selected = default_selected(
          annotation_choices,
          prefer_panel_value(panel_defaults$de_heatmap_annotation_cols, isolate(input$de_heatmap_annotation_cols), c("Segment", "group", "slide_id")),
          multiple = TRUE
        ),
        server = TRUE
      )

      # Spatial Overlay colour-by. Restricted to categorical columns with a
      # usable number of levels, so per-AOI identifiers and free text stay out
      # of a list that drives a plot legend.
      overlay_color_choices <- annotation_choices[vapply(annotation_choices, function(nm) {
        x <- meta_df[[nm]]
        if (is.null(x) || is.numeric(x) || inherits(x, "Date")) {
          return(FALSE)
        }
        x <- clean_text(as.character(x))
        x <- x[!is.na(x) & nzchar(x)]
        n <- length(unique(x))
        n >= 2L && n <= 30L
      }, logical(1))]

      if (length(overlay_color_choices) > 0) {
        overlay_preferred <- intersect(c("Segment", "group", "slide_id"), overlay_color_choices)
        overlay_color_choices <- unique(c(overlay_preferred, setdiff(overlay_color_choices, overlay_preferred)))

        shiny::updateSelectizeInput(
          session,
          "overlay_color_by",
          choices = overlay_color_choices,
          selected = utils::head(
            default_selected(
              overlay_color_choices,
              prefer_panel_value(
                panel_defaults$overlay_color_by,
                isolate(input$overlay_color_by),
                c("Segment", "group")
              ),
              multiple = TRUE
            ),
            2L
          ),
          options = list(maxItems = 2)
        )
      }

      facet_choices <- c("None", annotation_choices)
      for (spec in list(
        list(id = "goi_violin_group_col", choices = annotation_choices, default = panel_defaults$goi_violin_group_col, fallback = c("Segment", "group", "slide_id")),
        list(id = "goi_violin_facet_col", choices = facet_choices, default = panel_defaults$goi_violin_facet_col, fallback = c("None", "group", "slide_id")),
        list(id = "goi_scatter_group_col", choices = annotation_choices, default = panel_defaults$goi_scatter_group_col, fallback = c("group", "Segment", "slide_id")),
        list(id = "goi_scatter_facet_col", choices = facet_choices, default = panel_defaults$goi_scatter_facet_col, fallback = c("None", "group", "slide_id"))
      )) {
        shiny::updateSelectInput(
          session,
          spec$id,
          choices = spec$choices,
          selected = default_selected(
            spec$choices,
            prefer_panel_value(spec$default, isolate(input[[spec$id]]), spec$fallback),
            multiple = FALSE
          )
        )
      }
    }

    if (nrow(meta_df) > 0) {
      if ("group" %in% colnames(meta_df)) {
        group_choices <- unique(clean_text(meta_df$group))
        group_choices <- group_choices[!is.na(group_choices) & nzchar(group_choices) & group_choices != "NA"]
      }
      if ("Segment" %in% colnames(meta_df)) {
        segment_choices <- unique(clean_text(meta_df$Segment))
        segment_choices <- segment_choices[!is.na(segment_choices) & nzchar(segment_choices) & segment_choices != "NA"]
      }
    }

    shiny::updateSelectInput(
      session,
      "de_group_var",
      choices = c(
        stats::setNames("group_mixed", paste0("Mixed model: ", group_label)),
        stats::setNames("group_pairwise", paste0("Pairwise: ", group_label)),
        stats::setNames("Segment_mixed", paste0("Mixed model: ", segment_label)),
        stats::setNames("Segment_pairwise", paste0("Pairwise: ", segment_label))
      ),
      selected = {
        current_mode <- isolate(input$de_group_var)
        valid_modes <- c("group", "group_mixed", "group_pairwise", "Segment", "Segment_mixed", "Segment_pairwise")
        example_mode <- if (identical(setup_data_source(), "example")) {
          as.character(current_example_config()$analysis_defaults$de_mode %||% "")[1]
        } else {
          ""
        }

        # A built-in example can name its own mode (the COVID-19 lung example
        # compares conditions with a mixed model). Otherwise the mixed model on
        # the segment column is the default, and a mode the user has already
        # chosen is preserved across re-imports.
        if (example_mode %in% valid_modes) {
          example_mode
        } else if (current_mode %in% valid_modes) {
          current_mode
        } else {
          DEFAULT_DE_MODE
        }
      }
    )

    if (length(annotation_choices) > 0) {
      is_example_import <- identical(setup_data_source(), "example")
      roi_defaults <- if (is_example_import) current_example_config()$analysis_defaults %||% list() else list()
      pick_default <- function(example_value, current_value, fallback, choices) {
        prefs <- if (is_example_import) {
          c(example_value %||% character(), fallback)
        } else {
          c(current_value %||% character(), example_value %||% character(), fallback)
        }
        default_selected(choices, prefs, multiple = FALSE)
      }
      with_none <- c("None", annotation_choices)

      shiny::updateSelectInput(
        session,
        "de_random_effect_col",
        choices = annotation_choices,
        selected = pick_default(roi_defaults$de_random_effect_col, isolate(input$de_random_effect_col), c("slide_id"), annotation_choices)
      )
      shiny::updateSelectInput(
        session,
        "roi_section_col",
        choices = annotation_choices,
        selected = pick_default(roi_defaults$roi_section_col, isolate(input$roi_section_col), roi_section_candidates(), annotation_choices)
      )
      shiny::updateSelectInput(
        session,
        "roi_x_col",
        choices = with_none,
        selected = pick_default(roi_defaults$roi_x_col, isolate(input$roi_x_col), c(roi_x_candidates(), "None"), with_none)
      )
      shiny::updateSelectInput(
        session,
        "roi_y_col",
        choices = with_none,
        selected = pick_default(roi_defaults$roi_y_col, isolate(input$roi_y_col), c(roi_y_candidates(), "None"), with_none)
      )
      # ROI names usually live in the protocol columns (for example Aoi / Roi),
      # which are not part of the phenotype table, so offer them as well.
      label_choices <- unique(c("None", isolate(input$protocol_cols %||% character()), annotation_choices))
      shiny::updateSelectInput(
        session,
        "roi_label_col",
        choices = label_choices,
        selected = pick_default(roi_defaults$roi_label_col, isolate(input$roi_label_col), c(roi_label_candidates(), "None"), label_choices)
      )
      shiny::updateSelectInput(
        session,
        "roi_subset_col",
        choices = with_none,
        selected = pick_default(roi_defaults$roi_subset_col, isolate(input$roi_subset_col), c("None"), with_none)
      )
      shiny::updateSelectInput(
        session,
        "roi_contrast_col",
        choices = with_none,
        selected = pick_default(roi_defaults$roi_contrast_col, isolate(input$roi_contrast_col), c(roi_section_candidates(), "None"), with_none)
      )
      seg_levels <- sort(unique(stats::na.omit(clean_text(meta_df$Segment %||% character()))))
      shiny::updateSelectInput(
        session,
        "roi_type_base",
        choices = seg_levels,
        selected = pick_default(roi_defaults$roi_type_base, isolate(input$roi_type_base), c("vessel", seg_levels), seg_levels)
      )
      if (is_example_import) {
        shiny::updateNumericInput(session, "roi_cpn_cutoff", value = roi_defaults$roi_cpn_cutoff %||% 500)
        shiny::updateTextAreaInput(session, "roi_feature_genes", value = paste(roi_defaults$roi_feature_genes %||% character(), collapse = "\n"))
        shiny::updateTextAreaInput(session, "roi_contrast_genes", value = paste(roi_defaults$roi_contrast_genes %||% character(), collapse = "\n"))
      }
    }

    shiny::updateSelectizeInput(
      session,
      "de_filter_groups",
      label = paste0("Keep ", group_label, "(s) [optional]"),
      choices = group_choices,
      selected = isolate(intersect(input$de_filter_groups %||% character(), group_choices)),
      server = FALSE
    )
    shiny::updateSelectizeInput(
      session,
      "de_filter_segments",
      label = paste0("Keep ", segment_label, "(s) [optional]"),
      choices = segment_choices,
      selected = isolate(intersect(input$de_filter_segments %||% character(), segment_choices)),
      server = FALSE
    )
    detected_choice <- rv$detected_organism %||% "auto"
    for (input_id in c("pathway_organism", "go_organism", "gsea_organism")) {
      current_choice <- shiny::isolate(input[[input_id]] %||% "auto")
      shiny::updateSelectInput(
        session,
        input_id,
        selected = if (identical(current_choice, "auto")) detected_choice else current_choice
      )
    }
  }, ignoreInit = FALSE)

  observeEvent(
    list(input$gsea_organism, rv$detected_organism),
    {
      gsea_org <- selected_analysis_organism(input$gsea_organism, rv$detected_organism)
      gsea_choices <- if (identical(gsea_org, "mouse")) {
        c(
          "Hallmark gene sets (MH)" = "H",
          "Positional gene sets (M1)" = "C1",
          "Curated gene sets (M2)" = "C2",
          "Regulatory target gene sets (M3)" = "C3",
          "Ontology gene sets (M5)" = "C5",
          "Immunologic signature gene sets (M7)" = "C7",
          "Cell type signature gene sets (M8)" = "C8"
        )
      } else {
        c(
          "Hallmark gene sets (H)" = "H",
          "Positional gene sets (C1)" = "C1",
          "Curated gene sets (C2)" = "C2",
          "Regulatory target gene sets (C3)" = "C3",
          "Computational gene sets (C4)" = "C4",
          "Ontology gene sets (C5)" = "C5",
          "Oncogenic signature gene sets (C6)" = "C6",
          "Immunologic signature gene sets (C7)" = "C7",
          "Cell type signature gene sets (C8)" = "C8",
          "Computational perturbation signature gene sets (C9)" = "C9"
        )
      }

      selected_gsea_category <- isolate(input$gsea_category %||% "H")
      if (!selected_gsea_category %in% unname(gsea_choices)) {
        selected_gsea_category <- "H"
      }

      shiny::updateSelectInput(
        session,
        "gsea_category",
        choices = gsea_choices,
        selected = selected_gsea_category
      )
    },
    ignoreInit = FALSE
  )

  observe({
    meta_df <- rv$import$metadata %||% data.frame()
    mode <- input$de_group_var %||% DEFAULT_DE_MODE
    group_label <- (rv$import$config$meta %||% list())$group_col %||% "group"
    segment_label <- (rv$import$config$meta %||% list())$segment_col %||% "Segment"
    compare_col <- de_compare_col_from_mode(mode)
    compare_label <- if (identical(compare_col, "group")) group_label else segment_label

    compare_choices <- character()
    if (nrow(meta_df) > 0 && compare_col %in% colnames(meta_df)) {
      compare_choices <- sanitize_non_missing_levels(meta_df[[compare_col]], column_name = compare_col)
    }
    pairwise_choices <- make_requested_pairwise_contrasts(compare_choices, column_name = compare_col)

    shiny::updateSelectizeInput(
      session,
      "de_pairwise_contrasts",
      label = paste0("Pairwise ", compare_label, " contrasts [optional]"),
      choices = pairwise_choices,
      selected = isolate(intersect(input$de_pairwise_contrasts %||% character(), pairwise_choices)),
      server = FALSE
    )
  })

  observeEvent(
    list(
      input$pathway_input_choice,
      input$pathway_organism,
      input$pathway_show_terms,
      input$pathway_show_emap_terms,
      input$pathway_show_cnet_terms,
      input$pathway_max_genes_per_term,
      input$pathway_min_mapped_gsea,
      input$pathway_min_mapped_ora,
      input$pathway_gsea_pvalue_cutoff,
      input$pathway_ora_pvalue_cutoff,
      input$pathway_gsea_min_gs_size,
      input$pathway_gsea_max_gs_size,
      input$pathway_use_emapplot
    ),
    {
      if (!is.null(rv$pathway) && !analysis_params_match(current_pathway_params(), rv$pathway_params_used)) {
        rv$pathway <- NULL
        rv$pathway_params_used <- NULL
        rebuild_registries()
        append_log("Pathway-analysis parameters changed. Pathway results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$gsea_input_choice,
      input$gsea_organism,
      input$gsea_category,
      input$gsea_score_type,
      input$gsea_min_gs_size,
      input$gsea_max_gs_size,
      input$gsea_n_perm,
      input$gsea_show_terms
    ),
    {
      if (!is.null(rv$gsea) && !analysis_params_match(current_gsea_params(), rv$gsea_params_used)) {
        rv$gsea <- NULL
        rv$gsea_params_used <- NULL
        rebuild_registries()
        append_log("GSEA-analysis parameters changed. GSEA results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(
    list(
      input$go_input_choice,
      input$go_organism,
      input$go_ontology,
      input$go_p_adjust_method,
      input$go_show_terms,
      input$go_show_emap_terms,
      input$go_show_cnet_terms,
      input$go_max_genes_per_term,
      input$go_pvalue_cutoff,
      input$go_qvalue_cutoff,
      input$go_min_gs_size,
      input$go_max_gs_size,
      input$go_use_emapplot
    ),
    {
      if (!is.null(rv$go) && !analysis_params_match(current_go_params(), rv$go_params_used)) {
        rv$go <- NULL
        rv$go_params_used <- NULL
        rebuild_registries()
        append_log("Gene-Ontology parameters changed. Gene Ontology results were cleared.")
      }
    },
    ignoreInit = TRUE
  )

  observeEvent(input$reset_qc_defaults, {
    qc_defaults <- default_qc_params()
    shiny::updateNumericInput(session, "qc_minSegmentReads", value = qc_defaults$minSegmentReads)
    shiny::updateNumericInput(session, "qc_percentTrimmed", value = qc_defaults$percentTrimmed)
    shiny::updateNumericInput(session, "qc_percentStitched", value = qc_defaults$percentStitched)
    shiny::updateNumericInput(session, "qc_percentAligned", value = qc_defaults$percentAligned)
    shiny::updateNumericInput(session, "qc_percentSaturation", value = qc_defaults$percentSaturation)
    shiny::updateNumericInput(session, "qc_minNegativeCount", value = qc_defaults$minNegativeCount)
    shiny::updateNumericInput(session, "qc_maxNTCCount", value = qc_defaults$maxNTCCount)
    shiny::updateNumericInput(session, "qc_minNuclei", value = qc_defaults$minNuclei)
    shiny::updateNumericInput(session, "qc_minArea", value = qc_defaults$minArea)
    append_log("QC parameter values were reset to defaults.")
  }, ignoreInit = TRUE)

  observeEvent(
    list(rv$full_annotation, input$sankey_cols),
    {
      # While switching datasets the Sankey selection can still hold the
      # previous workbook's columns for a moment; wait for valid columns
      # instead of reporting an error.
      sankey_valid <- intersect(input$sankey_cols %||% character(), colnames(rv$full_annotation %||% data.frame()))
      if (is.null(rv$full_annotation) || length(sankey_valid) < 2) {
        rv$sankey <- NULL
        rebuild_registries()
        return()
      }

      tryCatch({
        rv$sankey <- build_sankey_plot(rv$full_annotation, sankey_valid)
        rebuild_registries()
      }, error = function(e) {
        rv$sankey <- NULL
        rebuild_registries()
        stage_error("Sankey plot", e)
      })
    },
    ignoreInit = FALSE
  )

  observe({
    pathway_choice_values <- available_de_comparison_choices("DE Significant Results")
    gsea_choice_values <- available_de_comparison_choices("DE Results")

    shiny::updateSelectInput(
      session,
      "setup_table_choice",
      choices = names(rv$import$tables %||% list()),
      selected = first_or_current(isolate(input$setup_table_choice), names(rv$import$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "qc_table_choice",
      choices = names(rv$qc$tables %||% list()),
      selected = first_or_current(isolate(input$qc_table_choice), names(rv$qc$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "segment_table_choice",
      choices = names(rv$segment$tables %||% list()),
      selected = first_or_current(isolate(input$segment_table_choice), names(rv$segment$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "segment_plot_choice",
      choices = names(rv$segment$plots %||% list()),
      selected = first_or_current(isolate(input$segment_plot_choice), names(rv$segment$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "norm_table_choice",
      choices = names(rv$norm$tables %||% list()),
      selected = first_or_current(isolate(input$norm_table_choice), names(rv$norm$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "download_table_id",
      choices = names(rv$tables),
      selected = first_or_current(isolate(input$download_table_id), names(rv$tables))
    )
    shiny::updateSelectInput(
      session,
      "download_image_id",
      choices = names(rv$plots),
      selected = first_or_current(isolate(input$download_image_id), names(rv$plots))
    )

    shiny::updateSelectInput(
      session,
      "qc_plot_choice",
      choices = names(rv$qc$plots %||% list()),
      selected = first_or_current(isolate(input$qc_plot_choice), names(rv$qc$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "norm_plot_choice",
      choices = names(rv$norm$plots %||% list()),
      selected = first_or_current(isolate(input$norm_plot_choice), names(rv$norm$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "cluster_table_choice",
      choices = names(rv$cluster$tables %||% list()),
      selected = first_or_current(isolate(input$cluster_table_choice), names(rv$cluster$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "cluster_plot_choice",
      choices = names(rv$cluster$plots %||% list()),
      selected = first_or_current(isolate(input$cluster_plot_choice), names(rv$cluster$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "de_table_choice",
      choices = names(rv$de$tables %||% list()),
      selected = first_or_current(isolate(input$de_table_choice), names(rv$de$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "de_plot_choice",
      choices = names(rv$de$plots %||% list()),
      selected = first_or_current(isolate(input$de_plot_choice), names(rv$de$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "goi_table_choice",
      choices = names(rv$goi$tables %||% list()),
      selected = first_or_current(isolate(input$goi_table_choice), names(rv$goi$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "goi_plot_choice",
      choices = names(rv$goi$plots %||% list()),
      selected = first_or_current(isolate(input$goi_plot_choice), names(rv$goi$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "overlay_table_choice",
      choices = names(rv$overlay$tables %||% list()),
      selected = first_or_current(isolate(input$overlay_table_choice), names(rv$overlay$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "overlay_plot_choice",
      choices = names(filtered_overlay_plots(rv$overlay$plots)),
      selected = first_or_current(isolate(input$overlay_plot_choice), names(filtered_overlay_plots(rv$overlay$plots)))
    )
    shiny::updateSelectInput(
      session,
      "roi_table_choice",
      choices = names(rv$roi$tables %||% list()),
      selected = first_or_current(isolate(input$roi_table_choice), names(rv$roi$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "roi_plot_choice",
      choices = names(rv$roi$plots %||% list()),
      selected = first_or_current(isolate(input$roi_plot_choice), names(rv$roi$plots %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "pathway_input_choice",
      choices = pathway_choice_values,
      selected = first_or_current(isolate(input$pathway_input_choice), pathway_choice_values)
    )
    shiny::updateSelectInput(
      session,
      "go_input_choice",
      choices = pathway_choice_values,
      selected = first_or_current(isolate(input$go_input_choice), pathway_choice_values)
    )
    shiny::updateSelectInput(
      session,
      "gsea_input_choice",
      choices = gsea_choice_values,
      selected = first_or_current(isolate(input$gsea_input_choice), gsea_choice_values)
    )
    shiny::updateSelectInput(
      session,
      "pathway_table_choice",
      choices = names(rv$pathway$tables %||% list()),
      selected = first_or_current(isolate(input$pathway_table_choice), names(rv$pathway$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "gsea_table_choice",
      choices = names(rv$gsea$tables %||% list()),
      selected = first_or_current(isolate(input$gsea_table_choice), names(rv$gsea$tables %||% list()))
    )
    shiny::updateSelectInput(
      session,
      "go_table_choice",
      choices = names(rv$go$tables %||% list()),
      selected = first_or_current(isolate(input$go_table_choice), names(rv$go$tables %||% list()))
    )
  })

  # Live progress: each analysis step moves the progress bar while it runs.
  # A step whose result already exists returns at once and is skipped.
  ensure_staged <- gdsp_progress_track_step("staged", ensure_staged, function() !is.null(shiny::isolate(rv$staged)))
  run_import_step <- gdsp_progress_track_step("import", run_import_step, function() !is.null(shiny::isolate(rv$import)))
  run_qc_step <- gdsp_progress_track_step("qc", run_qc_step, function() !is.null(shiny::isolate(rv$qc)))
  run_segment_step <- gdsp_progress_track_step("segment", run_segment_step, function() !is.null(shiny::isolate(rv$segment)))
  run_norm_step <- gdsp_progress_track_step("norm", run_norm_step, function() !is.null(shiny::isolate(rv$norm)))
  run_cluster_step <- gdsp_progress_track_step("cluster", run_cluster_step, function() !is.null(shiny::isolate(rv$cluster)))
  run_de_step <- gdsp_progress_track_step("de", run_de_step, function() !is.null(shiny::isolate(rv$de)))
  run_goi_step <- gdsp_progress_track_step("goi", run_goi_step, function() !is.null(shiny::isolate(rv$goi)))
  run_overlay_step <- gdsp_progress_track_step("overlay", run_overlay_step, function() !is.null(shiny::isolate(rv$overlay)))
  run_roi_step <- gdsp_progress_track_step("roi", run_roi_step, function() !is.null(shiny::isolate(rv$roi)))
  run_pathway_step <- gdsp_progress_track_step("pathway", run_pathway_step, function() !is.null(shiny::isolate(rv$pathway)))
  run_gsea_step <- gdsp_progress_track_step("gsea", run_gsea_step, function() !is.null(shiny::isolate(rv$gsea)))
  run_go_step <- gdsp_progress_track_step("go", run_go_step, function() !is.null(shiny::isolate(rv$go)))

  observeEvent(input$load_data, with_live_console("Load data", "import", {
    tryCatch({
      ensure_staged()
      run_import_step()
      shiny::showNotification("GeoMx data loaded successfully.", type = "message")
    }, error = function(e) {
      stage_error("Load data", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_qc, with_live_console("Run QC", "qc", {
    tryCatch({
      run_import_step()
      run_qc_step()
      shiny::showNotification("QC completed.", type = "message")
    }, error = function(e) {
      stage_error("QC", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_norm, with_live_console("Run normalization", "norm", {
    tryCatch({
      run_qc_step()
      run_norm_step()
      shiny::showNotification("Normalization completed.", type = "message")
    }, error = function(e) {
      stage_error("Normalization", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_segment, with_live_console("Run segment gene detection", "segment", {
    tryCatch({
      run_qc_step()
      run_segment_step()
      shiny::showNotification("Segment Gene Detection completed.", type = "message")
    }, error = function(e) {
      stage_error("Segment Gene Detection", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_cluster, with_live_console("Run clustering", "cluster", {
    tryCatch({
      run_norm_step()
      run_cluster_step()
      shiny::showNotification("Clustering completed.", type = "message")
    }, error = function(e) {
      stage_error("Clustering", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_de, with_live_console("Run differential analysis", "de", {
    tryCatch({
      run_norm_step()
      run_de_step()
      sync_goi_text_from_de(force = FALSE)
      shiny::showNotification("Differential analysis completed.", type = "message")
    }, error = function(e) {
      stage_error("Differential analysis", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_goi, with_live_console("Draw gene plots", "goi", {
    tryCatch({
      run_norm_step()
      run_goi_step()
      shiny::showNotification("GOI plotting completed.", type = "message")
    }, error = function(e) {
      stage_error("GOI plotting", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_overlay_btn, with_live_console("Draw spatial overlay", "overlay", {
    tryCatch({
      run_cluster_step()
      # run_overlay_step() returns the cached rv$overlay when one exists, so
      # pressing Draw spatial overlay after changing the colour-by columns, resolution,
      # scale bar, or label distance would silently reuse the previous run.
      # An explicit click always means "recompute with the current settings".
      rv$overlay <- NULL
      run_overlay_step()
      shiny::showNotification("Spatial overlay completed.", type = "message")
    }, error = function(e) {
      stage_error("Spatial overlay", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_pathway, with_live_console("Run pathway analysis", "pathway", {
    tryCatch({
      run_de_step()
      run_pathway_step(
        organism_override = selected_analysis_organism(input$pathway_organism, rv$detected_organism)
      )
      shiny::showNotification("Pathway analysis completed.", type = "message")
    }, error = function(e) {
      stage_error("Pathway analysis", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_gsea, with_live_console("Run GSEA", "gsea", {
    tryCatch({
      run_de_step()
      run_gsea_step(
        comparison_override = clean_text(input$gsea_input_choice %||% first_de_comparison_choice_from_tables("DE Results")),
        organism_override = selected_analysis_organism(input$gsea_organism, rv$detected_organism)
      )
      shiny::showNotification("GSEA analysis completed.", type = "message")
    }, error = function(e) {
      stage_error("GSEA Analysis", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_go, with_live_console("Run GO enrichment", "go", {
    tryCatch({
      run_de_step()
      run_go_step(
        comparison_override = clean_text(input$go_input_choice %||% first_de_comparison_choice_from_tables("DE Significant Results")),
        organism_override = selected_analysis_organism(input$go_organism, rv$detected_organism),
        ontology_override = input$go_ontology %||% "ALL"
      )
      shiny::showNotification("Gene Ontology analysis completed.", type = "message")
    }, error = function(e) {
      stage_error("Gene Ontology", e)
    })
  }), ignoreInit = TRUE)

  observeEvent(input$run_all, with_live_console("Run full workflow", c("import", "qc", "segment", "norm", "cluster", "de", "goi", "roi", "pathway", "gsea", "go", if (isTRUE(overlay_step_available()) || (identical(setup_data_source(), "example") && isTRUE(current_example_has_ome()))) "overlay"), {
    tryCatch({
      clear_analysis_error()
      set_full_workflow_tab_lock(TRUE)
      on.exit(set_full_workflow_tab_lock(FALSE), add = TRUE)
      run_full_workflow_stage("Load data", "Importing data", 0.10, run_import_step(), tab_override = "Setup")
      run_full_workflow_stage("QC", "Quality control", 0.16, run_qc_step(), tab_override = "QC")
      run_full_workflow_stage("Segment Gene Detection", "Segment Gene Detection", 0.10, run_segment_step(), tab_override = "Segment Gene Detection")
      run_full_workflow_stage("Normalization", "Normalization", 0.14, run_norm_step(), tab_override = "Normalization")
      run_full_workflow_stage("Clustering", "Clustering", 0.12, run_cluster_step(), tab_override = "Clustering")
      run_full_workflow_stage("Differential analysis", "Differential analysis", 0.14, run_de_step(), tab_override = "Differential Analysis")
      if (identical(setup_data_source(), "example")) {
        goi_override <- default_example_goi()
        fallback_goi <- goi_override
        update_goi_plot_text(paste(goi_override, collapse = "\n"))
        append_log("GOI plotting will use the example-data GOI list in full workflow: ", paste(goi_override, collapse = ", "))
      } else {
        fallback_goi <- current_segment_params()$goi
        goi_override <- top_de_genes(n = 5L)
        if (length(goi_override) > 0) {
          update_goi_plot_text(paste(goi_override, collapse = "\n"))
          append_log("GOI plotting will use the top 5 significant DE genes in full workflow: ", paste(goi_override, collapse = ", "))
        } else {
          goi_override <- fallback_goi
          update_goi_plot_text(paste(goi_override, collapse = "\n"))
          append_log("No significant DE genes were available for the top-5 GOI selection. GOI plotting will fall back to the default/example GOI list.")
        }
      }
      if (length(goi_override) > 0) {
        run_full_workflow_stage(
          "GOI plotting",
          "Plotting genes of interest",
          0.08,
          run_goi_full_workflow_step(primary_goi = goi_override, fallback_goi = fallback_goi),
          tab_override = "Plotting Genes of Interest"
        )
      } else {
        append_log("GOI plotting skipped in full workflow because no genes were available to plot.")
        gdsp_progress_step_skip("goi", logger = run_console)
      }
      rv$roi <- NULL
      run_full_workflow_stage(
        "ROI analysis",
        "ROI maps, PCA and ROI-level comparisons",
        0.04,
        run_roi_step(),
        tab_override = "ROI Analysis"
      )
      rv$pathway <- NULL
      rv$gsea <- NULL
      rv$go <- NULL
      rv$pathway_params_used <- NULL
      rv$gsea_params_used <- NULL
      rv$go_params_used <- NULL
      rebuild_registries()
      pathway_choice_default <- first_de_comparison_choice_from_tables("DE Significant Results")
      gsea_choice_default <- first_de_comparison_choice_from_tables("DE Results")
      go_choice_default <- first_de_comparison_choice_from_tables("DE Significant Results")
      shiny::updateSelectInput(session, "pathway_input_choice", selected = pathway_choice_default)
      run_full_workflow_stage(
        "Pathway analysis",
        "Pathway analysis",
        0.06,
        run_pathway_step(
          comparison_override = pathway_choice_default,
          organism_override = selected_analysis_organism(input$pathway_organism, rv$detected_organism)
        ),
        tab_override = "Pathway Analysis"
      )
      shiny::updateSelectInput(session, "gsea_input_choice", selected = gsea_choice_default)
      run_full_workflow_stage(
        "GSEA Analysis",
        "GSEA Analysis",
        0.04,
        run_gsea_step(
          comparison_override = gsea_choice_default,
          organism_override = selected_analysis_organism(input$gsea_organism, rv$detected_organism)
        ),
        tab_override = "GSEA Analysis"
      )
      shiny::updateSelectInput(session, "go_input_choice", selected = go_choice_default)
      run_full_workflow_stage(
        "Gene Ontology",
        "Gene Ontology",
        0.04,
        run_go_step(
          comparison_override = go_choice_default,
          organism_override = selected_analysis_organism(input$go_organism, rv$detected_organism),
          ontology_override = "ALL"
        ),
        tab_override = "Gene Ontology"
      )
      if (overlay_step_available()) {
        run_full_workflow_stage(
          "Spatial Overlay",
          "Spatial overlay",
          0.02,
          run_overlay_step(),
          tab_override = "Spatial Overlay"
        )
      } else {
        append_log("Spatial overlay skipped in full workflow because no OME-TIFF files were available for the current dataset.")
      }
      shiny::showNotification("Full GeoMx workflow completed.", type = "message")
    }, error = function(e) {
      if (!inherits(e, "full_workflow_stage_error")) {
        stage_error("Full workflow", e, step_by_step = TRUE)
      }
    })
  }), ignoreInit = TRUE)

  output$analysis_error_banner <- shiny::renderUI({
    err <- rv$analysis_error
    current_tab <- input$analysis_tabs %||% "Setup"

    if (is.null(err) || !identical(err$tab %||% "", current_tab)) {
      return(NULL)
    }

    guidance <- if (isTRUE(err$step_by_step)) {
      "Please continue with the step-by-step analysis in this tab and adjust the parameters before running the full workflow again."
    } else {
      NULL
    }

    shiny::tags$div(
      class = "geomx-panel",
      style = "border: 1px solid #d98c8c; background: #fff2f2;",
      shiny::h4(style = "color: #9b1c1c; margin-top: 0;", paste(err$label, "Error")),
      shiny::tags$p(style = "margin-bottom: 8px;", err$message),
      if (!is.null(guidance)) shiny::tags$p(style = "margin-bottom: 0; font-weight: 600;", guidance)
    )
  })

  output$annotation_preview <- DT::renderDT({
    shiny::validate(shiny::need(!is.null(rv$annotation_preview), "Upload an annotation workbook to preview it."))
    datatable_view(rv$annotation_preview, rownames = FALSE)
  })

  output$sankey_plot <- shiny::renderPlot({
    shiny::validate(shiny::need(!is.null(rv$sankey), "Choose at least two annotation columns to display the Sankey plot."))
    rv$sankey$plot$draw()
  })

  output$setup_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$import$tables,
      choice = input$setup_table_choice,
      empty_message = "Load the GeoMx data to view setup tables."
    )
  })

  output$qc_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$qc$tables,
      choice = input$qc_table_choice,
      empty_message = "Run QC to view QC tables."
    )
  })

  output$qc_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$qc$plots,
      choice = input$qc_plot_choice,
      empty_message = "Run QC to display QC plots."
    )
  })

  output$segment_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$segment$tables,
      choice = input$segment_table_choice,
      empty_message = "Run Segment Gene Detection to view its tables."
    )
  })

  output$segment_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$segment$plots,
      choice = input$segment_plot_choice,
      empty_message = "Run Segment Gene Detection to display its plots."
    )
  })

  output$norm_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$norm$tables,
      choice = input$norm_table_choice,
      empty_message = "Run normalization to view normalization tables."
    )
  })

  output$norm_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$norm$plots,
      choice = input$norm_plot_choice,
      empty_message = "Run normalization to display normalization plots."
    )
  })

  output$cluster_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$cluster$tables,
      choice = input$cluster_table_choice,
      empty_message = "Run clustering to view clustering tables."
    )
  })

  output$cluster_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$cluster$plots,
      choice = input$cluster_plot_choice,
      empty_message = "Run clustering to display clustering plots."
    )
  })

  output$de_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$de$tables,
      choice = input$de_table_choice,
      empty_message = "Run differential analysis to view DE tables."
    )
  })

  output$de_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$de$plots,
      choice = input$de_plot_choice,
      empty_message = "Run differential analysis to display DE plots."
    )
  })

  output$goi_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$goi$tables,
      choice = input$goi_table_choice,
      empty_message = "Run Plotting Genes of Interest to view GOI tables."
    )
  })

  output$goi_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$goi$plots,
      choice = input$goi_plot_choice,
      empty_message = "Run Plotting Genes of Interest to display GOI plots."
    )
  })

  output$overlay_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$overlay$tables,
      choice = input$overlay_table_choice,
      empty_message = "Run the OME-TIFF overlay step to view overlay tables."
    )
  })

  output$overlay_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = filtered_overlay_plots(rv$overlay$plots),
      choice = input$overlay_plot_choice,
      empty_message = "Run the OME-TIFF overlay step to display overlay plots."
    )
  })

  output$roi_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$roi$tables,
      choice = input$roi_table_choice,
      empty_message = "Run ROI analysis (VoltRon) to view its tables."
    )
  })

  output$roi_plot <- shiny::renderPlot({
    draw_selected_plot(
      plot_list = rv$roi$plots,
      choice = input$roi_plot_choice,
      empty_message = "Run ROI analysis (VoltRon) to display ROI maps, PCA and ROI-level comparisons."
    )
  })

  output$pathway_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$pathway$tables,
      choice = input$pathway_table_choice,
      empty_message = "Run Pathway Analysis to view pathway tables."
    )
  })

  output$gsea_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$gsea$tables,
      choice = input$gsea_table_choice,
      empty_message = "Run GSEA Analysis to view GSEA tables."
    )
  })

  output$go_table <- DT::renderDT({
    render_selected_table(
      data_list = rv$go$tables,
      choice = input$go_table_choice,
      empty_message = "Run Gene Ontology analysis to view GO tables."
    )
  })

  output$workflow_log <- shiny::renderText({
    if (length(rv$log) == 0) {
      "Workflow log will appear here once you start running the analysis."
    } else {
      paste(rv$log, collapse = "\n")
    }
  })

  output$session_info <- shiny::renderPrint({
    utils::sessionInfo()
  })
  davis_session_value_boxes(output, session, "GeomxTools")

  output$view_count_display <- shiny::renderText({
    format(view_count(), big.mark = ",", scientific = FALSE)
  })

  output$download_controls_ready <- shiny::renderText({
    if (!is.null(rv$import)) "true" else "false"
  })
  shiny::outputOptions(output, "download_controls_ready", suspendWhenHidden = FALSE)

  output$full_workflow_ready <- shiny::renderText({
    if (!is.null(rv$import)) "true" else "false"
  })
  shiny::outputOptions(output, "full_workflow_ready", suspendWhenHidden = FALSE)

  output$download_table <- gdsp_download_handler(
    filename = function() {
      paste0(safe_file_stem(first_or_current(input$download_table_id, names(rv$tables)), max_chars = 55L, fallback = "table"), ".csv")
    },
    content = function(file) {
      choice <- first_or_current(input$download_table_id, names(rv$tables))
      df <- rv$tables[[choice]]
      if (is.null(df)) {
        stop("No table is available for download.", call. = FALSE)
      }
      utils::write.csv(df, file, row.names = table_uses_rownames(choice))
    }
  )

  output$download_image <- gdsp_download_handler(
    filename = function() {
      paste0(
        safe_file_stem(first_or_current(input$download_image_id, names(rv$plots)), max_chars = 90L, fallback = "figure"),
        input$download_image_format %||% ".jpg"
      )
    },
    content = function(file) {
      choice <- first_or_current(input$download_image_id, names(rv$plots))
      plot_entry <- rv$plots[[choice]]
      if (is.null(plot_entry)) {
        stop("No image is available for download.", call. = FALSE)
      }
      save_plot_entry(
        plot_entry = plot_entry,
        filename = file,
        ext = input$download_image_format %||% ".jpg",
        width = as.numeric(input$download_image_width %||% 8),
        height = as.numeric(input$download_image_height %||% 8),
        res = as.numeric(input$download_image_dpi %||% 300)
      )
    }
  )

  # Bulk Downloads: the tables, figures and text files of every tab, in the
  # order of the ZIP folders (01_Setup ... 14_Session_Info). The Bulk
  # Downloads page (scripts/server_dashboard.R) prepares the ZIP from these
  # with live progress, then starts the browser download.
  collect_bulk_sections <- function() {
    lab <- function(tab) GDSP_TAB_MAP$label[match(tab, GDSP_TAB_MAP$tab)]
    setup_tables <- list()
    setup_plots <- list()
    if (!is.null(rv$annotation_preview)) {
      setup_tables[["Annotation Preview"]] <- rv$annotation_preview
    }
    if (!is.null(rv$sankey)) {
      setup_tables[["Sankey Counts"]] <- rv$sankey$table
      setup_plots[["Annotation Sankey"]] <- rv$sankey$plot
    }
    if (!is.null(rv$import)) {
      setup_tables <- merge_named_list(setup_tables, rv$import$tables)
      setup_plots <- merge_named_list(setup_plots, rv$import$plots)
    }

    # One folder per page, named as in the sidebar menu (the ZIP layout shared
    # by the six SpatioProfiler apps); RUN_REPORT.txt, CONSOLE_LOG.txt, Run Log/ and
    # Session Info/ are added by davis_zip_extras() when the ZIP is written.
    bundle_sections <- list()
    bundle_sections[[lab("setup")]] <- list(tables = setup_tables, plots = setup_plots)
    for (key in c("qc", "segment", "norm", "cluster", "de", "goi")) {
      bundle_sections[[lab(key)]] <- list(tables = rv[[key]]$tables %||% list(), plots = rv[[key]]$plots %||% list())
    }
    overlay_text <- list()
    if (!isTRUE(overlay_step_available()) && length(rv$overlay$tables %||% list()) == 0 && length(filtered_overlay_plots(rv$overlay$plots)) == 0) {
      overlay_text[["section_status.txt"]] <- "Spatial overlay was unavailable in this session because no OME-TIFF source was available."
    }
    bundle_sections[[lab("overlay")]] <- list(
      tables = rv$overlay$tables %||% list(),
      plots = filtered_overlay_plots(rv$overlay$plots),
      text = overlay_text
    )
    for (key in c("roi", "deconv")) {
      bundle_sections[[lab(key)]] <- list(tables = rv[[key]]$tables %||% list(), plots = rv[[key]]$plots %||% list())
    }
    for (key in c("go", "gsea", "pathway")) {
      bundle_sections[[lab(key)]] <- list(
        tables = rv[[key]]$tables %||% list(),
        plots = merge_named_list(rv[[key]]$plots %||% list(), gdsp_enrich_bulk_plots(key))
      )
    }
    bundle_sections[[lab("activity")]] <- list(tables = rv$activity$tables %||% list(), plots = rv$activity$plots %||% list())
    bundle_sections
  }

  # Files at the root of the ZIP and the Run Log / Session Info folders, as in
  # the other five SpatioProfiler apps (scripts/davis_common.R).
  write_bulk_zip_extras <- function(root) {
    history <- shiny::isolate(gdsp_run_history$entries)
    files <- davis_zip_extras(
      root, "GeomxFlow", "", console_lines = gdsp_console_read_log(run_console),
      history = if (is.data.frame(history) && nrow(history)) history[rev(seq_len(nrow(history))), , drop = FALSE] else NULL
    )
    workflow <- if (length(rv$log) == 0) "Workflow log is empty." else rv$log
    writeLines(as.character(workflow), file.path(root, "Run Log", "workflow-log.txt"), useBytes = TRUE)
    c(files, file.path("Run Log", "workflow-log.txt"))
  }

  # VisiumFlow-style dashboard: sidebar navigation, "Download as csv" /
  # "Download plot" on every page, Run Log history and the Bulk Downloads page.
  source(file.path(getOption("gdsp.davis.app_root", "."), "scripts", "server_dashboard.R"), local = TRUE)

  # GO Enrichment, GSEA and Pathway Analysis: Visualization dropdown;
  # Cell Type Deconvolution and Pathway and TF Activity of the ROIs.
  source(file.path(getOption("gdsp.davis.app_root", "."), "scripts", "server_enrichment.R"), local = TRUE)
  source(file.path(getOption("gdsp.davis.app_root", "."), "scripts", "server_roi_methods.R"), local = TRUE)
}
