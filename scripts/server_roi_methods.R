# =============================================================================
# scripts/server_roi_methods.R  (GeomxFlow; sourced inside server(), local = TRUE)
#
# Cell Type Deconvolution and Pathway and TF Activity pages
# (scripts/helpers_roi_methods.R). Both use the normalized data; a new
# normalization clears their results.
# =============================================================================

observeEvent(rv$norm, {
  rv$deconv <- NULL
  rv$activity <- NULL
}, ignoreNULL = FALSE, ignoreInit = TRUE)

# grouping and coordinate choices follow the loaded annotation
observeEvent(rv$norm, {
  meta <- tryCatch(as.data.frame(Biobase::pData(rv$norm$data)), error = function(e) data.frame())
  cols <- colnames(meta)
  cat_cols <- cols[vapply(meta, function(v) {
    n <- length(unique(stats::na.omit(v)))
    !is.numeric(v) && n >= 1 && n <= 50
  }, logical(1))]
  first <- intersect(c("Segment", "group", "slide_id"), cat_cols)
  choices <- unique(c(first, cat_cols))
  for (id in c("deconv_group_col", "activity_group_col")) {
    shiny::updateSelectInput(session, id, choices = choices,
                             selected = first_or_current(isolate(input[[id]]), choices))
  }
}, ignoreNULL = TRUE)

gdsp_roi_organism <- function(choice) {
  tryCatch(selected_analysis_organism(choice %||% "auto", rv$detected_organism), error = function(e) "human")
}

run_deconv_step <- function() {
  if (!is.null(rv$deconv)) return(rv$deconv)
  params <- list(
    method = input$deconv_method %||% "spatialdecon",
    reference = input$deconv_reference %||% "safeTME",
    reference_file = if (identical(input$deconv_reference, "upload")) input$deconv_reference_file$name %||% "" else "",
    organism = gdsp_roi_organism(input$deconv_organism),
    group_col = input$deconv_group_col %||% "Segment",
    roi_x_col = none_to_empty(input$roi_x_col),
    roi_y_col = none_to_empty(input$roi_y_col),
    section_col = none_to_empty(input$roi_section_col)
  )
  append_param_log("Cell type deconvolution", params)
  rv$deconv <- run_roi_deconvolution_pipeline(
    norm_object = run_norm_step()$data,
    reference = params$reference,
    reference_file = if (identical(params$reference, "upload")) input$deconv_reference_file$datapath else NULL,
    method = params$method,
    organism = params$organism,
    group_col = params$group_col,
    x_col = if (nzchar(params$roi_x_col)) params$roi_x_col else NULL,
    y_col = if (nzchar(params$roi_y_col)) params$roi_y_col else NULL,
    section_col = if (nzchar(params$section_col)) params$section_col else NULL
  )
  clear_analysis_error("Cell Type Deconvolution")
  append_log("Cell type deconvolution completed: ", length(rv$deconv$plots), " figures and ", length(rv$deconv$tables), " tables.")
  rebuild_registries()
  rv$deconv
}

run_activity_step <- function() {
  if (!is.null(rv$activity)) return(rv$activity)
  params <- list(
    network = input$activity_network %||% "progeny",
    organism = gdsp_roi_organism(input$activity_organism),
    group_col = input$activity_group_col %||% "Segment",
    minsize = gdsp_clamp(input$activity_minsize, 2, 100, 5),
    max_features = gdsp_clamp(input$activity_max_features, 5, 200, 40)
  )
  append_param_log("Pathway and TF activity", params)
  rv$activity <- run_roi_activity_pipeline(
    norm_object = run_norm_step()$data,
    network = params$network,
    organism = params$organism,
    group_col = params$group_col,
    minsize = params$minsize,
    max_features = params$max_features
  )
  clear_analysis_error("Pathway and TF Activity")
  append_log("Pathway and TF activity completed: ", length(rv$activity$plots), " figures and ", length(rv$activity$tables), " tables.")
  rebuild_registries()
  rv$activity
}

run_deconv_step <- gdsp_progress_track_step("deconv", run_deconv_step, function() !is.null(shiny::isolate(rv$deconv)))
run_activity_step <- gdsp_progress_track_step("activity", run_activity_step, function() !is.null(shiny::isolate(rv$activity)))

observeEvent(input$run_deconv, with_live_console("Run deconvolution", "deconv", {
  tryCatch({
    rv$deconv <- NULL
    run_deconv_step()
    shiny::showNotification("Cell type deconvolution completed.", type = "message")
  }, error = function(e) {
    stage_error("Cell type deconvolution", e, tab_override = "Cell Type Deconvolution")
  })
}), ignoreInit = TRUE)

observeEvent(input$run_activity, with_live_console("Run activity scoring", "activity", {
  tryCatch({
    rv$activity <- NULL
    run_activity_step()
    shiny::showNotification("Pathway and TF activity completed.", type = "message")
  }, error = function(e) {
    stage_error("Pathway and TF activity", e, tab_override = "Pathway and TF Activity")
  })
}), ignoreInit = TRUE)

invisible(lapply(c("deconv", "activity"), function(key) {
  observeEvent(rv[[key]], {
    tabs <- names(rv[[key]]$tables %||% list())
    plots <- names(rv[[key]]$plots %||% list())
    shiny::updateSelectInput(session, paste0(key, "_table_choice"), choices = tabs,
                             selected = first_or_current(isolate(input[[paste0(key, "_table_choice")]]), tabs))
    shiny::updateSelectInput(session, paste0(key, "_plot_choice"), choices = plots,
                             selected = first_or_current(isolate(input[[paste0(key, "_plot_choice")]]), plots))
  }, ignoreNULL = FALSE)
  label <- GDSP_TAB_MAP$label[match(key, GDSP_TAB_MAP$tab)]
  output[[paste0(key, "_table")]] <- DT::renderDT({
    render_selected_table(rv[[key]]$tables, input[[paste0(key, "_table_choice")]], paste("Run", label, "to view its tables."))
  })
  output[[paste0(key, "_plot")]] <- shiny::renderPlot({
    draw_selected_plot(rv[[key]]$plots, input[[paste0(key, "_plot_choice")]], paste("Run", label, "to display its figures."))
  })
  invisible(NULL)
}))
