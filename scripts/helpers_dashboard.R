# =============================================================================
# scripts/helpers_dashboard.R  (GeomxFlow)
#
# Sidebar dashboard layout in the style of VisiumFlow: a left sidebar menu,
# one page per analysis step, solid-header boxes, a Home page, a Run Log page
# with the live progress bar, a Bulk Downloads page and a Session Info page.
#
# GDSP_TAB_MAP is the single source of truth for the sidebar pages. ui.R
# builds the menu from it, server.R uses it to keep the older tab-based code
# working (input$analysis_tabs, "open this tab" calls, tab locking) and the
# Run Log uses it to name pages. Columns:
#   tab     tabName of the page (tabItem)
#   label   text shown in the sidebar
#   group   sidebar group the page sits under ("" = top level)
#   icon    Font Awesome icon name
#   legacy  title of the old Analysis sub-tab ("" = not an analysis page)
# =============================================================================

GDSP_TAB_MAP <- data.frame(
  rbind(
    c("home",          "Home",                       "",                  "house",           ""),
    c("setup",         "Data Upload",                "GeoMx Analysis",    "upload",          "Setup"),
    c("qc",            "Quality Control",            "GeoMx Analysis",    "filter",          "QC"),
    c("segment",       "Segment Gene Detection",     "GeoMx Analysis",    "dna",             "Segment Gene Detection"),
    c("norm",          "Normalization",              "GeoMx Analysis",    "sliders",         "Normalization"),
    c("cluster",       "Clustering and UMAP",        "GeoMx Analysis",    "project-diagram", "Clustering"),
    c("de",            "Condition Comparison",       "GeoMx Analysis",    "balance-scale",   "Differential Analysis"),
    c("goi",           "Gene Plots",                 "GeoMx Analysis",    "chart-bar",       "Plotting Genes of Interest"),
    c("overlay",       "Spatial Images",             "Spatial Analysis",  "image",           "Spatial Overlay"),
    c("roi",           "Interactive ROI",            "Spatial Analysis",  "vector-square",   "ROI Analysis"),
    c("deconv",        "Cell Type Deconvolution",    "Spatial Analysis",  "chart-pie",       "Cell Type Deconvolution"),
    c("go",            "GO Enrichment",              "Advanced Analysis", "sitemap",         "Gene Ontology"),
    c("gsea",          "GSEA",                       "Advanced Analysis", "chart-line",      "GSEA Analysis"),
    c("pathway",       "Pathway Analysis",           "Advanced Analysis", "diagram-project", "Pathway Analysis"),
    c("activity",      "Pathway and TF Activity",    "Advanced Analysis", "bolt",            "Pathway and TF Activity"),
    c("run_log",       "Run Log",                    "",                  "terminal",        ""),
    c("bulk_download", "Bulk Downloads",             "",                  "file-zipper",     ""),
    c("manual",        "Manual",                     "",                  "book-open",       ""),
    c("session_info",  "Session Info",               "",                  "circle-info",     ""),
    c("about",         "About",                      "",                  "book",            "")
  ),
  stringsAsFactors = FALSE
)
colnames(GDSP_TAB_MAP) <- c("tab", "label", "group", "icon", "legacy")

# Step-by-step sidebar (davis_lock_menu() in scripts/davis_common.R): the
# result each page needs before it unlocks (rv$<name> in server.R). Pages not
# listed are always open.
GDSP_TAB_NEEDS <- c(qc = "import", segment = "qc", norm = "segment", cluster = "norm", de = "norm",
                    goi = "norm", overlay = "import", roi = "norm", deconv = "norm",
                    go = "de", gsea = "de", pathway = "de", activity = "norm")

GDSP_GROUP_ICONS <- c(
  "GeoMx Analysis" = "layer-group",
  "Spatial Analysis" = "map-location-dot",
  "Advanced Analysis" = "flask"
)

gdsp_or <- function(x, y) if (is.null(x) || !length(x)) y else x

# "Group > Page" pieces for a tabName (used by the Run Log and page headers)
gdsp_tab_path_parts <- function(tab) {
  tab <- as.character(gdsp_or(tab, ""))[1]
  i <- match(tab, GDSP_TAB_MAP$tab)
  if (is.na(i)) return(tab)
  parts <- c(GDSP_TAB_MAP$group[i], GDSP_TAB_MAP$label[i])
  parts[nzchar(parts)]
}

gdsp_tab_path <- function(tab) paste(gdsp_tab_path_parts(tab), collapse = " > ")

# tabName for an old Analysis sub-tab title, e.g. "Clustering" -> "cluster"
gdsp_tab_for_legacy <- function(title) {
  title <- as.character(gdsp_or(title, ""))[1]
  if (is.na(title) || !nzchar(title)) return(NA_character_)
  hit <- GDSP_TAB_MAP$tab[GDSP_TAB_MAP$legacy == title]
  if (length(hit)) hit[1] else NA_character_
}

# old Analysis sub-tab title for a tabName ("" for Home, Run Log, ...)
gdsp_legacy_for_tab <- function(tab) {
  tab <- as.character(gdsp_or(tab, ""))[1]
  i <- match(tab, GDSP_TAB_MAP$tab)
  if (is.na(i)) "" else GDSP_TAB_MAP$legacy[i]
}

# Opens a sidebar page from server code written for the old Analysis tabset
# (replaces updateTabsetPanel(session, "analysis_tabs", selected = ...)).
gdsp_select_legacy_page <- function(session, legacy) {
  tab <- gdsp_tab_for_legacy(legacy)
  if (!is.na(tab)) {
    shinydashboard::updateTabItems(session, "menu_tabs", selected = tab)
  }
  invisible(tab)
}

gdsp_spinner <- function(x) {
  if (requireNamespace("shinycssloaders", quietly = TRUE)) shinycssloaders::withSpinner(x) else x
}

# Box colours (CSS in gdsp_dashboard_head()):
#   settings ("menu") boxes   blue    #3c8dbc
#   figure / image boxes      orange  #FFA500
#   table boxes               green   #008000
# Every figure and table box has a show / hide button (collapsible = TRUE).
gdsp_box_kind <- function(box_tag, kind = c("figure", "table")) {
  kind <- match.arg(kind)
  inner <- box_tag$children[[1]]
  inner$attribs$class <- paste(inner$attribs$class, paste0("gdsp-box-", kind))
  box_tag$children[[1]] <- inner
  box_tag
}

# ---------------------------------------------------------------------------
# Sidebar menu and page header
# ---------------------------------------------------------------------------
gdsp_sidebar_menu <- function(id = "menu_tabs") {
  items <- list()
  done_groups <- character()
  for (i in seq_len(nrow(GDSP_TAB_MAP))) {
    row <- GDSP_TAB_MAP[i, ]
    if (!nzchar(row$group)) {
      items[[length(items) + 1]] <- shinydashboard::menuItem(row$label, tabName = row$tab, icon = shiny::icon(row$icon))
      next
    }
    if (row$group %in% done_groups) next
    done_groups <- c(done_groups, row$group)
    members <- GDSP_TAB_MAP[GDSP_TAB_MAP$group == row$group, ]
    subs <- lapply(seq_len(nrow(members)), function(j) {
      shinydashboard::menuSubItem(members$label[j], tabName = members$tab[j], icon = shiny::icon(members$icon[j]))
    })
    group_icon <- if (row$group %in% names(GDSP_GROUP_ICONS)) GDSP_GROUP_ICONS[[row$group]] else "folder"
    items[[length(items) + 1]] <- do.call(shinydashboard::menuItem, c(
      list(row$group, icon = shiny::icon(group_icon), startExpanded = identical(row$group, "GeoMx Analysis")),
      subs
    ))
  }
  do.call(shinydashboard::sidebarMenu, c(list(id = id), items))
}

gdsp_page_header <- function(tab) {
  i <- match(tab, GDSP_TAB_MAP$tab)
  group <- if (is.na(i)) "" else GDSP_TAB_MAP$group[i]
  label <- if (is.na(i)) tab else GDSP_TAB_MAP$label[i]
  icon_name <- if (is.na(i)) "file" else GDSP_TAB_MAP$icon[i]
  shiny::tags$div(
    class = "gdsp-page-header",
    shiny::tags$h2(shiny::icon(icon_name), label),
    if (nzchar(group)) shiny::tags$span(class = "gdsp-page-group", group)
  )
}

# ---------------------------------------------------------------------------
# Analysis pages: settings box on the left, tables and figures on the right
# ---------------------------------------------------------------------------
gdsp_analysis_page <- function(tab, settings, results, settings_title = "Settings") {
  shinydashboard::tabItem(
    tabName = tab,
    gdsp_page_header(tab),
    shiny::fluidRow(
      shiny::column(
        width = 3,
        shinydashboard::box(
          title = settings_title, width = 12, status = "primary", solidHeader = TRUE,
          shiny::div(class = "gdsp-settings", settings)
        )
      ),
      shiny::column(width = 9, results)
    )
  )
}

gdsp_download_table_button <- function(id) {
  shinyWidgets::downloadBttn(id, "Download as csv", style = "unite", color = "primary", size = "sm")
}

gdsp_download_plot_button <- function(id) {
  shinyWidgets::actionBttn(id, "Download plot", style = "unite", color = "primary", icon = shiny::icon("download"), size = "sm")
}

# Tables box: optional table chooser, "Download as csv" and the table.
#   prefix  -> <prefix>_table_choice, download_<prefix>_table, <prefix>_table
gdsp_table_box <- function(prefix, choice_label = NULL, title = "Tables",
                           output_id = paste0(prefix, "_table"),
                           download_id = paste0("download_", prefix, "_table"),
                           width = 12, status = "primary") {
  gdsp_box_kind(shinydashboard::box(
    width = width, title = title, status = status, solidHeader = TRUE, collapsible = TRUE,
    shiny::div(
      class = "gdsp-result-toolbar",
      if (!is.null(choice_label)) {
        shiny::div(class = "gdsp-result-select", shiny::selectInput(paste0(prefix, "_table_choice"), choice_label, choices = NULL, width = "100%"))
      },
      shiny::div(class = "gdsp-result-actions", gdsp_download_table_button(download_id))
    ),
    gdsp_spinner(DT::DTOutput(output_id))
  ), "table")
}

# Figures box: optional figure chooser, "Download plot" (opens the size /
# resolution / format dialog) and the figure.
#   prefix  -> <prefix>_plot_choice, download_<prefix>_plot, <prefix>_plot
gdsp_plot_box <- function(prefix, choice_label = NULL, height = "560px", title = "Figures",
                          output_id = paste0(prefix, "_plot"),
                          download_id = paste0("download_", prefix, "_plot"),
                          plot_ui = NULL, width = 12, status = "primary", extra_actions = NULL) {
  gdsp_box_kind(shinydashboard::box(
    width = width, title = title, status = status, solidHeader = TRUE, collapsible = TRUE,
    shiny::div(
      class = "gdsp-result-toolbar",
      if (!is.null(choice_label)) {
        shiny::div(class = "gdsp-result-select", shiny::selectInput(paste0(prefix, "_plot_choice"), choice_label, choices = NULL, width = "100%"))
      },
      shiny::div(class = "gdsp-result-actions", gdsp_download_plot_button(download_id), extra_actions)
    ),
    if (is.null(plot_ui)) gdsp_spinner(shiny::plotOutput(output_id, height = height)) else plot_ui
  ), "figure")
}

# Figures box of GO Enrichment, GSEA and Pathway Analysis: one Visualization
# dropdown with every style (the list shared by the six SpatioProfiler apps, drawn by
# davis_enrich_plot() in scripts/davis_common.R). Changing the style, the
# result or the number of terms redraws at once without rerunning.
#   prefix -> <prefix>_viz_result, <prefix>_viz_style, <prefix>_viz_n,
#             <prefix>_viz_term, download_<prefix>_plot, <prefix>_plot
gdsp_enrich_plot_box <- function(prefix, kind = c("go", "pathway", "gsea"), title = "Figures", height = "720px") {
  kind <- match.arg(kind)
  styles <- davis_enrich_styles(kind, box = TRUE)
  term_styles <- if (kind == "gsea") c("running", "box") else "box"
  gdsp_box_kind(shinydashboard::box(
    width = 12, title = title, status = "primary", solidHeader = TRUE, collapsible = TRUE,
    shiny::div(
      class = "gdsp-result-toolbar",
      shiny::div(class = "gdsp-result-select", shiny::selectInput(paste0(prefix, "_viz_result"), "Result", choices = NULL, width = "100%")),
      shiny::div(class = "gdsp-result-select", shiny::selectInput(paste0(prefix, "_viz_style"), "Visualization", choices = styles, selected = "dot", width = "100%")),
      shiny::div(class = "gdsp-result-select", style = "max-width: 140px;",
                 shiny::numericInput(paste0(prefix, "_viz_n"), "Terms shown", value = 15, min = 1, max = 50, step = 1, width = "100%")),
      shiny::div(class = "gdsp-result-actions", gdsp_download_plot_button(paste0("download_", prefix, "_plot")))
    ),
    shiny::conditionalPanel(
      sprintf("[%s].indexOf(input['%s_viz_style']) >= 0", paste0("'", term_styles, "'", collapse = ", "), prefix),
      shiny::selectInput(paste0(prefix, "_viz_term"), "Term (running score / expression boxplot)", choices = NULL, width = "100%")
    ),
    gdsp_spinner(shiny::plotOutput(paste0(prefix, "_plot"), height = height))
  ), "figure")
}

# Standard results column of an analysis page: tables box + figures box
gdsp_results_boxes <- function(prefix, step_label, table_label, plot_label, plot_height = "560px", plot_ui = NULL) {
  shiny::tagList(
    gdsp_table_box(prefix, choice_label = table_label, title = paste(step_label, "tables")),
    gdsp_plot_box(prefix, choice_label = plot_label, height = plot_height, title = paste(step_label, "figures"), plot_ui = plot_ui)
  )
}

# Results column of the Setup page
gdsp_setup_results <- function() {
  shiny::tagList(
    gdsp_table_box("annotation_preview", title = "Annotation preview", output_id = "annotation_preview",
                   download_id = "download_annotation_preview"),
    gdsp_table_box("setup", choice_label = "Setup table", title = "Import tables"),
    gdsp_plot_box(
      "sankey", title = "Sankey plot", output_id = "sankey_plot", download_id = "download_sankey_plot",
      extra_actions = shinyWidgets::downloadBttn("download_sankey_table", "Download counts csv", style = "unite", color = "primary", size = "sm")
    )
  )
}

# ---------------------------------------------------------------------------
# Home page
# ---------------------------------------------------------------------------
gdsp_home_page <- function() {
  n_examples <- tryCatch(length(example_dataset_choices()), error = function(e) NA_integer_)
  n_steps <- sum(nzchar(GDSP_TAB_MAP$legacy))
  n_formats <- tryCatch(length(IMAGE_FORMAT_CHOICES), error = function(e) 8L)

  shinydashboard::tabItem(
    tabName = "home",
    shiny::fluidRow(
      shiny::column(
        width = 12,
        shiny::tags$div(
          class = "gdsp-hero",
          shiny::tags$h1("GeomxFlow"),
          shiny::tags$p(
            "A browser-based R Shiny application for NanoString / Bruker GeoMx DSP data.",
            "Upload a zipped DCC folder, the PKC file and the annotation workbook (plus optional OME-TIFF images)",
            "and move from QC, segment gene detection, normalization and clustering to differential analysis,",
            "spatial images, ROI analysis, cell type deconvolution, GO enrichment, GSEA, pathway analysis and pathway / TF activity, without writing code."
          ),
          shiny::tags$div(
            class = "gdsp-hero-actions",
            shiny::actionButton("home_go_start", "Start an analysis", icon = shiny::icon("play"), class = "btn-primary btn-lg"),
            shiny::actionButton("home_go_example", "Try the example data", icon = shiny::icon("flask"), class = "btn-default btn-lg"),
            shiny::actionButton("home_go_spatial", "Spatial Analysis", icon = shiny::icon("map-location-dot"), class = "btn-default btn-lg"),
            shiny::actionButton("home_go_manual", "Read the manual", icon = shiny::icon("book-open"), class = "btn-default btn-lg")
          )
        )
      )
    ),
    shiny::fluidRow(
      shinydashboard::valueBox(n_steps, "Analysis steps, from Data Upload to Pathway and TF Activity", icon = shiny::icon("list-check"), color = "light-blue", width = 3),
      shinydashboard::valueBox(if (is.na(n_examples)) "-" else n_examples, "Built-in example GeoMx datasets", icon = shiny::icon("database"), color = "green", width = 3),
      shinydashboard::valueBox(n_formats, "Figure formats, CSV tables and a one-click bulk ZIP", icon = shiny::icon("file-image"), color = "purple", width = 3),
      shinydashboard::valueBox(shiny::textOutput("view_count_display", inline = TRUE), "Total views", icon = shiny::icon("users"), color = "teal", width = 3)
    ),
    shiny::fluidRow(
      shinydashboard::box(
        width = 12, title = "Workflow", status = "primary", solidHeader = TRUE,
        shiny::tags$div(
          class = "gdsp-flow",
          shiny::tags$div(class = "step", shiny::tags$b("1. Setup"), shiny::tags$span("DCC folder (.zip), PKC file, annotation workbook and optional OME-TIFF images, or an example dataset")),
          shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
          shiny::tags$div(class = "step", shiny::tags$b("2. QC and segment genes"), shiny::tags$span("Segment and probe QC thresholds, LOQ-based gene detection")),
          shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
          shiny::tags$div(class = "step", shiny::tags$b("3. Normalize and cluster"), shiny::tags$span("Q3 or negative-probe normalization, optional RUV4 batch correction, PCA, UMAP and t-SNE")),
          shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
          shiny::tags$div(class = "step", shiny::tags$b("4. Differential analysis"), shiny::tags$span("Mixed-model or pairwise tests, volcano plots, heatmaps and genes of interest")),
          shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
          shiny::tags$div(class = "step new", shiny::tags$b("5. Spatial Analysis"), shiny::tags$span("OME-TIFF images, interactive ROI analysis and cell type deconvolution")),
          shiny::tags$div(class = "arrow", shiny::HTML("&#10140;")),
          shiny::tags$div(class = "step", shiny::tags$b("6. Advanced and export"), shiny::tags$span("GO enrichment, GSEA, pathways and pathway / TF activity; bulk ZIP and Run Log"))
        )
      )
    ),
    shiny::fluidRow(
      shinydashboard::box(
        width = 4, title = "Core workflow", status = "primary", solidHeader = TRUE,
        shiny::tags$ul(
          class = "gdsp-feature-list",
          shiny::tags$li(shiny::tags$b("GeoMx Analysis:"), " Data Upload, Quality Control, Segment Gene Detection, Normalization, Clustering and UMAP, Condition Comparison and Gene Plots."),
          shiny::tags$li(shiny::tags$b("Inputs:"), " a zipped DCC folder, the PKC file (.pkc or .zip) and the annotation workbook (.xlsx/.xls); OME-TIFF images are optional and only needed for Spatial Images."),
          shiny::tags$li(shiny::tags$b("Step by step:"), " each page has its own run button; a page opens once the step it needs has run.")
        )
      ),
      shinydashboard::box(
        width = 4, title = "Spatial Analysis", status = "success", solidHeader = TRUE,
        shiny::tags$ul(
          class = "gdsp-feature-list",
          shiny::tags$li(shiny::tags$b("Spatial Images:"), " colour ROIs/AOIs on the OME-TIFF image by up to two annotation columns."),
          shiny::tags$li(shiny::tags$b("Interactive ROI:"), " VoltRon-style per-ROI QC, ROI maps per tissue section, gene expression on the ROI map, PCA, ROI-type markers and focused two-level comparisons."),
          shiny::tags$li(shiny::tags$b("Cell Type Deconvolution:"), " cell-type proportions of every ROI with SpatialDecon (safeTME or your own cell profile matrix) or a built-in non-negative least squares fit.")
        )
      ),
      shinydashboard::box(
        width = 4, title = "Advanced analysis", status = "primary", solidHeader = TRUE,
        shiny::tags$ul(
          class = "gdsp-feature-list",
          shiny::tags$li(shiny::tags$b("GO Enrichment, GSEA and Pathway Analysis:"), " clusterProfiler with MSigDB and offline KEGG gene sets; one Visualization list with every plot style (dot, bar, lollipop, networks, heatmap, UpSet, tree, GO hierarchy, ROI expression, ridge, running score, GSEA table)."),
          shiny::tags$li(shiny::tags$b("Pathway and TF Activity:"), " PROGENy, CollecTRI / DoRothEA and Hallmark activity of every ROI with decoupleR."),
          shiny::tags$li(shiny::tags$b("Run Log and Bulk Downloads:"), " live console of every step with Cancel running analysis, and one ZIP with all figures, tables, the run log and session information; the processed GeoMx object (.rds).")
        )
      )
    ),
    shiny::fluidRow(
      shinydashboard::box(
        width = 6, title = "Quick start", status = "primary", solidHeader = TRUE,
        shiny::tags$ol(
          class = "gdsp-feature-list",
          shiny::tags$li("Open ", shiny::tags$b("GeoMx Analysis > Data Upload"), ", upload your files or choose an example dataset, select the annotation columns and click ", shiny::tags$b("Load data"), "."),
          shiny::tags$li("Work through Quality Control, Segment Gene Detection, Normalization, Clustering and UMAP and Condition Comparison, one after the other, with each page's run button."),
          shiny::tags$li("Use ", shiny::tags$b("Spatial Analysis"), " and ", shiny::tags$b("Advanced Analysis"), " for downstream analyses. Every table has ", shiny::tags$b("Download as csv"), " and every figure has ", shiny::tags$b("Download plot"), "."),
          shiny::tags$li("Watch progress in ", shiny::tags$b("Run Log"), " and download everything at once from ", shiny::tags$b("Bulk Downloads"), ".")
        )
      ),
      shinydashboard::box(
        width = 6, title = "Run GeomxFlow locally", status = "primary", solidHeader = TRUE,
        shiny::tags$p(shiny::tags$b("GitHub:"), shiny::tags$a(href = "https://github.com/GudaLab/GeomxFlow", target = "_blank", rel = "noopener noreferrer", "https://github.com/GudaLab/GeomxFlow")),
        shiny::tags$p("Install Shiny, then launch the app from GitHub or from a local copy of the source code."),
        shiny::tags$pre("install.packages('shiny')\nshiny::runGitHub('GeomxFlow', 'GudaLab')"),
        shiny::tags$p("Or download the source code and run:"),
        shiny::tags$pre("library(shiny)\nrunApp('/path/to/GeomxFlow', launch.browser = TRUE)"),
        shiny::tags$p("Package and R version details for troubleshooting are on the ", shiny::tags$b("Session Info"), " page.")
      )
    ),
    shiny::fluidRow(
      shinydashboard::box(
        width = 12, title = "Developers and contact", status = "primary", solidHeader = TRUE,
        shiny::tags$p(
          "GeomxFlow was developed and is maintained by Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. ",
          "We share a passion for developing user-friendly tools for biologists, particularly those who do not have access to bioinformaticians or programming expertise. Part of ",
          shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", "Gudalab-Rtools"), "."
        )
      )
    )
  )
}

# ---------------------------------------------------------------------------
# Run Log page (live progress bar, live console, run history)
# ---------------------------------------------------------------------------
gdsp_runlog_field <- function(id, value = "") {
  shiny::tags$pre(id = id, class = "gdsp-rl-field", value)
}

gdsp_runlog_page <- function() {
  shinydashboard::tabItem(
    tabName = "run_log",
    gdsp_page_header("run_log"),
    shiny::fluidRow(
      shinydashboard::box(
        width = 4,
        shiny::h4("Current Run"),
        shiny::tags$b("Section"), gdsp_runlog_field("gdsp_rl_section", "Idle"),
        shiny::tags$b("Action"), gdsp_runlog_field("gdsp_rl_action", "Waiting for user input"),
        shiny::tags$b("Status"), gdsp_runlog_field("gdsp_rl_status", "Idle"),
        shiny::tags$b("Started"), gdsp_runlog_field("gdsp_rl_started"),
        shiny::tags$b("Finished"), gdsp_runlog_field("gdsp_rl_finished")
      ),
      shinydashboard::box(
        width = 8,
        shiny::h4("Progress"),
        gdsp_run_progress_ui(),
        shiny::tags$b("Running status"), gdsp_runlog_field("gdsp_rl_detail", "No analysis is currently running."),
        shiny::tags$b("Latest selected parameters"), gdsp_runlog_field("gdsp_rl_params", "No parameters captured yet."),
        gdsp_cancel_run_button()
      )
    ),
    shiny::fluidRow(
      shinydashboard::box(width = 12, shiny::h4("Live Console"), gdsp_run_log_console_ui())
    ),
    shiny::fluidRow(
      gdsp_box_kind(shinydashboard::box(
        width = 12, title = "Run History", status = "primary", solidHeader = TRUE, collapsible = TRUE,
        shinyWidgets::downloadBttn("download_run_history", "Download run-log.csv", style = "unite", color = "primary"),
        shiny::br(), shiny::br(),
        gdsp_spinner(DT::DTOutput("run_history_table"))
      ), "table")
    ),
    shiny::fluidRow(
      shinydashboard::box(width = 6, shiny::h4("Selected Run Parameters"), shiny::verbatimTextOutput("run_history_selected_params")),
      shinydashboard::box(width = 6, shiny::h4("Selected Run Messages"), shiny::verbatimTextOutput("run_history_selected_message"))
    ),
    shiny::fluidRow(
      shinydashboard::box(width = 12, shiny::h4("Workflow Log"), shiny::verbatimTextOutput("workflow_log", placeholder = TRUE))
    )
  )
}

# ---------------------------------------------------------------------------
# Bulk Downloads page
# ---------------------------------------------------------------------------
gdsp_bulk_page <- function() {
  format_choices <- tryCatch(IMAGE_FORMAT_CHOICES, error = function(e) {
    c("PNG" = ".png", "JPG" = ".jpg", "TIFF" = ".tiff", "PDF" = ".pdf", "SVG" = ".svg", "BMP" = ".bmp", "EPS" = ".eps", "PS" = ".ps")
  })
  # Same layout as the Bulk Downloads pages of XeniumFlow and TetonFlow:
  # settings and the prepare button on the left, live progress on the right,
  # the Included Analysis Sections table, then the processed object and the
  # export inventory.
  shinydashboard::tabItem(
    tabName = "bulk_download",
    gdsp_page_header("bulk_download"),
    shiny::fluidRow(
      shinydashboard::box(
        width = 4, title = "Bulk Results Download", status = "primary", solidHeader = TRUE,
        shiny::div(
          class = "gdsp-settings",
          shiny::selectInput("bulk_image_format", label = "Image format", choices = format_choices, selected = ".jpg"),
          shiny::numericInput("bulk_image_dpi", label = "Image resolution (dpi)", value = 300, min = 72, max = 600),
          shiny::helpText("Each figure keeps its saved width and height. Raster formats (PNG, JPG, TIFF, BMP) use the selected dpi; PDF, SVG, EPS and PS are vector. Tables are written as CSV."),
          shiny::checkboxInput("bulk_all_styles", "Also include every plot style (GO Enrichment, GSEA, Pathway Analysis)", value = FALSE),
          shinyWidgets::actionBttn("prepare_bulk", "Download completed results ZIP", style = "unite", color = "primary", icon = shiny::icon("download"), size = "md"),
          shiny::div(
            id = "download_all_results_wrap", class = "gdsp-prepared-download", style = "display: none;",
            shiny::downloadButton("download_all_results", "Download ZIP", class = "btn-success btn-block")
          ),
          shiny::uiOutput("bulk_zip_note")
        )
      ),
      shinydashboard::box(
        width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
        shiny::tags$div(
          class = "progress gdsp-bulk-track",
          shiny::tags$div(
            id = "gdsp_bulk_progress_bar", class = "progress-bar progress-bar-info", role = "progressbar",
            `aria-valuenow` = "0", `aria-valuemin` = "0", `aria-valuemax` = "100",
            style = "width: 0%; min-width: 3em;", "0%"
          )
        ),
        shiny::tags$b("Status"),
        shiny::tags$pre(id = "gdsp_bulk_status", class = "gdsp-rl-field", "Idle\nNo bulk download has started."),
        shiny::tags$b("Available completed outputs"),
        shiny::verbatimTextOutput("bulk_download_summary"),
        shiny::tags$p(
          class = "gdsp-bulk-note",
          "The ZIP holds a folder per page, named as in the menu (tables as CSV, figures in the selected format, text files); ",
          "EXPORT_LOG.txt (every file written, what was not run and what failed, with the reason), RUN_REPORT.txt (the settings each ",
          "step ran with) and CONSOLE_LOG.txt (the live console) at the top; Run Log/run-log.csv and Session Info/session-info.txt. ",
          "A long export can be stopped with Cancel running analysis on the Run Log page."
        )
      )
    ),
    shiny::fluidRow(
      gdsp_box_kind(shinydashboard::box(
        width = 12, title = "Included Analysis Sections", status = "primary", solidHeader = TRUE, collapsible = TRUE,
        shiny::div(
          class = "gdsp-result-toolbar",
          shiny::div(
            class = "gdsp-result-actions",
            shinyWidgets::actionBttn("refresh_bulk_download_table", "Refresh table", style = "unite", color = "primary", icon = shiny::icon("refresh"), size = "sm")
          )
        ),
        gdsp_spinner(DT::DTOutput("bulk_download_table"))
      ), "table")
    ),
    shiny::fluidRow(
      shinydashboard::box(
        width = 4, title = "Processed GeoMx object", status = "primary", solidHeader = TRUE,
        shiny::div(
          class = "gdsp-settings",
          shiny::helpText(
            "The most processed NanoStringGeoMxSet of this session (after clustering, otherwise after normalization, ",
            "segment gene detection, QC or import) as one .rds file. Prepare it first; the download starts when it is saved. ",
            "Read it in R with readRDS() (GeomxTools and NanoStringNCTools installed)."
          ),
          shinyWidgets::actionBttn("prepare_object", "Prepare and download .rds object", style = "unite", color = "primary", icon = shiny::icon("box-archive"), size = "md"),
          shiny::div(
            id = "download_object_wrap", class = "gdsp-prepared-download", style = "display: none;",
            shiny::downloadButton("download_object", "Download object", class = "btn-success btn-block")
          ),
          shiny::uiOutput("object_note")
        )
      ),
      shinydashboard::box(
        width = 8, title = "Export inventory", status = "primary", solidHeader = TRUE,
        collapsible = TRUE, collapsed = TRUE,
        shiny::tags$p(class = "gdsp-bulk-note", "Every table, figure and file the ZIP will hold, tab by tab, with its folder."),
        shiny::verbatimTextOutput("export_inventory")
      )
    )
  )
}

# ---------------------------------------------------------------------------
# Manual, Session Info and About pages
# ---------------------------------------------------------------------------
gdsp_manual_page <- function(...) {
  shinydashboard::tabItem(
    tabName = "manual",
    gdsp_page_header("manual"),
    shiny::fluidRow(
      shinydashboard::box(width = 12, status = "primary", ...)
    )
  )
}

gdsp_session_page <- function() {
  shinydashboard::tabItem(
    tabName = "session_info",
    gdsp_page_header("session_info"),
    # R version, GeomxTools version and memory in use (scripts/davis_common.R)
    davis_session_value_boxes_ui(),
    shiny::fluidRow(
      shinydashboard::box(
        width = 12, title = "R session", status = "primary", solidHeader = TRUE,
        shinyWidgets::downloadBttn("download_sess", "Download session-info.txt", style = "unite", color = "primary"),
        shiny::br(), shiny::br(),
        gdsp_spinner(shiny::verbatimTextOutput("session_info", placeholder = TRUE))
      )
    )
  )
}

gdsp_about_page <- function() {
  shinydashboard::tabItem(
    tabName = "about",
    gdsp_page_header("about"),
    shiny::fluidRow(
      shinydashboard::box(
        width = 12, title = "About GeomxFlow", status = "primary", solidHeader = TRUE,
        shiny::tags$p(shiny::tags$b("GeomxFlow"), " is an R Shiny application for end-to-end analysis of GeoMx DSP data, built on GeomxTools, NanoStringNCTools and Bioconductor."),
        shiny::tags$p(shiny::tags$b("Workflow:"), " import DCC, PKC and annotation files, run segment and probe QC, segment gene detection, normalization (upper quartile or negative probe) with optional RUV4 batch correction, clustering (PCA, UMAP, t-SNE), differential analysis (mixed-model or pairwise), genes-of-interest plots, spatial overlays on OME-TIFF images, ROI analysis, and pathway, GSEA and Gene Ontology enrichment."),
        shiny::tags$p(shiny::tags$b("Outputs:"), " every figure can be downloaded as PNG, JPG, TIFF, PDF, SVG, BMP, EPS or PS and every table as CSV, one at a time or together in the Bulk Downloads ZIP, which also includes the session information and the full run log."),
        shiny::tags$p(shiny::tags$b("Data and method provenance:")),
        shiny::tags$ul(
          shiny::tags$li(shiny::tags$a(href = "https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-development/", target = "_blank", rel = "noopener noreferrer", "Default example, mouse embryo E11: Bruker Spatial Organ Atlas")),
          shiny::tags$li(shiny::tags$a(href = "https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-brain/", target = "_blank", rel = "noopener noreferrer", "Mouse brain example: Bruker Spatial Organ Atlas")),
          shiny::tags$li(shiny::tags$a(href = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337812", target = "_blank", rel = "noopener noreferrer", "Mouse striatum example: GEO GSE337812")),
          shiny::tags$li(shiny::tags$a(href = "https://bioinformatics.mdc-berlin.de/VoltRon/roianalysis.html", target = "_blank", rel = "noopener noreferrer", "COVID-19 lung TMA example (GSE190732): VoltRon ROI analysis tutorial")),
          shiny::tags$li(shiny::tags$a(href = "https://bioconductor.org/packages/GeomxTools", target = "_blank", rel = "noopener noreferrer", "GeomxTools (Bioconductor) documentation"))),
        shiny::tags$p(shiny::tags$b("Session policy:"), " a session closes after 24 hours without mouse, keyboard, touch, scroll or click activity. The visitor counter increments once for every new Shiny session (not unique people) and persists across app restarts; no third-party analytics are used."),
        shiny::tags$p(shiny::tags$b("Developers:"), " Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of ", shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", rel = "noopener noreferrer", "Gudalab-Rtools", .noWS = "after"), ".")
      )
    )
  )
}

# ---------------------------------------------------------------------------
# <head> styles and scripts of the dashboard
# ---------------------------------------------------------------------------
gdsp_dashboard_head <- function() {
  legacy_map <- GDSP_TAB_MAP[nzchar(GDSP_TAB_MAP$legacy), c("legacy", "tab")]
  legacy_js <- paste0(
    "{", paste0("\"", legacy_map$legacy, "\":\"", legacy_map$tab, "\"", collapse = ","), "}"
  )

  css <- r"---(
    /* ---- VisiumFlow-style dashboard look ---- */
    .content-wrapper, .right-side { background: #f4f6f9; }
    .box { border-radius: 4px; box-shadow: 0 1px 3px rgba(0,0,0,.10); border-top: 3px solid #3c8dbc; overflow: visible; }
    .box-body { overflow: visible; }
    .small-box { border-radius: 6px; }
    .small-box .inner p { font-size: 14px; }
    .small-box h3 { font-size: 34px; }
    .shiny-plot-output { width: 100% !important; }
    .box-body .btn { white-space: normal; }
    /* the first heading of a box works as its solid title bar */
    .box > .box-body > h3:first-child, .box > .box-body > h4:first-child {
      background: #3c8dbc; color: #fff; margin: -10px -10px 12px; padding: 9px 12px;
      font-size: 17px; font-weight: 600; border-radius: 3px 3px 0 0;
    }
    .box.box-warning { border-top-color: #f39c12; }
    .box.box-success { border-top-color: #00a65a; }
    /* figure / image boxes: orange; table boxes: green; settings boxes stay blue */
    .box.gdsp-box-figure { border: 1px solid #FFA500 !important; }
    .box.gdsp-box-figure > .box-header { background: #FFA500 !important; color: #2b2b2b !important; }
    .box.gdsp-box-figure > .box-header .btn-box-tool { color: #2b2b2b !important; }
    .box.gdsp-box-table { border: 1px solid #008000 !important; }
    .box.gdsp-box-table > .box-header { background: #008000 !important; color: #ffffff !important; }
    .box.gdsp-box-table > .box-header .btn-box-tool { color: #ffffff !important; }
    /* show / hide button of the figure and table boxes */
    .box-header .btn-box-tool[data-widget="collapse"] { font-size: 15px; padding: 2px 8px; opacity: .9; }
    .box-header .btn-box-tool[data-widget="collapse"]:hover { opacity: 1; background: rgba(255,255,255,.2); border-radius: 3px; }
    .gdsp-page-header { display: flex; align-items: baseline; gap: 12px; margin: 0 0 12px 2px; flex-wrap: wrap; }
    .gdsp-page-header h2 { margin: 0; font-size: 22px; font-weight: 600; color: #2c3e50; }
    .gdsp-page-header h2 .fa, .gdsp-page-header h2 .fas, .gdsp-page-header h2 svg { margin-right: 8px; color: #3c8dbc; }
    .gdsp-page-group { color: #6e7781; font-size: 13px; }
    .main-header .logo { font-weight: 700; letter-spacing: .3px; }
    .sidebar-menu .treeview-menu > li > a { white-space: normal; line-height: 1.3; padding-top: 6px; padding-bottom: 6px; }
    .sidebar-menu > li > a { white-space: normal; }
    /* steps that cannot run yet: greyed out in the sidebar */
    .sidebar-menu li.gdsp-tab-locked > a, .sidebar-menu li.gdsp-tab-disabled > a {
      opacity: .45; pointer-events: none; cursor: not-allowed;
    }
    .sidebar-menu li.gdsp-tab-hidden { display: none !important; }
    .gdsp-runlog-badge { display: inline-block; margin-left: 6px; padding: 1px 6px; border-radius: 9px;
      font-size: 11px; font-weight: 600; line-height: 1.5; color: #ffffff; background: #3c8dbc;
      font-variant-numeric: tabular-nums; }
    .gdsp-runlog-badge.done { background: #00a65a; }
    .gdsp-runlog-badge.failed { background: #dd4b39; }
    /* settings and result boxes */
    .gdsp-settings .action-button, .gdsp-settings .bttn { width: 100%; margin-bottom: 8px; }
    .gdsp-result-toolbar { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 4px 14px; }
    .gdsp-result-select { flex: 1 1 320px; min-width: 220px; }
    .gdsp-result-actions { display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 15px; }
    .dataTables_wrapper { margin-left: 0 !important; }
    table.dataTable { margin-left: 0 !important; margin-right: auto !important; width: 100% !important; }
    table.dataTable th, table.dataTable td { text-align: left !important; }
    .gdsp-rl-field { min-height: 34px; white-space: pre-wrap; word-break: break-word; }
    .gdsp-bulk-track.progress { margin-bottom: 14px; }
    #bulk_download_summary, #run_history_selected_params, #run_history_selected_message, #workflow_log,
    #export_inventory { white-space: pre-wrap; word-break: break-word; }
    #export_inventory { max-height: 480px; overflow: auto; }
    #prepare_bulk.gdsp-download-busy, #prepare_bulk.gdsp-download-busy:hover,
    #prepare_bulk.gdsp-download-busy:focus { pointer-events: none; opacity: 0.65; cursor: wait !important; }
    .gdsp-prepared-download { margin: 0 0 8px 0; }
    .gdsp-prepared-download .btn { width: 100%; }
    .gdsp-prepared-note { color: #1a7f37; font-size: 12.5px; margin-top: 2px; word-break: break-word; }
    .gdsp-prepared-note .fa, .gdsp-prepared-note svg { margin-right: 5px; }
    .gdsp-bulk-note { color: #555555; font-size: 12.5px; margin: 8px 0 0 0; }
    /* error banner shown on the page of a step that stopped */
    .geomx-panel { background: #ffffff; border: 1px solid #d9e6ef; border-radius: 4px; padding: 14px; margin-bottom: 18px; }
    .box .geomx-panel { border: 0; padding: 0; margin: 0; box-shadow: none; }
    /* Manual */
    .manual-gallery { display: flex; flex-wrap: wrap; gap: 14px; margin: 10px 0 22px 0; }
    .manual-gallery-item { width: min(100%, 360px); background: #f8fbfd; border: 1px solid #d9e6ef; border-radius: 4px; padding: 10px; }
    .manual-gallery-caption { font-weight: 600; margin-bottom: 8px; color: #2c3e50; }
    .manual-gallery-img { width: 100%; height: auto; border-radius: 4px; border: 1px solid #d9e6ef; background: #ffffff; }
    .manual-menu { margin: 10px 0 18px 0; padding: 10px; background: #f3f8fc; border: 1px solid #cddfec;
      border-left: 4px solid #3c8dbc; border-radius: 4px; width: min(100%, 560px); }
    .manual-menu-caption { font-weight: 600; margin-bottom: 8px; color: #2c3e50; }
    .manual-menu-img { width: 100%; height: auto; border-radius: 4px; border: 1px solid #cddfec; background: #ffffff; }
    /* Home page */
    .gdsp-hero { background: linear-gradient(120deg, #1f3b57 0%, #3c8dbc 100%); color: #fff; border-radius: 6px;
      padding: 28px 30px; margin-bottom: 18px; box-shadow: 0 1px 3px rgba(0,0,0,.15); }
    .gdsp-hero h1 { margin: 0 0 6px; font-size: 34px; font-weight: 700; }
    .gdsp-hero .lead { font-size: 18px; margin-bottom: 10px; opacity: .95; }
    .gdsp-hero p { max-width: 980px; font-size: 15px; }
    .gdsp-hero-actions { margin-top: 16px; display: flex; flex-wrap: wrap; gap: 10px; }
    .gdsp-hero-actions .btn { border-radius: 4px; }
    .gdsp-hero-actions .btn-default { background: rgba(255,255,255,.12); color: #fff; border-color: rgba(255,255,255,.55); }
    .gdsp-hero-actions .btn-default:hover { background: rgba(255,255,255,.25); color: #fff; }
    .gdsp-hero-actions .btn.btn-primary { background: #fff; color: #1f3b57; border-color: #fff; font-weight: 600; }
    .gdsp-hero-actions .btn.btn-primary:hover { background: #eaf2f8; color: #1f3b57; }
    .gdsp-flow { display: flex; flex-wrap: wrap; gap: 8px; align-items: stretch; }
    .gdsp-flow .step { flex: 1 1 150px; background: #fff; border: 1px solid #d2d6de; border-left: 4px solid #3c8dbc; border-radius: 4px; padding: 10px 12px; }
    .gdsp-flow .step b { display: block; color: #2c3e50; margin-bottom: 3px; }
    .gdsp-flow .step span { color: #555; font-size: 13px; }
    .gdsp-flow .step.new { border-left-color: #00a65a; }
    .gdsp-flow .arrow { align-self: center; color: #9aa5b1; font-size: 18px; }
    .gdsp-feature-list { padding-left: 18px; margin: 0; }
    .gdsp-feature-list li { margin-bottom: 6px; }
    #view_count_display { font-weight: 700; }
  )---"

  js <- r"---(
    (function() {
      var LEGACY_TABS = __LEGACY_TABS__;
      var idleMs = 24 * 60 * 60 * 1000;
      var idleTimer = null;
      var idleReloadKey = 'gdsp_davis_idle_reload';
      var bulkDownloadBusy = false;

      // ---- 24 h idle timer: reload the page and tell the server afterwards ----
      function notifyReloadIfNeeded() {
        if (!window.sessionStorage || !window.sessionStorage.getItem(idleReloadKey)) { return; }
        function sendSignal() {
          if (window.Shiny && typeof window.Shiny.setInputValue === 'function') {
            window.Shiny.setInputValue('idle_timeout_triggered', Date.now(), {priority: 'event'});
            window.sessionStorage.removeItem(idleReloadKey);
          } else {
            window.setTimeout(sendSignal, 250);
          }
        }
        sendSignal();
      }
      function triggerIdleReload() {
        if (window.sessionStorage) { window.sessionStorage.setItem(idleReloadKey, '1'); }
        window.location.reload();
      }
      function resetIdleTimer() {
        if (idleTimer !== null) { window.clearTimeout(idleTimer); }
        idleTimer = window.setTimeout(triggerIdleReload, idleMs);
      }

      // ---- sidebar items of the analysis steps (lock / disable / hide) ----
      function sidebarItem(label) {
        var tab = LEGACY_TABS[label] || label;
        return $('.sidebar-menu a[data-value="' + tab + '"]').closest('li');
      }
      function toggleSidebarClass(cls, flag, labels) {
        // a single label arrives as a plain string, not an array
        labels = Array.isArray(labels) ? labels : (labels === undefined || labels === null ? [] : [labels]);
        Object.keys(LEGACY_TABS).forEach(function(label) {
          var item = sidebarItem(label);
          var on = !!flag && labels.indexOf(label) !== -1;
          item.toggleClass(cls, on);
          var link = item.children('a').first();
          if (cls !== 'gdsp-tab-hidden') {
            var off = item.hasClass('gdsp-tab-locked') || item.hasClass('gdsp-tab-disabled');
            if (off) { link.attr('aria-disabled', 'true').attr('tabindex', '-1'); }
            else { link.removeAttr('aria-disabled').removeAttr('tabindex'); }
          }
        });
      }

      // ---- Bulk Downloads progress (live while the ZIP is prepared) ----
      function updateBulkProgress(message) {
        var bar = $('#gdsp_bulk_progress_bar');
        var status = $('#gdsp_bulk_status');
        var button = $('#prepare_bulk');
        var percent = Number(message.percent);
        if (!isFinite(percent)) { percent = 0; }
        percent = Math.max(0, Math.min(100, percent));
        bulkDownloadBusy = !!message.active;
        button.toggleClass('gdsp-download-busy', bulkDownloadBusy);
        var state = message.cancelled ? 'Cancelled' : (message.error ? 'Failed' : (message.complete ? 'Completed' : (message.active ? 'Running' : 'Idle')));
        bar.removeClass('progress-bar-info progress-bar-success progress-bar-danger progress-bar-striped active');
        if (state === 'Running') { bar.addClass('progress-bar-striped active'); }
        else if (state === 'Completed') { bar.addClass('progress-bar-success'); }
        else if (state === 'Failed' || state === 'Cancelled') { bar.addClass('progress-bar-danger'); }
        else { bar.addClass('progress-bar-info'); }
        bar.css('width', percent + '%').attr('aria-valuenow', Math.floor(percent)).text(Math.floor(percent) + '%');
        var text = state + '\n' + (message.text || '');
        if (message.complete || message.error || message.cancelled) { text += '\nFinished at: ' + new Date().toLocaleString(); }
        status.text(text);
      }

      function register() {
        if (!(window.Shiny && typeof window.Shiny.addCustomMessageHandler === 'function')) {
          window.setTimeout(register, 250);
          return;
        }
        window.Shiny.addCustomMessageHandler('gdsp-lock-analysis-tabs', function(m) { toggleSidebarClass('gdsp-tab-locked', m.locked, m.labels); });
        window.Shiny.addCustomMessageHandler('gdsp-disable-analysis-tabs', function(m) { toggleSidebarClass('gdsp-tab-disabled', m.disabled, m.labels); });
        window.Shiny.addCustomMessageHandler('gdsp-hide-analysis-tabs', function(m) { toggleSidebarClass('gdsp-tab-hidden', m.hidden, m.labels); });
        window.Shiny.addCustomMessageHandler('gdsp-bulk-download-progress', updateBulkProgress);
        // prepared ZIP / .rds: show the hidden download link and start it
        window.Shiny.addCustomMessageHandler('gdsp-download-link', function(m) {
          var wrap = $('#' + m.id + '_wrap');
          if (!m.show) { wrap.hide(); return; }
          wrap.show();
          if (m.click) {
            window.setTimeout(function() {
              var link = document.getElementById(m.id);
              if (link && link.getAttribute('href') && link.getAttribute('href') !== '#') { link.click(); }
            }, 150);
          }
        });
        window.Shiny.addCustomMessageHandler('gdsp_set_input', function(m) {
          window.Shiny.setInputValue(m.id, m.value, {priority: 'event'});
        });
      }
      register();

      window.addEventListener('load', function() {
        notifyReloadIfNeeded();
        resetIdleTimer();
        labelBoxToggles();
      });

      // ---- show / hide button of the figure and table boxes ----
      function labelBoxToggles() {
        $('.box .btn-box-tool[data-widget="collapse"]').each(function() {
          var hidden = $(this).closest('.box').hasClass('collapsed-box');
          $(this).attr('title', hidden ? 'Show' : 'Hide').attr('aria-label', hidden ? 'Show' : 'Hide');
        });
      }
      $(document).on('click', '.box .btn-box-tool[data-widget="collapse"]', function() {
        var box = $(this).closest('.box');
        window.setTimeout(function() {
          labelBoxToggles();
          // plots and tables in a box that was just shown are drawn again
          box.trigger('shown');
          $(window).trigger('resize');
        }, 600);
      });

      $(document).on('click', '#prepare_bulk', function(evt) {
        if (bulkDownloadBusy) {
          evt.preventDefault();
          evt.stopImmediatePropagation();
          return false;
        }
        $('#download_all_results_wrap').hide();
        updateBulkProgress({active: true, percent: 2, text: 'Preparing bulk download...'});
        return true;
      });

      ['mousemove', 'mousedown', 'keydown', 'scroll', 'touchstart', 'focus'].forEach(function(evt) {
        window.addEventListener(evt, resetIdleTimer, {passive: true});
      });
    })();
  )---"
  js <- sub("__LEGACY_TABS__", legacy_js, js, fixed = TRUE)

  shiny::tags$head(
    shiny::tags$style(shiny::HTML(css)),
    shiny::tags$script(shiny::HTML(js))
  )
}
