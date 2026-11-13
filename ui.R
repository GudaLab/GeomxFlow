resolve_ui_defaults <- function(name, fallback) {
  fn <- get0(name, mode = "function", inherits = TRUE)
  if (is.function(fn)) {
    out <- tryCatch(fn(), error = function(e) NULL)
    if (!is.null(out)) {
      return(out)
    }
  }

  fallback
}

qc_defaults <- resolve_ui_defaults("default_qc_params", list(
  minSegmentReads = 1000,
  percentTrimmed = 80,
  percentStitched = 80,
  percentAligned = 75,
  percentSaturation = 50,
  minNegativeCount = 1,
  maxNTCCount = 9000,
  minNuclei = 20,
  minArea = 1000
))

segment_defaults <- resolve_ui_defaults("default_segment_gene_params", list(
  cutoff = 2,
  minLOQ = 2
))

pathway_defaults <- resolve_ui_defaults("default_pathway_params", list(
  show_terms = 25,
  show_emap_terms = 15,
  show_cnet_terms = 15,
  max_genes_per_term = 25,
  min_mapped_gsea = 10,
  min_mapped_ora = 10,
  gsea_pvalue_cutoff = 1,
  ora_pvalue_cutoff = 1,
  gsea_min_gs_size = 3,
  gsea_max_gs_size = 500
))

go_defaults <- resolve_ui_defaults("default_go_params", list(
  ontology = "ALL",
  p_adjust_method = "BH",
  show_terms = 25,
  show_emap_terms = 15,
  show_cnet_terms = 15,
  max_genes_per_term = 25,
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.2,
  min_gs_size = 3,
  max_gs_size = 500,
  use_emapplot = TRUE
))

gsea_defaults <- resolve_ui_defaults("default_gsea_params", list(
  category = "H",
  score_type = "std",
  min_gs_size = 3,
  max_gs_size = 50,
  n_perm = 100,
  show_terms = 10
))

manual_image_path <- function(...) {
  paste(c("images", "manual", ...), collapse = "/")
}

manual_caption_from_file <- function(path) {
  stem <- tools::file_path_sans_ext(basename(path))
  stem <- sub("^\\d+_", "", stem)
  stem <- gsub("_+", " ", stem)
  trimws(stem)
}

# Screenshot of a tab's control panel. These live directly in
# www/images/manual (not in the per-section output folders) because they show
# the inputs for a step rather than one of its results.
manual_menu_image <- function(file_nm, caption = "Menu and options") {
  image_path <- file.path("www", "images", "manual", file_nm)
  if (!file.exists(image_path)) {
    return(NULL)
  }

  shiny::div(
    class = "manual-menu",
    shiny::tags$div(class = "manual-menu-caption", caption),
    shiny::tags$img(
      src = manual_image_path(file_nm),
      alt = caption,
      class = "img-responsive manual-menu-img"
    )
  )
}

manual_gallery_from_dir <- function(section_dir) {
  image_dir <- file.path("www", "images", "manual", section_dir)
  if (!dir.exists(image_dir)) {
    return(NULL)
  }

  files <- list.files(image_dir, pattern = "\\.(png|jpe?g|gif|svg)$", ignore.case = TRUE)
  files <- sort(files)
  if (length(files) == 0) {
    return(NULL)
  }

  shiny::div(
    class = "manual-gallery",
    lapply(files, function(file_nm) {
      caption <- manual_caption_from_file(file_nm)
      shiny::div(
        class = "manual-gallery-item",
        shiny::tags$div(class = "manual-gallery-caption", caption),
        shiny::tags$img(
          src = manual_image_path(section_dir, file_nm),
          alt = caption,
          class = "img-responsive manual-gallery-img"
        )
      )
    })
  )
}

ui <- shinydashboard::dashboardPage(
  skin = "black",
  title = "GeomxFlow",
  shinydashboard::dashboardHeader(
    title = "GeomxFlow",
    titleWidth = 290,
    shiny::tags$li(
      class = "dropdown",
      shiny::tags$a(href = "https://www.gudalab-rtools.net", target = "_blank", shiny::icon("globe"), " Gudalab-Rtools")
    )
  ),
  # Sidebar pages come from GDSP_TAB_MAP (scripts/helpers_dashboard.R)
  shinydashboard::dashboardSidebar(
    width = 290,
    davis_lock_menu(gdsp_sidebar_menu("menu_tabs"), names(GDSP_TAB_NEEDS)),
    davis_lock_ui()
  ),
  shinydashboard::dashboardBody(
    gdsp_dashboard_head(),
    # closes the session after 24 hours without activity, with a message
    davis_idle_timeout_ui(24),
    shiny::tags$head(gdsp_console_head_tags()),
    # Error of a step that stopped: shown at the top of that step's page
    shiny::uiOutput("analysis_error_banner"),
    shinydashboard::tabItems(
      gdsp_home_page(),
      gdsp_analysis_page(
        "setup",
        settings_title = "Data input",
        shiny::tagList(
            shiny::radioButtons(
              "setup_data_source",
              "Input source",
              choices = c("Upload Files" = "upload", "Load Example Data" = "example"),
              selected = "upload"
            ),
            shiny::conditionalPanel(
              condition = "input.setup_data_source == 'upload'",
              shiny::fileInput("dcc_zip", "DCC folder (.zip)", accept = c(".zip")),
              shiny::fileInput("pkc_file", "PKC file (.pkc or .zip)", accept = c(".pkc", ".PKC", ".zip")),
              shiny::fileInput("annotation_file", "Annotation workbook (.xlsx/.xls)", accept = c(".xlsx", ".xls"))
            ),
            shiny::conditionalPanel(
              condition = "input.setup_data_source == 'example'",
              shiny::selectInput(
                "example_dataset_id",
                "Example dataset",
                choices = example_dataset_choices(),
                selected = DEFAULT_EXAMPLE_DATASET_ID
              ),
              shiny::uiOutput("example_dataset_info_ui")
            ),
            shiny::uiOutput("overlay_source_ui"),
            shiny::hr(),
            shiny::selectInput("pheno_sheet", "Phenodata sheet", choices = character(), selected = character()),
            shiny::selectInput("pheno_dcc_col", "Sample ID column (eg: sample_id)", choices = NULL),
            shiny::selectizeInput("protocol_cols", "Protocol data columns (eg: aoi, roi)", choices = NULL, multiple = TRUE),
            shiny::selectizeInput("experiment_cols", "Experiment data columns (eg: panel)", choices = NULL, multiple = TRUE),
            shiny::selectInput("analysis_slide_col", "Slide column (eg: slide_id or slide name)", choices = NULL),
            shiny::selectInput("analysis_group_col", "Group column (eg: group or paitient_id, etc)", choices = NULL),
            shiny::selectInput("analysis_segment_col", "Segment column (eg: segment or AOI_label)", choices = NULL),
            shiny::selectizeInput(
              "sankey_cols",
              "Sankey network (Select 2 to 4 columns)",
              choices = NULL,
              multiple = TRUE,
              options = list(maxItems = 4, placeholder = "Choose 2-4 annotation columns")
            ),
            # Step by step only: every page has its own run button (the
            # one-click "Run full workflow" button was removed)
            shinyWidgets::actionBttn("load_data", "Load data", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_setup_results()
      ),
      gdsp_analysis_page(
        "qc",
        settings_title = "QC settings",
        shiny::tagList(
            shiny::radioButtons(
              "qc_sample_scope",
              "Samples used for normalization and downstream analysis",
              choices = c(
                "Use only QC-passed samples" = "pass_only",
                "Use all samples, even if QC failed" = "all_samples"
              ),
              selected = "pass_only"
            ),
            shiny::numericInput("qc_minSegmentReads", "minSegmentReads", value = qc_defaults$minSegmentReads, min = 0, step = 100),
            shiny::numericInput("qc_percentTrimmed", "percentTrimmed", value = qc_defaults$percentTrimmed, min = 0, max = 100, step = 1),
            shiny::numericInput("qc_percentStitched", "percentStitched", value = qc_defaults$percentStitched, min = 0, max = 100, step = 1),
            shiny::numericInput("qc_percentAligned", "percentAligned", value = qc_defaults$percentAligned, min = 0, max = 100, step = 1),
            shiny::numericInput("qc_percentSaturation", "percentSaturation", value = qc_defaults$percentSaturation, min = 0, max = 100, step = 1),
            shiny::numericInput("qc_minNegativeCount", "minNegativeCount", value = qc_defaults$minNegativeCount, min = 0, step = 1),
            shiny::numericInput("qc_maxNTCCount", "maxNTCCount", value = qc_defaults$maxNTCCount, min = 0, step = 100),
            shiny::numericInput("qc_minNuclei", "minNuclei", value = qc_defaults$minNuclei, min = 0, step = 1),
            shiny::numericInput("qc_minArea", "minArea", value = qc_defaults$minArea, min = 0, step = 100),
            shinyWidgets::actionBttn("reset_qc_defaults", "Reset QC defaults", style = "bordered", color = "primary", icon = shiny::icon("rotate-left"), size = "sm"),
            shinyWidgets::actionBttn("run_qc", "Run QC", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("qc", "QC", "QC table", "QC plot", "560px")
      ),
      gdsp_analysis_page(
        "segment",
        settings_title = "Segment gene settings",
        shiny::tagList(
            shiny::numericInput("segment_cutoff", "LOQ cutoff", value = segment_defaults$cutoff, min = 0, step = 1),
            shiny::numericInput("segment_minLOQ", "Minimum LOQ", value = segment_defaults$minLOQ, min = 0, step = 0.5),
            shiny::textAreaInput(
              "segment_goi_text",
              "Genes of interest (optional)",
              value = "",
              rows = 7,
              placeholder = paste(default_segment_goi(), collapse = "\n")
            ),
            shiny::helpText("Optional. Enter one gene per line, or separate genes with commas or semicolons. Leave blank to use the default GOI list."),
            shinyWidgets::actionBttn("run_segment", "Run segment gene detection", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("segment", "Segment gene", "Segment gene table", "Segment gene plot", "560px")
      ),
      gdsp_analysis_page(
        "norm",
        settings_title = "Normalization settings",
        shiny::tagList(
            shiny::selectInput(
              "norm_method",
              "Normalization method",
              choices = c(
                "Upper quartile / Q3" = "quant",
                "Negative probe" = "neg"
              ),
              selected = "quant"
            ),
            shiny::selectInput(
              "norm_annotation_col",
              "Annotation for normalization plots",
              choices = c("Segment", "group", "slide_id"),
              selected = "Segment"
            ),
            shiny::selectInput(
              "norm_to_elt",
              "Output normalized assay",
              choices = c("q_norm", "neg_norm"),
              selected = "q_norm"
            ),
            shiny::selectInput(
              "batch_correction_method",
              "Batch / slide-effect correction",
              choices = c(
                "None" = "none",
                "RUV4 via standR" = "ruv4"
              ),
              selected = "none"
            ),
            shiny::conditionalPanel(
              condition = "input.batch_correction_method != 'none'",
              shiny::selectInput(
                "batch_correction_col",
                "Batch / slide column",
                choices = c("slide_id", "group", "Segment"),
                selected = "slide_id"
              ),
              shiny::selectizeInput(
                "batch_preserve_cols",
                "Biological columns to preserve",
                choices = c("group", "Segment", "slide_id"),
                selected = c("group", "Segment"),
                multiple = TRUE
              ),
              shiny::helpText("Preserved columns are protected from removal. Avoid choosing variables that are completely confounded with the batch column.")
            ),
            shiny::conditionalPanel(
              condition = "input.batch_correction_method == 'ruv4'",
              shiny::numericInput("batch_ruv4_k", "RUV4 unwanted factors (k)", value = 1, min = 1, step = 1),
              shiny::numericInput("batch_ruv4_ncg", "Automatically selected stable control genes", value = 200, min = 10, step = 10)
            ),
            shiny::conditionalPanel(
              condition = "input.norm_method == 'quant'",
              shiny::numericInput("norm_desired_quantile", "Desired quantile", value = 0.75, min = 0.05, max = 1, step = 0.05)
            ),
            shiny::conditionalPanel(
              condition = "input.norm_method == 'neg'",
              shiny::selectInput("norm_from_elt", "Source assay", choices = c("exprs"), selected = "exprs")
            ),
            shinyWidgets::actionBttn("run_norm", "Run normalization", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("norm", "Normalization", "Normalization table", "Normalization plot", "560px")
      ),
      gdsp_analysis_page(
        "cluster",
        settings_title = "Clustering settings",
        shiny::tagList(
            shiny::selectInput(
              "cluster_input_elt",
              "Normalized assay for clustering",
              choices = c("q_norm", "neg_norm"),
              selected = "q_norm"
            ),
            shiny::textInput("cluster_log_elt", "Log assay name", value = "log_q"),
            shiny::numericInput("cluster_umap_seed", "UMAP seed", value = 42, min = 1, step = 1),
            shiny::checkboxInput("cluster_run_tsne", "Run t-SNE", value = TRUE),
            shiny::numericInput("cluster_tsne_perplexity", "t-SNE perplexity (0 = auto)", value = 0, min = 0, step = 1),
            shiny::numericInput("cluster_variable_quantile", "High-CV quantile", value = 0.8, min = 0.1, max = 0.99, step = 0.05),
            shiny::numericInput("cluster_max_pcs", "Maximum PCA dimensions", value = 30, min = 2, step = 1),
            shinyWidgets::actionBttn("run_cluster", "Run clustering", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("cluster", "Clustering", "Clustering table", "Clustering plot", "560px")
      ),
      gdsp_analysis_page(
        "de",
        settings_title = "Differential analysis settings",
        shiny::tagList(
            shiny::selectInput(
              "de_group_var",
              "Differential analysis mode",
              choices = c(
                "Mixed model: group" = "group_mixed",
                "Pairwise: group" = "group_pairwise",
                "Mixed model: Segment" = "Segment_mixed",
                "Pairwise: Segment" = "Segment_pairwise"
              ),
              selected = "Segment_mixed"
            ),
            shiny::conditionalPanel(
              condition = "['group', 'group_mixed', 'group_pairwise'].indexOf(input.de_group_var) >= 0",
              shiny::selectizeInput(
                "de_filter_segments",
                "Keep segment(s) [optional]",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "All segments")
              )
            ),
            shiny::conditionalPanel(
              condition = "['Segment', 'Segment_mixed', 'Segment_pairwise'].indexOf(input.de_group_var) >= 0",
              shiny::selectizeInput(
                "de_filter_groups",
                "Keep group(s) [optional]",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "All groups")
              )
            ),
            shiny::conditionalPanel(
              condition = "['group_pairwise', 'Segment_pairwise'].indexOf(input.de_group_var) >= 0",
              shiny::selectizeInput(
                "de_pairwise_contrasts",
                "Pairwise contrasts [optional]",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "All valid pairwise contrasts")
              )
            ),
            shiny::conditionalPanel(
              condition = "['group', 'group_mixed', 'Segment', 'Segment_mixed'].indexOf(input.de_group_var) >= 0",
              shiny::selectInput(
                "de_random_effect_col",
                "Mixed-model random effect",
                choices = c("slide_id"),
                selected = "slide_id"
              ),
              shiny::helpText("AOIs that share this value are treated as repeated measures (random intercept). Use the slide by default, or the patient/case column when several tissue cores share one slide.")
            ),
            shiny::radioButtons(
              "de_significance_metric",
              "Significance metric",
              choices = c("FDR" = "fdr", "P value" = "p_value"),
              selected = "fdr",
              inline = TRUE
            ),
            shiny::numericInput("de_lfc_cut", "logFC cutoff", value = 0.5, min = 0, step = 0.1),
            shiny::conditionalPanel(
              condition = "input.de_significance_metric == 'fdr'",
              shiny::numericInput("de_fdr_cut", "FDR cutoff", value = 0.05, min = 0, max = 1, step = 0.01)
            ),
            shiny::conditionalPanel(
              condition = "input.de_significance_metric == 'p_value'",
              shiny::numericInput("de_p_cut", "P value cutoff", value = 0.05, min = 0, max = 1, step = 0.01)
            ),
            shiny::numericInput("de_top_n_labels", "Top labels", value = 50, min = 1, step = 1),
            shiny::checkboxInput("de_heatmap_cladogram", "Use cladogram in DE heatmap", value = TRUE),
            shiny::selectizeInput(
              "de_heatmap_annotation_cols",
              "DE heatmap annotation columns",
              choices = c("Segment", "group", "slide_id"),
              selected = c("Segment", "slide_id"),
              multiple = TRUE,
              options = list(placeholder = "Select DE heatmap annotation columns")
            ),
            shinyWidgets::actionBttn("run_de", "Run differential analysis", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("de", "Differential analysis", "Differential table", "Differential plot", "560px")
      ),
      gdsp_analysis_page(
        "goi",
        settings_title = "Genes of interest settings",
        shiny::tagList(
            shiny::textAreaInput(
              "goi_plot_text",
              "Genes of interest for plotting (optional)",
              value = "",
              rows = 7,
              placeholder = paste(default_segment_goi(), collapse = "\n")
            ),
            shiny::helpText("Optional. Leave blank to use the top 5 significant genes from Differential Analysis when available. If none are available, the Segment Gene Detection GOI list is used."),
            shiny::selectInput(
              "goi_violin_group_col",
              "Violin x-axis group",
              choices = c("Segment", "group", "slide_id"),
              selected = "Segment"
            ),
            shiny::selectInput(
              "goi_violin_facet_col",
              "Violin facet",
              choices = c("None", "group", "slide_id"),
              selected = "None"
            ),
            shiny::selectInput(
              "goi_scatter_group_col",
              "Scatter x-axis group",
              choices = c("group", "Segment", "slide_id"),
              selected = "group"
            ),
            shiny::selectInput(
              "goi_scatter_facet_col",
              "Scatter facet",
              choices = c("None", "group", "slide_id"),
              selected = "None"
            ),
            shinyWidgets::actionBttn("run_goi", "Draw gene plots", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("goi", "Genes of interest", "GOI table", "GOI plot", "620px")
      ),
      gdsp_analysis_page(
        "overlay",
        settings_title = "Spatial overlay settings",
        shiny::tagList(
            shiny::helpText("Select the OME-TIFF source from Setup, then adjust the overlay settings here. This tab stays disabled until an image source is available."),
            shiny::helpText("When multiple OME-TIFF files are uploaded, use the slide-to-image dropdowns below to force the correct image for each slide. Leave a slide on Auto-detect to keep filename-based matching."),
            shiny::uiOutput("overlay_uploaded_mapping_ui"),
            shiny::selectizeInput(
              "overlay_color_by",
              "Colour overlay by (max 2 columns)",
              choices = NULL,
              multiple = TRUE,
              options = list(
                maxItems = 2,
                placeholder = "Load data to choose annotation columns"
              )
            ),
            shiny::helpText("One overlay image is created for each column you choose. Selecting two columns adds a third image coloured by their combination."),
            shiny::checkboxInput("overlay_hi_res", "High-resolution overlay rendering", value = FALSE),
            shiny::numericInput("overlay_preferred_res", "Preferred OME resolution level", value = 6, min = 1, step = 1),
            shiny::numericInput("overlay_scale_bar_width", "Scale bar width", value = 0.5, min = 0.1, step = 0.1),
            shiny::numericInput("overlay_text_distance", "Label distance", value = 130, min = 0, step = 10),
            shinyWidgets::actionBttn("run_overlay_btn", "Draw spatial overlay", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("overlay", "Spatial overlay", "Overlay table", "Overlay plot", "700px")
      ),
      gdsp_analysis_page(
        "roi",
        settings_title = "Interactive ROI settings",
        shiny::tagList(
            shiny::helpText("VoltRon-style ROI analysis: per-ROI QC, ROI maps for each tissue section, gene expression on the ROI map, PCA, ROI-type markers, and a focused comparison of two levels within selected ROIs."),
            shiny::selectInput("roi_section_col", "Tissue section / sample column", choices = NULL),
            shiny::fluidRow(
              shiny::column(6, shiny::selectInput("roi_x_col", "ROI X column", choices = NULL)),
              shiny::column(6, shiny::selectInput("roi_y_col", "ROI Y column", choices = NULL))
            ),
            shiny::selectInput("roi_label_col", "ROI label column", choices = NULL),
            shiny::numericInput("roi_cpn_cutoff", "Count-per-nucleus cut-off (shown on the QC plot)", value = 500, min = 0, step = 50),
            shiny::textAreaInput("roi_feature_genes", "Genes to draw on the ROI map", value = "", rows = 2, placeholder = "COL1A1\nC1S"),
            shiny::selectizeInput(
              "roi_feature_sections",
              "Sections for the gene map",
              choices = NULL,
              multiple = TRUE,
              options = list(placeholder = "All sections")
            ),
            shiny::selectInput("roi_type_base", "Reference ROI type for ROI-type markers", choices = NULL),
            shiny::tags$hr(),
            shiny::tags$strong("Focused comparison"),
            shiny::selectInput("roi_subset_col", "Restrict to ROIs where", choices = NULL),
            shiny::selectizeInput(
              "roi_subset_values",
              "is one of",
              choices = NULL,
              multiple = TRUE,
              options = list(placeholder = "All ROIs")
            ),
            shiny::selectInput("roi_contrast_col", "Compare levels of", choices = NULL),
            shiny::fluidRow(
              shiny::column(6, shiny::selectInput("roi_contrast_a", "Test level", choices = NULL)),
              shiny::column(6, shiny::selectInput("roi_contrast_b", "Reference level", choices = NULL))
            ),
            shiny::textAreaInput("roi_contrast_genes", "Genes to show per ROI", value = "", rows = 3, placeholder = "COL3A1\nCOL1A2\nFN1"),
            shiny::fluidRow(
              shiny::column(6, shiny::numericInput("roi_lfc_cut", "|log2FC| cut-off", value = 1, min = 0, step = 0.25)),
              shiny::column(6, shiny::numericInput("roi_fdr_cut", "FDR cut-off", value = 0.05, min = 0, max = 1, step = 0.01))
            ),
            shinyWidgets::actionBttn("run_roi", "Run ROI analysis", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("roi", "ROI analysis", "ROI analysis table", "ROI analysis plot", "760px")
      ),
      gdsp_analysis_page(
        "deconv",
        settings_title = "Deconvolution settings",
        shiny::tagList(
            shiny::helpText("Estimates the cell-type proportions of every ROI / AOI from its normalized expression, as VisiumFlow does for Visium spots. Run Normalization first."),
            shiny::selectInput(
              "deconv_method",
              "Method",
              choices = c("SpatialDecon (NanoString, if installed)" = "spatialdecon", "Built-in non-negative least squares" = "nnls"),
              selected = "spatialdecon"
            ),
            shiny::selectInput(
              "deconv_reference",
              "Cell profile matrix",
              choices = c("safeTME: human immune and stromal cells (SpatialDecon)" = "safeTME", "Upload a cell profile matrix" = "upload"),
              selected = "safeTME"
            ),
            shiny::conditionalPanel(
              condition = "input.deconv_reference == 'upload'",
              shiny::fileInput("deconv_reference_file", "Cell profile matrix (.csv or .tsv)", accept = c(".csv", ".tsv", ".txt")),
              shiny::helpText("Genes in the first column, one column per cell type with its mean expression (for example from a single-cell reference of the same tissue).")
            ),
            shiny::selectInput(
              "deconv_organism",
              "Organism (auto-detected from PKC when available)",
              choices = c("Auto-detect from PKC" = "auto", "Human" = "human", "Mouse" = "mouse"),
              selected = "auto"
            ),
            shiny::selectInput("deconv_group_col", "Group ROIs by", choices = c("Segment", "group", "slide_id"), selected = "Segment"),
            shiny::helpText("The ROI X / Y and section columns of the Interactive ROI page draw the main cell type of each ROI on the slide."),
            shinyWidgets::actionBttn("run_deconv", "Run deconvolution", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("deconv", "Deconvolution", "Deconvolution table", "Deconvolution plot", "640px")
      ),
      gdsp_analysis_page(
        "activity",
        settings_title = "Activity settings",
        shiny::tagList(
            shiny::helpText("Scores pathway (PROGENy), transcription factor (CollecTRI / DoRothEA) or Hallmark activity in every ROI from its normalized expression with decoupleR's univariate linear model, as in XeniumFlow and VisiumFlow. Run Normalization first."),
            shiny::selectInput(
              "activity_network",
              "Activities",
              choices = c("Pathways: PROGENy (14 pathways)" = "progeny", "Transcription factors: CollecTRI / DoRothEA" = "tf", "MSigDB Hallmark gene sets" = "hallmark"),
              selected = "progeny"
            ),
            shiny::selectInput(
              "activity_organism",
              "Organism (auto-detected from PKC when available)",
              choices = c("Auto-detect from PKC" = "auto", "Human" = "human", "Mouse" = "mouse"),
              selected = "auto"
            ),
            shiny::selectInput("activity_group_col", "Group ROIs by", choices = c("Segment", "group", "slide_id"), selected = "Segment"),
            shiny::numericInput("activity_minsize", "Minimum target genes per activity", value = 5, min = 2, max = 100, step = 1),
            shiny::numericInput("activity_max_features", "Activities shown in the heatmaps", value = 40, min = 5, max = 200, step = 5),
            shinyWidgets::actionBttn("run_activity", "Run activity scoring", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = gdsp_results_boxes("activity", "Activity", "Activity table", "Activity plot", "640px")
      ),
      gdsp_analysis_page(
        "pathway",
        settings_title = "Pathway analysis settings",
        shiny::tagList(
            shiny::selectInput("pathway_input_choice", "Significant DE comparison", choices = NULL),
            shiny::selectInput(
              "pathway_organism",
              "Organism (auto-detected from PKC when available)",
              choices = c("Auto-detect from PKC" = "auto", "Human" = "human", "Mouse" = "mouse"),
              selected = "auto"
            ),
            shiny::numericInput("pathway_show_terms", "Show terms in bar and bubble plots", value = pathway_defaults$show_terms, min = 1, step = 1),
            shiny::numericInput("pathway_show_emap_terms", "Show terms in emapplot", value = pathway_defaults$show_emap_terms, min = 1, step = 1),
            shiny::numericInput("pathway_show_cnet_terms", "Show terms in gene-pathway network", value = pathway_defaults$show_cnet_terms, min = 1, step = 1),
            shiny::numericInput("pathway_max_genes_per_term", "Max genes per pathway in network", value = pathway_defaults$max_genes_per_term, min = 1, step = 1),
            shiny::numericInput("pathway_min_mapped_gsea", "Minimum mapped genes for GSEA", value = pathway_defaults$min_mapped_gsea, min = 1, step = 1),
            shiny::numericInput("pathway_min_mapped_ora", "Minimum mapped genes for ORA", value = pathway_defaults$min_mapped_ora, min = 1, step = 1),
            shiny::numericInput("pathway_gsea_pvalue_cutoff", "GSEA p-value cutoff", value = pathway_defaults$gsea_pvalue_cutoff, min = 0, max = 1, step = 0.05),
            shiny::numericInput("pathway_ora_pvalue_cutoff", "ORA p-value cutoff", value = pathway_defaults$ora_pvalue_cutoff, min = 0, max = 1, step = 0.05),
            shiny::numericInput("pathway_gsea_min_gs_size", "Minimum panel genes per gene set (GSEA and ORA)", value = pathway_defaults$gsea_min_gs_size, min = 1, step = 1),
            shiny::numericInput("pathway_gsea_max_gs_size", "Maximum panel genes per gene set (GSEA and ORA)", value = pathway_defaults$gsea_max_gs_size, min = 5, step = 10),
            shiny::helpText("GSEA p-value cutoff and gene-set size fields are optional tuning parameters. Leave the defaults unless you need stricter or broader pathway calls."),
            shiny::selectInput(
              "pathway_kegg_source",
              "KEGG gene sets",
              choices = c("MSigDB KEGG (offline, default)" = "msigdb", "KEGG web service (online, latest release)" = "online"),
              selected = "msigdb"
            ),
            shiny::helpText("MSigDB KEGG comes with the msigdbr package, so pathway analysis works without internet access (the same source as the other SpatioProfiler apps). The KEGG web service has the latest pathways but needs internet access; MSigDB C2 is used if it fails."),
            shiny::checkboxInput("pathway_use_emapplot", "Create pathway similarity network (emapplot)", value = TRUE),
            shinyWidgets::actionBttn("run_pathway", "Run pathway analysis", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = shiny::tagList(
          gdsp_table_box("pathway", choice_label = "Pathway table", title = "Pathway tables"),
          gdsp_enrich_plot_box("pathway", "pathway", title = "Pathway figures")
        )
      ),
      gdsp_analysis_page(
        "gsea",
        settings_title = "GSEA settings",
        shiny::tagList(
            shiny::selectInput("gsea_input_choice", "DE comparison", choices = NULL),
            shiny::selectInput(
              "gsea_organism",
              "Organism (auto-detected from PKC when available)",
              choices = c("Auto-detect from PKC" = "auto", "Human" = "human", "Mouse" = "mouse"),
              selected = "auto"
            ),
            shiny::selectInput(
              "gsea_category",
              "MSigDB category",
              choices = c(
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
              ),
              selected = gsea_defaults$category
            ),
            shiny::selectInput(
              "gsea_score_type",
              "scoreType",
              choices = c("std" = "std", "pos" = "pos", "neg" = "neg"),
              selected = gsea_defaults$score_type
            ),
            shiny::numericInput("gsea_min_gs_size", "Minimum panel genes per gene set", value = gsea_defaults$min_gs_size, min = 1, max = 500, step = 1),
            shiny::numericInput("gsea_max_gs_size", "Maximum panel genes per gene set", value = gsea_defaults$max_gs_size, min = 5, max = 5000, step = 5),
            shiny::helpText("Gene-set size fields are optional tuning parameters. Leave the defaults unless you need to tighten or broaden the tested pathway sets."),
            shiny::numericInput("gsea_n_perm", "Number of permutations", value = gsea_defaults$n_perm, min = 10, max = 10000, step = 10),
            shiny::numericInput("gsea_show_terms", "Number of significant pathways to plot", value = gsea_defaults$show_terms, min = 1, max = 50, step = 1),
            shinyWidgets::actionBttn("run_gsea", "Run GSEA", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = shiny::tagList(
          gdsp_table_box("gsea", choice_label = "GSEA table", title = "GSEA tables"),
          gdsp_enrich_plot_box("gsea", "gsea", title = "GSEA figures")
        )
      ),
      gdsp_analysis_page(
        "go",
        settings_title = "Gene Ontology settings",
        shiny::tagList(
            shiny::selectInput("go_input_choice", "Significant DE comparison", choices = NULL),
            shiny::selectInput(
              "go_organism",
              "Organism (auto-detected from PKC when available)",
              choices = c("Auto-detect from PKC" = "auto", "Human" = "human", "Mouse" = "mouse"),
              selected = "auto"
            ),
            shiny::selectInput(
              "go_ontology",
              "Gene Ontology category",
              choices = c("ALL" = "ALL", "Biological Process (BP)" = "BP", "Molecular Function (MF)" = "MF", "Cellular Component (CC)" = "CC"),
              selected = go_defaults$ontology
            ),
            shiny::selectInput(
              "go_p_adjust_method",
              "pAdjustMethod",
              choices = c("BH", "BY", "bonferroni", "holm", "hochberg", "hommel", "fdr", "none"),
              selected = go_defaults$p_adjust_method
            ),
            shiny::numericInput("go_show_terms", "Show GO terms in bar and bubble plots", value = go_defaults$show_terms, min = 1, step = 1),
            shiny::numericInput("go_show_emap_terms", "Show GO terms in similarity network", value = go_defaults$show_emap_terms, min = 1, step = 1),
            shiny::numericInput("go_show_cnet_terms", "Show GO terms in gene-term network", value = go_defaults$show_cnet_terms, min = 1, step = 1),
            shiny::numericInput("go_max_genes_per_term", "Max genes per GO term in network", value = go_defaults$max_genes_per_term, min = 1, step = 1),
            shiny::numericInput("go_pvalue_cutoff", "GO p-value cutoff", value = go_defaults$pvalue_cutoff, min = 0, max = 1, step = 0.01),
            shiny::numericInput("go_qvalue_cutoff", "GO q-value cutoff", value = go_defaults$qvalue_cutoff, min = 0, max = 1, step = 0.01),
            shiny::numericInput("go_min_gs_size", "Minimum panel genes per gene set", value = go_defaults$min_gs_size, min = 1, max = 500, step = 1),
            shiny::numericInput("go_max_gs_size", "Maximum panel genes per gene set", value = go_defaults$max_gs_size, min = 5, max = 5000, step = 10),
            shiny::helpText("Gene-set size fields are optional tuning parameters. Leave the defaults unless you need to tighten or broaden the tested GO terms."),
            shiny::checkboxInput("go_use_emapplot", "Create GO similarity network (emapplot)", value = go_defaults$use_emapplot),
            shinyWidgets::actionBttn("run_go", "Run GO enrichment", style = "unite", color = "primary", icon = shiny::icon("play"), size = "md")
        ),
        results = shiny::tagList(
          gdsp_table_box("go", choice_label = "GO table", title = "GO enrichment tables"),
          gdsp_enrich_plot_box("go", "go", title = "GO enrichment figures")
        )
      ),
      gdsp_runlog_page(),
      gdsp_bulk_page(),
      # page by page guide with the reference run (scripts/gdsp_manual.R)
      shinydashboard::tabItem(tabName = "manual", gdsp_page_header("manual"), gdsp_manual_ui()),
      gdsp_session_page(),
      gdsp_about_page()
    )
  )
)
