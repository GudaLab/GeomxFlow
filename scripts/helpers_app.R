`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0) {
    y
  } else {
    x
  }
}

IMAGE_FORMAT_CHOICES <- c(
  "PNG" = ".png",
  "JPG" = ".jpg",
  "TIFF" = ".tiff",
  "PDF" = ".pdf",
  "SVG" = ".svg",
  "BMP" = ".bmp",
  "EPS" = ".eps",
  "PS" = ".ps"
)

APP_THEME <- bslib::bs_theme(
  version = 5,
  bg = "#fbfaf6",
  fg = "#1f2933",
  primary = "#0b6e4f",
  secondary = "#a44a3f",
  success = "#197278",
  info = "#24577a",
  base_font = bslib::font_collection("Segoe UI", "Arial", "sans-serif"),
  heading_font = bslib::font_collection("Georgia", "Times New Roman", "serif")
)

app_required_packages <- function(stage = c("setup")) {
  stage <- unique(stage)
  pkg_map <- get0("APP_STAGE_PACKAGES", inherits = TRUE)
  if (is.null(pkg_map)) {
    pkg_map <- list(
      setup = c("readxl", "dplyr", "ggplot2", "ggforce", "ggalluvial", "DT", "networkD3"),
      geomx = c(
        "NanoStringNCTools", "GeomxTools", "Biobase", "dplyr", "ggplot2",
        "reshape2", "cowplot", "umap", "Rtsne", "pheatmap", "ggrepel", "tidyr", "scales", "limma"
      ),
      batch_ruv4 = c("standR"),
      clustering = character(),
      overlay = c("RBioFormats", "SpatialOmicsOverlay", "XML"),
      pathway = c("readr", "stringr", "clusterProfiler", "enrichplot", "msigdbr", "igraph", "tidygraph", "ggraph", "org.Hs.eg.db", "org.Mm.eg.db", "fgsea")
    )
  }

  unique(unlist(pkg_map[stage], use.names = FALSE))
}

missing_stage_packages <- function(stage = c("setup")) {
  pkgs <- app_required_packages(stage)
  pkgs[!vapply(pkgs, function(pkg) nzchar(system.file(package = pkg)), logical(1))]
}

java_dependent_packages <- function() {
  c("RBioFormats", "SpatialOmicsOverlay", "rJava")
}

java_troubleshooting_hint <- function() {
  java_home <- getOption("gdsp.davis.java_home", NA_character_)
  arch <- R.version$arch

  detail <- if (is.character(java_home) && length(java_home) == 1L &&
                !is.na(java_home) && nzchar(java_home)) {
    paste0("JAVA_HOME resolved to '", java_home, "', but the JVM there could not be started.")
  } else {
    "No Java installation was found on this machine."
  }

  paste0(
    "\n\nThis step needs Java. ", detail,
    "\nFix: install a JDK matching this R build (", arch, ") -- Temurin JDK 17 or 21 ",
    "from https://adoptium.net -- then restart R.",
    "\nIf a JDK is already installed elsewhere, point the app at it before startup with:",
    "\n  Sys.setenv(GDSP_DAVIS_JAVA_HOME = \"C:/Program Files/Eclipse Adoptium/jdk-21\")",
    "\nRun scripts/check_java.R for a full diagnostic."
  )
}

load_stage_packages <- function(stage = c("setup")) {
  missing <- missing_stage_packages(stage)
  if (length(missing) > 0) {
    stop(
      "Missing required R packages for this step: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  invisible(lapply(app_required_packages(stage), function(pkg) {
    tryCatch(
      suppressPackageStartupMessages(
        library(pkg, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
      ),
      error = function(e) {
        msg <- conditionMessage(e)
        is_java_issue <- pkg %in% java_dependent_packages() ||
          grepl("JAVA_HOME|rJava|jvm", msg, ignore.case = TRUE)

        stop(
          "R package '", pkg, "' is installed but could not be loaded: ", msg,
          if (isTRUE(is_java_issue)) java_troubleshooting_hint() else "",
          call. = FALSE
        )
      }
    )
  }))
}

clean_text <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("\\s+", " ", x)
  x
}

safe_name <- function(x) {
  gsub("[^A-Za-z0-9_\\-]+", "_", as.character(x))
}

safe_dir_name <- function(x, fallback = "section") {
  dir_name <- trimws(as.character(x %||% ""))
  dir_name <- gsub('[\\/:*?"<>|]+', "_", dir_name)
  dir_name <- gsub("\\s+", " ", dir_name)
  dir_name <- trimws(dir_name)
  if (!nzchar(dir_name)) {
    dir_name <- fallback
  }
  dir_name
}

safe_file_stem <- function(x, max_chars = 60L, fallback = "result") {
  stem <- safe_name(x)
  stem <- gsub("_+", "_", stem)
  stem <- gsub("^_+|_+$", "", stem)
  if (!nzchar(stem)) {
    stem <- fallback
  }

  max_chars <- as.integer(max_chars %||% 60L)
  if (!is.finite(max_chars) || max_chars < 8L) {
    max_chars <- 60L
  }
  substr(stem, 1L, max_chars)
}

# Case-fold first, then drop separators. Stripping [^a-z0-9] before tolower()
# would delete every uppercase character, so "DNA" and "RNA" both collapsed to
# "" and compared equal. Every caller canonicalises both sides of a comparison,
# so folding first only makes those comparisons more precise.
canon <- function(x) {
  gsub("[^a-z0-9]+", "", tolower(as.character(x)))
}

.num_clean <- function(x) {
  suppressWarnings(as.numeric(gsub("[^0-9.]+", "", as.character(x))))
}

pick1 <- function(cands, nms) {
  hit <- cands[cands %in% nms]
  if (length(hit) == 0) {
    NA_character_
  } else {
    hit[1]
  }
}

merge_named_list <- function(existing, additions) {
  existing <- existing %||% list()
  additions <- additions %||% list()

  if (length(additions) == 0) {
    return(existing)
  }

  for (nm in names(additions)) {
    existing[[nm]] <- additions[[nm]]
  }

  existing
}

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

app_root_dir <- function() {
  root <- get0("APP_ROOT", inherits = TRUE)
  if (!is.character(root) || length(root) != 1L || !nzchar(root)) {
    root <- getOption("gdsp.davis.app_root")
  }
  if (!is.character(root) || length(root) != 1L || !nzchar(root)) {
    root <- getwd()
  }

  normalizePath(root, winslash = "/", mustWork = FALSE)
}

is_writable_directory <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(path)) {
    return(FALSE)
  }

  ok <- tryCatch({
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) {
      return(FALSE)
    }

    probe <- file.path(
      path,
      paste0(".write_test_", Sys.getpid(), "_", as.integer(stats::runif(1, min = 1, max = 1e9)))
    )
    created <- isTRUE(file.create(probe))
    if (file.exists(probe)) {
      unlink(probe, force = TRUE)
    }
    created
  }, warning = function(w) FALSE, error = function(e) FALSE)

  isTRUE(ok)
}

first_writable_dir <- function(paths, fallback = tempdir()) {
  paths <- unique(paths[nzchar(paths %||% character())])

  for (path in paths) {
    if (is_writable_directory(path)) {
      return(normalizePath(path, winslash = "/", mustWork = FALSE))
    }
  }

  normalizePath(fallback, winslash = "/", mustWork = FALSE)
}

app_state_dir <- function() {
  state_override <- Sys.getenv("GDSP_DAVIS_STATE_DIR", unset = "")
  preferred <- if (nzchar(state_override)) {
    state_override
  } else {
    file.path(app_root_dir(), ".gdsp_davis_state")
  }

  fallback_data_dir <- tryCatch(
    tools::R_user_dir("GDSP-DAVis", which = "data"),
    error = function(e) ""
  )

  first_writable_dir(c(preferred, fallback_data_dir, file.path(tempdir(), "GeomxFlow_state")))
}

create_session_workspace <- function(root = tempdir()) {
  ensure_dir(root)
  stamp <- format(Sys.time(), "%Y%m%d_%H%M%OS6")
  stamp <- gsub("[^0-9]", "", stamp)
  session_dir <- tempfile(pattern = paste0("geomx_shiny_", stamp, "_"), tmpdir = root)
  if (!dir.create(session_dir, recursive = FALSE, showWarnings = FALSE)) {
    stop("Could not create an isolated session workspace in ", root, call. = FALSE)
  }
  marker_path <- file.path(session_dir, ".gdsp_davis_session")
  if (!isTRUE(file.create(marker_path))) {
    stop("Could not mark the isolated session workspace at ", session_dir, call. = FALSE)
  }
  ensure_dir(file.path(session_dir, "dccs"))
  ensure_dir(file.path(session_dir, "pkcs"))
  ensure_dir(file.path(session_dir, "annotation"))
  ensure_dir(file.path(session_dir, "ometiff"))

  normalizePath(session_dir, winslash = "/", mustWork = TRUE)
}

cleanup_session_workspace <- function(session_dir) {
  session_dir <- as.character(session_dir %||% "")[1]
  if (!nzchar(session_dir) || !dir.exists(session_dir)) {
    return(invisible(FALSE))
  }

  resolved <- normalizePath(session_dir, winslash = "/", mustWork = TRUE)
  if (!startsWith(basename(resolved), "geomx_shiny_") || !file.exists(file.path(resolved, ".gdsp_davis_session"))) {
    warning("Refusing to remove a directory that is not a GeomxFlow session workspace: ", resolved)
    return(invisible(FALSE))
  }

  unlink(resolved, recursive = TRUE, force = TRUE)
  invisible(!dir.exists(resolved))
}

example_dataset_catalog <- function() {
  app_root <- app_root_dir()
  example_dir <- file.path(app_root, "www", "example")
  mouse_brain_dir <- file.path(example_dir, "BrukerMouseBrain")
  gse337812_dir <- file.path(example_dir, "GSE337812")
  mouse_development_dir <- file.path(example_dir, "MouseDevelopmentE11")
  covid_lung_dir <- file.path(example_dir, "COVID19LungVoltRon")

  catalog <- list(
    bundled_mouse_brain = list(
      id = "bundled_mouse_brain",
      label = "Bruker Spatial Organ Atlas mouse brain (93 AOIs + OME-TIFF)",
      description = paste(
        "Public GeoMx Mouse Whole Transcriptome Atlas data with 93 AOIs and the matching",
        "mu_brain_004 OME-TIFF. The 4.1 GB image is cached locally or downloaded directly",
        "from the GeomxFlow server, without downloading and extracting the 13 GB source archive."
      ),
      accession = "Spatial Organ Atlas: Mouse Brain",
      source_url = "https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-brain/",
      source_link_text = "View the Bruker Spatial Organ Atlas mouse-brain dataset",
      example_dir = mouse_brain_dir,
      dcc_zip = file.path(mouse_brain_dir, "run2_DCC.zip"),
      pkc_file = file.path(mouse_brain_dir, "Mm_R_NGS_WTA_v1.0.zip"),
      annotation_file = file.path(mouse_brain_dir, "labworksheet.xlsx"),
      ome_direct_url_candidates = c(
        "https://www.gudalab-rtools.net/GeomxFlow/example/BrukerMouseBrain/mu_brain_004.ome.tiff"
      ),
      ome_url_candidates = c(
        "https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_brain_image_files.tar.gz"
      ),
      ome_archive_member = "image_files/mu_brain_004.ome.tiff",
      ome_dest_name = "mu_brain_004.ome.tiff",
      ome_expected_size = 4086179340,
      ome_expected_md5 = "a9ac5161c1ebad41bce38e711a868bf2",
      ome_download_note = paste(
        "GeomxFlow first looks for mu_brain_004.ome.tiff in www/example/BrukerMouseBrain.",
        "If it is missing, Load data downloads the 4.1 GB image from the",
        "Gudalab-Rtools server, checks its size and checksum, and then starts the analysis.",
        "The official 13 GB Bruker archive is the fallback source."
      ),
      defaults = list(
        pheno_sheet = "Sheet1",
        dcc_col = c("Sample_ID", "sample_id"),
        protocol_cols = c("aoi", "roi"),
        experiment_cols = c("panel"),
        slide_col = c("slide name", "slide_id"),
        group_col = c("segment", "group"),
        segment_col = c("segment", "AOI_label"),
        sankey_cols = c("slide name", "roi", "segment")
      ),
      analysis_defaults = list(
        norm_annotation_col = "Segment",
        batch_correction_col = "slide_id",
        batch_preserve_cols = c("group", "Segment"),
        de_heatmap_annotation_cols = c("Segment", "slide_id"),
        goi_violin_group_col = "Segment",
        goi_violin_facet_col = "None",
        goi_scatter_group_col = "group",
        goi_scatter_facet_col = "None"
      )
    ),
    gse337812 = list(
      id = "gse337812",
      label = "NCBI GEO GSE337812 (38 AOIs, mouse striatum)",
      description = "Public D1/D2-enriched dorsal-striatum GeoMx WTA data comparing control and chronic restraint stress.",
      accession = "GSE337812",
      source_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337812",
      source_link_text = "View GSE337812 at NCBI GEO",
      example_dir = gse337812_dir,
      dcc_zip = file.path(gse337812_dir, "GSE337812_DCC.zip"),
      pkc_file = file.path(gse337812_dir, "GSE337812_Mm_R_NGS_WTA_v1.0.pkc"),
      annotation_file = file.path(gse337812_dir, "GSE337812_annotation.xlsx"),
      ome_direct_url_candidates = character(),
      ome_url_candidates = character(),
      ome_dest_name = "",
      defaults = list(
        pheno_sheet = "phenodata",
        dcc_col = c("Sample_ID"),
        protocol_cols = c("aoi", "roi", "mouse_id"),
        experiment_cols = c("panel", "GEO_accession"),
        slide_col = c("slide_id"),
        group_col = c("group"),
        segment_col = c("segment"),
        sankey_cols = c("group", "segment", "mouse_id")
      ),
      analysis_defaults = list(
        norm_annotation_col = "group",
        batch_correction_col = "slide_id",
        batch_preserve_cols = c("group", "Segment"),
        de_heatmap_annotation_cols = c("group", "Segment", "slide_id"),
        goi_violin_group_col = "group",
        goi_violin_facet_col = "Segment",
        goi_scatter_group_col = "group",
        goi_scatter_facet_col = "Segment"
      )
    ),
    mouse_development_e11 = list(
      id = "mouse_development_e11",
      label = "Bruker Spatial Organ Atlas mouse development E11 (52 AOIs + OME-TIFF)",
      description = paste(
        "Public Mouse Whole Transcriptome Atlas data for the 52 AOIs on E11 slide",
        "mu_dev_E11_004. Its matching OME-TIFF is downloaded and verified before analysis."
      ),
      accession = "Spatial Organ Atlas: Mouse Development E11",
      source_url = "https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-development/",
      source_link_text = "View the Bruker Spatial Organ Atlas mouse-development dataset",
      example_dir = mouse_development_dir,
      dcc_zip = file.path(mouse_development_dir, "MouseDevelopmentE11_DCC.zip"),
      pkc_file = file.path(mouse_development_dir, "MouseDevelopmentE11_Mm_R_NGS_WTA_v1.0.zip"),
      annotation_file = file.path(mouse_development_dir, "MouseDevelopmentE11_annotation.xlsx"),
      ome_direct_url_candidates = c(
        "https://www.gudalab-rtools.net/GeomxFlow/example/MouseDevelopmentE11/mu_dev_E11_004.ome.tiff"
      ),
      ome_url_candidates = c(
        "https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_dev_E11_image_files.tar.gz"
      ),
      ome_archive_member = "mu_dev_E11_image_files/mu_dev_E11_004.ome.tiff",
      ome_dest_name = "mu_dev_E11_004.ome.tiff",
      ome_expected_size = 1041460915,
      ome_expected_md5 = "ec557b702bb3fe188137dd2c308cde3a",
      image_required_before_analysis = TRUE,
      ome_download_note = paste(
        "This exact-match example needs its image. GeomxFlow first looks for",
        "mu_dev_E11_004.ome.tiff in www/example/MouseDevelopmentE11. If it is missing,",
        "Load data downloads the 1.0 GB image from the Gudalab-Rtools",
        "server, checks it, and then starts the analysis. The official 1.8 GB archive is the",
        "fallback source."
      ),
      defaults = list(
        pheno_sheet = "phenodata",
        dcc_col = c("Sample_ID"),
        protocol_cols = c("aoi", "roi", "ROIID"),
        experiment_cols = c("panel", "Timepoint", "Tissue"),
        slide_col = c("slide name", "SlideName"),
        group_col = c("group", "Tissue_type"),
        segment_col = c("segment", "Tissue_annotation"),
        sankey_cols = c("group", "roi", "segment")
      ),
      analysis_defaults = list(
        norm_annotation_col = "segment",
        batch_correction_col = "slide name",
        batch_preserve_cols = c("group", "segment"),
        de_heatmap_annotation_cols = c("segment", "group", "slide name"),
        goi_violin_group_col = "segment",
        goi_violin_facet_col = "group",
        goi_scatter_group_col = "group",
        goi_scatter_facet_col = "segment"
      )
    ),
    covid19_lung_voltron = list(
      id = "covid19_lung_voltron",
      label = "VoltRon COVID-19 lung TMA (87 AOIs, 8 cases + OME-TIFF)",
      description = paste(
        "Human Whole Transcriptome Atlas GeoMx data used in the VoltRon ROI analysis tutorial:",
        "eight lung tissue-microarray cores (2 control, 3 acute and 3 prolonged COVID-19 cases)",
        "on one slide, with 87 named ROIs (airway, vessel, immune, fibrotic and other regions)",
        "and the matching 5.9 GB OME-TIFF. Case_ID and Condition come from the tutorial's",
        "section order; Core_ID records each core's position on the slide."
      ),
      accession = "GSE190732",
      source_url = "https://bioinformatics.mdc-berlin.de/VoltRon/roianalysis.html",
      source_link_text = "View the VoltRon ROI analysis tutorial (data source)",
      example_dir = covid_lung_dir,
      dcc_zip = file.path(covid_lung_dir, "COVID19Lung_DCC.zip"),
      pkc_file = file.path(covid_lung_dir, "COVID19Lung_Hs_R_NGS_WTA_v1.0.zip"),
      annotation_file = file.path(covid_lung_dir, "COVID19Lung_annotation.xlsx"),
      # The 5.9 GB image is too large for GitHub. A local installation downloads
      # it from the GeomxFlow server (same layout as the other examples); the
      # VoltRon tutorial server is the fallback source.
      ome_direct_url_candidates = c(
        "https://www.gudalab-rtools.net/GeomxFlow/example/COVID19LungVoltRon/Lu1A1B5umtrueexp.ome.tiff",
        "https://bimsbstatic.mdc-berlin.de/landthaler/VoltRon/ROIanalysis/GeoMx/Lu1A1B5umtrueexp.ome.tiff"
      ),
      ome_url_candidates = character(),
      ome_dest_name = "Lu1A1B5umtrueexp.ome.tiff",
      ome_expected_size = 5924899780,
      ome_expected_md5 = "80824a37830c96e8983c0fb7f20a77bb",
      ome_download_note = paste(
        "GeomxFlow first looks for Lu1A1B5umtrueexp.ome.tiff in www/example/COVID19LungVoltRon.",
        "If it is missing, Load data downloads the 5.9 GB image from the",
        "Gudalab-Rtools server (or the VoltRon tutorial server as a fallback), checks its size",
        "and checksum, and then starts the analysis."
      ),
      goi = c("COL1A1", "C1S", "COL3A1", "FN1", "IFI27", "CD68"),
      defaults = list(
        pheno_sheet = "Sheet1",
        dcc_col = c("Sample_ID"),
        protocol_cols = c("Aoi", "Roi"),
        experiment_cols = c("Panel"),
        slide_col = c("Slide_Name"),
        group_col = c("Condition"),
        segment_col = c("ROI_Type"),
        sankey_cols = c("Condition", "Core_ID", "ROI_Type")
      ),
      analysis_defaults = list(
        norm_annotation_col = "Segment",
        batch_correction_col = "slide_id",
        batch_preserve_cols = c("group", "Segment"),
        de_mode = "group_mixed",
        de_random_effect_col = "Case_ID",
        de_heatmap_annotation_cols = c("Segment", "group"),
        overlay_color_by = c("group", "Segment"),
        goi_violin_group_col = "Segment",
        goi_violin_facet_col = "group",
        goi_scatter_group_col = "group",
        goi_scatter_facet_col = "Segment",
        roi_section_col = "Case_ID",
        roi_x_col = "X",
        roi_y_col = "Y",
        roi_label_col = "Roi",
        roi_type_base = "vessel",
        roi_cpn_cutoff = 500,
        roi_feature_genes = c("COL1A1", "C1S"),
        roi_feature_sections = c("prolonged case 4", "prolonged case 5"),
        roi_subset_col = "Segment",
        roi_subset_values = c("fibrotic"),
        roi_contrast_col = "Case_ID",
        roi_contrast_a = "prolonged case 5",
        roi_contrast_b = "prolonged case 4",
        roi_contrast_genes = c("COL3A1", "COL1A2", "COL1A1", "FN1", "A2M", "HBB", "CD68", "CD163")
      )
    )
  )

  # Display order. Mouse development E11 is listed first and is the default
  # because it is the only bundled example that exercises every module: it ships
  # a matching OME-TIFF, and its group and segment annotations differ, so all
  # spatial overlay colourings are produced.
  preferred_order <- c("mouse_development_e11", "covid19_lung_voltron", "bundled_mouse_brain", "gse337812")
  catalog[c(
    intersect(preferred_order, names(catalog)),
    setdiff(names(catalog), preferred_order)
  )]
}

# Dataset selected on startup and used whenever a caller does not name one.
DEFAULT_EXAMPLE_DATASET_ID <- "mouse_development_e11"

# Differential analysis mode selected on startup. The mixed model on the segment
# column suits the typical GeoMx design, where several AOIs come from the same
# slide and the segment annotation carries the comparison of interest.
DEFAULT_DE_MODE <- "Segment_mixed"

example_dataset_choices <- function() {
  catalog <- example_dataset_catalog()
  stats::setNames(names(catalog), vapply(catalog, `[[`, character(1), "label"))
}

example_data_config <- function(dataset_id = DEFAULT_EXAMPLE_DATASET_ID) {
  catalog <- example_dataset_catalog()
  dataset_id <- as.character(dataset_id %||% DEFAULT_EXAMPLE_DATASET_ID)[1]
  if (!dataset_id %in% names(catalog)) {
    stop("Unknown example dataset: ", dataset_id, call. = FALSE)
  }
  catalog[[dataset_id]]
}

# Example OME-TIFF images are hosted on the Gudalab-Rtools server next to the
# app, one folder per example (the same layout as www/example):
#   https://www.gudalab-rtools.net/GeomxFlow/example/<example folder>/<image>
# This location is always tried first. Set the environment variable
# GDSP_DAVIS_EXAMPLE_BASE_URL to use a mirror with the same layout.
GDSP_EXAMPLE_BASE_URL <- "https://www.gudalab-rtools.net/GeomxFlow/example"

gdsp_example_base_url <- function() {
  base <- trimws(Sys.getenv("GDSP_DAVIS_EXAMPLE_BASE_URL", unset = ""))
  if (!nzchar(base)) {
    base <- GDSP_EXAMPLE_BASE_URL
  }
  sub("/+$", "", base)
}

gudalab_example_ome_url <- function(cfg) {
  dest_name <- as.character(cfg$ome_dest_name %||% "")[1]
  example_dir <- as.character(cfg$example_dir %||% "")[1]
  if (is.na(dest_name) || !nzchar(dest_name) || is.na(example_dir) || !nzchar(example_dir)) {
    return("")
  }
  paste(gdsp_example_base_url(), basename(example_dir), dest_name, sep = "/")
}

example_ome_download_sources <- function(cfg) {
  direct_urls <- unique(as.character(c(gudalab_example_ome_url(cfg), cfg$ome_direct_url_candidates %||% character())))
  direct_urls <- direct_urls[!is.na(direct_urls) & nzchar(direct_urls)]
  archive_urls <- unique(as.character(cfg$ome_url_candidates %||% character()))
  archive_urls <- archive_urls[!is.na(archive_urls) & nzchar(archive_urls)]

  direct_sources <- lapply(direct_urls, function(url) {
    list(url = url, archive_member = "", source_type = "direct")
  })
  archive_sources <- lapply(archive_urls, function(url) {
    list(
      url = url,
      archive_member = as.character(cfg$ome_archive_member %||% "")[1],
      source_type = "archive"
    )
  })

  c(direct_sources, archive_sources)
}

preferred_example_ome_url <- function(cfg) {
  sources <- example_ome_download_sources(cfg)
  if (length(sources) == 0) "" else sources[[1]]$url
}

default_example_plot_goi <- function(dataset_id = NULL) {
  if (!is.null(dataset_id) && length(dataset_id) > 0 && nzchar(as.character(dataset_id)[1])) {
    cfg <- tryCatch(example_data_config(dataset_id), error = function(e) NULL)
    genes <- as.character(cfg$goi %||% character())
    genes <- genes[!is.na(genes) & nzchar(genes)]
    if (length(genes) > 0) {
      return(genes)
    }
  }
  c("Sanbr", "Bbln", "Eola1")
}

format_file_size <- function(bytes) {
  bytes <- suppressWarnings(as.numeric(bytes)[1])
  if (!is.finite(bytes) || bytes < 0) {
    return("unknown size")
  }

  units <- c("B", "KB", "MB", "GB", "TB")
  idx <- 1L
  while (bytes >= 1024 && idx < length(units)) {
    bytes <- bytes / 1024
    idx <- idx + 1L
  }

  if (idx == 1L) {
    sprintf("%d %s", round(bytes), units[idx])
  } else {
    sprintf("%.1f %s", bytes, units[idx])
  }
}

example_ome_integrity_path <- function(ome_path) {
  ome_path <- as.character(ome_path %||% character())
  ome_path <- ome_path[nzchar(ome_path)]
  if (length(ome_path) == 0) {
    return("")
  }

  paste0(ome_path[1], ".integrity.rds")
}

read_example_ome_integrity <- function(ome_path) {
  integrity_path <- example_ome_integrity_path(ome_path)
  if (!nzchar(integrity_path) || !file.exists(integrity_path)) {
    return(NULL)
  }

  tryCatch(readRDS(integrity_path), error = function(e) NULL)
}

write_example_ome_integrity <- function(
  ome_path,
  url = NULL,
  remote_size = NA_real_,
  status_callback = NULL,
  expected_md5 = NULL,
  expected_size = NA_real_
) {
  ome_path <- as.character(ome_path %||% character())
  ome_path <- ome_path[nzchar(ome_path) & file.exists(ome_path)]
  if (length(ome_path) == 0) {
    return(NULL)
  }
  ome_path <- ome_path[1]

  finfo <- tryCatch(file.info(ome_path), error = function(e) NULL)
  file_size <- if (!is.null(finfo) && nrow(finfo) > 0) suppressWarnings(as.numeric(finfo$size[[1]])) else NA_real_
  if (!is.finite(file_size) || file_size <= 0) {
    return(NULL)
  }

  expected_size_value <- suppressWarnings(as.numeric(expected_size)[1])
  if (is.finite(expected_size_value) && expected_size_value > 0 &&
      !isTRUE(all.equal(file_size, expected_size_value))) {
    stop(
      "The example OME-TIFF has an unexpected size (", format_file_size(file_size),
      "; expected ", format_file_size(expected_size_value), ").",
      call. = FALSE
    )
  }

  if (is.function(status_callback)) {
    status_callback("Calculating example OME-TIFF md5sum")
  }

  md5_value <- tryCatch(unname(tools::md5sum(ome_path)[1]), error = function(e) NA_character_)
  if (!is.character(md5_value) || length(md5_value) != 1L || is.na(md5_value) || !nzchar(md5_value)) {
    return(NULL)
  }
  md5_value <- tolower(md5_value)

  expected_md5_value <- tolower(as.character(expected_md5 %||% NA_character_)[1])
  if (!is.na(expected_md5_value) && nzchar(expected_md5_value) &&
      !identical(md5_value, expected_md5_value)) {
    stop(
      "The example OME-TIFF checksum did not match the published image.",
      call. = FALSE
    )
  }

  url_value <- as.character(url %||% NA_character_)[1]
  if (is.na(url_value) || !nzchar(url_value)) {
    url_value <- NA_character_
  }

  remote_size_value <- suppressWarnings(as.numeric(remote_size)[1])
  if (!is.finite(remote_size_value) || remote_size_value <= 0) {
    remote_size_value <- file_size
  }

  integrity_record <- list(
    path = normalizePath(ome_path, winslash = "/", mustWork = FALSE),
    md5 = md5_value,
    size = file_size,
    remote_size = remote_size_value,
    url = url_value,
    recorded_at = format(Sys.time(), "%Y-%m-%d %H:%M:%OS6")
  )

  integrity_path <- example_ome_integrity_path(ome_path)
  tryCatch(saveRDS(integrity_record, integrity_path), error = function(e) NULL)
  integrity_record
}

ensure_example_ome_integrity <- function(
  ome_path,
  url = NULL,
  remote_size = NA_real_,
  status_callback = NULL,
  expected_md5 = NULL,
  expected_size = NA_real_
) {
  ome_path <- as.character(ome_path %||% character())
  ome_path <- ome_path[nzchar(ome_path) & file.exists(ome_path)]
  if (length(ome_path) == 0) {
    return(NULL)
  }
  ome_path <- ome_path[1]

  finfo <- tryCatch(file.info(ome_path), error = function(e) NULL)
  file_size <- if (!is.null(finfo) && nrow(finfo) > 0) suppressWarnings(as.numeric(finfo$size[[1]])) else NA_real_
  if (!is.finite(file_size) || file_size <= 0) {
    return(NULL)
  }

  expected_size_value <- suppressWarnings(as.numeric(expected_size)[1])
  if (is.finite(expected_size_value) && expected_size_value > 0 &&
      !isTRUE(all.equal(file_size, expected_size_value))) {
    stop(
      "The cached example OME-TIFF has an unexpected size (", format_file_size(file_size),
      "; expected ", format_file_size(expected_size_value), ").",
      call. = FALSE
    )
  }

  integrity_record <- read_example_ome_integrity(ome_path)
  recorded_size <- suppressWarnings(as.numeric((integrity_record %||% list())$size %||% NA_real_))
  recorded_md5 <- tolower(as.character((integrity_record %||% list())$md5 %||% NA_character_)[1])
  recorded_path <- as.character((integrity_record %||% list())$path %||% NA_character_)[1]
  expected_md5_value <- tolower(as.character(expected_md5 %||% NA_character_)[1])

  record_matches_file <- is.finite(recorded_size) &&
    isTRUE(all.equal(recorded_size, file_size)) &&
    is.character(recorded_md5) &&
    length(recorded_md5) == 1L &&
    !is.na(recorded_md5) &&
    grepl("^[[:xdigit:]]{32}$", recorded_md5)
  record_matches_expected <- is.na(expected_md5_value) ||
    !nzchar(expected_md5_value) ||
    identical(recorded_md5, expected_md5_value)

  if (isTRUE(record_matches_file) && isTRUE(record_matches_expected)) {
    current_path <- normalizePath(ome_path, winslash = "/", mustWork = FALSE)
    record_changed <- !is.character(recorded_path) ||
      length(recorded_path) != 1L ||
      is.na(recorded_path) ||
      !identical(normalizePath(recorded_path, winslash = "/", mustWork = FALSE), current_path)
    integrity_record$path <- current_path

    url_value <- as.character(url %||% NA_character_)[1]
    if (!is.na(url_value) && nzchar(url_value) && !identical(integrity_record$url %||% NA_character_, url_value)) {
      integrity_record$url <- url_value
      record_changed <- TRUE
    }

    remote_size_value <- suppressWarnings(as.numeric(remote_size)[1])
    if (is.finite(remote_size_value) && remote_size_value > 0 &&
        !isTRUE(all.equal(suppressWarnings(as.numeric(integrity_record$remote_size %||% NA_real_)), remote_size_value))) {
      integrity_record$remote_size <- remote_size_value
      record_changed <- TRUE
    }

    if (isTRUE(record_changed)) {
      integrity_record$recorded_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%OS6")
      tryCatch(saveRDS(integrity_record, example_ome_integrity_path(ome_path)), error = function(e) NULL)
    }
    return(integrity_record)
  }

  write_example_ome_integrity(
    ome_path = ome_path,
    url = url,
    remote_size = remote_size,
    status_callback = status_callback,
    expected_md5 = expected_md5,
    expected_size = expected_size
  )
}

find_example_ome_paths <- function(example_dir) {
  if (!dir.exists(example_dir)) {
    return(character())
  }

  ome_files <- list.files(
    example_dir,
    pattern = "\\.(ome\\.tiff|ome\\.tif|tiff|tif)$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  unique(ome_files[file.exists(ome_files)])
}

current_example_ome_path <- function(dataset_id = DEFAULT_EXAMPLE_DATASET_ID) {
  cfg <- example_data_config(dataset_id)
  if (!nzchar(cfg$ome_dest_name %||% "")) {
    return(character())
  }
  preferred_path <- file.path(cfg$example_dir, cfg$ome_dest_name)
  if (file.exists(preferred_path) && isTRUE(file.info(preferred_path)$size > 0)) {
    return(preferred_path)
  }

  ome_paths <- find_example_ome_paths(cfg$example_dir)
  preferred_hit <- ome_paths[tolower(basename(ome_paths)) == tolower(cfg$ome_dest_name)]
  if (length(preferred_hit) > 0) {
    return(preferred_hit[1])
  }

  character()
}

remote_content_length <- function(url) {
  if (!requireNamespace("curl", quietly = TRUE)) {
    return(NA_real_)
  }

  handle <- curl::new_handle(nobody = TRUE, followlocation = TRUE)
  headers_raw <- tryCatch({
    res <- curl::curl_fetch_memory(url, handle = handle)
    # a missing file (HTTP 404) has no image size to report
    if (isTRUE(res$status_code >= 400)) raw() else curl::handle_data(handle)$headers
  }, error = function(e) raw())

  headers <- tryCatch(curl::parse_headers_list(headers_raw), error = function(e) list())
  value <- headers[["content-length"]] %||% headers[["Content-Length"]] %||% NA_character_
  size <- suppressWarnings(as.numeric(value))
  if (!is.finite(size) || size <= 0) {
    NA_real_
  } else {
    size
  }
}

download_example_ome_file <- function(
  url,
  dest_path,
  progress_callback = NULL,
  status_callback = NULL,
  record_integrity = TRUE
) {
  temp_dest <- paste0(dest_path, ".part")
  if (file.exists(temp_dest)) {
    unlink(temp_dest, force = TRUE)
  }
  on.exit({
    if (file.exists(temp_dest)) {
      unlink(temp_dest, force = TRUE)
    }
  }, add = TRUE)

  total_bytes <- tryCatch(remote_content_length(url), error = function(e) NA_real_)
  if (is.function(status_callback)) {
    status_callback(
      if (is.finite(total_bytes) && total_bytes > 0) {
        paste0("Downloading example OME-TIFF (", format_file_size(total_bytes), ")")
      } else {
        "Downloading example OME-TIFF"
      }
    )
  }

  if (requireNamespace("curl", quietly = TRUE)) {
    out_con <- file(temp_dest, open = "wb")
    on.exit({
      try(close(out_con), silent = TRUE)
    }, add = TRUE)

    downloaded_bytes <- 0
    if (is.function(progress_callback)) {
      progress_callback(0, 0, total_bytes)
    }

    curl::curl_fetch_stream(
      url = url,
      fun = function(chunk) {
        writeBin(chunk, out_con)
        downloaded_bytes <<- downloaded_bytes + length(chunk)
        if (is.function(progress_callback)) {
          fraction <- if (is.finite(total_bytes) && total_bytes > 0) {
            min(downloaded_bytes / total_bytes, 0.999)
          } else {
            NA_real_
          }
          progress_callback(fraction, downloaded_bytes, total_bytes)
        }
      },
      handle = curl::new_handle(followlocation = TRUE, failonerror = TRUE)
    )

    try(close(out_con), silent = TRUE)
  } else {
    utils::download.file(url = url, destfile = temp_dest, mode = "wb", quiet = FALSE)
    downloaded_bytes <- if (file.exists(temp_dest)) file.info(temp_dest)$size else NA_real_
    if (is.function(progress_callback)) {
      progress_callback(1, downloaded_bytes, if (is.finite(total_bytes)) total_bytes else downloaded_bytes)
    }
  }

  if (!file.exists(temp_dest) || !isTRUE(file.info(temp_dest)$size > 0)) {
    return(FALSE)
  }

  if (file.exists(dest_path)) {
    unlink(dest_path, force = TRUE)
  }
  ok_rename <- file.rename(temp_dest, dest_path)
  if (is.function(progress_callback) && isTRUE(ok_rename)) {
    final_size <- if (file.exists(dest_path)) file.info(dest_path)$size else total_bytes
    progress_callback(1, final_size, if (is.finite(total_bytes)) total_bytes else final_size)
  }

  if (isTRUE(ok_rename) && isTRUE(record_integrity)) {
    ensure_example_ome_integrity(
      ome_path = dest_path,
      url = url,
      remote_size = total_bytes,
      status_callback = status_callback
    )
  }

  isTRUE(ok_rename) && file.exists(dest_path) && isTRUE(file.info(dest_path)$size > 0)
}

download_example_ome_archive_file <- function(
  url,
  archive_member,
  dest_path,
  progress_callback = NULL,
  status_callback = NULL
) {
  archive_member <- gsub("\\\\", "/", as.character(archive_member %||% "")[1])
  member_parts <- strsplit(archive_member, "/", fixed = TRUE)[[1]]
  if (!nzchar(archive_member) || startsWith(archive_member, "/") ||
      grepl("^[A-Za-z]:", archive_member) || any(member_parts %in% c("", ".."))) {
    stop("The configured OME-TIFF archive member is unsafe: ", archive_member, call. = FALSE)
  }

  archive_path <- paste0(dest_path, ".source.tar.gz")
  extract_dir <- paste0(dest_path, ".extract")
  cleanup_paths <- function() {
    if (file.exists(archive_path)) {
      unlink(archive_path, force = TRUE)
    }
    if (dir.exists(extract_dir)) {
      unlink(extract_dir, recursive = TRUE, force = TRUE)
    }
  }
  cleanup_paths()
  on.exit(cleanup_paths(), add = TRUE)

  if (is.function(status_callback)) {
    status_callback("Downloading the official Spatial Organ Atlas image archive")
  }
  downloaded <- download_example_ome_file(
    url = url,
    dest_path = archive_path,
    progress_callback = progress_callback,
    status_callback = status_callback,
    record_integrity = FALSE
  )
  if (!isTRUE(downloaded)) {
    return(FALSE)
  }

  if (is.function(status_callback)) {
    status_callback(paste0("Validating and extracting ", basename(archive_member)))
  }
  archive_listing <- tryCatch(
    utils::untar(archive_path, list = TRUE),
    error = function(e) stop("The downloaded example image archive could not be inspected: ", conditionMessage(e), call. = FALSE)
  )
  normalized_listing <- sub("^\\./", "", gsub("\\\\", "/", archive_listing))
  member_index <- match(archive_member, normalized_listing)
  if (is.na(member_index)) {
    stop("The official archive does not contain ", archive_member, ".", call. = FALSE)
  }
  archive_entry <- archive_listing[[member_index]]

  if (!dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE) && !dir.exists(extract_dir)) {
    stop("Could not create a temporary directory for the example OME-TIFF.", call. = FALSE)
  }
  tryCatch(
    utils::untar(archive_path, files = archive_entry, exdir = extract_dir),
    error = function(e) stop("The example OME-TIFF could not be extracted: ", conditionMessage(e), call. = FALSE)
  )

  extracted_path <- file.path(extract_dir, sub("^\\./", "", archive_entry))
  if (!file.exists(extracted_path) || !isTRUE(file.info(extracted_path)$size > 0)) {
    stop("The extracted example OME-TIFF is missing or empty.", call. = FALSE)
  }
  if (nzchar(Sys.readlink(extracted_path))) {
    stop("The extracted example OME-TIFF must be a regular file, not a symbolic link.", call. = FALSE)
  }

  if (file.exists(dest_path)) {
    unlink(dest_path, force = TRUE)
  }
  moved <- file.rename(extracted_path, dest_path)
  isTRUE(moved) && file.exists(dest_path) && isTRUE(file.info(dest_path)$size > 0)
}

# Example OME-TIFF of the selected example dataset:
#   1. the copy in www/example/<example folder> is used when it is there and
#      passes its size / checksum check;
#   2. otherwise (missing, incomplete or damaged) the image is downloaded,
#      from the Gudalab-Rtools server first (gudalab_example_ome_url()) and
#      then from the other configured sources, checked, and saved in that
#      folder so later runs use it directly.
# The returned path carries attr(, "ome_source"): "local" or the download URL.
ensure_example_ome_paths <- function(progress_callback = NULL, status_callback = NULL, dataset_id = DEFAULT_EXAMPLE_DATASET_ID) {
  cfg <- example_data_config(dataset_id)
  download_sources <- example_ome_download_sources(cfg)
  if (!nzchar(cfg$ome_dest_name %||% "") || length(download_sources) == 0) {
    return(character())
  }
  preferred_url <- preferred_example_ome_url(cfg)
  report <- function(text) {
    if (is.function(status_callback)) {
      status_callback(text)
    }
    invisible(NULL)
  }

  local_problem <- ""
  existing_path <- current_example_ome_path(dataset_id)
  if (length(existing_path) > 0) {
    report(paste0("Checking the example OME-TIFF in www/example/", basename(cfg$example_dir), ": ", basename(existing_path[1])))
    local_ok <- tryCatch({
      ensure_example_ome_integrity(
        ome_path = existing_path[1],
        url = preferred_url,
        remote_size = cfg$ome_expected_size %||% NA_real_,
        status_callback = status_callback,
        expected_md5 = cfg$ome_expected_md5 %||% NULL,
        expected_size = cfg$ome_expected_size %||% NA_real_
      )
      TRUE
    }, error = function(e) {
      local_problem <<- conditionMessage(e)
      FALSE
    })
    if (isTRUE(local_ok)) {
      out <- existing_path[1]
      attr(out, "ome_source") <- "local"
      return(out)
    }
    report(paste0("The local example OME-TIFF is incomplete or damaged, so a fresh copy is downloaded. (", local_problem, ")"))
    stale_record <- example_ome_integrity_path(existing_path[1])
    if (nzchar(stale_record) && file.exists(stale_record)) {
      unlink(stale_record, force = TRUE)
    }
  }

  ensure_dir(cfg$example_dir)
  dest_path <- file.path(cfg$example_dir, cfg$ome_dest_name)
  old_timeout <- getOption("timeout")
  options(timeout = max(60L * 60L, as.integer(old_timeout %||% 60L)))
  on.exit(options(timeout = old_timeout), add = TRUE)
  download_errors <- character()

  for (download_source in download_sources) {
    url <- download_source$url
    ok <- tryCatch({
      if (nzchar(download_source$archive_member %||% "")) {
        download_example_ome_archive_file(
          url = url,
          archive_member = download_source$archive_member,
          dest_path = dest_path,
          progress_callback = progress_callback,
          status_callback = status_callback
        )
      } else {
        report(paste0("Downloading the example OME-TIFF from ", url))
        download_example_ome_file(
          url = url,
          dest_path = dest_path,
          progress_callback = progress_callback,
          status_callback = status_callback
        )
      }
    }, error = function(e) {
      download_errors <<- c(download_errors, paste0(url, " -> ", conditionMessage(e)))
      FALSE
    }, warning = function(w) {
      download_errors <<- c(download_errors, paste0(url, " -> ", conditionMessage(w)))
      FALSE
    })

    if (isTRUE(ok)) {
      integrity_ok <- tryCatch({
        record <- ensure_example_ome_integrity(
          ome_path = dest_path,
          url = url,
          remote_size = cfg$ome_expected_size %||% NA_real_,
          status_callback = status_callback,
          expected_md5 = cfg$ome_expected_md5 %||% NULL,
          expected_size = cfg$ome_expected_size %||% NA_real_
        )
        !is.null(record)
      }, error = function(e) {
        download_errors <<- c(download_errors, paste0(url, " -> ", conditionMessage(e)))
        FALSE
      })
      if (isTRUE(integrity_ok)) {
        out <- dest_path
        attr(out, "ome_source") <- url
        return(out)
      }
      if (file.exists(dest_path)) {
        unlink(dest_path, force = TRUE)
      }
      integrity_path <- example_ome_integrity_path(dest_path)
      if (nzchar(integrity_path) && file.exists(integrity_path)) {
        unlink(integrity_path, force = TRUE)
      }
    }
    if (length(download_errors) > 0) {
      report(paste0("Download from ", url, " failed; trying the next source."))
    }
  }

  stop(
    "The example OME-TIFF was not found in ", cfg$example_dir,
    if (nzchar(local_problem)) paste0(" (the local copy failed its check: ", local_problem, ")") else "",
    " and could not be downloaded. Tried: ",
    paste(vapply(download_sources, `[[`, character(1), "url"), collapse = ", "),
    if (length(download_errors) > 0) paste0(". Errors: ", paste(download_errors, collapse = " | ")) else "",
    call. = FALSE
  )
}

prepare_example_ome_before_startup <- function() {
  cfg <- example_data_config()
  dest_path <- file.path(cfg$example_dir, cfg$ome_dest_name)

  if (file.exists(dest_path) && isTRUE(file.info(dest_path)$size > 0)) {
    message("Example OME-TIFF found at ", dest_path)
    return(invisible(ensure_example_ome_paths(dataset_id = DEFAULT_EXAMPLE_DATASET_ID)))
  }

  message(
    "Example OME-TIFF was not found in ", cfg$example_dir,
    ". Downloading ", preferred_example_ome_url(cfg), " before application startup."
  )
  invisible(ensure_example_ome_paths(dataset_id = DEFAULT_EXAMPLE_DATASET_ID))
}

archive_limit_value <- function(name, default, minimum = 1) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, unset = as.character(default))))
  if (!is.finite(value) || value < minimum) default else value
}

validate_zip_archive <- function(zip_path, expected_extensions, label = "ZIP archive") {
  listing <- tryCatch(
    utils::unzip(zip_path, list = TRUE),
    error = function(e) stop(label, " could not be inspected: ", conditionMessage(e), call. = FALSE)
  )
  if (!is.data.frame(listing) || nrow(listing) == 0 || !("Name" %in% colnames(listing))) {
    stop(label, " is empty or is not a readable ZIP archive.", call. = FALSE)
  }

  member_names <- gsub("\\\\", "/", as.character(listing$Name))
  path_parts <- strsplit(member_names, "/", fixed = TRUE)
  unsafe <- startsWith(member_names, "/") |
    grepl("^[A-Za-z]:", member_names) |
    vapply(path_parts, function(parts) any(parts == ".."), logical(1))
  if (any(unsafe)) {
    stop(label, " contains an unsafe absolute or parent-directory path: ", member_names[which(unsafe)[1]], call. = FALSE)
  }

  is_dir <- endsWith(member_names, "/")
  is_ignored <- grepl("(^|/)__MACOSX(/|$)", member_names) | basename(member_names) == ".DS_Store"
  regular <- !is_dir & !is_ignored
  extensions <- tolower(tools::file_ext(member_names[regular]))
  expected_extensions <- tolower(sub("^\\.", "", expected_extensions))
  if (any(!extensions %in% expected_extensions)) {
    bad <- member_names[regular][which(!extensions %in% expected_extensions)[1]]
    stop(label, " contains an unexpected file type: ", bad, call. = FALSE)
  }

  max_files <- archive_limit_value("GDSP_DAVIS_MAX_ARCHIVE_FILES", 20000, minimum = 1)
  if (sum(regular) > max_files) {
    stop(label, " contains ", sum(regular), " files; the configured limit is ", max_files, ".", call. = FALSE)
  }

  expanded_limit_gb <- archive_limit_value("GDSP_DAVIS_MAX_EXPANDED_GB", 20, minimum = 0.1)
  expanded_bytes <- if ("Length" %in% colnames(listing)) sum(as.numeric(listing$Length[regular]), na.rm = TRUE) else NA_real_
  if (is.finite(expanded_bytes) && expanded_bytes > expanded_limit_gb * 1024^3) {
    stop(
      label, " expands to ", format_file_size(expanded_bytes),
      ", above the configured ", expanded_limit_gb, " GB limit.",
      call. = FALSE
    )
  }

  listing
}

safe_unzip_archive <- function(zip_path, exdir, expected_extensions, label = "ZIP archive") {
  validate_zip_archive(zip_path, expected_extensions = expected_extensions, label = label)
  ensure_dir(exdir)
  extracted <- utils::unzip(zip_path, exdir = exdir)
  if (length(extracted) == 0) {
    stop(label, " did not extract any files.", call. = FALSE)
  }
  invisible(extracted)
}

copy_file_or_stop <- function(from, to, label = basename(from)) {
  ok <- isTRUE(file.copy(from, to, overwrite = TRUE))
  if (!ok || !file.exists(to)) {
    stop("Could not stage ", label, ".", call. = FALSE)
  }
  to
}

stage_uploaded_files <- function(dcc_zip, pkc_file, annotation_file, ome_files = NULL, session_dir) {
  load_stage_packages("setup")

  if (is.null(dcc_zip) || is.null(pkc_file) || is.null(annotation_file)) {
    stop("Please upload the DCC zip, PKC file, and annotation Excel workbook.", call. = FALSE)
  }

  dcc_dir <- ensure_dir(file.path(session_dir, "dccs"))
  pkc_dir <- ensure_dir(file.path(session_dir, "pkcs"))
  annotation_dir <- ensure_dir(file.path(session_dir, "annotation"))
  ome_dir <- ensure_dir(file.path(session_dir, "ometiff"))

  safe_unzip_archive(dcc_zip$datapath, dcc_dir, expected_extensions = "dcc", label = "Uploaded DCC ZIP")

  pkc_ext <- tolower(tools::file_ext(pkc_file$name))
  pkc_dest <- file.path(pkc_dir, basename(pkc_file$name))
  copy_file_or_stop(pkc_file$datapath, pkc_dest, label = "uploaded PKC input")

  if (identical(pkc_ext, "zip")) {
    safe_unzip_archive(pkc_dest, pkc_dir, expected_extensions = "pkc", label = "Uploaded PKC ZIP")
  }

  annotation_path <- file.path(annotation_dir, basename(annotation_file$name))
  copy_file_or_stop(annotation_file$datapath, annotation_path, label = "uploaded annotation workbook")

  ome_paths <- character()
  if (!is.null(ome_files) && nrow(ome_files) > 0) {
    ome_names <- make.unique(basename(ome_files$name), sep = "__dup")
    ome_paths <- vapply(seq_len(nrow(ome_files)), function(i) {
      dest <- file.path(ome_dir, ome_names[i])
      copy_file_or_stop(ome_files$datapath[i], dest, label = paste0("uploaded OME-TIFF ", ome_names[i]))
    }, character(1))
  }

  dcc_files <- list.files(dcc_dir, pattern = "\\.dcc$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  pkc_files <- list.files(pkc_dir, pattern = "\\.pkc$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

  if (length(dcc_files) == 0) {
    stop("No .dcc files were found after extracting the uploaded DCC zip.", call. = FALSE)
  }

  if (length(pkc_files) == 0) {
    stop("No .pkc files were found in the uploaded PKC input.", call. = FALSE)
  }

  list(
    session_dir = session_dir,
    dcc_dir = dcc_dir,
    pkc_dir = pkc_dir,
    annotation_dir = annotation_dir,
    ome_dir = ome_dir,
    dcc_files = dcc_files,
    pkc_files = pkc_files,
    annotation_path = annotation_path,
    ome_paths = ome_paths
  )
}

stage_example_files <- function(session_dir, include_ome = TRUE, ome_source_paths = NULL, dataset_id = DEFAULT_EXAMPLE_DATASET_ID) {
  load_stage_packages("setup")

  cfg <- example_data_config(dataset_id)
  required_files <- c(cfg$dcc_zip, cfg$pkc_file, cfg$annotation_file)
  missing_files <- required_files[!file.exists(required_files)]
  if (length(missing_files) > 0) {
    stop(
      "The example dataset is incomplete. Missing file(s): ",
      paste(basename(missing_files), collapse = ", "),
      call. = FALSE
    )
  }

  dcc_dir <- ensure_dir(file.path(session_dir, "dccs"))
  pkc_dir <- ensure_dir(file.path(session_dir, "pkcs"))
  annotation_dir <- ensure_dir(file.path(session_dir, "annotation"))
  ome_dir <- ensure_dir(file.path(session_dir, "ometiff"))

  safe_unzip_archive(cfg$dcc_zip, dcc_dir, expected_extensions = "dcc", label = "Example DCC ZIP")

  pkc_dest <- file.path(pkc_dir, basename(cfg$pkc_file))
  copy_file_or_stop(cfg$pkc_file, pkc_dest, label = "example PKC input")
  if (identical(tolower(tools::file_ext(cfg$pkc_file)), "zip")) {
    safe_unzip_archive(pkc_dest, pkc_dir, expected_extensions = "pkc", label = "Example PKC ZIP")
  }

  annotation_path <- file.path(annotation_dir, basename(cfg$annotation_file))
  copy_file_or_stop(cfg$annotation_file, annotation_path, label = "example annotation workbook")

  ome_paths <- character()
  if (isTRUE(include_ome)) {
    example_ome_paths <- ome_source_paths %||% ensure_example_ome_paths(dataset_id = dataset_id)
    example_ome_paths <- as.character(example_ome_paths)
    example_ome_paths <- example_ome_paths[nzchar(example_ome_paths) & file.exists(example_ome_paths)]
    # The bundled OME-TIFF can be several GB. Keep a read-only reference to it
    # instead of duplicating it into every Shiny session workspace.
    ome_paths <- normalizePath(example_ome_paths, winslash = "/", mustWork = TRUE)
  }

  dcc_files <- list.files(dcc_dir, pattern = "\\.dcc$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  pkc_files <- list.files(pkc_dir, pattern = "\\.pkc$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)

  if (length(dcc_files) == 0) {
    stop("No .dcc files were found after extracting the example DCC zip.", call. = FALSE)
  }

  if (length(pkc_files) == 0) {
    stop("No .pkc files were found in the example PKC input.", call. = FALSE)
  }

  list(
    session_dir = session_dir,
    dcc_dir = dcc_dir,
    pkc_dir = pkc_dir,
    annotation_dir = annotation_dir,
    ome_dir = ome_dir,
    dcc_files = dcc_files,
    pkc_files = pkc_files,
    annotation_path = annotation_path,
    ome_paths = ome_paths,
    example_dataset_id = cfg$id,
    example_accession = cfg$accession %||% NA_character_
  )
}

get_excel_sheets <- function(annotation_path) {
  load_stage_packages("setup")
  readxl::excel_sheets(annotation_path)
}

resolve_sheet_name <- function(annotation_path, sheet = NULL) {
  sheets <- get_excel_sheets(annotation_path)
  if (length(sheets) == 0) {
    stop("No sheets were found in the annotation workbook.", call. = FALSE)
  }

  if (!is.null(sheet) && nzchar(sheet) && sheet %in% sheets) {
    return(sheet)
  }

  if ("Sheet1" %in% sheets) {
    return("Sheet1")
  }

  sheets[1]
}

read_annotation_sheet <- function(annotation_path, sheet = NULL, n_max = Inf) {
  load_stage_packages("setup")
  sheet <- resolve_sheet_name(annotation_path, sheet)

  out <- if (is.infinite(n_max)) {
    readxl::read_excel(path = annotation_path, sheet = sheet)
  } else {
    readxl::read_excel(path = annotation_path, sheet = sheet, n_max = n_max)
  }

  out <- as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
  names(out) <- make.unique(as.character(names(out)), sep = "_")
  out
}

default_selected <- function(choices, preferred, multiple = FALSE) {
  choices <- as.character(choices %||% character())
  preferred <- as.character(preferred %||% character())
  choice_keys <- canon(choices)
  hit_indices <- unlist(lapply(preferred, function(value) {
    exact <- which(choices == value)
    if (length(exact) > 0) {
      return(exact[1])
    }
    canonical <- which(choice_keys == canon(value))
    if (length(canonical) > 0) canonical[1] else integer()
  }), use.names = FALSE)
  hit <- unique(choices[hit_indices])

  if (multiple) {
    if (length(hit) > 0) {
      hit
    } else {
      head(choices, min(3, length(choices)))
    }
  } else {
    if (length(hit) > 0) {
      hit[1]
    } else if (length(choices) > 0) {
      choices[1]
    } else {
      character()
    }
  }
}

default_annotation_sheet <- function(sheets, preferred = NULL, current = NULL) {
  sheets <- as.character(sheets %||% character())
  if (length(sheets) == 0) {
    return(character())
  }
  default_selected(
    choices = sheets,
    preferred = c(preferred %||% character(), current %||% character(), "Sheet1"),
    multiple = FALSE
  )
}

annotation_column_selections <- function(columns, defaults = list()) {
  columns <- as.character(columns %||% character())
  defaults <- defaults %||% list()
  list(
    pheno_dcc_col = default_selected(columns, defaults$dcc_col %||% c("sample_id", "Sample_ID", "SampleID"), multiple = FALSE),
    protocol_cols = default_selected(columns, defaults$protocol_cols %||% c("aoi", "roi"), multiple = TRUE),
    experiment_cols = default_selected(columns, defaults$experiment_cols %||% "Panel", multiple = TRUE),
    analysis_slide_col = default_selected(
      columns,
      defaults$slide_col %||% c("slide_id", "slide name", "Slide_Name", "SlideName", "slide"),
      multiple = FALSE
    ),
    analysis_group_col = default_selected(
      columns,
      defaults$group_col %||% c("group", "Condition", "condition", "Group"),
      multiple = FALSE
    ),
    analysis_segment_col = default_selected(
      columns,
      defaults$segment_col %||% c("Segment", "segment", "ROI_Type", "ROI.type", "AOI_label", "SegmentLabel"),
      multiple = FALSE
    ),
    sankey_cols = {
      if (!is.null(defaults$sankey_cols)) {
        default_selected(columns, defaults$sankey_cols, multiple = TRUE)
      } else {
        roi_style <- c("Condition", "Core_ID", "ROI_Type")
        if (sum(canon(roi_style) %in% canon(columns)) >= 2) {
          default_selected(columns, roi_style, multiple = TRUE)
        } else {
          default_selected(columns, c("slide_id", "group", "Segment"), multiple = TRUE)
        }
      }
    }
  )
}

make_plot_entry <- function(draw, width = 8, height = 6, label = NULL, source_file = NULL, source_ext = NULL, is_frozen_raster = FALSE) {
  list(
    draw = draw,
    width = width,
    height = height,
    label = label %||% "",
    source_file = source_file,
    source_ext = source_ext,
    is_frozen_raster = isTRUE(is_frozen_raster)
  )
}

draw_raster_file <- function(path, newpage = TRUE) {
  if (is.null(path) || !file.exists(path)) {
    stop("The saved raster image could not be found.", call. = FALSE)
  }

  img <- png::readPNG(path)
  if (isTRUE(newpage)) {
    grid::grid.newpage()
  }
  grid::grid.raster(img, x = 0.5, y = 0.5, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"), interpolate = FALSE)
  invisible(path)
}

make_frozen_plot_entry <- function(draw, width = 8, height = 6, res = 150, label = NULL) {
  tmp_png <- tempfile(pattern = "geomx_plot_", fileext = ".png")
  grDevices::png(filename = tmp_png, width = width, height = height, units = "in", res = res, bg = "white")
  on.exit({
    try(grDevices::dev.off(), silent = TRUE)
  }, add = TRUE)
  draw()

  if (!file.exists(tmp_png) || isTRUE(file.info(tmp_png)$size <= 0)) {
    return(make_plot_entry(draw = draw, width = width, height = height, label = label))
  }

  make_plot_entry(
    draw = function() {
      draw_raster_file(tmp_png, newpage = TRUE)
      invisible(NULL)
    },
    width = width,
    height = height,
    label = label,
    source_file = tmp_png,
    source_ext = ".png",
    is_frozen_raster = TRUE
  )
}

zip_results_bundle <- function(zipfile, files) {
  files <- as.character(files %||% character())
  files <- files[!is.na(files) & nzchar(files)]
  if (length(files) == 0) {
    stop("No results are available to bundle.", call. = FALSE)
  }

  files <- unique(files)
  zipfile <- normalizePath(zipfile, winslash = "/", mustWork = FALSE)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)

  root_dir <- normalizePath(old_wd, winslash = "/", mustWork = TRUE)
  setwd(root_dir)

  zip_bin <- Sys.which("zip")
  if (nzchar(zip_bin) && file.exists(zip_bin)) {
    # quoted: folder names follow the menu labels and contain spaces
    cmd <- c("-r9X", shQuote(zipfile), shQuote(files))
    status <- suppressWarnings(system2(zip_bin, args = cmd, stdout = TRUE, stderr = TRUE))
    if (file.exists(zipfile) && isTRUE(file.info(zipfile)$size > 0)) {
      return(invisible(zipfile))
    }
  }

  zip_flags <- if (identical(.Platform$OS.type, "windows")) "-r" else "-r9X"
  utils::zip(zipfile = zipfile, files = files, flags = zip_flags)
  invisible(zipfile)
}

open_plot_device <- function(filename, ext, width = 8, height = 6, res = 300) {
  ext <- tolower(ext)

  switch(
    ext,
    ".png" = grDevices::png(filename, width = width, height = height, units = "in", res = res, bg = "white"),
    ".jpg" = grDevices::jpeg(filename, width = width, height = height, units = "in", res = res, quality = 95),
    ".tiff" = grDevices::tiff(filename, width = width, height = height, units = "in", res = res, compression = "lzw"),
    ".pdf" = grDevices::pdf(filename, width = width, height = height, onefile = FALSE),
    ".svg" = grDevices::svg(filename, width = width, height = height),
    ".bmp" = grDevices::bmp(filename, width = width, height = height, units = "in", res = res),
    ".eps" = grDevices::postscript(filename, width = width, height = height, onefile = FALSE, horizontal = FALSE, paper = "special"),
    ".ps" = grDevices::postscript(filename, width = width, height = height, onefile = FALSE, horizontal = FALSE, paper = "special"),
    stop("Unsupported image format: ", ext, call. = FALSE)
  )
}

reset_plot_device_state <- function() {
  try(grid::grid.newpage(), silent = TRUE)
  try(graphics::par(mfrow = c(1, 1)), silent = TRUE)
  invisible(NULL)
}

save_plot_entry <- function(plot_entry, filename, ext, width = NULL, height = NULL, res = 300) {
  ext <- tolower(ext %||% ".jpg")
  source_file <- plot_entry$source_file %||% NULL
  source_ext <- tolower(plot_entry$source_ext %||% "")
  use_direct_copy <- isTRUE(plot_entry$is_frozen_raster) &&
    !is.null(source_file) && file.exists(source_file) &&
    identical(ext, source_ext) && is.null(width) && is.null(height)

  if (use_direct_copy) {
    ok <- file.copy(source_file, filename, overwrite = TRUE)
    if (!isTRUE(ok)) {
      stop("The saved raster image could not be copied for export.", call. = FALSE)
    }
    return(invisible(filename))
  }

  open_plot_device(
    filename = filename,
    ext = ext,
    width = width %||% plot_entry$width %||% 8,
    height = height %||% plot_entry$height %||% 6,
    res = res %||% 300
  )
  on.exit({
    try(grDevices::dev.off(), silent = TRUE)
  }, add = TRUE)

  reset_plot_device_state()
  draw_fn <- plot_entry$draw
  if (!is.function(draw_fn)) {
    stop("The requested plot does not have a valid drawing function.", call. = FALSE)
  }

  tryCatch(
    {
      draw_fn()
      invisible(filename)
    },
    error = function(e) {
      reset_plot_device_state()
      try({
        graphics::plot.new()
        graphics::title(main = plot_entry$label %||% "Figure export failed")
        graphics::text(0.5, 0.55, "This figure could not be rendered during export.")
        graphics::text(0.5, 0.45, clean_text(conditionMessage(e)))
      }, silent = TRUE)
      invisible(filename)
    }
  )
}

# Writes one tab's tables (*.csv), figures (*.<ext>) and text files straight
# into section_dir, the page's own folder (no tables/ or figures/ subfolders,
# the layout of the other SpatioProfiler apps). Returns the EXPORT_LOG.txt lines of what was
# written (paths relative to log_root). item_fn(), when given, is called after
# every file (the bulk ZIP uses it as a "Cancel running analysis" safe point).
write_bundle_section <- function(section_dir, tables = list(), plots = list(), image_ext = ".jpg", image_res = 300, rowname_fn = NULL, text = list(),
                                 item_fn = NULL, log_root = dirname(section_dir)) {
  rowname_fn <- rowname_fn %||% function(name) FALSE
  tables <- tables %||% list()
  plots <- plots %||% list()
  text <- text %||% list()
  log <- character()
  rel <- function(path) {
    prefix <- paste0(log_root, "/")
    if (startsWith(path, prefix)) substring(path, nchar(prefix) + 1L) else path
  }
  tick <- function() if (is.function(item_fn)) item_fn()

  if (length(tables) > 0) {
    tables_dir <- ensure_dir(section_dir)
    table_names <- names(tables)
    for (i in seq_along(table_names)) {
      nm <- table_names[i]
      df <- tables[[nm]]
      if (is.null(df)) {
        log <- c(log, paste0("NOT RUN  table   ", nm, " (no result)"))
        next
      }
      out_file <- file.path(tables_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 55L, fallback = "table"), ".csv"))
      ok <- tryCatch({
        utils::write.csv(df, out_file, row.names = isTRUE(rowname_fn(nm)))
        TRUE
      }, error = function(e) {
        log <<- c(log, paste0("FAILED   table   ", nm, ": ", conditionMessage(e)))
        FALSE
      })
      if (ok) log <- c(log, paste0("TABLE    ", rel(out_file)))
      tick()
    }
  }

  if (length(plots) > 0) {
    figures_dir <- ensure_dir(section_dir)
    plot_names <- names(plots)
    for (i in seq_along(plot_names)) {
      nm <- plot_names[i]
      plot_entry <- plots[[nm]]
      if (is.null(plot_entry)) {
        log <- c(log, paste0("NOT RUN  figure  ", nm, " (no result)"))
        next
      }
      out_file <- file.path(figures_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 90L, fallback = "figure"), image_ext))
      tryCatch({
        save_plot_entry(
          plot_entry = plot_entry,
          filename = out_file,
          ext = image_ext,
          width = NULL,
          height = NULL,
          res = image_res
        )
        log <- c(log, paste0("FIGURE   ", rel(out_file)))
      },
      error = function(e) {
        note_file <- file.path(figures_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 90L, fallback = "figure"), "_export_error.txt"))
        writeLines(c(
          paste0("Figure export failed for: ", nm),
          paste0("Reason: ", conditionMessage(e))
        ), note_file, useBytes = TRUE)
        log <<- c(log, paste0("FAILED   figure  ", nm, ": ", conditionMessage(e)))
      })
      tick()
    }
  }

  if (length(text) > 0) {
    text_dir <- ensure_dir(section_dir)
    for (nm in names(text)) {
      out_file <- file.path(text_dir, nm)
      writeLines(as.character(text[[nm]]), out_file, useBytes = TRUE)
      log <- c(log, paste0("FILE     ", rel(out_file)))
    }
  }
  invisible(log)
}

# ZIP folder of each tab: "01_Setup", "02_QC", ... (also shown in the
# Folder column of the Bulk Downloads page).
# ZIP folder of each page: the page name as in the sidebar menu (the layout
# shared by the six SpatioProfiler apps), e.g. "Quality Control", "GO Enrichment".
gdsp_bundle_folder_names <- function(section_names) {
  section_names <- as.character(section_names %||% character())
  stats::setNames(
    vapply(section_names, function(x) {
      if (exists("davis_safe_dirname", mode = "function")) davis_safe_dirname(x) else safe_dir_name(x, fallback = "section")
    }, character(1)),
    section_names
  )
}

# Writes the bulk ZIP: one folder per tab under a root folder named after the
# ZIP file, and EXPORT_LOG.txt at the root (what was written, what was not
# run and what failed, with the reason).
#   progress_fn(i, n, name): called before each section is written and once
#     more (i = n + 1) before the ZIP is compressed, for the bulk progress bar.
#   item_fn(): called after every file written.
#   log_header: lines at the top of EXPORT_LOG.txt (app, time, settings).
#   extras_fn(root): writes the shared root files (RUN_REPORT.txt,
#     CONSOLE_LOG.txt, Run Log/, Session Info/) and returns their paths.
write_grouped_results_bundle <- function(bundle_file, sections, image_ext = ".jpg", image_res = 300, rowname_fn = NULL, extra_text = list(), progress_fn = NULL,
                                         item_fn = NULL, log_header = NULL, extras_fn = NULL) {
  bundle_dir <- tempfile(pattern = "geomx_results_")
  bundle_root_name <- tools::file_path_sans_ext(basename(bundle_file %||% "GeomxFlow_results.zip"))
  bundle_root_name <- bundle_root_name[nzchar(bundle_root_name)]
  bundle_root_name <- bundle_root_name[1] %||% "GeomxFlow_results"
  bundle_root <- ensure_dir(file.path(bundle_dir, safe_dir_name(bundle_root_name, fallback = "GeomxFlow_results")))
  on.exit(unlink(bundle_dir, recursive = TRUE, force = TRUE), add = TRUE)

  rowname_fn <- rowname_fn %||% function(name) FALSE
  sections <- sections %||% list()
  export_log <- character()

  section_has_content <- function(section) {
    length(section$tables %||% list()) > 0 ||
      length(section$plots %||% list()) > 0 ||
      length(section$text %||% list()) > 0
  }

  if (length(sections) > 0) {
    section_names <- names(sections)
    folder_names <- gdsp_bundle_folder_names(section_names)
    for (section_name in section_names) {
      section <- sections[[section_name]] %||% list()
      if (is.function(progress_fn)) {
        try(progress_fn(match(section_name, section_names), length(section_names), section_name), silent = TRUE)
      }
      not_run <- !section_has_content(section)
      if (not_run) {
        section$text <- c(
          section$text %||% list(),
          list("section_status.txt" = "No results were available for this tab in the current session.")
        )
      }

      section_dir_name <- folder_names[[section_name]]
      section_dir <- ensure_dir(file.path(bundle_root, section_dir_name))
      written <- write_bundle_section(
        section_dir = section_dir,
        tables = section$tables,
        plots = section$plots,
        image_ext = image_ext,
        image_res = image_res,
        rowname_fn = rowname_fn,
        text = section$text,
        item_fn = item_fn,
        log_root = bundle_root
      )
      export_log <- c(
        export_log,
        "",
        paste0("== ", section_dir_name, " (", section_name, ") =="),
        if (not_run) "NOT RUN  this tab has no results in this session" else character(),
        written
      )
    }
  }

  if (length(extra_text %||% list()) > 0) {
    extra_dir <- ensure_dir(file.path(bundle_root, "Additional Files"))
    for (nm in names(extra_text)) {
      out_file <- file.path(extra_dir, nm)
      writeLines(as.character(extra_text[[nm]]), out_file, useBytes = TRUE)
    }
  }

  if (is.function(extras_fn)) {
    extras <- tryCatch(extras_fn(bundle_root), error = function(e) {
      export_log <<- c(export_log, "", paste("FAILED  run record files:", conditionMessage(e)))
      character()
    })
    if (length(extras)) {
      export_log <- c(export_log, "", "== Run record ==", paste0("FILE     ", extras))
    }
  }

  count <- function(prefix) sum(startsWith(export_log, prefix))
  writeLines(c(
    log_header %||% c("GeomxFlow bulk results export", paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))),
    paste0(
      "Written: ", count("TABLE"), " table(s), ", count("FIGURE"), " figure(s), ", count("FILE"), " text file(s); ",
      count("NOT RUN"), " not run; ", count("FAILED"), " failed."
    ),
    "Each page has its own folder, named as in the sidebar menu, with its tables, figures and text files together. NOT RUN = the step has no result in this session; FAILED = the reason follows.",
    export_log
  ), file.path(bundle_root, "EXPORT_LOG.txt"), useBytes = TRUE)

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(bundle_dir)
  files_to_zip <- list.files(".", recursive = TRUE, all.files = FALSE, no.. = TRUE)
  if (length(files_to_zip) == 0) {
    stop("No results are available to bundle.", call. = FALSE)
  }
  if (is.function(progress_fn)) {
    try(progress_fn(length(sections) + 1L, length(sections), "ZIP"), silent = TRUE)
  }
  zip_results_bundle(zipfile = bundle_file, files = files_to_zip)
  invisible(bundle_file)
}

write_results_bundle <- function(bundle_file, tables, plots, image_ext = ".jpg", image_res = 300, rowname_fn = NULL, extra_text = list()) {
  bundle_dir <- tempfile(pattern = "geomx_results_")
  tables_dir <- ensure_dir(file.path(bundle_dir, "tables"))
  figures_dir <- ensure_dir(file.path(bundle_dir, "figures"))
  on.exit(unlink(bundle_dir, recursive = TRUE, force = TRUE), add = TRUE)

  rowname_fn <- rowname_fn %||% function(name) FALSE

  if (length(tables %||% list()) > 0) {
    table_names <- names(tables)
    for (i in seq_along(table_names)) {
      nm <- table_names[i]
      df <- tables[[nm]]
      if (is.null(df)) {
        next
      }
      out_file <- file.path(tables_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 55L, fallback = "table"), ".csv"))
      utils::write.csv(df, out_file, row.names = isTRUE(rowname_fn(nm)))
    }
  }

  if (length(plots %||% list()) > 0) {
    plot_names <- names(plots)
    for (i in seq_along(plot_names)) {
      nm <- plot_names[i]
      plot_entry <- plots[[nm]]
      if (is.null(plot_entry)) {
        next
      }
      out_file <- file.path(figures_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 90L, fallback = "figure"), image_ext))
      tryCatch(
        save_plot_entry(
          plot_entry = plot_entry,
          filename = out_file,
          ext = image_ext,
          width = NULL,
          height = NULL,
          res = image_res
        ),
        error = function(e) {
          note_file <- file.path(figures_dir, paste0(sprintf("%03d", i), "_", safe_file_stem(nm, max_chars = 90L, fallback = "figure"), "_export_error.txt"))
          writeLines(c(
            paste0("Figure export failed for: ", nm),
            paste0("Reason: ", conditionMessage(e))
          ), note_file, useBytes = TRUE)
        }
      )
    }
  }

  if (length(extra_text %||% list()) > 0) {
    for (nm in names(extra_text)) {
      out_file <- file.path(bundle_dir, nm)
      writeLines(as.character(extra_text[[nm]]), out_file, useBytes = TRUE)
    }
  }

  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(bundle_dir)
  files_to_zip <- list.files(".", recursive = TRUE, all.files = FALSE, no.. = TRUE)
  if (length(files_to_zip) == 0) {
    stop("No results are available to bundle.", call. = FALSE)
  }
  zip_results_bundle(zipfile = bundle_file, files = files_to_zip)
  invisible(bundle_file)
}
