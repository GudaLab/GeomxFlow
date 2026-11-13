#!/usr/bin/env Rscript

# Build a slide-aligned GeoMx example from Bruker's public Mouse Development
# Spatial Organ Atlas workflow/count archive. The output contains only the 52
# AOIs belonging to mu_dev_E11_004 so the DCCs, annotation, and OME-TIFF match.

args <- commandArgs(trailingOnly = TRUE)
source_dir <- if (length(args) >= 1L) args[[1]] else "www/example/MouseDevelopmentE11/source"
output_dir <- if (length(args) >= 2L) args[[2]] else "www/example/MouseDevelopmentE11"
slide_name <- if (length(args) >= 3L) args[[3]] else "mu_dev_E11_004"
source_archive_url <- "https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_dev_E11_workflow_and_counts_files.tar.gz"
source_archive_md5 <- "660e9ff2d7a0dcd7ec2a1fd89cd26002"

if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("The openxlsx package is required to build the example.", call. = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)

temp_root <- tempfile("mouse_development_e11_")
dir.create(temp_root, recursive = TRUE)
on.exit(unlink(temp_root, recursive = TRUE, force = TRUE), add = TRUE)

source_dcc_zip <- file.path(source_dir, "E9-E11-E15_DCC.zip")
source_pkc_zip <- file.path(source_dir, "Mm_R_NGS_WTA_v1.0.zip")
source_annotation <- file.path(source_dir, "Export1_InitialDataset.xlsx")
missing_inputs <- c(source_dcc_zip, source_pkc_zip, source_annotation)
missing_inputs <- missing_inputs[!file.exists(missing_inputs)]
if (length(missing_inputs) > 0L) {
  source_archive <- file.path(temp_root, "mu_dev_E11_workflow_and_counts_files.tar.gz")
  message("Local source files are absent; downloading the official Bruker workflow/count archive.")
  old_timeout <- getOption("timeout")
  options(timeout = max(60L * 60L, as.integer(old_timeout)))
  on.exit(options(timeout = old_timeout), add = TRUE)
  if (requireNamespace("curl", quietly = TRUE)) {
    curl::curl_download(source_archive_url, source_archive, quiet = FALSE)
  } else {
    utils::download.file(source_archive_url, source_archive, mode = "wb", quiet = FALSE)
  }
  downloaded_md5 <- unname(tools::md5sum(source_archive)[[1]])
  if (!identical(tolower(downloaded_md5), source_archive_md5)) {
    stop("The downloaded workflow/count archive failed its MD5 check.", call. = FALSE)
  }

  source_members <- c(
    "mu_dev_E11_workflow_and_count_files/workflow/dcc/E9-E11-E15_DCC.zip",
    "mu_dev_E11_workflow_and_count_files/workflow/pkc/Mm_R_NGS_WTA_v1.0.zip",
    "mu_dev_E11_workflow_and_count_files/count/Export1_InitialDataset.xlsx"
  )
  extracted_source <- file.path(temp_root, "official_source")
  dir.create(extracted_source)
  utils::untar(source_archive, files = source_members, exdir = extracted_source)
  source_dcc_zip <- file.path(extracted_source, source_members[[1]])
  source_pkc_zip <- file.path(extracted_source, source_members[[2]])
  source_annotation <- file.path(extracted_source, source_members[[3]])
  if (!all(file.exists(c(source_dcc_zip, source_pkc_zip, source_annotation)))) {
    stop("The official archive did not yield every required source file.", call. = FALSE)
  }
}

dcc_root <- file.path(temp_root, "all_dcc")
dir.create(dcc_root)
utils::unzip(source_dcc_zip, exdir = dcc_root)
dcc_paths <- list.files(dcc_root, pattern = "\\.dcc$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (length(dcc_paths) == 0L) {
  stop("The source DCC archive did not contain any .dcc files.", call. = FALSE)
}

read_dcc_metrics <- function(path) {
  header <- readLines(path, n = 30L, warn = FALSE)
  value <- function(field, numeric = TRUE) {
    hit <- header[grepl(paste0("^", field, ","), header)]
    if (length(hit) != 1L) {
      stop("Could not read ", field, " from ", basename(path), call. = FALSE)
    }
    out <- sub(paste0("^", field, ","), "", hit[[1]])
    if (isTRUE(numeric)) as.numeric(out) else out
  }
  data.frame(
    Sample_ID = value("ID", numeric = FALSE),
    RawReads = value("Raw"),
    TrimmedReads = value("Trimmed"),
    StitchedReads = value("Stitched"),
    AlignedReads = value("Aligned"),
    DCC_path = path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

dcc_metrics <- do.call(rbind, lapply(dcc_paths, read_dcc_metrics))
segment_properties <- openxlsx::read.xlsx(source_annotation, sheet = "SegmentProperties")
required_columns <- c("SlideName", "ROILabel", "RawReads", "TrimmedReads", "StitchedReads", "AlignedReads")
missing_columns <- setdiff(required_columns, colnames(segment_properties))
if (length(missing_columns) > 0L) {
  stop("SegmentProperties is missing: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

metric_key <- function(x) {
  do.call(
    paste,
    c(
      lapply(x[c("RawReads", "TrimmedReads", "StitchedReads", "AlignedReads")], function(value) {
        format(as.numeric(value), scientific = FALSE, trim = TRUE)
      }),
      sep = "|"
    )
  )
}

dcc_keys <- metric_key(dcc_metrics)
if (anyDuplicated(dcc_keys)) {
  stop("DCC sequencing metrics are not unique; the AOI mapping would be ambiguous.", call. = FALSE)
}

annotation <- segment_properties[segment_properties$SlideName == slide_name, , drop = FALSE]
if (nrow(annotation) == 0L) {
  stop("No SegmentProperties rows were found for slide ", slide_name, ".", call. = FALSE)
}
dcc_index <- match(metric_key(annotation), dcc_keys)
if (anyNA(dcc_index)) {
  stop("Could not match every ", slide_name, " annotation row to one DCC file.", call. = FALSE)
}

sample_ids <- dcc_metrics$Sample_ID[dcc_index]
matched_dcc_paths <- dcc_metrics$DCC_path[dcc_index]
if (anyDuplicated(sample_ids) || length(unique(matched_dcc_paths)) != nrow(annotation)) {
  stop("The selected annotation rows do not map one-to-one to DCC files.", call. = FALSE)
}

fallback_value <- function(...) {
  values <- list(...)
  out <- rep(NA_character_, length(values[[1]]))
  for (value in values) {
    value <- as.character(value)
    use <- (is.na(out) | !nzchar(trimws(out))) & !is.na(value) & nzchar(trimws(value))
    out[use] <- value[use]
  }
  out
}

roi <- sprintf("%03d", as.integer(annotation$ROILabel))
segment <- fallback_value(
  annotation$Tissue_annotation,
  annotation$Tissue_substructure,
  annotation$Tissue,
  annotation$SegmentLabel
)
group <- fallback_value(annotation$Tissue_type, annotation$Tissue, annotation$Timepoint)

phenodata <- data.frame(
  Sample_ID = sample_ids,
  aoi = annotation$SegmentDisplayName,
  roi = roi,
  panel = "Mouse Whole Transcriptome Atlas",
  `slide name` = annotation$SlideName,
  group = group,
  segment = segment,
  annotation,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
if (anyNA(phenodata$segment) || anyNA(phenodata$group)) {
  stop("The derived group or segment annotation contains missing values.", call. = FALSE)
}

dcc_subset_dir <- file.path(temp_root, "dcc_subset")
dir.create(dcc_subset_dir)
copied <- file.copy(matched_dcc_paths, dcc_subset_dir, overwrite = TRUE)
if (!all(copied)) {
  stop("Could not copy every matched DCC into the subset archive.", call. = FALSE)
}

dcc_zip <- file.path(output_dir, "MouseDevelopmentE11_DCC.zip")
if (file.exists(dcc_zip)) unlink(dcc_zip, force = TRUE)
old_wd <- getwd()
tryCatch({
  setwd(dcc_subset_dir)
  utils::zip(dcc_zip, files = sort(basename(matched_dcc_paths)), flags = "-q")
}, finally = setwd(old_wd))
if (!file.exists(dcc_zip)) {
  stop("Could not create ", dcc_zip, ".", call. = FALSE)
}

pkc_file <- file.path(output_dir, "MouseDevelopmentE11_Mm_R_NGS_WTA_v1.0.zip")
if (!file.copy(source_pkc_zip, pkc_file, overwrite = TRUE)) {
  stop("Could not copy the PKC archive.", call. = FALSE)
}

annotation_file <- file.path(output_dir, "MouseDevelopmentE11_annotation.xlsx")
openxlsx::write.xlsx(list(phenodata = phenodata), annotation_file, overwrite = TRUE)

manifest_files <- c(dcc_zip, pkc_file, annotation_file)
manifest <- data.frame(
  File = basename(manifest_files),
  Bytes = unname(file.info(manifest_files)$size),
  MD5 = unname(tools::md5sum(manifest_files)),
  Source = "Bruker Spatial Organ Atlas Mouse Development E11",
  Slide = slide_name,
  AOIs = nrow(phenodata),
  stringsAsFactors = FALSE
)
utils::write.table(
  manifest,
  file = file.path(output_dir, "manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Built Mouse Development E11 example: ", nrow(phenodata), " AOIs for ", slide_name)
