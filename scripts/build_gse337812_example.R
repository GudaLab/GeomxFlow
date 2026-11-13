#!/usr/bin/env Rscript

# Build the small public GSE337812 GeoMx example from files downloaded from
# NCBI GEO. This script is intentionally deterministic and preserves GEO IDs.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript scripts/build_gse337812_example.R DOWNLOAD_DIR OUTPUT_DIR", call. = FALSE)
}

download_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[2]], winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

raw_tar <- file.path(download_dir, "GSE337812_RAW.tar")
pkc_gz <- file.path(download_dir, "GSE337812_Mm_R_NGS_WTA_v1.0.pkc.gz")
matrix_gz <- file.path(download_dir, "GSE337812_series_matrix.txt.gz")
required <- c(raw_tar, pkc_gz, matrix_gz)
if (any(!file.exists(required))) {
  stop("Missing downloaded source file(s): ", paste(basename(required[!file.exists(required)]), collapse = ", "), call. = FALSE)
}
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("The openxlsx package is required to build the annotation workbook.", call. = FALSE)
}

copy_gzip_payload <- function(source, destination) {
  input <- gzfile(source, open = "rb")
  output <- file(destination, open = "wb")
  on.exit(close(input), add = TRUE)
  on.exit(close(output), add = TRUE)
  repeat {
    chunk <- readBin(input, what = "raw", n = 1024L * 1024L)
    if (length(chunk) == 0L) break
    writeBin(chunk, output)
  }
  destination
}

build_dir <- tempfile("gse337812_build_")
dir.create(build_dir, recursive = TRUE)
on.exit(unlink(build_dir, recursive = TRUE, force = TRUE), add = TRUE)
dcc_gz_dir <- file.path(build_dir, "dcc_gz")
dcc_dir <- file.path(build_dir, "dcc")
dir.create(dcc_gz_dir)
dir.create(dcc_dir)
utils::untar(raw_tar, exdir = dcc_gz_dir)

dcc_gz_files <- sort(list.files(dcc_gz_dir, pattern = "\\.dcc\\.gz$", full.names = TRUE))
if (length(dcc_gz_files) != 38L) {
  stop("Expected 38 DCC files in GSE337812_RAW.tar, found ", length(dcc_gz_files), ".", call. = FALSE)
}
dcc_files <- vapply(dcc_gz_files, function(source) {
  dcc_name <- sub("^[^_]+_", "", basename(source))
  dcc_name <- sub("\\.gz$", "", dcc_name, ignore.case = TRUE)
  destination <- file.path(dcc_dir, dcc_name)
  copy_gzip_payload(source, destination)
}, character(1))

dcc_zip <- file.path(output_dir, "GSE337812_DCC.zip")
if (file.exists(dcc_zip)) unlink(dcc_zip, force = TRUE)
old_wd <- getwd()
setwd(dcc_dir)
on.exit(setwd(old_wd), add = TRUE)
utils::zip(dcc_zip, files = basename(dcc_files), flags = "-q")
setwd(old_wd)

pkc_file <- file.path(output_dir, "GSE337812_Mm_R_NGS_WTA_v1.0.pkc")
copy_gzip_payload(pkc_gz, pkc_file)

matrix_lines <- readLines(gzfile(matrix_gz, open = "rt"), warn = FALSE)
parse_geo_row <- function(prefix, occurrence = 1L) {
  hits <- which(startsWith(matrix_lines, paste0(prefix, "\t")))
  if (length(hits) < occurrence) {
    stop("Could not find ", prefix, " occurrence ", occurrence, " in the GEO series matrix.", call. = FALSE)
  }
  values <- strsplit(matrix_lines[hits[[occurrence]]], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", values)
}

gsm <- parse_geo_row("!Sample_geo_accession")
titles <- parse_geo_row("!Sample_title")
characteristic_lines <- which(startsWith(matrix_lines, "!Sample_characteristics_ch1\t"))
characteristics <- lapply(seq_along(characteristic_lines), function(i) parse_geo_row("!Sample_characteristics_ch1", i))
characteristic_name <- vapply(characteristics, function(values) {
  tolower(trimws(sub(":.*$", "", values[[1]])))
}, character(1))
characteristic_value <- function(name) {
  idx <- match(tolower(name), characteristic_name)
  if (is.na(idx)) return(rep(NA_character_, length(gsm)))
  trimws(sub("^[^:]+:\\s*", "", characteristics[[idx]]))
}

tar_members <- utils::untar(raw_tar, list = TRUE)
member_gsm <- sub("_.*$", "", basename(tar_members))
sample_id <- sub("^[^_]+_", "", basename(tar_members))
sample_id <- sub("\\.dcc\\.gz$", "", sample_id, ignore.case = TRUE)
sample_id <- sample_id[match(gsm, member_gsm)]
if (anyNA(sample_id)) {
  stop("Could not match every GEO sample accession to a DCC file.", call. = FALSE)
}

model <- characteristic_value("model")
cell_type <- characteristic_value("cell type")
group <- ifelse(grepl("chronic restraint", model, ignore.case = TRUE), "CRS", "Control")
segment <- ifelse(grepl("Drd1", cell_type, ignore.case = TRUE), "D1", "D2")
mouse_id <- sub("^.* mouse ([NC][0-9]+) .*$", "\\1", titles)
slide_id <- sub("-[A-H][0-9]{2}$", "", sample_id)

phenodata <- data.frame(
  Sample_ID = sample_id,
  GEO_accession = gsm,
  sample_title = titles,
  slide_id = slide_id,
  `slide name` = slide_id,
  group = group,
  segment = segment,
  mouse_id = mouse_id,
  aoi = sample_id,
  roi = mouse_id,
  panel = "Mouse Whole Transcriptome Atlas v1.0",
  tissue = characteristic_value("tissue"),
  cell_type = cell_type,
  sex = characteristic_value("sex"),
  model = model,
  treatment = characteristic_value("treatment"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
if (anyDuplicated(phenodata$Sample_ID) || anyDuplicated(phenodata$GEO_accession)) {
  stop("The generated annotation contains duplicate Sample_ID or GEO accession values.", call. = FALSE)
}

annotation_file <- file.path(output_dir, "GSE337812_annotation.xlsx")
openxlsx::write.xlsx(list(phenodata = phenodata), annotation_file, overwrite = TRUE)

manifest_files <- c(dcc_zip, pkc_file, annotation_file)
manifest <- data.frame(
  File = basename(manifest_files),
  Bytes = unname(file.info(manifest_files)$size),
  MD5 = unname(tools::md5sum(manifest_files)),
  Source_accession = "GSE337812",
  stringsAsFactors = FALSE
)
utils::write.table(
  manifest,
  file = file.path(output_dir, "manifest.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Built GSE337812 example: ", nrow(phenodata), " AOIs in ", output_dir)
