# check_overlay_match.R ---------------------------------------------------
# Diagnostic for "No matched AOIs were found between the TIFF ROI labels and
# the annotation data.frame."
#
# SpatialOmicsOverlay matches each OME-TIFF mask to an annotation row on TWO
# keys: the ROI label and the segment name. The segment name in the annotation
# must equal the mask's Text attribute ("Full ROI", "Geometric Segment", ...),
# not the full GeoMx SegmentDisplayName ("slide | 001 | Full ROI").
#
# Usage (from the app root, after the overlay stage has loaded):
#   source("scripts/check_overlay_match.R")
#   check_overlay_match("www/example/MouseDevelopmentE11/mu_dev_E11_004.ome.tiff")
#
# Optionally pass the target object and row index used for the slide:
#   check_overlay_match(tif, td = target_demoData, idx = idx_for_slide)
# ------------------------------------------------------------------------

check_overlay_match <- function(tif, td = NULL, idx = NULL, max_show = 10L) {
  stopifnot(is.character(tif), length(tif) == 1L)
  if (!file.exists(tif)) {
    stop("OME-TIFF not found: ", tif, call. = FALSE)
  }

  needed <- c("SpatialOmicsOverlay", "XML")
  missing <- needed[!vapply(needed, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(missing) > 0) {
    stop("Missing packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(lapply(needed, function(p) {
    suppressPackageStartupMessages(library(p, character.only = TRUE))
  }))

  for (fn in c("get_tiff_roi_labels", "get_tiff_mask_texts", "extract_overlay_segment_text")) {
    if (!exists(fn, inherits = TRUE)) {
      stop(
        "Helper '", fn, "' not found. Source scripts/helpers_overlay.R first ",
        "(or start the app so global.R loads it).",
        call. = FALSE
      )
    }
  }

  hr <- function(title) {
    cat("\n", strrep("-", 68), "\n", title, "\n", strrep("-", 68), "\n", sep = "")
  }
  show_vec <- function(x, n = max_show) {
    x <- unique(as.character(x))
    x <- x[!is.na(x) & nzchar(x)]
    if (length(x) == 0) return("<none>")
    out <- paste(sprintf("'%s'", utils::head(x, n)), collapse = ", ")
    if (length(x) > n) out <- paste0(out, ", ... (", length(x), " unique)")
    out
  }

  hr("OME-TIFF")
  cat("File: ", basename(tif), "\n", sep = "")

  roi_labels <- get_tiff_roi_labels(tif)
  mask_texts <- get_tiff_mask_texts(tif)
  cat("ROI labels (", length(unique(roi_labels)), " unique): ", show_vec(roi_labels), "\n", sep = "")
  cat("Mask Text  (", length(unique(mask_texts)), " unique): ", show_vec(mask_texts), "\n", sep = "")

  if (length(mask_texts) == 0) {
    cat("\nNOTE: no mask Text attributes. A lab-worksheet annotation cannot be\n",
        "matched against this TIFF; use a DA annotation instead.\n", sep = "")
  }

  if (is.null(td)) {
    hr("Next step")
    cat("Pass the GeoMx object to compare the annotation side:\n",
        "  check_overlay_match(tif, td = target_demoData, idx = <logical vector>)\n", sep = "")
    return(invisible(list(roi_labels = roi_labels, mask_texts = mask_texts)))
  }

  if (is.null(idx)) {
    idx <- rep(TRUE, ncol(td))
  }

  pr <- as.data.frame(Biobase::pData(Biobase::protocolData(td)))[idx, , drop = FALSE]
  pd <- as.data.frame(Biobase::pData(td))[idx, , drop = FALSE]

  hr("Annotation columns vs mask Text")
  cat(sprintf("%-34s %7s %7s  %s\n", "COLUMN", "FILLED", "MATCH", "SAMPLE VALUES"))

  mask_canon <- canon(mask_texts)
  candidate_cols <- c("SegmentLabel", "segment", "Segment", "aoi", "AOI", "SegmentDisplayName")
  best <- NULL

  report_col <- function(label, values) {
    seg <- extract_overlay_segment_text(values)
    filled <- sum(!is.na(seg) & nzchar(seg))
    matched <- sum(!is.na(seg) & canon(seg) %in% mask_canon)
    cat(sprintf("%-34s %7d %7d  %s\n", label, filled, matched, show_vec(seg, 3L)))
    if (is.null(best) || matched > best$matched) {
      best <<- list(label = label, matched = matched)
    }
    invisible(NULL)
  }

  for (nm in intersect(candidate_cols, colnames(pr))) {
    report_col(paste0("protocolData::", nm), as.character(pr[[nm]]))
  }
  for (nm in intersect(candidate_cols, colnames(pd))) {
    report_col(paste0("pData::", nm), as.character(pd[[nm]]))
  }

  hr("ROI column vs TIFF ROI labels")
  tif_roi_pad <- pad3(normalize_roi_int(roi_labels))
  text_labels <- roi_labels_are_text(roi_labels)
  if (text_labels) {
    cat("TIFF ROI labels are free-text names; matching on the full name.\n")
  }
  for (nm in overlay_roi_candidate_columns(unique(c(colnames(pr), colnames(pd))))) {
    src <- if (nm %in% colnames(pr)) pr[[nm]] else pd[[nm]]
    hits <- if (text_labels) {
      sum(canon(as.character(src)) %in% canon(roi_labels), na.rm = TRUE)
    } else {
      sum(pad3(normalize_roi_int(as.character(src))) %in% tif_roi_pad, na.rm = TRUE)
    }
    cat(sprintf("%-34s %7d matched\n", nm, hits))
  }

  hr("Verdict")
  if (!is.null(best) && best$matched > 0) {
    cat("OK: '", best$label, "' matches ", best$matched, " mask Text value(s).\n",
        "The overlay should build. If it still fails, the ROI labels are the problem.\n", sep = "")
  } else {
    cat("PROBLEM: no annotation column matches the TIFF mask Text.\n",
        "Add a column holding the bare segment name (for example SegmentLabel,\n",
        "with values like 'Full ROI') to your annotation, or re-export the\n",
        "annotation from the GeoMx DSP DA so SegmentLabel is present.\n", sep = "")
  }
  cat("\n")

  invisible(list(roi_labels = roi_labels, mask_texts = mask_texts, best = best))
}

if (!interactive() && length(commandArgs(trailingOnly = TRUE)) >= 1L) {
  check_overlay_match(commandArgs(trailingOnly = TRUE)[[1]])
}
