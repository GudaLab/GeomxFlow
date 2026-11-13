collect_strings <- function(x) {
  if (is.null(x)) {
    return(character())
  }
  if (is.atomic(x)) {
    return(as.character(x))
  }
  unlist(lapply(x, collect_strings), use.names = FALSE)
}

normalize_roi_int <- function(x) {
  suppressWarnings(as.integer(gsub("\\D", "", as.character(x))))
}

pad3 <- function(x) {
  xi <- suppressWarnings(as.integer(x))
  ifelse(is.na(xi), NA_character_, sprintf("%03d", xi))
}

strip_tiff_suffix <- function(x) {
  sub("\\.ome\\.tiff$|\\.ome\\.tif$|\\.tiff$|\\.tif$", "", as.character(x), ignore.case = TRUE)
}

# GeoMx scans usually name ROIs "001", "002", ... but users can also type free
# names such as "A5 airway 14_197" or "vessel 3". Numeric-style names are
# matched on their number; free-text names must be matched on the whole name,
# because their first digit run ("5" in "A5 airway 14_197") is shared by many
# ROIs and would collapse them onto one label.
roi_name_is_numeric_like <- function(x) {
  x <- clean_text(as.character(x))
  !is.na(x) & grepl("^(roi|aoi|r)?[[:space:]_#:.-]*[0-9]+$", x, ignore.case = TRUE)
}

roi_labels_are_text <- function(labels) {
  labels <- as.character(labels)
  labels <- labels[!is.na(labels) & nzchar(labels)]
  length(labels) > 0 && any(grepl("[A-Za-z]", labels))
}

# Annotation columns that can carry the ROI name or number. Matching is
# case-insensitive so "Roi", "ROI" and "roi" are all recognised.
overlay_roi_candidate_columns <- function(cols) {
  keys <- c("roi", "roilabel", "roiname", "roi_name", "roi.name", "aoi")
  cols[tolower(cols) %in% keys]
}

extract_roi_label <- function(sa_value, roi_id_fallback = NA_integer_) {
  roi <- NULL

  if (!is.null(sa_value$ChannelThresholds$RoiName)) {
    roi <- as.character(sa_value$ChannelThresholds$RoiName)[1]
  }

  if (!is.null(roi) && nzchar(roi) && !roi_name_is_numeric_like(roi)) {
    named <- gsub("\\W", "", roi)
    if (nzchar(named)) {
      return(named)
    }
  }

  if (!is.null(roi) && nzchar(roi)) {
    d <- regmatches(roi, regexpr("[0-9]+", roi))
    if (nzchar(d)) {
      roi_int <- suppressWarnings(as.integer(d))
      if (!is.na(roi_int)) {
        return(sprintf("%03d", roi_int))
      }
      return(d)
    }
    return(gsub("\\W", "", roi))
  }

  s <- unique(trimws(stats::na.omit(collect_strings(sa_value))))
  s <- s[nzchar(s)]
  preferred_s <- s[grepl("(?i)(roi|aoi|label|region)", s, perl = TRUE)]
  if (length(preferred_s) > 0) {
    d <- regmatches(preferred_s, regexpr("[0-9]+", preferred_s))
    d <- d[nzchar(d)]
    if (length(d) > 0) {
      roi_int <- suppressWarnings(as.integer(d[1]))
      if (!is.na(roi_int)) {
        return(sprintf("%03d", roi_int))
      }
      return(d[1])
    }
  }

  if (!is.na(roi_id_fallback)) {
    return(sprintf("%03d", roi_id_fallback + 1L))
  }

  d <- regmatches(s, regexpr("[0-9]+", s))
  d <- d[nzchar(d)]
  if (length(d) > 0) {
    roi_int <- suppressWarnings(as.integer(d[1]))
    if (!is.na(roi_int)) {
      return(sprintf("%03d", roi_int))
    }
    return(d[1])
  }

  NA_character_
}

get_omexml_as_list <- function(tif) {
  omexml <- SpatialOmicsOverlay::xmlExtraction(tif)

  if (inherits(omexml, "XMLInternalDocument") || inherits(omexml, "XMLInternalNode")) {
    omexml <- XML::xmlToList(omexml)
  } else if (!is.list(omexml)) {
    stop("Unsupported xmlExtraction() return type for file: ", tif, call. = FALSE)
  }

  omexml
}

patch_parse_overlay_attrs <- function() {
  ns <- asNamespace("SpatialOmicsOverlay")

  new_fun <- function(omexml, annots, labworksheet, ...) {
    if (!is.data.frame(annots)) {
      stop("Annotation file must be a data.frame")
    }

    annotMatching <- getFromNamespace("annotMatching", "SpatialOmicsOverlay")
    SpatialPosition <- getFromNamespace("SpatialPosition", "SpatialOmicsOverlay")

    if (is.character(omexml) && grepl("\\.ome\\.tiff$", omexml, ignore.case = TRUE)) {
      omexml <- SpatialOmicsOverlay::xmlExtraction(ometiff = omexml)
    }

    if (inherits(omexml, "XMLInternalDocument") || inherits(omexml, "XMLInternalNode")) {
      omexml <- XML::xmlToList(omexml)
    } else if (!is.list(omexml)) {
      stop("Unsupported OME-XML object class")
    }

    rois <- omexml[which(names(omexml) == "ROI")]
    names(rois) <- paste0(names(rois), seq_along(rois) - 1L)
    aoi_attrs <- NULL

    # Recorded so a failed match can report what the TIFF actually offered.
    seen_roi_labels <- character(0)
    seen_mask_texts <- character(0)

    for (roi_nm in names(rois)) {
      roi_node <- rois[[roi_nm]]
      roi_id_txt <- tryCatch(as.character(roi_node$.attrs[["ID"]]), error = function(e) NA_character_)
      roi_id_num <- suppressWarnings(as.integer(sub("^ROI:", "", roi_id_txt)))

      ann_ref <- roi_node$AnnotationRef
      ann_ref_txt <- NA_character_
      if (is.character(ann_ref)) {
        ann_ref_txt <- ann_ref[1]
      } else if (is.list(ann_ref) && !is.null(ann_ref$.attrs[["ID"]])) {
        ann_ref_txt <- as.character(ann_ref$.attrs[["ID"]])
      }
      ann_ref_num <- suppressWarnings(as.integer(gsub("Annotation:", "", ann_ref_txt)))

      sa_value <- NULL
      if (!is.na(ann_ref_num) && !is.null(omexml$StructuredAnnotations[ann_ref_num]$XMLAnnotation$Value)) {
        sa_value <- omexml$StructuredAnnotations[ann_ref_num]$XMLAnnotation$Value
      }

      roi_num <- if (!is.null(sa_value)) {
        extract_roi_label(sa_value, roi_id_fallback = roi_id_num)
      } else {
        extract_roi_label(list(), roi_id_fallback = roi_id_num)
      }

      if (is.na(roi_num) || !nzchar(roi_num)) {
        next
      }
      roi_num <- gsub("\\W", "", roi_num)
      seen_roi_labels <- c(seen_roi_labels, roi_num)

      roi_union <- roi_node$Union
      masks <- which(names(roi_union) == "Mask")
      if (length(masks) == 0) {
        next
      }

      for (mask in masks) {
        mask_num <- which(masks == mask)
        segmentation <- ifelse(length(masks) == 1, "Geometric", "Segmented")
        mask_attrs <- roi_union[[mask]]$.attrs

        if (!is.null(mask_attrs) && "Text" %in% names(mask_attrs)) {
          seen_mask_texts <- c(seen_mask_texts, as.character(mask_attrs[["Text"]]))
        }

        mask_text <- NULL
        if (isTRUE(labworksheet)) {
          if (!("Text" %in% names(mask_attrs))) {
            stop("OME-TIFF mask text is unavailable; please use DA annotation instead of lab worksheet.")
          }
          mask_text <- mask_attrs[["Text"]]
        }

        roi_annot <- annotMatching(annots, roi_num, mask_num, mask_text, ...)
        if (is.null(roi_annot) || nrow(roi_annot) == 0) {
          next
        }

        aoi_attr <- as.data.frame(c(
          ROILabel = roi_num,
          roi_annot,
          mask_attrs[c("Height", "Width", "X", "Y")],
          Segmentation = segmentation
        ))

        aoi_attr$Height <- as.numeric(aoi_attr$Height)
        aoi_attr$Width <- as.numeric(aoi_attr$Width)
        aoi_attr$X <- as.numeric(aoi_attr$X)
        aoi_attr$Y <- as.numeric(aoi_attr$Y)

        aoi_attrs <- rbind(
          aoi_attrs,
          cbind(aoi_attr, Position = roi_union[[mask]]$BinData$text)
        )
      }
    }

    if (is.null(aoi_attrs) || nrow(aoi_attrs) == 0) {
      preview <- function(x, n = 6L) {
        x <- unique(as.character(x))
        x <- x[!is.na(x) & nzchar(x)]
        if (length(x) == 0) {
          return("<none>")
        }
        shown <- paste(sprintf("'%s'", utils::head(x, n)), collapse = ", ")
        if (length(x) > n) {
          shown <- paste0(shown, ", ... (", length(x), " total)")
        }
        shown
      }

      annot_roi <- if (!is.null(annots[["ROI"]])) annots[["ROI"]] else annots[[1]]
      annot_seg <- annots[["segment"]]

      stop(
        "No matched AOIs were found between the TIFF ROI labels and the annotation data.frame.",
        "\n  TIFF ROI labels    : ", preview(seen_roi_labels),
        "\n  Annotation ROI     : ", preview(annot_roi),
        "\n  TIFF mask Text     : ", preview(seen_mask_texts),
        "\n  Annotation segment : ", preview(annot_seg),
        if (isTRUE(labworksheet)) {
          paste0(
            "\n\nMatching needs the ROI label AND the segment name to agree. ",
            "The segment column must hold the bare segment name as written in the ",
            "OME-TIFF mask Text (for example 'Full ROI'), not the full GeoMx ",
            "SegmentDisplayName ('slide | roi | Full ROI'). ",
            "Run scripts/check_overlay_match.R for a side-by-side comparison."
          )
        } else {
          ""
        },
        call. = FALSE
      )
    }

    SpatialPosition(position = aoi_attrs)
  }

  unlockBinding("parseOverlayAttrs", ns)
  assign("parseOverlayAttrs", new_fun, envir = ns)
  lockBinding("parseOverlayAttrs", ns)

  # SpatialOmicsOverlay disables compact outlines whenever any ROI is marked
  # segmented. Large scans then expand every positive mask pixel into a data
  # frame and can terminate the R process. Each mask already represents one
  # AOI, so boundary coordinates remain valid and are dramatically smaller.
  compact_coord_fun <- function(overlay, outline = TRUE) {
    if (!methods::is(overlay, "SpatialOverlay")) {
      stop("Overlay must be a SpatialOverlay object")
    }

    overlay_accessor <- getFromNamespace("overlay", "SpatialOmicsOverlay")
    spatial_pos_accessor <- getFromNamespace("spatialPos", "SpatialOmicsOverlay")
    decode_b64 <- getFromNamespace("decodeB64", "SpatialOmicsOverlay")
    positions <- spatial_pos_accessor(overlay_accessor(overlay))
    numeric_cols <- c("Height", "Width", "X", "Y")

    coord_values <- lapply(seq_len(nrow(positions)), function(i) {
      position_row <- positions[i, , drop = FALSE]
      metadata <- position_row[, setdiff(colnames(position_row), "Position"), drop = FALSE]
      for (column in numeric_cols) {
        metadata[[column]] <- as.numeric(metadata[[column]])
      }
      height <- as.integer(metadata$Height[[1]])
      width <- as.integer(metadata$Width[[1]])
      mask_bits <- decode_b64(
        b64string = as.character(position_row$Position[[1]]),
        width = width,
        height = height
      )
      mask <- matrix(as.integer(mask_bits), nrow = height, ncol = width, byrow = TRUE)
      padded_mask <- matrix(0, nrow = height + 2L, ncol = width + 2L)
      padded_mask[2:(height + 1L), 2:(width + 1L)] <- mask
      contours <- grDevices::contourLines(
        x = 0:(width + 1L),
        y = 0:(height + 1L),
        z = t(padded_mask),
        levels = 0.5
      )
      if (length(contours) == 0) {
        return(data.frame())
      }

      # A GeoMx AOI is represented by one mask. If compression artifacts yield
      # multiple contours, retain the dominant connected component instead of
      # joining unrelated polygons with artificial edges.
      contour_lengths <- vapply(contours, function(component) length(component$x), integer(1))
      boundary <- contours[[which.max(contour_lengths)]]
      coords <- data.frame(
        xcoor = boundary$x + metadata$X[[1]] - 1,
        ycoor = boundary$y + metadata$Y[[1]] - 1,
        stringsAsFactors = FALSE
      )
      if (i %% 10L == 0L) {
        gc(verbose = FALSE)
      }
      cbind(sampleID = as.character(position_row$Sample_ID[[1]]), coords)
    })

    coord_values <- dplyr::bind_rows(coord_values)
    coord_values$xcoor <- as.numeric(coord_values$xcoor)
    coord_values$ycoor <- as.numeric(coord_values$ycoor)
    overlay@coords <- coord_values
    overlay@workflow$outline <- TRUE
    overlay@workflow$scaled <- FALSE
    overlay
  }

  unlockBinding("createCoordFile", ns)
  assign("createCoordFile", compact_coord_fun, envir = ns)
  lockBinding("createCoordFile", ns)
}

get_tif_slide_name <- function(tif) {
  omexml <- get_omexml_as_list(tif)

  nm <- NULL
  if (!is.null(omexml[["Image"]]) && !is.null(omexml[["Image"]]$.attrs[["Name"]])) {
    nm <- omexml[["Image"]]$.attrs[["Name"]]
  }

  if (is.null(nm) || !nzchar(nm)) {
    strip_tiff_suffix(basename(tif))
  } else {
    as.character(nm)
  }
}

get_tiff_roi_labels <- function(tif) {
  omexml <- get_omexml_as_list(tif)
  rois <- omexml[which(names(omexml) == "ROI")]
  names(rois) <- paste0(names(rois), seq_along(rois) - 1L)
  roi_labels <- character(0)

  for (roi_nm in names(rois)) {
    roi_node <- rois[[roi_nm]]
    roi_id_txt <- tryCatch(as.character(roi_node$.attrs[["ID"]]), error = function(e) NA_character_)
    roi_id_num <- suppressWarnings(as.integer(sub("^ROI:", "", roi_id_txt)))

    ann_ref <- roi_node$AnnotationRef
    ann_ref_txt <- NA_character_
    if (is.character(ann_ref)) {
      ann_ref_txt <- ann_ref[1]
    } else if (is.list(ann_ref) && !is.null(ann_ref$.attrs[["ID"]])) {
      ann_ref_txt <- as.character(ann_ref$.attrs[["ID"]])
    }
    ann_ref_num <- suppressWarnings(as.integer(gsub("Annotation:", "", ann_ref_txt)))

    sa_value <- NULL
    if (!is.na(ann_ref_num) && !is.null(omexml$StructuredAnnotations[ann_ref_num]$XMLAnnotation$Value)) {
      sa_value <- omexml$StructuredAnnotations[ann_ref_num]$XMLAnnotation$Value
    }

    roi_lab <- if (!is.null(sa_value)) {
      extract_roi_label(sa_value, roi_id_fallback = roi_id_num)
    } else {
      extract_roi_label(list(), roi_id_fallback = roi_id_num)
    }

    roi_labels <- c(roi_labels, roi_lab)
  }

  roi_labels <- roi_labels[!is.na(roi_labels) & nzchar(roi_labels)]
  roi_labels <- unique(roi_labels)

  if (length(roi_labels) <= 1L && length(rois) > 1L) {
    return(sprintf("%03d", seq_along(rois)))
  }

  roi_labels
}

# The OME-TIFF stores one Text attribute per Mask, e.g. "Full ROI" or
# "Geometric Segment". SpatialOmicsOverlay::annotMatching compares that string
# against the segment column of the lab worksheet, so whatever we write there
# has to be the bare segment name.
get_tiff_mask_texts <- function(tif) {
  omexml <- tryCatch(get_omexml_as_list(tif), error = function(e) NULL)
  if (is.null(omexml)) {
    return(character(0))
  }

  rois <- omexml[which(names(omexml) == "ROI")]
  texts <- character(0)

  for (roi_node in rois) {
    roi_union <- roi_node$Union
    if (is.null(roi_union)) {
      next
    }
    masks <- which(names(roi_union) == "Mask")
    for (mask in masks) {
      mask_attrs <- roi_union[[mask]]$.attrs
      if (!is.null(mask_attrs) && "Text" %in% names(mask_attrs)) {
        texts <- c(texts, as.character(mask_attrs[["Text"]]))
      }
    }
  }

  texts <- clean_text(texts)
  unique(texts[!is.na(texts) & nzchar(texts)])
}

# GeoMx SegmentDisplayName is "<slide> | <roi> | <segment>". Only the trailing
# field corresponds to the OME-TIFF mask Text, so pipe-delimited values are
# reduced to their last component. Bare segment names pass through untouched.
extract_overlay_segment_text <- function(x) {
  x <- clean_text(x)
  x[!nzchar(x)] <- NA_character_
  x <- sub("(?i)-aoi-.*$", "", x, perl = TRUE)

  has_pipe <- !is.na(x) & grepl("|", x, fixed = TRUE)
  if (any(has_pipe)) {
    x[has_pipe] <- vapply(
      strsplit(x[has_pipe], "|", fixed = TRUE),
      function(parts) {
        parts <- clean_text(parts)
        parts <- parts[nzchar(parts)]
        if (length(parts) == 0) NA_character_ else parts[[length(parts)]]
      },
      character(1)
    )
  }

  x <- clean_text(x)
  x[!nzchar(x)] <- NA_character_
  x
}

choose_best_roi_column <- function(td, idx, tif) {
  pr <- as.data.frame(Biobase::pData(Biobase::protocolData(td)))[idx, , drop = FALSE]
  pd <- as.data.frame(Biobase::pData(td))[idx, , drop = FALSE]
  tif_roi_labels <- get_tiff_roi_labels(tif)
  tif_roi_pad <- pad3(normalize_roi_int(tif_roi_labels))
  tif_is_text <- roi_labels_are_text(tif_roi_labels)
  tif_roi_canon <- canon(tif_roi_labels)

  candidates <- list()

  for (nm in overlay_roi_candidate_columns(colnames(pr))) {
    candidates[[paste0("protocolData::", nm)]] <- as.character(pr[[nm]])
  }
  for (nm in overlay_roi_candidate_columns(colnames(pd))) {
    candidates[[paste0("pData::", nm)]] <- as.character(pd[[nm]])
  }

  if (length(candidates) == 0) {
    return(NULL)
  }

  score_one <- function(x) {
    x_canon <- canon(x)
    text_hits <- sum(nzchar(x_canon) & x_canon %in% tif_roi_canon)
    if (isTRUE(tif_is_text)) {
      return(text_hits)
    }
    x_pad <- pad3(normalize_roi_int(x))
    max(text_hits, sum(!is.na(x_pad) & x_pad %in% tif_roi_pad))
  }

  scores <- vapply(candidates, score_one, numeric(1))
  best_name <- names(scores)[which.max(scores)]
  best_score <- max(scores)
  if (!is.finite(best_score) || best_score <= 0) {
    return(NULL)
  }

  list(source = best_name, raw = candidates[[best_name]], score = best_score)
}

choose_best_segment_column <- function(td, idx, tif = NULL) {
  pr <- as.data.frame(Biobase::pData(Biobase::protocolData(td)))[idx, , drop = FALSE]
  pd <- as.data.frame(Biobase::pData(td))[idx, , drop = FALSE]

  # SegmentLabel / segment hold the bare segment name and match the mask Text
  # directly; aoi / SegmentDisplayName need the pipe-delimited prefix stripped.
  candidate_cols <- c(
    "SegmentLabel", "segment", "Segment",
    "aoi", "AOI", "SegmentDisplayName"
  )
  candidates <- list()

  for (nm in intersect(candidate_cols, colnames(pr))) {
    candidates[[paste0("protocolData::", nm)]] <- as.character(pr[[nm]])
  }
  for (nm in intersect(candidate_cols, colnames(pd))) {
    candidates[[paste0("pData::", nm)]] <- as.character(pd[[nm]])
  }

  if (length(candidates) == 0) {
    return(NULL)
  }

  mask_texts <- if (!is.null(tif)) get_tiff_mask_texts(tif) else character(0)
  mask_canon <- canon(mask_texts)

  # Prefer the column whose values actually appear as mask Text in the OME-TIFF.
  # annotMatching compares those two strings, so a column that merely looks
  # populated (for example a display name) is not good enough.
  score_match <- function(x) {
    seg_txt <- extract_overlay_segment_text(x)
    sum(!is.na(seg_txt) & canon(seg_txt) %in% mask_canon)
  }

  score_filled <- function(x) {
    seg_txt <- extract_overlay_segment_text(x)
    sum(!is.na(seg_txt) & nzchar(seg_txt))
  }

  if (length(mask_canon) > 0) {
    scores <- vapply(candidates, score_match, numeric(1))
    if (max(scores) > 0) {
      best_name <- names(scores)[which.max(scores)]
      return(list(
        source = best_name,
        raw = candidates[[best_name]],
        score = max(scores),
        matched_mask_text = TRUE
      ))
    }
  }

  # No column lined up with the mask Text (or the TIFF exposed none). Fall back
  # to the most populated column so downstream code can still report a mismatch.
  scores <- vapply(candidates, score_filled, numeric(1))
  best_name <- names(scores)[which.max(scores)]
  best_score <- max(scores)
  if (!is.finite(best_score) || best_score <= 0) {
    return(NULL)
  }

  list(
    source = best_name,
    raw = candidates[[best_name]],
    score = best_score,
    matched_mask_text = FALSE
  )
}

make_overlay_labworksheet_df <- function(td, idx, slide_name, tif) {
  sample_id <- sub("\\.dcc$", "", colnames(td)[idx], ignore.case = TRUE)
  best_roi <- choose_best_roi_column(td, idx, tif)
  if (is.null(best_roi)) {
    return(NULL)
  }

  best_seg <- choose_best_segment_column(td, idx, tif)
  segment_text <- if (!is.null(best_seg)) extract_overlay_segment_text(best_seg$raw) else rep(NA_character_, length(sample_id))

  # When the scan uses a single segmentation for every mask (for example every
  # Mask Text is "Full ROI"), the segment name is unambiguous and can be taken
  # from the image itself. This keeps the overlay working when the annotation
  # has no column matching the mask Text, which is the most common cause of
  # "No matched AOIs were found". Multi-segment scans are left alone: there the
  # annotation must say which AOI belongs to which segment.
  mask_texts <- get_tiff_mask_texts(tif)
  if (length(mask_texts) == 1L) {
    seg_ok <- !is.na(segment_text) & nzchar(segment_text) &
      canon(segment_text) %in% canon(mask_texts)
    if (!any(seg_ok)) {
      segment_text <- rep(mask_texts[[1]], length(sample_id))
    }
  }

  tif_roi_labels <- get_tiff_roi_labels(tif)
  tif_roi_pad <- pad3(normalize_roi_int(tif_roi_labels))
  anno_roi_pad <- pad3(normalize_roi_int(best_roi$raw))
  tif_lookup <- setNames(tif_roi_labels, tif_roi_pad)

  if (isTRUE(roi_labels_are_text(tif_roi_labels))) {
    # Free-text ROI names: digits are not unique, so match the whole name only.
    matched_roi <- tif_roi_labels[match(canon(best_roi$raw), canon(tif_roi_labels))]
  } else {
    matched_roi <- tif_lookup[anno_roi_pad]
  }
  matched_ok <- !is.na(matched_roi) & nzchar(matched_roi)

  if (any(!matched_ok)) {
    anno_clean <- canon(best_roi$raw[!matched_ok])
    tif_clean <- canon(tif_roi_labels)
    exact_idx <- match(anno_clean, tif_clean)
    matched_roi[!matched_ok] <- tif_roi_labels[exact_idx]
    matched_ok <- !is.na(matched_roi) & nzchar(matched_roi)
  }

  matched_ok <- matched_ok & !is.na(segment_text) & nzchar(segment_text)
  if (!any(matched_ok)) {
    return(NULL)
  }

  data.frame(
    SlideName = as.character(slide_name)[1],
    ROI = as.character(unname(matched_roi[matched_ok])),
    Sample_ID = as.character(sample_id[matched_ok]),
    segment = as.character(segment_text[matched_ok]),
    stringsAsFactors = FALSE
  )
}

write_overlay_labworksheet <- function(df, outfile) {
  df <- unique(df[, c("SlideName", "ROI", "Sample_ID", "segment"), drop = FALSE])
  lines <- c(
    "Annotations",
    paste(colnames(df), collapse = "\t"),
    apply(df, 1, function(r) paste(r, collapse = "\t"))
  )
  writeLines(lines, con = outfile, useBytes = TRUE)
  invisible(outfile)
}

overlay_res_candidates <- function(tif, preferred = c(1L, 2L, 3L, 4L, 5L, 6L), fallback = 8L) {
  max_valid <- suppressWarnings(as.integer(tryCatch(checkValidRes(tif), error = function(e) NA_integer_)))
  if (!is.finite(max_valid) || is.na(max_valid) || max_valid < 1L) {
    return(unique(c(preferred, fallback)))
  }
  valid_range <- seq_len(max_valid)
  preferred <- preferred[preferred %in% valid_range]
  if (length(preferred) == 0) {
    preferred <- valid_range
  }
  unique(c(preferred, setdiff(valid_range, preferred)))
}

pick_overlay_res <- function(tif, preferred = c(1L, 2L, 3L, 4L, 5L, 6L), fallback = 8L) {
  overlay_res_candidates(tif, preferred = preferred, fallback = fallback)[1]
}

add_overlay_image_best_res <- function(overlay, tif, preferred = c(1L, 2L, 3L, 4L, 5L, 6L), fallback = 8L) {
  res_candidates <- overlay_res_candidates(tif, preferred = preferred, fallback = fallback)
  for (res_i in res_candidates) {
    ov_try <- tryCatch(
      suppressWarnings(addImageOmeTiff(overlay = overlay, ometiff = tif, res = res_i)),
      error = function(e) NULL
    )
    if (!is.null(ov_try)) {
      return(ov_try)
    }
  }
  NULL
}

lookup_uploaded_ome_file <- function(ome_paths, candidate_name) {
  if (length(ome_paths) == 0) {
    return(NA_character_)
  }

  basename_clean <- canon(strip_tiff_suffix(basename(ome_paths)))
  candidate_clean <- canon(strip_tiff_suffix(candidate_name))
  hit <- ome_paths[basename_clean == candidate_clean]
  if (length(hit) > 0) {
    return(hit[1])
  }

  hit <- ome_paths[grepl(tolower(candidate_name), tolower(basename(ome_paths)), fixed = TRUE)]
  if (length(hit) > 0) {
    return(hit[1])
  }

  NA_character_
}

lookup_ome_files_by_slide_name <- function(ome_paths, slide_id) {
  if (length(ome_paths) == 0 || is.null(slide_id) || !nzchar(as.character(slide_id)[1])) {
    return(character())
  }

  key <- canon(slide_id)
  hits <- ome_paths[vapply(ome_paths, function(path_i) {
    tif_name <- tryCatch(get_tif_slide_name(path_i), error = function(e) NA_character_)
    !is.na(tif_name) && identical(canon(tif_name), key)
  }, logical(1))]

  hits[file.exists(hits)]
}

dedupe_overlay_paths <- function(paths) {
  paths <- as.character(paths %||% character())
  paths <- paths[file.exists(paths)]
  if (length(paths) == 0) {
    return(character())
  }

  norm_paths <- vapply(paths, function(p) {
    tolower(normalizePath(p, winslash = "/", mustWork = FALSE))
  }, character(1))

  paths[!duplicated(norm_paths)]
}

make_unique_overlay_job_names <- function(slide_i, tif_hits) {
  tif_hits <- as.character(tif_hits %||% character())
  if (length(tif_hits) == 0) {
    return(character())
  }

  if (length(tif_hits) == 1) {
    return(slide_i)
  }

  suffixes <- vapply(tif_hits, function(tif_i) {
    strip_tiff_suffix(basename(tif_i))
  }, character(1))
  suffixes <- make.unique(suffixes, sep = "__dup")
  paste0(slide_i, "__", suffixes)
}

get_tifs_for_slide <- function(slide_id, ome_dir, tif_key, manual_ometiff_map, ome_paths) {
  key <- canon(slide_id)
  hits <- character()

  manual_entries <- manual_ometiff_map[names(manual_ometiff_map) %in% slide_id]
  manual_names <- clean_text(unname(unlist(manual_entries %||% list(), use.names = FALSE)))
  manual_names <- unique(manual_names[!is.na(manual_names) & nzchar(manual_names)])
  if (length(manual_names) > 0) {
    manual_hits <- unlist(lapply(manual_names, function(manual_name) {
      hit <- lookup_uploaded_ome_file(ome_paths, manual_name)
      if (!is.na(hit) && file.exists(hit)) {
        return(hit)
      }
      manual2 <- file.path(ome_dir, manual_name)
      if (file.exists(manual2)) {
        return(manual2)
      }
      character()
    }), use.names = FALSE)
    return(dedupe_overlay_paths(manual_hits))
  }

  if (key %in% names(tif_key)) {
    direct <- unname(tif_key[key])
    if (!is.na(direct) && file.exists(direct)) {
      hits <- c(hits, direct)
    }
  }

  embedded_hits <- lookup_ome_files_by_slide_name(ome_paths, slide_id)
  if (length(embedded_hits) > 0) {
    hits <- c(hits, embedded_hits)
  }

  if (length(ome_paths) > 0) {
    basename_clean <- canon(strip_tiff_suffix(basename(ome_paths)))
    fuzzy_hits <- ome_paths[grepl(key, basename_clean, fixed = TRUE)]
    hits <- c(hits, fuzzy_hits[file.exists(fuzzy_hits)])
  }

  dedupe_overlay_paths(hits)
}

make_overlay_jobs <- function(td_overlay, pd_overlay, slide_i, ome_dir, tif_key, manual_ometiff_map, ome_paths) {
  idx_slide <- pd_overlay$slide_id == slide_i
  idx_slide[is.na(idx_slide)] <- FALSE
  if (!any(idx_slide)) {
    return(list())
  }

  if (slide_i != "800 AR") {
    tif_hits <- get_tifs_for_slide(slide_i, ome_dir, tif_key, manual_ometiff_map, ome_paths)
    tif_hits <- tif_hits[file.exists(tif_hits)]
    if (length(tif_hits) == 0) {
      return(list())
    }
    job_names <- make_unique_overlay_job_names(slide_i, tif_hits)

    return(lapply(seq_along(tif_hits), function(i) {
      tif_i <- tif_hits[i]
      job_name <- job_names[i]
      list(job_name = job_name, tif = tif_i, idx = idx_slide)
    }))
  }

  pr_all <- as.data.frame(Biobase::pData(Biobase::protocolData(td_overlay)), stringsAsFactors = FALSE)
  pr_sub <- pr_all[idx_slide, , drop = FALSE]

  roi_raw <- NULL
  for (nm in c("roi", "ROI", "aoi", "AOI")) {
    if (nm %in% colnames(pr_sub)) {
      roi_raw <- pr_sub[[nm]]
      break
    }
  }
  if (is.null(roi_raw)) {
    return(list())
  }

  roi_int <- suppressWarnings(as.integer(gsub("\\D", "", as.character(roi_raw))))
  idx_1_5 <- idx_slide
  idx_1_5[idx_slide] <- !is.na(roi_int) & roi_int >= 1 & roi_int <= 5
  idx_6_8 <- idx_slide
  idx_6_8[idx_slide] <- !is.na(roi_int) & roi_int >= 6 & roi_int <= 8

  jobs <- list()
  tif_1_5 <- lookup_uploaded_ome_file(ome_paths, "800 AR Collection.ome.tiff")
  if (!is.na(tif_1_5) && file.exists(tif_1_5) && any(idx_1_5)) {
    jobs[[length(jobs) + 1]] <- list(job_name = "800 AR_ROI_1_5", tif = tif_1_5, idx = idx_1_5)
  }

  tif_6_8 <- lookup_uploaded_ome_file(ome_paths, "800 AR.ome.tiff")
  if (!is.na(tif_6_8) && file.exists(tif_6_8) && any(idx_6_8)) {
    jobs[[length(jobs) + 1]] <- list(job_name = "800 AR_ROI_6_8", tif = tif_6_8, idx = idx_6_8)
  }

  jobs
}

# Annotation columns that can be used to colour an overlay. A column qualifies
# when it is categorical and has at least two but not an unusable number of
# levels, so free-text and per-AOI identifier columns are kept out of the list.
overlay_color_column_choices <- function(target_demoData, max_levels = 30L) {
  pd <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE)
  pr <- tryCatch(
    as.data.frame(Biobase::pData(Biobase::protocolData(target_demoData)), stringsAsFactors = FALSE),
    error = function(e) NULL
  )
  if (is.data.frame(pr) && nrow(pr) == nrow(pd)) {
    pr <- pr[, setdiff(colnames(pr), colnames(pd)), drop = FALSE]
    pd <- cbind(pd, pr)
  }

  usable <- vapply(colnames(pd), function(nm) {
    x <- pd[[nm]]
    if (is.numeric(x) || inherits(x, "Date")) {
      return(FALSE)
    }
    x <- clean_text(as.character(x))
    x <- x[!is.na(x) & nzchar(x)]
    n <- length(unique(x))
    n >= 2L && n <= max_levels
  }, logical(1))

  choices <- colnames(pd)[usable]

  # Surface the standardized annotations first; they are what most users want.
  preferred <- intersect(c("Segment", "group", "slide_id"), choices)
  unique(c(preferred, setdiff(choices, preferred)))
}

overlay_default_color_columns <- function(target_demoData) {
  choices <- overlay_color_column_choices(target_demoData)
  intersect(c("Segment", "group"), choices)
}

run_spatial_overlay_pipeline <- function(
    target_demoData,
    ome_paths,
    hi_res = TRUE,
    preferred_res = 1L,
    scale_bar_width = 0.5,
    text_distance = 130,
    manual_ometiff_map = NULL,
    color_by = NULL
) {
  ome_paths <- dedupe_overlay_paths(ome_paths)
  if (length(ome_paths) == 0) {
    return(list(tables = list(), plots = list()))
  }

  options(java.parameters = "-Xmx8g")
  load_stage_packages("overlay")
  patch_parse_overlay_attrs()

  td_overlay <- target_demoData
  pd_overlay <- as.data.frame(Biobase::pData(td_overlay), stringsAsFactors = FALSE)
  pd_overlay$slide_id <- clean_text(pd_overlay$slide_id)
  pd_overlay$group <- clean_text(pd_overlay$group)
  pd_overlay$Segment <- clean_text(pd_overlay$Segment)
  Biobase::pData(td_overlay) <- pd_overlay

  ome_dir <- dirname(ome_paths[1])
  tif_key <- setNames(
    ome_paths,
    canon(strip_tiff_suffix(basename(ome_paths)))
  )
  manual_ometiff_defaults <- list(
    "102AR" = "102AR.ome.tiff",
    "140AR" = "140AR.ome.tiff",
    "142AR" = "142AR.ome.tiff",
    "714 AR" = "714 AR.ome.tiff",
    "969 AR" = "969 AR Collection.ome.tiff"
  )
  manual_input <- manual_ometiff_map %||% list()
  if (!is.list(manual_input)) {
    manual_input <- as.list(manual_input)
  }
  manual_input <- lapply(manual_input, function(x) {
    x <- clean_text(as.character(x %||% character()))
    unique(x[!is.na(x) & nzchar(x)])
  })
  manual_ometiff_map <- manual_ometiff_defaults
  if (length(manual_input) > 0) {
    manual_ometiff_map[names(manual_input)] <- manual_input
  }

  slides_to_plot <- unique(pd_overlay$slide_id)
  slides_to_plot <- slides_to_plot[!is.na(slides_to_plot) & nzchar(slides_to_plot)]
  slides_to_plot <- setdiff(slides_to_plot, "No Template Control")

  sample_ids_overlay <- sub("\\.dcc$", "", colnames(td_overlay), ignore.case = TRUE)

  # Resolve the colour-by selection. At most two columns are honoured; a third
  # would make the combined legend unreadable.
  color_by <- clean_text(as.character(color_by %||% character()))
  color_by <- unique(color_by[!is.na(color_by) & nzchar(color_by)])
  color_by <- intersect(color_by, colnames(pd_overlay))
  if (length(color_by) == 0) {
    color_by <- overlay_default_color_columns(td_overlay)
  }
  if (length(color_by) == 0) {
    color_by <- intersect("Segment", colnames(pd_overlay))
  }
  color_by <- utils::head(color_by, 2L)

  column_values <- lapply(color_by, function(nm) {
    v <- clean_text(as.character(pd_overlay[[nm]]))
    v[is.na(v) | !nzchar(v)] <- NA_character_
    v
  })
  names(column_values) <- color_by

  # Two columns carrying the same value for every AOI would produce three
  # identical figures, so the duplicate and the combination are dropped.
  if (length(color_by) == 2L) {
    a <- column_values[[1]]
    b <- column_values[[2]]
    same <- !all(is.na(a)) && !all(is.na(b)) &&
      isTRUE(all(canon(a) == canon(b), na.rm = TRUE)) &&
      identical(which(is.na(a)), which(is.na(b)))
    if (isTRUE(same)) {
      color_by <- color_by[1]
      column_values <- column_values[1]
    }
  }

  # One plotting factor per selected column, plus the combination when two
  # distinct columns are in play.
  factor_specs <- lapply(color_by, function(nm) {
    list(
      label = nm,
      factor_name = paste0("colorby_", safe_name(nm)),
      values = setNames(column_values[[nm]], sample_ids_overlay)
    )
  })

  if (length(color_by) == 2L) {
    combined_label <- paste(color_by, collapse = " + ")
    factor_specs[[length(factor_specs) + 1L]] <- list(
      label = combined_label,
      factor_name = paste0("colorby_", safe_name(combined_label)),
      values = setNames(
        paste(column_values[[1]], column_values[[2]], sep = " | "),
        sample_ids_overlay
      )
    )
  }

  plot_entries <- list()
  overlay_summary <- list()
  overlay_annotations <- list()
  overlay_failures <- list()
  record_overlay_failure <- function(job, tif, stage, error) {
    overlay_failures[[length(overlay_failures) + 1L]] <<- data.frame(
      Job = as.character(job),
      OME_TIFF = basename(as.character(tif)),
      Stage = as.character(stage),
      Error = conditionMessage(error),
      stringsAsFactors = FALSE
    )
    invisible(NULL)
  }
  preferred_res <- as.integer(preferred_res %||% 6L)
  if (!is.finite(preferred_res) || preferred_res < 1L) {
    preferred_res <- 6L
  }
  preferred_res <- unique(c(preferred_res, 6L, 5L, 4L, 3L, 2L, 1L))

  for (slide_i in slides_to_plot) {
    jobs_i <- make_overlay_jobs(
      td_overlay = td_overlay,
      pd_overlay = pd_overlay,
      slide_i = slide_i,
      ome_dir = ome_dir,
      tif_key = tif_key,
      manual_ometiff_map = manual_ometiff_map,
      ome_paths = ome_paths
    )

    if (length(jobs_i) == 0) {
      next
    }

    for (job in jobs_i) {
      tif_i <- job$tif
      idx_i <- job$idx
      job_name <- job$job_name

      slide_name_from_tif <- as.character(get_tif_slide_name(tif_i))[1]
      ann_df <- make_overlay_labworksheet_df(td_overlay, idx_i, slide_name_from_tif, tif_i)
      if (is.null(ann_df) || nrow(ann_df) == 0) {
        next
      }

      lab_file <- tempfile(pattern = safe_name(job_name), fileext = "_labworksheet.txt")
      write_overlay_labworksheet(ann_df, lab_file)
      res_i <- pick_overlay_res(tif_i, preferred = preferred_res)

      ov_i <- tryCatch(
        readSpatialOverlay(
          ometiff = tif_i,
          annots = lab_file,
          slideName = slide_name_from_tif,
          image = FALSE,
          res = res_i,
          saveFile = FALSE,
          outline = TRUE,
          roiCol = "ROI",
          slideCol = "SlideName",
          segCol = "segment"
        ),
        error = function(e) {
          record_overlay_failure(job_name, tif_i, "Read spatial overlay", e)
          NULL
        }
      )
      if (is.null(ov_i)) {
        next
      }

      image_ok <- FALSE
      ov_img <- add_overlay_image_best_res(ov_i, tif_i, preferred = preferred_res)
      if (!is.null(ov_img)) {
        ov_i <- ov_img
        image_ok <- TRUE
      }

      # One plot per colour-by selection, in the order the user chose them, with
      # the combined plot last. A failure on one colouring no longer prevents
      # the others from being produced.
      plot_tag <- paste0(job_name, " [", basename(tif_i), "]")
      produced <- character(0)

      for (spec in factor_specs) {
        ov_spec <- tryCatch(
          addPlottingFactor(
            overlay = ov_i,
            annots = spec$values,
            plottingFactor = spec$factor_name
          ),
          error = function(e) {
            record_overlay_failure(
              job_name, tif_i, paste0("Add '", spec$label, "' annotation"), e
            )
            NULL
          }
        )
        if (is.null(ov_spec)) {
          next
        }

        p_spec <- tryCatch(
          plotSpatialOverlay(
            overlay = ov_spec,
            colorBy = spec$factor_name,
            image = image_ok,
            fluorLegend = FALSE,
            hiRes = hi_res && image_ok,
            corner = "topcenter",
            scaleBarWidth = scale_bar_width,
            textDistance = text_distance
          ),
          error = function(e) {
            record_overlay_failure(
              job_name, tif_i, paste0("Plot '", spec$label, "' overlay"), e
            )
            NULL
          }
        )
        if (is.null(p_spec)) {
          next
        }

        produced <- c(produced, spec$label)
        local({
          plot_name <- paste0("Overlay: ", plot_tag, " (", spec$label, ")")
          plot_local <- p_spec
          plot_entries[[plot_name]] <<- make_frozen_plot_entry(
            function() print(plot_local),
            width = 16, height = 22, label = plot_name
          )
        })
      }

      grp <- unique(pd_overlay$group[idx_i])
      grp <- grp[!is.na(grp) & nzchar(grp)]
      grp_out <- if (length(grp) == 1) grp[1] else "Mixed"

      overlay_summary[[length(overlay_summary) + 1]] <- data.frame(
        Job = job_name,
        Slide = slide_i,
        Group = grp_out,
        OME_TIFF = basename(tif_i),
        PreferredRes = preferred_res[1],
        ReadRes = res_i,
        HiRes = hi_res,
        Matched_AOIs = nrow(ann_df),
        Color_By = paste(color_by, collapse = ", "),
        Color_By_Levels = paste(
          vapply(
            color_by,
            function(nm) length(unique(stats::na.omit(column_values[[nm]][idx_i]))),
            numeric(1)
          ),
          collapse = ", "
        ),
        Plots_Produced = if (length(produced) > 0) paste(produced, collapse = ", ") else "none",
        stringsAsFactors = FALSE
      )

      overlay_annotations[[length(overlay_annotations) + 1]] <- data.frame(
        Job = job_name,
        OME_TIFF = basename(tif_i),
        ann_df,
        stringsAsFactors = FALSE
      )
    }
  }

  overlay_summary_df <- if (length(overlay_summary) > 0) do.call(rbind, overlay_summary) else data.frame()
  overlay_annotations_df <- if (length(overlay_annotations) > 0) do.call(rbind, overlay_annotations) else data.frame()
  # A bare data.frame() has zero columns as well as zero rows, which DT renders
  # as nothing at all. Keeping the column names means a clean run still shows a
  # proper table with "No data available", instead of a blank panel that looks
  # like the table failed to load.
  overlay_failures_df <- if (length(overlay_failures) > 0) {
    do.call(rbind, overlay_failures)
  } else {
    data.frame(
      Job = character(0),
      OME_TIFF = character(0),
      Stage = character(0),
      Error = character(0),
      stringsAsFactors = FALSE
    )
  }

  if (length(plot_entries) == 0) {
    if (nrow(overlay_failures_df) > 0) {
      first_failure <- overlay_failures_df[1, , drop = FALSE]
      stop(
        "Spatial overlay produced no plots. ", first_failure$Stage, " failed for ",
        first_failure$Job, " (", first_failure$OME_TIFF, "): ", first_failure$Error,
        call. = FALSE
      )
    }
    stop(
      "Spatial overlay produced no plots because no AOIs could be matched to the supplied OME-TIFF files. ",
      "Check the slide-to-image mapping and ROI/segment annotation columns.",
      call. = FALSE
    )
  }

  list(
    tables = list(
      "Overlay Summary" = overlay_summary_df,
      "Overlay Matched AOIs" = overlay_annotations_df,
      "Overlay Warnings" = overlay_failures_df
    ),
    plots = plot_entries
  )
}
