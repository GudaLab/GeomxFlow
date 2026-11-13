build_sankey_plot <- function(annotation_df, columns) {
  load_stage_packages("setup")

  columns <- unique(columns[columns %in% colnames(annotation_df)])
  if (length(columns) < 2) {
    stop("Please choose at least two annotation columns for the Sankey plot.", call. = FALSE)
  }

  plot_df <- annotation_df[, columns, drop = FALSE]
  plot_df[] <- lapply(plot_df, function(x) {
    x <- clean_text(x)
    x[is.na(x) | !nzchar(x)] <- "Missing"
    x
  })

  count_df <- dplyr::count(plot_df, dplyr::across(dplyr::everything()), name = "Freq")

  axis_map <- stats::setNames(lapply(columns, as.name), paste0("axis", seq_along(columns)))
  base_map <- do.call(ggplot2::aes, c(list(y = quote(Freq)), axis_map))
  fill_map <- do.call(ggplot2::aes, list(fill = as.name(columns[1])))

  static_plot <- ggplot2::ggplot(count_df, base_map) +
    ggalluvial::geom_alluvium(
      fill_map,
      width = 0.22,
      alpha = 0.72,
      knot.pos = 0.35,
      color = "grey82"
    ) +
    ggalluvial::geom_stratum(
      width = 0.22,
      fill = "#eef4fb",
      color = "#6b7785"
    ) +
    ggplot2::geom_text(
      stat = "stratum",
      ggplot2::aes(label = after_stat(stratum)),
      size = 4.2,
      color = "#1f2933"
    ) +
    ggplot2::scale_x_discrete(limits = columns, expand = c(0.08, 0.02)) +
    ggplot2::labs(
      title = "Annotation Sankey",
      subtitle = paste(columns, collapse = " -> "),
      x = NULL,
      y = "Count"
    ) +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(color = "#44525f")
    )

  list(
    table = count_df[, c(columns, "Freq"), drop = FALSE],
    plot = make_plot_entry(function() print(static_plot), width = 12, height = 7)
  )
}

standardize_geomx_metadata <- function(demoData, slide_col, group_col, segment_col) {
  pd <- as.data.frame(Biobase::pData(demoData), stringsAsFactors = FALSE, check.names = FALSE)

  req_cols <- c(slide_col, group_col, segment_col)
  missing <- setdiff(req_cols, colnames(pd))
  if (length(missing) > 0) {
    stop(
      "Missing required annotation columns for GeoMx analysis: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }

  pd$slide_id <- clean_text(pd[[slide_col]])
  pd$group <- clean_text(pd[[group_col]])
  pd$Segment <- clean_text(pd[[segment_col]])

  segment_present <- unique(pd$Segment[!is.na(pd$Segment) & nzchar(pd$Segment)])
  segment_pref <- c(
    "SMA/GFP (+)", "CD31/GPF (+)", "GPF/SMA (+)",
    "GFP/CD31 (+)", "GFP/SMA (+)", "CD31/GFP (+)"
  )
  segment_levels <- c(segment_pref[segment_pref %in% segment_present], setdiff(segment_present, segment_pref))

  group_present <- unique(pd$group[!is.na(pd$group) & nzchar(pd$group)])
  group_pref <- c("Control", "Treatment")
  group_levels <- c(group_pref[group_pref %in% group_present], setdiff(group_present, group_pref))

  pd$group <- factor(pd$group, levels = group_levels)
  pd$Segment <- factor(pd$Segment, levels = segment_levels)
  pd$slide <- factor(pd$slide_id)

  seg_upper <- toupper(as.character(pd$Segment))
  pd$SegmentClass <- dplyr::case_when(
    grepl("SMA", seg_upper) & grepl("GFP|GPF", seg_upper) ~ "SMA_GFP_pos",
    grepl("CD31", seg_upper) & grepl("GFP|GPF", seg_upper) ~ "CD31_GFP_pos",
    TRUE ~ "Other"
  )
  pd$SegmentClass <- factor(pd$SegmentClass, levels = c("SMA_GFP_pos", "CD31_GFP_pos", "Other"))

  Biobase::pData(demoData) <- pd

  list(
    data = demoData,
    metadata = pd,
    group_levels = group_levels,
    segment_levels = segment_levels
  )
}

peek_file_text <- function(path, max_bytes = 200000L) {
  finfo <- tryCatch(file.info(path), error = function(e) NULL)
  file_size <- if (!is.null(finfo) && nrow(finfo) > 0) finfo$size[[1]] else NA_real_
  nchars <- if (is.finite(file_size)) min(as.integer(file_size), as.integer(max_bytes)) else as.integer(max_bytes)
  if (!is.finite(nchars) || nchars <= 0) {
    return("")
  }

  tryCatch(readChar(path, nchars = nchars, useBytes = TRUE), error = function(e) "")
}

detect_pkc_organism <- function(pkc_files) {
  pkc_files <- unique(as.character(pkc_files %||% character()))
  pkc_files <- pkc_files[file.exists(pkc_files)]
  if (length(pkc_files) == 0) {
    return(NA_character_)
  }

  pattern_map <- list(
    human = c(
      "homo sapiens", "human", "rna-ngs human", "ngs human", "wta human",
      "whole transcriptome atlas human", "cta human", "org.hs.eg.db"
    ),
    mouse = c(
      "mus musculus", "mouse", "rna-ngs mouse", "ngs mouse", "wta mouse",
      "whole transcriptome atlas mouse", "cta mouse", "org.mm.eg.db"
    )
  )

  score <- c(human = 0L, mouse = 0L)
  for (pkc_file in pkc_files) {
    scan_text <- tolower(paste(basename(pkc_file), peek_file_text(pkc_file), collapse = " "))
    for (org_name in names(pattern_map)) {
      score[[org_name]] <- score[[org_name]] + sum(vapply(
        pattern_map[[org_name]],
        function(pattern) grepl(pattern, scan_text, fixed = TRUE),
        logical(1)
      ))
    }
  }

  if (all(score == 0L)) {
    return(NA_character_)
  }

  names(score)[which.max(score)][1]
}

run_geomx_import <- function(staged, import_config, meta_config) {
  load_stage_packages("geomx")

  demoData <- GeomxTools::readNanoStringGeoMxSet(
    dccFiles = staged$dcc_files,
    pkcFiles = staged$pkc_files,
    phenoDataFile = staged$annotation_path,
    phenoDataSheet = import_config$sheet,
    phenoDataDccColName = import_config$phenoDataDccColName,
    protocolDataColNames = import_config$protocolDataColNames,
    experimentDataColNames = import_config$experimentDataColNames
  )

  standardized <- standardize_geomx_metadata(
    demoData = demoData,
    slide_col = meta_config$slide_col,
    group_col = meta_config$group_col,
    segment_col = meta_config$segment_col
  )

  demoData <- standardized$data
  pd <- standardized$metadata

  import_summary <- data.frame(
    Metric = c(
      "DCC files", "PKC files", "GeoMx features", "GeoMx samples",
      "Slides", "Groups", "Segments"
    ),
    Value = c(
      length(staged$dcc_files),
      length(staged$pkc_files),
      nrow(demoData),
      ncol(demoData),
      dplyr::n_distinct(pd$slide_id),
      dplyr::n_distinct(pd$group),
      dplyr::n_distinct(pd$Segment)
    ),
    stringsAsFactors = FALSE
  )

  sample_overview <- dplyr::count(pd, slide_id, group, Segment, name = "Count")
  metadata_preview <- utils::head(pd, 200)

  pkcs <- Biobase::annotation(demoData)
  modules <- data.frame(
    PKC = pkcs,
    Module = gsub("\\.pkc$", "", pkcs, ignore.case = TRUE),
    stringsAsFactors = FALSE
  )
  detected_organism <- detect_pkc_organism(staged$pkc_files)
  if (is.na(detected_organism)) {
    detected_organism <- "unknown"
  }
  import_summary <- rbind(
    import_summary,
    data.frame(Metric = "Detected organism", Value = detected_organism, stringsAsFactors = FALSE)
  )

  list(
    data = demoData,
    metadata = pd,
    detected_organism = detected_organism,
    tables = list(
      "Import Summary" = import_summary,
      "Imported Metadata Preview" = metadata_preview,
      "Imported Sample Overview" = sample_overview,
      "Imported Modules" = modules
    ),
    config = list(import = import_config, meta = meta_config)
  )
}

flatten_col <- function(x) {
  repeat {
    if (is.null(x)) {
      return(NULL)
    }

    if (is.data.frame(x)) {
      if (ncol(x) == 0) {
        return(NULL)
      }
      x <- x[[1]]
      next
    }

    if (is.matrix(x)) {
      if (ncol(x) == 0) {
        return(NULL)
      }
      x <- x[, 1]
      next
    }

    if (is.list(x) && !is.atomic(x)) {
      if (length(x) == 0) {
        return(NULL)
      }
      x <- x[[1]]
      next
    }

    break
  }

  x
}

qc_histogram <- function(assay_data, annotation, fill_by, thr = NULL, scale_trans = NULL) {
  assay_data <- as.data.frame(assay_data, check.names = FALSE)

  if (!(annotation %in% colnames(assay_data)) || !(fill_by %in% colnames(assay_data))) {
    return(NULL)
  }

  value_vec <- flatten_col(assay_data[[annotation]])
  fill_vec <- flatten_col(assay_data[[fill_by]])

  if (is.null(value_vec) || is.null(fill_vec)) {
    return(NULL)
  }

  plot_df <- data.frame(
    value = suppressWarnings(as.numeric(as.character(value_vec))),
    fill_group = as.factor(as.character(fill_vec)),
    stringsAsFactors = FALSE
  )

  plot_df <- plot_df[!is.na(plot_df$value) & !is.na(plot_df$fill_group), , drop = FALSE]
  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = value, fill = fill_group)) +
    ggplot2::geom_histogram(bins = 50) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::guides(fill = "none") +
    ggplot2::facet_wrap(~fill_group, nrow = 4) +
    ggplot2::labs(x = annotation, y = "Segments", title = annotation)

  if (!is.null(thr) && is.finite(thr)) {
    p <- p + ggplot2::geom_vline(xintercept = thr, linetype = "dashed", color = "black")
  }

  if (!is.null(scale_trans)) {
    p <- p + ggplot2::scale_x_continuous(trans = scale_trans)
  }

  p
}

default_qc_params <- function() {
  list(
    minSegmentReads = 1000,
    percentTrimmed = 80,
    percentStitched = 80,
    percentAligned = 75,
    percentSaturation = 50,
    minNegativeCount = 1,
    maxNTCCount = 9000,
    minNuclei = 20,
    minArea = 1000
  )
}

safe_ngeo_mean <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  exp(mean(log(pmax(x, 1)), na.rm = TRUE))
}

safe_geo_sd <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) <= 1) {
    return(1)
  }
  exp(stats::sd(log(pmax(x, 1)), na.rm = TRUE))
}

compute_negative_control_stats <- function(demoData) {
  fdat <- as.data.frame(Biobase::fData(demoData), stringsAsFactors = FALSE, check.names = FALSE)
  codeclass_col <- pick1(c("CodeClass", "codeclass", "Code Class"), colnames(fdat))
  if (is.na(codeclass_col)) {
    return(NULL)
  }

  neg_idx <- grepl("negative", as.character(fdat[[codeclass_col]]), ignore.case = TRUE)
  if (!any(neg_idx)) {
    return(NULL)
  }

  module_col <- pick1(c("Module", "module"), colnames(fdat))
  module_vals <- if (!is.na(module_col)) as.character(fdat[[module_col]][neg_idx]) else rep("Negative", sum(neg_idx))
  module_vals[is.na(module_vals) | !nzchar(module_vals)] <- "Negative"

  neg_expr <- Biobase::exprs(demoData)[neg_idx, , drop = FALSE]
  split_idx <- split(seq_len(nrow(neg_expr)), module_vals)

  neg_mean <- lapply(split_idx, function(idx) {
    apply(neg_expr[idx, , drop = FALSE], 2, safe_ngeo_mean)
  })
  neg_sd <- lapply(split_idx, function(idx) {
    apply(neg_expr[idx, , drop = FALSE], 2, safe_geo_sd)
  })

  neg_mean_mat <- do.call(rbind, neg_mean)
  neg_sd_mat <- do.call(rbind, neg_sd)

  if (is.null(dim(neg_mean_mat))) {
    neg_mean_mat <- matrix(neg_mean_mat, nrow = 1, dimnames = list(names(neg_mean), colnames(demoData)))
  }
  if (is.null(dim(neg_sd_mat))) {
    neg_sd_mat <- matrix(neg_sd_mat, nrow = 1, dimnames = list(names(neg_sd), colnames(demoData)))
  }

  neg_mean_mat <- as.matrix(neg_mean_mat)
  neg_sd_mat <- as.matrix(neg_sd_mat)
  rownames(neg_mean_mat) <- names(neg_mean)
  rownames(neg_sd_mat) <- names(neg_sd)
  colnames(neg_mean_mat) <- colnames(demoData)
  colnames(neg_sd_mat) <- colnames(demoData)

  list(mean = neg_mean_mat, sd = neg_sd_mat)
}

ensure_negative_control_columns <- function(demoData) {
  negative_stats <- compute_negative_control_stats(demoData)
  if (is.null(negative_stats) || nrow(negative_stats$mean) == 0) {
    return(list(data = demoData, mean_cols = character(), sd_cols = character()))
  }

  neg_mean_cols <- paste0("NegGeoMean_", safe_name(rownames(negative_stats$mean)))
  neg_sd_cols <- paste0("NegGeoSD_", safe_name(rownames(negative_stats$sd)))

  neg_mean_df <- as.data.frame(t(negative_stats$mean), stringsAsFactors = FALSE, check.names = FALSE)
  neg_sd_df <- as.data.frame(t(negative_stats$sd), stringsAsFactors = FALSE, check.names = FALSE)
  rownames(neg_mean_df) <- colnames(demoData)
  rownames(neg_sd_df) <- colnames(demoData)
  colnames(neg_mean_df) <- neg_mean_cols
  colnames(neg_sd_df) <- neg_sd_cols

  pd_tmp <- as.data.frame(Biobase::pData(demoData), stringsAsFactors = FALSE, check.names = FALSE)
  sample_keys <- colnames(demoData)
  pd_tmp[, neg_mean_cols] <- neg_mean_df[sample_keys, , drop = FALSE]
  pd_tmp[, neg_sd_cols] <- neg_sd_df[sample_keys, , drop = FALSE]
  Biobase::pData(demoData) <- pd_tmp

  list(
    data = demoData,
    mean_cols = neg_mean_cols,
    sd_cols = neg_sd_cols
  )
}

copy_sample_columns <- function(sourceData, targetData, columns) {
  columns <- columns[columns %in% colnames(Biobase::pData(sourceData))]
  if (length(columns) == 0) {
    return(targetData)
  }

  source_pd <- as.data.frame(Biobase::pData(sourceData), stringsAsFactors = FALSE, check.names = FALSE)
  target_pd <- as.data.frame(Biobase::pData(targetData), stringsAsFactors = FALSE, check.names = FALSE)

  source_keys <- colnames(sourceData)
  target_keys <- colnames(targetData)
  match_idx <- match(target_keys, source_keys)

  if (anyNA(match_idx)) {
    source_row_keys <- rownames(source_pd)
    target_row_keys <- rownames(target_pd)
    alt_match <- match(target_row_keys, source_row_keys)
    if (sum(!is.na(alt_match)) > sum(!is.na(match_idx))) {
      match_idx <- alt_match
    }
  }

  if (anyNA(match_idx)) {
    id_col <- pick1(c("sample_id", "Sample_ID", "AOI", "aoi", "ROI", "roi"), colnames(source_pd))
    if (!is.na(id_col) && id_col %in% colnames(target_pd)) {
      match_idx <- match(clean_text(target_pd[[id_col]]), clean_text(source_pd[[id_col]]))
    }
  }

  target_pd[, columns] <- source_pd[match_idx, columns, drop = FALSE]
  Biobase::pData(targetData) <- target_pd
  targetData
}

assay_element_names <- function(object) {
  unique(c("exprs", Biobase::assayDataElementNames(object)))
}

get_assay_matrix <- function(object, elt = "exprs") {
  if (identical(elt, "exprs")) {
    return(Biobase::exprs(object))
  }

  Biobase::assayDataElement(object, elt)
}

set_assay_matrix <- function(object, elt, value) {
  if (identical(elt, "exprs")) {
    Biobase::exprs(object) <- value
    return(object)
  }

  Biobase::assayDataElementReplace(object, elt, value)
}

apply_assay_matrix <- function(object, MARGIN, FUN, elt = "exprs", ...) {
  apply(get_assay_matrix(object, elt = elt), MARGIN, FUN, ...)
}

ensure_log_assay <- function(object, source_elt = "q_norm", target_elt = "log_q", base = 2, overwrite = FALSE) {
  if (!(source_elt %in% assay_element_names(object))) {
    stop("The normalized assay '", source_elt, "' is missing.", call. = FALSE)
  }

  if (isTRUE(overwrite) || !(target_elt %in% assay_element_names(object))) {
    log_mat <- log(pmax(get_assay_matrix(object, elt = source_elt), 1), base = base)
    object <- set_assay_matrix(object, elt = target_elt, value = log_mat)
  }

  object
}

normalize_batch_correction_method <- function(method = "none") {
  method <- tolower(clean_text(method %||% "none"))
  aliases <- c(
    none = "none",
    ruv4 = "ruv4",
    standr = "ruv4"
  )
  key <- gsub("[^a-z0-9]", "", method)
  if (!(key %in% names(aliases))) {
    stop(
      "Unsupported batch-correction method: ", method,
      ". Choose 'none' or 'ruv4'.",
      call. = FALSE
    )
  }
  unname(aliases[[key]])
}

prepare_batch_correction_design <- function(pd, batch_col, preserve_cols = character()) {
  preserve_cols <- unique(clean_text(preserve_cols %||% character()))
  preserve_cols <- preserve_cols[nzchar(preserve_cols) & preserve_cols != batch_col]
  missing_cols <- setdiff(preserve_cols, colnames(pd))
  if (length(missing_cols) > 0) {
    stop(
      "Biological column(s) selected for preservation are missing: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  design_data <- pd[, 0, drop = FALSE]
  used_cols <- character()
  ignored_cols <- character()
  for (column in preserve_cols) {
    values <- pd[[column]]
    if (is.numeric(values) || is.integer(values)) {
      values <- as.numeric(values)
      replacement <- stats::median(values[is.finite(values)], na.rm = TRUE)
      if (!is.finite(replacement)) {
        replacement <- 0
      }
      values[!is.finite(values)] <- replacement
      informative <- length(unique(values)) > 1L
    } else {
      values <- clean_text(values)
      values[is.na(values) | !nzchar(values) | values == "NA"] <- "(Missing)"
      values <- factor(values)
      informative <- nlevels(values) > 1L
    }

    pd[[column]] <- values
    if (isTRUE(informative)) {
      design_data[[column]] <- values
      used_cols <- c(used_cols, column)
    } else {
      ignored_cols <- c(ignored_cols, column)
    }
  }

  design <- if (length(used_cols) > 0) {
    stats::model.matrix(~ ., data = design_data)
  } else {
    matrix(1, nrow = nrow(pd), ncol = 1L, dimnames = list(rownames(pd), "(Intercept)"))
  }

  if (nrow(design) != nrow(pd)) {
    stop("The biological-preservation design does not contain every AOI.", call. = FALSE)
  }
  if (qr(design)$rank >= nrow(design)) {
    stop(
      "The selected biological columns create a saturated design, leaving no residual variation for batch correction.",
      call. = FALSE
    )
  }

  list(pd = pd, design = design, used_cols = used_cols, ignored_cols = ignored_cols)
}

make_batch_correction_pca <- function(before, after, pd, batch_col) {
  before <- as.matrix(before)
  after <- as.matrix(after)
  feature_var <- apply(cbind(before, after), 1, stats::var, na.rm = TRUE)
  keep <- is.finite(feature_var) & feature_var > sqrt(.Machine$double.eps)
  if (sum(keep) < 2L || ncol(before) < 3L) {
    return(NULL)
  }
  ranked <- order(feature_var[keep], decreasing = TRUE)
  feature_names <- names(feature_var[keep])[ranked]
  feature_names <- utils::head(feature_names, 1000L)

  pca_frame <- function(mat, label) {
    sample_mat <- t(mat[feature_names, , drop = FALSE])
    sample_mat[!is.finite(sample_mat)] <- 0
    fit <- stats::prcomp(sample_mat, center = TRUE, scale. = FALSE, rank. = 2)
    variance <- (fit$sdev^2) / sum(fit$sdev^2)
    data.frame(
      Sample = rownames(sample_mat),
      PC1 = fit$x[, 1],
      PC2 = fit$x[, 2],
      Batch = as.character(pd[[batch_col]]),
      Correction = label,
      PC1Variance = variance[[1]],
      PC2Variance = variance[[2]],
      stringsAsFactors = FALSE
    )
  }

  pca_df <- rbind(pca_frame(before, "Before"), pca_frame(after, "After"))
  plot <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = Batch)) +
    ggplot2::geom_point(size = 2.5, alpha = 0.85) +
    ggplot2::facet_wrap(~Correction, scales = "free") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = paste0("Batch-correction diagnostic: ", batch_col),
      subtitle = "PCA computed separately before and after correction",
      color = batch_col
    )

  list(data = pca_df, plot = plot)
}

apply_batch_correction <- function(
    object,
    to_elt = "q_norm",
    log_elt = "log_q",
    method = "none",
    batch_col = "slide_id",
    preserve_cols = c("group", "Segment"),
    ruv4_k = 1L,
    ruv4_ncg = 200L
) {
  method <- normalize_batch_correction_method(method)
  method_label <- c(none = "None", ruv4 = "RUV4 via standR")[[method]]
  empty_result <- list(
    data = object,
    tables = list(
      "Batch Correction Summary" = data.frame(
        Metric = c("Method", "Batch column", "Biological columns preserved"),
        Value = c(method_label, "Not applied", "Not applied"),
        stringsAsFactors = FALSE
      )
    ),
    plots = list(),
    method = method,
    batch_col = batch_col,
    preserve_cols = character()
  )
  if (identical(method, "none")) {
    return(empty_result)
  }

  if (!(to_elt %in% assay_element_names(object)) || !(log_elt %in% assay_element_names(object))) {
    stop("Normalized and log assays must exist before batch correction.", call. = FALSE)
  }
  pd <- as.data.frame(Biobase::pData(object), stringsAsFactors = FALSE)
  if (!(batch_col %in% colnames(pd))) {
    stop("The selected batch column '", batch_col, "' is not present in the AOI metadata.", call. = FALSE)
  }
  batch_values <- clean_text(pd[[batch_col]])
  if (any(is.na(batch_values) | !nzchar(batch_values) | batch_values == "NA")) {
    stop("The selected batch column contains missing values; complete them before correction.", call. = FALSE)
  }
  batch <- droplevels(factor(batch_values))
  if (nlevels(batch) < 2L) {
    stop("Batch correction requires at least two levels in '", batch_col, "'.", call. = FALSE)
  }
  pd[[batch_col]] <- batch

  prepared <- prepare_batch_correction_design(pd, batch_col = batch_col, preserve_cols = preserve_cols)
  pd <- prepared$pd
  Biobase::pData(object) <- pd
  uncorrected_norm <- as.matrix(get_assay_matrix(object, elt = to_elt))
  uncorrected_log <- as.matrix(get_assay_matrix(object, elt = log_elt))
  corrected_log <- NULL
  control_genes <- character()
  unwanted_factors <- data.frame()

  if (!requireNamespace("standR", quietly = TRUE)) {
    stop(
      "RUV4 requires the Bioconductor package 'standR'. Provision it with ",
      "install_app_packages('batch_ruv4') before using this option.",
      call. = FALSE
    )
  }
  load_stage_packages("batch_ruv4")
  if (length(prepared$used_cols) == 0L) {
    stop(
      "RUV4 requires at least one informative biological column to preserve.",
      call. = FALSE
    )
  }
  ruv4_k <- suppressWarnings(as.integer(ruv4_k))
  if (!is.finite(ruv4_k) || ruv4_k < 1L || ruv4_k >= ncol(object)) {
    stop("RUV4 k must be at least 1 and smaller than the number of AOIs.", call. = FALSE)
  }
  ruv4_ncg <- suppressWarnings(as.integer(ruv4_ncg))
  if (!is.finite(ruv4_ncg) || ruv4_ncg < 2L) {
    stop("The number of RUV4 stable control genes must be at least 2.", call. = FALSE)
  }
  ruv4_ncg <- min(ruv4_ncg, nrow(object))

  spe <- SpatialExperiment::SpatialExperiment(
    assays = list(normalized = uncorrected_norm, logcounts = uncorrected_log),
    colData = S4Vectors::DataFrame(pd)
  )
  spe <- standR::findNCGs(
    spe,
    n_assay = 2L,
    batch_name = batch_col,
    top_n = ruv4_ncg
  )
  control_genes <- S4Vectors::metadata(spe)$NCGs %||% character()
  correction_args <- list(
    spe = spe,
    k = ruv4_k,
    factors = prepared$used_cols,
    NCGs = control_genes,
    n_assay = 2L,
    method = "RUV4"
  )
  supports_out_assay <- "outAssay" %in% names(formals(standR::geomxBatchCorrection))
  if (supports_out_assay) {
    correction_args$outAssay <- "batch_corrected"
  }
  spe <- do.call(standR::geomxBatchCorrection, correction_args)
  corrected_assay <- if (supports_out_assay) "batch_corrected" else "logcounts"
  corrected_log <- as.matrix(SummarizedExperiment::assay(spe, corrected_assay))
  spe_pd <- as.data.frame(SummarizedExperiment::colData(spe), stringsAsFactors = FALSE)
  w_cols <- grep("^ruv_W[0-9]+$", colnames(spe_pd), value = TRUE)
  if (length(w_cols) > 0) {
    pd[, w_cols] <- spe_pd[, w_cols, drop = FALSE]
    Biobase::pData(object) <- pd
    unwanted_factors <- data.frame(
      Sample = colnames(object),
      spe_pd[, w_cols, drop = FALSE],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  }

  corrected_log <- corrected_log[rownames(uncorrected_log), colnames(uncorrected_log), drop = FALSE]
  if (!all(is.finite(corrected_log))) {
    stop("Batch correction produced non-finite expression values.", call. = FALSE)
  }
  corrected_norm <- 2^corrected_log
  if (!all(is.finite(corrected_norm))) {
    stop("Batch correction produced values outside the supported numeric range.", call. = FALSE)
  }

  uncorrected_to_elt <- paste0(to_elt, "_uncorrected")
  uncorrected_log_elt <- paste0(log_elt, "_uncorrected")
  object <- set_assay_matrix(object, elt = uncorrected_to_elt, value = uncorrected_norm)
  object <- set_assay_matrix(object, elt = uncorrected_log_elt, value = uncorrected_log)
  object <- set_assay_matrix(object, elt = to_elt, value = corrected_norm)
  object <- set_assay_matrix(object, elt = log_elt, value = corrected_log)

  batch_counts <- as.data.frame(table(Batch = batch), stringsAsFactors = FALSE)
  colnames(batch_counts) <- c(batch_col, "AOI count")
  mean_absolute_change <- mean(abs(corrected_log - uncorrected_log), na.rm = TRUE)
  pca <- make_batch_correction_pca(uncorrected_log, corrected_log, pd, batch_col)
  summary_table <- data.frame(
    Metric = c(
      "Method",
      "Batch column",
      "Batch levels",
      "Biological columns preserved",
      "Non-informative preserved columns ignored",
      "Mean absolute correction (log2)",
      "Uncorrected normalized assay",
      "Uncorrected log assay",
      "RUV4 k",
      "RUV4 stable control genes"
    ),
    Value = c(
      method_label,
      batch_col,
      nlevels(batch),
      if (length(prepared$used_cols) > 0) paste(prepared$used_cols, collapse = ", ") else "None",
      if (length(prepared$ignored_cols) > 0) paste(prepared$ignored_cols, collapse = ", ") else "None",
      signif(mean_absolute_change, 6),
      uncorrected_to_elt,
      uncorrected_log_elt,
      if (identical(method, "ruv4")) ruv4_k else "Not applicable",
      if (identical(method, "ruv4")) length(control_genes) else "Not applicable"
    ),
    stringsAsFactors = FALSE
  )
  tables <- list(
    "Batch Correction Summary" = summary_table,
    "Batch Correction AOI Counts" = batch_counts
  )
  if (length(control_genes) > 0) {
    tables[["RUV4 Stable Control Genes"]] <- data.frame(Gene = control_genes, stringsAsFactors = FALSE)
  }
  if (nrow(unwanted_factors) > 0) {
    tables[["RUV4 Unwanted Factors"]] <- unwanted_factors
  }
  plots <- list()
  if (!is.null(pca)) {
    tables[["Batch Correction PCA Coordinates"]] <- pca$data
    plots[["Batch Correction: PCA Before vs After"]] <- make_plot_entry(
      function() print(pca$plot),
      width = 10,
      height = 6
    )
  }

  list(
    data = object,
    tables = tables,
    plots = plots,
    method = method,
    batch_col = batch_col,
    preserve_cols = prepared$used_cols
  )
}

prepare_protocol_metrics <- function(demoData) {
  prADF <- Biobase::protocolData(demoData)
  pr <- Biobase::pData(prADF)
  pd <- Biobase::pData(demoData)

  nuc_cands <- c("nuclei", "Nuclei", "Nuclei.Counts", "Nuclei_Counts", "NucleiCount", "Nuclei count")
  area_cands <- c("area", "Area", "AOI.Area", "AOI.Area.um2", "AOI.Size.um2", "AOI_Size_um2", "ROI.Area", "ROIArea")
  ntc_cands <- c("NTC", "NTC_Count", "NTC Count", "NTC.Count", "NTC.Counts", "NTCCount", "NTC count")

  if (!("nuclei" %in% c(colnames(pr), colnames(pd)))) {
    nuc_col_pr <- pick1(nuc_cands, colnames(pr))
    nuc_col_pd <- pick1(nuc_cands, colnames(pd))
    if (!is.na(nuc_col_pr)) {
      pr$nuclei <- .num_clean(pr[[nuc_col_pr]])
    } else if (!is.na(nuc_col_pd)) {
      pr$nuclei <- .num_clean(pd[[nuc_col_pd]])
    }
  } else {
    if ("nuclei" %in% colnames(pr)) {
      pr$nuclei <- .num_clean(pr$nuclei)
    }
    if ("nuclei" %in% colnames(pd)) {
      pd$nuclei <- .num_clean(pd$nuclei)
    }
  }

  if (!("area" %in% c(colnames(pr), colnames(pd)))) {
    area_col_pr <- pick1(area_cands, colnames(pr))
    area_col_pd <- pick1(area_cands, colnames(pd))
    if (!is.na(area_col_pr)) {
      pr$area <- .num_clean(pr[[area_col_pr]])
    } else if (!is.na(area_col_pd)) {
      pr$area <- .num_clean(pd[[area_col_pd]])
    }
  } else {
    if ("area" %in% colnames(pr)) {
      pr$area <- .num_clean(pr$area)
    }
    if ("area" %in% colnames(pd)) {
      pd$area <- .num_clean(pd$area)
    }
  }

  if (!("NTC" %in% c(colnames(pr), colnames(pd)))) {
    ntc_col_pr <- pick1(ntc_cands, colnames(pr))
    ntc_col_pd <- pick1(ntc_cands, colnames(pd))
    if (!is.na(ntc_col_pr)) {
      pr$NTC <- .num_clean(pr[[ntc_col_pr]])
    } else if (!is.na(ntc_col_pd)) {
      pr$NTC <- .num_clean(pd[[ntc_col_pd]])
    }
  } else {
    if ("NTC" %in% colnames(pr)) {
      pr$NTC <- .num_clean(pr$NTC)
    }
    if ("NTC" %in% colnames(pd)) {
      pd$NTC <- .num_clean(pd$NTC)
    }
  }

  Biobase::pData(demoData) <- pd
  Biobase::pData(prADF) <- pr
  Biobase::protocolData(demoData) <- prADF
  demoData
}

run_qc_pipeline <- function(demoData, fill_by = "Segment", filter_pass_only = TRUE, qc_params = default_qc_params()) {
  load_stage_packages("geomx")

  demoData <- GeomxTools::shiftCountsOne(demoData, useDALogic = TRUE)
  demoData <- prepare_protocol_metrics(demoData)
  demoData <- GeomxTools::setSegmentQCFlags(demoData, qcCutoffs = qc_params)
  neg_info <- ensure_negative_control_columns(demoData)
  demoData <- neg_info$data

  qc_results <- as.data.frame(Biobase::protocolData(demoData)[["QCFlags"]], stringsAsFactors = FALSE)
  if (is.null(rownames(qc_results)) || !length(rownames(qc_results))) {
    rownames(qc_results) <- colnames(demoData)
  }
  for (nm in c("HighNTC", "LowNuclei", "LowArea")) {
    if (!(nm %in% colnames(qc_results))) {
      qc_results[[nm]] <- FALSE
    }
  }

  qc_results[] <- lapply(qc_results, function(x) {
    x <- as.logical(x)
    x[is.na(x)] <- FALSE
    x
  })

  flag_columns <- colnames(qc_results)
  qc_results$QCStatus <- ifelse(rowSums(qc_results[, flag_columns, drop = FALSE]) == 0, "PASS", "WARNING")

  qc_summary <- data.frame(
    QCStatus = c("PASS", "WARNING"),
    Count = c(sum(qc_results$QCStatus == "PASS"), sum(qc_results$QCStatus == "WARNING")),
    stringsAsFactors = FALSE
  )

  qc_flag_summary <- data.frame(
    Flag = flag_columns,
    Count = colSums(qc_results[, flag_columns, drop = FALSE]),
    stringsAsFactors = FALSE
  )

  segment_filtered <- demoData[, qc_results$QCStatus == "PASS"]
  dim_summary <- data.frame(
    Stage = c("Before segment QC filtering", "After segment QC filtering"),
    Features = c(nrow(demoData), nrow(segment_filtered)),
    Samples = c(ncol(demoData), ncol(segment_filtered)),
    stringsAsFactors = FALSE
  )

  qc_base <- if (isTRUE(filter_pass_only)) segment_filtered else demoData
  qc_base <- GeomxTools::setBioProbeQCFlags(
    qc_base,
    qcCutoffs = list(minProbeRatio = 0.1, percentFailGrubbs = 20),
    removeLocalOutliers = TRUE
  )

  probe_qc <- Biobase::fData(qc_base)[["QCFlags"]]
  if (is.null(rownames(probe_qc)) || !length(rownames(probe_qc))) {
    rownames(probe_qc) <- rownames(qc_base)
  }
  probe_summary <- data.frame(
    Metric = c("Passed", "GlobalGrubbsOutlier", "LocalOutlier"),
    Count = c(
      sum(rowSums(probe_qc[, -1, drop = FALSE]) == 0),
      sum(probe_qc$GlobalGrubbsOutlier),
      sum(rowSums(probe_qc[, -c(1, 2), drop = FALSE]) > 0 & !probe_qc$GlobalGrubbsOutlier)
    ),
    stringsAsFactors = FALSE
  )

  filtered_data <- subset(
    qc_base,
    Biobase::fData(qc_base)[["QCFlags"]][, "LowProbeRatio"] == FALSE &
      Biobase::fData(qc_base)[["QCFlags"]][, "GlobalGrubbsOutlier"] == FALSE
  )

  probe_passed <- data.frame(
    Stage = "After probe QC filtering",
    Features = nrow(filtered_data),
    Samples = ncol(filtered_data),
    stringsAsFactors = FALSE
  )

  sd_df <- as.data.frame(NanoStringNCTools::sData(demoData), check.names = FALSE)
  qc_plot_map <- list(
    "QC: Trimmed (%)" = qc_histogram(sd_df, "Trimmed (%)", fill_by, qc_params$percentTrimmed),
    "QC: Stitched (%)" = qc_histogram(sd_df, "Stitched (%)", fill_by, qc_params$percentStitched),
    "QC: Aligned (%)" = qc_histogram(sd_df, "Aligned (%)", fill_by, qc_params$percentAligned),
    "QC: Saturated (%)" = qc_histogram(sd_df, "Saturated (%)", fill_by, qc_params$percentSaturation),
    "QC: Area (log10)" = qc_histogram(sd_df, "area", fill_by, qc_params$minArea, scale_trans = "log10"),
    "QC: Nuclei" = qc_histogram(sd_df, "nuclei", fill_by, qc_params$minNuclei)
  )

  plot_entries <- list()
  for (nm in names(qc_plot_map)) {
    p <- qc_plot_map[[nm]]
    if (!is.null(p)) {
      plot_entries[[nm]] <- local({
        plot_obj <- p
        make_plot_entry(function() print(plot_obj), width = 10, height = 8)
      })
    }
  }

  count_mat <- Biobase::exprs(demoData)
  pd_metrics <- as.data.frame(Biobase::pData(demoData), stringsAsFactors = FALSE, check.names = FALSE)
  pd_metrics$QCStatus <- qc_results$QCStatus[match(rownames(pd_metrics), rownames(qc_results))]
  aoi_metrics <- data.frame(
    AOI = colnames(demoData),
    LibrarySize = colSums(count_mat, na.rm = TRUE),
    DetectedFeatures = colSums(count_mat > 1, na.rm = TRUE),
    QCStatus = qc_results$QCStatus[match(colnames(demoData), rownames(qc_results))],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  metric_annotations <- intersect(c("slide_id", "group", "Segment", fill_by), colnames(pd_metrics))
  if (length(metric_annotations) > 0) {
    aoi_metrics <- cbind(aoi_metrics, pd_metrics[match(aoi_metrics$AOI, rownames(pd_metrics)), metric_annotations, drop = FALSE])
  }

  metric_plot <- ggplot2::ggplot(
    aoi_metrics,
    ggplot2::aes(x = log10(pmax(LibrarySize, 1)), y = DetectedFeatures)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = QCStatus),
      size = 2.6,
      alpha = 0.85
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "AOI library size versus detected features",
      x = "Library size (log10)",
      y = "Detected features",
      color = "QC status"
    )
  plot_entries[["QC: AOI Library Size vs Detected Features"]] <- make_plot_entry(
    function() print(metric_plot), width = 9, height = 7
  )

  qc_diagnostic_notes <- character()
  if (ncol(demoData) >= 2 && ncol(demoData) <= 200) {
    correlation_mat <- stats::cor(log2(pmax(count_mat, 1)), method = "spearman", use = "pairwise.complete.obs")
    correlation_annotation <- pd_metrics[, intersect(c("slide_id", "group", "Segment", "QCStatus"), colnames(pd_metrics)), drop = FALSE]
    correlation_entry <- make_pheatmap_entry(
      mat = correlation_mat,
      annotation_col = correlation_annotation,
      width = 11,
      height = 10,
      scale = "none",
      cluster_rows = TRUE,
      cluster_cols = TRUE
    )
    if (!is.null(correlation_entry)) {
      plot_entries[["QC: AOI Spearman Correlation"]] <- correlation_entry
    }
  } else if (ncol(demoData) > 200) {
    qc_diagnostic_notes <- c(qc_diagnostic_notes, "AOI correlation heatmap skipped because the dataset contains more than 200 AOIs.")
  }

  neg_cols <- neg_info$mean_cols

  pd_plot <- as.data.frame(Biobase::pData(demoData), check.names = FALSE)
  neg_summary <- data.frame()
  for (ann in neg_cols) {
    if (!(ann %in% colnames(pd_plot))) {
      next
    }

    neg_summary <- rbind(
      neg_summary,
      data.frame(
        Module = ann,
        Median = stats::median(pd_plot[[ann]], na.rm = TRUE),
        Min = min(pd_plot[[ann]], na.rm = TRUE),
        Max = max(pd_plot[[ann]], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    )

    plt <- qc_histogram(pd_plot, ann, fill_by, 2, scale_trans = "log10")
    if (!is.null(plt)) {
      plot_entries[[paste0("QC: ", ann)]] <- local({
        plot_obj <- plt
        make_plot_entry(function() print(plot_obj), width = 10, height = 8)
      })
    }
  }

  list(
    data = filtered_data,
    qc_results = qc_results,
    probe_qc_results = as.data.frame(probe_qc, stringsAsFactors = FALSE),
    tables = list(
      "QC Parameters Used" = data.frame(
        Parameter = c(names(qc_params), "sampleScope"),
        Value = c(
          unlist(qc_params, use.names = FALSE),
          if (isTRUE(filter_pass_only)) "Use only QC-passed samples" else "Use all samples"
        ),
        stringsAsFactors = FALSE
      ),
      "QC Summary" = qc_summary,
      "QC Flag Summary" = qc_flag_summary,
      "QC Flags" = qc_results,
      "QC AOI Metrics" = aoi_metrics,
      "QC Diagnostic Notes" = data.frame(Note = qc_diagnostic_notes, stringsAsFactors = FALSE),
      "QC Dimension Summary" = dim_summary,
      "Probe QC Summary" = probe_summary,
      "Probe QC Flags" = as.data.frame(probe_qc, stringsAsFactors = FALSE),
      "Negative GeoMean Summary" = neg_summary,
      "QC Final Dimensions" = probe_passed
    ),
    plots = plot_entries
  )
}

make_count_boxplot <- function(mat, title, fill_color) {
  plot_n <- min(10, ncol(mat))
  plot_df <- data.frame(
    Segment = rep(colnames(mat)[seq_len(plot_n)], each = nrow(mat)),
    Value = as.vector(mat[, seq_len(plot_n), drop = FALSE]),
    stringsAsFactors = FALSE
  )

  ggplot2::ggplot(plot_df, ggplot2::aes(x = Segment, y = Value)) +
    ggplot2::geom_boxplot(fill = fill_color, outlier.alpha = 0.15) +
    ggplot2::scale_y_continuous(trans = "log10") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      plot.title = ggplot2::element_text(face = "bold")
    ) +
    ggplot2::labs(title = title, x = "Segment", y = "Counts")
}

default_segment_gene_params <- function() {
  list(
    cutoff = 2,
    minLOQ = 2
  )
}

default_pathway_params <- function() {
  list(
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
  )
}

default_go_params <- function() {
  list(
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
  )
}

default_gsea_params <- function() {
  list(
    category = "H",
    score_type = "std",
    min_gs_size = 3,
    max_gs_size = 50,
    n_perm = 100,
    show_terms = 10
  )
}

default_segment_goi <- function() {
  c("Sanbr", "Bbln", "Eola1")
}

parse_segment_goi <- function(text, default_genes = default_segment_goi()) {
  text <- paste(text %||% "", collapse = "\n")
  text <- clean_text(gsub("[\r\n;]+", ",", text))

  if (!nzchar(text)) {
    return(unique(default_genes))
  }

  genes <- unlist(strsplit(text, ",", fixed = TRUE), use.names = FALSE)
  genes <- unique(trimws(genes))
  genes <- genes[nzchar(genes)]

  if (length(genes) == 0) {
    unique(default_genes)
  } else {
    genes
  }
}

run_segment_gene_pipeline <- function(demoData, cutoff = 2, minLOQ = 2, goi = default_segment_goi()) {
  load_stage_packages("geomx")

  neg_info <- ensure_negative_control_columns(demoData)
  demoData <- neg_info$data
  target_demoData <- GeomxTools::aggregateCounts(demoData)
  target_demoData <- copy_sample_columns(
    sourceData = demoData,
    targetData = target_demoData,
    columns = c(neg_info$mean_cols, neg_info$sd_cols)
  )
  pd_t <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE, check.names = FALSE)
  if ("slide_id" %in% colnames(pd_t)) pd_t$slide_id <- clean_text(pd_t$slide_id)
  if ("group" %in% colnames(pd_t)) pd_t$group <- clean_text(pd_t$group)
  if ("Segment" %in% colnames(pd_t)) pd_t$Segment <- clean_text(pd_t$Segment)
  Biobase::pData(target_demoData) <- pd_t

  fdat <- as.data.frame(Biobase::fData(target_demoData), stringsAsFactors = FALSE, check.names = FALSE)
  module_col <- pick1(c("Module", "module"), colnames(fdat))
  target_col <- pick1(c("TargetName", "Target", "Gene"), colnames(fdat))
  if (is.na(module_col) || is.na(target_col)) {
    stop("The aggregated GeoMx object is missing Module or TargetName information needed for LOQ calculations.", call. = FALSE)
  }

  modules_present <- unique(as.character(fdat[[module_col]]))
  modules_present <- modules_present[!is.na(modules_present) & nzchar(modules_present)]
  if (length(modules_present) == 0) {
    stop("No module information was found for the aggregated GeoMx data.", call. = FALSE)
  }

  loq <- data.frame(row.names = colnames(target_demoData))
  for (module in modules_present) {
    vars <- paste0(c("NegGeoMean_", "NegGeoSD_"), safe_name(module))
    if (!all(vars %in% colnames(Biobase::pData(target_demoData)))) {
      next
    }
    loq[[module]] <- pmax(
      minLOQ,
      Biobase::pData(target_demoData)[, vars[1]] *
        Biobase::pData(target_demoData)[, vars[2]] ^ cutoff
    )
  }

  if (ncol(loq) == 0) {
    stop("LOQ values could not be calculated because negative control summary columns were missing.", call. = FALSE)
  }

  Biobase::pData(target_demoData)$LOQ <- loq

  feature_ids <- rownames(target_demoData)
  if (is.null(feature_ids) || length(feature_ids) != nrow(target_demoData)) {
    feature_ids <- paste0("feature_", seq_len(nrow(target_demoData)))
  }
  loq_mat <- matrix(
    NA,
    nrow = nrow(target_demoData),
    ncol = ncol(target_demoData),
    dimnames = list(feature_ids, colnames(target_demoData))
  )

  for (module in colnames(loq)) {
    ind <- as.character(fdat[[module_col]]) == module
    if (!any(ind)) {
      next
    }
    expr_mat <- Biobase::exprs(target_demoData)[ind, , drop = FALSE]
    cmp <- sweep(expr_mat, 2, loq[[module]], `>`)
    loq_mat[ind, ] <- cmp
  }

  pd_target <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE, check.names = FALSE)
  pd_target$GenesDetected <- colSums(loq_mat, na.rm = TRUE)
  pd_target$GenesTested <- colSums(!is.na(loq_mat))
  pd_target$GeneDetectionRate <- ifelse(
    pd_target$GenesTested > 0,
    pd_target$GenesDetected / pd_target$GenesTested,
    NA_real_
  )
  pd_target$DetectionThreshold <- cut(
    pd_target$GeneDetectionRate,
    breaks = c(0, 0.01, 0.05, 0.1, 0.15, 1),
    labels = c("<1%", "1-5%", "5-10%", "10-15%", ">15%"),
    include.lowest = TRUE
  )
  Biobase::pData(target_demoData) <- pd_target

  detected_by_feature <- rowSums(loq_mat, na.rm = TRUE)
  tested_by_feature <- rowSums(!is.na(loq_mat))
  row_match <- match(feature_ids, rownames(loq_mat))
  fdat$DetectedSegments <- detected_by_feature[row_match]
  fdat$SegmentsTested <- tested_by_feature[row_match]
  fdat$DetectionRate <- ifelse(
    fdat$SegmentsTested > 0,
    fdat$DetectedSegments / fdat$SegmentsTested,
    NA_real_
  )
  Biobase::fData(target_demoData) <- fdat

  segment_detection_df <- dplyr::count(pd_target, DetectionThreshold, Segment, name = "Count")

  goi <- unique(as.character(goi %||% character()))
  goi_stats <- data.frame(
    Gene = as.character(fdat[[target_col]]),
    Number = fdat$DetectedSegments,
    DetectionRateValue = fdat$DetectionRate,
    stringsAsFactors = FALSE
  )
  goi_stats <- stats::aggregate(
    cbind(Number, DetectionRateValue) ~ Gene,
    data = goi_stats,
    FUN = function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  )
  goi_present <- goi[goi %in% goi_stats$Gene]
  goi_idx <- match(goi_present, goi_stats$Gene)
  goi_df <- data.frame(
    Gene = goi_present,
    Number = goi_stats$Number[goi_idx],
    DetectionRate = scales::percent(goi_stats$DetectionRateValue[goi_idx]),
    stringsAsFactors = FALSE
  )

  plot_detect <- data.frame(Freq = c(1, 5, 10, 20, 30, 50), stringsAsFactors = FALSE)
  plot_detect$Number <- unlist(lapply(c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5), function(x) {
    sum(fdat$DetectionRate >= x, na.rm = TRUE)
  }))
  plot_detect$Rate <- plot_detect$Number / nrow(fdat)

  segment_plot <- ggplot2::ggplot(pd_target, ggplot2::aes(x = DetectionThreshold)) +
    ggplot2::geom_bar(ggplot2::aes(fill = Segment)) +
    ggplot2::geom_text(stat = "count", ggplot2::aes(label = after_stat(count)), vjust = -0.5) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
    ggplot2::labs(x = "Gene Detection Rate", y = "Segments, #", fill = "Segment")

  filter_plot <- ggplot2::ggplot(plot_detect, ggplot2::aes(x = as.factor(Freq), y = Rate, fill = Rate)) +
    ggplot2::geom_col() +
    ggplot2::geom_text(
      ggplot2::aes(label = formatC(Number, format = "d", big.mark = ",")),
      vjust = 1.6,
      color = "black",
      size = 4
    ) +
    ggplot2::scale_fill_gradient2(
      low = "orange2",
      mid = "lightblue",
      high = "dodgerblue3",
      midpoint = 0.65,
      limits = c(0, 1),
      labels = scales::percent
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_y_continuous(
      labels = scales::percent,
      limits = c(0, 1),
      expand = ggplot2::expansion(mult = c(0, 0))
    ) +
    ggplot2::labs(x = "% of Segments", y = "Genes Detected, % of Panel > LOQ", fill = "Rate")

  list(
    data = demoData,
    aggregated_data = target_demoData,
    loq_mat = loq_mat,
    tables = list(
      "Segment Gene Detection Summary" = segment_detection_df,
      "Gene Detection Rate" = goi_df,
      "Gene Filtering Summary" = plot_detect,
      "Segment Gene Parameters Used" = data.frame(
        Parameter = c("cutoff", "minLOQ", "GOI count"),
        Value = c(cutoff, minLOQ, length(goi)),
        stringsAsFactors = FALSE
      ),
      "Segment GOI Used" = data.frame(
        Gene = goi,
        FoundInData = goi %in% as.character(fdat[[target_col]]),
        stringsAsFactors = FALSE
      )
    ),
    plots = list(
      "Segment Gene Detection" = make_plot_entry(function() print(segment_plot), width = 8, height = 6),
      "Gene Filtering" = make_plot_entry(function() print(filter_plot), width = 8, height = 6)
    )
  )
}

run_normalization_pipeline <- function(
    demoData,
    ann_of_interest = "Segment",
    norm_method = "quant",
    desired_quantile = 0.75,
    from_elt = "exprs",
    to_elt = "q_norm",
    log_elt = "log_q",
    batch_correction_method = "none",
    batch_col = "slide_id",
    preserve_cols = c("group", "Segment"),
    ruv4_k = 1L,
    ruv4_ncg = 200L
) {
  load_stage_packages("geomx")

  target_demoData <- demoData
  pd_t <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE)
  if ("slide_id" %in% colnames(pd_t)) {
    pd_t$slide_id <- clean_text(pd_t$slide_id)
  }
  if ("group" %in% colnames(pd_t)) {
    present <- unique(clean_text(pd_t$group))
    pref <- c("Control", "Treatment")
    levels_use <- c(pref[pref %in% present], setdiff(present, pref))
    pd_t$group <- factor(clean_text(pd_t$group), levels = levels_use)
  }
  if ("Segment" %in% colnames(pd_t)) {
    pd_t$Segment <- clean_text(pd_t$Segment)
  }
  pd_t$slide <- factor(pd_t$slide_id)
  seg_upper <- toupper(as.character(pd_t$Segment))
  pd_t$SegmentClass <- dplyr::case_when(
    grepl("SMA", seg_upper) & grepl("GFP|GPF", seg_upper) ~ "SMA_GFP_pos",
    grepl("CD31", seg_upper) & grepl("GFP|GPF", seg_upper) ~ "CD31_GFP_pos",
    TRUE ~ "Other"
  )
  pd_t$SegmentClass <- factor(pd_t$SegmentClass, levels = c("SMA_GFP_pos", "CD31_GFP_pos", "Other"))
  Biobase::pData(target_demoData) <- pd_t

  if (!(ann_of_interest %in% colnames(Biobase::pData(target_demoData)))) {
    ann_of_interest <- "Segment"
  }

  negative_probe_fdata <- subset(Biobase::fData(target_demoData), CodeClass == "Negative")
  neg_probes <- rownames(negative_probe_fdata)
  neg_mat <- Biobase::exprs(target_demoData)[neg_probes, , drop = FALSE]

  stat_data <- data.frame(
    sample_name = colnames(Biobase::exprs(target_demoData)),
    Annotation = Biobase::pData(target_demoData)[, ann_of_interest],
    Q3 = unlist(apply(Biobase::exprs(target_demoData), 2, stats::quantile, 0.75, na.rm = TRUE)),
    NegProbe = apply(
      neg_mat,
      2,
      function(x) {
        x <- as.numeric(x)
        exp(mean(log(pmax(x, 1)), na.rm = TRUE))
      }
    ),
    stringsAsFactors = FALSE
  )

  stat_data_m <- reshape2::melt(
    stat_data,
    measure.vars = c("Q3", "NegProbe"),
    variable.name = "Statistic",
    value.name = "Value"
  )

  plt1 <- ggplot2::ggplot(stat_data_m, ggplot2::aes(x = Value, fill = Statistic)) +
    ggplot2::geom_histogram(bins = 40) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_x_continuous(trans = "log2") +
    ggplot2::facet_wrap(~Annotation, nrow = 1) +
    ggplot2::scale_fill_brewer(palette = 3, type = "qual") +
    ggplot2::labs(x = "Counts", y = "Segments")

  plt2 <- ggplot2::ggplot(stat_data, ggplot2::aes(x = NegProbe, y = Q3, color = Annotation)) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "darkgray") +
    ggplot2::geom_point() +
    ggplot2::guides(color = "none") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_x_continuous(trans = "log2") +
    ggplot2::scale_y_continuous(trans = "log2") +
    ggplot2::theme(aspect.ratio = 1) +
    ggplot2::labs(x = "Negative Probe GeoMean", y = "Q3 Value")

  plt3 <- ggplot2::ggplot(stat_data, ggplot2::aes(x = NegProbe, y = Q3 / NegProbe, color = Annotation)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "darkgray") +
    ggplot2::geom_point() +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::scale_x_continuous(trans = "log2") +
    ggplot2::scale_y_continuous(trans = "log2") +
    ggplot2::theme(aspect.ratio = 1) +
    ggplot2::labs(x = "Negative Probe GeoMean", y = "Q3 / NegProbe")

  expr_mat <- Biobase::exprs(target_demoData)
  bad_rows <- rowSums(!is.finite(as.matrix(expr_mat))) > 0
  bad_cols <- colSums(!is.finite(as.matrix(expr_mat))) > 0
  if (any(bad_rows) || any(bad_cols)) {
    target_demoData <- target_demoData[!bad_rows, !bad_cols]
  }

  if (identical(norm_method, "quant")) {
    target_demoData <- NanoStringNCTools::normalize(
      target_demoData,
      norm_method = "quant",
      desiredQuantile = desired_quantile,
      toElt = to_elt
    )
  } else if (identical(norm_method, "neg")) {
    target_demoData <- NanoStringNCTools::normalize(
      target_demoData,
      norm_method = "neg",
      fromElt = from_elt,
      toElt = to_elt
    )
  } else {
    stop("Unsupported normalization method: ", norm_method, call. = FALSE)
  }

  target_demoData <- ensure_log_assay(target_demoData, source_elt = to_elt, target_elt = log_elt, overwrite = TRUE)
  batch_result <- apply_batch_correction(
    object = target_demoData,
    to_elt = to_elt,
    log_elt = log_elt,
    method = batch_correction_method,
    batch_col = batch_col,
    preserve_cols = preserve_cols,
    ruv4_k = ruv4_k,
    ruv4_ncg = ruv4_ncg
  )
  target_demoData <- batch_result$data
  correction_method <- batch_result$method
  correction_suffix <- if (identical(correction_method, "none")) "" else " (batch corrected)"

  raw_box <- make_count_boxplot(Biobase::exprs(target_demoData), "Raw Counts (First 10 Segments)", "#9EDAE5")
  q3_box <- make_count_boxplot(
    get_assay_matrix(target_demoData, elt = to_elt),
    if (identical(norm_method, "quant")) {
      paste0("Q3 Normalized Counts", correction_suffix, " (First 10 Segments)")
    } else {
      paste0("Negative Probe Normalized Counts", correction_suffix, " (First 10 Segments)")
    },
    if (identical(norm_method, "quant")) "#2CA02C" else "#FF7F0E"
  )

  norm_summary <- data.frame(
    Metric = c("Rows removed for non-finite values", "Columns removed for non-finite values", "Normalized features", "Normalized samples"),
    Value = c(sum(bad_rows), sum(bad_cols), nrow(target_demoData), ncol(target_demoData)),
    stringsAsFactors = FALSE
  )

  normalized_box_name <- if (identical(norm_method, "quant")) {
    "Normalization: Q3 Counts Boxplot"
  } else {
    "Normalization: Negative Probe Counts Boxplot"
  }

  plot_entries <- list(
    "Normalization: Q3 vs Negative Probes" = make_frozen_plot_entry(
      function() {
        btm_row <- cowplot::plot_grid(plt2, plt3, nrow = 1, rel_widths = c(0.43, 0.57))
        print(cowplot::plot_grid(plt1, btm_row, ncol = 1, labels = c("A", "")))
        invisible(NULL)
      },
      width = 10,
      height = 10,
      res = 200,
      label = "Normalization: Q3 vs Negative Probes"
    ),
    "Normalization: Raw Counts Boxplot" = make_plot_entry(function() print(raw_box), width = 8, height = 6)
  )
  plot_entries[[normalized_box_name]] <- make_plot_entry(function() print(q3_box), width = 8, height = 6)
  plot_entries <- c(plot_entries, batch_result$plots)

  list(
    data = target_demoData,
    tables = c(list(
      "Normalization Parameters Used" = data.frame(
        Parameter = c(
          "Normalization method", "Desired quantile", "Source assay", "Normalized assay", "Log assay",
          "Annotation column", "Batch-correction method", "Batch column", "Biological columns preserved",
          "RUV4 k", "RUV4 stable control genes"
        ),
        Value = c(
          norm_method, desired_quantile, from_elt, to_elt, log_elt,
          ann_of_interest, correction_method, batch_col,
          if (length(batch_result$preserve_cols) > 0) paste(batch_result$preserve_cols, collapse = ", ") else "None",
          if (identical(correction_method, "ruv4")) ruv4_k else "Not applicable",
          if (identical(correction_method, "ruv4")) ruv4_ncg else "Not applicable"
        ),
        stringsAsFactors = FALSE
      ),
      "Normalization Summary" = norm_summary,
      "Q3 and Negative Probe Statistics" = stat_data
    ), batch_result$tables),
    plots = plot_entries
  )
}

make_pheatmap_entry <- function(
    mat,
    annotation_col,
    width = 10,
    height = 12,
    scale = "row",
    show_rownames = FALSE,
    show_colnames = FALSE,
    cluster_rows = TRUE,
    cluster_cols = TRUE
) {
  if (is.null(dim(mat)) || nrow(mat) < 2 || ncol(mat) < 2) {
    return(NULL)
  }

  ht <- pheatmap::pheatmap(
    mat,
    scale = scale,
    show_rownames = show_rownames,
    show_colnames = show_colnames,
    cluster_rows = cluster_rows,
    cluster_cols = cluster_cols,
    border_color = NA,
    clustering_method = "average",
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    breaks = seq(-3, 3, 0.05),
    color = colorRampPalette(c("purple3", "black", "yellow2"))(120),
    annotation_col = annotation_col,
    silent = TRUE
  )

  make_plot_entry(
    function() {
      grid::grid.newpage()
      grid::grid.draw(ht$gtable)
    },
    width = width,
    height = height
  )
}

run_clustering_pipeline <- function(
    target_demoData,
    input_elt = "q_norm",
    log_elt = "log_q",
    umap_seed = 42,
    tsne_perplexity = NULL,
    variable_quantile = 0.8,
    max_pcs = 30,
    run_tsne = TRUE
) {
  load_stage_packages("geomx")

  if (!(input_elt %in% assay_element_names(target_demoData))) {
    stop("The selected clustering assay '", input_elt, "' is not available. Run normalization with that output assay first.", call. = FALSE)
  }

  target_demoData <- ensure_log_assay(target_demoData, source_elt = input_elt, target_elt = log_elt, overwrite = FALSE)
  sample_mat <- t(get_assay_matrix(target_demoData, elt = log_elt))
  if (nrow(sample_mat) < 3) {
    stop("Clustering requires at least 3 AOIs; the current object has ", nrow(sample_mat), ".", call. = FALSE)
  }

  feature_sd <- apply(sample_mat, 2, stats::sd, na.rm = TRUE)
  variable_features <- is.finite(feature_sd) & feature_sd > sqrt(.Machine$double.eps)
  sample_mat <- sample_mat[, variable_features, drop = FALSE]
  if (ncol(sample_mat) < 2) {
    stop("Clustering requires at least 2 non-constant features after preprocessing.", call. = FALSE)
  }
  sample_mat[!is.finite(sample_mat)] <- 0
  clustering_notes <- character()

  embedding_input <- sample_mat
  pca_variance <- data.frame()
  if (nrow(sample_mat) >= 3 && ncol(sample_mat) >= 2) {
    scaled_mat <- scale(sample_mat)
    scaled_mat[!is.finite(scaled_mat)] <- 0
    pca_fit <- tryCatch(
      stats::prcomp(scaled_mat, center = FALSE, scale. = FALSE, rank. = min(max_pcs, ncol(scaled_mat), nrow(scaled_mat) - 1)),
      error = function(e) NULL
    )
    if (!is.null(pca_fit) && !is.null(pca_fit$x) && ncol(pca_fit$x) >= 2) {
      pc_n <- min(max_pcs, ncol(pca_fit$x))
      embedding_input <- pca_fit$x[, seq_len(pc_n), drop = FALSE]
      var_explained <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2)
      pca_variance <- data.frame(
        PC = paste0("PC", seq_along(var_explained)),
        VarianceExplained = var_explained,
        stringsAsFactors = FALSE
      )
    }
  }

  custom_umap <- umap::umap.defaults
  custom_umap$random_state <- as.integer(umap_seed)
  custom_umap$n_neighbors <- max(2L, min(as.integer(custom_umap$n_neighbors), nrow(embedding_input) - 1L))
  umap_out <- tryCatch(
    umap::umap(embedding_input, config = custom_umap),
    error = function(e) stop("UMAP failed for ", nrow(embedding_input), " AOIs: ", conditionMessage(e), call. = FALSE)
  )
  Biobase::pData(target_demoData)[, c("UMAP1", "UMAP2")] <- umap_out$layout[, c(1, 2)]

  tsne_ok <- isTRUE(run_tsne) && ncol(target_demoData) >= 5
  requested_perplexity <- tsne_perplexity
  if (tsne_ok) {
    set.seed(as.integer(umap_seed))
    max_perplexity <- max(1L, floor((ncol(target_demoData) - 2L) / 3L))
    tsne_perplexity <- suppressWarnings(as.numeric(tsne_perplexity %||% max(2L, floor(ncol(target_demoData) * 0.15))))
    if (!is.finite(tsne_perplexity) || tsne_perplexity <= 0) {
      tsne_perplexity <- min(30L, max_perplexity)
    }
    if (tsne_perplexity > max_perplexity) {
      clustering_notes <- c(
        clustering_notes,
        paste0("t-SNE perplexity was reduced from ", tsne_perplexity, " to ", max_perplexity, " for ", ncol(target_demoData), " AOIs.")
      )
      tsne_perplexity <- max_perplexity
    }
    tsne_out <- tryCatch(
      Rtsne::Rtsne(
        embedding_input,
        perplexity = tsne_perplexity,
        check_duplicates = FALSE
      ),
      error = function(e) {
        clustering_notes <<- c(clustering_notes, paste0("t-SNE was skipped after an error: ", conditionMessage(e)))
        NULL
      }
    )
    tsne_ok <- !is.null(tsne_out)
    if (tsne_ok) {
      Biobase::pData(target_demoData)[, c("tSNE1", "tSNE2")] <- tsne_out$Y[, c(1, 2)]
    }
  } else if (isTRUE(run_tsne)) {
    clustering_notes <- c(clustering_notes, "t-SNE was skipped because at least 5 AOIs are required for a valid integer perplexity.")
  }

  pd <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE)

  umap_group_segment_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = UMAP1, y = UMAP2, color = group, shape = Segment)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(title = "UMAP: Group vs Segment")
  umap_group_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = UMAP1, y = UMAP2, color = group)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(title = "UMAP: Group")
  umap_segment_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = UMAP1, y = UMAP2, color = Segment)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(title = "UMAP: Segment")

  plot_entries <- list(
    "Clustering: UMAP Group vs Segment" = make_plot_entry(function() print(umap_group_segment_plot), width = 7, height = 6),
    "Clustering: UMAP Group" = make_plot_entry(function() print(umap_group_plot), width = 7, height = 6),
    "Clustering: UMAP Segment" = make_plot_entry(function() print(umap_segment_plot), width = 7, height = 6)
  )

  if (tsne_ok) {
    tsne_group_segment_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = tSNE1, y = tSNE2, color = group, shape = Segment)) +
      ggplot2::geom_point(size = 3) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(title = "t-SNE: Group vs Segment")
    tsne_group_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = tSNE1, y = tSNE2, color = group)) +
      ggplot2::geom_point(size = 3) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(title = "t-SNE: Group")
    tsne_segment_plot <- ggplot2::ggplot(pd, ggplot2::aes(x = tSNE1, y = tSNE2, color = Segment)) +
      ggplot2::geom_point(size = 3) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(title = "t-SNE: Segment")
    plot_entries[["Clustering: t-SNE Group vs Segment"]] <- make_plot_entry(function() print(tsne_group_segment_plot), width = 7, height = 6)
    plot_entries[["Clustering: t-SNE Group"]] <- make_plot_entry(function() print(tsne_group_plot), width = 7, height = 6)
    plot_entries[["Clustering: t-SNE Segment"]] <- make_plot_entry(function() print(tsne_segment_plot), width = 7, height = 6)
  }

  calc_cv <- function(x) {
    avg <- mean(x, na.rm = TRUE)
    if (!is.finite(avg) || abs(avg) <= sqrt(.Machine$double.eps)) return(NA_real_)
    stats::sd(x, na.rm = TRUE) / abs(avg)
  }
  cv_dat <- apply_assay_matrix(target_demoData, elt = input_elt, MARGIN = 1, calc_cv)
  finite_cv <- cv_dat[is.finite(cv_dat)]
  cv_cutoff <- if (length(finite_cv) > 0) stats::quantile(finite_cv, variable_quantile, na.rm = TRUE) else Inf
  goi_var <- names(cv_dat)[is.finite(cv_dat) & cv_dat > cv_cutoff]
  goi_var <- intersect(goi_var, rownames(target_demoData))

  if (length(goi_var) > 1) {
    heatmap_entry <- make_pheatmap_entry(
      mat = get_assay_matrix(target_demoData[goi_var, ], elt = log_elt),
      annotation_col = Biobase::pData(target_demoData)[, c("slide_id", "group", "Segment"), drop = FALSE],
      width = 10,
      height = 15
    )
    if (!is.null(heatmap_entry)) {
      plot_entries[["Clustering: High CV Feature Heatmap"]] <- heatmap_entry
    }
  }

  embedding_cols <- c("slide_id", "group", "Segment", "UMAP1", "UMAP2", "tSNE1", "tSNE2")
  embedding_cols <- embedding_cols[embedding_cols %in% colnames(Biobase::pData(target_demoData))]

  tables <- list(
    "Clustering Parameters Used" = data.frame(
      Parameter = c(
        "Input assay",
        "Log assay",
        "UMAP seed",
        "UMAP neighbors",
        "Requested tSNE perplexity",
        "tSNE perplexity",
        "High-CV quantile",
        "Max PCA dims",
        "Run tSNE"
      ),
      Value = c(
        input_elt,
        log_elt,
        umap_seed,
        custom_umap$n_neighbors,
        requested_perplexity %||% "Automatic",
        if (isTRUE(tsne_ok)) tsne_perplexity else "Skipped",
        variable_quantile,
        max_pcs,
        run_tsne
      ),
      stringsAsFactors = FALSE
    ),
    "Clustering Embeddings" = as.data.frame(Biobase::pData(target_demoData)[, embedding_cols, drop = FALSE]),
    "Clustering AOI Annotations" = data.frame(
      AOI = rownames(Biobase::pData(target_demoData)),
      as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE, check.names = FALSE),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  )
  if (nrow(pca_variance) > 0) {
    tables[["Clustering PCA Variance"]] <- pca_variance
  }
  if (length(clustering_notes) > 0) {
    tables[["Clustering Notes"]] <- data.frame(Note = unique(clustering_notes), stringsAsFactors = FALSE)
  }

  list(
    data = target_demoData,
    tables = tables,
    plots = plot_entries
  )
}

format_de_contrast <- function(x, group_var = NULL) {
  x <- clean_text(x)
  x <- gsub("\\s*-\\s*", " - ", x)
  if (!is.null(group_var) && nzchar(group_var)) {
    x <- gsub(paste0("(^| - )", group_var), "\\1", x)
  }
  x
}

get_de_mode_spec <- function(de_mode = "group_mixed") {
  mode <- clean_text(de_mode)
  if (mode %in% c("group", "group_mixed")) {
    return(list(method = "mixed", compare_col = "group", subset_col = "Segment"))
  }
  if (identical(mode, "group_pairwise")) {
    return(list(method = "pairwise", compare_col = "group", subset_col = "Segment"))
  }
  if (mode %in% c("Segment", "Segment_mixed")) {
    return(list(method = "mixed", compare_col = "Segment", subset_col = "group"))
  }
  if (identical(mode, "Segment_pairwise")) {
    return(list(method = "pairwise", compare_col = "Segment", subset_col = "group"))
  }

  list(method = "mixed", compare_col = "group", subset_col = "Segment")
}

orient_pairwise_contrast <- function(contrast, column_name = NULL) {
  contrast <- format_de_contrast(contrast, group_var = column_name)
  parts <- strsplit(as.character(contrast), " - ", fixed = TRUE)[[1]]
  if (length(parts) != 2) {
    return(list(contrast = contrast, flip = FALSE))
  }

  parts <- normalize_pairwise_level_values(parts, column_name = column_name)
  column_name_clean <- tolower(clean_text(column_name %||% ""))

  if (identical(column_name_clean, "group") &&
      identical(parts[1], "Treatment") &&
      identical(parts[2], "Control")) {
    return(list(contrast = "Control - Treatment", flip = TRUE))
  }

  if (identical(column_name_clean, "segment")) {
    segment_rank <- c(filled = 3, empty = 2, intact = 1)
    if (all(parts %in% names(segment_rank))) {
      desired_parts <- parts[order(segment_rank[parts], decreasing = TRUE)]
      flip <- !identical(parts, desired_parts)
      return(list(contrast = paste(desired_parts, collapse = " - "), flip = flip))
    }
  }

  list(contrast = paste(parts, collapse = " - "), flip = FALSE)
}

orient_de_result_contrasts <- function(df, column_name = NULL) {
  if (is.null(df) || nrow(df) == 0 || !("Contrast" %in% colnames(df))) {
    return(df)
  }

  oriented <- lapply(df$Contrast, orient_pairwise_contrast, column_name = column_name)
  flip_idx <- vapply(oriented, `[[`, logical(1), "flip")
  df$Contrast <- vapply(oriented, `[[`, character(1), "contrast")

  if (any(flip_idx) && "Estimate" %in% colnames(df)) {
    df$Estimate[flip_idx] <- -1 * suppressWarnings(as.numeric(df$Estimate[flip_idx]))
  }

  df
}

make_de_subset_label <- function(value, prefix = NULL) {
  value <- clean_text(value)
  mapped <- c(
    "SMA/GFP(+)" = "SMA_GFP_exact",
    "CD31/GFP(+)" = "CD31_GFP_exact",
    "CD31/GPF(+)" = "CD31_GFP_exact",
    "GFP/SMA(+)" = "GFP_SMA_exact",
    "GPF/SMA(+)" = "GFP_SMA_exact",
    "GFP/CD31(+)" = "GFP_CD31_exact"
  )

  value_key <- toupper(gsub("\\s+", "", value))
  mapped_keys <- toupper(names(mapped))
  if (value_key %in% mapped_keys) {
    return(unname(mapped[[names(mapped)[match(value_key, mapped_keys)]]]))
  }

  if (!is.null(prefix) && nzchar(prefix)) {
    return(paste0(prefix, "__", safe_name(value)))
  }

  safe_name(value)
}

normalize_pairwise_level_values <- function(x, column_name = NULL) {
  values <- clean_text(x)
  if (!is.null(column_name) && identical(tolower(clean_text(column_name)), "segment")) {
    lower_vals <- tolower(values)
    values[lower_vals == "intact"] <- "intact"
    values[lower_vals == "empty"] <- "empty"
    values[lower_vals == "filled"] <- "filled"
  }
  values
}

sanitize_non_missing_levels <- function(x, column_name = NULL) {
  x <- unique(normalize_pairwise_level_values(x, column_name = column_name))
  x[!is.na(x) & nzchar(x) & x != "NA"]
}

make_requested_pairwise_contrasts <- function(levels_present, requested = character(), column_name = NULL) {
  levels_present <- sanitize_non_missing_levels(levels_present, column_name = column_name)
  if (length(levels_present) < 2) {
    return(character())
  }

  requested <- format_de_contrast(requested, group_var = column_name)
  requested <- requested[!is.na(requested) & nzchar(requested)]
  if (length(requested) > 0) {
    requested <- unique(vapply(requested, function(cc) {
      orient_pairwise_contrast(cc, column_name = column_name)$contrast
    }, character(1)))
  }

  if (length(requested) == 0) {
    preferred <- c("filled - empty", "filled - intact", "empty - intact")
    if (identical(tolower(clean_text(column_name %||% "")), "segment") &&
        all(c("intact", "empty", "filled") %in% levels_present)) {
      return(preferred)
    }

    return(utils::combn(levels_present, 2, FUN = function(vals) {
      orient_pairwise_contrast(paste(vals, collapse = " - "), column_name = column_name)$contrast
    }))
  }

  valid_requested <- requested[vapply(requested, function(cc) {
    parts <- strsplit(cc, " - ", fixed = TRUE)[[1]]
    length(parts) == 2 && all(parts %in% levels_present)
  }, logical(1))]

  unique(valid_requested)
}

make_within_donor_subset_label <- function(donor_value) {
  paste0("within_", clean_text(donor_value))
}

format_mixed_model_de <- function(mixed_out, subset_label, feature_gene, group_var = NULL) {
  r_test <- do.call(rbind, mixed_out["lsmeans", ])
  tests <- rownames(r_test)
  r_test <- as.data.frame(r_test, stringsAsFactors = FALSE)
  r_test$Contrast <- format_de_contrast(tests, group_var = group_var)
  r_test$Feature <- unlist(lapply(colnames(mixed_out), rep, nrow(mixed_out["lsmeans", ][[1]])))
  r_test$Gene <- feature_gene[r_test$Feature]
  r_test$Gene[is.na(r_test$Gene)] <- r_test$Feature[is.na(r_test$Gene)]
  r_test$Subset <- subset_label
  r_test$FDR <- stats::p.adjust(r_test$`Pr(>|t|)`, method = "fdr")
  r_test <- orient_de_result_contrasts(r_test, column_name = group_var)
  r_test[, c("Feature", "Gene", "Subset", "Contrast", "Estimate", "Pr(>|t|)", "FDR")]
}

build_pairwise_contrast_matrix <- function(levels_present, column_name = NULL, requested_contrasts = character()) {
  levels_present <- sanitize_non_missing_levels(levels_present, column_name = column_name)
  if (length(levels_present) < 2) {
    return(NULL)
  }

  requested_use <- make_requested_pairwise_contrasts(
    levels_present,
    requested = requested_contrasts,
    column_name = column_name
  )
  if (length(requested_use) == 0) {
    return(NULL)
  }

  contrast_list <- lapply(requested_use, function(cc) {
    parts <- strsplit(cc, " - ", fixed = TRUE)[[1]]
    contrast_vec <- stats::setNames(rep(0, length(levels_present)), levels_present)
    contrast_vec[parts[1]] <- 1
    contrast_vec[parts[2]] <- -1
    contrast_vec
  })

  contrast_matrix <- do.call(cbind, contrast_list)
  if (is.null(dim(contrast_matrix))) {
    contrast_matrix <- matrix(contrast_matrix, ncol = 1)
  }
  rownames(contrast_matrix) <- levels_present
  colnames(contrast_matrix) <- requested_use
  contrast_matrix
}

run_limma_blocked_de <- function(td, subset_label, feature_gene, group_var = "group", log_elt = "log_q", mixed_model_error = NULL) {
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  if (!(group_var %in% colnames(pd))) {
    return(NULL)
  }

  group_levels <- levels(pd[[group_var]])
  if (length(group_levels) == 0) {
    group_levels <- sanitize_non_missing_levels(pd[[group_var]], column_name = group_var)
  }
  group_levels <- group_levels[group_levels %in% unique(as.character(pd[[group_var]]))]
  if (length(group_levels) < 2) {
    return(NULL)
  }

  contrast_matrix <- build_pairwise_contrast_matrix(group_levels, column_name = group_var)
  if (is.null(contrast_matrix)) {
    return(NULL)
  }

  expr <- get_assay_matrix(td, elt = log_elt)
  if (is.null(dim(expr))) {
    expr <- matrix(expr, nrow = nrow(td), dimnames = list(rownames(td), colnames(td)))
  }
  if (is.null(rownames(expr))) {
    rownames(expr) <- rownames(td)
  }

  design <- stats::model.matrix(stats::as.formula(paste0("~ 0 + ", group_var)), data = pd)
  colnames(design) <- group_levels

  mixed_model_error <- if (is.character(mixed_model_error) && length(mixed_model_error) == 1L && nzchar(mixed_model_error)) {
    mixed_model_error
  } else {
    "unknown error"
  }

  fallback_note <- NULL
  fit <- tryCatch({
    corfit <- limma::duplicateCorrelation(expr, design, block = pd$slide)
    fallback_note <<- paste0(
      "Mixed-model DE fallback used for subset '", subset_label,
      "'. GeomxTools::mixedModelDE failed with: ", mixed_model_error,
      ". limma duplicateCorrelation with slide blocking was used instead."
    )
    limma::lmFit(expr, design, block = pd$slide, correlation = corfit$consensus)
  }, error = function(e) {
    fallback_note <<- paste0(
      "Mixed-model DE fallback used for subset '", subset_label,
      "'. GeomxTools::mixedModelDE failed with: ", mixed_model_error,
      ". limma duplicateCorrelation also failed with: ", conditionMessage(e),
      ". Ordinary limma contrasts were used instead."
    )
    limma::lmFit(expr, design)
  })

  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)

  out <- do.call(rbind, lapply(seq_len(ncol(contrast_matrix)), function(i) {
    tt <- limma::topTable(fit2, coef = i, number = Inf, sort.by = "none")
    tt$Feature <- rownames(tt)
    tt$Gene <- feature_gene[tt$Feature]
    tt$Gene[is.na(tt$Gene)] <- tt$Feature[is.na(tt$Gene)]
    tt$Subset <- subset_label
    tt$Contrast <- colnames(contrast_matrix)[i]
    tt[, c("Feature", "Gene", "Subset", "Contrast", "logFC", "P.Value", "adj.P.Val"), drop = FALSE]
  }))

  colnames(out)[colnames(out) == "logFC"] <- "Estimate"
  colnames(out)[colnames(out) == "P.Value"] <- "Pr(>|t|)"
  colnames(out)[colnames(out) == "adj.P.Val"] <- "FDR"
  out <- orient_de_result_contrasts(out, column_name = group_var)
  attr(out, "de_note") <- fallback_note
  out
}

# One linear mixed model is fitted per gene, which takes tens of minutes on a
# whole-transcriptome panel when run on a single core. Large panels are spread
# over a local PSOCK cluster (works on Windows, macOS and Linux). Set the
# GDSP_DAVIS_DE_CORES environment variable to choose the number of workers;
# 1 restores the original single-core behaviour.
de_mixed_model_cores <- function(n_features = 0L) {
  configured <- suppressWarnings(as.integer(Sys.getenv("GDSP_DAVIS_DE_CORES", unset = "")))
  if (is.finite(configured) && !is.na(configured) && configured >= 1L) {
    return(configured)
  }
  if (!is.finite(n_features) || n_features < 2000L) {
    return(1L)
  }
  available <- suppressWarnings(as.integer(parallel::detectCores(logical = FALSE)))
  if (!is.finite(available) || is.na(available) || available < 2L) {
    return(1L)
  }
  as.integer(max(1L, min(8L, available - 1L)))
}

run_group_de <- function(td, subset_label, feature_gene, group_var = "group", log_elt = "log_q", min_group_n = 2) {
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  if (!(group_var %in% colnames(pd))) {
    return(NULL)
  }

  if (!("slide" %in% colnames(pd))) {
    if ("slide_id" %in% colnames(pd)) {
      pd$slide <- pd$slide_id
    } else {
      pd$slide <- rownames(pd)
    }
  }

  group_values <- clean_text(pd[[group_var]])
  group_values[!nzchar(group_values)] <- NA_character_
  slide_values <- clean_text(pd$slide)
  slide_values[!nzchar(slide_values)] <- NA_character_

  keep_idx <- !is.na(group_values) & !is.na(slide_values)
  td <- td[, keep_idx]
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)

  if (!(group_var %in% colnames(pd)) || ncol(td) == 0) {
    return(NULL)
  }

  group_values <- clean_text(pd[[group_var]])
  slide_values <- clean_text(if ("slide" %in% colnames(pd)) pd$slide else pd$slide_id)

  if (identical(group_var, "group")) {
    preferred_levels <- c("Control", "Treatment")
    present_levels <- unique(group_values[!is.na(group_values)])
    group_levels <- c(preferred_levels[preferred_levels %in% present_levels], setdiff(present_levels, preferred_levels))
  } else {
    group_levels <- unique(group_values[!is.na(group_values)])
  }

  pd[[group_var]] <- factor(group_values, levels = group_levels)
  pd$slide <- factor(slide_values)
  Biobase::pData(td) <- pd

  groups_present <- levels(pd[[group_var]])[levels(pd[[group_var]]) %in% unique(as.character(pd[[group_var]]))]
  if (length(groups_present) < 2) {
    return(NULL)
  }

  grp_tab <- table(pd[[group_var]])
  valid_levels <- names(grp_tab)[grp_tab >= min_group_n]
  if (length(valid_levels) < 2) {
    return(NULL)
  }

  keep_idx <- as.character(pd[[group_var]]) %in% valid_levels
  td <- td[, keep_idx]
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  pd[[group_var]] <- factor(clean_text(pd[[group_var]]), levels = valid_levels)
  pd$slide <- factor(clean_text(pd$slide))
  Biobase::pData(td) <- pd

  if (length(unique(as.character(pd$slide))) < 2) {
    return(
      run_pairwise_de(
        td,
        subset_label = subset_label,
        feature_gene = feature_gene,
        compare_col = group_var,
        log_elt = log_elt,
        requested_contrasts = character()
      )
    )
  }

  model_formula <- stats::as.formula(paste0("~ ", group_var, " + (1 | slide)"))

  mm_cores <- de_mixed_model_cores(nrow(td))
  mm_started <- Sys.time()
  message(
    "[GeomxFlow] Mixed-model DE for '", subset_label, "': ", ncol(td), " AOIs, ",
    nrow(td), " genes, ", mm_cores, " core(s). Started at ", format(mm_started, "%H:%M:%S"), "."
  )

  mixed_model_error <- NULL
  out <- tryCatch(
    GeomxTools::mixedModelDE(
      td,
      elt = log_elt,
      modelFormula = model_formula,
      groupVar = group_var,
      nCores = mm_cores,
      multiCore = FALSE
    ),
    error = function(e) {
      mixed_model_error <<- conditionMessage(e)
      NULL
    }
  )
  message(
    "[GeomxFlow] Mixed-model DE for '", subset_label, "' finished in ",
    round(as.numeric(difftime(Sys.time(), mm_started, units = "mins")), 1), " min."
  )

  if (!is.null(out)) {
    formatted_out <- tryCatch(
      format_mixed_model_de(out, subset_label, feature_gene, group_var = group_var),
      error = function(e) {
        mixed_model_error <<- paste(
          c(
            mixed_model_error %||% character(),
            paste0("mixedModelDE output formatting failed: ", conditionMessage(e))
          ),
          collapse = " | "
        )
        NULL
      }
    )
    if (!is.null(formatted_out) && nrow(formatted_out) > 0) {
      return(formatted_out)
    }
  }

  tryCatch(
    run_limma_blocked_de(
      td,
      subset_label = subset_label,
      feature_gene = feature_gene,
      group_var = group_var,
      log_elt = log_elt,
      mixed_model_error = mixed_model_error
    ),
    error = function(e) {
      stop(
        "Mixed-model differential analysis failed for subset '", subset_label,
        "'. GeomxTools::mixedModelDE error: ", mixed_model_error %||% "unknown error",
        ". limma fallback error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )
}

run_pairwise_de <- function(
    td,
    subset_label,
    feature_gene,
    compare_col = "Segment",
    log_elt = "log_q",
    requested_contrasts = character()
) {
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  if (!(compare_col %in% colnames(pd))) {
    return(NULL)
  }

  compare_values <- normalize_pairwise_level_values(pd[[compare_col]], column_name = compare_col)
  compare_values[!nzchar(compare_values)] <- NA_character_
  keep_idx <- !is.na(compare_values)
  td <- td[, keep_idx]
  if (ncol(td) == 0) {
    return(NULL)
  }

  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  compare_values <- normalize_pairwise_level_values(pd[[compare_col]], column_name = compare_col)
  compare_levels <- sanitize_non_missing_levels(compare_values, column_name = compare_col)
  if (length(compare_levels) < 2) {
    return(NULL)
  }

  contrast_matrix <- build_pairwise_contrast_matrix(
    compare_levels,
    column_name = compare_col,
    requested_contrasts = requested_contrasts
  )
  if (is.null(contrast_matrix)) {
    return(NULL)
  }
  requested_use <- colnames(contrast_matrix)

  pd[[compare_col]] <- factor(compare_values, levels = compare_levels)
  Biobase::pData(td) <- pd

  expr <- get_assay_matrix(td, elt = log_elt)
  if (is.null(dim(expr))) {
    expr <- matrix(expr, nrow = nrow(td), dimnames = list(rownames(td), colnames(td)))
  }
  if (is.null(rownames(expr))) {
    rownames(expr) <- rownames(td)
  }

  design <- stats::model.matrix(stats::as.formula(paste0("~ 0 + ", compare_col)), data = pd)
  colnames(design) <- levels(pd[[compare_col]])

  fit <- limma::lmFit(expr, design)
  fit2 <- limma::contrasts.fit(fit, contrast_matrix)
  fit2 <- limma::eBayes(fit2)

  out <- do.call(rbind, lapply(seq_len(ncol(contrast_matrix)), function(i) {
    tt <- limma::topTable(fit2, coef = i, number = Inf, sort.by = "none")
    tt$Feature <- rownames(tt)
    tt$Gene <- feature_gene[tt$Feature]
    tt$Gene[is.na(tt$Gene)] <- tt$Feature[is.na(tt$Gene)]
    tt$Subset <- subset_label
    tt$Contrast <- colnames(contrast_matrix)[i]
    tt[, c("Feature", "Gene", "Subset", "Contrast", "logFC", "P.Value", "adj.P.Val"), drop = FALSE]
  }))

  colnames(out)[colnames(out) == "logFC"] <- "Estimate"
  colnames(out)[colnames(out) == "P.Value"] <- "Pr(>|t|)"
  colnames(out)[colnames(out) == "adj.P.Val"] <- "FDR"
  orient_de_result_contrasts(out, column_name = compare_col)
}

run_within_donor_pairwise_de <- function(
    td,
    donor_col = "donor_id",
    compare_col = "Segment",
    requested_contrasts = character(),
    feature_gene,
    log_elt = "log_q"
) {
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  if (!(donor_col %in% colnames(pd)) || !(compare_col %in% colnames(pd))) {
    return(data.frame())
  }

  donor_values <- clean_text(pd[[donor_col]])
  compare_values <- normalize_pairwise_level_values(pd[[compare_col]], column_name = compare_col)
  donor_values[!nzchar(donor_values)] <- NA_character_
  compare_values[!nzchar(compare_values)] <- NA_character_

  keep_idx <- !is.na(donor_values) & !is.na(compare_values)
  td <- td[, keep_idx]
  if (ncol(td) == 0) {
    return(data.frame())
  }

  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  pd[[donor_col]] <- donor_values[keep_idx]
  pd[[compare_col]] <- compare_values[keep_idx]
  Biobase::pData(td) <- pd

  donor_levels <- sanitize_non_missing_levels(pd[[donor_col]])
  if (length(donor_levels) == 0) {
    return(data.frame())
  }

  donor_results <- lapply(donor_levels, function(donor_value) {
    donor_idx <- clean_text(Biobase::pData(td)[[donor_col]]) == donor_value
    td_donor <- td[, donor_idx]
    if (ncol(td_donor) == 0) {
      return(NULL)
    }

    pd_donor <- as.data.frame(Biobase::pData(td_donor), stringsAsFactors = FALSE)
    compare_levels <- sanitize_non_missing_levels(pd_donor[[compare_col]], column_name = compare_col)
    if (length(compare_levels) < 2) {
      return(NULL)
    }

    requested_use <- make_requested_pairwise_contrasts(compare_levels, requested = requested_contrasts, column_name = compare_col)
    if (length(requested_use) == 0) {
      return(NULL)
    }

    compare_factor <- factor(
      normalize_pairwise_level_values(pd_donor[[compare_col]], column_name = compare_col),
      levels = compare_levels
    )
    pd_donor[[compare_col]] <- compare_factor
    Biobase::pData(td_donor) <- pd_donor

    expr <- get_assay_matrix(td_donor, elt = log_elt)
    if (is.null(dim(expr))) {
      expr <- matrix(expr, nrow = nrow(td_donor), dimnames = list(rownames(td_donor), colnames(td_donor)))
    }
    if (is.null(rownames(expr))) {
      rownames(expr) <- rownames(td_donor)
    }

    design <- stats::model.matrix(~ 0 + compare_factor)
    colnames(design) <- levels(compare_factor)

    contrast_list <- lapply(requested_use, function(cc) {
      parts <- strsplit(cc, " - ", fixed = TRUE)[[1]]
      contrast_vec <- setNames(rep(0, ncol(design)), colnames(design))
      contrast_vec[parts[1]] <- 1
      contrast_vec[parts[2]] <- -1
      contrast_vec
    })
    contrast_matrix <- do.call(cbind, contrast_list)
    if (is.null(dim(contrast_matrix))) {
      contrast_matrix <- matrix(contrast_matrix, ncol = 1)
    }
    rownames(contrast_matrix) <- colnames(design)
    colnames(contrast_matrix) <- requested_use

    fit <- limma::lmFit(expr, design)
    fit2 <- limma::contrasts.fit(fit, contrast_matrix)
    fit2 <- limma::eBayes(fit2)

    do.call(rbind, lapply(seq_len(ncol(contrast_matrix)), function(i) {
      tt <- limma::topTable(fit2, coef = i, number = Inf, sort.by = "none")
      tt$Feature <- rownames(tt)
      tt$Gene <- feature_gene[tt$Feature]
      tt$Gene[is.na(tt$Gene)] <- tt$Feature[is.na(tt$Gene)]
      tt$Subset <- make_within_donor_subset_label(donor_value)
      tt$Contrast <- colnames(contrast_matrix)[i]
      tt$Donor <- donor_value
      tt[, c("Feature", "Gene", "Subset", "Contrast", "Donor", "logFC", "P.Value", "adj.P.Val"), drop = FALSE]
    }))
  })

  donor_results <- Filter(Negate(is.null), donor_results)
  if (length(donor_results) == 0) {
    return(data.frame())
  }

  out <- do.call(rbind, donor_results)
  colnames(out)[colnames(out) == "logFC"] <- "Estimate"
  colnames(out)[colnames(out) == "P.Value"] <- "Pr(>|t|)"
  colnames(out)[colnames(out) == "adj.P.Val"] <- "FDR"
  out
}

standardize_de_table <- function(df) {
  if (!("Gene" %in% colnames(df))) {
    if ("TargetName" %in% colnames(df)) {
      df$Gene <- df$TargetName
    } else if ("gene" %in% colnames(df)) {
      df$Gene <- df$gene
    } else if ("Feature" %in% colnames(df)) {
      df$Gene <- df$Feature
    }
  }

  if (!("Subset" %in% colnames(df))) {
    df$Subset <- "all"
  }

  df$Gene <- as.character(df$Gene)
  df$Estimate <- suppressWarnings(as.numeric(df$Estimate))
  df$`Pr(>|t|)` <- suppressWarnings(as.numeric(df$`Pr(>|t|)`))
  df$FDR <- suppressWarnings(as.numeric(df$FDR))
  df$Estimate[is.na(df$Estimate)] <- 0
  df$`Pr(>|t|)`[is.na(df$`Pr(>|t|)`)] <- 1
  df$FDR[is.na(df$FDR)] <- 1
  df
}

subset_by_subset_label <- function(td, subset_label, de_mode = "group", within_donor_col = "donor_id") {
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  mode_spec <- get_de_mode_spec(de_mode)
  subset_label_clean <- clean_text(subset_label)

  if (identical(de_mode, "within_donor_pairwise")) {
    donor_value <- sub("^within_", "", subset_label_clean)
    if (!(within_donor_col %in% colnames(pd))) {
      return(td[, FALSE])
    }
    return(td[, clean_text(pd[[within_donor_col]]) == donor_value])
  }

  if (identical(mode_spec$compare_col, "group") && "Segment" %in% colnames(pd)) {
    segment_values <- sanitize_non_missing_levels(pd$Segment, column_name = "Segment")
    segment_labels <- vapply(segment_values, make_de_subset_label, character(1))
    hit <- match(subset_label_clean, clean_text(segment_labels))
    if (!is.na(hit)) {
      segment_value <- segment_values[hit]
      return(td[, normalize_pairwise_level_values(pd$Segment, column_name = "Segment") == segment_value])
    }
  }

  if (identical(subset_label_clean, "SMA_GFP_pooled_from_Segment") && "SegmentClass" %in% colnames(pd)) {
    return(td[, as.character(pd$SegmentClass) == "SMA_GFP_pos"])
  }

  if (grepl("^Segment__", subset_label_clean) && "Segment" %in% colnames(pd)) {
    seg_key <- sub("^Segment__", "", subset_label_clean)
    segment_values <- sanitize_non_missing_levels(pd$Segment, column_name = "Segment")
    segment_keys <- c(clean_text(segment_values), safe_name(segment_values))
    segment_lookup <- c(segment_values, segment_values)
    hit <- match(seg_key, segment_keys)
    if (!is.na(hit)) {
      segment_value <- segment_lookup[hit]
      return(td[, normalize_pairwise_level_values(pd$Segment, column_name = "Segment") == segment_value])
    }
  }

  if (identical(mode_spec$compare_col, "Segment") && "group" %in% colnames(pd)) {
    group_values <- clean_text(pd$group)
    return(td[, group_values == subset_label_clean])
  }

  td
}

subset_by_contrast_groups <- function(td, contrast_str, group_var = "group", column_name = group_var) {
  parts <- strsplit(as.character(contrast_str), " - ", fixed = TRUE)[[1]]
  if (length(parts) != 2) {
    return(td)
  }
  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  if (!(group_var %in% colnames(pd))) {
    return(td)
  }
  column_values <- normalize_pairwise_level_values(pd[[group_var]], column_name = column_name)
  contrast_parts <- normalize_pairwise_level_values(parts, column_name = column_name)
  td[, column_values %in% contrast_parts]
}

get_de_metric_values <- function(df, significance_metric = "fdr") {
  if (identical(significance_metric, "p_value")) {
    return(df$`Pr(>|t|)`)
  }

  df$FDR
}

get_de_metric_label <- function(significance_metric = "fdr") {
  if (identical(significance_metric, "p_value")) {
    "P value"
  } else {
    "FDR"
  }
}

get_de_metric_threshold <- function(significance_metric = "fdr", p_cut = 0.05, fdr_cut = 0.05) {
  if (identical(significance_metric, "p_value")) {
    p_cut
  } else {
    fdr_cut
  }
}

add_volcano_colors <- function(df, lfc_cut = 0.5, p_cut = 0.05, fdr_cut = 0.05, significance_metric = "fdr") {
  metric_vals <- get_de_metric_values(df, significance_metric = significance_metric)
  metric_label <- get_de_metric_label(significance_metric = significance_metric)
  metric_thr <- get_de_metric_threshold(significance_metric = significance_metric, p_cut = p_cut, fdr_cut = fdr_cut)

  df$Color <- "NS"
  df$Color[metric_vals < metric_thr] <- paste0(metric_label, " < ", format(metric_thr, trim = TRUE))
  df$Color[metric_vals < 0.001] <- paste0(metric_label, " < 0.001")
  df$Color[abs(df$Estimate) < lfc_cut] <- "NS"
  df$Color <- factor(
    df$Color,
    levels = c("NS", paste0(metric_label, " < ", format(metric_thr, trim = TRUE)), paste0(metric_label, " < 0.001"))
  )
  df
}

volcano_color_values <- function(color_values) {
  color_values <- as.character(color_values %||% character())
  color_values <- unique(color_values[!is.na(color_values) & nzchar(color_values)])
  if (length(color_values) == 0) {
    return(c("NS" = "gray"))
  }

  base_map <- c(
    "NS" = "gray",
    "sig_1" = "lightblue",
    "sig_2" = "dodgerblue"
  )

  sig_values <- setdiff(color_values, "NS")
  sig_map <- stats::setNames(base_map[seq_len(min(length(sig_values), 2L)) + 1L], sig_values[seq_len(min(length(sig_values), 2L))])
  if (length(sig_values) > 2) {
    extra_vals <- sig_values[-seq_len(2L)]
    extra_cols <- grDevices::hcl.colors(length(extra_vals), palette = "Set 2")
    sig_map <- c(sig_map, stats::setNames(extra_cols, extra_vals))
  }

  out <- c()
  if ("NS" %in% color_values) {
    out <- c(out, base_map["NS"])
    names(out)[length(out)] <- "NS"
  }
  if (length(sig_map) > 0) {
    out <- c(out, sig_map)
  }
  out
}

get_sig_df <- function(df_colored, lfc_cut = 0.5, p_cut = 0.05, fdr_cut = 0.05, significance_metric = "fdr") {
  metric_vals <- get_de_metric_values(df_colored, significance_metric = significance_metric)
  metric_thr <- get_de_metric_threshold(significance_metric = significance_metric, p_cut = p_cut, fdr_cut = fdr_cut)
  dplyr::filter(df_colored, abs(Estimate) >= lfc_cut & metric_vals < metric_thr)
}

get_top_sig_label_df <- function(df_colored, n_label = 50, lfc_cut = 0.5, p_cut = 0.05, fdr_cut = 0.05, significance_metric = "fdr") {
  sig <- get_sig_df(
    df_colored,
    lfc_cut = lfc_cut,
    p_cut = p_cut,
    fdr_cut = fdr_cut,
    significance_metric = significance_metric
  )
  if (nrow(sig) == 0) {
    return(sig[0, , drop = FALSE])
  }

  metric_vals <- get_de_metric_values(sig, significance_metric = significance_metric)
  sig$MetricValue <- metric_vals
  sig <- sig |>
    dplyr::arrange(MetricValue, dplyr::desc(abs(Estimate)), `Pr(>|t|)`)

  sig <- sig[!duplicated(sig$Gene), , drop = FALSE]
  utils::head(sig, n_label)
}

make_de_volcano_entry <- function(
    df,
    lfc_cut = 0.5,
    p_cut = 0.05,
    fdr_cut = 0.05,
    n_label = 50,
    significance_metric = "fdr"
) {
  metric_label <- get_de_metric_label(significance_metric = significance_metric)
  metric_thr <- get_de_metric_threshold(significance_metric = significance_metric, p_cut = p_cut, fdr_cut = fdr_cut)
  df <- add_volcano_colors(df, lfc_cut, p_cut, fdr_cut, significance_metric)
  label_df <- get_top_sig_label_df(df, n_label, lfc_cut, p_cut, fdr_cut, significance_metric)
  df$MetricValue <- get_de_metric_values(df, significance_metric = significance_metric)
  label_df$MetricValue <- get_de_metric_values(label_df, significance_metric = significance_metric)
  df$neglog10Metric <- -log10(pmax(df$MetricValue, 1e-300))
  label_df$neglog10Metric <- -log10(pmax(label_df$MetricValue, 1e-300))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = Estimate, y = neglog10Metric, color = Color)) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
    ggplot2::geom_hline(yintercept = -log10(metric_thr), linetype = "dashed") +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_color_manual(values = volcano_color_values(df$Color), drop = FALSE) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = "Estimate", y = paste0("-log10(", metric_label, ")"), color = NULL)

  if (nrow(label_df) > 0) {
    p <- p + ggrepel::geom_text_repel(
      data = label_df,
      inherit.aes = FALSE,
      ggplot2::aes(x = Estimate, y = neglog10Metric, label = Gene),
      size = 3,
      max.overlaps = Inf
    )
  }

  make_plot_entry(function() print(p), width = 8, height = 8)
}

resolve_td_feature_ids <- function(keys, td) {
  keys <- as.character(keys %||% character())
  if (length(keys) == 0) {
    return(character())
  }

  td_rows <- rownames(td) %||% character()
  map_df <- data.frame(
    lookup = td_rows,
    td_row = td_rows,
    priority = 1L,
    stringsAsFactors = FALSE
  )

  fdat <- tryCatch(
    as.data.frame(Biobase::fData(td), stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) data.frame(stringsAsFactors = FALSE)
  )

  if (nrow(fdat) > 0) {
    alias_cols <- intersect(c("TargetName", "Gene", "Target", "Symbol", "SYMBOL", "Name"), colnames(fdat))
    if (length(alias_cols) > 0) {
      alias_map <- do.call(rbind, lapply(alias_cols, function(col_nm) {
        vals <- as.character(fdat[[col_nm]])
        data.frame(
          lookup = vals,
          td_row = td_rows,
          priority = 2L,
          stringsAsFactors = FALSE
        )
      }))
      map_df <- rbind(map_df, alias_map)
    }
  }

  map_df$lookup <- clean_text(map_df$lookup)
  map_df$td_row <- as.character(map_df$td_row)
  map_df <- map_df[!is.na(map_df$lookup) & nzchar(map_df$lookup) & !is.na(map_df$td_row) & nzchar(map_df$td_row), , drop = FALSE]
  if (nrow(map_df) == 0) {
    return(rep(NA_character_, length(keys)))
  }

  ord <- order(map_df$lookup, map_df$priority, map_df$td_row)
  map_df <- map_df[ord, , drop = FALSE]
  map_df <- map_df[!duplicated(map_df$lookup), c("lookup", "td_row"), drop = FALSE]

  lookup_keys <- clean_text(keys)
  matched <- map_df$td_row[match(lookup_keys, map_df$lookup)]
  matched[is.na(lookup_keys) | !nzchar(lookup_keys)] <- NA_character_
  matched
}

make_de_ma_entry <- function(
    df,
    td,
    norm_elt = "q_norm",
    lfc_cut = 0.5,
    p_cut = 0.05,
    fdr_cut = 0.05,
    n_label = 50,
    significance_metric = "fdr"
) {
  metric_label <- get_de_metric_label(significance_metric = significance_metric)
  df <- add_volcano_colors(df, lfc_cut, p_cut, fdr_cut, significance_metric)
  meanexp <- rowMeans(get_assay_matrix(td, norm_elt), na.rm = TRUE)
  names(meanexp) <- rownames(td)

  feature_keys <- if ("Feature" %in% colnames(df)) as.character(df$Feature) else rep(NA_character_, nrow(df))
  gene_keys <- if ("Gene" %in% colnames(df)) as.character(df$Gene) else rep(NA_character_, nrow(df))
  meanexp_feature <- unname(meanexp[feature_keys])
  meanexp_gene <- unname(meanexp[gene_keys])
  df$MeanExp <- ifelse(is.na(meanexp_feature), meanexp_gene, meanexp_feature)

  missing_idx <- !is.finite(df$MeanExp)
  if (any(missing_idx)) {
    mapped_rows <- resolve_td_feature_ids(feature_keys[missing_idx], td)
    mapped_missing <- is.na(mapped_rows) | !nzchar(mapped_rows)
    if (any(mapped_missing)) {
      mapped_rows[mapped_missing] <- resolve_td_feature_ids(gene_keys[missing_idx][mapped_missing], td)
    }
    df$MeanExp[missing_idx] <- unname(meanexp[mapped_rows])
  }

  df$MetricValue <- get_de_metric_values(df, significance_metric = significance_metric)
  df$neglog10Metric <- -log10(pmax(df$MetricValue, 1e-300))

  label_df <- get_top_sig_label_df(df, n_label, lfc_cut, p_cut, fdr_cut, significance_metric)
  if (nrow(label_df) > 0) {
    label_feature_keys <- if ("Feature" %in% colnames(label_df)) as.character(label_df$Feature) else rep(NA_character_, nrow(label_df))
    label_gene_keys <- if ("Gene" %in% colnames(label_df)) as.character(label_df$Gene) else rep(NA_character_, nrow(label_df))
    label_feature_mean <- unname(meanexp[label_feature_keys])
    label_gene_mean <- unname(meanexp[label_gene_keys])
    label_df$MeanExp <- ifelse(is.na(label_feature_mean), label_gene_mean, label_feature_mean)

    label_missing <- !is.finite(label_df$MeanExp)
    if (any(label_missing)) {
      label_rows <- resolve_td_feature_ids(label_feature_keys[label_missing], td)
      row_missing <- is.na(label_rows) | !nzchar(label_rows)
      if (any(row_missing)) {
        label_rows[row_missing] <- resolve_td_feature_ids(label_gene_keys[label_missing][row_missing], td)
      }
      label_df$MeanExp[label_missing] <- unname(meanexp[label_rows])
    }
  } else {
    label_df$MeanExp <- numeric()
  }

  plot_df <- subset(df, is.finite(MeanExp) & MeanExp > 0)
  if (nrow(plot_df) == 0) {
    return(make_plot_entry(
      function() {
        graphics::plot.new()
        graphics::title(main = "DE MA Plot")
        graphics::text(0.5, 0.55, "No mean-expression values could be matched to the DE table.")
        graphics::text(0.5, 0.45, "The app tried both assay feature IDs and gene symbols.")
      },
      width = 12,
      height = 8
    ))
  }

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = MeanExp, y = Estimate, size = neglog10Metric, color = Color)
  ) +
    ggplot2::geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
    ggplot2::scale_x_continuous(trans = "log2") +
    ggplot2::geom_point(alpha = 0.55) +
    ggplot2::scale_color_manual(values = volcano_color_values(plot_df$Color), drop = FALSE) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    ggplot2::labs(x = paste0("Mean Expression (", norm_elt, ")"), y = "Estimate", size = paste0("-log10(", metric_label, ")"))

  label_plot_df <- subset(label_df, is.finite(MeanExp) & MeanExp > 0)
  if (nrow(label_plot_df) > 0) {
    p <- p + ggrepel::geom_text_repel(
      data = label_plot_df,
      inherit.aes = FALSE,
      ggplot2::aes(x = MeanExp, y = Estimate, label = Gene),
      size = 3,
      max.overlaps = Inf
    )
  }

  make_plot_entry(function() print(p), width = 12, height = 8)
}

make_de_heatmap_entry <- function(
    df,
    td,
    norm_elt = "q_norm",
    lfc_cut = 0.5,
    p_cut = 0.05,
    fdr_cut = 0.05,
    significance_metric = "fdr",
    max_genes = 50,
    use_cladogram = TRUE,
    annotation_cols = c("Segment", "group", "slide_id")
) {
  dfc <- add_volcano_colors(df, lfc_cut, p_cut, fdr_cut, significance_metric)
  sig <- get_sig_df(dfc, lfc_cut = lfc_cut, p_cut = p_cut, fdr_cut = fdr_cut, significance_metric = significance_metric)
  sig$MetricValue <- get_de_metric_values(sig, significance_metric = significance_metric)
  sig <- sig |>
    dplyr::arrange(MetricValue, dplyr::desc(abs(Estimate)), `Pr(>|t|)`)

  if (nrow(sig) == 0) {
    return(NULL)
  }

  feature_keys <- if ("Feature" %in% colnames(sig)) as.character(sig$Feature) else character()
  gene_keys <- if ("Gene" %in% colnames(sig)) as.character(sig$Gene) else character()
  direct_rows <- unique(c(feature_keys, gene_keys))
  direct_rows <- direct_rows[!is.na(direct_rows) & nzchar(direct_rows)]
  direct_rows <- direct_rows[direct_rows %in% rownames(td)]

  mapped_rows <- direct_rows
  if (length(mapped_rows) < 2) {
    resolved_feature_rows <- resolve_td_feature_ids(feature_keys, td)
    resolved_gene_rows <- resolve_td_feature_ids(gene_keys, td)
    resolved_rows <- unique(c(resolved_feature_rows, resolved_gene_rows))
    resolved_rows <- resolved_rows[!is.na(resolved_rows) & nzchar(resolved_rows)]
    resolved_rows <- resolved_rows[resolved_rows %in% rownames(td)]
    mapped_rows <- unique(c(mapped_rows, resolved_rows))
  }

  if (length(mapped_rows) < 2) {
    fallback_feature_keys <- if ("Feature" %in% colnames(dfc)) as.character(dfc$Feature) else character()
    fallback_gene_keys <- if ("Gene" %in% colnames(dfc)) as.character(dfc$Gene) else character()
    fallback_direct_rows <- unique(c(fallback_feature_keys, fallback_gene_keys))
    fallback_direct_rows <- fallback_direct_rows[!is.na(fallback_direct_rows) & nzchar(fallback_direct_rows)]
    fallback_direct_rows <- fallback_direct_rows[fallback_direct_rows %in% rownames(td)]

    fallback_rows <- unique(c(
      fallback_direct_rows,
      resolve_td_feature_ids(fallback_feature_keys, td),
      resolve_td_feature_ids(fallback_gene_keys, td)
    ))
    fallback_rows <- fallback_rows[!is.na(fallback_rows) & nzchar(fallback_rows)]
    fallback_rows <- fallback_rows[fallback_rows %in% rownames(td)]
    mapped_rows <- unique(c(mapped_rows, fallback_rows))
  }

  genes <- utils::head(mapped_rows, max_genes)
  if (length(genes) < 2) {
    return(NULL)
  }

  mat <- log2(pmax(get_assay_matrix(td[genes, ], norm_elt), 1))
  if (is.null(dim(mat)) || nrow(mat) < 2 || ncol(mat) < 2) {
    return(NULL)
  }

  mat_z <- t(scale(t(mat)))
  mat_z[!is.finite(mat_z)] <- 0
  max_abs <- max(abs(mat_z), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs == 0) {
    max_abs <- 3
  }

  annotation_cols <- unique(as.character(annotation_cols %||% c("Segment", "group", "slide_id")))
  annotation_cols <- annotation_cols[!is.na(annotation_cols) & nzchar(annotation_cols)]
  annotation_cols <- intersect(annotation_cols, colnames(Biobase::pData(td)))
  annotation_df <- as.data.frame(Biobase::pData(td)[, annotation_cols, drop = FALSE], stringsAsFactors = FALSE)
  if (nrow(annotation_df) > 0) {
    rownames(annotation_df) <- colnames(td)
  }
  if (!isTRUE(use_cladogram) && ncol(mat_z) >= 2) {
    ord_fields <- annotation_cols[annotation_cols %in% colnames(annotation_df)]
    if (length(ord_fields) > 0) {
      ord <- do.call(order, c(lapply(ord_fields, function(nm) clean_text(annotation_df[[nm]])), list(na.last = TRUE)))
      mat_z <- mat_z[, ord, drop = FALSE]
      annotation_df <- annotation_df[ord, , drop = FALSE]
    }
  }

  ht <- pheatmap::pheatmap(
    mat_z,
    breaks = seq(-max_abs, max_abs, length.out = 121),
    color = colorRampPalette(c("purple3", "black", "yellow2"))(120),
    show_rownames = TRUE,
    show_colnames = FALSE,
    border_color = NA,
    clustering_method = "average",
    clustering_distance_rows = "correlation",
    clustering_distance_cols = "correlation",
    cluster_rows = isTRUE(use_cladogram),
    cluster_cols = isTRUE(use_cladogram),
    annotation_col = annotation_df,
    silent = TRUE
  )

  make_plot_entry(
    function() {
      grid::grid.newpage()
      grid::grid.draw(ht$gtable)
    },
    width = 12,
    height = 8
  )
}

make_goi_long_df <- function(td, genes, elt = "q_norm") {
  genes <- unique(as.character(genes))
  genes <- genes[genes %in% rownames(td)]
  if (length(genes) == 0) {
    return(data.frame())
  }

  mat <- get_assay_matrix(td, elt = elt)[genes, , drop = FALSE]
  dd <- as.data.frame(t(mat), stringsAsFactors = FALSE, check.names = FALSE)
  dd$sample_id <- rownames(dd)

  ann <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE, check.names = FALSE)
  ann$sample_id <- rownames(ann)

  dd <- dplyr::left_join(dd, ann, by = "sample_id")
  dd <- tidyr::pivot_longer(dd, cols = dplyr::all_of(genes), names_to = "Gene", values_to = "expr")
  dd$expr <- pmax(as.numeric(dd$expr), 1)
  dd
}

make_goi_violin_entry <- function(dd, group_col = "Segment", facet_col = "group") {
  if (nrow(dd) == 0 || !(group_col %in% colnames(dd))) {
    return(NULL)
  }

  dd[[group_col]] <- clean_text(dd[[group_col]])
  keep_idx <- !is.na(dd[[group_col]]) & nzchar(dd[[group_col]]) & dd[[group_col]] != "NA"
  if (!is.null(facet_col) && nzchar(facet_col) && !identical(facet_col, "None") && facet_col %in% colnames(dd)) {
    dd[[facet_col]] <- clean_text(dd[[facet_col]])
    keep_idx <- keep_idx & !is.na(dd[[facet_col]]) & nzchar(dd[[facet_col]]) & dd[[facet_col]] != "NA"
  }
  dd <- dd[keep_idx, , drop = FALSE]
  if (nrow(dd) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(dd, ggplot2::aes_string(x = group_col, y = "expr", fill = group_col, color = group_col)) +
    ggplot2::geom_violin(trim = FALSE, alpha = 0.55) +
    ggplot2::geom_jitter(width = 0.15, size = 1.2, alpha = 0.8) +
    ggplot2::scale_y_continuous(trans = "log2") +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    ) +
    ggplot2::labs(x = group_col, y = "Expression (q_norm, log2 axis)", title = "Genes of Interest: Violin Plot")

  if (!is.null(facet_col) && nzchar(facet_col) && !identical(facet_col, "None") && facet_col %in% colnames(dd)) {
    p <- p + ggplot2::facet_grid(stats::as.formula(paste(facet_col, "~ Gene")), scales = "free_y")
  } else {
    p <- p + ggplot2::facet_wrap(~Gene, scales = "free_y", ncol = 3)
  }

  make_plot_entry(function() print(p), width = 12, height = 8)
}

make_goi_scatter_entry <- function(dd, group_col = "Segment", facet_col = "group") {
  if (nrow(dd) == 0 || !(group_col %in% colnames(dd))) {
    return(NULL)
  }

  dd[[group_col]] <- clean_text(dd[[group_col]])
  keep_idx <- !is.na(dd[[group_col]]) & nzchar(dd[[group_col]]) & dd[[group_col]] != "NA"
  if (!is.null(facet_col) && nzchar(facet_col) && !identical(facet_col, "None") && facet_col %in% colnames(dd)) {
    dd[[facet_col]] <- clean_text(dd[[facet_col]])
    keep_idx <- keep_idx & !is.na(dd[[facet_col]]) & nzchar(dd[[facet_col]]) & dd[[facet_col]] != "NA"
  }
  dd <- dd[keep_idx, , drop = FALSE]
  if (nrow(dd) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(dd, ggplot2::aes_string(x = group_col, y = "expr", color = group_col)) +
    ggplot2::geom_jitter(width = 0.18, size = 2, alpha = 0.85) +
    ggplot2::theme_bw(base_size = 13) +
    ggplot2::scale_y_continuous(trans = "log2") +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
    ) +
    ggplot2::labs(x = group_col, y = "Expression (q_norm, log2 axis)", title = "Genes of Interest: Scatter Plot")

  if (!is.null(facet_col) && nzchar(facet_col) && !identical(facet_col, "None") && facet_col %in% colnames(dd)) {
    p <- p + ggplot2::facet_grid(stats::as.formula(paste(facet_col, "~ Gene")), scales = "free_y")
  } else {
    p <- p + ggplot2::facet_wrap(~Gene, scales = "free_y", ncol = 3)
  }

  make_plot_entry(function() print(p), width = 12, height = 8)
}

run_goi_plot_pipeline <- function(
    target_demoData,
    goi,
    elt = "q_norm",
    violin_group_col = "Segment",
    violin_facet_col = "group",
    scatter_group_col = "group",
    scatter_facet_col = "group"
) {
  load_stage_packages("geomx")

  if (!(elt %in% assay_element_names(target_demoData))) {
    stop("Run normalization before plotting genes of interest, or choose an available normalized assay.", call. = FALSE)
  }

  goi <- unique(as.character(goi))
  goi <- goi[nzchar(goi)]
  available_genes <- goi[goi %in% rownames(target_demoData)]
  missing_genes <- setdiff(goi, available_genes)

  dd <- make_goi_long_df(target_demoData, available_genes, elt = elt)
  violin_entry <- make_goi_violin_entry(dd, group_col = violin_group_col, facet_col = violin_facet_col)
  scatter_entry <- make_goi_scatter_entry(dd, group_col = scatter_group_col, facet_col = scatter_facet_col)

  summary_tbl <- data.frame(
    Metric = c("Requested genes", "Genes found", "Genes missing", "Normalized assay", "Violin group column", "Scatter group column"),
    Value = c(length(goi), length(available_genes), length(missing_genes), elt, violin_group_col, scatter_group_col),
    stringsAsFactors = FALSE
  )

  tables <- list(
    "GOI Plot Summary" = summary_tbl,
    "GOI Genes Used" = data.frame(Gene = goi, FoundInData = goi %in% rownames(target_demoData), stringsAsFactors = FALSE)
  )

  if (nrow(dd) > 0) {
    tables[["GOI Expression Long Table"]] <- dd
  }

  plots <- list()
  if (!is.null(violin_entry)) {
    plots[["GOI Violin Plot"]] <- violin_entry
  }
  if (!is.null(scatter_entry)) {
    plots[["GOI Scatter Plot"]] <- scatter_entry
  }

  list(
    data = target_demoData,
    tables = tables,
    plots = plots,
    genes = available_genes
  )
}

run_differential_pipeline <- function(
    target_demoData,
    de_mode = "group_mixed",
    filter_groups = character(),
    filter_segments = character(),
    group_label = "group",
    segment_label = "Segment",
    within_donor_col = "donor_id",
    within_compare_col = "Segment",
    within_keep_donors = character(),
    within_contrasts = character(),
    pairwise_contrasts = character(),
    norm_elt = "q_norm",
    log_elt = "log_q",
    random_effect_col = "slide_id",
    lfc_cut = 0.5,
    p_cut = 0.05,
    fdr_cut = 0.05,
    top_n_labels = 50,
    significance_metric = "fdr",
    de_heatmap_cladogram = TRUE,
    de_heatmap_annotation_cols = c("Segment", "group", "slide_id")
) {
  load_stage_packages("geomx")
  mode_spec <- get_de_mode_spec(de_mode)
  de_method <- mode_spec$method
  compare_col <- mode_spec$compare_col
  subset_col <- mode_spec$subset_col
  group_display <- clean_text(group_label %||% "group")
  segment_display <- clean_text(segment_label %||% "Segment")
  if (!nzchar(group_display)) {
    group_display <- "group"
  }
  if (!nzchar(segment_display)) {
    segment_display <- "Segment"
  }

  if (!(norm_elt %in% assay_element_names(target_demoData))) {
    stop("The selected normalized assay for differential analysis is not available.", call. = FALSE)
  }

  target_demoData <- ensure_log_assay(target_demoData, source_elt = norm_elt, target_elt = log_elt, overwrite = FALSE)

  pd <- as.data.frame(Biobase::pData(target_demoData), stringsAsFactors = FALSE)
  if (!("slide_id" %in% colnames(pd))) {
    pd$slide_id <- rownames(pd)
  }

  required_cols <- c(compare_col, subset_col)
  missing_cols <- setdiff(required_cols, colnames(pd))
  if (length(missing_cols) > 0) {
    stop(
      "The selected differential-analysis column(s) are not available in the dataset: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  pd$slide_id <- clean_text(pd$slide_id)
  if ("group" %in% colnames(pd)) {
    group_values <- clean_text(pd$group)
    pref_groups <- c("Control", "Treatment")
    group_levels <- c(pref_groups[pref_groups %in% unique(group_values)], setdiff(unique(group_values), pref_groups))
    pd$group <- factor(group_values, levels = group_levels)
  }
  if ("Segment" %in% colnames(pd)) {
    pd$Segment <- factor(
      normalize_pairwise_level_values(pd$Segment, column_name = "Segment"),
      levels = sanitize_non_missing_levels(pd$Segment, column_name = "Segment")
    )
  }
  if (within_donor_col %in% colnames(pd)) {
    pd[[within_donor_col]] <- clean_text(pd[[within_donor_col]])
  }
  if (within_compare_col %in% colnames(pd)) {
    pd[[within_compare_col]] <- normalize_pairwise_level_values(pd[[within_compare_col]], column_name = within_compare_col)
  }
  Biobase::pData(target_demoData) <- pd

  keep_de <- !is.na(pd[[compare_col]]) &
    !is.na(pd[[subset_col]]) &
    pd$slide_id != "No Template Control"

  td <- target_demoData[, keep_de]
  if (ncol(td) == 0) {
    stop("No AOIs remained after applying the differential-analysis filters.", call. = FALSE)
  }

  pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  # The mixed model uses "slide" as its random effect. By default that is the
  # slide, but another blocking column can be chosen, for example the patient
  # or case when several tissue cores share one slide.
  random_effect_col <- clean_text(as.character(random_effect_col %||% "slide_id")[1])
  random_values <- if (!is.na(random_effect_col) && nzchar(random_effect_col) && random_effect_col %in% colnames(pd)) {
    pd[[random_effect_col]]
  } else {
    pd$slide_id
  }
  random_values <- clean_text(as.character(random_values))
  random_values[is.na(random_values) | !nzchar(random_values)] <- clean_text(pd$slide_id)[is.na(random_values) | !nzchar(random_values)]
  pd$slide <- factor(random_values)
  if ("Segment" %in% colnames(pd)) {
    pd$Segment <- factor(
      normalize_pairwise_level_values(pd$Segment, column_name = "Segment"),
      levels = sanitize_non_missing_levels(pd$Segment, column_name = "Segment")
    )
  }
  Biobase::pData(td) <- pd

  compare_vals_all <- normalize_pairwise_level_values(as.character(pd[[compare_col]]), column_name = compare_col)
  subset_vals_all <- normalize_pairwise_level_values(as.character(pd[[subset_col]]), column_name = subset_col)
  same_partner_structure <- identical(compare_vals_all, subset_vals_all)

  used_subset_values <- character()
  de_notes <- character()
  shared_label <- if (isTRUE(same_partner_structure)) {
    paste0("All selected AOIs used (", clean_text(compare_col), " and ", clean_text(subset_col), " are identical)")
  } else {
    paste0(clean_text(subset_col), " subset(s) used")
  }
  filter_groups <- sanitize_non_missing_levels(filter_groups)
  filter_segments <- sanitize_non_missing_levels(filter_segments, column_name = "Segment")
  pairwise_contrasts <- if (identical(de_method, "pairwise")) {
    make_requested_pairwise_contrasts(
      sanitize_non_missing_levels(pd[[compare_col]], column_name = compare_col),
      requested = pairwise_contrasts,
      column_name = compare_col
    )
  } else {
    character()
  }

  subset_filter_values <- if (identical(compare_col, "group")) {
    filter_segments
  } else {
    filter_groups
  }
  subset_filter_values <- sanitize_non_missing_levels(
    subset_filter_values,
    column_name = if (identical(subset_col, "Segment")) "Segment" else subset_col
  )

  if (!isTRUE(same_partner_structure) && length(subset_filter_values) > 0) {
    subset_values_all <- normalize_pairwise_level_values(Biobase::pData(td)[[subset_col]], column_name = subset_col)
    td <- td[, subset_values_all %in% subset_filter_values]
    pd <- as.data.frame(Biobase::pData(td), stringsAsFactors = FALSE)
  }

  if (ncol(td) == 0) {
    stop("No AOIs remained after applying the selected differential-analysis filter.", call. = FALSE)
  }
  Biobase::pData(td) <- pd

  feature_gene <- if ("TargetName" %in% colnames(Biobase::fData(td))) {
    as.character(Biobase::fData(td)$TargetName)
  } else {
    rownames(td)
  }
  names(feature_gene) <- rownames(td)

  subset_values_use <- if (isTRUE(same_partner_structure)) {
    "All Selected AOIs"
  } else if (length(subset_filter_values) > 0) {
    subset_filter_values
  } else {
    sanitize_non_missing_levels(Biobase::pData(td)[[subset_col]], column_name = subset_col)
  }
  subset_values_use <- unique(subset_values_use)

  build_subset_label <- function(subset_value) {
    if (identical(subset_col, "Segment")) {
      make_de_subset_label(subset_value)
    } else {
      clean_text(subset_value)
    }
  }

  de_list <- lapply(subset_values_use, function(subset_value) {
    if (isTRUE(same_partner_structure)) {
      td_subset <- td
    } else {
      subset_values <- normalize_pairwise_level_values(Biobase::pData(td)[[subset_col]], column_name = subset_col)
      td_subset <- td[, subset_values == subset_value]
    }
    if (ncol(td_subset) == 0) {
      return(NULL)
    }

    pd_subset <- as.data.frame(Biobase::pData(td_subset), stringsAsFactors = FALSE)
    compare_levels <- sanitize_non_missing_levels(pd_subset[[compare_col]], column_name = compare_col)
    if (length(compare_levels) < 2) {
      return(NULL)
    }

    subset_label <- build_subset_label(subset_value)
    used_subset_values <<- c(used_subset_values, clean_text(subset_value))

    res <- if (identical(de_method, "pairwise")) {
      run_pairwise_de(
        td_subset,
        subset_label = subset_label,
        feature_gene = feature_gene,
        compare_col = compare_col,
        log_elt = log_elt,
        requested_contrasts = pairwise_contrasts
      )
    } else {
      run_group_de(
        td_subset,
        subset_label = subset_label,
        feature_gene = feature_gene,
        group_var = compare_col,
        log_elt = log_elt
      )
    }

    note <- attr(res, "de_note", exact = TRUE)
    if (is.character(note) && length(note) > 0) {
      de_notes <<- c(de_notes, note[nzchar(note)])
      attr(res, "de_note") <- NULL
    }
    res
  })
  de_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, de_list)
  de_results <- if (length(de_list) > 0) do.call(rbind, de_list) else data.frame()

  if (nrow(de_results) == 0) {
    if (identical(compare_col, "group")) {
      stop("No selected segments contained at least two ", group_display, " levels for differential analysis.", call. = FALSE)
    } else {
      stop("No selected groups contained at least two ", segment_display, " levels for differential analysis.", call. = FALSE)
    }
  }

  used_subset_values <- unique(used_subset_values)
  de_results <- standardize_de_table(de_results)

  sig_metric_threshold <- get_de_metric_threshold(significance_metric = significance_metric, p_cut = p_cut, fdr_cut = fdr_cut)
  de_significant <- if (nrow(de_results) == 0) {
    de_results
  } else {
    metric_vals <- get_de_metric_values(de_results, significance_metric = significance_metric)
    de_results[abs(de_results$Estimate) >= lfc_cut & metric_vals < sig_metric_threshold, , drop = FALSE]
  }

  de_summary <- if (nrow(de_results) == 0) {
    data.frame(
      Subset = "No valid subsets",
      Contrast = "No valid contrasts",
      Rows = 0,
      Significant = 0,
      stringsAsFactors = FALSE
    )
  } else {
    combo_df <- unique(de_results[, c("Subset", "Contrast"), drop = FALSE])
    do.call(rbind, lapply(seq_len(nrow(combo_df)), function(i) {
      dcc <- de_results[de_results$Subset == combo_df$Subset[i] & de_results$Contrast == combo_df$Contrast[i], , drop = FALSE]
      data.frame(
        Subset = combo_df$Subset[i],
        Contrast = combo_df$Contrast[i],
        Rows = nrow(dcc),
        Significant = sum(
          abs(dcc$Estimate) >= lfc_cut &
            get_de_metric_values(dcc, significance_metric = significance_metric) <
              get_de_metric_threshold(significance_metric = significance_metric, p_cut = p_cut, fdr_cut = fdr_cut),
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }))
  }

  filter_stub <- c()
  if (length(filter_groups) > 0) {
    filter_stub <- c(filter_stub, paste0(group_display, "=", paste(filter_groups, collapse = ",")))
  }
  if (length(filter_segments) > 0) {
    filter_stub <- c(filter_stub, paste0(segment_display, "=", paste(filter_segments, collapse = ",")))
  }
  if (length(pairwise_contrasts) > 0) {
    filter_stub <- c(filter_stub, paste0("pairwise=", paste(pairwise_contrasts, collapse = ",")))
  }
  if (length(used_subset_values) > 0) {
    filter_stub <- c(filter_stub, paste0("used_", safe_name(subset_col), "=", paste(used_subset_values, collapse = ",")))
  }
  filter_stub <- if (length(filter_stub) > 0) paste(filter_stub, collapse = " | ") else "All AOIs"

  plot_entries <- list()
  if (nrow(de_results) > 0) {
    combo_df <- unique(de_results[, c("Subset", "Contrast"), drop = FALSE])

    for (i in seq_len(nrow(combo_df))) {
      subset_label <- combo_df$Subset[i]
      contrast_label <- combo_df$Contrast[i]
      dcc <- de_results[de_results$Subset == subset_label & de_results$Contrast == contrast_label, , drop = FALSE]
      td_subset <- subset_by_subset_label(td, subset_label, de_mode = de_mode, within_donor_col = within_donor_col)
      td_use <- subset_by_contrast_groups(
        td_subset,
        contrast_label,
        group_var = compare_col,
        column_name = compare_col
      )
      td_ma_use <- td_use
      if (ncol(td_ma_use) == 0) {
        td_ma_use <- td_subset
      }
      if (ncol(td_ma_use) == 0) {
        td_ma_use <- td
      }
      td_heatmap_use <- td_use
      if (ncol(td_heatmap_use) < 2) {
        td_heatmap_use <- td_subset
      }
      if (ncol(td_heatmap_use) < 2) {
        td_heatmap_use <- td
      }
      label_stub <- paste(subset_label, contrast_label, sep = " | ")

      plot_entries[[paste0("DE Volcano: ", label_stub)]] <- make_de_volcano_entry(
        dcc,
        lfc_cut = lfc_cut,
        p_cut = p_cut,
        fdr_cut = fdr_cut,
        n_label = top_n_labels,
        significance_metric = significance_metric
      )

      plot_entries[[paste0("DE MA: ", label_stub)]] <- make_de_ma_entry(
        dcc,
        td_ma_use,
        norm_elt = norm_elt,
        lfc_cut = lfc_cut,
        p_cut = p_cut,
        fdr_cut = fdr_cut,
        n_label = top_n_labels,
        significance_metric = significance_metric
      )

      heatmap_entry <- make_de_heatmap_entry(
        dcc,
        td_heatmap_use,
        norm_elt = norm_elt,
        lfc_cut = lfc_cut,
        p_cut = p_cut,
        fdr_cut = fdr_cut,
        significance_metric = significance_metric,
        use_cladogram = de_heatmap_cladogram,
        annotation_cols = de_heatmap_annotation_cols
      )
      if (!is.null(heatmap_entry)) {
        plot_entries[[paste0("DE Heatmap: ", label_stub)]] <- heatmap_entry
      }
    }
  }

  parameter_names <- c(
    "Differential analysis mode",
    "Differential analysis method",
    "Comparison column",
    paste0(clean_text(subset_col), " filter"),
    shared_label,
    "Normalized assay",
    "Log assay",
    "Significance metric",
    "Use DE heatmap cladogram",
    "DE heatmap annotation columns",
    "logFC cutoff",
    "P value cutoff",
    "FDR cutoff",
    "Top labels"
  )
  parameter_values <- c(
    paste0(tools::toTitleCase(de_method), ": ", if (identical(compare_col, "group")) group_display else segment_display),
    tools::toTitleCase(de_method),
    if (identical(compare_col, "group")) group_display else segment_display,
    if (length(subset_filter_values) > 0) paste(subset_filter_values, collapse = ", ") else "All",
    if (length(used_subset_values) > 0) paste(used_subset_values, collapse = ", ") else "None",
    norm_elt,
    log_elt,
    significance_metric,
    de_heatmap_cladogram,
    paste(de_heatmap_annotation_cols, collapse = ", "),
    lfc_cut,
    p_cut,
    fdr_cut,
    top_n_labels
  )

  if (identical(de_method, "pairwise")) {
    parameter_names <- c(parameter_names[1:3], "Pairwise contrasts", parameter_names[-(1:3)])
    parameter_values <- c(
      parameter_values[1:3],
      if (length(pairwise_contrasts) > 0) paste(pairwise_contrasts, collapse = ", ") else "All available per subset",
      parameter_values[-(1:3)]
    )
  }

  de_tables <- list(
    "DE Results" = de_results,
    "DE Significant Results" = de_significant,
    "DE Parameters Used" = data.frame(
      Parameter = parameter_names,
      Value = parameter_values,
      stringsAsFactors = FALSE
    ),
    "DE Summary" = de_summary
  )
  if (nrow(de_results) > 0 && all(c("Subset", "Contrast") %in% colnames(de_results))) {
    combo_df_tables <- unique(de_results[, c("Subset", "Contrast"), drop = FALSE])
    for (i in seq_len(nrow(combo_df_tables))) {
      subset_label <- clean_text(combo_df_tables$Subset[i])
      contrast_label <- clean_text(combo_df_tables$Contrast[i])
      label_stub <- paste(subset_label, contrast_label, sep = " | ")
      de_tables[[paste0("DE Results: ", label_stub)]] <- de_results[
        clean_text(de_results$Subset) == subset_label & clean_text(de_results$Contrast) == contrast_label,
        , drop = FALSE
      ]
      de_tables[[paste0("DE Significant Results: ", label_stub)]] <- de_significant[
        clean_text(de_significant$Subset) == subset_label & clean_text(de_significant$Contrast) == contrast_label,
        , drop = FALSE
      ]
    }
  }
  if (length(de_notes) > 0) {
    de_tables[["DE Notes"]] <- data.frame(
      Note = unique(de_notes),
      stringsAsFactors = FALSE
    )
  }

  list(
    data = target_demoData,
    analysis_data = td,
    tables = de_tables,
    plots = plot_entries,
    notes = unique(de_notes)
  )
}

pathway_choice_label <- function(subset_value, contrast_value) {
  paste(clean_text(subset_value), clean_text(contrast_value), sep = " | ")
}

pathway_guess_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) {
    return(NULL)
  }
  hit[1]
}

standardize_pathway_de <- function(df) {
  gene_col <- pathway_guess_col(df, c("Gene", "gene", "SYMBOL", "Symbol", "TargetName"))
  lfc_col <- pathway_guess_col(df, c("Estimate", "logFC", "estimate", "log2FoldChange", "avg_log2FC"))
  p_col <- pathway_guess_col(df, c("Pr(>|t|)", "P.Value", "pvalue", "p_value", "pval", "FDR"))
  subset_col <- pathway_guess_col(df, c("Subset", "subset"))
  contrast_col <- pathway_guess_col(df, c("Contrast", "contrast"))

  if (is.null(gene_col) || is.null(lfc_col) || is.null(p_col)) {
    stop("The selected DE table does not include the columns needed for pathway analysis.", call. = FALSE)
  }

  data.frame(
    GeneSymbol = clean_text(df[[gene_col]]),
    Subset = if (!is.null(subset_col)) clean_text(df[[subset_col]]) else "ALL",
    Contrast = if (!is.null(contrast_col)) clean_text(df[[contrast_col]]) else "ALL",
    logFC = suppressWarnings(as.numeric(df[[lfc_col]])),
    pvalue = suppressWarnings(as.numeric(df[[p_col]])),
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(!is.na(GeneSymbol), nzchar(GeneSymbol), !is.na(logFC), !is.na(pvalue))
}

get_pathway_org_config <- function(organism = "human") {
  organism <- tolower(clean_text(organism))
  if (identical(organism, "mouse")) {
    return(list(
      organism = "mouse",
      orgdb_pkg = "org.Mm.eg.db",
      kegg_code = "mmu",
      msig_species = "Mus musculus",
      msig_db_species = "MM"
    ))
  }

  list(
    organism = "human",
    orgdb_pkg = "org.Hs.eg.db",
    kegg_code = "hsa",
    msig_species = "Homo sapiens",
    msig_db_species = "HS"
  )
}

get_pathway_orgdb <- function(orgdb_pkg) {
  if (!requireNamespace(orgdb_pkg, quietly = TRUE)) {
    stop(
      "Missing required organism annotation package for pathway and Gene Ontology analysis: ",
      orgdb_pkg,
      ". Please install it and rerun the analysis.",
      call. = FALSE
    )
  }

  get(orgdb_pkg, envir = asNamespace(orgdb_pkg))
}

resolve_msig_collection <- function(collection = "H", organism = "human") {
  collection <- toupper(clean_text(collection))
  organism <- tolower(clean_text(organism))

  if (!nzchar(collection)) {
    collection <- "H"
  }

  cfg <- get_pathway_org_config(organism)

  alias_groups <- list(
    H = c("H", "MH"),
    C1 = c("C1", "M1"),
    C2 = c("C2", "M2"),
    C3 = c("C3", "M3"),
    C4 = c("C4"),
    C5 = c("C5", "M5"),
    C6 = c("C6"),
    C7 = c("C7", "M7"),
    C8 = c("C8", "M8"),
    C9 = c("C9")
  )

  candidates <- unique(unname(alias_groups[[collection]] %||% collection))
  canonical <- names(alias_groups)[vapply(alias_groups, function(x) collection %in% x, logical(1))]
  if (length(canonical) > 0) {
    canonical <- canonical[[1]]
    candidates <- unique(c(canonical, alias_groups[[canonical]], collection))
  }

  available <- character()
  collections_tbl <- tryCatch(
    suppressMessages(msigdbr::msigdbr_collections(db_species = cfg$msig_db_species)),
    error = function(e) NULL
  )
  if (is.data.frame(collections_tbl) && nrow(collections_tbl) > 0) {
    available_col <- dplyr::case_when(
      "gs_collection" %in% names(collections_tbl) ~ "gs_collection",
      "collection" %in% names(collections_tbl) ~ "collection",
      TRUE ~ NA_character_
    )
    if (!is.na(available_col)) {
      available <- unique(toupper(as.character(collections_tbl[[available_col]])))
      available <- available[!is.na(available) & nzchar(available)]
    }
  }

  if (length(available) > 0) {
    matched <- intersect(candidates, available)
    if (length(matched) > 0) {
      return(matched[[1]])
    }

    stop(
      "Unsupported MSigDB collection for ", organism, ": ", collection,
      ". Available collections for db_species=", cfg$msig_db_species,
      " are: ", paste(sort(available), collapse = ", "),
      ". See https://www.gsea-msigdb.org/gsea/msigdb/collections.jsp and msigdbr::msigdbr_collections(db_species = ",
      if (identical(cfg$msig_db_species, "MM")) '"MM"' else '"HS"',
      ") for the package-specific values.",
      call. = FALSE
    )
  }

  fallback_allowed <- if (identical(organism, "mouse")) {
    c("H", "MH", "C1", "M1", "C2", "M2", "C3", "M3", "C5", "M5", "C7", "M7", "C8", "M8")
  } else {
    c("H", "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9")
  }

  matched <- intersect(candidates, fallback_allowed)
  if (length(matched) > 0) {
    return(matched[[1]])
  }

  stop(
    "Unsupported MSigDB collection for ", organism, ": ", collection,
    ". Use msigdbr::msigdbr_collections(db_species = ",
    if (identical(organism, "mouse")) '"MM"' else '"HS"',
    ") to see the available collections.",
    call. = FALSE
  )
}

get_msig_c2_t2g <- function(organism = "human") {
  cfg <- get_pathway_org_config(organism)
  fm <- names(formals(msigdbr::msigdbr))
  msig <- if ("collection" %in% fm) {
    msigdbr::msigdbr(
      db_species = cfg$msig_db_species,
      species = cfg$msig_species,
      collection = resolve_msig_collection("C2", organism = organism)
    )
  } else {
    msigdbr::msigdbr(species = cfg$msig_species, category = "C2")
  }

  gene_col <- dplyr::case_when(
    "entrez_gene" %in% names(msig) ~ "entrez_gene",
    "ncbi_gene" %in% names(msig) ~ "ncbi_gene",
    TRUE ~ NA_character_
  )
  if (is.na(gene_col)) {
    stop("msigdbr did not return an ENTREZ/NCBI gene column for pathway analysis.", call. = FALSE)
  }

  msig |>
    dplyr::transmute(gs_name, entrez_gene = as.character(.data[[gene_col]])) |>
    dplyr::filter(!is.na(entrez_gene), nzchar(entrez_gene)) |>
    dplyr::distinct()
}


get_msig_term_data <- function(organism = "human", category = "H") {
  cfg <- get_pathway_org_config(organism)
  fm <- names(formals(msigdbr::msigdbr))
  msig <- if ("collection" %in% fm) {
    msigdbr::msigdbr(
      db_species = cfg$msig_db_species,
      species = cfg$msig_species,
      collection = resolve_msig_collection(category, organism = organism)
    )
  } else {
    msigdbr::msigdbr(species = cfg$msig_species, category = category)
  }

  gene_col <- dplyr::case_when(
    "entrez_gene" %in% names(msig) ~ "entrez_gene",
    "ncbi_gene" %in% names(msig) ~ "ncbi_gene",
    TRUE ~ NA_character_
  )
  if (is.na(gene_col)) {
    stop("msigdbr did not return an ENTREZ/NCBI gene column for GSEA analysis.", call. = FALSE)
  }

  term2gene <- msig |>
    dplyr::transmute(gs_name, entrez_gene = as.character(.data[[gene_col]])) |>
    dplyr::filter(!is.na(entrez_gene), nzchar(entrez_gene)) |>
    dplyr::distinct()

  desc_col <- if ("gs_description" %in% names(msig)) "gs_description" else "gs_name"
  term2name <- msig |>
    dplyr::transmute(
      gs_name,
      gs_description = as.character(.data[[desc_col]])
    ) |>
    dplyr::mutate(gs_description = ifelse(is.na(gs_description) | !nzchar(gs_description), gs_name, gs_description)) |>
    dplyr::distinct()

  list(term2gene = term2gene, term2name = term2name)
}

# KEGG pathways from the MSigDB collection installed with msigdbr (C2 CP:KEGG),
# with ENTREZ IDs, so pathway analysis needs no KEGG web service (the same
# offline KEGG source as the other SpatioProfiler apps). Mouse uses the orthology-mapped
# human sets (MSigDB's mouse collections have no KEGG). Cached as an RDS file in
# the app's R cache folder after the first use.
get_msig_kegg_term_data <- function(organism = "human") {
  cfg <- get_pathway_org_config(organism)
  cache_dir <- getOption("gdsp.davis.cache_dir", tempdir())
  cache_file <- file.path(cache_dir, sprintf("msigdb_kegg_entrez_%s.rds", cfg$organism))
  if (file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (is.list(cached) && is.data.frame(cached$term2gene) && nrow(cached$term2gene) > 0) {
      return(cached)
    }
  }
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Offline KEGG gene sets need the 'msigdbr' package. Restart GeomxFlow to install it, or choose the KEGG web service.", call. = FALSE)
  }
  fm <- names(formals(msigdbr::msigdbr))
  fetch <- function(sub) {
    tryCatch({
      if ("collection" %in% fm) {
        args <- list(species = cfg$msig_species, collection = "C2", subcollection = sub)
        if ("db_species" %in% fm) args$db_species <- "HS"
        do.call(msigdbr::msigdbr, args)
      } else {
        msigdbr::msigdbr(species = cfg$msig_species, category = "C2", subcategory = sub)
      }
    }, error = function(e) NULL)
  }
  msig <- NULL
  for (sub in c("CP:KEGG_LEGACY", "CP:KEGG_MEDICUS", "CP:KEGG")) {
    msig <- fetch(sub)
    if (!is.null(msig) && nrow(msig) > 0) break
  }
  if (is.null(msig) || nrow(msig) == 0) {
    stop("msigdbr returned no KEGG gene sets for ", cfg$msig_species, ".", call. = FALSE)
  }
  gene_col <- intersect(c("entrez_gene", "ncbi_gene"), names(msig))[1]
  if (is.na(gene_col)) {
    stop("msigdbr did not return an ENTREZ/NCBI gene column for the KEGG gene sets.", call. = FALSE)
  }
  term2gene <- unique(data.frame(gs_name = msig$gs_name, entrez_gene = as.character(msig[[gene_col]]), stringsAsFactors = FALSE))
  term2gene <- term2gene[!is.na(term2gene$entrez_gene) & nzchar(term2gene$entrez_gene), , drop = FALSE]
  desc <- if ("gs_description" %in% names(msig)) as.character(msig$gs_description) else msig$gs_name
  pretty <- gsub("_", " ", sub("^KEGG_(MEDICUS_)?", "", msig$gs_name))
  desc <- ifelse(is.na(desc) | !nzchar(desc) | nchar(desc) > 90, pretty, desc)
  term2name <- unique(data.frame(gs_name = msig$gs_name, gs_description = desc, stringsAsFactors = FALSE))
  out <- list(term2gene = term2gene, term2name = term2name,
              source = paste0("MSigDB KEGG (msigdbr ", as.character(utils::packageVersion("msigdbr")), ")"))
  try({
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(out, cache_file)
  }, silent = TRUE)
  out
}

select_top_gsea_terms <- function(gsea_df, show_terms = 10) {
  gsea_df <- gsea_df %||% data.frame()
  if (!is.data.frame(gsea_df) || nrow(gsea_df) == 0) {
    return(character())
  }

  show_terms <- suppressWarnings(as.integer(show_terms %||% 10))
  if (is.na(show_terms) || show_terms < 1L) {
    show_terms <- 10L
  }

  gsea_df <- gsea_df |>
    dplyr::mutate(
      NES = suppressWarnings(as.numeric(NES)),
      p.adjust = suppressWarnings(as.numeric(p.adjust))
    )

  pos_n <- max(1L, floor(show_terms / 2))
  neg_n <- max(1L, show_terms - pos_n)

  pos_ids <- gsea_df |>
    dplyr::filter(!is.na(NES), NES >= 0) |>
    dplyr::arrange(p.adjust, dplyr::desc(NES)) |>
    dplyr::slice_head(n = pos_n) |>
    dplyr::pull(ID)

  neg_ids <- gsea_df |>
    dplyr::filter(!is.na(NES), NES < 0) |>
    dplyr::arrange(p.adjust, NES) |>
    dplyr::slice_head(n = neg_n) |>
    dplyr::pull(ID)

  ids <- unique(c(pos_ids, neg_ids))
  target_n <- min(show_terms, nrow(gsea_df))

  if (length(ids) < target_n) {
    extra_ids <- gsea_df |>
      dplyr::arrange(p.adjust, dplyr::desc(abs(NES))) |>
      dplyr::filter(!ID %in% ids) |>
      dplyr::pull(ID)
    ids <- unique(c(ids, utils::head(extra_ids, target_n - length(ids))))
  }

  ids <- ids[ids %in% gsea_df$ID]
  utils::head(ids, target_n)
}

gsea_summary_table_plot <- function(gsea_df, show_terms = 10, title = "PlotGseaTable") {
  gsea_df <- gsea_df %||% data.frame()
  if (!is.data.frame(gsea_df) || nrow(gsea_df) == 0) {
    return(NULL)
  }

  ids <- select_top_gsea_terms(gsea_df, show_terms = show_terms)
  plot_df <- gsea_df[gsea_df$ID %in% ids, , drop = FALSE]
  if (nrow(plot_df) == 0) {
    plot_df <- gsea_df |>
      dplyr::arrange(p.adjust, dplyr::desc(abs(NES))) |>
      dplyr::slice_head(n = min(show_terms, nrow(gsea_df)))
  }

  if (!"Description" %in% colnames(plot_df)) {
    plot_df$Description <- plot_df$ID
  }

  plot_df <- plot_df |>
    dplyr::mutate(
      NES = suppressWarnings(as.numeric(NES)),
      p.adjust = suppressWarnings(as.numeric(p.adjust)),
      Description = dplyr::if_else(is.na(Description) | !nzchar(as.character(Description)), ID, Description),
      Direction = dplyr::if_else(NES >= 0, "Upregulated", "Downregulated"),
      neglog10_padj = -log10(p.adjust + 1e-300)
    )

  ggplot2::ggplot(plot_df, ggplot2::aes(x = NES, y = reorder(Description, NES))) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey70") +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = NES, yend = Description), linewidth = 0.6) +
    ggplot2::geom_point(ggplot2::aes(size = neglog10_padj, shape = Direction), alpha = 0.9) +
    ggplot2::labs(title = title, x = "Normalized enrichment score (NES)", y = NULL, size = "-log10(p.adjust)") +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 10))
}

make_gsea_running_panel_entries <- function(
    result_obj,
    gsea_df,
    ids,
    base_size = 11,
    gene_stats = NULL,
    term_gene_sets = NULL,
    term_labels = NULL
) {
  ids <- ids %||% character()
  if (length(ids) == 0) {
    return(list())
  }

  panel_entries <- list()
  for (id in ids) {
    term_desc <- gsea_df$Description[match(id, gsea_df$ID)]
    if (is.na(term_desc) || !nzchar(term_desc)) {
      term_desc <- as.character(term_labels[[id]] %||% id)
    }

    plot_obj <- NULL
    term_gene_set <- term_gene_sets[[id]] %||% character()
    term_gene_set <- unique(as.character(term_gene_set))
    term_gene_set <- term_gene_set[!is.na(term_gene_set) & nzchar(term_gene_set)]
    gene_stats_use <- gene_stats %||% numeric()
    gene_stats_use <- gene_stats_use[!is.na(gene_stats_use)]

    if (length(term_gene_set) > 0 && length(gene_stats_use) > 0) {
      plot_obj <- tryCatch(
        fgsea::plotEnrichment(term_gene_set, gene_stats_use) +
          ggplot2::labs(title = term_desc) +
          ggplot2::theme_bw(base_size = base_size),
        error = function(e) NULL
      )
    }

    if (is.null(plot_obj)) {
      plot_obj <- tryCatch(
        enrichplot::gseaplot2(
          result_obj,
          geneSetID = id,
          title = term_desc,
          base_size = base_size
        ),
        error = function(e) NULL
      )
    }

    if (!is.null(plot_obj)) {
      entry <- make_frozen_plot_entry(
        function() {
          print(plot_obj)
          invisible(NULL)
        },
        width = 10,
        height = 5,
        res = 200,
        label = term_desc
      )
      entry$plot_obj <- plot_obj
      entry$label <- term_desc
      entry$gene_set_id <- id
      panel_entries[[term_desc]] <- entry
    }
  }

  if (length(panel_entries) > 0) {
    names(panel_entries) <- make.unique(names(panel_entries))
  }

  panel_entries
}

draw_gsea_raster_panel_grid <- function(panel_entries, ncol = 2) {
  panel_entries <- panel_entries %||% list()
  panel_entries <- Filter(function(entry) {
    !is.null(entry$source_file) && file.exists(entry$source_file)
  }, panel_entries)
  n_panels <- length(panel_entries)
  if (n_panels == 0) {
    return(invisible(NULL))
  }

  ncol <- suppressWarnings(as.integer(ncol %||% 2))
  if (is.na(ncol) || ncol < 1L) {
    ncol <- 2L
  }
  ncol <- min(ncol, n_panels)
  nrow <- ceiling(n_panels / ncol)

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
  on.exit(grid::popViewport(), add = TRUE)

  for (i in seq_along(panel_entries)) {
    row_i <- ceiling(i / ncol)
    col_i <- ((i - 1L) %% ncol) + 1L
    panel_vp <- grid::viewport(layout.pos.row = row_i, layout.pos.col = col_i)
    grid::pushViewport(panel_vp)
    draw_raster_file(panel_entries[[i]]$source_file, newpage = FALSE)
    grid::popViewport()
  }

  invisible(NULL)
}

draw_gsea_panel_grid <- function(panel_entries, ncol = 2) {
  panel_entries <- panel_entries %||% list()
  n_panels <- length(panel_entries)
  if (n_panels == 0) {
    return(invisible(NULL))
  }

  ncol <- suppressWarnings(as.integer(ncol %||% 2))
  if (is.na(ncol) || ncol < 1L) {
    ncol <- 2L
  }
  ncol <- min(ncol, n_panels)
  nrow <- ceiling(n_panels / ncol)

  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
  on.exit(grid::popViewport(), add = TRUE)

  for (i in seq_along(panel_entries)) {
    row_i <- ceiling(i / ncol)
    col_i <- ((i - 1L) %% ncol) + 1L
    panel_vp <- grid::viewport(layout.pos.row = row_i, layout.pos.col = col_i)

    plot_obj <- panel_entries[[i]]$plot_obj
    drawn <- FALSE
    if (!is.null(plot_obj)) {
      drawn <- !inherits(try(print(plot_obj, vp = panel_vp), silent = TRUE), "try-error")
    }

    if (!drawn) {
      grid::pushViewport(panel_vp)
      panel_entries[[i]]$draw()
      grid::popViewport()
    }
  }

  invisible(NULL)
}

make_gsea_plot_entries <- function(
    result_obj,
    plot_prefix = "GSEA",
    show_terms = 10,
    ncol = 2,
    gene_stats = NULL,
    term_gene_sets = NULL,
    term_labels = NULL
) {
  plots <- list()
  panel_plots <- list()
  if (is.null(result_obj) || nrow(as.data.frame(result_obj)) == 0) {
    return(list(plots = plots, panel_plots = panel_plots))
  }

  gsea_df <- as.data.frame(result_obj)
  ids <- select_top_gsea_terms(gsea_df, show_terms = show_terms)
  if (length(ids) == 0 && nrow(gsea_df) > 0) {
    ids <- gsea_df$ID[1]
  }

  if (length(ids) > 0) {
    panel_entries <- make_gsea_running_panel_entries(
      result_obj,
      gsea_df,
      ids,
      base_size = 11,
      gene_stats = gene_stats,
      term_gene_sets = term_gene_sets,
      term_labels = term_labels
    )
    if (length(panel_entries) > 0) {
      plot_name <- paste0(plot_prefix, ": GSEA Plot")
      ncol_use <- max(1L, min(length(panel_entries), suppressWarnings(as.integer(ncol %||% 2)), 2L))
      nrow_use <- ceiling(length(panel_entries) / ncol_use)
      grid_height <- max(8, (5 * nrow_use))
      raster_panel_entries <- Filter(function(entry) {
        !is.null(entry$source_file) && file.exists(entry$source_file)
      }, panel_entries)

      if (length(raster_panel_entries) > 0) {
        plots[[plot_name]] <- make_frozen_plot_entry(
          function() {
            draw_gsea_raster_panel_grid(raster_panel_entries, ncol = ncol_use)
            invisible(NULL)
          },
          width = 14,
          height = grid_height,
          res = 200,
          label = plot_name
        )
      } else {
        plots[[plot_name]] <- make_plot_entry(
          function() {
            draw_gsea_panel_grid(panel_entries, ncol = ncol_use)
            invisible(NULL)
          },
          width = 14,
          height = grid_height,
          label = plot_name
        )
      }
      panel_plots[[plot_name]] <- panel_entries
    }
  }

  table_plot <- tryCatch(
    gsea_summary_table_plot(gsea_df, show_terms = show_terms, title = paste0(plot_prefix, ": PlotGseaTable")),
    error = function(e) NULL
  )
  if (!is.null(table_plot)) {
    plots[[paste0(plot_prefix, ": PlotGseaTable")]] <- make_plot_entry(function() print(table_plot), width = 12, height = 8)
  }

  bar_plot <- tryCatch(
    pathway_barplot_gg(result_obj, showCategory = show_terms, title = paste0(plot_prefix, ": Bar Plot")),
    error = function(e) NULL
  )
  if (!is.null(bar_plot)) {
    plots[[paste0(plot_prefix, ": Bar Plot")]] <- make_plot_entry(function() print(bar_plot), width = 12, height = 8)
  }

  list(plots = plots, panel_plots = panel_plots)
}

run_gsea_analysis_pipeline <- function(
    de_results,
    comparison_label = "All DE results",
    organism = "human",
    category = "H",
    score_type = "std",
    min_gs_size = 3,
    max_gs_size = 50,
    n_perm = 100,
    show_terms = 10
) {
  load_stage_packages(c("geomx", "pathway"))

  de_df <- standardize_pathway_de(de_results)
  if (nrow(de_df) == 0) {
    stop("No DE genes are available for GSEA analysis.", call. = FALSE)
  }

  if (!identical(comparison_label, "All DE results") && !identical(comparison_label, "All significant results")) {
    choice_parts <- strsplit(as.character(comparison_label), " \\| ", perl = TRUE)[[1]]
    if (length(choice_parts) >= 2) {
      subset_sel <- clean_text(choice_parts[1])
      contrast_sel <- clean_text(paste(choice_parts[-1], collapse = " | "))
      de_df <- dplyr::filter(de_df, clean_text(Subset) == subset_sel, clean_text(Contrast) == contrast_sel)
    }
  }
  if (nrow(de_df) == 0) {
    stop("The selected DE comparison does not contain any genes for GSEA analysis.", call. = FALSE)
  }

  mapping <- make_pathway_mapping(de_df, organism = organism)
  if (is.null(mapping) || length(mapping$geneList_entrez) == 0) {
    stop("No SYMBOL-to-ENTREZ mapping could be created for the selected DE genes.", call. = FALSE)
  }

  msig <- get_msig_term_data(organism = organism, category = category)
  gsea_result <- tryCatch(
    suppressMessages(
      clusterProfiler::GSEA(
        geneList = mapping$geneList_entrez,
        TERM2GENE = msig$term2gene,
        TERM2NAME = msig$term2name,
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        minGSSize = min_gs_size,
        maxGSSize = max_gs_size,
        verbose = FALSE,
        nPerm = n_perm,
        scoreType = score_type
      )
    ),
    error = function(e) NULL
  )

  if (is.null(gsea_result) || nrow(as.data.frame(gsea_result)) == 0) {
    stop("No GSEA pathways were enriched for the selected DE genes and parameters.", call. = FALSE)
  }

  gsea_df <- as.data.frame(gsea_result)
  cfg <- get_pathway_org_config(organism)
  orgdb_obj <- tryCatch(get_pathway_orgdb(cfg$orgdb_pkg), error = function(e) NULL)
  gsea_df <- translate_enrichment_gene_columns(gsea_df, mapping_table = mapping$map_table, orgdb_obj = orgdb_obj)

  result_tables <- list(
    "GSEA Parameters Used" = data.frame(
      Parameter = c(
        "DE comparison",
        "Organism",
        "MSigDB category",
        "scoreType",
        "Minimal size of genes",
        "Maximal size of genes",
        "Number of permutations",
        "Number of significant pathways to plot",
        "Mapped genes"
      ),
      Value = c(
        comparison_label,
        cfg$organism,
        category,
        score_type,
        min_gs_size,
        max_gs_size,
        n_perm,
        show_terms,
        mapping$mapped_n
      ),
      stringsAsFactors = FALSE
    ),
    "GSEA Results" = gsea_df,
    "GSEA Gene Mapping" = mapping$map_table,
    "GSEA Summary" = data.frame(
      Metric = c("Selected comparison", "Organism", "MSigDB category", "Mapped genes", "Enriched pathways"),
      Value = c(comparison_label, cfg$organism, category, mapping$mapped_n, nrow(gsea_df)),
      stringsAsFactors = FALSE
    )
  )

  term_gene_sets <- split(msig$term2gene$entrez_gene, msig$term2gene$gs_name)
  term_gene_sets <- lapply(term_gene_sets, function(x) {
    x <- unique(as.character(x))
    x[!is.na(x) & nzchar(x)]
  })
  term_labels <- stats::setNames(msig$term2name$gs_description, msig$term2name$gs_name)

  result_plots <- make_gsea_plot_entries(
    gsea_result,
    plot_prefix = paste0("GSEA (", category, ")"),
    show_terms = show_terms,
    gene_stats = mapping$geneList_entrez,
    term_gene_sets = term_gene_sets,
    term_labels = term_labels
  )

  gsea_native <- if (is.null(orgdb_obj)) gsea_result else tryCatch(
    clusterProfiler::setReadable(gsea_result, OrgDb = orgdb_obj, keyType = "ENTREZID"),
    error = function(e) gsea_result
  )

  list(
    tables = result_tables,
    plots = result_plots$plots,
    natives = stats::setNames(list(gsea_native), paste0("GSEA (MSigDB ", category, ")")),
    fold_change = mapping$fc_symbol,
    plot_panels = result_plots$panel_plots,
    plot_context = list(
      gene_stats = mapping$geneList_entrez,
      term_gene_sets = term_gene_sets,
      term_labels = term_labels
    )
  )
}

make_pathway_mapping <- function(df_group, organism = "human") {
  cfg <- get_pathway_org_config(organism)
  orgdb_obj <- get_pathway_orgdb(cfg$orgdb_pkg)

  df_ranked <- df_group |>
    dplyr::mutate(GeneSymbol = clean_text(GeneSymbol)) |>
    dplyr::filter(!is.na(GeneSymbol), nzchar(GeneSymbol), !is.na(logFC)) |>
    dplyr::group_by(GeneSymbol) |>
    dplyr::summarise(logFC = logFC[which.max(abs(logFC))], .groups = "drop")

  gene_symbols <- df_ranked$GeneSymbol
  gene_symbols <- gene_symbols[!is.na(gene_symbols) & nzchar(gene_symbols)]
  if (length(gene_symbols) == 0) {
    return(NULL)
  }

  map_symbol <- suppressMessages(tryCatch(
    clusterProfiler::bitr(gene_symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb_obj),
    error = function(e) NULL
  ))
  if (!is.null(map_symbol) && nrow(map_symbol) > 0) {
    map_symbol$MappingSource <- "SYMBOL"
    map_symbol$MappingPriority <- 1L
  }

  mapped_symbols <- clean_text((map_symbol %||% data.frame())$SYMBOL %||% character())
  mapped_symbols <- mapped_symbols[!is.na(mapped_symbols) & nzchar(mapped_symbols)]
  alias_candidates <- setdiff(gene_symbols, mapped_symbols)

  map_alias <- NULL
  if (length(alias_candidates) > 0) {
    map_alias <- suppressMessages(tryCatch(
      clusterProfiler::bitr(alias_candidates, fromType = "ALIAS", toType = "ENTREZID", OrgDb = orgdb_obj),
      error = function(e) NULL
    ))
    if (!is.null(map_alias) && nrow(map_alias) > 0 && "ALIAS" %in% colnames(map_alias)) {
      map_alias <- dplyr::rename(map_alias, SYMBOL = ALIAS)
      map_alias$MappingSource <- "ALIAS"
      map_alias$MappingPriority <- 2L
    }
  }

  map <- dplyr::bind_rows(map_symbol %||% data.frame(), map_alias %||% data.frame())
  if (!is.data.frame(map) || nrow(map) == 0 || !all(c("SYMBOL", "ENTREZID") %in% colnames(map))) {
    return(NULL)
  }

  map <- map |>
    dplyr::mutate(
      SYMBOL = clean_text(SYMBOL),
      ENTREZID = as.character(ENTREZID),
      MappingPriority = as.integer(MappingPriority %||% 99L)
    ) |>
    dplyr::filter(!is.na(SYMBOL), nzchar(SYMBOL), !is.na(ENTREZID), nzchar(ENTREZID)) |>
    dplyr::distinct(SYMBOL, ENTREZID, .keep_all = TRUE)

  if (nrow(map) == 0) {
    return(NULL)
  }

  map_selected <- map |>
    dplyr::arrange(SYMBOL, MappingPriority, suppressWarnings(as.numeric(ENTREZID)), ENTREZID) |>
    dplyr::group_by(SYMBOL) |>
    dplyr::slice(1L) |>
    dplyr::ungroup()

  joined <- df_ranked |>
    dplyr::inner_join(map_selected, by = c("GeneSymbol" = "SYMBOL")) |>
    dplyr::filter(!is.na(ENTREZID))

  by_entrez <- joined |>
    dplyr::group_by(ENTREZID) |>
    dplyr::summarise(logFC = logFC[which.max(abs(logFC))], .groups = "drop") |>
    dplyr::filter(!is.na(logFC))

  by_symbol <- joined |>
    dplyr::group_by(GeneSymbol) |>
    dplyr::summarise(logFC = logFC[which.max(abs(logFC))], .groups = "drop") |>
    dplyr::filter(!is.na(logFC))

  gene_list_entrez <- by_entrez$logFC
  names(gene_list_entrez) <- by_entrez$ENTREZID
  gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)

  fc_symbol <- by_symbol$logFC
  names(fc_symbol) <- by_symbol$GeneSymbol

  list(
    geneList_entrez = gene_list_entrez,
    fc_symbol = fc_symbol,
    entrez = unique(by_entrez$ENTREZID),
    mapped_n = nrow(by_entrez),
    map_table = map_selected
  )
}

pathway_barplot_gg <- function(res, showCategory = 20, title = "") {
  df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }

  if (!"Description" %in% names(df)) {
    df$Description <- if ("ID" %in% names(df)) df$ID else paste0("Term_", seq_len(nrow(df)))
  }

  if ("NES" %in% names(df)) {
    df <- df |>
      dplyr::arrange(p.adjust, dplyr::desc(abs(NES))) |>
      dplyr::slice_head(n = min(showCategory, nrow(df))) |>
      dplyr::mutate(metric = NES, metric_lab = "NES")
  } else if ("Count" %in% names(df)) {
    df <- df |>
      dplyr::arrange(p.adjust, dplyr::desc(Count)) |>
      dplyr::slice_head(n = min(showCategory, nrow(df))) |>
      dplyr::mutate(metric = Count, metric_lab = "Count")
  } else {
    df <- df |>
      dplyr::arrange(p.adjust) |>
      dplyr::slice_head(n = min(showCategory, nrow(df))) |>
      dplyr::mutate(metric = -log10(p.adjust + 1e-300), metric_lab = "-log10(p.adjust)")
  }

  ggplot2::ggplot(df, ggplot2::aes(x = reorder(Description, metric), y = metric)) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::labs(title = title, x = NULL, y = df$metric_lab[1]) +
    ggplot2::theme_classic() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())
}

pathway_network_theme_white <- function() {
  ggplot2::theme_void() +
    ggplot2::theme(
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.background = ggplot2::element_rect(fill = "white", color = NA),
      legend.box.background = ggplot2::element_rect(fill = "white", color = NA)
    )
}

split_pathway_genes <- function(x) {
  x <- as.character(x)
  if (is.na(x) || !nzchar(x)) {
    return(character())
  }
  genes <- unlist(strsplit(x, "[/;,\\s]+"))
  genes <- genes[nzchar(genes)]
  unique(genes)
}

entrez_symbol_lookup <- function(gene_ids, mapping_table = NULL, orgdb_obj = NULL) {
  gene_ids <- unique(as.character(gene_ids %||% character()))
  gene_ids <- gene_ids[!is.na(gene_ids) & nzchar(gene_ids)]
  if (length(gene_ids) == 0) {
    return(stats::setNames(character(), character()))
  }

  lookup_df <- data.frame(ENTREZID = character(), SYMBOL = character(), stringsAsFactors = FALSE)

  if (is.data.frame(mapping_table) && all(c("ENTREZID", "SYMBOL") %in% colnames(mapping_table))) {
    map_df <- data.frame(
      ENTREZID = as.character(mapping_table$ENTREZID),
      SYMBOL = clean_text(mapping_table$SYMBOL),
      stringsAsFactors = FALSE
    )
    map_df <- map_df[
      !is.na(map_df$ENTREZID) & nzchar(map_df$ENTREZID) &
        !is.na(map_df$SYMBOL) & nzchar(map_df$SYMBOL),
      , drop = FALSE
    ]
    if (nrow(map_df) > 0) {
      map_df <- map_df[order(map_df$ENTREZID, map_df$SYMBOL), , drop = FALSE]
      lookup_df <- map_df[!duplicated(map_df$ENTREZID), , drop = FALSE]
    }
  }

  missing_ids <- setdiff(gene_ids, lookup_df$ENTREZID %||% character())
  if (length(missing_ids) > 0 && !is.null(orgdb_obj)) {
    org_lookup <- tryCatch(
      suppressMessages(AnnotationDbi::select(orgdb_obj, keys = missing_ids, keytype = "ENTREZID", columns = "SYMBOL")),
      error = function(e) NULL
    )
    if (is.data.frame(org_lookup) && all(c("ENTREZID", "SYMBOL") %in% colnames(org_lookup))) {
      org_lookup <- data.frame(
        ENTREZID = as.character(org_lookup$ENTREZID),
        SYMBOL = clean_text(org_lookup$SYMBOL),
        stringsAsFactors = FALSE
      )
      org_lookup <- org_lookup[
        !is.na(org_lookup$ENTREZID) & nzchar(org_lookup$ENTREZID) &
          !is.na(org_lookup$SYMBOL) & nzchar(org_lookup$SYMBOL),
        , drop = FALSE
      ]
      if (nrow(org_lookup) > 0) {
        org_lookup <- org_lookup[order(org_lookup$ENTREZID, org_lookup$SYMBOL), , drop = FALSE]
        org_lookup <- org_lookup[!duplicated(org_lookup$ENTREZID), , drop = FALSE]
        lookup_df <- rbind(lookup_df, org_lookup)
      }
    }
  }

  if (nrow(lookup_df) == 0) {
    return(stats::setNames(character(), character()))
  }

  lookup_df <- lookup_df[order(lookup_df$ENTREZID, lookup_df$SYMBOL), , drop = FALSE]
  lookup_df <- lookup_df[!duplicated(lookup_df$ENTREZID), , drop = FALSE]
  stats::setNames(lookup_df$SYMBOL, lookup_df$ENTREZID)
}

translate_enrichment_gene_columns <- function(df, mapping_table = NULL, orgdb_obj = NULL, columns = c("core_enrichment", "geneID")) {
  if (!is.data.frame(df) || nrow(df) == 0) {
    return(df)
  }

  columns <- intersect(columns, colnames(df))
  if (length(columns) == 0) {
    return(df)
  }

  gene_ids <- unique(unlist(lapply(columns, function(col_nm) {
    unlist(lapply(df[[col_nm]], split_pathway_genes), use.names = FALSE)
  }), use.names = FALSE))
  gene_ids <- gene_ids[!is.na(gene_ids) & nzchar(gene_ids)]
  if (length(gene_ids) == 0) {
    return(df)
  }

  lookup <- entrez_symbol_lookup(gene_ids, mapping_table = mapping_table, orgdb_obj = orgdb_obj)
  if (length(lookup) == 0) {
    return(df)
  }

  for (col_nm in columns) {
    df[[col_nm]] <- vapply(lapply(df[[col_nm]], split_pathway_genes), function(ids_i) {
      if (length(ids_i) == 0) {
        return("")
      }

      translated <- unname(lookup[ids_i])
      missing_idx <- is.na(translated) | !nzchar(translated)
      translated[missing_idx] <- ids_i[missing_idx]
      translated <- unique(translated[!is.na(translated) & nzchar(translated)])
      paste(translated, collapse = "/")
    }, character(1))
  }

  df
}

cnet_pathway_gene_colored <- function(res, foldChange = NULL, showCategory = 8, max_genes_per_term = 25, title = "Gene-pathway network") {
  df <- tryCatch(as.data.frame(res), error = function(e) NULL)
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }

  if (!"Description" %in% names(df)) {
    df$Description <- if ("ID" %in% names(df)) df$ID else paste0("Term_", seq_len(nrow(df)))
  }
  if (!"p.adjust" %in% names(df)) {
    df$p.adjust <- 1
  }

  if ("NES" %in% names(df)) {
    df_top <- df |>
      dplyr::arrange(p.adjust, dplyr::desc(abs(NES))) |>
      dplyr::slice_head(n = min(showCategory, nrow(df)))
  } else {
    df_top <- df |>
      dplyr::arrange(p.adjust) |>
      dplyr::slice_head(n = min(showCategory, nrow(df)))
  }

  gene_col <- if ("core_enrichment" %in% names(df_top)) "core_enrichment" else if ("geneID" %in% names(df_top)) "geneID" else NULL
  if (is.null(gene_col)) {
    return(NULL)
  }

  term_order <- df_top$Description
  term_padj <- df_top$p.adjust
  names(term_padj) <- term_order

  edges <- lapply(seq_len(nrow(df_top)), function(i) {
    term <- df_top$Description[i]
    genes <- split_pathway_genes(df_top[[gene_col]][i])
    if (!is.null(foldChange)) {
      fc <- foldChange[genes]
      fc <- fc[!is.na(fc)]
      if (length(fc) > 0) {
        genes <- names(sort(abs(fc), decreasing = TRUE))
      }
    }
    genes <- genes[seq_len(min(length(genes), max_genes_per_term))]
    if (length(genes) == 0) {
      return(NULL)
    }
    data.frame(from = term, to = genes, stringsAsFactors = FALSE)
  })
  edges <- dplyr::bind_rows(edges)
  if (nrow(edges) == 0) {
    return(NULL)
  }

  gene_primary <- edges |>
    dplyr::left_join(data.frame(term = names(term_padj), padj = as.numeric(term_padj), stringsAsFactors = FALSE), by = c("from" = "term")) |>
    dplyr::group_by(to) |>
    dplyr::arrange(padj, .by_group = TRUE) |>
    dplyr::slice(1) |>
    dplyr::ungroup() |>
    dplyr::transmute(gene = to, group = from)

  nodes_term <- data.frame(name = term_order, type = "pathway", group = term_order, stringsAsFactors = FALSE)
  genes_all <- sort(unique(edges$to))
  nodes_gene <- data.frame(
    name = genes_all,
    type = "gene",
    group = gene_primary$group[match(genes_all, gene_primary$gene)],
    stringsAsFactors = FALSE
  )
  nodes_gene$group[is.na(nodes_gene$group)] <- term_order[1]
  nodes <- dplyr::bind_rows(nodes_term, nodes_gene)

  graph_tbl <- tidygraph::tbl_graph(nodes = nodes, edges = edges, directed = FALSE)
  set.seed(1)
  ggraph::ggraph(graph_tbl, layout = "fr") +
    ggraph::geom_edge_link(alpha = 0.25, colour = "grey70") +
    ggraph::geom_node_point(ggplot2::aes(color = group, shape = type, size = type), alpha = 0.95, show.legend = FALSE) +
    ggraph::geom_node_text(
      data = function(x) dplyr::filter(x, type == "pathway"),
      ggplot2::aes(label = name, color = group),
      fontface = "bold",
      size = 4,
      repel = TRUE,
      show.legend = FALSE
    ) +
    ggraph::geom_node_text(
      data = function(x) dplyr::filter(x, type == "gene"),
      ggplot2::aes(label = name, color = group),
      size = 2.6,
      repel = TRUE,
      show.legend = FALSE
    ) +
    ggplot2::scale_size_manual(values = c(pathway = 5, gene = 2.2)) +
    ggplot2::scale_shape_manual(values = c(pathway = 16, gene = 17)) +
    ggplot2::labs(title = title) +
    pathway_network_theme_white() +
    ggplot2::theme(legend.position = "none")
}

make_pathway_plot_entries <- function(result_obj, source_tag, plot_prefix, show_terms, show_emap_terms, show_cnet_terms, max_genes_per_term, use_emapplot, fc_symbol) {
  plots <- list()
  if (is.null(result_obj) || nrow(as.data.frame(result_obj)) == 0) {
    return(plots)
  }

  bar_plot <- tryCatch(
    pathway_barplot_gg(result_obj, showCategory = show_terms, title = paste0(plot_prefix, " (", source_tag, ")")),
    error = function(e) NULL
  )
  if (!is.null(bar_plot)) {
    plots[[paste0(plot_prefix, ": Barplot (", source_tag, ")")]] <- make_plot_entry(function() print(bar_plot), width = 12, height = 10)
  }

  bubble_plot <- tryCatch(
    enrichplot::dotplot(result_obj, showCategory = show_terms) + ggplot2::ggtitle(paste0(plot_prefix, ": Bubble (", source_tag, ")")),
    error = function(e) NULL
  )
  if (!is.null(bubble_plot)) {
    plots[[paste0(plot_prefix, ": Bubble (", source_tag, ")")]] <- make_plot_entry(function() print(bubble_plot), width = 12, height = 10)
  }

  if (isTRUE(use_emapplot)) {
    emap_plot <- tryCatch({
      res2 <- enrichplot::pairwise_termsim(result_obj)
      enrichplot::emapplot(res2, showCategory = show_emap_terms) +
        ggplot2::ggtitle(paste0(plot_prefix, ": Pathway Similarity Network (", source_tag, ")")) +
        pathway_network_theme_white()
    }, error = function(e) NULL)
    if (!is.null(emap_plot)) {
      plots[[paste0(plot_prefix, ": Emapplot (", source_tag, ")")]] <- make_plot_entry(function() print(emap_plot), width = 12, height = 10)
    }
  }

  network_plot <- tryCatch(
    cnet_pathway_gene_colored(
      result_obj,
      foldChange = fc_symbol,
      showCategory = show_cnet_terms,
      max_genes_per_term = max_genes_per_term,
      title = paste0(plot_prefix, ": Gene-pathway Network (", source_tag, ")")
    ),
    error = function(e) NULL
  )
  if (!is.null(network_plot)) {
    plots[[paste0(plot_prefix, ": Gene-pathway Network (", source_tag, ")")]] <- make_plot_entry(function() print(network_plot), width = 12, height = 10)
  }

  plots
}

run_pathway_analysis_pipeline <- function(
    significant_de,
    ranked_de = NULL,
    comparison_label = "All significant results",
    organism = "human",
    show_terms = 25,
    show_emap_terms = 15,
    show_cnet_terms = 15,
    max_genes_per_term = 25,
    min_mapped_gsea = 10,
    min_mapped_ora = 10,
    gsea_pvalue_cutoff = 1,
    ora_pvalue_cutoff = 1,
    gsea_min_gs_size = 3,
    gsea_max_gs_size = 500,
    use_emapplot = TRUE,
    kegg_source = c("msigdb", "online")
) {
  load_stage_packages(c("geomx", "pathway"))
  kegg_source <- match.arg(kegg_source)

  ora_df <- standardize_pathway_de(significant_de)
  ranked_df <- standardize_pathway_de(ranked_de %||% significant_de)
  if (nrow(ora_df) == 0) {
    stop("No significant genes are available for pathway analysis.", call. = FALSE)
  }

  filter_pathway_comparison <- function(de_df) {
    if (nrow(de_df) == 0 || identical(comparison_label, "All significant results")) {
      return(de_df)
    }
    choice_parts <- strsplit(as.character(comparison_label), " \\| ", perl = TRUE)[[1]]
    if (length(choice_parts) < 2) {
      return(de_df)
    }
    subset_sel <- clean_text(choice_parts[1])
    contrast_sel <- clean_text(paste(choice_parts[-1], collapse = " | "))
    dplyr::filter(de_df, clean_text(Subset) == subset_sel, clean_text(Contrast) == contrast_sel)
  }

  if (!identical(comparison_label, "All significant results")) {
    ora_df <- filter_pathway_comparison(ora_df)
    ranked_df <- filter_pathway_comparison(ranked_df)
  }
  if (nrow(ora_df) == 0) {
    stop("The selected significant DE comparison does not contain any genes for pathway analysis.", call. = FALSE)
  }
  if (nrow(ranked_df) == 0) {
    stop("The selected DE comparison does not contain a ranked gene table for GSEA.", call. = FALSE)
  }

  cfg <- get_pathway_org_config(organism)
  ora_mapping <- make_pathway_mapping(ora_df, organism = organism)
  gsea_mapping <- make_pathway_mapping(ranked_df, organism = organism)
  if (is.null(ora_mapping) && is.null(gsea_mapping)) {
    stop("No SYMBOL-to-ENTREZ mapping could be created for the selected genes.", call. = FALSE)
  }

  orgdb_obj <- get_pathway_orgdb(cfg$orgdb_pkg)
  result_tables <- list(
    "Pathway Parameters Used" = data.frame(
      Parameter = c(
        "Significant DE comparison",
        "Organism",
        "Show terms",
        "Show emap terms",
        "Show network terms",
        "Max genes per pathway",
        "Minimum mapped genes for GSEA",
        "Minimum mapped genes for ORA",
        "GSEA p-value cutoff",
        "ORA p-value cutoff",
        "GSEA minimum gene-set size",
        "GSEA maximum gene-set size",
        "Use emapplot",
        "KEGG gene sets"
      ),
      Value = c(
        comparison_label,
        cfg$organism,
        show_terms,
        show_emap_terms,
        show_cnet_terms,
        max_genes_per_term,
        min_mapped_gsea,
        min_mapped_ora,
        gsea_pvalue_cutoff,
        ora_pvalue_cutoff,
        gsea_min_gs_size,
        gsea_max_gs_size,
        use_emapplot,
        if (identical(kegg_source, "msigdb")) "MSigDB KEGG (offline)" else "KEGG web service (online)"
      ),
      stringsAsFactors = FALSE
    ),
    "Pathway Significant Genes (ORA Input)" = ora_df,
    "Pathway Ranked Genes (GSEA Input)" = ranked_df,
    "Pathway ORA Gene Mapping" = if (is.null(ora_mapping)) data.frame() else ora_mapping$map_table,
    "Pathway GSEA Gene Mapping" = if (is.null(gsea_mapping)) data.frame() else gsea_mapping$map_table
  )
  result_plots <- list()
  summary_rows <- data.frame(
    Metric = c("Significant input genes", "Ranked input genes", "ORA mapped genes", "GSEA mapped genes"),
    Value = c(
      nrow(ora_df),
      nrow(ranked_df),
      if (is.null(ora_mapping)) 0 else ora_mapping$mapped_n,
      if (is.null(gsea_mapping)) 0 else gsea_mapping$mapped_n
    ),
    stringsAsFactors = FALSE
  )

  gsea_result <- NULL
  gsea_source <- NULL
  gsea_readable <- NULL
  ora_readable <- NULL
  kegg_offline <- NULL
  if (identical(kegg_source, "msigdb")) {
    kegg_offline <- get_msig_kegg_term_data(organism)
  }
  if (!is.null(gsea_mapping) && gsea_mapping$mapped_n >= min_mapped_gsea && !is.null(kegg_offline)) {
    gsea_result <- tryCatch(
      clusterProfiler::GSEA(
        geneList = gsea_mapping$geneList_entrez,
        TERM2GENE = kegg_offline$term2gene,
        TERM2NAME = kegg_offline$term2name,
        pvalueCutoff = gsea_pvalue_cutoff,
        pAdjustMethod = "BH",
        minGSSize = gsea_min_gs_size,
        maxGSSize = gsea_max_gs_size,
        verbose = FALSE
      ),
      error = function(e) NULL
    )
    gsea_source <- "MSigDB_KEGG"
  } else if (!is.null(gsea_mapping) && gsea_mapping$mapped_n >= min_mapped_gsea) {
    gsea_result <- tryCatch(
      clusterProfiler::gseKEGG(
        geneList = gsea_mapping$geneList_entrez,
        organism = cfg$kegg_code,
        pvalueCutoff = gsea_pvalue_cutoff,
        minGSSize = gsea_min_gs_size,
        maxGSSize = gsea_max_gs_size,
        verbose = FALSE
      ),
      error = function(e) NULL
    )
    gsea_source <- "KEGG"

    if (is.null(gsea_result) || nrow(as.data.frame(gsea_result)) == 0) {
      msig_terms <- get_msig_term_data(organism = organism, category = "C2")
      gsea_result <- tryCatch(
        clusterProfiler::GSEA(
          geneList = gsea_mapping$geneList_entrez,
          TERM2GENE = msig_terms$term2gene,
          TERM2NAME = msig_terms$term2name,
          pvalueCutoff = gsea_pvalue_cutoff,
          pAdjustMethod = "BH",
          minGSSize = gsea_min_gs_size,
          maxGSSize = gsea_max_gs_size,
          verbose = FALSE
        ),
        error = function(e) NULL
      )
      gsea_source <- "MSigDB_C2_fallback"
    }
  }

  if (!is.null(gsea_result) && nrow(as.data.frame(gsea_result)) > 0) {
    gsea_readable <- tryCatch(
      clusterProfiler::setReadable(gsea_result, OrgDb = orgdb_obj, keyType = "ENTREZID"),
      error = function(e) gsea_result
    )
    gsea_readable_df <- translate_enrichment_gene_columns(
      as.data.frame(gsea_readable),
      mapping_table = gsea_mapping$map_table,
      orgdb_obj = orgdb_obj
    )
    result_tables[[paste0("Pathway GSEA Results (", gsea_source, ")")]] <- gsea_readable_df
    result_plots <- merge_named_list(
      result_plots,
      make_pathway_plot_entries(
        result_obj = gsea_readable,
        source_tag = gsea_source,
        plot_prefix = "Pathway GSEA",
        show_terms = show_terms,
        show_emap_terms = show_emap_terms,
        show_cnet_terms = show_cnet_terms,
        max_genes_per_term = max_genes_per_term,
        use_emapplot = use_emapplot,
        fc_symbol = gsea_mapping$fc_symbol
      )
    )
    summary_rows <- rbind(
      summary_rows,
      data.frame(Metric = c("Primary method", "Primary pathway source", "Primary pathway count"), Value = c("GSEA", gsea_source, nrow(gsea_readable_df)), stringsAsFactors = FALSE)
    )
  } else {
    summary_rows <- rbind(
      summary_rows,
      data.frame(Metric = c("Primary method", "Primary pathway source", "Primary pathway count"), Value = c("GSEA", "None", 0), stringsAsFactors = FALSE)
    )
  }

  ora_result <- NULL
  ora_source <- NULL
  if (!is.null(ora_mapping) && length(ora_mapping$entrez) >= min_mapped_ora && !is.null(kegg_offline)) {
    ora_result <- tryCatch(
      clusterProfiler::enricher(
        gene = ora_mapping$entrez,
        TERM2GENE = kegg_offline$term2gene,
        TERM2NAME = kegg_offline$term2name,
        pvalueCutoff = ora_pvalue_cutoff,
        pAdjustMethod = "BH",
        minGSSize = gsea_min_gs_size,
        maxGSSize = gsea_max_gs_size
      ),
      error = function(e) NULL
    )
    ora_source <- "MSigDB_KEGG"
  } else if (!is.null(ora_mapping) && length(ora_mapping$entrez) >= min_mapped_ora) {
    ora_result <- tryCatch(
      clusterProfiler::enrichKEGG(
        gene = ora_mapping$entrez,
        organism = cfg$kegg_code,
        pvalueCutoff = ora_pvalue_cutoff,
        minGSSize = gsea_min_gs_size,
        maxGSSize = gsea_max_gs_size
      ),
      error = function(e) NULL
    )
    ora_source <- "KEGG"

    if (is.null(ora_result) || nrow(as.data.frame(ora_result)) == 0) {
      msig_terms <- get_msig_term_data(organism = organism, category = "C2")
      ora_result <- tryCatch(
        clusterProfiler::enricher(
          gene = ora_mapping$entrez,
          TERM2GENE = msig_terms$term2gene,
          TERM2NAME = msig_terms$term2name,
          pvalueCutoff = ora_pvalue_cutoff,
          pAdjustMethod = "BH",
          minGSSize = gsea_min_gs_size,
          maxGSSize = gsea_max_gs_size
        ),
        error = function(e) NULL
      )
      ora_source <- "MSigDB_C2_fallback"
    }
  }
  if (!is.null(ora_result) && nrow(as.data.frame(ora_result)) > 0) {
    ora_readable <- tryCatch(
      clusterProfiler::setReadable(ora_result, OrgDb = orgdb_obj, keyType = "ENTREZID"),
      error = function(e) ora_result
    )
    ora_readable_df <- translate_enrichment_gene_columns(
      as.data.frame(ora_readable),
      mapping_table = ora_mapping$map_table,
      orgdb_obj = orgdb_obj
    )
    result_tables[[paste0("Pathway ORA Results (", ora_source, ")")]] <- ora_readable_df
    result_plots <- merge_named_list(
      result_plots,
      make_pathway_plot_entries(
        result_obj = ora_readable,
        source_tag = ora_source,
        plot_prefix = "Pathway ORA",
        show_terms = show_terms,
        show_emap_terms = show_emap_terms,
        show_cnet_terms = show_cnet_terms,
        max_genes_per_term = max_genes_per_term,
        use_emapplot = use_emapplot,
        fc_symbol = ora_mapping$fc_symbol
      )
    )
    summary_rows <- rbind(
      summary_rows,
      data.frame(Metric = c("ORA pathway source", "ORA pathway count"), Value = c(ora_source, nrow(ora_readable_df)), stringsAsFactors = FALSE)
    )
  } else {
    summary_rows <- rbind(
      summary_rows,
      data.frame(Metric = c("ORA pathway source", "ORA pathway count"), Value = c("None", 0), stringsAsFactors = FALSE)
    )
  }

  result_tables[["Pathway Summary"]] <- summary_rows

  # clusterProfiler results for the Visualization dropdown (every style is
  # drawn from these by davis_enrich_plot(), scripts/davis_common.R)
  natives <- list()
  if (!is.null(gsea_readable)) {
    natives[[paste0("GSEA (", gsea_source, ")")]] <- gsea_readable
  }
  if (!is.null(ora_readable)) {
    natives[[paste0("ORA (", ora_source, ")")]] <- ora_readable
  }

  list(
    tables = result_tables,
    plots = result_plots,
    natives = natives,
    fold_change = (gsea_mapping %||% ora_mapping)$fc_symbol
  )
}

run_gene_ontology_pipeline <- function(
    significant_de,
    comparison_label = "All significant results",
    organism = "human",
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
) {
  load_stage_packages(c("geomx", "pathway"))

  de_df <- standardize_pathway_de(significant_de)
  if (nrow(de_df) == 0) {
    stop("No significant genes are available for Gene Ontology analysis.", call. = FALSE)
  }

  if (!identical(comparison_label, "All significant results")) {
    choice_parts <- strsplit(as.character(comparison_label), " \\| ", perl = TRUE)[[1]]
    if (length(choice_parts) >= 2) {
      subset_sel <- clean_text(choice_parts[1])
      contrast_sel <- clean_text(paste(choice_parts[-1], collapse = " | "))
      de_df <- dplyr::filter(de_df, clean_text(Subset) == subset_sel, clean_text(Contrast) == contrast_sel)
    }
  }
  if (nrow(de_df) == 0) {
    stop("The selected significant DE comparison does not contain any genes for Gene Ontology analysis.", call. = FALSE)
  }

  ontology <- toupper(clean_text(ontology %||% "ALL"))
  if (!(ontology %in% c("BP", "MF", "CC", "ALL"))) {
    ontology <- "ALL"
  }

  cfg <- get_pathway_org_config(organism)
  mapping <- make_pathway_mapping(de_df, organism = organism)
  symbol_genes <- unique(clean_text(de_df$GeneSymbol))
  symbol_genes <- symbol_genes[!is.na(symbol_genes) & nzchar(symbol_genes)]
  if ((is.null(mapping) || length(mapping$entrez) == 0) && length(symbol_genes) == 0) {
    stop("No usable gene identifiers were available for the selected genes.", call. = FALSE)
  }

  orgdb_obj <- get_pathway_orgdb(cfg$orgdb_pkg)

  filter_go_df <- function(df) {
    if (!is.data.frame(df) || nrow(df) == 0) {
      return(data.frame())
    }

    keep <- rep(TRUE, nrow(df))
    if ("p.adjust" %in% colnames(df)) {
      padj <- suppressWarnings(as.numeric(df$p.adjust))
      keep <- keep & (is.na(padj) | padj <= pvalue_cutoff)
    } else if ("pvalue" %in% colnames(df)) {
      pval <- suppressWarnings(as.numeric(df$pvalue))
      keep <- keep & (is.na(pval) | pval <= pvalue_cutoff)
    }

    if ("qvalue" %in% colnames(df)) {
      qval <- suppressWarnings(as.numeric(df$qvalue))
      if (any(is.finite(qval), na.rm = TRUE)) {
        keep <- keep & (is.na(qval) | qval <= qvalue_cutoff)
      }
    }

    df[keep, , drop = FALSE]
  }

  result_n <- function(x) {
    if (is.null(x)) {
      return(0L)
    }
    out <- tryCatch(as.data.frame(x$result), error = function(e) data.frame())
    nrow(out)
  }

  run_go_candidate <- function(ids, key_type = c("ENTREZID", "SYMBOL"), readable = FALSE) {
    key_type <- match.arg(key_type)
    ids <- unique(as.character(ids %||% character()))
    ids <- ids[!is.na(ids) & nzchar(ids)]
    if (length(ids) == 0) {
      return(NULL)
    }

    ontology_order <- if (identical(ontology, "ALL")) c("ALL", "BP", "MF", "CC") else ontology
    best <- NULL

    for (ont_i in ontology_order) {
      strict_res <- tryCatch(
        suppressMessages(
          clusterProfiler::enrichGO(
            gene = ids,
            OrgDb = orgdb_obj,
            keyType = key_type,
            ont = ont_i,
            pAdjustMethod = p_adjust_method,
            pvalueCutoff = pvalue_cutoff,
            qvalueCutoff = qvalue_cutoff,
            minGSSize = min_gs_size,
            maxGSSize = max_gs_size,
            readable = readable
          )
        ),
        error = function(e) NULL
      )
      strict_df <- tryCatch(as.data.frame(strict_res), error = function(e) data.frame())
      if (nrow(strict_df) > 0) {
        return(list(result = strict_res, key_type = key_type, ontology_used = ont_i, cutoff_mode = "strict"))
      }

      relaxed_res <- tryCatch(
        suppressMessages(
          clusterProfiler::enrichGO(
            gene = ids,
            OrgDb = orgdb_obj,
            keyType = key_type,
            ont = ont_i,
            pAdjustMethod = p_adjust_method,
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            minGSSize = min_gs_size,
            maxGSSize = max_gs_size,
            readable = readable
          )
        ),
        error = function(e) NULL
      )
      relaxed_df <- tryCatch(as.data.frame(relaxed_res), error = function(e) data.frame())
      if (nrow(relaxed_df) == 0) {
        next
      }

      filtered_df <- filter_go_df(relaxed_df)
      if (nrow(filtered_df) > 0) {
        relaxed_filtered <- relaxed_res
        methods::slot(relaxed_filtered, "result") <- filtered_df
        cand <- list(result = relaxed_filtered, key_type = key_type, ontology_used = ont_i, cutoff_mode = "manual_filter")
      } else {
        ord_cols <- intersect(c("p.adjust", "pvalue"), colnames(relaxed_df))
        if (length(ord_cols) > 0) {
          ord_list <- lapply(ord_cols, function(col_i) suppressWarnings(as.numeric(relaxed_df[[col_i]])))
          ord_list <- c(ord_list, list(seq_len(nrow(relaxed_df))))
          relaxed_df <- relaxed_df[do.call(order, ord_list), , drop = FALSE]
        }
        top_df <- relaxed_df |>
          dplyr::slice_head(n = min(show_terms, nrow(relaxed_df)))
        relaxed_top <- relaxed_res
        methods::slot(relaxed_top, "result") <- top_df
        cand <- list(result = relaxed_top, key_type = key_type, ontology_used = ont_i, cutoff_mode = "top_unfiltered")
      }

      if (is.null(best) || result_n(cand) > result_n(best)) {
        best <- cand
      }
    }

    best
  }

  build_go_term_maps <- function(orgdb_obj, ontology_filter = "ALL") {
    entrez_keys <- tryCatch(AnnotationDbi::keys(orgdb_obj, keytype = "ENTREZID"), error = function(e) character())
    if (length(entrez_keys) == 0) {
      return(NULL)
    }

    annot_df <- tryCatch(
      suppressMessages(
        AnnotationDbi::select(
          orgdb_obj,
          keys = entrez_keys,
          keytype = "ENTREZID",
          columns = c("GOALL", "ONTOLOGYALL")
        )
      ),
      error = function(e) NULL
    )
    if (!is.data.frame(annot_df) || nrow(annot_df) == 0 || !("GOALL" %in% colnames(annot_df))) {
      return(NULL)
    }

    annot_df <- annot_df |>
      dplyr::transmute(
        ENTREZID = as.character(ENTREZID),
        GOID = as.character(GOALL),
        ONTOLOGY = as.character(ONTOLOGYALL)
      ) |>
      dplyr::filter(!is.na(ENTREZID), nzchar(ENTREZID), !is.na(GOID), nzchar(GOID))

    if (!identical(ontology_filter, "ALL")) {
      annot_df <- annot_df |>
        dplyr::filter(clean_text(ONTOLOGY) == clean_text(ontology_filter))
    }
    if (nrow(annot_df) == 0) {
      return(NULL)
    }

    term_df <- tryCatch(
      suppressMessages(
        AnnotationDbi::select(
          GO.db::GO.db,
          keys = unique(annot_df$GOID),
          keytype = "GOID",
          columns = c("TERM")
        )
      ),
      error = function(e) NULL
    )
    if (!is.data.frame(term_df) || nrow(term_df) == 0) {
      return(NULL)
    }

    term2gene <- annot_df |>
      dplyr::distinct(GOID, ENTREZID) |>
      dplyr::rename(term = GOID, gene = ENTREZID)
    term2name <- term_df |>
      dplyr::transmute(term = as.character(GOID), name = as.character(TERM)) |>
      dplyr::filter(!is.na(term), nzchar(term), !is.na(name), nzchar(name)) |>
      dplyr::distinct(term, .keep_all = TRUE)

    if (nrow(term2gene) == 0 || nrow(term2name) == 0) {
      return(NULL)
    }

    list(term2gene = term2gene, term2name = term2name)
  }

  run_go_manual_candidate <- function(entrez_ids) {
    entrez_ids <- unique(as.character(entrez_ids %||% character()))
    entrez_ids <- entrez_ids[!is.na(entrez_ids) & nzchar(entrez_ids)]
    if (length(entrez_ids) == 0) {
      return(NULL)
    }

    ontology_order <- if (identical(ontology, "ALL")) c("BP", "MF", "CC") else ontology
    best <- NULL

    for (ont_i in ontology_order) {
      go_maps <- build_go_term_maps(orgdb_obj, ontology_filter = ont_i)
      if (is.null(go_maps)) {
        next
      }

      enr_res <- tryCatch(
        suppressMessages(
          clusterProfiler::enricher(
            gene = entrez_ids,
            TERM2GENE = go_maps$term2gene,
            TERM2NAME = go_maps$term2name,
            pAdjustMethod = p_adjust_method,
            pvalueCutoff = 1,
            qvalueCutoff = 1,
            minGSSize = min_gs_size,
            maxGSSize = max_gs_size
          )
        ),
        error = function(e) NULL
      )
      enr_df <- tryCatch(as.data.frame(enr_res), error = function(e) data.frame())
      if (nrow(enr_df) == 0) {
        next
      }

      if (!("ONTOLOGY" %in% colnames(enr_df))) {
        enr_df$ONTOLOGY <- ont_i
      }

      filtered_df <- filter_go_df(enr_df)
      if (nrow(filtered_df) > 0) {
        enr_selected <- enr_res
        methods::slot(enr_selected, "result") <- filtered_df
        cand <- list(result = enr_selected, key_type = "ENTREZID", ontology_used = ont_i, cutoff_mode = "manual_term2gene")
      } else {
        ord_cols <- intersect(c("p.adjust", "pvalue"), colnames(enr_df))
        if (length(ord_cols) > 0) {
          ord_list <- lapply(ord_cols, function(col_i) suppressWarnings(as.numeric(enr_df[[col_i]])))
          ord_list <- c(ord_list, list(seq_len(nrow(enr_df))))
          enr_df <- enr_df[do.call(order, ord_list), , drop = FALSE]
        }
        top_df <- enr_df |>
          dplyr::slice_head(n = min(show_terms, nrow(enr_df)))
        enr_selected <- enr_res
        methods::slot(enr_selected, "result") <- top_df
        cand <- list(result = enr_selected, key_type = "ENTREZID", ontology_used = ont_i, cutoff_mode = "manual_term2gene_top")
      }

      if (is.null(best) || result_n(cand) > result_n(best)) {
        best <- cand
      }
    }

    best
  }

  candidates <- list()
  if (!is.null(mapping) && length(mapping$entrez) > 0) {
    candidates[[length(candidates) + 1L]] <- run_go_candidate(mapping$entrez, key_type = "ENTREZID", readable = TRUE)
  }
  if (length(symbol_genes) > 0) {
    candidates[[length(candidates) + 1L]] <- run_go_candidate(symbol_genes, key_type = "SYMBOL", readable = FALSE)
  }
  if (!is.null(mapping) && length(mapping$entrez) > 0) {
    candidates[[length(candidates) + 1L]] <- run_go_manual_candidate(mapping$entrez)
  }
  candidates <- Filter(Negate(is.null), candidates)

  if (length(candidates) == 0) {
    stop("No Gene Ontology terms were enriched for the selected DE genes and parameters.", call. = FALSE)
  }

  cutoff_rank <- function(mode) {
    match(mode, c("strict", "manual_filter", "manual_term2gene", "top_unfiltered", "manual_term2gene_top"), nomatch = 99L)
  }
  cand_score <- vapply(candidates, function(x) {
    10000L * (100L - cutoff_rank(x$cutoff_mode)) + result_n(x)
  }, numeric(1))
  selected <- candidates[[which.max(cand_score)]]

  go_result <- selected$result
  go_key_type <- selected$key_type
  ontology_used <- selected$ontology_used
  cutoff_mode <- selected$cutoff_mode
  go_df <- as.data.frame(go_result)

  if (nrow(go_df) == 0) {
    stop("No Gene Ontology terms were enriched for the selected DE genes and parameters.", call. = FALSE)
  }

  mapped_gene_count <- if (identical(go_key_type, "SYMBOL")) length(symbol_genes) else (mapping$mapped_n %||% 0L)
  mapping_table <- if (!is.null(mapping) && is.data.frame(mapping$map_table) && nrow(mapping$map_table) > 0) {
    mapping$map_table
  } else {
    data.frame(SYMBOL = symbol_genes, stringsAsFactors = FALSE)
  }

  cutoff_note <- dplyr::case_when(
    identical(cutoff_mode, "strict") ~ "Showing GO terms that passed the requested cutoffs.",
    identical(cutoff_mode, "manual_filter") ~ "The strict enrichGO call returned no rows; results were recovered from a relaxed enrichGO call and then filtered with the requested cutoffs.",
    identical(cutoff_mode, "manual_term2gene") ~ "The direct enrichGO calls returned no rows; results were recovered from a TERM2GENE GO fallback and filtered with the requested cutoffs.",
    identical(cutoff_mode, "manual_term2gene_top") ~ "The direct enrichGO calls returned no rows; showing the top GO terms recovered from a TERM2GENE GO fallback.",
    TRUE ~ "No GO terms passed the requested cutoffs; showing the top unfiltered GO terms instead."
  )

  result_tables <- list(
    "Gene Ontology Parameters Used" = data.frame(
      Parameter = c(
        "Significant DE comparison",
        "Organism",
        "Requested ontology",
        "GO ontology used",
        "pAdjustMethod",
        "Show terms",
        "Show similarity-network terms",
        "Show gene-term network terms",
        "Max genes per GO term in network",
        "P value cutoff",
        "Q value cutoff",
        "Minimum size of genes",
        "Maximum size of genes",
        "Use emapplot",
        "GO identifier type used",
        "Mapped genes",
        "GO cutoff handling"
      ),
      Value = c(
        comparison_label,
        cfg$organism,
        ontology,
        ontology_used,
        p_adjust_method,
        show_terms,
        show_emap_terms,
        show_cnet_terms,
        max_genes_per_term,
        pvalue_cutoff,
        qvalue_cutoff,
        min_gs_size,
        max_gs_size,
        use_emapplot,
        go_key_type,
        mapped_gene_count,
        cutoff_note
      ),
      stringsAsFactors = FALSE
    ),
    "Gene Ontology Results" = go_df,
    "Gene Ontology Gene Mapping" = mapping_table
  )

  summary_rows <- data.frame(
    Metric = c("Selected comparison", "Organism", "Requested ontology", "GO ontology used", "GO identifier type used", "Mapped genes", "GO term count", "GO cutoff handling"),
    Value = c(comparison_label, cfg$organism, ontology, ontology_used, go_key_type, mapped_gene_count, nrow(go_df), cutoff_note),
    stringsAsFactors = FALSE
  )
  result_tables[["Gene Ontology Summary"]] <- summary_rows

  if ("ONTOLOGY" %in% colnames(go_df)) {
    go_ont_summary <- go_df |>
      dplyr::count(ONTOLOGY, name = "TermCount") |>
      dplyr::arrange(ONTOLOGY)
    result_tables[["Gene Ontology Summary by Ontology"]] <- go_ont_summary
  }

  result_plots <- make_pathway_plot_entries(
    result_obj = go_result,
    source_tag = ontology_used,
    plot_prefix = "Gene Ontology",
    show_terms = show_terms,
    show_emap_terms = show_emap_terms,
    show_cnet_terms = show_cnet_terms,
    max_genes_per_term = max_genes_per_term,
    use_emapplot = use_emapplot,
    fc_symbol = mapping$fc_symbol
  )

  go_native <- go_result
  if (identical(go_key_type, "ENTREZID")) {
    go_native <- tryCatch(
      clusterProfiler::setReadable(go_result, OrgDb = orgdb_obj, keyType = "ENTREZID"),
      error = function(e) go_result
    )
  }

  list(
    tables = result_tables,
    plots = result_plots,
    natives = stats::setNames(list(go_native), paste0("GO (", ontology_used, ")")),
    fold_change = mapping$fc_symbol
  )
}
