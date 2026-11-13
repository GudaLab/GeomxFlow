# helpers_roi_analysis.R ------------------------------------------------------
# VoltRon-style ROI analysis for GeoMx data.
#
# The VoltRon ROI tutorial (https://bioinformatics.mdc-berlin.de/VoltRon/roianalysis.html)
# looks at GeoMx ROIs as spatial objects: per-ROI QC bars, ROI maps for each
# tissue section, gene expression drawn on those maps, PCA coloured by
# condition / ROI type / section, ROI-type differential expression against a
# reference type, and a focused comparison of one ROI type between two cases
# (fibrotic ROIs of prolonged case 5 versus case 4). This file reproduces those
# comparisons on the GeomxFlow objects, using the ROI centre coordinates stored
# in the annotation workbook (no image is needed), Q3-normalized expression,
# and limma for the differential tests.
# ------------------------------------------------------------------------------

default_roi_analysis_params <- function() {
  list(
    section_col = "slide_id",
    x_col = "X",
    y_col = "Y",
    label_col = "",
    type_col = "Segment",
    group_col = "group",
    type_base = "",
    cpn_cutoff = 500,
    feature_genes = character(),
    feature_sections = character(),
    subset_col = "",
    subset_values = character(),
    contrast_col = "",
    contrast_a = "",
    contrast_b = "",
    contrast_genes = character(),
    lfc_cut = 1,
    fdr_cut = 0.05,
    n_variable_genes = 1000L,
    heatmap_max_genes = 60L,
    min_detection_rate = 0.1,
    norm_elt = "q_norm"
  )
}

# Case-insensitive column lookup that also ignores punctuation, so "Slide_Name",
# "slide name" and "SlideName" are treated as the same column.
roi_find_column <- function(columns, candidates) {
  columns <- as.character(columns %||% character())
  candidates <- as.character(candidates %||% character())
  candidates <- candidates[!is.na(candidates) & nzchar(candidates)]
  if (length(columns) == 0 || length(candidates) == 0) {
    return("")
  }
  for (cand in candidates) {
    if (cand %in% columns) {
      return(cand)
    }
    hit <- columns[canon(columns) == canon(cand)]
    if (length(hit) > 0) {
      return(hit[1])
    }
  }
  ""
}

roi_section_candidates <- function() {
  c("Case_ID", "case_id", "Sample", "section", "Section", "Core_ID", "core", "slide_id")
}

roi_x_candidates <- function() {
  c("X", "x", "ROI_X", "ROICoordinateX", "Roi.X", "x_coord", "XCoord", "center_x")
}

roi_y_candidates <- function() {
  c("Y", "y", "ROI_Y", "ROICoordinateY", "Roi.Y", "y_coord", "YCoord", "center_y")
}

roi_label_candidates <- function() {
  c("Roi", "roi", "ROI.name", "ROI_name", "ROILabel", "Aoi", "aoi")
}

roi_nuclei_candidates <- function() {
  c("nuclei", "Nuclei", "Nuclei.count", "Nuclei_count", "Nuclei count", "NucleiCount", "Nuclei.Counts")
}

roi_area_candidates <- function() {
  c("area", "Area", "Surface.area", "Surface_area", "AOI.Area", "AOI_Size_um2", "ROI.Area")
}

# Annotation of every ROI: phenotype data plus protocol data (reads, ROI name).
roi_annotation_frame <- function(object) {
  pd <- as.data.frame(Biobase::pData(object), stringsAsFactors = FALSE, check.names = FALSE)
  pr <- tryCatch(
    as.data.frame(Biobase::pData(Biobase::protocolData(object)), stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.data.frame(pr) && nrow(pr) == nrow(pd)) {
    extra <- setdiff(colnames(pr), colnames(pd))
    extra <- extra[!vapply(pr[extra], is.list, logical(1))]
    if (length(extra) > 0) {
      pd <- cbind(pd, pr[match(rownames(pd), rownames(pr)), extra, drop = FALSE])
    }
  }
  pd$ROI_ID <- rownames(pd)
  pd
}

roi_text <- function(x) {
  x <- clean_text(as.character(x))
  x[is.na(x) | !nzchar(x) | x == "NA"] <- NA_character_
  x
}

roi_num <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

roi_display_labels <- function(ann, label_col) {
  labels <- if (nzchar(label_col) && label_col %in% colnames(ann)) roi_text(ann[[label_col]]) else rep(NA_character_, nrow(ann))
  fallback <- sub("\\.dcc$", "", ann$ROI_ID, ignore.case = TRUE)
  labels[is.na(labels)] <- fallback[is.na(labels)]
  make.unique(labels, sep = " #")
}

# Raw counts of target probes only; negative probes are left out of the totals.
roi_target_count_totals <- function(object) {
  mat <- Biobase::exprs(object)
  fd <- tryCatch(as.data.frame(Biobase::fData(object), stringsAsFactors = FALSE), error = function(e) NULL)
  keep <- rep(TRUE, nrow(mat))
  if (is.data.frame(fd) && "CodeClass" %in% colnames(fd)) {
    keep <- !grepl("negative", fd$CodeClass, ignore.case = TRUE)
  } else if (is.data.frame(fd) && "Negative" %in% colnames(fd)) {
    keep <- !as.logical(fd$Negative)
  }
  keep[is.na(keep)] <- TRUE
  colSums(mat[keep, , drop = FALSE], na.rm = TRUE)
}

roi_qc_metrics <- function(raw_object, params) {
  ann <- roi_annotation_frame(raw_object)
  count <- roi_target_count_totals(raw_object)
  nuclei_col <- roi_find_column(colnames(ann), roi_nuclei_candidates())
  area_col <- roi_find_column(colnames(ann), roi_area_candidates())
  nuclei <- if (nzchar(nuclei_col)) roi_num(ann[[nuclei_col]]) else rep(NA_real_, nrow(ann))

  aligned_col <- roi_find_column(colnames(ann), c("Aligned", "AlignedReads"))
  dedup_col <- roi_find_column(colnames(ann), c("DeduplicatedReads", "Deduplicated", "Deduplicated.reads"))
  aligned <- if (nzchar(aligned_col)) roi_num(ann[[aligned_col]]) else rep(NA_real_, nrow(ann))
  dedup <- if (nzchar(dedup_col)) roi_num(ann[[dedup_col]]) else colSums(Biobase::exprs(raw_object), na.rm = TRUE)
  saturation <- ifelse(is.finite(aligned) & aligned > 0, 100 * (1 - dedup / aligned), NA_real_)

  cpn <- ifelse(is.finite(nuclei) & nuclei > 0, count / nuclei, NA_real_)
  cutoff <- roi_num(params$cpn_cutoff %||% 500)
  if (!is.finite(cutoff)) {
    cutoff <- 500
  }

  data.frame(
    ROI_ID = ann$ROI_ID,
    ROI = roi_display_labels(ann, params$label_col %||% ""),
    Section = roi_text(ann[[params$section_col]] %||% rep(NA, nrow(ann))),
    ROI_Type = roi_text(ann[[params$type_col]] %||% rep(NA, nrow(ann))),
    Group = roi_text(ann[[params$group_col]] %||% rep(NA, nrow(ann))),
    Count = as.numeric(count[ann$ROI_ID]),
    Nuclei = nuclei,
    Area = if (nzchar(area_col)) roi_num(ann[[area_col]]) else NA_real_,
    Sequencing_Saturation = saturation,
    CountPerNuclei = cpn,
    CountPerNuclei_Filter = ifelse(is.finite(cpn), ifelse(cpn > cutoff, "Pass", "Below cutoff"), "No nuclei count"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

roi_qc_bar_entry <- function(qc_df) {
  metrics <- c("Count", "Nuclei", "Sequencing_Saturation", "CountPerNuclei")
  metrics <- metrics[vapply(metrics, function(m) any(is.finite(qc_df[[m]])), logical(1))]
  if (length(metrics) == 0) {
    return(NULL)
  }
  ord <- order(qc_df$Section, qc_df$ROI_Type, qc_df$ROI)
  qc_df$ROI <- factor(qc_df$ROI, levels = unique(qc_df$ROI[ord]))
  long <- do.call(rbind, lapply(metrics, function(m) {
    data.frame(ROI = qc_df$ROI, ROI_Type = qc_df$ROI_Type, Metric = m, Value = qc_df[[m]], stringsAsFactors = FALSE)
  }))
  long$Metric <- factor(long$Metric, levels = metrics, labels = c(
    Count = "Count (target probes)", Nuclei = "Nuclei count",
    Sequencing_Saturation = "Sequencing saturation (%)", CountPerNuclei = "Count per nucleus"
  )[metrics])
  long <- long[is.finite(long$Value), , drop = FALSE]

  p <- ggplot2::ggplot(long, ggplot2::aes(x = ROI, y = Value, fill = ROI_Type)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::facet_wrap(~Metric, ncol = 1, scales = "free_y") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      legend.position = "bottom",
      strip.background = ggplot2::element_rect(fill = "#eef2f0")
    ) +
    ggplot2::labs(
      title = "ROI QC metrics (VoltRon vrBarPlot style)",
      subtitle = "One bar per ROI, ordered by section and ROI type",
      x = NULL, y = NULL, fill = "ROI type"
    )
  make_plot_entry(function() print(p), width = 14, height = 11)
}

roi_cpn_filter_entry <- function(qc_df, cutoff) {
  df <- qc_df[is.finite(qc_df$CountPerNuclei), , drop = FALSE]
  if (nrow(df) == 0) {
    return(NULL)
  }
  ord <- order(df$CountPerNuclei)
  df$ROI <- factor(df$ROI, levels = df$ROI[ord])
  p <- ggplot2::ggplot(df, ggplot2::aes(x = ROI, y = CountPerNuclei, fill = CountPerNuclei_Filter)) +
    ggplot2::geom_col(width = 0.85) +
    ggplot2::geom_hline(yintercept = cutoff, linetype = "dashed", colour = "#a44a3f") +
    ggplot2::scale_y_log10() +
    ggplot2::scale_fill_manual(values = c("Pass" = "#197278", "Below cutoff" = "#d1495b", "No nuclei count" = "grey60")) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), legend.position = "bottom") +
    ggplot2::labs(
      title = "Count per nucleus filter",
      subtitle = paste0(
        "VoltRon keeps ROIs with CountPerNuclei > ", format(cutoff, big.mark = ","), ": ",
        sum(df$CountPerNuclei_Filter == "Pass"), " of ", nrow(df), " ROIs pass. ",
        "GeomxFlow QC flags are applied separately in the QC tab."
      ),
      x = NULL, y = "Count per nucleus (log10 axis)", fill = NULL
    )
  make_plot_entry(function() print(p), width = 14, height = 6.5)
}

roi_coordinate_frame <- function(ann, params) {
  x_col <- params$x_col %||% ""
  y_col <- params$y_col %||% ""
  if (!nzchar(x_col) || !nzchar(y_col) || !all(c(x_col, y_col) %in% colnames(ann))) {
    return(NULL)
  }
  area_col <- roi_find_column(colnames(ann), roi_area_candidates())
  df <- data.frame(
    ROI_ID = ann$ROI_ID,
    ROI = roi_display_labels(ann, params$label_col %||% ""),
    Section = roi_text(ann[[params$section_col]] %||% rep(NA, nrow(ann))),
    ROI_Type = roi_text(ann[[params$type_col]] %||% rep(NA, nrow(ann))),
    Group = roi_text(ann[[params$group_col]] %||% rep(NA, nrow(ann))),
    X = roi_num(ann[[x_col]]),
    Y = roi_num(ann[[y_col]]),
    Area = if (nzchar(area_col)) roi_num(ann[[area_col]]) else NA_real_,
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$X) & is.finite(df$Y), , drop = FALSE]
  if (nrow(df) == 0) NULL else df
}

roi_slide_map_entry <- function(coords) {
  centers <- stats::aggregate(cbind(X, Y) ~ Section, data = coords, FUN = stats::median)
  tops <- stats::aggregate(Y ~ Section, data = coords, FUN = min)
  centers$Y <- tops$Y[match(centers$Section, tops$Section)]
  p <- ggplot2::ggplot(coords, ggplot2::aes(x = X, y = Y)) +
    ggplot2::geom_point(ggplot2::aes(colour = Group, shape = ROI_Type), size = 2.6, alpha = 0.9) +
    ggplot2::geom_label(data = centers, ggplot2::aes(label = Section), vjust = 1.4, size = 3.3, alpha = 0.85) +
    ggplot2::scale_y_reverse() +
    ggplot2::scale_shape_manual(values = c(16, 17, 15, 18, 3, 4, 8, 1, 2, 0, 5, 6)[seq_along(unique(coords$ROI_Type))]) +
    ggplot2::coord_equal() +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "ROIs on the slide by group",
      subtitle = "ROI centre coordinates from the annotation; each label marks one tissue section",
      x = "X (scan coordinate)", y = "Y (scan coordinate)", colour = "Group", shape = "ROI type"
    )
  make_plot_entry(function() print(p), width = 11, height = 10)
}

roi_point_size <- function(area) {
  area <- roi_num(area)
  if (!any(is.finite(area))) {
    return(rep(3, length(area)))
  }
  s <- sqrt(pmax(area, 0))
  s[!is.finite(s)] <- stats::median(s, na.rm = TRUE)
  2 + 6 * (s - min(s)) / max(diff(range(s)), 1)
}

roi_section_map_entry <- function(coords, ncol = 4L) {
  coords$size <- roi_point_size(coords$Area)
  n_sec <- length(unique(coords$Section))
  p <- ggplot2::ggplot(coords, ggplot2::aes(x = X, y = Y, colour = ROI_Type)) +
    ggplot2::geom_point(ggplot2::aes(size = size), alpha = 0.75) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_y_reverse() +
    ggplot2::facet_wrap(~Section, scales = "free", ncol = min(ncol, n_sec)) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), legend.position = "bottom") +
    ggplot2::labs(
      title = "ROI types in each tissue section (VoltRon vrSpatialPlot style)",
      subtitle = "Point size follows ROI area",
      x = NULL, y = NULL, colour = "ROI type"
    )
  make_plot_entry(function() print(p), width = 13, height = 3.4 * ceiling(n_sec / min(ncol, n_sec)) + 1.5)
}

roi_log_expression <- function(norm_object, norm_elt = "q_norm") {
  elts <- assay_element_names(norm_object)
  elt <- if (norm_elt %in% elts) norm_elt else if ("q_norm" %in% elts) "q_norm" else "exprs"
  mat <- get_assay_matrix(norm_object, elt = elt)
  list(mat = log2(pmax(mat, 0) + 1), elt = elt)
}

roi_match_genes <- function(genes, available) {
  genes <- unique(clean_text(as.character(genes %||% character())))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0) {
    return(character())
  }
  hits <- available[match(toupper(genes), toupper(available))]
  hits[!is.na(hits)]
}

roi_feature_map_entry <- function(coords, log_mat, genes, sections) {
  genes <- roi_match_genes(genes, rownames(log_mat))
  if (length(genes) == 0) {
    return(NULL)
  }
  df <- coords[coords$ROI_ID %in% colnames(log_mat), , drop = FALSE]
  if (length(sections) > 0) {
    df <- df[df$Section %in% sections, , drop = FALSE]
  }
  if (nrow(df) == 0) {
    return(NULL)
  }
  long <- do.call(rbind, lapply(genes, function(g) {
    data.frame(df, Gene = g, Expression = as.numeric(log_mat[g, df$ROI_ID]), stringsAsFactors = FALSE)
  }))
  long$Gene <- factor(long$Gene, levels = genes)
  long$size <- roi_point_size(long$Area)
  n_sec <- length(unique(long$Section))

  p <- ggplot2::ggplot(long, ggplot2::aes(x = X, y = Y)) +
    ggplot2::geom_point(ggplot2::aes(colour = Expression, size = size), alpha = 0.9) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_colour_viridis_c(option = "magma", direction = -1) +
    ggplot2::scale_y_reverse() +
    ggplot2::facet_wrap(~ Gene + Section, scales = "free", ncol = n_sec) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank()) +
    ggplot2::labs(
      title = paste0("Expression of ", paste(genes, collapse = ", "), " on the ROI map (VoltRon vrSpatialFeaturePlot style)"),
      subtitle = "Colour = log2(normalized count + 1); one panel per gene and section",
      x = NULL, y = NULL, colour = "log2 expr"
    )
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(ggplot2::aes(label = ROI), size = 2.4, max.overlaps = 25, colour = "grey20", seed = 1)
  } else {
    p <- p + ggplot2::geom_text(ggplot2::aes(label = ROI), size = 2.2, vjust = -1, colour = "grey20")
  }
  make_plot_entry(function() print(p), width = 4.5 * n_sec + 2, height = 4.2 * length(genes) + 1.2)
}

roi_pca <- function(log_mat, n_genes = 1000L) {
  if (ncol(log_mat) < 3) {
    return(NULL)
  }
  vars <- apply(log_mat, 1, stats::var)
  vars <- vars[is.finite(vars) & vars > 0]
  keep <- names(sort(vars, decreasing = TRUE))[seq_len(min(as.integer(n_genes), length(vars)))]
  if (length(keep) < 3) {
    return(NULL)
  }
  pc <- stats::prcomp(t(log_mat[keep, , drop = FALSE]), center = TRUE, scale. = TRUE)
  var_exp <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  list(
    scores = data.frame(ROI_ID = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                        PC3 = if (ncol(pc$x) >= 3) pc$x[, 3] else NA_real_, stringsAsFactors = FALSE),
    variance = data.frame(PC = paste0("PC", seq_along(var_exp)), Percent_Variance = round(var_exp, 2), stringsAsFactors = FALSE),
    n_genes = length(keep)
  )
}

roi_pca_entry <- function(scores, variance, colour_col, colour_label, title) {
  if (!colour_col %in% colnames(scores)) {
    return(NULL)
  }
  df <- scores
  df$Colour <- df[[colour_col]]
  df$Colour[is.na(df$Colour)] <- "NA"
  p <- ggplot2::ggplot(df, ggplot2::aes(x = PC1, y = PC2, colour = Colour)) +
    ggplot2::geom_point(size = 3, alpha = 0.9) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = title,
      x = paste0("PC1 (", variance$Percent_Variance[1], "%)"),
      y = paste0("PC2 (", variance$Percent_Variance[2], "%)"),
      colour = colour_label
    )
  make_plot_entry(function() print(p), width = 9, height = 7)
}

# limma on log2 normalized expression. `groups` is a factor; contrasts are
# given as c(test, reference) pairs.
roi_limma_contrasts <- function(log_mat, groups, pairs, block = NULL) {
  load_ok <- requireNamespace("limma", quietly = TRUE)
  if (!isTRUE(load_ok)) {
    stop("The limma package is required for the ROI analysis differential tests.", call. = FALSE)
  }
  groups <- droplevels(factor(groups))
  lv <- levels(groups)
  safe <- make.names(lv, unique = TRUE)
  names(safe) <- lv
  design <- stats::model.matrix(~ 0 + groups)
  colnames(design) <- safe
  # Optional blocking factor (for example the tissue section / case): each
  # section's overall expression level is removed before groups are compared.
  if (!is.null(block)) {
    block <- droplevels(factor(block))
    if (nlevels(block) >= 2) {
      design_b <- stats::model.matrix(~ 0 + groups + block)
      colnames(design_b)[seq_along(safe)] <- safe
      colnames(design_b) <- make.names(colnames(design_b), unique = TRUE)
      if (qr(design_b)$rank == ncol(design_b) && nrow(design_b) > ncol(design_b)) {
        design <- design_b
      }
    }
  }
  fit <- limma::lmFit(log_mat, design)
  out <- list()
  for (pr in pairs) {
    if (!all(pr %in% lv)) {
      next
    }
    cm <- limma::makeContrasts(contrasts = paste0(safe[pr[1]], " - ", safe[pr[2]]), levels = design)
    fit2 <- limma::eBayes(limma::contrasts.fit(fit, cm), trend = TRUE, robust = TRUE)
    tt <- limma::topTable(fit2, number = Inf, sort.by = "P")
    tt$Gene <- rownames(tt)
    tt$Comparison <- paste0(pr[1], " vs ", pr[2])
    out[[length(out) + 1L]] <- tt[, c("Gene", "Comparison", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
  }
  if (length(out) == 0) {
    return(data.frame())
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

roi_volcano_entry <- function(res, lfc_cut, fdr_cut, title, label_n = 12L, ncol = 3L) {
  if (!is.data.frame(res) || nrow(res) == 0) {
    return(NULL)
  }
  res$Status <- "Not significant"
  res$Status[res$adj.P.Val < fdr_cut & res$logFC >= lfc_cut] <- "Up"
  res$Status[res$adj.P.Val < fdr_cut & res$logFC <= -lfc_cut] <- "Down"
  res$negLog10FDR <- -log10(pmax(res$adj.P.Val, 1e-300))
  lab <- do.call(rbind, lapply(split(res, res$Comparison), function(d) {
    d <- d[d$Status != "Not significant", , drop = FALSE]
    utils::head(d[order(d$adj.P.Val, -abs(d$logFC)), , drop = FALSE], label_n)
  }))
  n_cmp <- length(unique(res$Comparison))
  p <- ggplot2::ggplot(res, ggplot2::aes(x = logFC, y = negLog10FDR, colour = Status)) +
    ggplot2::geom_point(size = 0.9, alpha = 0.6) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey55") +
    ggplot2::geom_hline(yintercept = -log10(fdr_cut), linetype = "dashed", colour = "grey55") +
    ggplot2::scale_colour_manual(values = c("Up" = "#c0392b", "Down" = "#2471a3", "Not significant" = "grey70")) +
    ggplot2::facet_wrap(~Comparison, ncol = min(ncol, n_cmp), scales = "free") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(title = title, x = "log2 fold change", y = "-log10 FDR", colour = NULL)
  if (is.data.frame(lab) && nrow(lab) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = Gene), size = 2.8, max.overlaps = 30, show.legend = FALSE, seed = 1)
    } else {
      p <- p + ggplot2::geom_text(data = lab, ggplot2::aes(label = Gene), size = 2.6, vjust = -0.6, show.legend = FALSE)
    }
  }
  make_plot_entry(function() print(p), width = 5 * min(ncol, n_cmp) + 1, height = 4.6 * ceiling(n_cmp / min(ncol, n_cmp)) + 1)
}

roi_heatmap_entry <- function(log_mat, genes, ann_df, title, max_genes = 60L) {
  genes <- unique(genes)
  genes <- genes[genes %in% rownames(log_mat)]
  if (length(genes) < 2 || ncol(log_mat) < 2 || !requireNamespace("pheatmap", quietly = TRUE)) {
    return(NULL)
  }
  genes <- utils::head(genes, max_genes)
  z <- t(scale(t(log_mat[genes, , drop = FALSE])))
  z[!is.finite(z)] <- 0
  z <- pmax(pmin(z, 3), -3)
  ord <- order(ann_df$ROI_Type, ann_df$Group, ann_df$Section)
  ann_df <- ann_df[ord, , drop = FALSE]
  z <- z[, ann_df$ROI_ID, drop = FALSE]
  col_ann <- data.frame(
    `ROI type` = ann_df$ROI_Type,
    Group = ann_df$Group,
    Section = ann_df$Section,
    row.names = ann_df$ROI_ID,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  col_ann <- col_ann[, vapply(col_ann, function(x) length(unique(x)) > 1, logical(1)), drop = FALSE]
  ht <- pheatmap::pheatmap(
    z,
    cluster_cols = FALSE,
    cluster_rows = TRUE,
    show_colnames = FALSE,
    show_rownames = length(genes) <= max_genes,
    fontsize_row = 7,
    annotation_col = if (ncol(col_ann) > 0) col_ann else NA,
    color = grDevices::colorRampPalette(c("#2471a3", "#f7f7f7", "#c0392b"))(101),
    breaks = seq(-3, 3, length.out = 102),
    border_color = NA,
    main = title,
    silent = TRUE
  )
  make_plot_entry(function() {
    grid::grid.newpage()
    grid::grid.draw(ht$gtable)
  }, width = 12, height = max(7, 0.16 * length(genes) + 3))
}

roi_gene_bar_entry <- function(log_mat, genes, ann_df, title) {
  genes <- roi_match_genes(genes, rownames(log_mat))
  if (length(genes) == 0 || nrow(ann_df) == 0) {
    return(NULL)
  }
  long <- do.call(rbind, lapply(genes, function(g) {
    data.frame(ROI = ann_df$ROI, Level = ann_df$Level, Gene = g,
               Expression = as.numeric(log_mat[g, ann_df$ROI_ID]), stringsAsFactors = FALSE)
  }))
  long$Gene <- factor(long$Gene, levels = genes)
  long$ROI <- factor(long$ROI, levels = unique(ann_df$ROI[order(ann_df$Level, ann_df$ROI)]))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = ROI, y = Expression, fill = Level)) +
    ggplot2::geom_col(width = 0.8) +
    ggplot2::facet_wrap(~Gene, scales = "free_y", ncol = 4) +
    ggplot2::scale_fill_manual(values = c("#c0392b", "#2471a3", "#7d8c3c", "#8e5ea2")[seq_along(unique(long$Level))]) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 7), legend.position = "bottom") +
    ggplot2::labs(title = title, x = NULL, y = "log2(normalized count + 1)", fill = NULL)
  make_plot_entry(function() print(p), width = 13, height = 3.2 * ceiling(length(genes) / 4) + 1.8)
}

# Main entry point --------------------------------------------------------------
# norm_object: normalized GeoMx object (QC-passed ROIs, gene-level).
# raw_object:  imported GeoMx object with every ROI (used for the QC bars).
run_roi_analysis_pipeline <- function(norm_object, raw_object = NULL, params = list()) {
  load_stage_packages("geomx")
  p <- utils::modifyList(default_roi_analysis_params(), params %||% list())
  notes <- character()
  tables <- list()
  plots <- list()

  ann <- roi_annotation_frame(norm_object)
  cols <- colnames(ann)
  p$section_col <- roi_find_column(cols, c(p$section_col, roi_section_candidates()))
  p$type_col <- roi_find_column(cols, c(p$type_col, "Segment"))
  p$group_col <- roi_find_column(cols, c(p$group_col, "group"))
  p$label_col <- roi_find_column(cols, c(p$label_col, roi_label_candidates()))
  if (!nzchar(p$x_col) || !(p$x_col %in% cols)) p$x_col <- roi_find_column(cols, roi_x_candidates())
  if (!nzchar(p$y_col) || !(p$y_col %in% cols)) p$y_col <- roi_find_column(cols, roi_y_candidates())
  if (!nzchar(p$section_col)) {
    stop("Choose a section column (for example Case_ID, Core_ID or slide_id) for the ROI analysis.", call. = FALSE)
  }

  roi_labels <- roi_display_labels(ann, p$label_col)
  base_df <- data.frame(
    ROI_ID = ann$ROI_ID,
    ROI = roi_labels,
    Section = roi_text(ann[[p$section_col]]),
    ROI_Type = roi_text(ann[[p$type_col]]),
    Group = roi_text(ann[[p$group_col]]),
    stringsAsFactors = FALSE
  )

  # 1. Per-ROI QC (all imported ROIs) --------------------------------------
  qc_source <- raw_object %||% norm_object
  qc_df <- tryCatch(roi_qc_metrics(qc_source, p), error = function(e) {
    notes <<- c(notes, paste("ROI QC metrics skipped:", conditionMessage(e)))
    NULL
  })
  if (is.data.frame(qc_df) && nrow(qc_df) > 0) {
    qc_df$In_Normalized_Data <- ifelse(qc_df$ROI_ID %in% ann$ROI_ID, "Yes", "No (removed by QC)")
    tables[["ROI Analysis: QC Metrics per ROI"]] <- qc_df
    plots[["ROI Analysis: QC Metrics per ROI"]] <- roi_qc_bar_entry(qc_df)
    plots[["ROI Analysis: Count per Nucleus Filter"]] <- roi_cpn_filter_entry(qc_df, roi_num(p$cpn_cutoff))
  }

  # 2. ROI maps -------------------------------------------------------------
  coords_all <- if (!is.null(raw_object)) {
    roi_coordinate_frame(roi_annotation_frame(raw_object), utils::modifyList(p, list()))
  } else {
    roi_coordinate_frame(ann, p)
  }
  coords <- roi_coordinate_frame(ann, p)
  if (is.null(coords)) {
    notes <- c(notes, "ROI maps skipped: choose the X and Y coordinate columns of the annotation (ROI centre coordinates).")
  } else {
    tables[["ROI Analysis: ROI Coordinates"]] <- coords
    plots[["ROI Analysis: Slide Map by Group"]] <- roi_slide_map_entry(coords_all %||% coords)
    plots[["ROI Analysis: ROI Types per Section"]] <- roi_section_map_entry(coords)
  }

  # 3. Expression ---------------------------------------------------------
  le <- roi_log_expression(norm_object, p$norm_elt)
  log_mat <- le$mat[, ann$ROI_ID, drop = FALSE]

  # Genes used for PCA and the differential tests. Genes that never rise above
  # the background are dropped (GeoMx LOQ detection rate when Segment Gene
  # Detection has run, otherwise VoltRon's rule of a maximum count above 10), so
  # low-signal ROIs cannot push background noise to the top of the marker lists.
  fd <- tryCatch(as.data.frame(Biobase::fData(norm_object), stringsAsFactors = FALSE), error = function(e) data.frame())
  min_rate <- roi_num(p$min_detection_rate %||% 0.1)
  if (!is.finite(min_rate)) min_rate <- 0.1
  if ("DetectionRate" %in% colnames(fd) && all(rownames(log_mat) %in% rownames(fd))) {
    rate <- roi_num(fd[rownames(log_mat), "DetectionRate"])
    keep_genes <- is.finite(rate) & rate >= min_rate
    gene_filter_note <- paste0("Above LOQ in at least ", round(100 * min_rate), "% of ROIs")
  } else {
    raw_counts <- Biobase::exprs(norm_object)[rownames(log_mat), ann$ROI_ID, drop = FALSE]
    keep_genes <- apply(raw_counts, 1, max, na.rm = TRUE) > 10
    gene_filter_note <- "Maximum raw count above 10 (VoltRon rule)"
  }
  keep_genes[is.na(keep_genes)] <- FALSE
  if (sum(keep_genes) < 50) {
    keep_genes[] <- TRUE
    gene_filter_note <- "All genes (too few genes passed the detection filter)"
  }
  test_mat <- log_mat[keep_genes, , drop = FALSE]

  if (!is.null(coords)) {
    feature_genes <- roi_match_genes(p$feature_genes, rownames(log_mat))
    missing_genes <- setdiff(toupper(p$feature_genes), toupper(feature_genes))
    if (length(missing_genes) > 0) {
      notes <- c(notes, paste("Feature map genes not found after QC:", paste(missing_genes, collapse = ", ")))
    }
    sections <- intersect(as.character(p$feature_sections %||% character()), unique(coords$Section))
    if (length(feature_genes) > 0) {
      plots[["ROI Analysis: Gene Expression on ROI Map"]] <- roi_feature_map_entry(coords, log_mat, feature_genes, sections)
    }
  }

  # 4. PCA -----------------------------------------------------------------
  pca <- roi_pca(test_mat, p$n_variable_genes)
  if (!is.null(pca)) {
    scores <- merge(pca$scores, base_df, by = "ROI_ID", sort = FALSE)
    tables[["ROI Analysis: PCA Scores"]] <- scores
    tables[["ROI Analysis: PCA Variance Explained"]] <- utils::head(pca$variance, 10)
    plots[["ROI Analysis: PCA by Group"]] <- roi_pca_entry(scores, pca$variance, "Group", p$group_col, "PCA of ROIs coloured by group (condition)")
    plots[["ROI Analysis: PCA by ROI Type"]] <- roi_pca_entry(scores, pca$variance, "ROI_Type", "ROI type", "PCA of ROIs coloured by ROI type")
    plots[["ROI Analysis: PCA by Section"]] <- roi_pca_entry(scores, pca$variance, "Section", p$section_col, "PCA of ROIs coloured by tissue section")
  }

  # 5. ROI-type differential expression against a reference type ----------
  type_counts <- table(base_df$ROI_Type)
  usable_types <- names(type_counts)[type_counts >= 2]
  base_type <- p$type_base %||% ""
  if (!nzchar(base_type) || !(base_type %in% usable_types)) {
    base_type <- if (length(usable_types) > 0) names(sort(type_counts[usable_types], decreasing = TRUE))[1] else ""
  }
  type_res <- data.frame()
  if (nzchar(base_type) && length(usable_types) >= 2) {
    keep <- base_df$ROI_Type %in% usable_types
    pairs <- lapply(setdiff(usable_types, base_type), function(t) c(t, base_type))
    type_res <- tryCatch(
      roi_limma_contrasts(test_mat[, keep, drop = FALSE], base_df$ROI_Type[keep], pairs, block = base_df$Section[keep]),
      error = function(e) {
        notes <<- c(notes, paste("ROI-type differential expression failed:", conditionMessage(e)))
        data.frame()
      }
    )
    skipped <- setdiff(names(type_counts), usable_types)
    if (length(skipped) > 0) {
      notes <- c(notes, paste("ROI types with fewer than 2 ROIs were not tested:", paste(skipped, collapse = ", ")))
    }
  } else {
    notes <- c(notes, "ROI-type differential expression skipped: at least two ROI types with 2+ ROIs are needed.")
  }
  if (nrow(type_res) > 0) {
    sig <- type_res[type_res$adj.P.Val < p$fdr_cut & abs(type_res$logFC) >= p$lfc_cut, , drop = FALSE]
    tables[["ROI Analysis: ROI-type DE Results"]] <- type_res
    tables[["ROI Analysis: ROI-type DE Significant"]] <- sig
    plots[["ROI Analysis: ROI-type DE Volcano"]] <- roi_volcano_entry(
      type_res, p$lfc_cut, p$fdr_cut,
      paste0("ROI-type differential expression against ", base_type, " (limma on log2 normalized counts)")
    )
    if (nrow(sig) > 0) {
      # Rank markers by effect size among reasonably expressed genes, so genes
      # that only reach significance near the background level do not dominate.
      # Heatmap rows are marker genes: up-regulated in an ROI type relative to
      # the reference type among the better-expressed half of the genes, ranked
      # by fold change (or, when few qualify, all significant genes by |t|).
      expr_floor <- stats::quantile(type_res$AveExpr, 0.5, na.rm = TRUE)
      sig_hm <- sig[sig$AveExpr >= expr_floor & sig$logFC > 0, , drop = FALSE]
      if (nrow(sig_hm) >= 10) {
        sig <- sig_hm[order(-sig_hm$logFC), , drop = FALSE]
      } else {
        sig <- sig[order(-abs(sig$t)), , drop = FALSE]
      }
      per_cmp <- ceiling(p$heatmap_max_genes / max(1, length(unique(sig$Comparison))))
      hm_genes <- unique(unlist(lapply(split(sig, sig$Comparison), function(d) utils::head(d$Gene, per_cmp))))
      plots[["ROI Analysis: ROI-type DE Heatmap"]] <- roi_heatmap_entry(
        log_mat, hm_genes, base_df,
        paste0("Top ROI-type marker genes (FDR < ", p$fdr_cut, ", |log2FC| >= ", p$lfc_cut, ")"),
        max_genes = p$heatmap_max_genes
      )
    } else {
      notes <- c(notes, "No ROI-type genes passed the FDR and fold-change cut-offs, so the heatmap was not drawn.")
    }
  }

  # 6. Focused comparison (for example fibrotic ROIs: case 5 vs case 4) ----
  contrast_col <- roi_find_column(cols, p$contrast_col %||% "")
  subset_col <- roi_find_column(cols, p$subset_col %||% "")
  a <- clean_text(p$contrast_a %||% "")
  b <- clean_text(p$contrast_b %||% "")
  if (nzchar(contrast_col) && nzchar(a) && nzchar(b) && !identical(a, b)) {
    keep <- rep(TRUE, nrow(ann))
    subset_label <- "all"
    subset_values <- clean_text(as.character(p$subset_values %||% character()))
    subset_values <- subset_values[nzchar(subset_values)]
    if (nzchar(subset_col) && length(subset_values) > 0) {
      keep <- roi_text(ann[[subset_col]]) %in% subset_values
      subset_label <- paste(subset_values, collapse = "/")
    }
    lev <- roi_text(ann[[contrast_col]])
    keep <- keep & lev %in% c(a, b)
    n_a <- sum(keep & lev == a)
    n_b <- sum(keep & lev == b)
    title_stub <- paste0(a, " vs ", b, " in ", subset_label, " ROIs")
    if (n_a >= 2 && n_b >= 2) {
      sub_res <- tryCatch(
        roi_limma_contrasts(test_mat[, keep, drop = FALSE], factor(lev[keep], levels = c(b, a)), list(c(a, b))),
        error = function(e) {
          notes <<- c(notes, paste("Focused comparison failed:", conditionMessage(e)))
          data.frame()
        }
      )
      if (nrow(sub_res) > 0) {
        sub_sig <- sub_res[sub_res$adj.P.Val < p$fdr_cut & abs(sub_res$logFC) >= p$lfc_cut, , drop = FALSE]
        sub_sig <- sub_sig[order(-sub_sig$logFC), , drop = FALSE]
        tables[["ROI Analysis: Focused Comparison Results"]] <- sub_res
        tables[["ROI Analysis: Focused Comparison Significant"]] <- sub_sig
        plots[["ROI Analysis: Focused Comparison Volcano"]] <- roi_volcano_entry(
          sub_res, p$lfc_cut, p$fdr_cut,
          paste0(title_stub, " (n = ", n_a, " vs ", n_b, ", limma)"),
          label_n = 20L, ncol = 1L
        )
        sel <- data.frame(ROI_ID = ann$ROI_ID[keep], ROI = roi_labels[keep], Level = lev[keep], stringsAsFactors = FALSE)
        bar_genes <- roi_match_genes(p$contrast_genes, rownames(log_mat))
        if (length(bar_genes) == 0) {
          bar_genes <- utils::head(c(sub_sig$Gene[sub_sig$logFC > 0], sub_sig$Gene[sub_sig$logFC < 0]), 8)
        }
        plots[["ROI Analysis: Focused Comparison Genes per ROI"]] <- roi_gene_bar_entry(
          log_mat, bar_genes, sel, paste0("Selected genes per ROI: ", title_stub)
        )
        if (!is.null(coords)) {
          sub_coords <- coords[coords$ROI_ID %in% sel$ROI_ID, , drop = FALSE]
          if (nrow(sub_coords) > 0) {
            plots[["ROI Analysis: Focused Comparison ROI Map"]] <- roi_section_map_entry(sub_coords, ncol = 2L)
          }
        }
      }
    } else {
      notes <- c(notes, paste0(
        "Focused comparison skipped: ", title_stub, " needs at least 2 ROIs per side after QC (found ",
        n_a, " and ", n_b, ")."
      ))
    }
  } else {
    notes <- c(notes, "Focused comparison not configured: choose a comparison column and two different levels.")
  }

  plots <- plots[!vapply(plots, is.null, logical(1))]

  summary_df <- data.frame(
    Item = c(
      "ROIs in normalized data", "Genes in normalized data", "Genes used for PCA and tests", "Section column", "ROI type column",
      "Group column", "Coordinate columns", "Expression used", "Reference ROI type",
      "Focused comparison", "Differential test", "Cut-offs"
    ),
    Value = c(
      ncol(log_mat), nrow(log_mat), paste0(nrow(test_mat), " (", gene_filter_note, ")"), p$section_col, p$type_col, p$group_col,
      if (!is.null(coords)) paste(p$x_col, p$y_col, sep = ", ") else "Not available",
      paste0("log2(", le$elt, " + 1)"),
      if (nzchar(base_type)) base_type else "Not tested",
      if (nzchar(contrast_col) && nzchar(a) && nzchar(b)) paste0(contrast_col, ": ", a, " vs ", b) else "Not configured",
      "limma (lmFit + eBayes, trend = TRUE, robust = TRUE); ROI-type test adjusted for section",
      paste0("FDR < ", p$fdr_cut, ", |log2FC| >= ", p$lfc_cut)
    ),
    stringsAsFactors = FALSE
  )
  tables <- c(list("ROI Analysis Summary" = summary_df), tables)
  if (length(notes) > 0) {
    tables[["ROI Analysis Notes"]] <- data.frame(Note = notes, stringsAsFactors = FALSE)
  }

  list(tables = tables, plots = plots, notes = notes, params = p)
}
