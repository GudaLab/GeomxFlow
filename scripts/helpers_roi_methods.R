# =============================================================================
# scripts/helpers_roi_methods.R  (GeomxFlow)
#
# Two ROI-level methods ported from VisiumFlow / XeniumFlow:
#   Cell Type Deconvolution   cell-type proportions of every ROI / AOI with
#                             SpatialDecon (NanoString; Danaher et al. 2022)
#                             or a built-in non-negative least squares fit,
#                             against SpatialDecon's safeTME matrix or an
#                             uploaded cell profile matrix
#   Pathway and TF Activity   PROGENy pathway, CollecTRI / DoRothEA TF and
#                             MSigDB Hallmark activities of every ROI, scored
#                             with decoupleR (ULM) or the same built-in ULM
#                             (scripts/davis_methods.R)
# Both read the normalized GeoMx object of the Normalization page.
# =============================================================================

# log2 and linear normalized expression of the ROIs and their annotation
gdsp_roi_expression <- function(norm_object) {
  if (is.null(norm_object)) stop("Run Normalization first.", call. = FALSE)
  elts <- tryCatch(Biobase::assayDataElementNames(norm_object), error = function(e) character())
  lin_elt <- intersect(c("q_norm", "neg_norm"), elts)[1]
  if (is.na(lin_elt)) lin_elt <- "exprs"
  linear <- as.matrix(get_assay_matrix(norm_object, lin_elt))
  log_elt <- intersect(c(if (identical(lin_elt, "neg_norm")) "log_neg" else "log_q", grep("^log_", elts, value = TRUE)), elts)[1]
  logm <- if (!is.na(log_elt)) as.matrix(get_assay_matrix(norm_object, log_elt)) else log2(linear + 1)
  meta <- as.data.frame(Biobase::pData(norm_object), stringsAsFactors = FALSE)
  list(linear = linear, log = logm, meta = meta, linear_elt = lin_elt, log_elt = if (is.na(log_elt)) "log2(x + 1)" else log_elt)
}

gdsp_roi_groups <- function(meta, col) {
  if (is.null(col) || !nzchar(col) || !col %in% colnames(meta)) return(rep("All ROIs", nrow(meta)))
  g <- as.character(meta[[col]])
  g[is.na(g) | !nzchar(g)] <- "NA"
  g
}

# Lawson-Hanson non-negative least squares (nnls::nnls when installed)
gdsp_nnls <- function(A, b, tol = 1e-10, max_iter = 500L) {
  if (requireNamespace("nnls", quietly = TRUE)) return(nnls::nnls(A, b)$x)
  n <- ncol(A); x <- numeric(n); P <- logical(n)
  w <- as.vector(crossprod(A, b - A %*% x))
  iter <- 0L
  while (any(!P & w > tol) && iter < max_iter) {
    iter <- iter + 1L
    j <- which.max(ifelse(P, -Inf, w)); P[j] <- TRUE
    repeat {
      z <- numeric(n)
      coef <- qr.coef(qr(A[, P, drop = FALSE]), b); coef[is.na(coef)] <- 0
      z[P] <- coef
      if (all(z[P] > tol)) { x <- z; break }
      Q <- P & z <= tol
      alpha <- min(x[Q] / (x[Q] - z[Q]))
      x <- x + alpha * (z - x)
      P <- P & x > tol
      x[!P] <- 0
      if (!any(P)) break
    }
    w <- as.vector(crossprod(A, b - A %*% x))
  }
  x
}

# Cell profile matrix: SpatialDecon's safeTME (human immune and stromal cells)
# or an uploaded CSV / TSV with genes in rows and cell types in columns.
gdsp_deconv_reference <- function(reference = c("safeTME", "upload"), reference_file = NULL, organism = "human") {
  reference <- match.arg(reference)
  if (identical(reference, "upload")) {
    if (is.null(reference_file) || !file.exists(reference_file)) {
      stop("Upload a cell profile matrix (CSV or TSV: genes in the first column, one column per cell type).", call. = FALSE)
    }
    sep <- if (grepl("\\.(tsv|txt)$", tolower(reference_file))) "\t" else ","
    tab <- utils::read.table(reference_file, sep = sep, header = TRUE, check.names = FALSE, quote = "\"",
                             comment.char = "", stringsAsFactors = FALSE)
    if (ncol(tab) < 3) stop("The cell profile matrix needs a gene column and at least two cell-type columns.", call. = FALSE)
    genes <- as.character(tab[[1]])
    X <- as.matrix(tab[, -1, drop = FALSE])
    suppressWarnings(storage.mode(X) <- "numeric")
    keep <- !is.na(genes) & nzchar(genes) & !duplicated(genes) & rowSums(is.finite(X)) == ncol(X)
    X <- X[keep, , drop = FALSE]; rownames(X) <- genes[keep]
    if (any(X < 0)) stop("The cell profile matrix must not contain negative values.", call. = FALSE)
    return(list(X = X, label = paste0("Uploaded matrix (", basename(reference_file), ")")))
  }
  if (!requireNamespace("SpatialDecon", quietly = TRUE)) {
    stop("The safeTME cell profile matrix comes with the 'SpatialDecon' package. Restart GeomxFlow to install it, or upload a cell profile matrix.", call. = FALSE)
  }
  e <- new.env()
  utils::data("safeTME", package = "SpatialDecon", envir = e)
  X <- as.matrix(get("safeTME", envir = e))
  label <- "safeTME (SpatialDecon; human immune and stromal cells)"
  if (identical(organism, "mouse")) {
    # mouse gene symbols are the human ones in title case for most 1:1 orthologs
    rownames(X) <- paste0(substr(rownames(X), 1, 1), tolower(substring(rownames(X), 2)))
    X <- X[!duplicated(rownames(X)), , drop = FALSE]
    label <- paste(label, "- gene symbols converted to mouse capitalization")
  }
  list(X = X, label = label)
}

run_roi_deconvolution_pipeline <- function(norm_object, reference = "safeTME", reference_file = NULL,
                                           method = c("spatialdecon", "nnls"), organism = "human",
                                           group_col = "Segment", x_col = NULL, y_col = NULL, section_col = NULL) {
  method <- match.arg(method)
  ex <- gdsp_roi_expression(norm_object)
  ref <- gdsp_deconv_reference(reference, reference_file, organism)
  X <- ref$X
  norm <- ex$linear
  neg_rows <- grep("^NegProbe|^Neg[-_]", rownames(norm), value = TRUE)
  # background per ROI: the negative probes when kept, otherwise the 5th
  # percentile of the ROI's normalized expression
  if (length(neg_rows)) {
    bg_roi <- colMeans(norm[neg_rows, , drop = FALSE]); bg_note <- paste("negative probes (", paste(neg_rows, collapse = ", "), ")", sep = "")
  } else {
    bg_roi <- apply(norm, 2, stats::quantile, probs = 0.05, na.rm = TRUE); bg_note <- "5th percentile of each ROI (no negative probe kept)"
  }
  genes <- setdiff(intersect(rownames(norm), rownames(X)), neg_rows)
  if (length(genes) < 30L) {
    stop("Only ", length(genes), " genes of the cell profile matrix are in the data; deconvolution needs at least 30. ",
         "Check the organism or upload a matching cell profile matrix.", call. = FALSE)
  }
  X <- X[genes, , drop = FALSE]
  X <- X[, colSums(X) > 0, drop = FALSE]
  used <- method
  if (identical(method, "spatialdecon") && !requireNamespace("SpatialDecon", quietly = TRUE)) {
    used <- "nnls"
    message("SpatialDecon is not installed; the built-in non-negative least squares fit is used.")
  }
  if (identical(used, "spatialdecon")) {
    bg <- matrix(rep(bg_roi, each = nrow(norm)), nrow = nrow(norm), dimnames = dimnames(norm))
    res <- SpatialDecon::spatialdecon(norm = norm, bg = bg, X = ref$X, align_genes = TRUE)
    beta <- t(res$beta)
    method_label <- "SpatialDecon (log-normal regression)"
  } else {
    Y <- pmax(sweep(norm[genes, , drop = FALSE], 2, bg_roi, "-"), 0)
    beta <- t(vapply(seq_len(ncol(Y)), function(j) gdsp_nnls(X, Y[, j]), numeric(ncol(X))))
    if (ncol(X) == 1L) beta <- t(beta)
    dimnames(beta) <- list(colnames(Y), colnames(X))
    method_label <- "Built-in non-negative least squares"
  }
  beta[!is.finite(beta) | beta < 0] <- 0
  props <- beta / pmax(rowSums(beta), .Machine$double.eps)
  meta <- ex$meta[rownames(props), , drop = FALSE]
  groups <- gdsp_roi_groups(meta, group_col)
  id_cols <- intersect(c(group_col, "Segment", "group", "slide_id", section_col), colnames(meta))
  roi_info <- data.frame(ROI = rownames(props), meta[, unique(id_cols), drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
  prop_tab <- data.frame(roi_info, round(props, 5), check.names = FALSE, row.names = NULL)
  beta_tab <- data.frame(roi_info, round(beta, 4), check.names = FALSE, row.names = NULL)
  dominant <- colnames(props)[max.col(props, ties.method = "first")]
  group_means <- rowsum(props, groups) / as.vector(table(groups)[rownames(rowsum(props, groups))])
  mean_tab <- data.frame(Group = rownames(group_means), ROIs = as.vector(table(groups)[rownames(group_means)]),
                         round(group_means, 4), check.names = FALSE, row.names = NULL)

  pal <- davis_palette(ncol(props))
  names(pal) <- colnames(props)
  long <- data.frame(ROI = rep(rownames(props), ncol(props)), group = rep(groups, ncol(props)),
                     cell_type = factor(rep(colnames(props), each = nrow(props)), levels = colnames(props)),
                     proportion = as.vector(props), stringsAsFactors = FALSE)
  ord <- order(groups, dominant, -apply(props, 1, max))
  long$ROI <- factor(long$ROI, levels = rownames(props)[ord])
  group_label <- if (is.null(group_col) || !nzchar(group_col)) "Group" else group_col
  stacked <- ggplot2::ggplot(long, ggplot2::aes(ROI, proportion, fill = cell_type)) +
    ggplot2::geom_col(width = 1) +
    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_manual(values = pal, name = "Cell type") +
    ggplot2::scale_y_continuous(expand = c(0, 0), labels = scales::percent) +
    ggplot2::labs(x = paste("ROIs by", group_label), y = "Estimated proportion", title = "Cell type proportions of each ROI") +
    davis_theme(11) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  boxes <- ggplot2::ggplot(long, ggplot2::aes(group, proportion, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.85) +
    ggplot2::geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    ggplot2::facet_wrap(~cell_type, scales = "free_y") +
    ggplot2::scale_fill_manual(values = davis_palette(length(unique(groups))), guide = "none") +
    ggplot2::labs(x = group_label, y = "Estimated proportion", title = paste("Cell type proportions by", group_label)) +
    davis_theme(10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  hm_long <- data.frame(group = rep(rownames(group_means), ncol(group_means)),
                        cell_type = factor(rep(colnames(group_means), each = nrow(group_means)), levels = colnames(group_means)),
                        value = as.vector(group_means))
  heat <- ggplot2::ggplot(hm_long, ggplot2::aes(cell_type, group, fill = value)) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", 100 * value)), size = 3) +
    ggplot2::scale_fill_gradient(low = "white", high = "#d7301f", labels = scales::percent, name = "Mean\nproportion") +
    ggplot2::labs(x = NULL, y = group_label, title = paste("Mean cell type proportion per", group_label)) +
    davis_theme(11) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  plots <- list(
    "Deconvolution - Proportions per ROI" = make_plot_entry(function() print(stacked), width = 12, height = 6),
    "Deconvolution - Proportions by group" = make_plot_entry(function() print(boxes), width = 12, height = 10),
    "Deconvolution - Mean proportion heatmap" = make_plot_entry(function() print(heat), width = 11, height = 5 + 0.25 * nrow(group_means))
  )
  if (!is.null(x_col) && !is.null(y_col) && all(c(x_col, y_col) %in% colnames(meta))) {
    xy <- data.frame(x = suppressWarnings(as.numeric(meta[[x_col]])), y = suppressWarnings(as.numeric(meta[[y_col]])),
                     dominant = factor(dominant, levels = colnames(props)), purity = apply(props, 1, max),
                     section = if (!is.null(section_col) && section_col %in% colnames(meta)) as.character(meta[[section_col]]) else "All")
    xy <- xy[is.finite(xy$x) & is.finite(xy$y), , drop = FALSE]
    if (nrow(xy)) {
      map <- ggplot2::ggplot(xy, ggplot2::aes(x, y, colour = dominant, size = purity)) +
        ggplot2::geom_point(alpha = 0.85) +
        ggplot2::scale_y_reverse() +
        ggplot2::scale_colour_manual(values = pal, name = "Main cell type", drop = FALSE) +
        ggplot2::scale_size_continuous(range = c(1.5, 5), labels = scales::percent, name = "Proportion") +
        ggplot2::facet_wrap(~section, scales = "free") +
        ggplot2::labs(x = x_col, y = y_col, title = "Main cell type of each ROI on the slide") +
        davis_theme(11)
      plots[["Deconvolution - Main cell type map"]] <- make_plot_entry(function() print(map), width = 12, height = 9)
    }
  }
  summary_tab <- data.frame(
    Parameter = c("Method", "Cell profile matrix", "Cell types", "Genes used", "Normalized data", "Background", "ROI grouping"),
    Value = c(method_label, ref$label, ncol(props), length(genes), ex$linear_elt, bg_note, group_label),
    stringsAsFactors = FALSE
  )
  list(
    tables = list(
      "Deconvolution Summary" = summary_tab,
      "Cell Type Proportions per ROI" = prop_tab,
      "Cell Type Abundance per ROI" = beta_tab,
      "Mean Proportion per Group" = mean_tab
    ),
    plots = plots
  )
}

run_roi_activity_pipeline <- function(norm_object, network = c("progeny", "tf", "hallmark"), organism = "human",
                                      group_col = "Segment", minsize = 5L, max_features = 40L) {
  network <- match.arg(network)
  ex <- gdsp_roi_expression(norm_object)
  expr <- ex$log
  species <- if (identical(organism, "mouse")) "mouse" else "human"
  if (identical(network, "hallmark")) {
    t2g <- davis_msigdb_sets(species, "hallmark")
    net <- data.frame(source = sub("^HALLMARK_", "", as.character(t2g$term)), target = as.character(t2g$gene), mor = 1)
    net_label <- "MSigDB Hallmark gene sets"
  } else {
    net <- davis_activity_network(network, species)
    net_label <- if (identical(network, "progeny")) "PROGENy pathway footprints (top 500 genes)" else "TF regulons (CollecTRI, or DoRothEA A-C)"
  }
  net <- net[!duplicated(net[, c("source", "target")]), , drop = FALSE]
  shared <- intersect(unique(net$target), rownames(expr))
  if (length(shared) < 20L) {
    stop("Only ", length(shared), " network target genes are in the data; activity scores need at least 20. Check the organism.", call. = FALSE)
  }
  if (requireNamespace("decoupleR", quietly = TRUE)) {
    res <- decoupleR::run_ulm(mat = expr, network = net, .source = "source", .target = "target", .mor = "mor", minsize = minsize)
    scores <- tapply(res$score, list(res$condition, res$source), function(x) x[1])
    scores <- scores[colnames(expr), , drop = FALSE]
    label <- "decoupleR ULM score"
  } else {
    scores <- davis_ulm(expr, net, minsize = minsize)
    label <- "ULM t-score (built-in)"
  }
  scores <- as.matrix(scores); scores[!is.finite(scores)] <- 0
  meta <- ex$meta[rownames(scores), , drop = FALSE]
  groups <- stats::setNames(gdsp_roi_groups(meta, group_col), rownames(scores))
  group_label <- if (is.null(group_col) || !nzchar(group_col)) "Group" else group_col
  hm <- davis_activity_heatmap(scores, groups, label = label, group_label = group_label, max_features = max_features)
  names(hm$table)[names(hm$table) == "cells"] <- "ROIs"
  v <- apply(scores, 2, stats::var)
  top <- utils::head(names(sort(v, decreasing = TRUE)), 12L)
  long <- data.frame(group = rep(unname(groups), length(top)), activity = factor(rep(top, each = nrow(scores)), levels = top),
                     score = as.vector(scores[, top, drop = FALSE]))
  boxes <- ggplot2::ggplot(long, ggplot2::aes(group, score, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.85) +
    ggplot2::geom_jitter(width = 0.15, size = 0.7, alpha = 0.6) +
    ggplot2::facet_wrap(~activity, scales = "free_y") +
    ggplot2::scale_fill_manual(values = davis_palette(length(unique(groups))), guide = "none") +
    ggplot2::labs(x = group_label, y = label, title = "Most variable activities across ROIs") +
    davis_theme(10) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  show <- utils::head(names(sort(v, decreasing = TRUE)), max_features)
  z <- scale(scores[, show, drop = FALSE]); z[!is.finite(z)] <- 0
  roi_ord <- rownames(scores)[order(groups, rownames(scores))]
  act_ord <- if (ncol(z) > 2L) colnames(z)[stats::hclust(stats::dist(t(z)))$order] else colnames(z)
  zl <- data.frame(ROI = factor(rep(rownames(z), ncol(z)), levels = roi_ord), group = rep(unname(groups), ncol(z)),
                   activity = factor(rep(colnames(z), each = nrow(z)), levels = act_ord), z = pmax(pmin(as.vector(z), 3), -3))
  roi_heat <- ggplot2::ggplot(zl, ggplot2::aes(ROI, activity, fill = z)) +
    ggplot2::geom_tile() +
    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", name = "Scaled\nscore") +
    ggplot2::labs(x = paste("ROIs by", group_label), y = NULL, title = paste("Activity of each ROI (", label, ")", sep = "")) +
    davis_theme(10) + ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
  id_cols <- intersect(c(group_col, "Segment", "group", "slide_id"), colnames(meta))
  score_tab <- data.frame(ROI = rownames(scores), meta[, unique(id_cols), drop = FALSE], round(scores, 4),
                          check.names = FALSE, row.names = NULL)
  list(
    tables = list(
      "Activity Summary" = data.frame(
        Parameter = c("Network", "Scoring", "Organism", "Target genes in the data", "Activities scored", "Normalized data", "ROI grouping"),
        Value = c(net_label, label, species, length(shared), ncol(scores), ex$log_elt, group_label),
        stringsAsFactors = FALSE
      ),
      "Activity Scores per ROI" = score_tab,
      "Mean Activity per Group" = hm$table
    ),
    plots = list(
      "Activity - Mean per group heatmap" = make_plot_entry(function() print(hm$plot), width = 12, height = 4 + 0.3 * length(unique(groups))),
      "Activity - ROI heatmap" = make_plot_entry(function() print(roi_heat), width = 12, height = 3 + 0.18 * length(show)),
      "Activity - Top activities by group" = make_plot_entry(function() print(boxes), width = 12, height = 9)
    )
  )
}
