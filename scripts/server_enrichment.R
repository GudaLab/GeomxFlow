# =============================================================================
# scripts/server_enrichment.R  (GeomxFlow; sourced inside server(), local = TRUE)
#
# GO Enrichment, GSEA and Pathway Analysis figures: one "Visualization"
# dropdown with every style, the list shared by the six SpatioProfiler apps:
#   dot / bubble, bar, lollipop, enrichment map, gene-concept network (and its
#   circular layout), gene x term heatmap, UpSet of shared genes, tree of term
#   clusters, GO hierarchy (GO only), term-gene expression boxplot (ROI values),
#   and for GSEA also the ridge plot, running enrichment score and GSEA table.
# The styles are drawn from the clusterProfiler result of the run
# (rv$<key>$natives) by davis_enrich_plot() (scripts/davis_common.R), so a
# change of style, result or number of terms redraws at once without a rerun.
# Bulk Downloads exports the selected style of every result, or every style
# when "Also include every plot style" is ticked.
# =============================================================================

GDSP_ENRICH_KIND <- c(go = "go", gsea = "gsea", pathway = "pathway")

gdsp_enrich_natives <- function(key) {
  res <- rv[[key]]
  if (is.null(res)) list() else res$natives %||% list()
}

# Styles of one result: the GSEA list for a gseaResult (ridge plot, running
# score, GSEA table), the GO or pathway list for an over-representation result
# (the Pathway Analysis page has both kinds of result).
gdsp_enrich_result_styles <- function(key, native = NULL) {
  kind <- if (!is.null(native) && davis_enrich_is_gsea(native)) "gsea" else GDSP_ENRICH_KIND[[key]]
  davis_enrich_styles(kind, box = TRUE)
}

gdsp_enrich_style_label <- function(key, style) {
  styles <- c(davis_enrich_styles(GDSP_ENRICH_KIND[[key]], box = TRUE), davis_enrich_styles("gsea", box = TRUE))
  lab <- names(styles)[match(style, styles)]
  if (length(lab) && !is.na(lab)) lab else style
}

# Normalized log2 expression of the ROIs and the column the DE compared, for
# the term-gene expression boxplot.
gdsp_enrich_expression <- function() {
  obj <- rv$norm$data
  if (is.null(obj)) return(NULL)
  elts <- tryCatch(Biobase::assayDataElementNames(obj), error = function(e) character())
  log_elt <- intersect(c("log_q", "log_neg", grep("^log_", elts, value = TRUE)), elts)[1]
  m <- if (!is.na(log_elt)) {
    get_assay_matrix(obj, log_elt)
  } else {
    norm_elt <- intersect(c("q_norm", "neg_norm"), elts)[1]
    log2(get_assay_matrix(obj, if (is.na(norm_elt)) "exprs" else norm_elt) + 1)
  }
  meta <- Biobase::pData(obj)
  col <- tryCatch(current_de_params()$compare_col, error = function(e) "Segment")
  if (is.null(col) || !col %in% colnames(meta)) col <- intersect(c("Segment", "group", "slide_id"), colnames(meta))[1]
  list(expr = m, groups = if (is.na(col)) rep("All ROIs", ncol(m)) else as.character(meta[[col]]),
       group_label = if (is.na(col)) "ROIs" else col)
}

# Expression of the genes of one term in every ROI, by the compared groups.
gdsp_enrich_box_plot <- function(native, term = NULL, title = NULL) {
  d <- davis_enrich_df(native)
  if (!nrow(d)) return(davis_notice_plot("No enriched terms", "No term passed the selected cutoffs."))
  gsea <- davis_enrich_is_gsea(native)
  term <- as.character(term %||% "")[1]
  if (is.na(term)) term <- ""
  i <- if (nzchar(term)) match(term, d$ID) else NA_integer_
  if (is.na(i) && nzchar(term)) i <- match(term, d$Description)
  if (is.na(i)) i <- 1L
  genes <- davis_enrich_genes(d[i, , drop = FALSE], gsea)[[1]] %||% character()
  ex <- gdsp_enrich_expression()
  if (is.null(ex)) return(davis_notice_plot("No normalized data", "Run Normalization first."))
  genes <- intersect(unique(genes), rownames(ex$expr))
  # the same boxplot as the other SpatioProfiler apps: the mean expression of the
  # term's genes in every ROI, by the groups the Condition Comparison compared
  davis_term_boxplot(ex$expr, ex$groups, genes, term_label = title %||% d$Description[i],
                     group_label = ex$group_label, value_label = "Mean log2 normalized expression")
}

gdsp_enrich_draw <- function(key, result = NULL, style = NULL, n = NULL, term = NULL) {
  natives <- gdsp_enrich_natives(key)
  if (!length(natives)) {
    label <- GDSP_TAB_MAP$label[match(key, GDSP_TAB_MAP$tab)]
    return(davis_notice_plot("No enrichment result yet", paste("Run", label, "to display its figures.")))
  }
  result <- result %||% input[[paste0(key, "_viz_result")]]
  if (is.null(result) || !result %in% names(natives)) result <- names(natives)[1]
  style <- style %||% input[[paste0(key, "_viz_style")]] %||% "dot"
  n <- gdsp_clamp(n %||% input[[paste0(key, "_viz_n")]], 1, 50, 15)
  term <- term %||% input[[paste0(key, "_viz_term")]]
  native <- natives[[result]]
  title <- paste0(result, ": ", gdsp_enrich_style_label(key, style))
  if (identical(style, "box")) return(gdsp_enrich_box_plot(native, term))
  davis_enrich_plot(native, style = style, n = n, title = title,
                    fold_change = rv[[key]]$fold_change, term = term)
}

gdsp_enrich_entry <- function(key, result = NULL, style = NULL) {
  p <- gdsp_enrich_draw(key, result = result, style = style)
  style <- style %||% input[[paste0(key, "_viz_style")]] %||% "dot"
  wide <- style %in% c("emap", "cnet", "cnet_circular", "heat", "tree", "goplot", "upset", "box", "gsea_table")
  make_plot_entry(function() print(p), width = if (wide) 12 else 10, height = if (wide) 9 else 7)
}

# Names of the figures each enrichment page adds to the Bulk Downloads ZIP
gdsp_enrich_bulk_names <- function(key) {
  natives <- gdsp_enrich_natives(key)
  if (!length(natives)) return(character())
  unlist(lapply(names(natives), function(res) {
    styles <- gdsp_enrich_bulk_styles(key, natives[[res]])
    paste(res, "-", vapply(styles, function(st) gdsp_enrich_style_label(key, st), character(1)))
  }), use.names = FALSE)
}

gdsp_enrich_bulk_styles <- function(key, native) {
  all_styles <- gdsp_enrich_result_styles(key, native)
  if (isTRUE(shiny::isolate(input$bulk_all_styles))) return(unname(all_styles))
  st <- shiny::isolate(input[[paste0(key, "_viz_style")]]) %||% "dot"
  if (st %in% all_styles) st else "dot"
}

gdsp_enrich_bulk_plots <- function(key) {
  natives <- gdsp_enrich_natives(key)
  if (!length(natives)) return(list())
  out <- list()
  for (res in names(natives)) {
    for (st in gdsp_enrich_bulk_styles(key, natives[[res]])) {
      nm <- paste(res, "-", gdsp_enrich_style_label(key, st))
      out[[nm]] <- tryCatch(shiny::isolate(gdsp_enrich_entry(key, result = res, style = st)), error = function(e) NULL)
    }
  }
  out[!vapply(out, is.null, logical(1))]
}

invisible(lapply(names(GDSP_ENRICH_KIND), function(key) {
  # result choices follow the run
  observeEvent(rv[[key]], {
    choices <- names(gdsp_enrich_natives(key))
    shiny::updateSelectInput(session, paste0(key, "_viz_result"), choices = choices,
                             selected = first_or_current(isolate(input[[paste0(key, "_viz_result")]]), choices))
  }, ignoreNULL = FALSE)
  # style and term choices follow the selected result
  observeEvent(list(rv[[key]], input[[paste0(key, "_viz_result")]]), {
    natives <- gdsp_enrich_natives(key)
    res <- input[[paste0(key, "_viz_result")]]
    native <- if (length(natives)) natives[[if (!is.null(res) && res %in% names(natives)) res else 1L]] else NULL
    styles <- gdsp_enrich_result_styles(key, native)
    current <- isolate(input[[paste0(key, "_viz_style")]])
    shiny::updateSelectInput(session, paste0(key, "_viz_style"), choices = styles,
                             selected = if (!is.null(current) && current %in% styles) current else "dot")
    d <- if (!is.null(native)) davis_enrich_df(native) else data.frame()
    choices <- if (nrow(d)) utils::head(stats::setNames(as.character(d$ID), as.character(d$Description)), 200L) else character()
    shiny::updateSelectInput(session, paste0(key, "_viz_term"), choices = choices,
                             selected = first_or_current(isolate(input[[paste0(key, "_viz_term")]]), unname(choices)))
  }, ignoreNULL = FALSE)

  output[[paste0(key, "_plot")]] <- shiny::renderPlot({
    p <- gdsp_enrich_draw(key)
    print(p)
    invisible(NULL)
  })

  gdsp_wire_plot_download(
    key,
    get_entry = function() if (length(gdsp_enrich_natives(key))) gdsp_enrich_entry(key) else NULL,
    get_name = function() {
      paste(GDSP_TAB_MAP$label[match(key, GDSP_TAB_MAP$tab)], input[[paste0(key, "_viz_result")]] %||% "",
            gdsp_enrich_style_label(key, input[[paste0(key, "_viz_style")]] %||% "dot"))
    }
  )
  invisible(NULL)
}))
