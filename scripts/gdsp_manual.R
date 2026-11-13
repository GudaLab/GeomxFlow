# =============================================================================
# scripts/gdsp_manual.R
#
# Manual page of GeomxFlow (same layout as ScMDAVis and the other SpatioProfiler apps,
# scripts/davis_common.R davis_man_*): for each menu page the menu screenshot
# (www/images/manual/<menu>.jpg), what the page does, every control with the
# value used in the reference run (GDSP_MANUAL_RUN, scripts/gdsp_manual_run.R,
# read from the run's Run Log), the outputs, example figures of the run
# (www/images/manual/results) and the time it took.
# For every page also its Input and its Output files (as named in the Bulk
# Downloads ZIP). Reference run: Bruker Spatial Organ Atlas mouse development
# E11 (52 AOIs and the OME-TIFF of slide mu_dev_E11_004), Results/GeomxFlow_results
# (4 November 2026).
# =============================================================================

gdsp_man_app_dir <- function() if (exists("APP_ROOT")) get("APP_ROOT") else getwd()

gdsp_man_value <- function(step, key) {
  v <- GDSP_MANUAL_RUN$values[[step]]
  if (is.null(v) || !key %in% names(v)) return("")
  htmltools::htmlEscape(as.character(v[[key]]))
}
# rows: list(c(control label in the app, key in the Run Log, description))
gdsp_man_rows <- function(step, rows) {
  davis_man_params(lapply(rows, function(r) c(r[[1]], r[[3]], if (nzchar(r[[2]])) gdsp_man_value(step, r[[2]]) else "")),
                   value_label = "Reference run")
}
gdsp_man_secs <- function(s) {
  s <- suppressWarnings(as.numeric(s))
  if (!length(s) || !is.finite(s)) return("not timed")
  if (s < 5) return("a few seconds")
  if (s < 60) return(sprintf("about %d s", as.integer(round(s / 5) * 5)))
  m <- s / 60
  if (m < 10) sprintf("about %.1f min", m) else sprintf("about %d min", as.integer(round(m)))
}
gdsp_man_time <- function(step, note = NULL) {
  t <- GDSP_MANUAL_RUN$times
  if (!step %in% names(t)) return(NULL)
  davis_man_time(paste0(gdsp_man_secs(t[[step]]), " in the reference run (52 AOIs, mouse whole transcriptome)",
                        if (!is.null(note)) paste0("; ", note), "."))
}
gdsp_man_shot <- function(file, caption = NULL) {
  path <- file.path(gdsp_man_app_dir(), "www", "images", "manual", file)
  if (!file.exists(path)) return(NULL)
  src <- paste("images", "manual", file, sep = "/")
  shiny::tags$figure(style = "display:inline-block; vertical-align:top; margin:6px 14px 14px 0; max-width:440px; width:100%",
    shiny::tags$a(href = src, target = "_blank",
      shiny::tags$img(src = src, loading = "lazy", alt = caption %davis_or% file,
                      style = "width:100%; border:1px solid #d6d9de; border-radius:6px; box-shadow:0 1px 4px rgba(0,0,0,.12)")),
    if (!is.null(caption)) shiny::tags$figcaption(style = "color:#666; font-size:12px; padding-top:4px", caption))
}
GDSP_MANUAL_RESULTS <- list(
  data = "Data_Upload_figures__001_Annotation_Sankey.jpg",
  qc = paste0("Quality_Control_figures__", c("001_QC_Trimmed", "002_QC_Stitched", "003_QC_Aligned", "004_QC_Saturated",
              "005_QC_AOI_Library_Size_vs_Detected_Features", "006_QC_AOI_Spearman_Correlation",
              "007_QC_NegGeoMean_Mm_R_NGS_WTA_v1_0"), ".jpg"),
  segment = paste0("Segment_Gene_Detection_figures__", c("001_Segment_Gene_Detection", "002_Gene_Filtering"), ".jpg"),
  norm = paste0("Normalization_figures__", c("001_Normalization_Q3_vs_Negative_Probes", "002_Normalization_Raw_Counts_Boxplot",
                "003_Normalization_Q3_Counts_Boxplot"), ".jpg"),
  cluster = paste0("Clustering_and_UMAP_figures__", c("001_Clustering_UMAP_Group_vs_Segment", "004_Clustering_t-SNE_Group_vs_Segment",
                   "007_Clustering_High_CV_Feature_Heatmap"), ".jpg"),
  de = paste0("Condition_Comparison_figures__", c("001_DE_Volcano_Gut_Epithelium_-_Mesenchyme", "002_DE_MA_Gut_Epithelium_-_Mesenchyme",
              "003_DE_Heatmap_Gut_Epithelium_-_Mesenchyme"), ".jpg"),
  goi = paste0("Gene_Plots_figures__", c("001_GOI_Violin_Plot", "002_GOI_Scatter_Plot"), ".jpg"),
  overlay = paste0("Spatial_Images_figures__", c("001_Overlay_mu_dev_E11_004_mu_dev_E11_004_ome_tiff_Segment",
                   "002_Overlay_mu_dev_E11_004_mu_dev_E11_004_ome_tiff_group",
                   "003_Overlay_mu_dev_E11_004_mu_dev_E11_004_ome_tiff_Segment_group"), ".jpg"),
  roi = paste0("Interactive_ROI_figures__", c("001_ROI_Analysis_QC_Metrics_per_ROI", "002_ROI_Analysis_Slide_Map_by_Group",
               "004_ROI_Analysis_PCA_by_Group", "007_ROI_Analysis_ROI-type_DE_Volcano"), ".jpg"),
  deconv = paste0("Cell_Type_Deconvolution_figures__", c("001_Deconvolution_-_Proportions_per_ROI",
                  "002_Deconvolution_-_Proportions_by_group", "003_Deconvolution_-_Mean_proportion_heatmap",
                  "004_Deconvolution_-_Main_cell_type_map"), ".jpg"),
  go = paste0("GO_Enrichment_figures__", c("001_Gene_Ontology_Barplot_ALL", "002_Gene_Ontology_Bubble_ALL",
              "004_Gene_Ontology_Gene-pathway_Network_ALL", "012_GO_ALL_-_UpSet_plot_of_shared_genes"), ".jpg"),
  gsea = paste0("GSEA_figures__", c("001_GSEA_H_GSEA_Plot", "002_GSEA_H_PlotGseaTable", "003_GSEA_H_Bar_Plot",
                "014_GSEA_MSigDB_H_-_GSEA_ridge_plot"), ".jpg"),
  pathway = paste0("Pathway_Analysis_figures__", c("001_Pathway_GSEA_Barplot_MSigDB_KEGG", "002_Pathway_GSEA_Bubble_MSigDB_KEGG",
                   "005_Pathway_ORA_Barplot_MSigDB_KEGG", "008_Pathway_ORA_Gene-pathway_Network_MSigDB_KEGG"), ".jpg"),
  activity = paste0("Pathway_and_TF_Activity_figures__", c("001_Activity_-_Mean_per_group_heatmap", "002_Activity_-_ROI_heatmap",
                    "003_Activity_-_Top_activities_by_group"), ".jpg")
)
gdsp_man_results <- function(step) {
  davis_man_results(GDSP_MANUAL_RESULTS[[step]], dir = "images/manual/results", run = "reference",
                    app_dir = gdsp_man_app_dir())
}

gdsp_man_sections <- function() {
  P <- davis_man_p; H <- davis_man_h; O <- davis_man_outputs
  list(
    davis_man_sec("Input and output formats", icon_name = "file-lines",
      davis_man_h("Input formats"),
      davis_man_params(list(
        c("DCC folder (.zip)", "All <b>.dcc</b> files of the run (one per AOI, from the GeoMx NGS pipeline) in one ZIP.", ""),
        c("PKC file (.pkc or .zip)", "Probe kit configuration of the panel (e.g. Mm_R_NGS_WTA_v1.0); the organism is detected from it.", ""),
        c("Annotation workbook (.xlsx / .xls)", "Lab worksheet exported from the GeoMx DSP: one row per AOI with the sample ID matching the DCC file names, slide, group, segment, ROI coordinates, area and nuclei.", ""),
        c("OME-TIFF slide images (optional)", "<b>.ome.tiff</b> of each scanned slide for Spatial Images; matched to the slides by file name (or chosen per slide).", ""),
        c("Cell profile matrix (optional)", "<b>CSV / TSV</b>, genes x cell types, for Cell Type Deconvolution (safeTME is built in).", ""))),
      davis_man_h("Output formats"),
      davis_man_params(list(
        c("Figures", "Every figure can be downloaded as PNG, <b>JPG</b>, TIFF, PDF, SVG, BMP, EPS or PS with its width, height and dpi; PDF / SVG / EPS / PS are vector formats.", ""),
        c("Tables", "Every table downloads as <b>CSV</b> (comma-separated, UTF-8, one header row).", ""),
        c("Bulk Downloads ZIP", "One folder per menu page with its figures and tables numbered in the order of the page (<code>001_...jpg</code>, <code>001_...csv</code>), in the chosen image format and dpi; at the root <code>RUN_REPORT.txt</code>, <code>EXPORT_LOG.txt</code> and <code>CONSOLE_LOG.txt</code>; <code>Run Log/run-log.csv</code> and <code>workflow-log.txt</code>; <code>Session Info/session-info.txt</code>. The file names in the sections below are those of the ZIP (NNN = running number).", "")))),

    davis_man_sec("GeoMx Analysis > Data Upload", collapsed = FALSE, icon_name = "upload",
      gdsp_man_shot("Setup_menu.jpg", "Data Upload menu"),
      P("Reads the GeoMx DSP data: the DCC files (zipped folder), the PKC probe file, the annotation workbook and, optionally, OME-TIFF slide images for the spatial overlay. Choose the annotation sheet and columns, then click Load data. The four built-in examples load with one click; their OME-TIFF images are downloaded and checked on first use."),
      davis_man_input("a GeoMx DSP run: the DCC files (zipped), the PKC probe file and the annotation workbook, or one of the four built-in examples; optionally OME-TIFF slide images for Spatial Images."),
      gdsp_man_rows("data", list(
        c("Input source", "input_source", "Upload files or load one of the four public examples."),
        c("Example dataset", "example_dataset", "Bruker mouse brain, NCBI GEO GSE337812, Bruker mouse development E11, VoltRon COVID-19 lung TMA."),
        c("DCC folder (.zip)", "dcc_zip", "All DCC files of the run in one ZIP."),
        c("PKC file (.pkc or .zip)", "pkc_file", "Probe kit configuration; the organism is detected from it."),
        c("Annotation workbook (.xlsx/.xls)", "annotation_file", "Sample annotation exported from the GeoMx DSP."),
        c("Phenodata sheet", "pheno_sheet", "Sheet of the workbook with one row per AOI."),
        c("Sample ID column (eg: sample_id)", "pheno_dcc_col", "Column matching the DCC file names."),
        c("Protocol data columns (eg: aoi, roi)", "protocol_cols", "AOI/ROI description columns."),
        c("Experiment data columns (eg: panel)", "experiment_cols", "Experiment-level columns."),
        c("Slide column (eg: slide_id or slide name)", "analysis_slide_col", "Slide of each AOI (used for QC, batch and random effects)."),
        c("Group column", "analysis_group_col", "Biological group (condition, patient, ...)."),
        c("Segment column", "analysis_segment_col", "Segment/compartment of each AOI."),
        c("Sankey columns", "sankey_cols", "2 to 4 columns drawn in the Sankey plot."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_Annotation_Sankey.jpg", "Figure", "Sankey plot of the chosen annotation columns."),
        c("001_Annotation_Preview.csv", "Table (CSV)", "The annotation workbook as read: one row per AOI."),
        c("002_Sankey_Counts.csv", "Table (CSV)", "AOIs per combination of the Sankey columns."),
        c("003_Import_Summary.csv", "Table (CSV)", "Metric / value: AOIs, features, organism and modules imported."),
        c("004_Imported_Metadata_Preview.csv, 005_Imported_Sample_Overview.csv", "Table (CSV)", "The imported AOI metadata, and AOIs per slide, group and segment."),
        c("006_Imported_Modules.csv", "Table (CSV)", "PKC modules of the run."))),
      gdsp_man_results("data"),
      gdsp_man_time("data", "includes reading the 52 DCC files; add the OME-TIFF download time on first use")),

    davis_man_sec("GeoMx Analysis > Quality Control", icon_name = "filter",
      gdsp_man_shot("QC_menu.jpg", "Quality Control menu"),
      P("Segment and probe QC with GeomxTools: AOIs failing the sequencing or area thresholds are flagged and, by default, removed."),
      davis_man_input("the imported AOIs and probes (raw read counts and the DCC sequencing metrics)."),
      gdsp_man_rows("qc", list(
        c("Samples used downstream", "sample_scope", "Only QC-passed AOIs (default) or all AOIs."),
        c("Minimum segment reads", "minSegmentReads", "AOIs with fewer raw reads fail."),
        c("% trimmed", "percentTrimmed", "Minimum % of reads passing adapter trimming."),
        c("% stitched", "percentStitched", "Minimum % of paired reads stitched."),
        c("% aligned", "percentAligned", "Minimum % of reads aligned to probes."),
        c("% saturation", "percentSaturation", "Minimum sequencing saturation."),
        c("Minimum negative count", "minNegativeCount", "Minimum geometric mean of the negative probes."),
        c("Maximum NTC count", "maxNTCCount", "Maximum reads in the no-template control."),
        c("Minimum nuclei", "minNuclei", "Minimum nuclei per AOI."),
        c("Minimum area", "minArea", "Minimum AOI area (um^2)."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001-004_QC_Trimmed / Stitched / Aligned / Saturated.jpg", "Figure", "Histograms of the sequencing metrics with the thresholds."),
        c("005_QC_AOI_Library_Size_vs_Detected_Features.jpg", "Figure", "Library size against detected features per AOI."),
        c("006_QC_AOI_Spearman_Correlation.jpg, 007_QC_NegGeoMean_&lt;PKC&gt;.jpg", "Figure", "Correlation of the AOIs and the negative-probe geometric means."),
        c("002_QC_Summary.csv, 003_QC_Flag_Summary.csv, 004_QC_Flags.csv", "Table (CSV)", "Pass / warning counts and the flags of every AOI."),
        c("005_QC_AOI_Metrics.csv", "Table (CSV)", "Per AOI: reads, trimmed, stitched, aligned, saturation, nuclei, area and negative counts."),
        c("008_Probe_QC_Summary.csv, 009_Probe_QC_Flags.csv, 010_Negative_GeoMean_Summary.csv", "Table (CSV)", "Probe QC and negative-probe summaries."),
        c("001_QC_Parameters_Used.csv, 006_QC_Diagnostic_Notes.csv, 007_QC_Dimension_Summary.csv, 011_QC_Final_Dimensions.csv", "Table (CSV)", "Settings, notes and the AOIs / features before and after QC."))),
      gdsp_man_results("qc"),
      gdsp_man_time("qc")),

    davis_man_sec("GeoMx Analysis > Segment Gene Detection", icon_name = "dna",
      gdsp_man_shot("segment_gene_detection_menu.jpg", "Segment Gene Detection menu"),
      P("Limit of quantification (LOQ) per AOI from the negative probes; genes detected in too few AOIs and AOIs with too few genes are removed."),
      davis_man_input("the QC-passed AOIs and probes, aggregated to genes."),
      gdsp_man_rows("segment", list(
        c("LOQ cutoff", "cutoff", "Number of geometric standard deviations above the negative geometric mean."),
        c("Minimum LOQ", "minLOQ", "Lower bound of the LOQ."),
        c("Genes of interest", "goi", "Genes kept whatever their detection rate."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_Segment_Gene_Detection.jpg", "Figure", "Genes detected above the LOQ in each segment."),
        c("002_Gene_Filtering.jpg", "Figure", "Genes kept at each detection-rate threshold."),
        c("002_Gene_Detection_Rate.csv", "Table (CSV)", "Per gene: AOIs above the LOQ and the detection rate."),
        c("001_Segment_Gene_Detection_Summary.csv, 003_Gene_Filtering_Summary.csv", "Table (CSV)", "Genes and AOIs kept."),
        c("004_Segment_Gene_Parameters_Used.csv, 005_Segment_GOI_Used.csv", "Table (CSV)", "Settings and the genes of interest kept regardless."))),
      gdsp_man_results("segment"),
      gdsp_man_time("segment")),

    davis_man_sec("GeoMx Analysis > Normalization", icon_name = "sliders",
      gdsp_man_shot("normalization_menu.jpg", "Normalization menu"),
      P("Q3 (upper quartile) or background normalization, with optional batch correction (RUV4 or ComBat) that keeps the biology columns."),
      davis_man_input("the filtered genes and AOIs (raw counts)."),
      gdsp_man_rows("norm", list(
        c("Annotation of interest", "ann_of_interest", "Column used to colour the QC plots of the normalization."),
        c("Normalization method", "norm_method", "quant (Q3, default) or neg (background)."),
        c("Desired quantile", "desired_quantile", "Quantile used by Q3 normalization (0.75)."),
        c("Source assay", "from_elt", "Assay normalized (exprs = raw counts)."),
        c("Batch correction", "batch_correction_method", "none, RUV4 or ComBat."),
        c("Batch column", "batch_col", "Batch variable (usually the slide)."),
        c("Columns to preserve", "preserve_cols", "Biology kept by the batch correction."),
        c("RUV4 unwanted factors (k)", "ruv4_k", "Number of unwanted factors."),
        c("Automatically selected stable control genes", "ruv4_ncg", "Control genes used by RUV4."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_Normalization_Q3_vs_Negative_Probes.jpg", "Figure", "Q3 of each AOI against its negative-probe level (separation = good signal)."),
        c("002_Normalization_Raw_Counts_Boxplot.jpg, 003_Normalization_Q3_Counts_Boxplot.jpg", "Figure", "Counts per AOI before and after normalization."),
        c("003_Q3_and_Negative_Probe_Statistics.csv", "Table (CSV)", "Per AOI: annotation, Q3 and negative-probe value."),
        c("001_Normalization_Parameters_Used.csv, 002_Normalization_Summary.csv, 004_Batch_Correction_Summary.csv", "Table (CSV)", "Settings and summaries of the normalization and batch correction."))),
      gdsp_man_results("norm"),
      gdsp_man_time("norm")),

    davis_man_sec("GeoMx Analysis > Clustering and UMAP", icon_name = "project-diagram",
      gdsp_man_shot("clustering_menu.jpg", "Clustering and UMAP menu"),
      P("UMAP and t-SNE of the AOIs and a heatmap of the most variable (high coefficient of variation) genes."),
      davis_man_input("the normalized (log) assay of the AOIs."),
      gdsp_man_rows("cluster", list(
        c("Log assay name", "log_elt", "Log-normalized assay used."),
        c("UMAP seed", "umap_seed", "Random seed (reproducible layout)."),
        c("Run t-SNE", "run_tsne", "Also compute t-SNE."),
        c("t-SNE perplexity (0 = auto)", "tsne_perplexity", "t-SNE perplexity."),
        c("High-CV quantile", "variable_quantile", "Genes above this CV quantile go into the heatmap."),
        c("Maximum PCA dimensions", "max_pcs", "PCs used for UMAP and t-SNE."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001-003_Clustering_UMAP_*.jpg, 004-006_Clustering_t-SNE_*.jpg", "Figure", "UMAP and t-SNE of the AOIs by group and segment."),
        c("007_Clustering_High_CV_Feature_Heatmap.jpg", "Figure", "Heatmap of the most variable genes."),
        c("002_Clustering_Embeddings.csv", "Table (CSV)", "Per AOI: slide, group, segment and the UMAP / t-SNE coordinates."),
        c("003_Clustering_AOI_Annotations.csv, 004_Clustering_PCA_Variance.csv, 001_Clustering_Parameters_Used.csv", "Table (CSV)", "AOI annotations, variance per PC and the settings."))),
      gdsp_man_results("cluster"),
      gdsp_man_time("cluster")),

    davis_man_sec("GeoMx Analysis > Condition Comparison", icon_name = "balance-scale",
      gdsp_man_shot("differential_analysis_menu.jpg", "Condition Comparison menu"),
      P("Differential expression between segments or groups with a linear mixed model (slide as random effect), as recommended for GeoMx data, or a fixed-effect model."),
      davis_man_input("the normalized data and the annotation columns (segment, group, slide)."),
      gdsp_man_rows("de", list(
        c("Comparison", "de_mode", "Within slide (mixed model, random slopes) or between slides."),
        c("Method", "de_method", "mixed (lmerTest) or fixed."),
        c("Compare", "compare_col", "Column whose levels are compared."),
        c("Random effect", "random_effect_col", "Usually the slide."),
        c("Significance", "significance_metric", "FDR or raw P value."),
        c("logFC cutoff", "lfc_cut", "Minimum |log2 fold change| for the volcano colours."),
        c("FDR cutoff", "fdr_cut", "Maximum FDR."),
        c("P value cutoff", "p_cut", "Maximum P value."),
        c("Top labels", "top_n_labels", "Genes labelled on the volcano plot."),
        c("Use cladogram in DE heatmap", "de_heatmap_cladogram", "Cluster the heatmap columns."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("NNN_DE_Volcano_&lt;comparison&gt;.jpg", "Figure", "log2 fold change (Estimate) against -log10 FDR (or P) for each comparison."),
        c("NNN_DE_MA_&lt;comparison&gt;.jpg, NNN_DE_Heatmap_&lt;comparison&gt;.jpg", "Figure", "MA plot and heatmap of the significant genes."),
        c("001_DE_Results.csv", "Table (CSV)", "Every comparison: Feature, Gene, Subset, Contrast, Estimate (log2 fold change), Pr(&gt;|t|) and FDR."),
        c("002_DE_Significant_Results.csv", "Table (CSV)", "The significant rows only."),
        c("NNN_DE_Results_&lt;comparison&gt;.csv, NNN_DE_Significant_Results_&lt;comparison&gt;.csv", "Table (CSV)", "The same per comparison."),
        c("003_DE_Parameters_Used.csv, 004_DE_Summary.csv", "Table (CSV)", "Settings; tested and significant genes per comparison."))),
      gdsp_man_results("de"),
      gdsp_man_time("de", "all segment comparisons of the E11 example")),

    davis_man_sec("GeoMx Analysis > Gene Plots", icon_name = "chart-bar",
      gdsp_man_shot("plotting_genes_of_interest_menu.jpg", "Gene Plots menu"),
      P("Violin and scatter plots of genes of interest across segments and groups."),
      davis_man_input("the normalized data and the genes of interest (the top DE genes are suggested)."),
      gdsp_man_rows("goi", list(
        c("Genes", "genes", "Genes to plot (the top DE genes are suggested)."),
        c("Violin: group by", "violin_group_col", "x-axis of the violin plot."),
        c("Violin: facet by", "violin_facet_col", "Panels of the violin plot."),
        c("Scatter: group by", "scatter_group_col", "Colour of the scatter plot."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_GOI_Violin_Plot.jpg, 002_GOI_Scatter_Plot.jpg", "Figure", "Expression of the genes by segment and group."),
        c("003_GOI_Expression_Long_Table.csv", "Table (CSV)", "One row per AOI and gene: annotation and normalized expression."),
        c("002_GOI_Genes_Used.csv, 004_Top_5_Significant_DE_Genes.csv, 001_GOI_Plot_Summary.csv", "Table (CSV)", "Genes found in the data, the suggested DE genes and a summary."))),
      gdsp_man_results("goi"),
      gdsp_man_time("goi")),

    davis_man_sec("Spatial Analysis > Spatial Images", icon_name = "image",
      gdsp_man_shot("spatial_overlay_menu.jpg", "Spatial Images menu"),
      P("Overlays the AOIs on the OME-TIFF slide image (SpatialOmicsOverlay), coloured by any annotation."),
      davis_man_input("the OME-TIFF image of each slide and the AOI annotations (ROI coordinates), matched by slide name."),
      gdsp_man_rows("overlay", list(
        c("High-resolution overlay rendering", "hi_res", "Slower, sharper image."),
        c("Preferred OME resolution level", "preferred_res", "Pyramid level read from the OME-TIFF (higher = smaller)."),
        c("Scale bar width", "scale_bar_width", "Relative width of the scale bar."),
        c("Label distance", "text_distance", "Distance of the labels."),
        c("Colour by", "color_by", "Annotation columns used to colour the AOIs."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("NNN_Overlay_&lt;slide&gt;_&lt;image&gt;_&lt;colour&gt;.jpg", "Figure", "The AOIs on the slide image, coloured by each chosen annotation."),
        c("001_Overlay_Summary.csv, 002_Overlay_Matched_AOIs.csv, 003_Overlay_Warnings.csv", "Table (CSV)", "Slides and images matched, the AOIs found on each image and any warnings."))),
      gdsp_man_results("overlay"),
      gdsp_man_time("overlay")),

    davis_man_sec("Spatial Analysis > Interactive ROI", icon_name = "vector-square",
      gdsp_man_shot("roi_analysis_voltron_menu.jpg", "Interactive ROI menu"),
      P("ROI-level analysis with VoltRon-style maps: QC per ROI, slide maps, PCA of the ROIs and ROI-type marker genes."),
      davis_man_input("the normalized data with the ROI coordinates (ROICoordinateX / Y), section and ROI-type columns."),
      gdsp_man_rows("roi", list(
        c("Tissue section / sample column", "section_col", "Section of each ROI."),
        c("ROI X column", "x_col", "ROI x coordinate."),
        c("ROI Y column", "y_col", "ROI y coordinate."),
        c("ROI label column", "label_col", "ROI name."),
        c("Reference ROI type for ROI-type markers", "type_base", "Baseline ROI type of the marker test."),
        c("Count-per-nucleus cut-off (shown on the QC plot)", "cpn_cutoff", "Line drawn on the QC plot."),
        c("|log2FC| cut-off", "lfc_cut", "Volcano threshold."),
        c("FDR cut-off", "fdr_cut", "Volcano threshold."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_ROI_Analysis_QC_Metrics_per_ROI.jpg", "Figure", "Counts per nucleus and QC of each ROI."),
        c("002_ROI_Analysis_Slide_Map_by_Group.jpg, 003_..._ROI_Types_per_Section.jpg", "Figure", "ROIs on the slide by group; ROI types per section."),
        c("004-006_ROI_Analysis_PCA_by_Group / ROI_Type / Section.jpg", "Figure", "PCA of the ROIs."),
        c("007_ROI_Analysis_ROI-type_DE_Volcano.jpg, 008_..._Heatmap.jpg", "Figure", "Marker genes of the ROI types against the reference type."),
        c("002_ROI_Analysis_QC_Metrics_per_ROI.csv, 003_ROI_Analysis_ROI_Coordinates.csv", "Table (CSV)", "Per ROI: section, type, group, counts, nuclei, area, saturation; and the coordinates."),
        c("004_ROI_Analysis_PCA_Scores.csv, 005_..._PCA_Variance_Explained.csv", "Table (CSV)", "PC scores per ROI and variance per PC."),
        c("006_ROI_Analysis_ROI-type_DE_Results.csv, 007_..._Significant.csv", "Table (CSV)", "Gene, comparison, logFC, AveExpr, t, P and adjusted P (limma)."),
        c("001_ROI_Analysis_Summary.csv, 008_ROI_Analysis_Notes.csv", "Table (CSV)", "Summary and notes."))),
      gdsp_man_results("roi"),
      gdsp_man_time("roi")),

    davis_man_sec("Spatial Analysis > Cell Type Deconvolution", icon_name = "chart-pie",
      gdsp_man_shot("Deconvolution_menu.jpg", "Cell Type Deconvolution menu"),
      P("Cell type proportions of each ROI with SpatialDecon and a cell profile matrix (safeTME by default, or your own .csv/.tsv)."),
      davis_man_input("the normalized and raw counts of the AOIs and a cell profile matrix (safeTME, or your genes x cell types .csv / .tsv)."),
      gdsp_man_rows("deconv", list(
        c("Method", "method", "SpatialDecon."),
        c("Reference", "reference", "safeTME or a custom profile matrix."),
        c("Organism", "organism", "Detected from the PKC."),
        c("Group ROIs by", "group_col", "Grouping of the proportion plots."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_Deconvolution_-_Proportions_per_ROI.jpg, 002_..._by_group.jpg", "Figure", "Cell type proportions of each ROI and per group."),
        c("003_Deconvolution_-_Mean_proportion_heatmap.jpg, 004_..._Main_cell_type_map.jpg", "Figure", "Mean proportions per group and the dominant cell type of each ROI on the slide."),
        c("002_Cell_Type_Proportions_per_ROI.csv, 003_Cell_Type_Abundance_per_ROI.csv", "Table (CSV)", "Per ROI (with segment, group, slide): one column per cell type, as proportion and as abundance."),
        c("004_Mean_Proportion_per_Group.csv, 001_Deconvolution_Summary.csv", "Table (CSV)", "Mean proportions per group; settings."))),
      gdsp_man_results("deconv"),
      gdsp_man_time("deconv")),

    davis_man_sec("Advanced Analysis > GO Enrichment", icon_name = "sitemap",
      gdsp_man_shot("go_menu.jpg", "GO Enrichment menu"),
      P("GO over-representation of the significant genes of a DE comparison (clusterProfiler), with bar, bubble, similarity network and gene-term network plots."),
      davis_man_input("a DE comparison of Condition Comparison with significant genes; gene symbols mapped to Entrez IDs (org.Mm.eg.db / org.Hs.eg.db)."),
      gdsp_man_rows("go", list(
        c("Significant DE comparison", "comparison_label", "Comparison whose genes are tested."),
        c("Ontology", "ontology", "BP, MF, CC or ALL."),
        c("P adjust method", "p_adjust_method", "BH by default."),
        c("GO p-value cutoff", "pvalue_cutoff", "Term p-value cut-off."),
        c("GO q-value cutoff", "qvalue_cutoff", "Term q-value cut-off."),
        c("Minimum panel genes per gene set", "min_gs_size", "Smallest GO term tested - the app now uses 3 by default (the reference run used 5)."),
        c("Maximum panel genes per gene set", "max_gs_size", "Largest GO term tested."),
        c("Show GO terms in bar and bubble plots", "show_terms", "Terms plotted."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_..._Barplot, 002_..._Bubble, 003_..._Emapplot, 004_..._Gene-pathway_Network.jpg", "Figure", "The main GO plots."),
        c("005-015_GO_&lt;ontology&gt;_-_&lt;style&gt;.jpg", "Figure", "Every Visualization style (dot, bar, lollipop, networks, heatmap, UpSet, tree, GO hierarchy, term-gene boxplot)."),
        c("002_Gene_Ontology_Results.csv", "Table (CSV)", "Per term: ONTOLOGY, ID, Description, GeneRatio, BgRatio, RichFactor, FoldEnrichment, z score, P, adjusted P, q value, geneID and Count."),
        c("003_Gene_Ontology_Gene_Mapping.csv", "Table (CSV)", "SYMBOL, ENTREZID and how each gene was mapped."),
        c("001_..._Parameters_Used.csv, 004_..._Summary.csv, 005_..._Summary_by_Ontology.csv", "Table (CSV)", "Settings and term counts."))),
      gdsp_man_results("go"),
      gdsp_man_time("go", "ontology ALL")),

    davis_man_sec("Advanced Analysis > GSEA", icon_name = "chart-line",
      gdsp_man_shot("gsea_menu.jpg", "GSEA menu"),
      P("Gene set enrichment of the ranked genes of a DE comparison against MSigDB collections (fgsea)."),
      davis_man_input("all genes of a DE comparison ranked by their statistic; MSigDB gene sets (msigdbr)."),
      gdsp_man_rows("gsea", list(
        c("DE comparison", "comparison_label", "Comparison whose ranking is used."),
        c("Collection", "category", "MSigDB collection (H = Hallmark)."),
        c("Score type", "score_type", "std, pos or neg."),
        c("Minimum panel genes per gene set", "min_gs_size", "Smallest set tested - 3 by default now (5 in the reference run)."),
        c("Maximum panel genes per gene set", "max_gs_size", "Largest set tested."),
        c("Number of permutations", "n_perm", "Permutations of the p-values."),
        c("Number of significant pathways to plot", "show_terms", "Sets plotted."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_GSEA_&lt;collection&gt;_GSEA_Plot.jpg, 002_..._PlotGseaTable.jpg, 003_..._Bar_Plot.jpg", "Figure", "Running scores, the GSEA table and NES bars."),
        c("004-016_GSEA_MSigDB_&lt;collection&gt;_-_&lt;style&gt;.jpg", "Figure", "Every Visualization style."),
        c("002_GSEA_Results.csv", "Table (CSV)", "Per gene set: ID, Description, setSize, enrichmentScore, NES, P, adjusted P, q value, rank, leading edge and core enrichment."),
        c("003_GSEA_Gene_Mapping.csv, 001_GSEA_Parameters_Used.csv, 004_GSEA_Summary.csv", "Table (CSV)", "Gene mapping, settings and summary."))),
      gdsp_man_results("gsea"),
      gdsp_man_time("gsea")),

    davis_man_sec("Advanced Analysis > Pathway Analysis", icon_name = "diagram-project",
      gdsp_man_shot("pathway_menu.jpg", "Pathway Analysis menu"),
      P("KEGG pathways (offline MSigDB gene sets) by GSEA and over-representation of a DE comparison."),
      davis_man_input("a DE comparison: its significant genes (ORA) and all genes ranked (GSEA); offline MSigDB KEGG gene sets."),
      gdsp_man_rows("pathway", list(
        c("Significant DE comparison", "comparison_label", "Comparison tested."),
        c("Show terms in bar and bubble plots", "show_terms", "Pathways plotted."),
        c("GSEA p-value cutoff", "gsea_pvalue_cutoff", "GSEA cut-off (1 = show all)."),
        c("ORA p-value cutoff", "ora_pvalue_cutoff", "ORA cut-off."),
        c("Minimum panel genes per gene set (GSEA and ORA)", "gsea_min_gs_size", "Smallest pathway tested - 3 by default now (5 in the reference run)."),
        c("Maximum panel genes per gene set (GSEA and ORA)", "gsea_max_gs_size", "Largest pathway tested."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001-008_Pathway_GSEA / ORA_&lt;style&gt;_MSigDB_KEGG.jpg", "Figure", "Bar, bubble, enrichment map and gene-pathway network for GSEA and ORA."),
        c("009-031_GSEA / ORA_MSigDB_KEGG_-_&lt;style&gt;.jpg", "Figure", "Every Visualization style."),
        c("006_Pathway_GSEA_Results_MSigDB_KEGG.csv, 007_Pathway_ORA_Results_MSigDB_KEGG.csv", "Table (CSV)", "GSEA and ORA results (columns as on the GSEA and GO pages)."),
        c("002_..._Significant_Genes_ORA_Input.csv, 003_..._Ranked_Genes_GSEA_Input.csv", "Table (CSV)", "The genes that entered each test."),
        c("004/005_..._Gene_Mapping.csv, 001_..._Parameters_Used.csv, 008_Pathway_Summary.csv", "Table (CSV)", "Gene mapping, settings and summary."))),
      gdsp_man_results("pathway"),
      gdsp_man_time("pathway")),

    davis_man_sec("Advanced Analysis > Pathway and TF Activity", icon_name = "bolt",
      gdsp_man_shot("Pathway_and_TF_activity_menu.jpg", "Pathway and TF Activity menu"),
      P("PROGENy pathway or CollecTRI transcription factor activity of every ROI with decoupleR."),
      davis_man_input("the normalized data of the ROIs; PROGENy pathway or CollecTRI TF networks for the organism (decoupleR)."),
      gdsp_man_rows("activity", list(
        c("Network", "network", "PROGENy or CollecTRI."),
        c("Group ROIs by", "group_col", "Grouping of the heatmaps."),
        c("Minimum target genes per activity", "minsize", "Activities with fewer measured targets are skipped."),
        c("Activities shown in the heatmaps", "max_features", "Most variable activities plotted."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("001_Activity_-_Mean_per_group_heatmap.jpg, 002_..._ROI_heatmap.jpg", "Figure", "Mean activity per group and the activity of every ROI."),
        c("003_Activity_-_Top_activities_by_group.jpg", "Figure", "Activities that differ most between the groups."),
        c("002_Activity_Scores_per_ROI.csv, 003_Mean_Activity_per_Group.csv, 001_Activity_Summary.csv", "Table (CSV)", "Score of every activity per ROI, mean per group and settings."))),
      gdsp_man_results("activity"),
      gdsp_man_time("activity")),

    davis_man_sec("Run Log and Bulk Downloads", icon_name = "file-zipper",
      gdsp_man_shot("run_log_menu.jpg", "Run Log"),
      gdsp_man_shot("table_image_bulk_download_menu.jpg", "Bulk Downloads"),
      P("The Run Log lists every step with its parameters and time; Bulk Downloads exports all completed figures and tables in one ZIP with one folder per menu (figures and tables together), as in the other SpatioProfiler apps."))
  )
}

gdsp_manual_ui <- function() {
  t <- GDSP_MANUAL_RUN$times
  lab <- c(data = "Data Upload", qc = "Quality Control", segment = "Segment Gene Detection", norm = "Normalization",
           cluster = "Clustering and UMAP", de = "Condition Comparison", goi = "Gene Plots", overlay = "Spatial Images",
           roi = "Interactive ROI", deconv = "Cell Type Deconvolution", go = "GO Enrichment", gsea = "GSEA",
           pathway = "Pathway Analysis", activity = "Pathway and TF Activity")
  keys <- intersect(names(lab), names(t))
  rows <- lapply(keys, function(k) c(lab[[k]], gdsp_man_secs(t[[k]]), ""))
  rows[[length(rows) + 1L]] <- c("<b>All steps</b>", paste0("<b>", gdsp_man_secs(sum(t[keys])), "</b>"), "")
  davis_man_page("GeomxFlow",
    intro = "GeoMx Digital Spatial Profiler data: import, QC, segment gene detection, normalization, clustering, differential expression, spatial overlays, ROI analysis, deconvolution and enrichment.",
    tabs = list("GeoMx DSP" = shiny::tagList(
      shiny::fluidRow(shinydashboard::box(width = 12, status = "info", solidHeader = TRUE, title = "Reference run",
        davis_man_p(shiny::HTML(paste("<b>Data:</b> Bruker Spatial Organ Atlas mouse development E11 - 52 AOIs, mouse whole",
          "transcriptome atlas (Mm_R_NGS_WTA v1.0), with the OME-TIFF of slide mu_dev_E11_004 (built-in example)."))),
        davis_man_p("Run on 4 November 2026 (export folder Results/GeomxFlow_results). The 'Reference run' values are the settings of this run, read from its Run Log; the figures are from its Bulk Downloads ZIP."),
        davis_man_p("Each page below lists its Input (what it works on), its controls with the reference value, and its Output files with their format and contents."),
        davis_man_tip("Run the pages in order: each page unlocks when the step it needs has finished (the one-click full workflow was removed). Times are from a desktop computer; they grow with the number of AOIs and DE comparisons."),
        shiny::tags$details(style = "margin-top:8px",
          shiny::tags$summary(style = "cursor:pointer; font-weight:600", "Approximate time of every step"),
          davis_man_runtime(rows, head = c("Step", "Reference run", ""))))),
      shiny::fluidRow(gdsp_man_sections()))))
}
