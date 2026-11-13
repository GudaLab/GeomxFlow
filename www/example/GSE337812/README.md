# GSE337812 public GeoMx example

This folder contains a compact, application-ready copy of the public mouse
GeoMx WTA dataset [GSE337812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337812),
“Spatial transcriptomics reveals D2-associated synaptic transcriptional
attenuation in the chronically stressed dorsal striatum.”

The study contains 38 paired D1- and D2-enriched dorsal-striatum AOIs from 19
male mice: 10 non-stressed controls and 9 chronic-restraint-stress animals.

Files:

- `GSE337812_DCC.zip`: the 38 public DCC files from `GSE337812_RAW.tar`,
  decompressed and repackaged without modifying their content.
- `GSE337812_Mm_R_NGS_WTA_v1.0.pkc`: the matching public mouse WTA PKC,
  decompressed from the GEO supplementary file.
- `GSE337812_annotation.xlsx`: a `phenodata` sheet derived from the GEO series
  matrix and DCC identifiers. It preserves GSM accessions, treatment, segment,
  mouse pairing, titles, and source descriptions.
- `manifest.tsv`: file sizes and MD5 checksums for the application-ready files.

The original files are available from the
[GEO supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE337nnn/GSE337812/suppl/).
The workbook is a convenience derivative created for GeomxFlow; consult the
GEO record and original submitters’ metadata before reusing or publishing the
data. This example does not include an OME-TIFF, so the Spatial Overlay step is
skipped while all expression-analysis steps remain available.

To rebuild these files from downloaded GEO sources:

```bash
Rscript scripts/build_gse337812_example.R DOWNLOAD_DIR www/example/GSE337812
```
