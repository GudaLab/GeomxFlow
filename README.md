# GeomxFlow

GeomxFlow is a browser-based R Shiny application for GeoMx Digital Spatial Profiler (DSP) data. It reads the DCC, PKC and annotation files written by the GeoMx instrument and takes the regions of interest through segment and probe QC, gene detection, normalization, clustering, differential expression, spatial images and enrichment analyses, without writing code. It is designed for biologists who do not have programming experience.

GeomxFlow is one of the six [SpatioProfiler](https://github.com/GudaLab/SpatioProfiler) applications ([XeniumFlow](https://www.gudalab-rtools.net/XeniumFlow), [MerscopeFlow](https://www.gudalab-rtools.net/MerscopeFlow), [CosmxFlow](https://www.gudalab-rtools.net/CosmxFlow), [GeomxFlow](https://www.gudalab-rtools.net/GeomxFlow), [TetonFlow](https://www.gudalab-rtools.net/TetonFlow), [VisiumFlow](https://www.gudalab-rtools.net/VisiumFlow)).

![GeomxFlow workflow](docs/GeomxFlow_workflow.jpg)

## Features

1. **GeoMx Analysis**
    - **Data Upload**: DCC files, PKC file and annotation workbook; Sankey plot of the annotation
    - **Quality Control**: segment QC (reads, trimming, stitching, alignment, saturation, no-template control, nuclei, area) and probe QC
    - **Segment Gene Detection**: limit of quantification and gene detection rate
    - **Normalization**: third quartile (Q3) or negative probe, with optional RUV4 batch correction (standR)
    - **Clustering and UMAP**: PCA, UMAP and t-SNE of the segments; heatmap of high-CV genes
    - **Condition Comparison**: linear mixed model (slide as random effect) or pairwise tests; volcano and MA plots
    - **Gene Plots**: violin and scatter plots of chosen genes
2. **Spatial Analysis**
    - **Spatial Images**: AOIs drawn on the OME-TIFF slide image, coloured by any annotation
    - **Interactive ROI**: ROI QC, ROI maps, PCA and ROI-type markers
    - **Cell Type Deconvolution**: SpatialDecon or non-negative least squares with the safeTME matrix
3. **Advanced Analysis**
    - **GO Enrichment**: biological process, molecular function and cellular component, with bar, bubble and network plots
    - **GSEA**: fgsea with MSigDB collections (Hallmark, C1 to C9)
    - **Pathway Analysis**: KEGG over-representation and GSEA with clusterProfiler
    - **Pathway and TF Activity**: PROGENy and CollecTRI activity of each ROI
4. **Outputs**
    - Every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS, and every table as CSV.
    - **Bulk Downloads**: one ZIP with a folder for each menu, the run report, the console log and the session information; the analysis object and per-cell data.
    - **Run Log**: every step with its parameters, start time and duration, a live console and Cancel running analysis.
    - **Manual** and **Session Info** pages.

## Use GeomxFlow online

GeomxFlow is available at https://www.gudalab-rtools.net/GeomxFlow

This website is free and open to all users and there is no login requirement.

## Launch GeomxFlow locally

### Prerequisites

- R (>= 4.5; tested with R 4.6)
- Bioconductor (>= 3.22)
- Shiny (>= 1.11)
- RStudio (optional)

Optional:

- Java (a JDK matching your R build, for example Temurin JDK 17 or 21 from [adoptium.net](https://adoptium.net)), only for reading OME-TIFF images. Run `Rscript scripts/check_java.R` to check it.

### Installation

Missing R packages are installed automatically the first time the app starts.

## Start the app

#### Option 1: Run directly from GitHub

Run the following code in RStudio or R:

```r
install.packages('shiny')
shiny::runGitHub('GeomxFlow', 'GudaLab')
```

#### Option 2: Download the source code from GitHub and run

Download the code (Code > Download ZIP, or `git clone https://github.com/GudaLab/GeomxFlow.git`), then run:

```r
library(shiny)
runApp('/path/to/GeomxFlow', launch.browser = TRUE)
```

Replace `/path/to/GeomxFlow` with the folder that holds `global.R`, `ui.R` and `server.R`.

## Usage

Open **GeoMx Analysis > Data Upload**, upload your files or choose a built-in example, and follow the pages in the sidebar. Each page unlocks when the step it needs has finished. A detailed manual, with the result and run time of a reference run for every page, is under the **Manual** tab of the app (https://www.gudalab-rtools.net/GeomxFlow).

## Input data

| Input | Contents |
| --- | --- |
| DCC files (.zip) | one DCC file per AOI |
| PKC file (.pkc or .zip) | probe assay metadata |
| Annotation workbook (.xlsx) | sample ID, slide, group, segment and any other annotation of each AOI |
| OME-TIFF image(s), optional | the slide images, for Spatial Images |

## Example datasets

- **Mouse embryo, day 11 (default)**: [Bruker Spatial Organ Atlas](https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-development/), 52 AOIs with the OME-TIFF image
- **Mouse brain**: [Bruker Spatial Organ Atlas](https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-brain/), 93 AOIs with the OME-TIFF image
- **Mouse striatum**: GEO [GSE337812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337812), 38 AOIs
- **COVID-19 lung tissue microarray**: GSE190732 from the [VoltRon ROI analysis tutorial](https://bioinformatics.mdc-berlin.de/VoltRon/roianalysis.html), 87 AOIs of 8 cases with the OME-TIFF image

The DCC, PKC and annotation files of the examples are in `www/example/`. The large OME-TIFF images are not stored in this repository. The first time an example is used, GeomxFlow shows a progress message while it downloads the image from https://www.gudalab-rtools.net/GeomxFlow/example/, checks it and keeps it in `www/example/<example>/`. Later runs use the stored copy.

## Tested platforms

Windows 10 and 11, and Linux.

## Citation

A paper describing GeomxFlow and the SpatioProfiler suite is in preparation. Until it is published, please cite this repository:

Jagadesan S, Guda C. GeomxFlow (2026). https://github.com/GudaLab/GeomxFlow

## Developers

Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of [Gudalab-Rtools](https://www.gudalab-rtools.net).

Questions and bug reports: please open an issue in this repository.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
