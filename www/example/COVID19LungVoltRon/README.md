# VoltRon COVID-19 lung TMA (GeoMx Human WTA)

Built-in GeomxFlow example based on the GeoMx dataset used in the VoltRon ROI
analysis tutorial: <https://bioinformatics.mdc-berlin.de/VoltRon/roianalysis.html>
(study GSE190732).

- One GeoMx slide ("Lu 1A 1B 5 um. true exp") carrying eight lung tissue-microarray
  cores: 2 control, 3 acute COVID-19 and 3 prolonged COVID-19 cases.
- 87 named ROIs (airway/epithelium, vessel, small vessel, small filled vessel,
  vessel surrounding, immune and fibrotic regions), each a "Full ROI" segment.
- Human NGS Whole Transcriptome Atlas RNA v1.0 panel.

## Files

| File | Content |
| --- | --- |
| `COVID19Lung_DCC.zip` | 88 DCC files from `DCC-20230427.zip` (87 ROIs + the A01 no-template control well) |
| `COVID19Lung_Hs_R_NGS_WTA_v1.0.zip` | `Hs_R_NGS_WTA_v1.0.pkc` |
| `COVID19Lung_annotation.xlsx` | Sheet `Sheet1`: Sample_ID, Aoi, Roi, Panel, Slide_Name, Condition, ROI_Type, Core_ID, Case_ID, X, Y, nuclei, area |
| `Lu1A1B5umtrueexp.ome.tiff` | 5.9 GB OME-TIFF. Not stored in GitHub; downloaded on first use (see below) |

## Annotation notes

- `Core_ID` numbers the eight cores left to right, top to bottom on the slide
  (Core_01 top-centre ... Core_08 bottom-right). ROIs were assigned to cores from
  their X/Y scan coordinates.
- `Case_ID` follows the order in which the tutorial selected the sections
  ("prolonged case 4, acute case 3, control case 2, acute case 1, acute case 2,
  prolonged case 5, prolonged case 3, control case 1"), read left to right and
  top to bottom. The first two positions are visible in the tutorial's
  subsetting animation, and the fibrotic ROIs of Core_06 versus Core_01 reproduce
  the tutorial's case 5 versus case 4 fold changes (COL3A1, COL1A2, COL1A1, FN1,
  A2M, HBB). The case number within a condition for the remaining cores rests on
  that reading order.
- `Condition` is Control, Acute or Prolonged, taken from the case name.
- `X`, `Y`, `nuclei` and `area` come from the tutorial's `segmentSummary.csv`.

## Default settings in GeomxFlow

Phenodata sheet `Sheet1`; sample ID `Sample_ID`; protocol `Aoi`, `Roi`; experiment
`Panel`; slide `Slide_Name`; group `Condition`; segment `ROI_Type`; Sankey
`Condition`, `Core_ID`, `ROI_Type`. Differential analysis uses the mixed model on
Condition with `Case_ID` as the random effect. The ROI Analysis tab reproduces the
tutorial's comparisons (ROI maps per case, COL1A1/C1S on the map, PCA, ROI-type
markers against vessel, and fibrotic ROIs of prolonged case 5 versus case 4).

## OME-TIFF download

The image is too large for GitHub. When it is missing, GeomxFlow downloads it to
this folder from

1. `https://www.gudalab-rtools.net/GeomxFlow/example/COVID19LungVoltRon/Lu1A1B5umtrueexp.ome.tiff`
2. `https://bimsbstatic.mdc-berlin.de/landthaler/VoltRon/ROIanalysis/GeoMx/Lu1A1B5umtrueexp.ome.tiff` (fallback)

and checks its size and MD5 checksum before use.
