# Public example datasets

Each application example has its own self-contained folder:

- `MouseDevelopmentE11` (default): 52-AOI Bruker Spatial Organ Atlas E11 slide
  004 example. Its matching OME-TIFF is downloaded from Bruker and cached in
  that folder when the example is selected and analysis starts. This is the
  default because it is the only example that exercises every module.
- `BrukerMouseBrain`: 93-AOI Bruker Spatial Organ Atlas mouse-brain example
  with its matching OME-TIFF.
- `GSE337812`: 38-AOI NCBI GEO mouse-striatum expression example. GEO does
  not distribute its matching OME-TIFF.
- `COVID19LungVoltRon`: 87-ROI human lung TMA example from the VoltRon ROI
  analysis tutorial (GSE190732; 2 control, 3 acute and 3 prolonged COVID-19
  cases). Its 5.9 GB OME-TIFF is not stored in GitHub; it is downloaded from the
  GeomxFlow server when the example is first used.

Each folder documents its source and contains the DCC, PKC, annotation, and
manifest files needed by the application. Large on-demand image downloads are
checksum- and size-verified before use.
