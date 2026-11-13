# Bruker Spatial Organ Atlas mouse brain

This is the public [GeoMx Spatial Organ Atlas mouse-brain
dataset](https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-brain/):
Mouse Whole Transcriptome Atlas DCC/PKC data, 93 AOIs, a lab worksheet, and the
corresponding GeoMx OME-TIFF with embedded spatial metadata.

The application defaults the Sankey network to `slide name`, `roi`, and
`segment` for this example.

If `mu_brain_004.ome.tiff` is absent, GeomxFlow downloads Bruker's official
`mu_brain_image_files.tar.gz` archive, extracts only the matching image,
verifies it, and caches it in this folder. The archive is approximately 13 GB;
the retained image is 4,086,179,340 bytes.

- OME-TIFF MD5: `a9ac5161c1ebad41bce38e711a868bf2`
- Official archive: `https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_brain_image_files.tar.gz`
