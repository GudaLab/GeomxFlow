# Bruker Spatial Organ Atlas mouse development E11

This exact-match example was derived from Bruker's public [Mouse Development
Spatial Organ Atlas](https://brukerspatialbiology.com/products/geomx-digital-spatial-profiler/spatial-organ-atlas/mouse-development/).
It contains the 52 AOIs from `mu_dev_E11_004`; the DCC files, annotation rows,
and on-demand OME-TIFF therefore describe the same slide.

Only application-ready files are stored in this folder. Run
`Rscript scripts/build_mouse_development_e11_example.R` from the project root
to rebuild the compact example and `manifest.tsv`; when local source files are
absent, the builder downloads and verifies Bruker's official workflow/count
archive in a temporary directory.

The image is intentionally not bundled. Selecting this example and starting
analysis downloads the official 1.8 GB image archive into this folder,
extracts only `mu_dev_E11_004.ome.tiff`, verifies it, and removes the temporary
archive. The retained image is 1,041,460,915 bytes.

- OME-TIFF MD5: `ec557b702bb3fe188137dd2c308cde3a`
- Official workflow/count archive: `https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_dev_E11_workflow_and_counts_files.tar.gz`
- Official image archive: `https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_dev_E11_image_files.tar.gz`
- Official checksum manifest: `https://external-soa-downloads-p-1.s3.us-west-2.amazonaws.com/mu_dev_md5sums.txt`
