# This script processes the SPOT HRS DEMs (after coregistration to NASADEM)
# to remove extreme outliers. These outliers can later mess up coregistration
# of the glacier-wise extracts.

setwd("/path/to/processing/dir")

library(terra)


tgt_p <- "/path/to/input/dems/"
out_p <- "/path/to/output/dems/"

dir.create(out_p)

ref_p <- "/path/to/reference/dem"

lf <- list.files(tgt_p, pattern = "\\.tif$")

ref_r <- rast(ref_p)

lp <- file.path(tgt_p, lf)

for (i in 1:length(lp)) {
  
  cat(i, "/", length(lp), "\n")
  
  cur_r  <- rast(lp[i])
  dh1_r <- cur_r - crop(ref_r, cur_r)
  dh2_r <- classify(dh1_r, rbind(
    c(-Inf,-100,NA),
    c(100,Inf,NA)
  ))
  
  # This applies the dh2_r gaps to cur_r.
  filt_r <- cur_r * (dh2_r / dh2_r)
  
  fn_out <- gsub("\\.tif$", "_filter.tif", lf[i])
  writeRaster(filt_r, file.path(out_p, fn_out), overwrite = TRUE)  
  
}
