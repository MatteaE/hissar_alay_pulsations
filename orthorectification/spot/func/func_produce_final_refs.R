# This function produces the final reference orthoimage and DEM,
# using the refined crop.

func_produce_final_refs <- function(paths,
                                    param,
                                    scene_info)  {
  
  param$ext_fine_padding <- 2000
  
  ref_ortho_r      <- rast(paths$ref_ortho_p)
  ref_ext_crop     <- scene_info$raw_ext_refined + param$ext_fine_padding
  
  cat(". Cropping and resampling reference (refined extent)...\n")
  
  ref_ortho_crop_r <- crop(ref_ortho_r, ref_ext_crop)
  if (scene_info$gsd == 5) {
    ref_ortho_crop_res_r <- disagg(ref_ortho_crop_r, fact = 2, method = "bilinear")
  } else if (scene_info$gsd == 20) {
    ref_ortho_crop_res_r <- aggregate(ref_ortho_crop_r, fact = 2, fun = "mean")
  } else if (scene_info$gsd == 10) {
    ref_ortho_crop_res_r <- ref_ortho_crop_r
  } else {
    stop("GSD is ", scene_info$gsd, " -- something has gone wrong.")
  }
  
  # Optional: equalize histogram of finely cropped reference, to use
  # histeq images in ipfind and ipmatch. It improves the results only in
  # some cases (others become much worse), we end up not using it.
  # cat(". Equalizing histogram of finely cropped reference...\n")
  # paths$ref_ortho_fine_histeq_p <- file.path(paths$scene_procdir, "ref_ortho_histeq.tif")
  
  paths$ref_ortho_fine_p <- file.path(paths$scene_procdir, "ref_ortho.tif")
  writeRaster(ref_ortho_crop_res_r, paths$ref_ortho_fine_p, overwrite = TRUE)
  
  # cmd  <- "gdalenhance"
  # args <- c("-of", "GTiff",
  #           "-ot", "Byte",
  #           "-equalize",
  #           paths$ref_ortho_fine_p,
  #           paths$ref_ortho_fine_histeq_p)
  # system2(cmd, args, stdout = FALSE)
  
  
  # Write reference DEM crop.
  cat(". Writing reference DEM crop...\n")
  ref_dem_r            <- rast(paths$ref_dem_p)
  ref_dem_crop_r       <- crop(ref_dem_r, ref_ext_crop)
  paths$ref_dem_crop_p <- file.path(paths$scene_procdir, "ref_dem.tif")
  writeRaster(ref_dem_crop_r, paths$ref_dem_crop_p, overwrite = TRUE)
  
  
  return(paths)
  
}
