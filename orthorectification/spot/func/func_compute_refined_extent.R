# This function computes a refined extent for the raw scene, using image_align.
# Then we can use the refined extent to tightly crop the reference ortho and DEM, for faster and more accurate processing.

# Georeference of the raw SPOT image can be very wrong (tens of km for the older scenes).
# Here we improve it by running a translation-only image_align on the (UTM-reprojected) raw image.
# We use a rather generous crop of the reference, to accommodate very wrong initial georeferences.
# UTM reprojection is helpful for better alignment.

func_compute_refined_extent <- function(paths,
                                        param,
                                        scene_info) {
  
  
  
  # paths$raw_orig_p is the untouched IMAGERY.TIF path
  # paths$ref_ortho_p is the untouched Sentinel-2 mosaic path
  cat(". Projecting SPOT to UTM...\n")
  paths$raw_utm_p        <- file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_utm.TIF")
  gdalwarp(paths$raw_orig_p,
           paths$raw_utm_p,
           s_srs = "EPSG:4326",
           t_srs = "EPSG:32642",
           srcnodata = 0,
           tr = c(scene_info$gsd, scene_info$gsd),
           r = "bilinear",
           of = "GTiff",
           overwrite = TRUE)
  
  raw_ext_32642 <- paths$raw_utm_p %>%
    rast %>%
    ext
  
  
  # We observed that the maximum georeference error of the
  # raw SPOT scene is 50 km for SPOT 1 to 4, 10 km for SPOT 5 PAN.
  if (scene_info$gsd > 5) {
    param$ext_coarse_padding <- 50000
  } else {
    param$ext_coarse_padding <- 10000
  }
  
  ref_ortho_r      <- rast(paths$ref_ortho_p)
  ref_ext_crop     <- raw_ext_32642 + param$ext_coarse_padding
  
  cat(". Cropping and resampling reference (coarse extent)...\n")
  
  ref_ortho_crop_r <- crop(ref_ortho_r, ref_ext_crop)
  
  if (scene_info$gsd == 5) {
    ref_ortho_crop_res_r <- disagg(ref_ortho_crop_r, fact = 2, method = "bilinear")
  } else if (scene_info$gsd == 20) {
    ref_ortho_crop_res_r <- aggregate(ref_ortho_crop_r, fact = 2, fun = "mean")
  } else if (scene_info$gsd == 10) {
    ref_ortho_crop_res_r <- ref_ortho_crop_r
  } else {
    stop(". GSD is ", scene_info$gsd, " -- something has gone wrong.")
  }
  
  
  paths$ref_ortho_coarse_p <- file.path(paths$scene_procdir, "ref_ortho.tif")
  writeRaster(ref_ortho_crop_res_r, paths$ref_ortho_coarse_p, overwrite = TRUE)
  
  # Optional: apply histogram equalization to both reference and candidate, to improve point matching.
  # It helps on some images but not others.
  # We do it via GDAL.
  # cat(". Equalizing histogram of cropped reference...\n")
  # r <- system2("gdalenhance",
  #              c("-of", "GTiff",
  #                "-ot", "Byte",
  #                "-equalize",
  #                paths$ref_ortho_coarse_p,
  #                paths$ref_ortho_coarse_p),
  #              stdout = FALSE)
  
  
  # cat(". Equalizing histogram of candidate...\n")
  # # This step for some reason will remove the METADATA.DIM file.
  # # So we make a renamed copy of it and keep it for later use.
  # paths$metadata_p     <- file.path(paths$scene_in_work_dir, "SCENE01", "METADATA.DIM")
  # paths$metadata_bkp_p <- file.path(paths$scene_in_work_dir, "SCENE01", "METADATA.DIM.bkp")
  # file.copy(paths$metadata_p, paths$metadata_bkp_p)
  # paths$raw_utm_histeq_p <- file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_utm_histeq.TIF")
  # r <- system2("gdalenhance",
  #              c("-of", "GTiff",
  #                "-ot", "Byte",
  #                "-equalize",
  #                paths$raw_utm_p,
  #                paths$raw_utm_histeq_p),
  #              stdout = FALSE)
  
  
  paths$raw_aligned_p <- file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_align.TIF")
  cmd <- "image_align"
  args <- c("--threads", param$threads_n,
            "--ip-per-image", format(100000, scientific = FALSE), # We allow relatively denser points for lower-resolution images, which might struggle with the alignment.
            "--inlier-threshold", 20,
            "--num-ransac-iterations", format(param$ransac_iterations_n, scientific = FALSE),
            "--alignment-transform", "translation",
            paths$ref_ortho_coarse_p, paths$raw_utm_p,
            "-o", paths$raw_aligned_p)
  system2(cmd, args, stdout = param$stdout)
  
  
  # What if image_align fails? This should never happen in general,
  # since it reduces the RANSAC inliers automatically until something fits
  # and a translation transform is really easy to fit,
  # but here that case is still handled.
  if (file.exists(paths$raw_aligned_p)) {
    
    
    # Get extent of the aligned image.
    raw_aligned_r <- paths$raw_aligned_p %>%
      rast %>%
      trim
    
    scene_info$raw_ext_refined <- raw_aligned_r %>%
      ext
    
    # Compute scene footprint, used to plot a polygon over the ref image.
    scene_info$raw_footprint_v <- (raw_aligned_r / raw_aligned_r) %>%
      as.polygons %>%
      convHull
    
  } else {
    
    cat("FATAL: image_align produced no result. I have to skip the current scene...\n")
    param$skip_to_next_logi <- TRUE
    
  }
  
  return(list(paths      = paths,
              param      = param,
              scene_info = scene_info))
  
}
