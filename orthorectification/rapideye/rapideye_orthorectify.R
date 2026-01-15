# This script orthorectifies all RapidEye Basic Scenes downloaded from Planet,
# using the RPC information and the Copernicus DEM.
# It includes a call to image_align, to finely co-register the orthorectified scene to a reference orthoimage (Sentinel-2 mosaic).
# Both Copernicus DEM and reference orthoimage are cropped on the fly, for faster processing.

# Setup environment -------------------------------------------------------------------------------
env_path <- Sys.getenv("PATH")


setwd("/path/to/processing/directory")
Sys.setenv("PATH" = paste0(env_path, ":/path/to/ames/stereo/pipeline/"))
threads_n <- 24
source("func_apply_transform.R")
library(gdalUtilities)
library(magrittr)
library(sf)
library(terra)
library(tools)



# Define paths ------------------------------------------------------------------------------------
target_basedir_p <- normalizePath("/path/to/raw/scenes")

dem_p            <- normalizePath("/path/to/dem")
ref_p            <- normalizePath("/path/to/reference/orthoimage")

out_basedir_p    <- normalizePath("/path/to/output/directory")
dir.create(out_basedir_p)



# Set options -------------------------------------------------------------------------------------
proj4_str        <- "+proj=utm +zone=42 north +units=m +datum=WGS84"
out_gsd          <- 5
align_type       <- "translation"
gdal_optim       <- list("COMPRESS=LZW",
                         "TILED=YES")



# Processing starts here --------------------------------------------------------------------------
target_prefixes  <- target_basedir_p %>%
  list.files(pattern = "\\.tif$") %>%
  gsub("_band2\\.tif", "", .)

targets_n        <- length(target_prefixes)

for (f_id in 1:targets_n) {
  
  cat("\n\n\nProcessing", f_id, "out of", targets_n, "\n")
  
  target_prefix    <- target_prefixes[f_id]
  
  # Compute and process derived paths ---------------------------------------------------------------
  target_im_p      <- file.path(target_basedir_p, paste0(target_prefix, "_band2.tif"))
  target_rpc_p     <- file.path(target_basedir_p, paste0(target_prefix, "_rpc.xml"))
  
  
  
  # Prepare reference DEM ---------------------------------------------------------------------------
  target_r         <- rast(target_im_p)
  dem_r            <- rast(dem_p)
  
  
  # Get a sensible extent to crop the (EPSG:4326) DEM, for orthorectification.
  # We take the raw extent of the RapidEye scene and expand it by 0.5 degrees on all sides.
  crop_ext_4326 <- target_r %>%
    ext %>%
    `+`(0.5)
  
  
  # Crop reference DEM
  cat("Cropping DEM...\n")
  dem_crop_r       <- crop(dem_r, crop_ext_4326)
  dem_tmp_p        <- "./dem_crop.tif"
  writeRaster(dem_crop_r, dem_tmp_p)
  
  
  
  # Orthorectify ------------------------------------------------------------------------------------
  cat("Orthorectifying...\n")
  out_ortho_v1_p   <- file.path(out_basedir_p, "ortho_v1.tif")
  cmd              <- "mapproject"
  args             <- c("-t", "rpc",
                        "--threads", threads_n,
                        "--t_srs", shQuote(proj4_str),
                        "--mpp", out_gsd,
                        dem_tmp_p,
                        target_im_p,
                        target_rpc_p,
                        out_ortho_v1_p)
  system2(cmd, args)
  
  
  
  # Prepare images for alignment --------------------------------------------------------------------
  # We opt to upscale Sentinel-2 to the 5 m of RapidEye, the opposite also works but
  # by working at 5 m there is a transform that we can apply to the original image.
  # We also do histogram equalization, to account for any potential lighting problems.
  
  
  # Get a sensible extent to crop the reference orthoimage, for alignment.
  # We take the raw extent of the mapprojected RapidEye scene and expand it by 1 km on all sides.
  cat("Cropping reference ortho...\n")
  crop_ext_32642 <- out_ortho_v1_p %>%
    rast %>%
    ext %>%
    as.list %>%
    unlist %>%
    `/`(10) %>%
    round %>%
    `*`(10) %>%
    ext %>%
    `+`(1e3)
  
  ref_r            <- rast(ref_p)
  ref_crop_r       <- crop(ref_r, crop_ext_32642)
  
  
  cat("Upsampling and histogram equalization of reference...\n")
  ref_tmp_p        <- "./ref_ortho_crop.tif"
  ref_histeq       <- ref_crop_r %>% 
    disagg(fact = 2, method = "bilinear") %>%
    stretch(histeq = TRUE) %>%
    writeRaster(ref_tmp_p)
  
  cat("Histogram equalization of candidate...\n")
  out_ortho_v2_p   <- file.path(out_basedir_p, "ortho_v2.tif")
  out_histeq       <- out_ortho_v1_p %>%
    rast %>%
    stretch(histeq = TRUE) %>%
    writeRaster(out_ortho_v2_p)
  
  
  # Align to reference orthoimage -------------------------------------------------------------------
  cat("Aligning...\n")
  # First we compute the alignment transform, then we apply it to the extent (so that we avoid resampling).
  out_ortho_v2_p   <- file.path(out_basedir_p, "ortho_v2.tif")
  out_prefix       <- "run/run"
  cmd              <- "image_align"
  args             <- c(normalizePath(ref_tmp_p),
                        out_ortho_v2_p,
                        "-o", out_ortho_v2_p,
                        "--threads", threads_n,
                        "--ip-per-image", "100000",          # A few more points than default, for robustness
                        "--num-ransac-iterations", "10000",  # A few more RANSAC iterations than default, for robustness
                        "--ecef-transform-type", align_type,
                        "--dem1", dem_tmp_p,
                        "--dem2", dem_tmp_p,
                        "--output-prefix", out_prefix)
  system2(cmd, args)
  
  
  
  # Apply transform to extent.
  transf_mat_p     <- paste0(out_prefix, "-ecef-transform.txt")
  out_ortho_v3_p   <- file.path(out_basedir_p, "ortho_v3.tif")
  func_apply_transform(out_ortho_v1_p, # We apply it to the original orthorectified scene (v1), not the already-transformed (via resampling) v2.
                       transf_mat_p,
                       dem_p,
                       out_ortho_v3_p)
  
  
  
  # Optimize output ---------------------------------------------------------------------------------
  cat("Optimizing output...\n")
  out_ortho_v4_p   <- target_prefix %>%
    substr(1,10) %>%
    paste0(".tif") %>%
    file.path(out_basedir_p, .)
  
  
  if (file.exists(out_ortho_v4_p)) {
    out_ortho_v4_p <- out_ortho_v4_p %>%
      file_path_sans_ext %>%
      paste0("b.tif")
  }
  
  # From gdalUtilities
  gdal_translate(src_dataset = out_ortho_v3_p,
                 dst_dataset = out_ortho_v4_p,
                 a_nodata = 0,
                 ot = "UInt16",
                 co = gdal_optim)
  
  
  # From sf
  gdal_addo(out_ortho_v4_p,
            overviews = c(4, 16),
            method = "average",
            config_options = c("COMPRESS_OVERVIEW" = "LZW",
                               "INTERLEAVE_OVERVIEW" = "PIXEL"))
  
  
  
  # Cleanup intermediate processing files -----------------------------------------------------------
  file.remove(out_ortho_v1_p,
              out_ortho_v2_p,
              out_ortho_v3_p,
              dem_tmp_p,
              ref_tmp_p)
  unlink(dirname(out_prefix), recursive = TRUE)
  
  
  cat("All done!\n")
  
}
