# This script computes dh maps from a glacier-wise dataset of DEMs.
# It expects that:
# . All input DEMs are UTM42 (and same geoid, otherwise dh is meaningless even with coregistration)
# It supports that:
# . Input DEMs for a same glacier can have different origin and resolution
# . Input DEMs for a same glacier can have (before coreg) no common stable terrain (in which case the DEMdiff is skipped)
# . Input DEMs for a same glacier can have (after coreg) no common glacier terrain (in which case the DEMdiff is skipped)
# It produces:
# . dh map plots (all DEM combinations)

# DEMdiff workflow: for each outline,
# . generate blueprint raster (from 30 m NASADEM, i.e. coreg reference of SPOT)
# . preprocess DEMs if needed (resample to blueprint; check that we are NOT resampling SPOT, we shouldn't)
# . for each pair of preprocessed DEMs (all combinations), do a reduced version of the an-demdiff workflow:
# . . check presence of common stable terrain (at least 100 cells or so), if not skip
# . . coregister latter to earlier (strict definition of stable terrain if there is enough, otherwise just RGI?)
# . . compute dh
# . . check presence of common glacier terrain, if not skip
# . . run 3 SD hypsometric filter within glacier outline
# . . plot filtered dh map with glacier outline and plot title (period of the dh).

# After first run is done:
# Manually inspect some dh maps, depending on what we find consider running Hugonnet DEM uncertainty workflow to assess significance of patterns
# Consider implementing bias inspection/correction (even though this is less relevant at 30 m resolution)


# 1. Setup environment ----------------------------------------------------------------------------
wd <- "/path/to/working/directory"
setwd(wd)
library(ggplot2)
library(magrittr)
library(terra)
library(tidyterra)
source("2a-func_filter_hypso.R")
source("2b-func_plot_demdiff.R")


# 2. Set paths and options ------------------------------------------------------------------------
dem_repo_p <- normalizePath("/path/to/extracted/DEMs")

outl_p <- normalizePath("/path/to/outlines")


# Directory with temporary files.
tmp_p <- "proc_tmp"
if (dir.exists(tmp_p)) {
  unlink(tmp_p, recursive = TRUE)
}


# Output paths.
outputbase_p    <- normalizePath("/path/to/output")
dir.create(outputbase_p)


# Reference data
# Polygon mask of unstable terrain - RGI7.0 buffered by 200 m and COP30 (32642) slopes > 45°.
# We use it for coregistration.
unstable_p <- "/path/to/unstable/terrain"
stable_p   <- "path/to/stable/terrain"

# DEM used to generate raster blueprints (and optionally later as reference for estimation of biases and uncertainties).
dem_ref_p <- "/path/to/reference/DEM"



# For each outline, we define its region of interest (ROI)
# as a rectangular region with a collar (around the outline) of at least 2 km
# and 100 % of the outline extent on all sides (whichever is larger),
# but not more than 5 km.
# We use the ROI for coregistration and dh calculation.
# All DEMs are already cropped to the ROI, but they might have
# different resolution or origin - we use these parameters
# to compute a single ROI for each outline, to which we resample
# the DEMs to do dh calculations.
outl_roi_collar_add_min  <- 2000
outl_roi_collar_mult     <- 1
outl_roi_collar_add_max  <- 5000


# We process a pair only if both DEMs of a pair (pre-coreg) share
# at least dem_min_samples_coreg_n stable-terrain samples,
# and also at least dem_min_samples_coreg_frac*blueprint_stable_n.
# Otherwise coreg would be hard to do.
dem_min_samples_coreg_n    <- 100
dem_min_samples_coreg_frac <- 0.1

# We process a pair only if the dh (post-coreg) has at least
# dem_min_samples_gl_frac not-NA dh cell fraction within the outline.
# Otherwise it is not very useful.
dem_min_samples_gl_frac <- 0.5



# 3. Load input data ------------------------------------------------------------------------------
# Load outlines of interest.
outl_v <- vect(outl_p)
outl_n <- nrow(outl_v)
outl_demname <- substr(outl_v$rgi_id, 19, 23) # Extract what we expect to be the name of the outline (lowest RGI id, five digits).
cat("Loaded", outl_n, "outlines of interest.\n")

# List outline-wise folders within DEM folder.
dems_lf <- list.files(dem_repo_p)

# match_ids <- match(outl_demname, dems_lf)
# which(is.na(match_ids)) # Checked that all entries correspond. Great!


# Load reference DEM and unstable mask.
dem_ref_r  <- rast(dem_ref_p)
unstable_v <- vect(unstable_p)
stable_v   <- vect(stable_p)

for (outl_id in 1:outl_n) {
  
  cat("Processing", outl_id, "/", outl_n, "--", outl_demname[outl_id], "\n")
  
  dir.create(tmp_p)
  
  outl_cur_v <- outl_v[outl_id,]
  
  # 3.1. Find DEMs --------------------------------------------------------------------------
  outl_dems_dir_p <- file.path(dem_repo_p, outl_demname[outl_id])
  outl_dems_lf    <- list.files(outl_dems_dir_p)
  outl_dems_p     <- file.path(outl_dems_dir_p, outl_dems_lf)
  
  outl_dems_n     <- length(outl_dems_p)
  
  if (outl_dems_n < 2) {
    
    message(". WARNING: found fewer than two DEMs! No dh calculation is possible. Moving to next outline...\n")
    next
    
  }
  
  
  # 3.2. Prepare reference data -------------------------------------------------------------------
  # We define the blueprint raster (for resampling) and the corresponding (un-)stable mask.
  # To the cropped unstable mask that we produce here, we will later add for each dh all cells
  # outside 4·NMAD of the pre-coreg median dh, otherwise they mess up the coregistration.
  outl_ext <- ext(outl_cur_v)
  outl_dx <- as.numeric(diff(outl_ext[1:2]))
  outl_dy <- as.numeric(diff(outl_ext[3:4]))
  outl_roi_collar_x <- min(max(outl_roi_collar_add_min, outl_dx * outl_roi_collar_mult), outl_roi_collar_add_max)
  outl_roi_collar_y <- min(max(outl_roi_collar_add_min, outl_dy * outl_roi_collar_mult), outl_roi_collar_add_max)
  
  outl_roi_ext <- outl_ext + c(outl_roi_collar_x, outl_roi_collar_x, outl_roi_collar_y, outl_roi_collar_y)
  
  blueprint_r <- crop(dem_ref_r, outl_roi_ext)
  unstable_crop_v  <- crop(unstable_v, ext(blueprint_r))
  stable_cur_v    <- crop(stable_v, ext(blueprint_r))
  
  blueprint_stable_n <- length(terra::extract(blueprint_r, stable_cur_v, raw = F, ID = F)[,1])
  
  
  # 3.3. Resample DEMs if needed ------------------------------------------------------------------
  for (outl_dem_id in 1:outl_dems_n) {
    
    dem_cur_r <- rast(outl_dems_p[outl_dem_id])
    
    if (compareGeom(dem_cur_r, blueprint_r, stopOnError = FALSE)) {
      cat(". DEM", outl_dem_id, "already matches blueprint grid.\n")
      invisible(file.copy(outl_dems_p[outl_dem_id], tmp_p))
    } else {
      cat(". DEM", outl_dem_id, "is resampled to blueprint grid.\n")
      dem_cur_r <- resample(dem_cur_r, blueprint_r, method = "bilinear")
      writeRaster(dem_cur_r, file.path(tmp_p, outl_dems_lf[outl_dem_id]))
    }
  } # End loop on DEMs of current outline, to resample them if needed.
  
  
  
  # 3.4. Loops on the DEM pairs -------------------------------------------------------------------
  cat(". Processing loop on the DEM pairs...\n")
  for (outl_dem_id1 in 1:(outl_dems_n-1)) {
    cat(". . id1 =", outl_dem_id1, "\n")
    
    for (outl_dem_id2 in (outl_dem_id1+1):outl_dems_n) {
      cat(". . . id2 =", outl_dem_id2, "\n")
      
      # 3.4.0 Prepare paths, create output directory if it doesn't exist already ------------------
      dh_tif_outdir_p <- file.path(outputbase_p, outl_demname[outl_id], "dh_tifs")
      if (!dir.exists(dh_tif_outdir_p)) {
        dir.create(dh_tif_outdir_p, recursive = TRUE)
      }
      
      dem1_p <- file.path(tmp_p, outl_dems_lf[outl_dem_id1])
      dem2_p <- file.path(tmp_p, outl_dems_lf[outl_dem_id2])
      
      title1 <- dem1_p %>% basename %>% substr(1,10)
      title2 <- dem2_p %>% basename %>% substr(1,10)
      dh_final_out_p <- file.path(dh_tif_outdir_p, paste0(title1, "_to_", title2, ".tif"))
      
      # Does that demdiff exist already? If so, skip.
      if (!file.exists(dh_final_out_p)) {
        
        # 3.4.1. Load DEMs --------------------------------------------------------------------------
        dem1_r <- rast(dem1_p)
        dem2_r <- rast(dem2_p)
        
        
        # 3.4.2. Check if coregistration is possible ------------------------------------------------
        dh_pre_r          <- dem2_r - dem1_r
        dh_pre_stable_val <- terra::extract(dh_pre_r, stable_cur_v, raw = TRUE, ID = FALSE)
        stable_n          <- length(which(!is.na(dh_pre_stable_val[,1])))
        
        cat(". . . Stable-terrain dh samples before coregistration:", stable_n, "\n")
        
        stable_min_n <- round(max(dem_min_samples_coreg_n, dem_min_samples_coreg_frac*blueprint_stable_n))
        if (stable_n < stable_min_n) {
          message(". . . WARNING: this is not enough for coregistration (wanted: ", stable_min_n, "), giving up current pair...\n")
          next
        }
        
        
        # 3.4.3. Create ad-hoc unstable mask including 4·NMAD dh ------------------------------------
        dh_pre_val  <- values(dh_pre_r, raw = TRUE, ID = FALSE)
        dh_pre_med  <- median(dh_pre_val, na.rm = TRUE)
        dh_pre_nmad <- mad(dh_pre_val, na.rm = TRUE)
        dh_pre_outliers_r <- abs(dh_pre_r - dh_pre_med) > 4*dh_pre_nmad
        dh_pre_outliers_r <- dh_pre_outliers_r / dh_pre_outliers_r # From TRUE/FALSE to 1/NA
        dh_pre_outliers_v <- as.polygons(dh_pre_outliers_r)
        unstable_cur_v <- rbind(unstable_crop_v, dh_pre_outliers_v)
        unstable_cur_p <- file.path(tmp_p, "unstable_cur.gpkg")
        writeVector(unstable_cur_v, unstable_cur_p, overwrite = TRUE)
        
        # 3.4.4. Run coregistration -----------------------------------------------------------------
        cat(". . . Running coregistration...\n")
        dem2_coreg_p <- file.path(tmp_p,  gsub("\\.tif$", "_coreg.tif", outl_dems_lf[outl_dem_id2]))
        cmd <- "./venv/bin/python" # This one has xdem
        args <- c("./coreg_local.py", dem1_p, dem2_p, unstable_cur_p, dem2_coreg_p)
        system2(cmd, args)
        
        if (!file.exists(dem2_coreg_p)) {
          message(". . . WARNING: coregistration output is missing. Please investigate!\n")
          next
        }
        
        
        # 3.4.5. Compute dh map, check that it has glacier data ------------------------------------
        dem2_coreg_r <- rast(dem2_coreg_p)
        dh_coreg_r <- dem2_coreg_r - dem1_r
        
        dh_gl_val <- terra::extract(dh_coreg_r, outl_cur_v, raw = TRUE, ID = FALSE)
        gl_n      <- length(which(!is.na(dh_gl_val[,1])))
        
        cat(". . . Glacier dh samples after coregistration:", gl_n, "\n")
        gl_area <- expanse(outl_cur_v, unit = "m")
        dem_min_samples_gl_n_rel <- dem_min_samples_gl_frac * gl_area / (xres(blueprint_r) * yres(blueprint_r))
        if (gl_n < dem_min_samples_gl_n_rel) {
          message(". . . WARNING: this is not enough to have a meaningful dh map, giving up current pair...\n")
          next
        }
        
        
        # 3.4.6. Run hypsometric SD filtering on the dh map -------------------------------------------
        dh_filter_r <- func_filter_hypso(dh_coreg_r,
                                         outl_cur_v,
                                         blueprint_r)
        
        
        # 3.4.7. Plot dh map --------------------------------------------------------------------------
        title_str <- paste0(title1, " to ", title2)
        colorscale_lim <- ceiling(max(abs(quantile(dh_gl_val, c(0.05, 0.95), na.rm = T))) / 5) * 5
        dh_plot <- func_plot_demdiff(dh_filter_r,
                                     outl_cur_v,
                                     title_str,
                                     colorscale_lim)
        ggsave(file.path(outputbase_p, outl_demname[outl_id], "dh_plots", paste0(title1, "_to_", title2, ".png")),
               dh_plot,
               width = 8,
               height = 6,
               create.dir = TRUE)
        
        
        # 3.4.8. Save dh map as GeoTiff ---------------------------------------------------------------
        writeRaster(dh_filter_r,
                    dh_final_out_p,
                    overwrite = TRUE)
        
        
        # End process only if output dh geotiff does not exist already.
      } else {
        cat("Exists, skipping...\n")
      }
      
    } # End loop on second DEM of each pair.
  } # End loop on first DEM of each pair.
  
  
  unlink(tmp_p, recursive = TRUE)
  
}

