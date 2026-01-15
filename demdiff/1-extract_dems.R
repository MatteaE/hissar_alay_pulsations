# This script extracts DEMs for glaciers of interest from a repository of dated DEMs.
# It takes care of coregistration/mosaicking of split DEMs (e.g. glaciers spanning two consecutive SPOT 5 HRS tiles)
# It expects that:
# . All input DEMs are UTM42
# . All DEMs covering a same area on a same day have same origin and resolution
# Input:
# A GPKG with the outlines of interest. For each outline, the script will create one folder.
# A list of DEMs (GeoTiffs, named by date, already UTM42), or a list of folders where DEMs are to be found

# Algorithm:
# For each outline,
# select DEMs overlapping (in extent) with the outline
# from those, extract values using the outline-region-extent (glacier + collar) as mask
# select the DEMs which actually have stable-terrain data within that region
# Save DEM crops into folder for later DEMdiff, use names to distinguish several DEMs from same date
# List all unique dates of the DEMs, if any dates have more than one DEM then for each such date:
# select DEM with largest stable-terrain coverage, use as master
# coregister all others to it, using strict definition of stable terrain (if no strict stable terrain is there try looser definition (only RGI), if still nothing then give up that DEM (fill in discard_logi vector for each multi-DEM date).
# after coregistration, merge with simple average, finally remove temporary DEMs


# 1. Setup environment ----------------------------------------------------------------------------
wd <- "/path/to/working/directory"
setwd(wd)
library(magrittr)
library(terra)



# 2. Set paths and options ------------------------------------------------------------------------

dem_repos_p <- normalizePath(c("paths/to/dems/sorted/by/source/"))

outl_p <- normalizePath("/path/to/outlines/of/interest")

tmp_p <- "proc_tmp"

dem_output_p <- "/path/to/output"
dir.create(dem_output_p)
dem_output_p <- normalizePath(dem_output_p)


# Polygon mask of unstable terrain - RGI7.0 buffered by 200 m and COP30 (32642) slopes > 45°.
# We use it first to select which DEMs have stable-terrain data, then for coregistration.
rgibuf_slopes_p <- "/path/to/unstable/terrain"
stable_p        <- "/path/to/stable/terrain"


# For each outline, we define its region of interest (ROI)
# as a rectangular region with a collar (around the outline) of at least 2 km
# and 100 % of the outline extent on all sides (whichever is larger),
# but not more than 5 km. We use this ROI for pre-mosaicking coregistration
# and later for DEMdiffs.
outl_roi_collar_add_min  <- 2000
outl_roi_collar_mult     <- 1
outl_roi_collar_add_max  <- 5000


# We consider a DEM to be interesting for an outline
# only if it has at least 100 valid cells
# and at least 10 % of the data it would have if it had no gaps (whichever is larger).
# These threshold apply to both stable and glacier-of-interest:
# see code below (we need both things for coregistration and dh).
dem_min_samples_n    <- 100
dem_min_samples_frac <- 0.1



# 3. Load input data ------------------------------------------------------------------------------

# Find all DEMs.
dem_all_p <- character(0)

for (dem_repo_id in 1:length(dem_repos_p)) {
  dem_repo_cur_p <- dem_repos_p[dem_repo_id]
  lf_cur <- list.files(dem_repo_cur_p, pattern = "^[0-9]{4}-[0-9]{2}-[0-9]{2}.+\\.tif$")
  dem_all_p <- append(dem_all_p, file.path(dem_repo_cur_p, lf_cur))
}


# Load all DEMs.
dem_all_r_l   <- sapply(dem_all_p, rast)
dem_all_dates <- dem_all_p %>%
  basename %>%
  substr(1,10) %>%
  as.Date
dem_all_ext   <- sapply(dem_all_r_l, ext)
cat("Loaded", length(dem_all_r_l), "DEMs.\n")


# Load outlines of interest.
outl_v <- vect(outl_p)
outl_n <- nrow(outl_v)
cat("Loaded", outl_n, "outlines of interest.\n")


# Load unstable mask.
rgibuf_slopes_v <- vect(rgibuf_slopes_p)
stable_v        <- vect(stable_p)


# 4. Processing loop on the outlines --------------------------------------------------------------
outl_dems_n <- rep(NA_integer_, outl_n) # How many DEMs per outline?
for (outl_id in 1:outl_n) {
  
  outl_cur_v <- outl_v[outl_id]
  outl_cur_num <- substr(outl_cur_v$rgi_id, 19, 23)
  
  cat("\n---------------------------\nOutline", outl_id, "of", outl_n, "--", outl_cur_num, "\n---------------------------\n")
  
  outdir_cur_p   <- file.path(dem_output_p, outl_cur_num)
  dir.create(outdir_cur_p)
  
  # 4.1. Define outline region of interest (ROI) --------------------------------------------------
  outl_ext <- ext(outl_cur_v)
  outl_dx <- as.numeric(diff(outl_ext[1:2]))
  outl_dy <- as.numeric(diff(outl_ext[3:4]))
  outl_roi_collar_x <- min(max(outl_roi_collar_add_min, outl_dx * outl_roi_collar_mult), outl_roi_collar_add_max)
  outl_roi_collar_y <- min(max(outl_roi_collar_add_min, outl_dy * outl_roi_collar_mult), outl_roi_collar_add_max)
  
  outl_roi_ext <- outl_ext + c(outl_roi_collar_x, outl_roi_collar_x, outl_roi_collar_y, outl_roi_collar_y)
  
  stable_cur_v <- crop(stable_v, outl_roi_ext)
  
  # 4.2. Selection 1: find which DEMs have extent overlapping the outline ROI extent --------------
  dem_ext_intersect <- sapply(X = dem_all_ext,
                              FUN = terra::intersect,
                              outl_roi_ext) %>%
    sapply(length)
  
  
  ids_sel1 <- which(dem_ext_intersect == 1)
  ids_sel1_n <- length(ids_sel1)
  
  if (ids_sel1_n == 0) {
    stop("No DEMs at all found for current outline ROI! Please investigate.\n")
  }
  
  cat(". Found", ids_sel1_n, "DEM(s) with extent overlapping outline ROI\n")
  dem_sel1_r_l <- dem_all_r_l[ids_sel1]
  dem_sel1_fn  <- basename(names(dem_sel1_r_l))
  
  
  # 4.3. Selection 2: find which DEMs have data of interest ---------------------------------------
  # Two cases:
  # if a DEM is alone on the ROI in its date, we require data from both inside the outline and stable terrain
  # if there are multiple DEMs, we select only the ones which have stable terrain, but at least one must also have inside-outline data
  # Algorithm:
  # list dates of (sel1) DEMs
  # iterate on the dates, for each:
  # - extract stable terrain and in-outline data for all DEMs (also works in case there's just one).
  # - check that at least one has both in-outline and stable terrain data:
  # - if not then go to next date;
  # - if yes:
  # - if only one DEM, save crop to output folder
  # - if more than one DEM, select all DEMs which have stable terrain data (irrespective of in-outline),
  #   find out the one with largest stable terrain data, coregister all others to it (same unstable mask) and mosaic
  
  dates_sel1   <- dem_all_dates[ids_sel1]
  
  dates_sel1_u   <- unique(dates_sel1)
  dates_sel1_u_n <- length(dates_sel1_u)
  
  cat(". Found", dates_sel1_u_n, "unique date(s) across the DEMs...\n")
  
  for (date_id in 1:dates_sel1_u_n) {
    
    date_cur <- dates_sel1_u[date_id]
    
    cat(". . Date", paste0(date_id, ": ", format(date_cur, format = "%Y-%m-%d...\n")))
    
    # Indices (w.r.t. all DEMs found at sel1) from the current date.
    dems_date_cur_ids <- which(dates_sel1 == date_cur)
    
    # Create raster blueprint to evaluate completeness of DEMs of the current date.
    # We will use only DEMs with at least 100 samples (on both stable terrain and glacier of interest,
    # individually) and at least 10 % of the potential maximum data availability (on stable terrain,
    # on glacier of interest for at least one of the DEMs).
    outl_roi_blueprint_r <- rast(vals = NA_real_,
                                 extent = outl_roi_ext,
                                 crs = "EPSG:32642",
                                 resolution = xres(dem_sel1_r_l[[dems_date_cur_ids[1]]]))
    gl_samples_max_n     <- length(terra::extract(outl_roi_blueprint_r, outl_cur_v, raw = TRUE, ID = FALSE))
    stable_samples_max_n <- length(terra::extract(outl_roi_blueprint_r, stable_cur_v, raw = TRUE, ID = FALSE))
    
    dems_cur_n  <- length(dems_date_cur_ids)
    dems_cur_df <- data.frame(dem_id           = dems_date_cur_ids, # id relative to all the DEMs selected (for current outline) at sel1.
                              stable_samples_n = rep(NA_integer_, dems_cur_n),
                              gl_samples_n     = rep(NA_integer_, dems_cur_n))
    for (dem_id_id in 1:dems_cur_n) {
      stable_val <- terra::extract(dem_sel1_r_l[[dems_cur_df$dem_id[dem_id_id]]], stable_cur_v, raw = TRUE, cells = FALSE, ID = FALSE)
      gl_val     <- terra::extract(dem_sel1_r_l[[dems_cur_df$dem_id[dem_id_id]]], outl_cur_v, raw = TRUE, cells = FALSE, ID = FALSE)
      dems_cur_df$stable_samples_n[dem_id_id] <- length(which(!is.na(stable_val[,1])))
      dems_cur_df$gl_samples_n[dem_id_id]     <- length(which(!is.na(gl_val[,1])))
    }
    
    dems_with_both_n <- length(which((dems_cur_df$gl_samples_n >= dem_min_samples_n) &
                                       (dems_cur_df$gl_samples_n >= dem_min_samples_frac*gl_samples_max_n) &
                                       (dems_cur_df$stable_samples_n >= dem_min_samples_n) &
                                       (dems_cur_df$stable_samples_n >= dem_min_samples_frac*stable_samples_max_n)))
    
    
    # Did our filter discard any DEMs because stable terrain was less than 10 % of the maximum? Write them out.
    dems_discard_from_frac_ids <- which(dems_cur_df$stable_samples_n < dem_min_samples_frac*stable_samples_max_n)
    if (length(dems_discard_from_frac_ids) > 0) {
      message(". . . Discarding ", length(dems_discard_from_frac_ids), " DEMs because they have less than 10 % stable-terrain data (complete coverage would be ", stable_samples_max_n, " samples):\n",
              paste0(basename(names(dem_sel1_r_l)[dems_cur_df$dem_id[dems_discard_from_frac_ids]]),
                     " -- ",
                     dems_cur_df$stable_samples_n[dems_discard_from_frac_ids], collapse = "\n"),
              "\n")
    }
    
    
    if (dems_with_both_n == 0) {
      cat(". . . No DEM with both glacier and stable terrain on current date, moving on...\n")
      next # Move to next date!
    }
    
    out_p <- file.path(outdir_cur_p, format(date_cur, "%Y-%m-%d.tif"))
    
    # If file already exists, skip it.
    if (!file.exists(out_p)) {
      
      # Is there a single DEM we can use?
      # Then extract it and we are done!
      # We actually check the number of DEMs with stable terrain,
      # since we cannot use a DEM which has only glacier data.
      # So that counts as one (the DEM we want in that case is not necessarily the first).
      dems_with_stable_ids  <- which((dems_cur_df$stable_samples_n > dem_min_samples_n) &
                                       (dems_cur_df$stable_samples_n > dem_min_samples_frac*stable_samples_max_n))
      dems_with_stable_n <- length(dems_with_stable_ids)
      
      if (dems_with_stable_n == 1) {
        cat(". . . Found exactly one useful DEM on current date, cropping as is...\n")
        dem_crop_r <- dem_sel1_r_l[[dems_cur_df$dem_id[dems_with_stable_ids]]] %>%
          crop(outl_roi_ext) %>%
          extend(outl_roi_ext)
        writeRaster(dem_crop_r, out_p, overwrite = TRUE)
        
        # More than one useful DEM in the current date, need to locally coregister and mosaic!
      } else {
        
        cat(". . . Found", dems_with_stable_n, "useful DEMs on current date, preparing to mosaic...\n")
        
        dir.create(tmp_p)
        
        dems_with_stable_df          <- dems_cur_df[dems_with_stable_ids,]
        dems_with_stable_df$fn       <- dem_sel1_fn[dems_cur_df$dem_id[dems_with_stable_ids]]
        dem_stable_largest_id        <- which.max(dems_with_stable_df$stable_samples_n)
        
        crop_stable_largest_p <- file.path(tmp_p, dems_with_stable_df$fn[dem_stable_largest_id])
        
        # Mask with RGIbuf200 + slopes.
        # We will add to it the 4·NMAD mask, for more
        # accurate coregistration of the mosaic parts.
        unstable_crop_v <- crop(rgibuf_slopes_v, outl_roi_ext)
        
        # Write crops of all DEMs (including reference for coreg).
        crop_stable_largest_r <- dem_sel1_r_l[[dems_with_stable_df$dem_id[dem_stable_largest_id]]] %>%
          crop(outl_roi_ext) %>%
          extend(outl_roi_ext)
        # Loop on DEMs to be cropped
        for (d_id in 1:dems_with_stable_n) {
          crop_cur_p  <- file.path(tmp_p, dems_with_stable_df$fn[d_id])
          crop_cur_r  <- dem_sel1_r_l[[dems_with_stable_df$dem_id[d_id]]] %>%
            crop(outl_roi_ext) %>%
            extend(outl_roi_ext) %>%
            writeRaster(crop_cur_p)
          
          # For all TBA DEMs, also compute and write their unstable mask for
          # coreg to the one with largest stable-terrain data,
          # simply with mask_ prefix and .gpkg suffix.
          if (d_id != dem_stable_largest_id) {
            dh_pre_r <- crop_stable_largest_r - crop_cur_r
            dh_pre_val  <- values(dh_pre_r, raw = TRUE, ID = FALSE)
            dh_pre_med  <- median(dh_pre_val, na.rm = TRUE)
            dh_pre_nmad <- mad(dh_pre_val, na.rm = TRUE)
            dh_pre_outliers_r <- abs(dh_pre_r - dh_pre_med) > 4*dh_pre_nmad
            dh_pre_outliers_r <- dh_pre_outliers_r / dh_pre_outliers_r # From TRUE/FALSE to 1/NA
            dh_pre_outliers_v <- as.polygons(dh_pre_outliers_r)
            unstable_cur_v <- rbind(unstable_crop_v, dh_pre_outliers_v)
            unstable_cur_p <- file.path(tmp_p, paste0("mask_", dems_with_stable_df$fn[d_id], ".gpkg"))
            writeVector(unstable_cur_v, unstable_cur_p)
          }
          
        } # End loop on DEMs to be cropped
        
        # Call coregistration of all DEMs to the reference.
        # Unstable mask: RGIbuf200 + COP30slopes45 + 4·NMAD.
        tba_all_p <- normalizePath(file.path(tmp_p, dems_with_stable_df$fn[-dem_stable_largest_id]))
        tbalist_p <- file.path(tmp_p, "tbalist.txt")
        writeLines(tba_all_p, tbalist_p)
        cat(". . . Running co-registration...\n")
        cmd <- "./venv/bin/python" # This one has xdem
        args <- c("./coreg_local_multi.py", crop_stable_largest_p, tbalist_p)
        system2(cmd, args)
        
        
        to_mosaic_p <- file.path(tmp_p, dems_with_stable_df$fn)
        to_mosaic_r <- rast(to_mosaic_p)
        mosaic_r <- mean(to_mosaic_r, na.rm = TRUE)
        writeRaster(mosaic_r, out_p, overwrite = TRUE)
        
        unlink(tmp_p, recursive = TRUE)
        
      } # End more than one useful DEM in the current date, need to locally coregister and mosaic!
      
      # End do current processing only if output file does not exist already
    } else { cat("Exists, skipping...\n") }
    
  } # End loop on unique DEM dates for the ROI of the current outline
  
} # End loop on the outlines
