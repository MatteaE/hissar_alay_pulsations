# This code extracts crops of orthoimages over the glaciers of interest.
# We use prefix ref_ for the reference orthoimage (used for image_align)
# prefix cand_ for each scene.


# Algorithm:
# Load footprints vector, glaciers vector, reference ortho, and RData with matching list
# For each scene in the footprints vector
#   Prepare an in-memory resampled crop of the reference ortho, for faster processing
#   For each RGI outline covered by the scene
#     Extract from the scene the region of the RGI outline (use extend(crop()))
#     Possibly align image to a master, so that all images are finely coregistered. There is code to do that with cosi-corr and with image_align
#     Export to PNG at 5 m per pixel (plot with RGI outline)
#     Run two rounds of (10x10 tiles) CLAHE, save to final folder

# Setup environment -------------------------------------------------------------------------------
library(EBImage) # clahe
library(gdalUtilities)
library(ggplot2)
library(terra)
library(tidyterra)
library(tools)
env_ld_path <- Sys.getenv("LD_LIBRARY_PATH")
Sys.setenv("LD_LIBRARY_PATH" = paste0(env_ld_path, ":/path/to/geocosicorr3d/lib"))
wd <- "/path/to/working/directory"
setwd(wd)


# Set options -------------------------------------------------------------------------------------
paths <- list(procdir_p = "/path/to/processing/directory",
              out_p     = "/path/to/output/path")
param <- list(threads_n           = ifelse(Sys.info()["nodename"] == "GEOSPC048632", 32, 6),
              ransac_iterations_n = 1e5,
              clahe_reg_n         = 10,
              
              # Used to add a sensible margin around each glacier - we want to simply do +ext_add, but
              # if the result is smaller than *ext_mult_min then we do that instead; and
              # if the result is larger than *ext_mult_max then we do that instead.
              ext_add             = 1000,
              ext_mult_min        = 1.4,
              ext_mult_max        = 4.0,
              out_res             = 5,   # Output resolution is always this, so that all images have the same number of pixels and are aligned for quick comparison
              verbose             = FALSE)
if (param$verbose) {
  param$stdout <- ""
}



# Load data ---------------------------------------------------------------------------------------
footprints_v <- vect("/path/to/scenes/footprints.gpkg")
glaciers_v   <- vect("/path/to/glacier/outlines/to/extract.gpkg")
# @@ Load reference and RGI for image align -------------------------------------------------------
ref_mosaic_r <- rast("/path/to/reference/orthoimage")
rgi_v        <- vect("/path/to/all/glaciers.gpkg")

load("scenes_glaciers_intersections_l.RData")

scenes_n <- nrow(footprints_v)

# Processing loop on scenes -----------------------------------------------------------------------
# for (scene_id in 69:scenes_n) {
for (scene_id in 1:scenes_n) {
  

    
    cat("Scene", scene_id, "of", scenes_n, "--", basename(footprints_v$path[scene_id]), "\n")
    
    cand_r <- rast(footprints_v$path[scene_id])
    
    # @@ Prepare reference for image align ----------------------------------------------------------
    ref_r <- ref_mosaic_r %>%
      crop(ext(cand_r) + 100) %>%
      resample(cand_r, method = "bilinear")
    
    rgi_cur_ids <- scenes_glaciers_intersections_l[[scene_id]]
    rgi_cur_n   <- length(rgi_cur_ids)
    
    
    # . Processing loop on glaciers -----------------------------------------------------------------
    for (rgi_cur_id_id in 1:rgi_cur_n) {
      
      
      unlink(paths$procdir_p, recursive = TRUE)
      dir.create(paths$procdir_p)
      
      rgi_cur_id  <- rgi_cur_ids[rgi_cur_id_id]
      

        
        rgi_cur_v   <- glaciers_v[glaciers_v$rgi_id == rgi_cur_id]
        
        # This expression takes care of glaciers which have multiple ";"-separated RGI ids
        # (i.e., aggregations of multiple RGI entities).
        # It selects the lowest RGI id, that we use as folder name for the ortho extracts.
        # That is, we refer to each of those "composite" glaciers by the lowest RGI id
        # among those which compose them, even when it is not the largest component.
        rgi_cur_onlyfirst_id <- rgi_cur_id %>%
          strsplit(split = ";", fixed = TRUE) %>%
          unlist %>%
          sort %>%
          `[`(1)
        
        cat("Glacier", rgi_cur_id_id, "of", rgi_cur_n, "--", rgi_cur_onlyfirst_id, "\n")
        
        out_dir_cur_p <- file.path(paths$out_p, rgi_cur_onlyfirst_id)
        dir.create(out_dir_cur_p, recursive = TRUE)
        
        final_p <- file.path(out_dir_cur_p, paste0(footprints_v$date[scene_id], ".png"))
        
        if (!file.exists(final_p)) {
          
          ext_v <- ext(rgi_cur_v)
          extract_ext <- terra::intersect(ext_v * param$ext_mult_max,
                                          terra::union(ext_v + param$ext_add,
                                                       ext_v * param$ext_mult_min))
          
          # We will save final image with this extent. The 0.99 ensures that even not-aligned grids fully fit
          # (otherwise their previous crop could have snapped to a slighly smaller subset).
          # The multiplication ensures that we can run CLAHE on the desired number of contextual regions.
          save_ext    <- extract_ext %>%
            `*`(0.99) %>%
            `[`(1:4) %>%
            `/`(5 * param$clahe_reg_n) %>%
            round %>%
            `*`(5 * param$clahe_reg_n) %>%
            ext
          
          
          # Code to crop and stretch the image.
          # Use it ONLY if we do NOT use image_align or cosi-corr below.
          # cand_crop_r <- cand_r %>%
          #   crop(extract_ext) %>%
          #   extend(extract_ext) %>%
          #   stretch
          
         
          
          
          # @@ Run cosicorr to align (optional!)
          # If we uncomment this, we should comment the cand_crop_r definition above.
          paths$cand_crop_p <- file.path(paths$procdir_p, "cand.tif")
          
          cand_crop_r <- cand_r %>%
            crop(extract_ext) %>%
            extend(extract_ext) %>%
            stretch %>%
            writeRaster(paths$cand_crop_p)
          
          paths$ref_crop_p <- file.path(paths$procdir_p, "ref.tif")
          ref_crop_r <- ref_r %>%
            crop(extract_ext) %>%
            extend(extract_ext) %>%
            stretch %>%
            writeRaster(paths$ref_crop_p)
          
          
          cmd <- "/path/to/cosicorr/venv/python"
          args <- c("cosicorr_displacement_single.py",
                    paths$ref_crop_p,
                    paths$cand_crop_p,
                    ".")
          system2(cmd, args)
          displ_p <- list.files(pattern = paste0(file_path_sans_ext(basename(paths$ref_crop_p)),
                                                 "_VS_",
                                                 file_path_sans_ext(basename(paths$cand_crop_p)),
                                                 "_frequency_wz_64_step_[0-9]{1,3}\\.tif"))
          
          
          if (length(displ_p) == 0) {
            cat("Correlation with geoCosiCorr3D failed, no alignment done...\n")
            dx <- NA_real_
            dy <- NA_real_
            sdx <- NA_real_
            sdy <- NA_real_
          } else {
            displ_r <- rast(displ_p) %>%
              mask(rgi_v, inverse = TRUE)
            dx_v <- values(displ_r[[1]], mat = F)
            dy_v <- values(displ_r[[2]], mat = F)
            dx <- median(dx_v, na.rm = T)
            dy <- median(dy_v, na.rm = T)
            sdx <- mad(dx_v, na.rm = T)
            sdy <- mad(dy_v, na.rm = T)
          }
          cat(round(dx,1), "--", round(dy,1), "--", round(sdx, 1), "--", round(sdy,1), "\n")
          
          # In case of incomplete scenes, cosi-corr will give no usable output.
          if (all(!is.na(c(dx, dy, sdx, sdy)))) {
            # Optional, disabled: don't correct misalignment if it is below noise level (independently dx and dy).
            # if (abs(dx) < sdx) {dx <- 0}
            # if (abs(dy) < sdy) {dy <- 0}
            align_r <- cand_crop_r
            ext(align_r) <- ext(align_r) + c(dx, -dx, dy, -dy)
            align_r <- resample(align_r, cand_crop_r, method = "bilinear")
            cand_crop_r <- align_r
            file.remove(displ_p)
          }
          # @@ END of cosi-corr alignment -----------------------------------------------------------
          
          
          # Plot output.
          # We use native size (5 m pixels),
          # or multiples of it (scaling by integer N)
          # so that the output image has at least 0.5 MP.
          pl_out_p <- file.path(paths$procdir_p, "plot.png")
          pl_out <- ggplot() +
            geom_spatraster(data = cand_crop_r,#cand_final_r, #stretch(cand_final_r, histeq = TRUE),
                            interpolate = TRUE,
                            maxcell = 1e9) +
            # geom_spatvector(data = rgi_cur_v, color = "#00FF0050", fill = NA, linewidth = 0.2) +
            scale_fill_gradient(low = "#000000", high = "#FFFFFF", na.value = "#000000",
                                oob = scales::squish,
                                guide = "none") +
            coord_sf(datum = "EPSG:32642",
                     expand = FALSE,
                     xlim = save_ext[1:2],
                     ylim = save_ext[3:4]) +
            theme_void() +
            theme(plot.margin = margin(0,0,0,0))
          ggsave(filename = pl_out_p,
                 plot = pl_out,
                 width = as.integer((save_ext[2] - save_ext[1]) / 5),
                 height = as.integer((save_ext[4] - save_ext[3]) / 5),
                 units = "px")
          
          
          pl_im <- pl_out_p %>%
            readImage
          
          # Deal with sometimes inaccurate ggsave plot size, we need an exact one for CLAHE!
          imw <- dim(pl_im)[1]
          imh <- dim(pl_im)[2]
          
          crop_logi <- FALSE
          if ((imw %% param$clahe_reg_n) != 0) {
            imw <- param$clahe_reg_n * (imw %/% param$clahe_reg_n)
            crop_logi <- TRUE
          }
          if ((imh %% param$clahe_reg_n) != 0) {
            imh <- param$clahe_reg_n * (imh %/% param$clahe_reg_n)
            crop_logi <- TRUE
          }
          
          if (crop_logi == TRUE) {
            # cat("Cropping image...\n")
            pl_im <- pl_im[1:imw, 1:imh, 1:(dim(pl_im)[3])]
          }
          
          
          # Skip CLAHE on KH-9 MC and PC scenes, they are already contrasted enough.
          if (scene_id < 65) {
            
            pl_im <- pl_im %>%
              clahe(nx = param$clahe_reg_n, ny = param$clahe_reg_n) %>%
              clahe(nx = param$clahe_reg_n, ny = param$clahe_reg_n) %>%
              writeImage(final_p)
            
          } else {
            
            pl_im <- pl_im %>%
              writeImage(final_p)
            
          }
          
          
          
          
          # Reopen the final thing and save as TIF, for further plotting.
          im_r <- rast(final_p) %>%
            terra::flip("vertical") # For some reason it is read as flipped.
          ext(im_r) <- save_ext
          crs(im_r) <- "EPSG:32642"
          final_tif_p <- file.path(out_dir_cur_p, paste0(footprints_v$date[scene_id], ".tif"))
          writeRaster(im_r, final_tif_p)
          file.remove(final_p)
          
          
          # Try not to crash
          terra::tmpFiles(current = FALSE, orphan = TRUE, old = TRUE)
          gc()
          
        } # End process only if output crop does not exist already
              
    } # End of processing loop on all glaciers of the current scene.
    
  
  cat("\n")
  unlink(paths$procdir_p, recursive = TRUE)
  
} # End of processing loop on all scenes.
