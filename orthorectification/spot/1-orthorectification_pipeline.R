# This script does automatic CosiCorr orthorectification of all
# SPOT scenes within the selected paths$target_dir.

# In particular, it:
# - finds tie points between reference and to-be-orthorectified (raw) images
# - runs CosiCorr optimization on them, with automatic optimization of the RANSAC threshold value
# - calls CosiCorr orthorectification


# When there are both MS and PAN scenes for a certain date, we process both, because
# the PAN scene has higher resolution, but the MS scene (band 1) is sometimes less saturated.
# Then we add a _b1 suffix to the orthorectified MS scene.



#### 1. Setup paths, modules and environment ------------------------------------------------------
# Lists with the main variables.
paths <- list()
param <- list()

paths$basepath      <- "/path/to/processing/directory" # Desktop PC
paths$work_dir      <- normalizePath(file.path(paths$basepath, "src", "orthorectification", "spot"))     # Contains the python orthorectification script and will hold the temporary files during processing
setwd(paths$work_dir)

source("0-set_paths_params.R")



#### 2. Processing loop over all scenes -----------------------------------------------------------
paths$subdirs1 <- normalizePath(list.dirs(paths$target_dir, recursive = FALSE)) # Full path to ms/ and pan/.
for (subdir1_id in 1:length(paths$subdirs1)) {
  
  
  paths$subdir1 <- paths$subdirs1[subdir1_id]
  
  paths$scene_dirs <- list.dirs(paths$subdir1, recursive = FALSE)
  
  
  for (subdir2_id in 1:length(paths$scene_dirs)) {
    
    
    
    #### 2.1. Single-scene iteration within the loop  ---------------------------------------------
    #### 2.1.1. Preliminary paths / specs processing ----------------------------------------------
    paths$scene_dir_cur     <- paths$scene_dirs[subdir2_id]
    
    # Path to scene dir as copied into work dir.
    paths$scene_in_work_dir <- file.path(paths$work_proc_dir, basename(paths$scene_dir_cur))
    
    scene_info <- list()
    
    scene_info$date_cur_str <- substr(basename(paths$scene_dir_cur), 22, 31)
    scene_info$hour_cur_str <- substr(basename(paths$scene_dir_cur), 33, 40)
    
    # The name that we will give to the output orthorectified
    # file (without extension): just the datetime, with an
    # additional _b1 if it comes from an MS scene.
    scene_info$outname   <- paste0(scene_info$date_cur_str, "_", scene_info$hour_cur_str)
    
    if (basename(paths$subdir1) == "ms") {
      scene_info$type    <- "ms"
      scene_info$outname <- paste0(scene_info$outname, "_b1")
    } else {
      scene_info$type <- "pan"
    }
    
    # Path to the output orthoimage.
    paths$out_ortho_p    <- file.path(paths$output_dir, paste0(scene_info$outname, ".tif"))
    
    # Main directory with all processing files.
    paths$scene_procdir  <- file.path(paths$work_proc_dir, scene_info$outname)
    
    # Print name of scene.
    sc_str_nchar    <- nchar(basename(paths$scene_dir_cur))
    str_whitespaces <- paste0(rep(" ", floor((70 - sc_str_nchar)/2)), collapse = "")
    cat("\n\n\n\n")
    cat(paste0(rep("*", 101), collapse = ""), "\n")
    cat(paste0("**********", str_whitespaces, "Processing ", basename(paths$scene_dir_cur), str_whitespaces, "**********\n"))
    cat(paste0(rep("*", 101), collapse = ""), "\n")
    
    
    #### 2.1.2. Check whether the scene was already processed -------------------------------------
    # If the scene processing dir and info in CSV already exist, we skip processing of the current scene.
    param$skip_to_next_logi <- FALSE
    if (file.exists(paths$out_ortho_p)) {
      cat("Output orthoimage of the current scene already exists! Checking CSV info...\n")
      if (file.exists(paths$info_out_p)) {
        scenes_all_df <- read.csv(paths$info_out_p)
        id_cur <- which((scenes_all_df$date == scene_info$date_cur_str) & (scenes_all_df$hour == scene_info$hour_cur_str))
        if (length(id_cur) == 1) {
          cat("CSV info for the current scene found, the scene was already processed! I am skipping it.\n")
          param$skip_to_next_logi <- TRUE
        } else if (length(id_cur == 0)) {
          cat("CSV info for the current scene was not found, now running the orthorectification pipeline...\n")
        } else {
          stop("Multiple info found for current scene date and hour! Possible duplicate scene - please check now!\n")
        }
      } else {
        cat("No CSV info file found, now running the orthorectification pipeline...\n")
      }
    } else {
      cat("Output orthoimage does not exist yet, now running the orthorectification pipeline...\n")
    }
    
    
    # If skip = FALSE, we run the pipeline on the current scene.
    if (param$skip_to_next_logi == FALSE) {
      
      file.copy(paths$scene_dir_cur, paths$work_proc_dir, recursive = TRUE)
      
      unlink(paths$scene_procdir, recursive = TRUE)
      dir.create(paths$scene_procdir, recursive = TRUE)
      
      paths$raw_orig_p  <- file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY.TIF")
      scene_info$sensor <- paste0("Spot", substr(basename(paths$scene_dir_cur), 10, 10))
      
      
      #### 2.1.3. Check data type, if it is float then rescale scene ------------------------------
      cat("Checking scene data type...\n")
      
      func_check_datatype(paths,
                          param)
      
      
      
      #### 2.1.4. If multi-spectral, extract first band -------------------------------------------
      if (scene_info$type == "ms") {
        func_extract_from_ms(paths,
                             scene_info)
      }
      
      
      
      #### 2.1.5. Find scene GSD and geotransform -------------------------------------------------
      scene_info$gsd       <- func_compute_gsd(paths,
                                               scene_info)
      
      # Based on the computed GSD, set target ipfind npoints and upper threshold for TPs number.
      param$ipfind_npoints <- as.integer(param$ipfind_npoints_all[as.character(scene_info$gsd)])
      param$max_tps        <- param$max_tps * 100 / (scene_info$gsd^2)
      
      scene_info           <- func_extract_geotransf(paths,
                                                     param,
                                                     scene_info)
      
      
      
      #### 2.1.6. Preprocess images and DEM -------------------------------------------------------
      #### 2.1.6.1. Refine the original location of the raw SPOT image ----------------------------
      cat("Computing refined extent...\n")
      out_l      <- func_compute_refined_extent(paths,
                                                param,
                                                scene_info)
      paths      <- out_l$paths
      param      <- out_l$param
      scene_info <- out_l$scene_info
      
      
      if (param$skip_to_next_logi) {
        param <- func_failed_scene(paths,
                                   param,
                                   scene_info)
        next
      }
      
      
      
      
      #### 2.1.6.2. Produce final reference orthoimage and DEM ------------------------------------
      cat("Producing final reference orthoimage and DEM...\n")
      paths <- func_produce_final_refs(paths,
                                       param,
                                       scene_info)
      
      
      #### 2.1.7. Run ipfind on finely cropped reference ------------------------------------------
      paths$ipfind_ref_vwip_p <- func_run_ipfind(paths,
                                                 param,
                                                 paths$ref_ortho_fine_p)
      
      
      #### 2.1.8. Run ipfind on UTM raw image -----------------------------------------------------
      paths$ipfind_raw_vwip_p <- func_run_ipfind(paths,
                                                 param,
                                                 paths$raw_utm_p)
      
      
      #### 2.1.9. Run ipmatch, Increase its threshold until there is a TPs file --------------------
      param$ipmatch_threshold_cur <- param$ipmatch_threshold_base
      paths$tps_file_orig_p       <- func_run_ipmatch(paths,
                                                      param)
      
      while (!file.exists(paths$tps_file_orig_p)) {
        
        cat("WARNING: ipmatch produced no file.\n")
        
        if (param$ipmatch_threshold_cur*2 > param$ipmatch_threshold_max) {
          cat("FATAL: we have used ipmatch_threshold_cur =", param$ipmatch_threshold_cur, "and still got no TPs, giving up - please check the SPOT and reference scenes manually.\n")
          param$skip_to_next_logi <- TRUE
          break
          
        } else {
          
          cat("Doubling ipmatch threshold...\n")
          param$ipmatch_threshold_cur <- param$ipmatch_threshold_cur*2
          paths$tps_file_orig_p <- func_run_ipmatch(paths,
                                                    param)
        }
      } # End iteration increasing the ipmatch threshold.
      
      if (param$skip_to_next_logi) {
        param <- func_failed_scene(paths,
                                   param,
                                   scene_info)
        next
      }
      
      
      
      #### 2.1.10. Increase ipmatch threshold until the matches file has enough TPs ---------------
      paths$tps_file_text_p <- file.path(paths$scene_procdir, paste0("tps.txt"))
      tps_n <- func_proc_tps_file(paths,
                                  param)
      
      while (tps_n < param$min_tps1) {
        
        cat("WARNING: ipmatch produced only", tps_n, "TPs, but at least", param$min_tps1, "are wanted at this stage.\n")
        
        if (param$ipmatch_threshold_cur*2 > param$ipmatch_threshold_max) {
          cat("FATAL: we have used ipmatch_threshold_cur =", param$ipmatch_threshold_cur, "and we still have too few TPs, giving up - please check the SPOT and reference scenes manually.\n")
          param$skip_to_next_logi <- TRUE
          break
          
        } else {
          
          cat("Doubling ipmatch threshold...\n")
          param$ipmatch_threshold_cur <- param$ipmatch_threshold_cur*2
          paths$tps_file_orig_p <- func_run_ipmatch(paths,
                                                    param)
          tps_n <- func_proc_tps_file(paths,
                                      param)
        }
        
      } # End iteration increasing the ipmatch threshold.
      
      if (param$skip_to_next_logi) {
        param <- func_failed_scene(paths,
                                   param,
                                   scene_info)
        next
      }
      
      
      
      #### 2.1.11. Filter TPs, increasing ipmatch threshold if needed -----------------------------
      # Convert to raw pixel coordinates and filter them.
      tps_df <- func_convert_tps_to_raw(paths,
                                        scene_info)
      
      cat("Filtering GCPs...\n")
      gcps_l <- func_filter_tps(paths,
                                param,
                                tps_df)
      gcps_good_n <- tps_n - length(gcps_l$ids_bad)
      
      while (gcps_good_n < param$min_tps1) {
        
        cat("WARNING: only", gcps_good_n, "GCPs are left after filtering.\n")
        
        if (param$ipmatch_threshold_cur*2 > param$ipmatch_threshold_max) {
          if (gcps_good_n < param$min_tps2) {
            
            cat("FATAL: ipmatch_threshold_cur has reached", param$ipmatch_threshold_cur, "and we still have only", gcps_good_n, "GCPs instead of the absolute minimum", param$min_tps2, "-- giving up, please check the SPOT and reference scenes manually.\n")
            param$skip_to_next_logi <- TRUE
            
            # Few points, but at least min_tps2 - continue with a warning.
          } else {
            
            cat("WARNING: ipmatch_threshold_cur has reached", param$ipmatch_threshold_cur, "and we have", gcps_good_n, "GCPs instead of the target of", param$min_tps1, "-- proceeding, but result might be inaccurate.\n")
            
          }
          break # In both cases we stop increasing the ipmatch threshold.
          
          # else we can still increase ipmatch threshold to have more post-filtering points.
        } else {
          
          cat("Doubling ipmatch threshold...\n")
          param$ipmatch_threshold_cur <- param$ipmatch_threshold_cur*2
          paths$tps_file_orig_p <- func_run_ipmatch(paths,
                                                    param)
          tps_n  <- func_proc_tps_file(paths,
                                       param)
          tps_df <- func_convert_tps_to_raw(paths,
                                            scene_info)
          gcps_l <- func_filter_tps(paths,
                                    param,
                                    tps_df)
          gcps_good_n <- tps_n - length(gcps_l$ids_bad)
        }
        
      } # End iteration increasing the ipmatch threshold.
      
      
      if (param$skip_to_next_logi) {
        param <- func_failed_scene(paths,
                                   param,
                                   scene_info)
        next
      }
      
      
      #### 2.1.12. Select the wanted number of GCPs -----------------------------------------------
      gcps_cat_l <- func_select_gcps(param,
                                     gcps_l)
      
      
      #### 2.1.13. Check area covered by GCPs, increase ipmatch threshold if needed ---------------
      scene_info$gcps_area <- gcps_l$gcps_v[gcps_cat_l$ids_keep] %>%
        func_compute_gcps_area(scene_info,
                               .,
                               type = "circles")
      
      while (((scene_info$gcps_area / param$scene_area) < param$gcps_coverage_th) && (gcps_good_n < param$max_tps)) {
        
        cat("WARNING: area covered by GCPs is only", round(scene_info$gcps_area), "km2 instead of the minimum desired", round(param$gcps_coverage_th * param$scene_area), "km2\n")
        
        if (param$ipmatch_threshold_cur*2 > param$ipmatch_threshold_max) {
          
          cat("WARNING: ipmatch_threshold_cur has reached", param$ipmatch_threshold_cur, "and the area covered by GCPs is still too small -- proceeding, but result might be inaccurate.\n")
          break
          
          # else we can still increase ipmatch threshold to try to enlarge the GCP convex hull.
        } else {
          
          cat("Doubling ipmatch threshold...\n")
          param$ipmatch_threshold_cur <- param$ipmatch_threshold_cur*2
          paths$tps_file_orig_p       <- func_run_ipmatch(paths,
                                                          param)
          tps_n       <- func_proc_tps_file(paths,
                                            param)
          tps_df      <- func_convert_tps_to_raw(paths,
                                                 scene_info)
          gcps_l      <- func_filter_tps(paths,
                                         param,
                                         tps_df)
          gcps_good_n <- tps_n - length(gcps_l$ids_bad)
          gcps_cat_l  <- func_select_gcps(param,
                                          gcps_l)
          scene_info$gcps_area <- gcps_l$gcps_v[gcps_cat_l$ids_keep] %>%
            func_compute_gcps_area(scene_info,
                                   .,
                                   type = "circles")
        }
      }
      
      scene_info$gcps_final_n <- length(gcps_cat_l$ids_keep)
      scene_info$gcps_total_n <- tps_n
      scene_info$gcps_bad_n   <- length(gcps_l$ids_bad)
      
      cat("There are", scene_info$gcps_final_n, "GCPs, covering an area of", round(scene_info$gcps_area), "km2\n")
      
      
      
      #### 2.1.14. Export and plot GCPs on both raw and ref images --------------------------------
      paths$tps_final_p <- func_write_plot_gcps(paths,
                                                scene_info,
                                                gcps_l$gcps_v,
                                                gcps_cat_l,
                                                tps_df)
      
      
      
      #### 2.1.15. Run Cosi-Corr optimization -----------------------------------------------------
      cat("Running Cosi-CORR RSM refinement...\n")
      out_l <- func_run_cosicorr_optim(paths,
                                       param,
                                       scene_info)
      param        <- out_l$param
      df_scene_rsm <- out_l$df_out
      
      if (param$skip_to_next_logi) {
        param <- func_failed_scene(paths,
                                   param,
                                   scene_info)
        next
      }
      
      
      
      #### 2.1.16. Run orthorectification ---------------------------------------------------------
      cat("Running orthorectification...\n")
      func_run_orthorect(paths,
                         param,
                         scene_info,
                         df_scene_rsm)
      
      
      #### 2.1.17. Write / update summary file ----------------------------------------------------
      if (file.exists(paths$info_out_p)) {
        scenes_all_df <- paths$info_out_p %>%
          read.csv %>%
          rbind(., df_scene_rsm)
      } else {
        scenes_all_df <- df_scene_rsm
      }
      write.csv(scenes_all_df,
                paths$info_out_p,
                quote = F,
                row.names = F)
      
      
      
      #### 2.1.18. Cleanup ----------------------------------------------------------------------------
      unlink(paths$scene_in_work_dir, recursive = TRUE)
      file.remove(paths$ipfind_ref_vwip_p,
                  paths$ipfind_raw_vwip_p,
                  paths$tps_file_orig_p,
                  paths$tps_file_text_p)
      
    } # End if: did we process the scene, or was the processing dir already existing (= skipped)?
    
  } # End iteration on the scenes within pan and within ms.
} # End iteration on the subdirs (pan and ms).
