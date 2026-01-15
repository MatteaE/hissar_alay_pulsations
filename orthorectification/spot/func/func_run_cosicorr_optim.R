# This function calls the CosiCorr GCP optimization.
# It returns a data.frame with the summary of the ortho-preparations for the current image,
# it has the following columns:
# date, hour, sensor, type, gsd, gcps_n, gcps_area, ipmatch_thresh, rsm_iter_max_id, rsm_iter_best_id, mean_err, rmse

func_run_cosicorr_optim <- function(paths,
                                    param,
                                    scene_info) {
  
  # Optional, in case we used histeq images: restore METADATA.DIM which was removed for some reason by gdalenhance.
  # file.copy(paths$metadata_bkp_p, paths$metadata_p)
  
  
  args <- c("func/cosicorr_refinement.py",
            scene_info$sensor,
            scene_info$gsd,
            paths$scene_procdir,
            paths$scene_in_work_dir,
            paths$ref_ortho_fine_p,
            paths$ref_dem_crop_p,
            paths$tps_final_p)
  system2(param$python,
          args,
          stdout = param$stdout,
          stderr = param$stdout)
  
  
  df_out <- data.frame(date = scene_info$date_cur_str,
                       hour = scene_info$hour_cur_str,
                       sensor = scene_info$sensor,
                       type = scene_info$type,
                       gsd = scene_info$gsd,
                       gcps_final_n = scene_info$gcps_final_n,
                       gcps_total_n = scene_info$gcps_total_n,
                       gcps_bad_n = scene_info$gcps_bad_n,
                       gcps_area = round(scene_info$gcps_area),
                       ipmatch_thresh = param$ipmatch_threshold_cur,
                       rsm_iter_max_id = NA_integer_,
                       rsm_iter_best_id = NA_integer_,
                       mean_err = NA_real_,
                       rmse = NA_real_)
  
  
  # Now read the RSM refinement result and load stuff into the data.frame.
  optim_report_p <- file.path(paths$scene_procdir, "RSM_refinement", "tps_final_GCP_opt.opt_report.csv")
  
  if (!file.exists(optim_report_p)) {
    
    cat("FATAL: file tps_proc_GCP_opt.opt_report.csv does not exist! Something went wrong with CosiCorr optimization. I am skipping to the next scene...\n")
    param$skip_to_next_logi <- TRUE
    
  } else {
    
    optim_df <- read.csv(optim_report_p)
    
    df_out$rsm_iter_max_id <- max(optim_df$nbLoop)
    
    # Iterations are counted as in Python here! From 0.
    mean_errs  <- rep(NA_real_, df_out$rsm_iter_max_id+1)
    rmses      <- rep(NA_real_, df_out$rsm_iter_max_id+1)
    
    # Compute mean signed error and RMSE as in CosiCorr.
    for (iter_id in 0:df_out$rsm_iter_max_id) { 
      
      p_ids <- which(optim_df$nbLoop == iter_id)
      mean_errs[iter_id + 1]   <- sqrt(mean(optim_df$dxPix[p_ids], na.rm = T)^2 + mean(optim_df$dyPix[p_ids], na.rm = T)^2)
      rmses[iter_id + 1]       <- sqrt(mean((optim_df$dxPix[p_ids] - mean(optim_df$dxPix[p_ids], na.rm = T))^2, na.rm = T) + mean((optim_df$dyPix[p_ids] - mean(optim_df$dyPix[p_ids], na.rm = T))^2, na.rm = T))
      # rmses[iter_id + 1]      <- sqrt(sd(optim_df$dxPix[p_ids], na.rm = T)^2 + sd(optim_df$dyPix[p_ids], na.rm = T)^2) # Old version, difference is the N-1 denominator of SD.
      
    }
    
    # Here count as in Python!
    df_out$rsm_iter_best_id <- which.min(mean_errs) - 1
    
    # Here count as in R!
    df_out$mean_err <- signif(mean_errs[df_out$rsm_iter_best_id + 1], 3)
    df_out$rmse     <- signif(rmses[df_out$rsm_iter_best_id + 1], 3)
    
  } # End else - if we did have an optimization report.
  
  # Cleanup: remove the GCP patches.
  unlink(file.path(paths$scene_procdir, "RSM_refinement", "RSM_gcp_patches"), recursive = TRUE)
  
  
  out_l <- list(param = param,
                df_out = df_out)
  
  return(out_l)
  
}
