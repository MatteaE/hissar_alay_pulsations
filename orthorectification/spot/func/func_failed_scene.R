# This function takes care of a scene whose orthorectification has failed.
# It moves the scene and its processing directory to a special directory
# and updates the CSV info file.

func_failed_scene <- function(paths,
                              param,
                              scene_info) {
  
  cat("Giving up current scene as instructed...\n")
  
  # Move scene dirs to failed dir.
  file.rename(paths$scene_procdir, file.path(paths$failed_p, basename(paths$scene_procdir)))
  file.rename(paths$scene_in_work_dir, file.path(paths$failed_p, basename(paths$scene_in_work_dir)))
  
  # Prepare scene info for CSV file.
  df_out <- data.frame(date = scene_info$date_cur_str,
                       hour = scene_info$hour_cur_str,
                       sensor = scene_info$sensor,
                       type = scene_info$type,
                       gsd = scene_info$gsd)
  
  # Handle possibly missing scene parameters, depending on where the calculation was stopped.
  if (length(scene_info$gcps_final_n == 1)) {
    df_out$gcps_final_n <- scene_info$gcps_final_n
  } else {
    df_out$gcps_final_n <- NA_integer_
  }
  
  if (length(scene_info$gcps_total_n == 1)) {
    df_out$gcps_total_n <- scene_info$gcps_total_n
  } else {
    df_out$gcps_total_n <- NA_integer_
  }
  
  if (length(scene_info$gcps_bad_n == 1)) {
    df_out$gcps_bad_n <- scene_info$gcps_bad_n
  } else {
    df_out$gcps_bad_n <- NA_integer_
  }
  
  if (length(scene_info$gcps_area == 1)) {
    df_out$gcps_area <- round(scene_info$gcps_area)
  } else {
    df_out$gcps_area <- NA_real_
  }
  
  df_out$ipmatch_thresh <- param$ipmatch_threshold_cur
  df_out$rsm_iter_max_id <- NA_integer_
  df_out$rsm_iter_best_id <- NA_integer_
  df_out$mean_err <- NA_real_
  df_out$rmse <- NA_real_
  
  
  # Update CSV info file.
  if (file.exists(paths$info_out_p)) {
    scenes_all_df <- paths$info_out_p %>%
      read.csv %>%
      rbind(., df_out)
  } else {
    scenes_all_df <- df_out
  }
  write.csv(scenes_all_df,
            paths$info_out_p,
            quote = F,
            row.names = F)
  
  
  
  param$skip_to_next_logi <- FALSE
  return(param)
  
}
