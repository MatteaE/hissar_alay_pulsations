# This function runs ipmatch with the given parameters.
# It already knows which file paths to use.
# It returns the path to the match file.

func_run_ipmatch <- function(paths,
                             param) {
  
  cat(". ipmatch called with threshold =", paste0(param$ipmatch_threshold_cur, "...\n"))
  
  cmd <- "ipmatch"
  args_ipmatch <- c("-o", file.path(paths$scene_procdir, "tps"),
                    "--threads", param$threads_n,
                    "--inlier-threshold", param$ipmatch_threshold_cur,
                    "--ransac-iterations", format(param$ransac_iterations_n, scientific = FALSE),
                    paths$ref_ortho_fine_p,
                    paths$raw_utm_p,
                    paths$ipfind_ref_vwip_p,
                    paths$ipfind_raw_vwip_p)
  system2(cmd, args_ipmatch, stdout = param$stdout)
  
  tps_file_orig_p <- file.path(paths$scene_procdir, paste0("tps-", basename(paste0(file_path_sans_ext(paths$ref_ortho_fine_p), "__IMAGERY_utm.match"))))
  
  return(tps_file_orig_p)
  
}
