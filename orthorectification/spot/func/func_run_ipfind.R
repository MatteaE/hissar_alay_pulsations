# This function runs ipfind on the selected image file,
# using the given parameters.
# It returns the path to the output interest point file.
func_run_ipfind <- function(paths,
                            param,
                            target_p) {
  
  cat(". ipfind called on", paste0(basename(target_p), " with --ip-per-tile = ", format(param$ipfind_npoints, scientific = FALSE), "...\n"))
  
  cmd <- "ipfind"
  args <- c("--ip-per-tile", format(param$ipfind_npoints, scientific = FALSE),
            "--threads", param$threads_n,
            "--tile-size", "1024", "1024",
            "--per-tile-normalize",
            "--output-folder", paths$scene_procdir,
            target_p)
  system2(cmd, args, stdout = param$stdout)
  
  ipfind_ref_vwip_p <- target_p %>%
    basename %>%
    file_path_sans_ext %>%
    paste0(".vwip") %>%
    file.path(paths$scene_procdir, .)
  
  return(ipfind_ref_vwip_p)
  
  
}
