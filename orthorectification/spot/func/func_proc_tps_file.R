# This function converts the binary TPS file to
# text and reads it to see how many TPs there are.
# It returns the number of TPs.

func_proc_tps_file <- function(paths,
                               param) {
  
  args_proc_matches <- c("func/proc_match_file.py",
                         paths$tps_file_orig_p,
                         paths$tps_file_text_p)
  system2(param$python, args_proc_matches, stdout = NULL)
  
  tps_n <- paths$tps_file_text_p %>%
    readLines %>%
    length
  
  return(tps_n)
  
}
