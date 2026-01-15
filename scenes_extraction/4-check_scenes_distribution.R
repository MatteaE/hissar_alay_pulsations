# This code checks which scenes have been extracted for each glacier.
setwd("/path/to/processing/directory")
library(doBy) # which.maxn
library(magrittr)

target_p <- "/path/to/target/directory"

lf <- list.files(target_p)

lfn <- length(lf)


dates_all_l <- list()
diff_length_m <- matrix(data = NA_real_,
                     nrow = lfn,
                     ncol = 3)
# Here we store the first date in each of the three longest intervals
diff_d1_df <- data.frame(first = rep(as.Date(NA), lfn),
                         second = rep(as.Date(NA), lfn),
                         third = rep(as.Date(NA), lfn))
                         
# Here we store the second date in each of the three longest intervals
diff_d2_df <- diff_d1_df
for (f_id in 1:lfn) {
  
  gl_p <- file.path(target_p, lf[f_id])
  
  gl_dates <- gl_p %>%
    list.files %>%
    as.Date(format = "%F.png")
  
  dates_all_l[[f_id]] <- gl_dates
  
  gl_dates_diff <- as.numeric(diff(gl_dates) / 365.25)
  
  diff_largest_ids <- which.maxn(gl_dates_diff, n = 3)
  diff_length_m[f_id,] <- gl_dates_diff[diff_largest_ids]
  diff_d1_df[f_id,] <- gl_dates[diff_largest_ids]
  diff_d2_df[f_id,] <- gl_dates[diff_largest_ids+1]
  
  cat("Glacier", lf[f_id], "--",
      format(diff_d1_df[f_id,1], "%F"), "to", format(diff_d2_df[f_id,1], "%F"), paste0("(", round(diff_length_m[f_id,1],1), " y) --"),
      format(diff_d1_df[f_id,2], "%F"), "to", format(diff_d2_df[f_id,2], "%F"), paste0("(", round(diff_length_m[f_id,2],1), " y) --"),
      format(diff_d1_df[f_id,3], "%F"), "to", format(diff_d2_df[f_id,3], "%F"), paste0("(", round(diff_length_m[f_id,3],1), " y)"),
      "\n")
  
}

ids_sort <- sort(diff_length_m[,1], index.return = TRUE, decreasing = TRUE)$ix
lf_sort <- lf[ids_sort]
diff_length_sort_m <- diff_length_m[ids_sort,]
diff_d1_sort_df <- diff_d1_df[ids_sort,]
