# This code creates an XLSX sheet to write results of the manual inspection of pulsations.

setwd("/path/to/processing/directory")
library(magrittr)
library(openxlsx)

target_p <- "/path/to/target/directory"

lf <- list.files(target_p)

lfn <- length(lf)


# Retrieve all dates of all glaciers.
dates_all_l <- list()
                         
for (f_id in 1:lfn) {
  
  cat(f_id, "/", f_id, "\n")
  
  gl_p <- file.path(target_p, lf[f_id])
  
  gl_dates <- gl_p %>%
    list.files %>%
    as.Date(format = "%F.png")
  
  dates_all_l[[f_id]] <- gl_dates
  
}


# Now prepare data.frame. We fill empty dates with NAs
# (for scenes having fewer scenes than the best-covered
# one) and we add white spaces to write the change direction.
gl_scenes_n     <- sapply(dates_all_l, length)
gl_scenes_max_n <- max(gl_scenes_n)

for (gl_id in 1:lfn) {
  
  if (gl_scenes_n[gl_id] < gl_scenes_max_n) {
    dates_all_l[[gl_id]][(gl_scenes_n[gl_id]+1):gl_scenes_max_n] <- NA
  }
  
}

dates_all_m <- dates_all_l %>%
  data.frame %>%
  t %>%
  matrix(ncol = gl_scenes_max_n)

out_all_m <- matrix(ncol = ncol(dates_all_m) * 2 - 1,
                    nrow = nrow(dates_all_m))
for (date_id in 1:ncol(dates_all_m)) {
  out_all_m[,2*date_id - 1] <- dates_all_m[,date_id]
}
out_all_m <- cbind(substr(lf, 19, 23), out_all_m)

out_all_df <- data.frame(out_all_m)

out_all_df$demdiff <- NA

write.xlsx(out_all_df, "gl_evolution_all.xlsx")
