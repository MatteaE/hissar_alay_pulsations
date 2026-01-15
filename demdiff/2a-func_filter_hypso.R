#### Function to apply a hypsometric 3-SD filter to a dh grid -------------------------------------
# The filter is applied within polygon poly_v,
# in elevation bands defined by dem_ref_r.
func_filter_hypso <- function(demdiff_orig_r,
                              poly_v,
                              dem_ref_r) {
  
  
  # Copy demdiff grid, we filter this one.
  demdiff_filter_r <- demdiff_orig_r
  
  # The filter is a 3-SD filter applied within 10 elevation bands
  # (but each band is not larger than 50 m span).
  
  ele_ref_val <- terra::extract(dem_ref_r, poly_v, ID = FALSE, cells = TRUE)
  ele_ref_span <- range(ele_ref_val[,1], na.rm = T)
  
  # Compute elevation bands: at least 10 bands, not wider than 50 m.    
  eleband_size <- diff(ele_ref_span) / max(10, diff(ele_ref_span) / 50)
  elebands_lower <- seq(ele_ref_span[1],
                        ele_ref_span[2] - eleband_size,
                        eleband_size)
  elebands_higher <- elebands_lower + eleband_size
  elebands <- cbind(elebands_lower,
                    elebands_higher)
  elebands_n <- nrow(elebands)
  elebands[1,1] <- elebands[1,1] - 1 # Give some margin at the lower/upper limits of the extreme bands.
  elebands[elebands_n,2] <- elebands[elebands_n,2] + 1
  
  
  
  # DEMdiff filter: 3·SD, applied on each selected polygon, within
  # elevation bands (at least 10 bands, not wider than 50 m).
  outliers_poly_tot_n <- 0 # Total number of cells filtered out within polygon.
  for (eleband_id in 1:elebands_n) {
    
    # cat("Eleband", eleband_id, "of", elebands_n, paste0("(", round(elebands[eleband_id, 1]), "-", round(elebands[eleband_id, 2]), ")"), "--")
    
    cells_cur_id_id <- which((ele_ref_val[,1] > elebands[eleband_id, 1]) & (ele_ref_val[,1] <= elebands[eleband_id, 2]))
    
    # Proceed only if there are cells in the current elevation bands
    # (there should always be some except in case of very very narrow bands
    # arising from tiny filtering polygons).
    if (length(cells_cur_id_id) > 0) {
      
      # cat("", length(cells_cur_id_id), "cells --")
      
      cells_cur_ids <- ele_ref_val$cell[cells_cur_id_id]
      
      # Find median and SD, and dh values exceeding the outlier threshold.
      dh_val_cur <- demdiff_orig_r[cells_cur_ids]
      med_cur    <- median(dh_val_cur[,1], na.rm = T)
      # mean_cur   <- mean(dh_val_cur[,1], na.rm = T)
      sd_cur     <- sd(dh_val_cur[,1], na.rm = T)
      # nmad_cur   <- mad(dh_val_cur[,1], na.rm = T)
      
      # We also tested stricter SD filter at 1 SD (as in Denzinger2021) or 2 SD instead of 3 SD.
      # Not great at the glacier margins, where the DEMdiff magnitude is smaller,
      # it kills many good values, thus we don't adopt it.
      outliers_id_id <- which(abs(dh_val_cur[,1] - med_cur) > 3*sd_cur)
      
      # cat(" med/mean/nmad/sd = ", round(med_cur, 1), "/", round(mean_cur, 1), "/", round(nmad_cur, 1), "/", round(sd_cur, 1), "--",
      # "ok range =", round(med_cur - 3*sd_cur, 2), "to", round(med_cur + 3*sd_cur, 2), "--",
      # length(outliers_id_id), "outlier(s)\n")
      outliers_poly_tot_n <- outliers_poly_tot_n + length(outliers_id_id)
      if (length(outliers_id_id) > 0) {
        outliers_id <- cells_cur_ids[outliers_id_id]
        demdiff_filter_r[outliers_id] <- NA_real_
      } # End if there are outliers.
    } # End if there are cells in the current elevation band.
  } # End iterate on the elevation bands.
  
  cat(". . . Eleband SD filter: removed", outliers_poly_tot_n, "cells\n")
  
  gc()
  
  return(demdiff_filter_r)
  
}
