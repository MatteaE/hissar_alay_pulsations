# This function filters TPs based on their distance
# to the raw image border and on a glacier mask.
# It returns a list with the GCPs and the indices of the bad TPs.

func_filter_tps <- function(paths,
                            param,
                            tps_df) {
  
  
  
  corr_win_mult   <- 2      # We take this as safety factor for the margin at the borders of the image
  corr_win_margin <- 64 * corr_win_mult
  
  ref_r <- rast(paths$ref_ortho_fine_p)
  raw_r <- suppressWarnings(rast(paths$raw_orig_p)) # rast will always complain that the grid is rotated, we know.
  
  
  # These below correspond exactly to the map coordinates computed by Cosi-Corr.
  gcps     <- cbind(xFromCol(ref_r, 1) + (tps_df$x1)*xres(ref_r),
                    yFromRow(ref_r, 1) - (tps_df$y1)*yres(ref_r))
  gcps_v <- vect(data.frame(x  = gcps[,1],
                            y  = gcps[,2],
                            id = 1:nrow(gcps)),
                 geom = c("x", "y"),
                 crs = "EPSG:32642")
  
  
  #### GCPs selection 1: which GCPs are close to the border of the raw image? ---------------------
  # We assume that the ref image always has data for us, so we only check the borders of the raw one.
  
  # We simply have to look at squares in pixel (TPs) coordinates.
  gcps_border_bad_ids <- which(((tps_df$x2 + corr_win_margin + 1) > ncol(raw_r)) |
                                 ((tps_df$x2 - corr_win_margin - 1) < 1) |
                                 ((tps_df$y2 + corr_win_margin + 1) > nrow(raw_r)) |
                                 ((tps_df$y2 - corr_win_margin - 1) < 1))
  
  
  
  #### GCPs selection 2: which GCPs are on RGI or rough terrain? ----------------------------------
  # Rough terrain:
  # Copernicus GLO30 %>%
  # bilinear UTM42 30 m %>%
  # slopes and max curvature, computed with SAGA (Zevenbergen and Thorne) %>%
  # thresholded at respectively 45 degrees and 0.01 %>%
  # vectorized.
  # cat(". Loading GCP masks...\n")
  rgi_mask_v          <- vect(paths$rgi_mask_p)
  rough_mask_v        <- vect(paths$terrain_mask_p)
  
  # cat(". Combining GCP masks...\n")
  terrain_mask_v      <- rbind(rgi_mask_v, rough_mask_v)
  
  # cat(". Masking GCPs...\n")
  gcps_stable_v       <- mask(gcps_v,
                              terrain_mask_v,
                              inverse = TRUE)
  gcps_terrain_bad_ids <- setdiff(1:nrow(gcps), gcps_stable_v$id)
  
  gcps_l <- list(gcps_v  = gcps_v,
                 ids_bad = sort(unique(c(gcps_border_bad_ids, gcps_terrain_bad_ids))))
  
  cat(". Discarding", length(gcps_l$ids_bad), "bad GCPs out of", nrow(gcps), "\n")
  
  return(gcps_l)
  
}
