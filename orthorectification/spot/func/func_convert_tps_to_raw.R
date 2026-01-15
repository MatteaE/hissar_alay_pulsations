# This function converts tie points from the pixel coordinates of the UTM SPOT
# to the pixel coordinates of the original rotated raw SPOT scene.
# It goes through the geographic coordinates of the TPs, which
# are easily computed for the UTM SPOT, and for the raw SPOT can
# be computed from its (inverse) geotransform.

func_convert_tps_to_raw <- function(paths,
                                    scene_info) {
  
  
  raw_utm_r <- rast(paths$raw_utm_p)
  
  tps1_df        <- read.table(paths$tps_file_text_p, header = F)
  names(tps1_df) <- c("x1", "y1", "x2", "y2")
  
  tps_xy_32642 <- cbind(xFromCol(raw_utm_r, 1) + (tps1_df$x2)*xres(raw_utm_r),
                        yFromRow(raw_utm_r, 1) - (tps1_df$y2)*yres(raw_utm_r))
  
  tps_lonlat <- project(tps_xy_32642,
                        from = "EPSG:32642",
                        to = "EPSG:4326")
  
  
  x_col <- scene_info$geotransf_inv[1] + tps_lonlat[,1] * scene_info$geotransf_inv[2] + tps_lonlat[,2] * scene_info$geotransf_inv[3]
  y_col <- scene_info$geotransf_inv[4] + tps_lonlat[,1] * scene_info$geotransf_inv[5] + tps_lonlat[,2] * scene_info$geotransf_inv[6]
  tps_px_raw <- cbind(x_col, y_col)
  
  
  
  tps2_df <- cbind(tps1_df[,c(1,2)], tps_px_raw)
  names(tps2_df) <- c("x1", "y1", "x2", "y2")
  
  return(tps2_df)
  
}
