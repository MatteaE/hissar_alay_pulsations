# This function writes a table of TPs and produces plots of
# the corresponding GCPs on both the reference and raw images.
# It returns the path to the text file with the points to be fed to geoCosiCorr3D.

func_write_plot_gcps <- function(paths,
                                 scene_info,
                                 gcps_v,
                                 gcps_cat_l,
                                 tps_df) {
  
  ref_r <- rast(paths$ref_ortho_fine_p)
  
  # We need to make a copy of the raw SPOT removing the rotated georef,
  # otherwise we cannot plot it (rast() refuses to read its data).
  paths$raw_nogeoref_p <- paths$raw_orig_p %>%
    file_path_sans_ext %>%
    paste0("_nogeoref.tif")
  file.copy(paths$raw_orig_p, paths$raw_nogeoref_p)
  
  system2("gdal_edit.py",
          args = c("-unsetgt", paths$raw_nogeoref_p),
          stdout = NULL,
          stderr = NULL)
  raw_r <- suppressWarnings(rast(paths$raw_nogeoref_p, lyrs = 1)) # Only first layer in case there are several.
  crs(raw_r) <- ""
  ext(raw_r) <- ext(0, ncol(raw_r), 0, nrow(raw_r))
  
  
  gcps_keep_v   <- gcps_v[gcps_cat_l$ids_keep]
  gcps_bad_v    <- gcps_v[gcps_cat_l$ids_bad]
  gcps_excess_v <- gcps_v[gcps_cat_l$ids_excess]
  
  
  # Plot reference orthoimage with selected and discarded tie points.
  # We also plot a polygon with the (actual) footprint of the SPOT scene.
  cat(". Plotting reference...\n")
  pl_ref <- ggplot() +
    geom_spatraster(data = stretch(ref_r, histeq = TRUE),
                    maxcell = 2e6) +
    geom_spatvector(data = scene_info$raw_footprint_v, color = "#0000FF", fill = NA, linewidth = 3) +
    scale_fill_gradient(low = "#000000", high = "#FFFFFF", na.value = "#00000000",
                        oob = scales::squish,
                        guide = "none") +
    geom_spatvector(data = gcps_bad_v, color = "red", shape = 4, size = 7, stroke = 1.5) +
    geom_spatvector(data = gcps_excess_v, color = "yellow", shape = 4, size = 7, stroke = 1.5, alpha = 0.5) +
    geom_spatvector(data = gcps_keep_v, color = "green", shape = 3, size = 10, stroke = 3) +
    coord_sf(datum = "EPSG:32642", expand = FALSE) +
    theme_void() +
    theme(plot.margin = margin(0,0,0,0))
  ggsave(filename = file.path(paths$scene_procdir, "ref.jpg"), plot = pl_ref, width = 20, height = 20 * nrow(ref_r) / ncol(ref_r))
  
  
  
  # Same plot but for the raw image (using pixel coordinates).
  # Plotting a SpatRaster assumes its y coordinate increases towards N,
  # but instead the pixel coordinates start at (0,0) at the top-left corner.
  # So we flip the tps_df vertically.
  tps_flip_df <- tps_df
  tps_flip_df$y2    <- nrow(raw_r) - tps_flip_df$y2
  tps_raw_keep_df   <- tps_flip_df[gcps_cat_l$ids_keep,]
  tps_raw_excess_df <- tps_flip_df[gcps_cat_l$ids_excess,]
  tps_raw_bad_df    <- tps_flip_df[gcps_cat_l$ids_bad,]
  
  cat(". Plotting raw SPOT...\n")
  pl_raw <- ggplot() +
    geom_spatraster(data = stretch(raw_r, histeq = TRUE),
                    maxcell = 2e6) +
    scale_fill_gradient(low = "#000000", high = "#FFFFFF", na.value = "#00000000",
                        oob = scales::squish,
                        guide = "none") +
    geom_point(data = tps_raw_bad_df, aes(x = x2, y = y2), color = "red", shape = 4, size = 7, stroke = 1.5) +
    {if (length(gcps_cat_l$ids_excess) > 0) geom_point(data = tps_raw_excess_df, aes(x = x2, y = y2), color = "yellow", shape = 4, size = 7, stroke = 1.5)} +
    geom_point(data = tps_raw_keep_df, aes(x = x2, y = y2), color = "green", shape = 3, size = 10, stroke = 3) +
    coord_equal(expand = FALSE) +
    scale_x_continuous(#limits = c(min(df_raw$x - margin_px), max(df_raw$x + margin_px)), # Zoom in on the GCPs area only. 
      expand = expansion(0,0)) +
    scale_y_continuous(#limits = c(min(df_raw$y - margin_px), max(df_raw$y + margin_px)), # Zoom in on the GCPs area only. 
      expand = expansion(0,0)) +
    theme_void() +
    theme(plot.margin = margin(0,0,0,0))
  ggsave(filename = file.path(paths$scene_procdir, "raw.jpg"), plot = pl_raw, width = 20, height = 20 * nrow(raw_r) / ncol(raw_r))
  
  
  # Save file for Cosi-Corr input.
  tps_final_df <- tps_df[gcps_cat_l$ids_keep,] # Not the flipped one, that was only for the plot.
  tps_final_p  <- file.path(paths$scene_procdir, "tps_final.txt")
  write.table(tps_final_df,
              file = tps_final_p,
              quote = F,
              col.names = F,
              row.names = F,
              sep = "\t")
  
  return(tps_final_p)
  
}
