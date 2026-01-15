# This script computes the footprint of all ortho scenes in the given directories.
# Output is stored as a GPKG with polygons, one entity/polygon per scene, with
# attributes such as date and sensor.
# Those polygons can then be intersected with glacier polygons to finally
# extract time series of orthoimages at glaciers of interest.

# Algorithm:
# Define directories of interest (a data.frame with path, sensor, character with regexp of name format)
# Walk through the directories of interest, for each scene:
#   Open it as rast()
#   Compute mask (!is.na)
#   Convert to polygon
#   Compute convex hull of polygon
#   Add to vector of footprints

# Setup environment -------------------------------------------------------------------------------
library(magrittr)
library(terra)
library(tidyterra)
wd <- "/path/to/working/directory"
setwd(wd)


# Define target directories with the orthoimages --------------------------------------------------
targets_df <- data.frame(paths = character(0),
                         sensor = character(0),
                         name_fmt = character(0))

# Add here the various sensors such as SPOT
targets_df <- rbind(targets_df, data.frame(paths = "/path/to/spot/orthophotos",
                                           sensor = "SPOT",
                                           name_fmt = "^[0-9]{4}-[0-9]{2}-[0-9]{2}_[0-9]{2}-[0-9]{2}-[0-9]{2}((_b1)|(_mosaic))?\\.tif$"))

tgt_n <- nrow(targets_df)


# Start processing --------------------------------------------------------------------------------
# Here we will store all output footprints.
out_l <- list()

# Loop on the target directories with orthoimages -------------------------------------------------
global_id <- 1
for (tgt_id in 1:tgt_n) {

  tgt_cur_p <- targets_df$paths[tgt_id]

  cat("\n", tgt_id, "/", tgt_n, "--", tgt_cur_p, "\n")

  tgt_cur_lf <- list.files(tgt_cur_p, pattern = targets_df$name_fmt[tgt_id])

  tgt_cur_n <- length(tgt_cur_lf)

  if (tgt_cur_n > 0) {

    # Loop on all orthoimages within the current target directory ---------------------------------
    for (tgt_cur_id in 1:tgt_cur_n) {

      cat("\r", tgt_cur_id, "/", tgt_cur_n)

      cur_f <- tgt_cur_lf[tgt_cur_id]
      cur_p <- file.path(tgt_cur_p, cur_f)
      cur_date <- substr(cur_f, 1, 10)

      
      # Compute footprints, remove holes from them (nodata inside a
      # footprint polygon - we prefer polygons without holes)
      cur_mask_v <- cur_p %>%
        rast %>%
        `>`(0) %>%
        subst(0, NA) %>%
        as.polygons
      
      cur_holes_v <- cur_mask_v %>%
        fillHoles(inverse = TRUE)
      
      cur_mask_v <- cur_mask_v %>%
        rbind(cur_holes_v) %>%
        aggregate %>%
        `$<-`(id, global_id) %>%
        `$<-`(date, cur_date) %>%
        `$<-`(sensor, targets_df$sensor[tgt_id]) %>%
        `$<-`(path, cur_p)
      

      out_l[[length(out_l)+1]] <- cur_mask_v

      global_id <- global_id + 1
      
    }
    
  } else {

    stop("no files found in ", tgt_cur_p, " -- please check paths!\n")

  }

}

out_v <- vect(out_l)

writeVector(out_v, "/path/to/scene/footprints.gpkg", overwrite = TRUE)



# Compute mask with number of scenes per 50 m pixel.
res_out <- 50
blueprint_r <- rast(resolution = res_out,
                    extent = ext(res_out*round(((ext(out_v)+100)[1:4]) / res_out)),
                    crs = "EPSG:32642",
                    vals = 0.0)
for (v_id in 1:nrow(out_v)) {
  cat(v_id, "/", nrow(out_v), "\n")
  out_r <- rasterize(out_v[v_id], blueprint_r, background = 0.0)
  blueprint_r <- blueprint_r + out_r
}
writeRaster(blueprint_r, "/path/to/scenes/number.tif", overwrite = TRUE)

