# For each scene, find which glaciers are covered by it. We focus on a 10 m radius
# circle at the lowest point of each glacier outline, since we care about the
# terminus dynamics. Output is an RData file with a list, one item per scene,
# with the RGI ids covered by the scene.

# Algorithm:
# Load footprints gpkg, glaciers gpkg, and DEM
# For each glacier,
#   Extract its DEM values, find coordinates of the lowest point, buffer it by 10 m, rbind buffer to termini gpkg (use map() and a function taking a single outline and the DEM)
# Iterate on footprints gpkg: for each,
#   Intersect it with the glacier termini
#   Append this intersection to a list, one list item per scene, list items are also lists (with $scene_id matching the one from the footprints gpkg)
# Write the RData file with the list

# Setup environment -------------------------------------------------------------------------------
wd <- "/path/to/processing/directory"
setwd(wd)
library(magrittr)
library(purrr)
library(terra)
source("func_get_terminus.R")

footprints_v <- vect("/path/to/scene/footprints.gpkg")
glaciers_v   <- vect("/path/to/glaciers_outlines.gpkg")
dem_r        <- rast("/path/to/dem.tif")



# Compute vector of glacier terminus positions.
glaciers_n <- nrow(glaciers_v)
for (gl_id in 1:glaciers_n) {
  
  if (gl_id == 1) {
    
    termini_v <- func_get_terminus(glaciers_v[gl_id], dem_r)
    
  } else {
    
    termini_v <- rbind(termini_v, func_get_terminus(glaciers_v[gl_id], dem_r))
    
  }
}


# Intersect footprints with glacier termini.
scenes_glaciers_intersections_l <- list()
scenes_n <- nrow(footprints_v)
for (scene_id in 1:scenes_n) {
  
  cat(scene_id, "/", scenes_n, "\n")
  
  # rgi_id can have multiple ";"-separated ids, in case a glacier is an aggregation of multiple RGI polygons.
  scenes_glaciers_intersections_l[[scene_id]] <- terra::intersect(termini_v, footprints_v[scene_id])$rgi_id
  
}
  

save(scenes_glaciers_intersections_l, file = "scenes_glaciers_intersections_l.RData")
