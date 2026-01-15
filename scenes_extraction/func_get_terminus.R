# This function takes a single glacier
# polygon and a DEM and returns a circle
# polygon around the glacier's lowest point.

func_get_terminus <- function(gl_v,
                              dem_r) {
  
  
  gl_cells <- terra::extract(dem_r, gl_v, xy = T)
  
  circle_v <- gl_cells %>%
    `[`(which.min(.[,2]), 3:4) %>%
    vect(crs = "EPSG:32642",
         geom = c("x", "y")) %>%
    buffer(width = 50) %>%
    `$<-`(rgi_id, gl_v$rgi_id)
  
  return(circle_v)
  
}