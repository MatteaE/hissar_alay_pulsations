# This function computes the area covered by GCPs.
# This area is used to decide whether the GCP distribution and coverage
# is good enough.
# type is either "convhull" or "circles":
# the former uses the convex hull of points,
# the latter uses a circular buffer around the points.
# The buffer has a base radius of 5 km and
# it is scaled by sqrt(gcps_n).
# The buffer method is useful to penalize situations where the points are clustered
# in several areas (there, convex hull is large, but point representativity is not).

func_compute_gcps_area <- function(scene_info,
                                   gcps_v,
                                   type) {
  
  if (type == "convhull") {
    
    area_out <- gcps_v %>%
      convHull %>%
      expanse(unit = "km")  
    
  } else {
    
    gcps_n   <- nrow(gcps_v)
    
    buffer_radius <- 5000 * sqrt(50 / gcps_n)
    
    area_out <- gcps_v %>%
      buffer(width = buffer_radius) %>%
      intersect(scene_info$raw_footprint_v) %>%
      aggregate %>%
      expanse(unit = "km")
      
  }
  
  return(area_out)
  
}
