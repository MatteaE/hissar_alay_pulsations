# This function takes an orthorectified image (from e.g. mapproject) and an ECEF transform file
# with a translation matrix (created by image_align) and applies the corresponding shift
# (in UTM coordinates) to the orthorectified image extent.
# We call it in order to coregister an orthorectified image to
# a reference, using the (accurate) transform of NASA ASP but without resampling (image_align
# can only do bilinear resample, losing sharpness).

func_apply_transform <- function(ortho_p,
                                 transf_mat_p,
                                 dem_p,
                                 out_p) {
  
  ortho <- rast(ortho_p)
  transform_mat <- read.table(transf_mat_p)
  transform_offsets <- transform_mat[1:3,4]
  dem <- rast(dem_p)
  
  ext_in <- ext(ortho)
  corners_in <- cbind(ext_in[c(1,2,2,1)], ext_in[c(3,3,4,4)])
  ortho_crs <- crs(ortho)
  dem_crs <- crs(dem)
  corners_demcrs <- project(corners_in, ortho_crs, dem_crs)
  corners_z <- extract(dem, corners_demcrs, method = "bilinear")[,1]
  
  corners_sf <- st_sfc(st_multipoint(x = cbind(corners_in, corners_z), dim = "XYZ"), crs = ortho_crs)
  corners_sf_ecef <- st_transform(corners_sf, "EPSG:4978")
  cse_coords <- st_coordinates(corners_sf_ecef)[,1:3]
  cse_coords_translated <- cse_coords + rep(transform_offsets, each = 4) # Here we apply the ECEF transform.
  
  corners_sf_ecef_new <- st_sfc(st_multipoint(x = cse_coords_translated, dim = "XYZ"), crs = "EPSG:4978")
  corners_sf_new <- st_transform(corners_sf_ecef_new, ortho_crs)
  csn_coords <- st_coordinates(corners_sf_new)[,1:3]
  
  # Compute new extent. We take the mean of each pair of coordinates
  # of the new points since they can be slightly different (mm-scale)
  # since the ECEF transform is not strictly planimetric.
  # E.g. we compute xmin as the mean of the x coordinates
  # of the two new NW and SW corners.
  ext_out <- ext(0.5*(csn_coords[1,1] + csn_coords[4,1]), 0.5*(csn_coords[2,1] + csn_coords[3,1]),
                 0.5*(csn_coords[1,2] + csn_coords[2,2]), 0.5*(csn_coords[3,2] + csn_coords[4,2]))
  
  ext(ortho) <- ext_out
  writeRaster(ortho, out_p)
  
}
