# This function extracts the geotransform (and its inverse)
# from the GCP information of the GeoTiff, and stores it in the
# scene_info list.
# We go through a small Python script using the GDAL bindings.
# Then we invert the transform with the gdalraster package.
# The geotransform is explained here: https://gdal.org/en/latest/tutorials/geotransforms_tut.html

func_extract_geotransf <- function(paths,
                                   param,
                                   scene_info) {
  
  
  paths$geotransf_p <- file.path(paths$scene_in_work_dir, "SCENE01", "geotransf.txt")
  args <- c("func/gdal_get_geotransform.py",
            paths$raw_orig_p,
            paths$geotransf_p)
  system2(param$python, args)
  
  scene_info$geotransf     <- as.numeric(read.table(paths$geotransf_p))
  scene_info$geotransf_inv <- inv_geotransform(scene_info$geotransf)
  
  return(scene_info)
  
}
