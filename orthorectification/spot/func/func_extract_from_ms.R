# This function calls extraction of the first band from a multispectral SPOT raw image.
func_extract_from_ms <- function(paths,
                                 scene_info) {
  
  cat(". Extracting first band of MS scene...\n")
  
  # Extract first band - for all SPOT MS it is the least likely to be saturated.
  # We do not use terra::rast() because it does not like the non-standard
  # georeferencing of the IMAGERY.TIF grid.
  r <- system2("gdal_translate",
               c("-b", "1",
                 paths$raw_orig_p,
                 file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_new.TIF")),
               stdout = NULL)
  file.rename(file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_new.TIF"),
              paths$raw_orig_p)
  
}
