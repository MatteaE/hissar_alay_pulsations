# This function checks the data type of the raw SPOT images.
# It is almost always Byte (INT1U), but in some rare cases it can be Float32 (FLT4S)
# When it is Float32, sometimes values can be very low (below 1),
# and such low values can be problematic in the extraction of GCP patches
# during RSM refinement: low values are thrown to 65535 or so, messing up the correlation so that
# refinement actually fails to improve at any iteration.
# A workaround solution is to rescale those Float32 scenes
# so that they span [30,254] (instead of the observed [0,255]),
# then GCP patch production is safe.

func_check_datatype <- function(paths,
                                param) {
  

  # Algorithm:
  # Open IMAGERY.TIF as rast() and check data type of the first (and possibly only) band.
  # If it is different from "INT1U", then:
  # Make a copy of IMAGERY.TIF, to preserve geotransform
  # Unset geotransform of IMAGERY.TIF
  # Load again IMAGERY.TIF as rast()
  # Rescale it
  # Save it as IMAGERY.TIF, still with its data type
  # Restore geotransform
  # Remove temporary copy
  scene_datatype <- paths$raw_orig_p %>%
    rast %>%
    suppressWarnings %>%
    datatype
  
  if (scene_datatype[1] != "INT1U") {
    cat(". Scene data type is", scene_datatype[1], "instead of INT1U -- I rescale the values to [30,254]...\n")
    paths$raw_bkp_p <- file.path(paths$scene_in_work_dir, "SCENE01", "IMAGERY_bkp.TIF")
    file.copy(paths$raw_orig_p,
              paths$raw_bkp_p)
    cmd <- "gdal_edit.py"
    args <- c("-unsetgt",
              paths$raw_orig_p)
    system2(cmd, args, stdout = param$stdout, stderr = param$stdout)
    
    
    scene_rescaled_r <- paths$raw_orig_p %>%
      rast %>%
      stretch(minv = 30, maxv = 254, maxcell = 1e9) %>%
      classify(cbind(0, 1, 1), right = FALSE) %>%
      writeRaster(filename = paths$raw_orig_p,
                  overwrite = TRUE)
    
    # Restore geotransform.
    # NOTE: this needs gdalcopyproj.py, can be obtained from the Internet.
    args <- c("func/gdalcopyproj.py",
              paths$raw_bkp_p,
              paths$raw_orig_p)
    system2(param$python, args, stdout = param$stdout)
    
    # Cleanup.
    file.remove(paths$raw_bkp_p)
    
    cat(". Done.\n")
    
  } else {
    
    cat(". Scene data type is INT1U, continuing...\n")
    
  }
  
}
