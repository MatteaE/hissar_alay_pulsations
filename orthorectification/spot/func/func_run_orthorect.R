# This function calls the CosiCorr orthorectification,
# then adds overviews to the output GeoTIFF.
# The overviews are not JPEG but TIFF, since the orthorectified
# scenes commonly have more than 255 levels and thus are stored as UInt16
# which is incompatible with JPEG.

func_run_orthorect <- function(paths,
                               param,
                               scene_info,
                               df_scene_rsm) {
  
  args <- c("./func/orthorectify_spot_single.py",
            "-o", paths$out_ortho_p,
            scene_info$sensor,
            scene_info$gsd,
            paths$scene_in_work_dir,
            paths$scene_procdir,
            paths$ref_dem_p,
            df_scene_rsm$rsm_iter_best_id)
  system2(param$python, args, stdout = param$stdout)
  
  
  # Add overviews.
  cmd  <- "gdaladdo"
  args <- c("--config", "COMPRESS_OVERVIEW", "LZW",
            "--config", "INTERLEAVE_OVERVIEW", "PIXEL",
            "-r", "average",
            paths$out_ortho_p,
            "4", "16")
  system2(cmd, args)
  
}
