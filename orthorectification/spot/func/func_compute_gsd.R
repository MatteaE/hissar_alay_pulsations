# This function computes the GSD of the scene.
func_compute_gsd <- function(paths,
                             scene_info) {
  
  if (scene_info$sensor == "Spot5") {
    if (basename(paths$subdir1) == "ms") {gsd <- 10} else {gsd <- 5}
  } else {
    if (basename(paths$subdir1) == "ms") {gsd <- 20} else {gsd <- 10}
  }
  
  return(gsd)
  
}
