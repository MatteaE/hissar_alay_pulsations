# This function selects a given number of GCPs based on distance.
# It picks the first point randomly (but reproducibly), then the second
# GCP is the one farthest away from the first, the third maximizes average
# distance from the first two, and so on. This yields a large and uniform
# spatial coverage of the GCPs.
# The distance matrix is computed just once.

func_select_gcps <- function(param,
                             gcps_l) {
  
  gcps_good_ids <- setdiff(1:length(gcps_l$gcps_v), gcps_l$ids_bad)
  gcps_good_v <- gcps_l$gcps_v[gcps_good_ids]
  gcps_good_n <- length(gcps_good_ids)
  
  cat(". There are", gcps_good_n, "GCPs available;", param$target_gcps, "are wanted...\n")
  
  if (gcps_good_n > param$target_gcps) {
    
    cat(". Computing GCPs distance matrix...\n")
    dist_all <- terra::distance(gcps_good_v)
    dist_all_mat <- as(dist_all, "matrix")
    
    set.seed(1)
    ids_keep <- sample(1:gcps_good_n, 1, replace = FALSE)
    
    # We also take the 2nd gcp manually before the loop,
    # to avoid selecting a single column from the distance
    # matrix later (else there is a type error).
    id_p2 <- which.max(dist_all_mat[,ids_keep])
    ids_keep <- c(ids_keep, id_p2)
    
    cat(". Selecting GCPs based on distance...\n")
    for (id_cur in 3:param$target_gcps) {
      
      # For each gcp, compute average distance to the set of points selected so far.
      # We will select the gcp for which this distance is highest.
      mat_ids_keep                     <- dist_all_mat[,ids_keep]
      mat_ids_keep_rowMins             <- rowMins(mat_ids_keep)
      vec_gcp_available_logi           <- rep(1, gcps_good_n)
      vec_gcp_available_logi[ids_keep] <- 0
      mat_ids_keep_rowMins_available   <- mat_ids_keep_rowMins * vec_gcp_available_logi
      
      id_next <- which.max(mat_ids_keep_rowMins_available)
      
      ids_keep <- c(ids_keep, id_next)
    }
    
    ids_keep_global   <- gcps_good_ids[ids_keep]
    ids_excess_global <- gcps_good_ids[-ids_keep]
    
    # else: we did not have to select GCPs, they were already few enough.
  } else {
    ids_keep_global   <- gcps_good_ids
    ids_excess_global <- integer(0)
  }
  
  gcps_cat_l <- list(ids_keep = ids_keep_global,
                     ids_excess = ids_excess_global,
                     ids_bad =  gcps_l$ids_bad)
  
  return(gcps_cat_l)
  
}
