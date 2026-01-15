# This code is sourced by the main script.
# It sets the modules, base paths, and options.

# Load modules and function definitions.
library(gdalraster) # To deal with GCPs and geotransform
library(gdalUtilities)
library(ggplot2)
library(magrittr)
library(matrixStats)
library(terra)
library(tidyterra)
library(tools)
"func/" %>%
  list.files(pattern = "^func_.+\\R$") %>%
  file.path("func/", .) %>%
  sapply(source)


paths$work_proc_dir <- file.path(paths$work_dir, "proc")
# unlink(paths$work_proc_dir, recursive = TRUE)
dir.create(paths$work_proc_dir)

paths$target_dir  <- file.path(paths$basepath, "path/to/target/directory/") # Directory to be processed, with ms/ and pan/.

paths$output_dir    <- file.path(paths$basepath, "path/to/output/directory/")
dir.create(paths$output_dir)

# Set variables dependent on machine.
env_path      <- Sys.getenv("PATH")
env_ld_path   <- Sys.getenv("LD_LIBRARY_PATH")

# Desktop PC
Sys.setenv("PATH" = paste0(env_path, ":/path/to/stereo/pipeline"))
Sys.setenv("LD_LIBRARY_PATH" = paste0(env_ld_path, ":/path/to/geocosicorr3d/lib")) 
param$threads_n <- 32
  


param$python            <- "python3.10"
param$skip_to_next_logi <- FALSE # This flag will be set to TRUE whenever there is a fatal problem with the processing of the current scene.

# Reference data: unstable mask (to filter GCPs), mask of higmh slopes and max curvatures, ortho and DEM.
paths$rgi_mask_p     <- file.path(paths$basepath, "path/to/glacier/outlines")
paths$terrain_mask_p <- file.path(paths$basepath, "path/to/rough-terrain/mask")     # No rough-terrain filtering of TPs.
paths$ref_ortho_p    <- file.path(paths$basepath, "path/to/reference/orthoimage")
paths$ref_dem_p      <- file.path(paths$basepath, "path/to/reference/dem")


# Path to the output CSV file with the orthorectification summary of all scenes.
paths$info_out_p <- file.path(paths$output_dir, "orthorectification_summary.csv")


# Path to the directory where we will copy all failed scenes (both their data and proc dir).
paths$failed_p <- file.path(paths$output_dir, "failed")
dir.create(paths$failed_p)



#### Set numerical parameters for TPs and GCPs ----------------------------------------------------
# We want to have enough points in case of problematic
# scenes, but not so many points that the processing
# becomes too slow. So we use more points in case of
# a lower-resolution scene.
# We set the target number of interest points PER TILE (1024x1024).
# npoints per tile in case of scene_info$gsd == 5, 10, 20, respectively.
param$ipfind_npoints_all <- c("5"  =  1250,
                              "10" =  5000,
                              "20" =  20000) 

# Initial threshold for ipmatch.
# In case it is found to be too low (none or too
# few TPs found), it is iteratively doubled.
param$ipmatch_threshold_base <- 5

# If the ipmatch threshold is pushed above this value, stop or give warnings.
param$ipmatch_threshold_max  <- 100

# Number of RANSAC iterations.
# More than 100k is not so useful.
param$ransac_iterations_n <- 1e5

# Minimum number of TPs to accept before filtering - if fewer, redo RANSAC with higher inlier threshold.
param$min_tps1  <- 50

# Absolute minimum number of GCPs to accept after filtering - if there are fewer and the RANSAC threshold hits the limit, we stop.
param$min_tps2  <- 10

# If there are this many good GCPs, we accept the GCPs set even if the convex hull
# does not cover its required fraction of the scene area.
param$max_tps <- 1000

# Select max this many GCPs to be optimized by CosiCORR
param$target_gcps <- 50

# Area of a scene in km2, useful to evaluate the area of the convex hull of GCPs.
param$scene_area <- 3600

# Minimum threshold fraction of areal coverage by the convex hull of GCPs to accept the GCPs.
param$gcps_coverage_th <- 0.8

# Print stdout of called tools (image_align, ipfind, ipmatch, cosicorr_refinement.py) or not.
param$verbose_logi <- TRUE


if (param$verbose_logi) {
  param$stdout <- ""
} else {
  param$stdout <- NULL
}
