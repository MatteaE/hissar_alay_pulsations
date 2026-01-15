#!/usr/bin/env python
# This script does DEM coregistration using xDEM, with unstable terrain mask.
# It crops the reference DEM to a little more than the extent of the TBA DEM,
# to speed up processing.

import warnings
warnings.filterwarnings("ignore", message=".*The 'nopython' keyword.*") # Filter out stupid numba warnings at startup.

import geoutils as gu
import numpy as np
import argparse

import xdem
from xdem import coreg

print("Performing coregistration...")

parser = argparse.ArgumentParser(description='Coregister two DEMs using xdem.')
parser.add_argument('ref_path', metavar='ref_path', type=str, nargs=1,
                    help='Path to the reference DEM')
parser.add_argument('tba_path', metavar='tba_path', type=str, nargs=1,
                    help='Path to the DEM that should be coregistered')
parser.add_argument('unstable_path', metavar='unstable_path', type=str, nargs=1,
                    help='Path to a shapefile of unstable ground')
parser.add_argument('out_path', metavar='out_path', type=str, nargs=1,
                    help='Output file path')
args = parser.parse_args()

# Load the data using xdem and geoutils (could be with rasterio and geopandas instead)
print("Loading input data...")

# Load the reference DEM
ref_dem = xdem.DEM(args.ref_path[0])
# Load the DEM to be aligned
tba_dem = xdem.DEM(args.tba_path[0])
# Load glacier outlines from RGI 7.0. This will act as the unstable ground.
unstable_outlines = gu.Vector(args.unstable_path[0])

# Crop the reference DEM, to speed up processing and save memory.
# We leave a collar of 1 km on all sides.
print("Cropping reference DEM...")
ext_crop = [sum(x) for x in zip(tba_dem.bounds, (-1000,-1000,1000,1000))]
ref_dem_crop = ref_dem.crop(ext_crop, mode='match_pixel', inplace=False)

# This is a boolean numpy 2D array. Note the bitwise not (~) symbol
print("Creating inlier mask...")
inlier_mask = ~unstable_outlines.create_mask(ref_dem_crop)

# Coregistration pipeline as suggested by https://xdem.readthedocs.io/en/latest/coregistration.html
pipeline = coreg.NuthKaab() + coreg.Deramp(poly_order=1) + coreg.VerticalShift(vshift_reduc_func=np.nanmedian)

# Fit pipeline to data and apply it.
print("Fitting and applying coregistration pipeline...")
aligned_dem = pipeline.fit_and_apply(ref_dem_crop, tba_dem, inlier_mask)

# Write aligned DEM.
print("Writing output...")
aligned_dem.save(args.out_path[0])


print("All done.")
