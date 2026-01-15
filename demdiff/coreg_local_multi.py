#!/usr/bin/env python
# This script does DEM coregistration using xDEM, with unstable terrain mask.
# It takes a text file with a list of TBA DEMs and coregisters them all, overwriting in place.
# It expects an individual unstable terrain mask for each TBA DEM, which must be called:
# mask_<tba_dem.tif>.gpkg


import warnings
warnings.filterwarnings("ignore", message=".*The 'nopython' keyword.*") # Filter out stupid numba warnings at startup.

import geoutils as gu
import numpy as np
import argparse
from os import path

import xdem
from xdem import coreg

parser = argparse.ArgumentParser(description='Coregister two DEMs using xdem.')
parser.add_argument('ref_path', metavar='ref_path', type=str, nargs=1,
                    help='Path to the reference DEM')
parser.add_argument('tba_listpath', metavar='tba_listpath', type=str, nargs=1,
                    help='Path to a text file with the paths of all the DEMs to be coregistered to the reference one')
args = parser.parse_args()

tba_listfile = open(args.tba_listpath[0], "r")
tba_list = tba_listfile.read().splitlines()
tba_n = len(tba_list)

# Load the reference DEM
ref_dem = xdem.DEM(args.ref_path[0])

# Coregistration pipeline as suggested by https://xdem.readthedocs.io/en/latest/coregistration.html
pipeline = coreg.NuthKaab() + coreg.Deramp(poly_order=1) + coreg.VerticalShift(vshift_reduc_func=np.nanmedian)

for tba_id in range(tba_n):

    tba_dem = xdem.DEM(tba_list[tba_id])
 
    
    # Load unstable terrain.
    head_tail = path.split(tba_list[tba_id])
    print("Loading unstable terrain from " + "mask_" + head_tail[1] + ".gpkg")
    unstable_outlines = gu.Vector(head_tail[0] + "/mask_" + head_tail[1] + ".gpkg")

    # This is a boolean numpy 2D array. Note the bitwise not (~) symbol
    # print("Creating inlier mask...")
    inlier_mask = ~unstable_outlines.create_mask(ref_dem)

    # Apply the transformation matrix to the data (or any other data)
    # print("Fitting and applying coregistration pipeline...")
    aligned_dem = pipeline.fit_and_apply(ref_dem, tba_dem, inlier_mask)

    # Write aligned DEM.
    # print("Writing output...")
    #aligned_dem.save(args.out_path[0])
    aligned_dem.save(tba_list[tba_id])


# print("All done.")
