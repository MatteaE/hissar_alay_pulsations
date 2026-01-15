#!/usr/bin/env python

import sys
sys.path.insert(0, "/path/to/geocosicorr3d")

from geoCosiCorr3D.geoImageCorrelation.correlate import Correlate
from geoCosiCorr3D.geoCore.constants import *
from geoCosiCorr3D.georoutines.geo_utils import cRasterInfo
import argparse


parser = argparse.ArgumentParser(description='Call Cosi-CORR correlation on two orthoimages.')
parser.add_argument('image1', metavar='image1', type=str, nargs=1,
                    help='Path to the first image to correlate')
parser.add_argument('image2', metavar='image2', type=str, nargs=1,
                    help='Path to the second image to correlate')
parser.add_argument('outdir', metavar='outdir', type=str, nargs=1,
                    help='Path to the output directory')
args = parser.parse_args()


img1 = args.image1[0]
img2 = args.image2[0]
outdir = args.outdir[0]


cur_corr_config = {"correlator_name": "frequency",
               "correlator_params": {
                   "window_size": [64,64,64,64],
                     "step": 2 * [4],
                     "mask_th": 0.9,
                     "resampling": False,
                     "nb_iters": 4,
                     "grid": False
                     }
               }



corr_obj = Correlate(base_image_path=img1,
                     target_image_path=img2,
                     output_corr_path=outdir,
                     corr_config=cur_corr_config,
                     corr_show=False)
