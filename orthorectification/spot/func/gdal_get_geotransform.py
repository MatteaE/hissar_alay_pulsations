#!/usr/bin/env python
# This script extracts the geotransform from a raster with GCPs.

from osgeo import gdal
import os.path
import argparse


parser = argparse.ArgumentParser(description='Retrieve geotransform from raster with GCPs')
parser.add_argument('raster_path', metavar='raster_path', type=str, nargs=1,
                    help='Path to the file of the raster grid')
parser.add_argument('out_path', metavar='out_path', type=str, nargs=1,
                    help='Path to the output text file with the geotransform')
args = parser.parse_args()

raster_path = os.path.abspath(args.raster_path[0])
out_path = os.path.abspath(args.out_path[0])


im = gdal.Open(raster_path)

geotransf = gdal.GCPsToGeoTransform(im.GetGCPs())

with open(out_path, 'w') as out:
    out.write('\t'.join([str(val) for val in geotransf]) + '\n')
