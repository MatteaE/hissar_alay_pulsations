# This script xdem-coregisters SPOT 5 HRS DEMs to NASADEM reference, with RGI7.0 unstable mask.
dir_out_path=`realpath "/path/to/dems"`

target_dir=$dir_out_path/dem_v2/
output_dir=$dir_out_path/dem_v3/

mkdir -p $output_dir

ref_dem="/path/to/reference/dem"
unstable_gpkg="/path/to/unstable/outlines"


demlist=`ls $target_dir`

for demfile in $demlist
do
	
	echo "Processing $demfile..."
	python coreg.py $ref_dem $target_dir/$demfile $unstable_gpkg $output_dir/"${demfile%.*}_coreg.tif"
done
