#########################################################
# nemo merge 1y script
# N. Lambert, Sept 2022
#
# Merge split-yearly files into a full 1y file, and save f
#
#########################################################

set -e

# ======================================================
# Make sure we have necessary variables from parent code
# ======================================================
is_defined $nemo_hist_file_suffix_list   || bail "nemo_merge_1h.sh: nemo_hist_file_suffix_list must be defined!"

# Set nemo dates - first and last calendar date YYYYMMDD determined from user input start/stop
start_date=$(printf "%04d%02d%02d" $job_start_YYYY $job_start_MM $job_start_DD)
stop_date=$(printf "%04d%02d%02d" $job_stop_YYYY $job_stop_MM $job_stop_DD)

# Access the history files (and add the mesh_grid)
nemo_hist_file_suffix_list_array_save=($nemo_hist_file_suffix_list $nemo_hist_file_1y_suffix_list)
n_suffix=${#nemo_hist_file_suffix_list_array_save[@]}
nemo_file_suffixes_array=()
nemo_file_freqs_array=()
for i in $(seq 0 $((n_suffix-1))); do
    fs=${nemo_hist_file_suffix_list_array_save[$i]}
    IFS='_' read -r freq param <<< $fs
    if [[ $freq =~ ^[0-9]+[hdmyt] ]]; then
        nemo_file_suffixes_array+=("$param")
        nemo_file_freqs_array+=("$freq")
    else
        echo "file list entry does not match required format {\$freq_\$suffix}; skipping: $a"
    fi
done

if (( with_delhistFE==0 || with_dump_hist==1 )) && (( with_nc_compress>0 )) ; then
  echo "Compressing history files in merge_1y"
  # if history files will be saved, compress as well as merge
  dflt="-4 -L ${with_nc_compress}"
else
  echo "NOT compressing history files in merge_1y"
  # otherwise, just merge
  dflt=""
fi

access nemo_hist_output ${model1}_nemo_hist na
nemo_hist_output_dir=${PWD}/nemo_hist_output

if [ -d ${nemo_hist_output_dir} ] ; then
  # Loop over the list of history files/freqs to concatenate and save
  for i in $(seq 0 $(($n_suffix-1))); do
     # Get the directory with the tiles, and extract them
     sfx=${nemo_file_suffixes_array[$i]}
     freq=${nemo_file_freqs_array[$i]}
     lsfx=$(echo "$sfx" | tr '[:upper:]' '[:lower:]')

     pfx=${runid}_${freq}_${start_date}_${stop_date}_$sfx
     cd ${nemo_hist_output_dir}
     # Merge chunked model run output, if necessary
     if (( number_of_model_internal_chunks > 1 )) ; then
        if [ $freq == "1ts" ] ; then  # skip the files (without temporal records)
           histfile=$(ls ${runid}_${freq}_*_${sfx}.nc | tail -n 1)
        else
           rm -f ${pfx}_merged
           ncrcat ${dflt} $(echo ${runid}_${freq}"_*_"$sfx".nc") ${pfx}_merged
           histfile=${pfx}_merged
        fi
     else
        histfile=${pfx}.nc
     fi

     save $histfile ${uxxx}_${runid}_${start_date}_${stop_date}_${freq}_$lsfx.nc
     cd $wrkdir
  done
  delete nemo_hist_output
fi
