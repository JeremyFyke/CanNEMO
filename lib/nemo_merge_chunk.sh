#########################################################
# 
# N. Lambert, Sept 2022
#
# Merge chunk files in a full file
# 
#########################################################

set -e

# ======================================================
# Make sure we have necessary variables from parent code
# ======================================================
is_defined $nemo_hist_file_suffix_list   || bail "nemo_merge_chunk.sh: nemo_hist_file_suffix_list must be defined!"

# Set nemo dates - first and last calendar date YYYYMMDD determined from user input start/stop
start_date=${job_start_YYYY}${job_start_MM}${job_start_DD}
stop_date=${job_stop_YYYY}${job_stop_MM}${job_stop_DD}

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
  echo "Compressing history files in nemo_merge_chunk"
  # if history files will be saved, compress as well as merge
  dflt="-4 -L ${with_nc_compress}"
else
  echo "NOT compressing history files in nemo_merge_chunk"
  # otherwise, just merge
  dflt=""
fi

access nemo_hist_output ${model1}_nemo_hist na
nemo_hist_output_dir=${PWD}/nemo_hist_output

if [ -d ${nemo_hist_output_dir} ] ; then
  cd ${nemo_hist_output_dir}
  # Loop over the list of history files/freqs to concatenate
  for i in $(seq 0 $(($n_suffix-1))); do
     # Get the directory with the tiles, and extract them
     sfx=${nemo_file_suffixes_array[$i]}
     freq=${nemo_file_freqs_array[$i]}

     pfx=${runid}_${start_date}_${stop_date}_${freq}_$sfx
     hist_files=${runid}_${freq}_*_${sfx}.nc
     #skip the following if the final product already exists
     if compgen -G "$hist_files" > /dev/null && [[ ! -s ${pfx}.nc ]] ; then
        # Merge chunked model run output, if necessary
        if (( number_of_model_internal_chunks > number_of_model_chunks )) ; then
           rm -f ${pfx}_merged
           if [ $freq == "1ts" ] ; then  # without temporal records, keep only the last one
              mv $(ls ${hist_files} | tail -n 1) ${pfx}_merged
           else
              ncrcat ${dflt} ${hist_files} ${pfx}_merged
              rm ${hist_files}
           fi
           mv ${pfx}_merged ${pfx}.nc
        elif [ -n "$dflt" ] ; then
           # Deflate non-chunked model output, if compression is set
           ncks ${dflt} ${runid}_${freq}_${start_date}_${stop_date}_${sfx}.nc -O ${pfx}.nc
        else
           mv ${runid}_${freq}_${start_date}_${stop_date}_${sfx}.nc ${pfx}.nc
        fi
     fi

  done
  cd $wrkdir
  release nemo_hist_output
fi
