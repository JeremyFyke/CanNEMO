#########################################################
# 
# N. Lambert, June 2026
#
# Unpack the NEMO output file, e.i., from one NEMO bundle to individual files
#
#########################################################

set -e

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

access nemo_hist_output ${model1}_nemo_hist na
nemo_hist_output_dir=${PWD}/nemo_hist_output

if [ -d ${nemo_hist_output_dir} ] ; then
  cd ${nemo_hist_output_dir}
  # Loop over the list of history files/freqs to save
  for i in $(seq 0 $(($n_suffix-1))); do
     # Get the directory with the tiles, and extract them
     sfx=${nemo_file_suffixes_array[$i]}
     lsfx=$(echo "$sfx" | tr '[:upper:]' '[:lower:]')
     freq=${nemo_file_freqs_array[$i]}

     hist_files=${runid}_*_${freq}_${sfx}.nc
     if compgen -G "$hist_files" > /dev/null ; then
        for file in $hist_files ; do
            save $file ${uxxx}_${file/$sfx/$lsfx}
            release $file
        done
     fi

  done
  cd $wrkdir
  delete nemo_hist_output
fi
