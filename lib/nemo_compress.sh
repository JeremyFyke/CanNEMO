#!/bin/bash

set -e

# Compress stored history files

# only proceed if files will actually be kept!
if (( with_delhistFE==0 || with_dump_hist==1 )) && (( with_nc_compress>0 )) ; then
  echo "Compressing NEMO history files."
  # keep track of files that have been saved with compression and files that will be deleted if successful
  saved_list=
  compress_failed=0 # successful if compress_failed==0
  # loop through each saved file
  nemo_diag_file_suffix_list_array_save=($nemo_diag_file_suffix_list)
  #for sfx in $nemo_diag_file_suffix_list_array_save ; do
  for sfx in $nemo_diag_file_suffix_list ; do
    # loop through each stored file and attemp to compress using CDO
    fname=mc_${runid}_${job_start_year}_m01_${sfx}
    # overwrite original file if compression successful
    # otherwise, leave file as-is
    access $fname.lnk.nc $fname.nc na
    if [[ -e $fname.lnk.nc ]] ; then
      # compress history file
      ncks -L ${with_nc_compress} ${fname}.lnk.nc -O ${fname}.zip.nc || compress_failed=1
      if (( compress_failed==1 )) ; then
        echo "Compression failed for $fname"
        break
      else
        # save compressed file with new number
        save $fname.zip.nc ${fname}.nc || sabrt=1
        if (( sabrt!=0 )) ; then 
          # if saving failed, revert
          echo "Saving compressed files failed on ${fname}! Reverting."
          compress_failed=1
          break
        else
          # was successful; remove the local compressed file
          saved_list="${saved_list} ${fname}"
          release ${fname}.zip.nc
        fi
      fi
    else
      echo "Did not compress $fname"
    fi
  done
 
  # revert to original files if unsuccessful in compression stage
  if (( compress_failed==1 )) ; then
    # remove compressed files
    rm -f *.zip.nc
    # remove any saved files
    for sname in $saved_list ; do
      access lnk.nc ${sname}.nc
      delete lnk.nc
      release lnk.nc
    done
    echo "Compression failed."
    exit 10
  else
    if [[ -z $saved_list ]] ; then
      echo "No files compressed?!"
      exit 10
    fi
    # compression was successful and everything was saved
    # delete the original uncompressed files
    echo "Saved list: $saved_list"
    for sname in $saved_list ; do
      # remove existing file
      delete $sname.lnk.nc
      release $sname.lnk.nc
    done
  fi
fi
