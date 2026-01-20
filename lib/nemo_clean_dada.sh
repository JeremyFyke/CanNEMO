#!/bin/bash
# This script cleans DADA forcing files from the run's local database


set -e

# get iaf parameters
eval $(grep "iaf_loop_year=" ${SEQ_EXP_HOME}/../config/imsi_get_input_files.sh)
eval $(grep "iaf_year_offset=" ${SEQ_EXP_HOME}/../config/imsi_get_input_files.sh)

# get loop parameters
inner_loop_count=$(( number_of_model_internal_chunks / number_of_model_chunks ))
for index in $(seq 1 $inner_loop_count); do
  with_venv "$IMSI_VENV" imsi chunk-manager create-time-env-file from-index --start-time=$job_start_date --stop-time=$job_stop_date \
                  --chunk-size=$model_internal_chunk_size --loop-index=$index --prefix="inner_loop" --output-file="inner_loop_time_params"
  source inner_loop_time_params

  echo "Processing inner loop: $inner_loop_start_date to $inner_loop_stop_date"
  
  # if final chunk, delete all files in local database
  if [[ "$inner_loop_stop_date" == "$run_stop_date" ]] ; then
    for dbFile in ${RUNPATH}/*dada*.nc.* ; do
      release tmp.nc
      # check that it is not a history file or an RTD file
      if [[ $dbFile != "mc_"* ]] && [[ $dbFile != "sc_"* ]] ; then
        # delete file
        bFile=$(basename $dbFile)
        (access tmp.nc ${bFile%.nc*}.nc && delete tmp.nc) || ( echo "Could not delete $dbFile" && release tmp.nc )
      fi
    done
  else
    # if not the final chunk, then only delete files that are two years prior to the current year (if they exist) and any ic files

    # calculate forcing year minus 2
    # no matter the loop_year parameter, DADA files get labelled with the model year
    yearca=$(( inner_loop_start_year - run_start_year + 1 ))
    fym2=$(( yearca - 2 ))
    if [[ ! -z $iaf_loop_year ]] && [[ ! -z $iaf_year_offset ]] ; then
      # identify appropriate forcing year given loop and offsets
      yd=$(( iaf_loop_year - iaf_year_offset ))
      fym2=$(( iaf_year_offset + 1 + (yd+fym2-1)%yd ))
    fi
    fym2=$(echo ${fym2} | awk  '{printf "%04d",$1}')

    # get list of all forcing files
    # start by copying imsi_get_input_files (will be modified to identify only the relevant files)
    \cp ${WRK_DIR}/config/imsi_get_input_files.sh imsi_del_input_files.txt
    # delete all lines in that do not access a dada file
    sed -i '/access/!d; /dada/!d' imsi_del_input_files.txt
    # remove all NextYear and PreviousYear files from list (avoid duplication)
    sed -i '/NextYear\|PrevYear/d' imsi_del_input_files.txt

    # loop through each file remaining in the list of names
    while read lne ; do
      # get the name of the file to delete and delete if it is associated
      # with the current year minus 2
      fle=${lne/y\$\{forcing_year\}/y${fym2}}
      fle=${fle##* }
      if [[ "$fle" == *"dada_"* ]] && [[ "$fle" == *"_y${fym2}"* ]] ; then
        ( access tmp.nc $fle && delete tmp.nc && echo "Deleted $fle" ) || ( echo "Could not delete $fle" && release tmp.nc )
      fi
    done < imsi_del_input_files.txt 
  fi
done
