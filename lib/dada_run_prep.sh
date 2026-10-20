#!/bin/bash

set -e
# execute the DADA ocean forcing preparation

# functions to get appropriate years for the file name
fileYear () {
  # the year in the filename corresponding to the model time
  echo $1 | awk  '{printf "%04d",$1}'
}
forcingYear() {
  # the year associated with the forcing file
  # source imsi_get_dada.sh
  if [[ -z $iaf_loop_year ]] || [[ -z $iaf_year_offset ]] ; then 
    # if no offsets, then just use year
    echo $( fileYear $1)
  else
    # identify appropriate forcing year given loop and offsets
    yearca=$(( $1 - iaf_year_offset ))
    yd=$((iaf_loop_year-iaf_year_offset))
    fyl=$(( iaf_year_offset + 1 + ((yearca - 1)%yd + yd)%yd ))
    echo ${fyl} | awk  '{printf "%04d",$1}'
  fi
}

# make RUNPATH directory if not already available
mkdir -p $RUNPATH
ln -sf $RUNPATH RUNPATH

# get copy of the domain.cfg file (from imsi_get_input_files)
sed '/domain_cfg\|dada_bdy\|dada_ic_template/!d' ${WRK_DIR}/config/imsi_get_input_files.sh > imsi_get_domain.sh
source imsi_get_domain.sh

# again copy imsi_get_input_files and only keep the DADA + iaf_offset export statements
sed '/dada\|DADA\|iaf_/!d; /=/!d' ${WRK_DIR}/config/imsi_get_input_files.sh > imsi_get_dada.sh
set -a # export variables to be used for envsubst later
source imsi_get_dada.sh
set +a

# get the experiment name (will determine what files to generate)
expname=$(grep experiment_name ${WRK_DIR}/imsi_configuration_*.yaml) 
EXPNAME=${expname#*:} # remove the pre-amble and only save the name

# Inner loop
inner_loop_count=$(( number_of_model_internal_chunks / number_of_model_chunks ))
for index in $(seq 1 $inner_loop_count); do
  with_venv "$IMSI_VENV" imsi chunk-manager create-time-env-file from-index --start-time=$job_start_date --stop-time=$job_stop_date \
                    --chunk-size=$model_internal_chunk_size --loop-index=$index --prefix="inner_loop" --output-file="inner_loop_time_params"
  source inner_loop_time_params
  
  echo "Processing inner loop: $inner_loop_start_date to $inner_loop_stop_date"
  
  # years spanned by this loop (+/-1)
  year1=$(( inner_loop_start_year - 1 ))
  if [[ "$inner_loop_start_year" == "$run_start_year" ]] ; then
    # avoid case where the first year is the same as the looping year (don't want previous year's forcing)
    if [[ "$year1" == "$iaf_year_offset" ]] || [[ "$year1" == "$dada_year_offset" ]] ; then
      year1=$inner_loop_start_year
    fi
  fi
  year2=$(( inner_loop_stop_year + 1 ))

  # set time params needed for accessing files. Consider replacing with consistent
  # timers (e.g. inner_loop_start). Interface like this maybe should be defined in
  # shell parameters.
  nemo_year=${inner_loop_start_YYYY} 

  # Sourcing this file will populate variables relying on "inner loop" timers, set directly above
  # Notably $model and $model_rs 

  # set appropriate T/S variables
  if [[ "$dada_parent_path" == *"CMIP6/CCCma/CCCma/"* ]] ; then
    tvar_in='thetao' ; svar_in='so'
    convertT2teos10=1
    convertS2teos10=1
  else
    tvar_in='bigthetao/tavg-ol-hxy-sea' ; svar_in='so/tavg-ol-hxy-sea'
  fi
  source ${WRK_DIR}/config/shell_parameters

  # copy remapping JSON file locally and replace variables
  if [[ -z ${dada_year_offset} ]] ; then export dada_year_offset=null ; fi
  if [[ -z ${dada_loop_year} ]] ; then export dada_loop_year=null ; fi
  export dada_ic_min1=$(( $dada_ic_month - 1 ))
  export dada_freq_chunks=$(echo ${model_chunk_size} |tr -d [A-Z][a-z])
  envsubst < ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.json > remap_canesm.json
  if [[ "${CanNEMO_CONFIG}" == *"CMOC"* ]] ; then
    envsubst < ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/${dada_bgc_json} > remap_bgc.json # set file name from yaml to allow flexibility?
  fi

  # TODO: environment variable names may/will have changed and may not be accessible
  # TODO: is there a better way to loop through the years instead of re-looping for each file type???

  # initial conditions (if not CanTODS OMIP simulation)
  if [[ $inner_loop_start_date == $run_start_date ]] && [[ "$EXPNAME" != *"CanTODS"*"OMIP"* ]] ; then
    if [[ $ocean_from_initialization == "on" ]] ; then
      # Start from rest
      # attempt to access files in database in case they already exist
      access dada_ic_ts.nc dada_ic_ts.nc na
      if [[ -L dada_ic_ts.nc && -e dada_ic_ts.nc ]] ; then
        # do not generate new physical IC since it is available
        inDB=1
        echo "IC Already in DB" > ic_status
        release dada_ic_ts.nc  # release links
      else
        # generate new files since at least one is not available
        # remap to a template rather than the domain because eORCA grids have an extra row in the y-direction
        inDB=0
        release dada_ic_ts.nc  # release links in case one of the files exist
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -o dada_ic_ts.nc -y ${dada_ic_year} -t 0 -m dada_ic_template.nc -z $tvar_in -z $svar_in > ic_status
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -o dada_ic_ice.nc -y ${dada_ic_year} -t -100 -m dada_ic_template.nc >> ic_status
      fi
      if [[ "${CanNEMO_CONFIG}" == *"CMOC"* ]] ; then
        dim=$(awk '{printf "%02d",$dada_ic_month}')
        dim2=$(( dada_ic_month - 1 ))
        if [[ "${dim2}" == 0 ]] ; then
          dim2=12 ; diy2=$((dada_ic_year-1))
        else
          diy2=$dada_ic_year
        fi
        dim2s=$(awk '{printf "%02d",$dim2}')
        access dada_ic_trc1.nc dada_ic_trc_y$( fileYear $run_start_year )m01.nc na
        access dada_ic_trc2.nc dada_ic_trc_y$( fileYear $((run_start_year-1)) )m12.nc na
	      if [[ -L dada_ic_trc1.nc &&  -e dada_ic_trc1.nc ]] ; then
          # require that m01 file be available
	        inDBBGC=1
          # do not generate new files since they are both available
          echo "BGC IC Already in DB" >> ic_status
        else
          inDBBGC=0
          # generate new files since at least one is not available
          release dada_ic_trc_y${dada_ic_year}m01.nc
	        release dada_ic_trc_y$((dada_ic_year-1))m12.nc
          with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -j remap_bgc.json -o dada_ic_trc_yYYYYm${dim}.nc -y ${dada_ic_year} -t 0 -m dada_ic_template.nc >> ic_status
          if [[ "$diy2" != "$iaf_year_offset" ]] && [[ "$diy2" != "$dada_year_offset" ]] && [[ ! -L dada_ic_trc2.nc || ! -e dada_ic_trc2.nc ]] ; then
	          with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -j remap_bgc.json -i $(( dim2-1 )) -o dada_ic_trc_yYYYYm${dim2s}.nc -y $diy2 -t 0 -m dada_ic_template.nc >> ic_status
          fi
          if [[ -z "$(ls ./dada_ic_trc*y*m*.nc)"  ]] ; then
            echo "ERROR: No BGC IC files generated!"
            exit 29
	        fi
        fi
        release dada_ic_template.nc 
      fi
    else
      # hot start; interpolate restart files from parent run
      inDB=0
      access nemors mc_${runid}_${dada_ic_year}_m$(printf '%02d' "${dada_ic_month}")_nemors na
      with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -y ${dada_ic_year} -t 0 -H 1 > ic_status
    fi
    if [[ $inDB == 0 ]] && [[ ! -f dada_ic_ts.nc ]] && [[ ! -d "$(ls -d ./mc_${runid}_*nemors)" ]] ; then
      echo "ERROR: No IC files generated!"
      exit 29
    elif [[ $inDB == 0 ]] || [[ $inDBBGC == 0 ]] ; then
      # save initial condition files to the local run database
      if [[ "$ocean_from_initialization" == "on" ]] ; then
        for ic_file in $(ls dada_ic_*.nc) ; do
          if [[ "$ic_file" == *"_y${diy2}m${dim2s}"* ]] && [[ $inDBBGC == 0 ]] ; then
            save $ic_file ${ic_file/y$( fileYear ${diy2} )m${dim2s}/y$( fileYear $((run_start_year-1)) )m12} >> ic_status
          elif [[ "$ic_file" == *"_y${dada_ic_year}m${dim}"* ]] && [[ $inDBBGC == 0 ]] ; then
            save $ic_file ${ic_file/y$( fileYear ${dada_ic_year} )m${dim}/y$( fileYear $((run_start_year)) )m01} >> ic_status
          elif [[ $inDB == 0 ]] ; then
            save $ic_file $ic_file >> ic_status
          fi
        done
      else
        for rs_file in $(ls -d mc_${runid}*nemors) ; do
          save $rs_file $rs_file >> ic_status
        done
      fi
    fi
  fi # END INITIAL CONDITIONS

  # boundary conditions (if a CanTODS simulation)
  if [[ $CanNEMO_CONFIG == *"CanTODS"* ]] ; then
    DneB=0  # check if any files are in the databse ( "any in DB"="ne in DD"="DneB" :) )
    # loop through relevant forcing years
    for year in $( seq $year1 $year2 ); do
      # attempt to access files in database in case they already exist
      access obc_pac.nc dada_obc_pac_y$( forcingYear ${year} ).nc na
      access obc_atl.nc dada_obc_atl_y$( forcingYear ${year} ).nc na
      if [[ -L obc_pac.nc && -L obc_atl.nc ]] && [[ -e obc_pac.nc && -e obc_atl.nc ]] ; then
        # do not generate new files since they are both available
        DneB=1
        echo "$( fileYear ${year} ) BCs Already in DB" >> bc_status
      else
        # generate new files since at least one is not available
        # file not in database; proceed
        if [[ ! -L obc_pac.nc ]] && [[ ! -e obc_pac.nc ]] ; then
          # get the Pacfific boundary file for remapping
          with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -y $( fileYear ${year} ) -o dada_obc_pac_yYYYY.nc -t 1 -B dada_bdy_pac.nc -z $tvar_in -z $svar_in >> bc_status
        fi
        if [[ ! -L obc_atl.nc ]] && [[ ! -e obc_atl.nc ]] ; then
          # get the atlantic boundary file for remapping
          with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -y $( fileYear ${year} ) -o dada_obc_atl_yYYYY.nc -t 1 -B dada_bdy_atl.nc -z $tvar_in -z $svar_in >> bc_status
        fi
      fi
      release obc_pac.nc  # release any potential links
      release obc_atl.nc
    done
    # check if files in database or generatated
    if [[ $DneB == 0 ]] && [ -z "$(ls ./dada_obc_*_y*.nc)" ] ; then
      echo "ERROR: No physical OBC files!"
      exit 10
    fi
    if [[ "${CanNEMO_CONFIG}" == *"CMOC"* ]] ; then
      DnebgcB=0
      for year in $( seq $year1 $year2 ); do
        # attempt to access files in database in case they already exist
        access obc_trc_pac.nc dada_obc_trc_pac_y$( forcingYear ${year} ).nc na
        access obc_trc_atl.nc dada_obc_trc_atl_y$( forcingYear ${year} ).nc na
        if [[ -L obc_trc_pac.nc && -L obc_trc_atl.nc ]] && [[ -e obc_trc_pac.nc && -e obc_trc_atl.nc ]] ; then
          # do not generate new files since they are both available
          DnebgcB=1
          echo "$( fileYear ${year} ) BGC BCs Already in DB" >> bc_status
        else
          # generate new files since at least one is not available
          # file not in database; proceed
          if [[ ! -L obc_trc_pac.nc ]] && [[ ! -e obc_trc_pac.nc ]] ; then
            # get the Pacfific boundary file for remapping
	          with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -j remap_bgc.json -y $( fileYear ${year} ) -o dada_obc_trc_pac_yYYYY.nc -t 1 -B dada_bdy_pac.nc >> bc_status
          fi
          if [[ ! -L obc_trc_atl.nc ]] && [[ ! -e obc_trc_atl.nc ]] ; then
            # get the atlantic boundary file for remapping
            with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -j remap_bgc.json -y $( fileYear ${year} ) -o dada_obc_trc_atl_yYYYY.nc -t 1 -B dada_bdy_atl.nc >> bc_status
          fi
        fi
        release obc_trc_pac.nc  # release any potential links
        release obc_trc_atl.nc
      done
      # check if files in database or generatated
      if [[ $DnebgcB == 0 ]] && [ -z "$(ls ./dada_obc_trc_*_y*.nc)" ] ; then
        echo "ERROR: No BGC OBC files!"
        exit 10
      fi
    fi
  fi

  # atmospheric forcing if remapping from CanESM run
  # if not downscaling (i.e., OMIP forcing),
  # then forcing is obtained in nemo_prelude and weighting is used
  if [[ "$EXPNAME" != *"OMIP"* ]] ; then
    DneB=0  # check if any files are in the databse
    # loop through relevant forcing years
    for year in $(seq $year1 $year2); do
      # attempt to access temperature file in database in case it already exists
      access tair_dada_y$( fileYear ${year} ).nc tair_dada_y$( forcingYear ${year} ).nc na
      # check if file available in database already; if not, proceed to remap atmospheric forcing
      if [[ -L tair_dada_y$( fileYear ${year} ).nc ]] && [[ -e tair_dada_y$( fileYear ${year} ).nc ]] ; then
        # file exists in DB; do not generate
        DneB=1
        echo "$( fileYear ${year} ) in database." >> frc_status
      else
        # file not in database; proceed
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -y $( fileYear ${year} ) -o VAR_dada_yYYYY -t 22 >> frc_status
      fi
    done
    # check if files in database or generatated
    if [[ $DneB == 0 ]] && [ -z "$(ls ./tair_dada_y*)" ] ; then
      echo "ERROR: no atmospheric forcing files!"
      exit 92
    fi
  fi

  # sea-surface salinity and temperature
  if [[ $nn_sssr != 0 ]]  && [[ "$EXPNAME" != *"OMIP" ]] ; then
    DneB=0  # check if any files are in the databse
    # loop through relevant forcing years
    for year in $(seq $year1 $year2); do
      # attempt to access file in database in case it already exists
      access sss_dada_y$( fileYear ${year} ).nc sss_dada_y$( forcingYear ${year} ).nc na
      # check if file available in database already; if not, proceed to remap surface salinity
      if [[ -L sss_dada_y$( fileYear ${year} ).nc ]] && [[ -e sss_dada_y$( fileYear ${year} ).nc ]] ; then
        # file exists in DB; do not generate
        DneB=1
        echo "$( fileYear ${year} ) in database." >> sos_status
      else
        # file not in database; proceed
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -y $( fileYear ${year} ) -o sss_dada_yYYYY.nc -t 4 >> sos_status
      fi
    done
    # check if files in database or generatated
    if [[ $DneB == 0 ]] && [ -z "$(ls ./sss_dada_y*)" ] ; then
      echo "ERROR: no SSS files!"
      exit 2007
    fi
  fi

  # save annual forcing files to the database
  for year in $(seq $year1 $year2); do
    # loop through each year and save with the appropriate iaf_offset & iaf_loop value in file name
    for dada_file in $(ls *dada*_y$( fileYear $year ).nc) ; do
      if [[ ! -L $dada_file ]] ; then
        save $dada_file ${dada_file/y$( fileYear ${year} )/y$( forcingYear ${year} )}
      fi
    done
  done

  # river forcing
  # TODO: rivers will need to be remapped properly
  if [[ ${ln_rnf} != ".false." ]]  && [[ "$EXPNAME" != *"OMIP"* ]] ; then
  for year in $(seq $year1 $year2); do
    # attempt to access file in database in case it already exists
    access tmp_y${year}.nc rvr_dada_y$( forcingYear ${year} ).nc na
    if [[ -L tmp_y${year}.nc ]] && [[ -e tmp_y${year}.nc ]] ; then
      # file exists in DB; do not generate
      inDB=1
      echo "$( fileYear ${year} ) in database." >> rvr_status
      release tmp_${year}.nc
    else
      release tmp_${year}.nc
      inDB=0
      # file not in database; proceed
      if [[ -z "${dada_river_remap}" ]] ; then
        # don't remap/rescale rivers; simply copy river file
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -o rvr_dada_yYYYY -y $( fileYear ${year} ) -t 3 >> rvr_status
      else
        # remap/rescale rivers; need to get files for that
        y1=$(echo ${inner_loop_start_year} | awk  '{printf "%04d",$1}')
        y2=$(echo ${inner_loop_stop_year} | awk  '{printf "%04d",$1}')
        remapFile=dada_river_remap_${y1}01-${y2}12.nc
        access $remapFile $dada_river_remap
        access dpg.nc $dada_parent_grid || ln -s $dada_parent_grid dpg.nc # get parent grid for remapping
        # rescale
        with_venv "$DADA_VENV" python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm/remap_canesm.py -o rvr_dada_yYYYY -y $( fileYear ${year} ) -t 3 -v $remapFile -g dpg.nc >> rvr_status
        # remove temporary files
        release -f $remapFile
        release -f dpg.nc
      fi
    fi
    # check if files in database or generatated
    if [[ $inDB == 0 ]] && [ -z "$(ls ./rvr_dada_y*.nc)" ] ; then
      echo "ERROR: No river files!"
      exit 28
    elif [[ $inDB == 0 ]]; then
      # save files
      for rvr in $(ls rvr_dada_y*.*nc) ; do
        save $rvr ${rvr/y$( fileYear ${year} )/y$( forcingYear ${year} )}
      done
    fi
  done
  fi

done  # End Internal Loop

