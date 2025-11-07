#!/bin/bash

set -e

# get copy of the domain.cfg file
is_defined $nemo_coordinates || bail "The variable nemo_coordinates must be defined in the configuration file."
access domain_cfg.nc $nemo_coordinates

# copy remapping JSON file
cp ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.json remap_canesm.json

# overwrite default JSON file values
#TODO: this needs to be done the IMSI way and these variables will have to be modified nicely...
sed -i "/\"parent_path\":/c\ \"parent_path\": \"${dada_parent_path}\"," remap_canesm.json
sed -i "/\"parent_name\":/c\ \"parent_name\": \"${dada_parent_name}\"," remap_canesm.json
sed -i "/\"parent_ensemble\":/c\ \"parent_ensemble\": \"${dada_parent_ensemble}\"," remap_canesm.json
sed -i "/\"parent_experiment\":/c\ \"parent_experiment\": \"${dada_parent_experiment}\"," remap_canesm.json
sed -i "/\"meshfile\":/c\ \"meshfile\": \"domain_cfg.nc\"," remap_canesm.json
sed -i "/\"ic_ind\":/c\ \"ic_ind\": $(( $dada_ic_month - 1 ))," remap_canesm.json
sed -i "/\"run_start_year\":/c\ \"run_start_year\": ${run_start_year}," remap_canesm.json
sed -i "/\"run_start_month\":/c\ \"run_start_month\": ${run_start_month}," remap_canesm.json
sed -i "/\"nemo_freq_months\":/c\ \"nemo_freq_months\": ${months}," remap_canesm.json
if [[ ! -z "${dada_year_offset}" ]] && [[ ! -z "${dada_loop_year}" ]] ; then
  sed -i "/\"iaf_year_offset\":/c\ \"iaf_year_offset\": \"${dada_year_offset}\"," remap_canesm.json
  sed -i "/\"iaf_loop_year\":/c\ \"iaf_loop_year\": \"${dada_loop_year}\"," remap_canesm.json
fi
sed -i "/\"mor\":/c\ \"mor\": \"${dada_forcing_freq}\"," remap_canesm.json

# activate correct Python environment
#TODO: this needs to be done the IMSI way
eval ${dada_env_setup_command}

# determine loop parameters/iteration info
#TODO: this needs to be done the IMSI way
python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -t -1 
# Source the file with this info
. nemo_counter_info.cfg

# overwrite model years
#TODO: this needs to be done the IMSI way
sed -i "/\"years\":/c\ \"years\": [$(($NEMO_CHUNK_START_YEAR - 1)), $(($NEMO_CHUNK_START_YEAR +1))]," remap_canesm.json


# TODO: variable names will have changed and may not be accessible
# TODO: first try to access relevant files before creating them
# TODO: save created files to the local database

# initial conditions
if [[ $NEMO_CHUNK_START_DATE == $run_start_date ]] ; then
  if [[ $nemo_from_rest == "on" ]] ; then
    # Start from rest
    python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o dada_ic_VAR.nc -y ${dada_ic_year} -t 0 > ic_status
  else
    # hot start; interpolate restart files from parent run
    python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -y ${dada_ic_year} -P ${dada_parent_path%%nc_output*} -p ${dada_parent_name/CanESM5-NEMO4-/} -t 0 -H 1 -V 1 > ic_status
  fi
  if [[ -z "$(ls ./dada_ic_*.nc)" && -z "$(ls ./restart*.nc)" ]] ; then
    echo "ERROR: No IC files generated!"
    exit 29
  else
    # save the files to the database
    if [[ $nemo_from_rest == "on" ]] ; then
      save dada_ic_temperature.nc
      save dada_ic_salinity.nc
    else
      for rs in restart*.nc ; do
        save $rs
      done
  fi
fi

# boundary conditions
if [[ $ctds_dnscl != 0 ]] && [[ $runmode == *"CanTODS"* ]] ; then
  # check if files available in database already; if not, proceed
  # TODO: modify years in the json file for any files that need finding
  filesInDB=true
  for obc in OBCFILES; do
    noFile=false
    access tmp.nc $obc || noFile=true
    if [[ $noFile ]] ; then
      fileInDB=$(( fileInDB && false ))
      # add year to process boundary file

    fi
  done
  if [[ ! $fileInDB ]] ; then
    python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o obc_BDY_${dada_outfield}_yYYYY.nc -t 1 > bc_status
    if [ -z "$(ls ./obc_*_${dada_outfield}_y*.nc)" ] ; then
      echo "ERROR: No OBC files generated!"
      exit 10
    else
      # save files to database
      save XXXXX
    fi
  else
  fi
fi

# atmospheric forcing if downscaling
# if not downscaling (i.e., forced CanTODS run, or using OMIP forcing),
# then forcing is obtained in nemo_prelude and weighting is used
if [[ $ctds_dnscl != 0 ]] || [[ $runmode != *"CanTODS"* ]]; then
  # CanESM atmospheric forcing
  python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o VAR_${dada_outfield}_yYYYY -t 2 > frc_status
  if [ -z "$(ls ./tair_${dada_outfield}_y*)" ] ; then
    echo "ERROR: Not all forcing files generated!"
    exit 92
  fi
fi

# sea-surface salinity
if [[ $nemo_nn_sssr != 0 ]] ; then
  python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o sss_${dada_outfield}_yYYYY -t 4 > sos_status
  if [ -z "$(ls ./sss_${dada_outfield}_y*)" ] ; then
    echo "ERROR: SSS file not generated!"
    exit 2007
  fi
fi

# river forcing
# TODO: rivers will need to be remapped properly
if [[ $nemo_ln_rnf == "on" ]] && [[ $runmode != *"CanTODS"* ]]; then
  if [[ -z "${nemo_river_remap}" ]] ; then
    # don't remap/rescale rivers; simply copy
    python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o rvr_${dada_outfield} -y $NEMO_CHUNK_START_YEAR -y $NEMO_CHUNK_END_YEAR -t 3 > rvr_status
  else
    # remap/rescale rivers; need to get files for that
    remapFile=nemo_river_remap_$(printf %04d $NEMO_CHUNK_START_YEAR)01-$(printf %04d $NEMO_CHUNK_END_YEAR)12.nc
    access $remapFile $nemo_river_remap
    access dpg.nc $dada_parent_grid || ln -s $dada_parent_grid dpg.nc # get parent grid for remapping
    # rescale
    python3 ${CANESM_SRC_ROOT}/CanNEMO/lib/remap_canesm.py -o rvr_${dada_outfield} -y $NEMO_CHUNK_START_YEAR -y $NEMO_CHUNK_END_YEAR -t 3 -v $remapFile -g dpg.nc > rvr_status
    # remove temporary files
    rm -f $remapFile
    rm -f dpg.nc
  fi
  if [ -z "$(ls ./rvr_${dada_outfield}).nc" ] ; then
    echo "ERROR: River files not generated!"
    exit 28
  fi
fi

# delete domain file (will be re-copied in model portion of loop)
rm -f domain_cfg.nc
rm -f tmp_ic.nc
