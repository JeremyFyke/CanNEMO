#########################################################
# nemo & time series
# N. Lambert, Jan 2025
#
#########################################################

set -e

# First and last month/year of 12-month period
  fyear=$start_year
  lyear=$stop_year
  fmon=$start_month
  lmon=$stop_month

# Access file containing grid information
  orca_grid_info=${model}mesh_mask.nc
  [ -s orca_mesh_mask ] || access orca_mesh_mask $orca_grid_info || bail "Failed to access $orca_grid_info"
  
# Access the basin_cmip6.nc file
  access basin_cmip6.nc $nemo_basin_cmip6 nocp=no || bail "Failed to access $nemo_basin_cmip6"

# Access the domain file for renaming as a "time-series" for cmorization
  orca_domain_info=${model}domain_cfg.nc
  [ -s orca_domain ] || access orca_domain $orca_domain_info || bail "Failed to access $orca_domain_info"

##################################################
# Split historical files to time series and save #
##################################################
  if (( with_del_tse==0 || with_dump_tser==1 )) && (( with_nc_compress>0 )) ; then
    echo "Compressing sc_* files."
    dflt="-L ${with_nc_compress}"
  else
    echo "NOT compressing sc_* files."
    dflt=""
  fi

  for usfx in $nemo_hist_file_suffix_list $nemo_hist_file_1y_suffix_list ; do
    sfx=$(echo "$usfx" | tr '[:upper:]' '[:lower:]')
    diag_hist="${model1}${sfx}.nc"
    # Access the history files
    access ${sfx}_${fmon} $diag_hist

    # split to time series
    # Get the list of variable (use "coordinates" as the key word because it won't apply to the coordinates variables, e.g. nav_lat)
    vars_list=$( (ncdump -h ${sfx}_${fmon} | grep coordinates | awk -F: '{print $1}') )
    [ -z "$vars_list" ] && sleep 30 && vars_list=$( (ncdump -h ${sfx}_${fmon} | grep coordinates | awk -F: '{print $1}') )
    [ -z "$vars_list" ] && bail 'error: fail to make var_lists'
    for var in $vars_list; do
        # produce one file per variables (3 times because the file system can failed)
      ncks -v $var ${sfx}_${fmon} xxx-${sfx}_${var}.nc || \
          (sleep 5 && ncks $dflt -v $var ${sfx}_${fmon} xxx-${sfx}_${var}.nc) || \
          (sleep 5 && ncks $dflt -v $var ${sfx}_${fmon} xxx-${sfx}_${var}.nc)
    done
    # release the history files
    release  ${sfx}_${fmon}
  done

  # Save time series (now, at the end when all the time series are produced).
  tslist=`ls -1 xxx-*`
  for ts in $tslist ; do
     tssfx=`echo $ts |cut -f 2 -d '-'`
     save $ts sc_${runid}_${fyear}${fmon}_${lyear}${lmon}_${tssfx}
     release $ts
  done
  #

  # Save orca grid mask with consistent name as TS files
  save orca_mesh_mask sc_${runid}_${fyear}${fmon}_${lyear}${lmon}_mesh_mask.nc
  save orca_domain sc_${runid}_${fyear}${fmon}_${lyear}${lmon}_domain_cfg.nc

  # Save cmip6 style basin file with somewhat consistent name as TS files
  save basin_cmip6.nc sc_${runid}_${fyear}${fmon}_${lyear}${lmon}_custom_basin.nc
