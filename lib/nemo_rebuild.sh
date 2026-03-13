#!/bin/bash

#~~~~~~~~~~~~~~~
# Function Defs
#~~~~~~~~~~~~~~~
source $CANESM_SRC_ROOT/CCCma_tools/tools/CanESM_shell_functions.sh
function rebuild_nemo_tiles(){
   # Function to rebuild NEMO tiles, for files matching
   # the pattern in $pfx. The number of tiles is specified
   # as $ndomain. It is assumed the rebuild_nemo.exe is locally
   # available.

   fnpatt=${pfx}_0000.nc
   ndomain=`ls -l ${pfx}_[0-9]*.nc |wc -l`
   if [ -s "$fnpatt" ]; then
      # Create a namelist file for use with this rebuild
      rbnl_file=nam_rebuild
      echo "&nam_rebuild"           > $rbnl_file
      echo "    filebase='${pfx}'" >> $rbnl_file
      echo "    ndomain=$ndomain"  >> $rbnl_file
      echo "/"                     >> $rbnl_file

      # Do the rbld
      [ -s rebuild_nemo.exe ] && ./rebuild_nemo.exe || bail "rebuild_nemo.exe not available"
      [ -s ${pfx}.nc ] || bail "Failed to rebuild file ${pfx}.nc"
  
      # preserve time stamp from tiles
      touch -r $fnpatt ${pfx}.nc

      # remove individual tiles after rbld
      rm -f ${pfx}_[0-9][0-9][0-9][0-9].nc
    else
        bail "No files found for pattern $pfx"
    fi
}

#~~~~~~~~~~~~~
# Main Script
#~~~~~~~~~~~~~
# Figure out NEMO dates. We are operating 1 month at a time in coupled mode.
# Determine run start and stop dates in YYYYMMDD format

# Currently start_day is always 1
start_day=1

# Determine the number of days in the last month of the run
monlast=$(echo $mon $months_gcm | awk '{printf "%02d",$1+$2-1}')
if [ $monlast -gt 12 ] ; then
  monlast=$(echo $monlast | awk '{printf "%02d",$1-12}')
  yearlast=$(echo $year | awk '{printf "%04d",$1+1}')
else
  yearlast=$year
fi
stop_day=$( days_in_month $monlast )

# First and last calendar date YYYYMMDD determined from user input start/stop
start_date=$(echo $year $mon $start_day|awk '{printf "%04d%02d%02d",$1,$2,$3}' -)
stop_date=$(echo $yearlast $monlast $stop_day|awk '{printf "%04d%02d%02d",$1,$2,$3}' -)

# History file suffix and frequency lists
# Get bash arrays with the freq and suffix list
nemo_hist_file_suffix_list_array=($nemo_rbld_hist_file_suffix_list)
n_suffix=${#nemo_hist_file_suffix_list_array[@]}

nemo_file_suffixes_array=()
nemo_file_freqs_array=()
for i in $(seq 0 $((n_suffix-1))); do
    fs=${nemo_hist_file_suffix_list_array[$i]}
    IFS='_' read -r freq param <<< $fs
    if [[ $freq =~ ^[0-9]+[hdmy]$ ]]; then
        nemo_file_suffixes_array+=("$param")
        nemo_file_freqs_array+=("$freq")
    else
        echo "file list entry does not match required format {\$freq_\$suffix}; skipping: $a"
    fi
done

# The rebuild executable must be accessable at run time and namelist files present in cwd
if [[ ! -f rebuild_nemo.exe ]]; then
  cp ${EXEC_STORAGE_DIR}/rebuild_nemo.exe . || bail "Unable to get rebuild_nemo.exe"
fi

# Can use Open MP. But probably only running on one processor.
export OMP_NUM_THREADS=2

# the tmpdir we are working in
wrkdir=$(pwd)

# A list of directories to delete from RUNPATH at the end
if (( canesm_nemo_rbld_save_hist == 1 )) ; then
   # Loop over the list of history files/freqs to rebuild
   for i in $(seq 0 $(($n_suffix-1))); do
      cd $wrkdir
      # Get the directory with the tiles, and extract them
      sfx=${nemo_file_suffixes_array[$i]}
      freq=${nemo_file_freqs_array[$i]}
      lsfx=$(echo "$sfx" | tr '[:upper:]' '[:lower:]')
      indir=${model1}_${freq}_${lsfx}
      access $indir $indir nocp=off
      cd $indir

      # Define the pattern, get the exe, do the rbld, and save.
      pfx=${runid}_${freq}_${start_date}_${stop_date}_$sfx
      ln -s ../rebuild_nemo.exe .
      rebuild_nemo_tiles
      ncsave=${model1}_${freq}_${sfx}.nc
      save ${pfx}.nc $ncsave

      # Move back up and cleanup
      cd $wrkdir
      rm -rf $indir
   done
fi

# Rebuild the mesh_mask file created by the model, if present
# Access the directory, if it is successfull, cd into it
indir=${model1}_mesh_mask
access $indir $indir nocp=off
cd $indir

# Define the pattern and do the rebld
pfx=mesh_mask
ln -s ../rebuild_nemo.exe .
rebuild_nemo_tiles
ncsave=${model1}_${pfx}.nc
save ${pfx}.nc $ncsave

# cleanup
cd $wrkdir
rm -rf $indir

# Rebuild the restart files. These will be tarred below and saved alltogether, as
# is custom for NEMO rs' historically.

# Determine the restart to use
#   - note that we expect to use tiled_nemors for most executions,
#       but at the beginning of a run, we may have a restart that has tiled files
#       but is still using the nemors suffix
modellast="mc_${runid}_${yearlast}_m${monlast}";
if fdb exists ${modellast}_tiled_nemors; then
    inrs=${modellast}_tiled_nemors
else
    inrs=${modellast}_nemors
fi
outrs=${modellast}_nemors

# Access the restart directory, and cd into it.
#   - we add "in_*" to the input directory to differentiate
#       between input/output restarts incase we have a tiled restart
#       that doesn't have the new "tiled_nemors" suffix,
#       which would result in $inrs=$outrs
access in_${inrs} $inrs nocp=off
cd in_${inrs}
ln -s ../rebuild_nemo.exe .
# Figure out the last time step, which is needed for the rs tile names.
namelist_file=$(find . -name *namelist) #for compatibility with config-canesm system
end_step=$(grep -m 1 -w nn_itend  ${namelist_file} | awk '{printf "%8.8d",$3}' )
start_step=$(grep -m 1 -w nn_it000  ${namelist_file} | awk '{printf "%8.8d",$3}' )

# The physics rs file
pfx=${runid}_${end_step}_restart

if [ ! -s "${pfx}_0000.nc" ]; then
   # Look for files, which might not have the same name as the run
   found_rs=`(ls -1 *_restart_[0-9][0-9][0-9][0-9].nc || : ) 2>/dev/null`
   # Rename them
   for rsfile in $found_rs; do
      sfx=`echo $rsfile|sed 's/^.*\(_[0-9][0-9][0-9][0-9].nc\).*$/\1/'`
      [ "x$sfx" = "x$rsfile" ] && sfx=`echo $rsfile|sed 's/^.*\(\.nc\).*$/\1/'`
      mv $rsfile $pfx$sfx
    done
   # an already rebuilt rs with a different name
   found_rs=`(ls -1 *_restart.nc || : ) 2>/dev/null`
   [ -z "$found_rs" ] || mv $found_rs $pfx.nc
fi

# Check if the RS is already rebuilt, in which case do nothing.
fnpatt=${pfx}_0000.nc
if [ -s "$fnpatt" ]; then
   rebuild_nemo_tiles
fi

# The ice rs file
pfx=${runid}_${end_step}_restart_ice
if [ ! -s "${pfx}_0000.nc" ]; then
   # Look for files, which might not have the same name as the run
   found_rs=`(ls -1 *_restart_ice_[0-9][0-9][0-9][0-9].nc || : ) 2>/dev/null`
   # Rename them
   for rsfile in $found_rs; do
      sfx=`echo $rsfile|sed 's/^.*\(_[0-9][0-9][0-9][0-9].nc\).*$/\1/'`
      [ "x$sfx" = "x$rsfile" ] && sfx=`echo $rsfile|sed 's/^.*\(\.nc\).*$/\1/'`
      mv $rsfile $pfx$sfx
    done
   # an already rebuilt rs with a different name
   found_rs=`(ls -1 *_restart_ice.nc || : ) 2>/dev/null`
   [ -z "$found_rs" ] || mv $found_rs $pfx.nc
fi

fnpatt=${pfx}_0000.nc
if [ -s "$fnpatt" ]; then
   rebuild_nemo_tiles
fi

# The trc rs file
pfx=${runid}_${end_step}_restart_trc
if [ ! -s "${pfx}_0000.nc" ]; then
   # Look for files, which might not have the same name as the run
   found_rs=`(ls -1 *_restart_trc_[0-9][0-9][0-9][0-9].nc || : ) 2>/dev/null`
   # Rename them
   for rsfile in $found_rs; do
      sfx=`echo $rsfile|sed 's/^.*\(_[0-9][0-9][0-9][0-9].nc\).*$/\1/'`
      [ "x$sfx" = "x$rsfile" ] && sfx=`echo $rsfile|sed 's/^.*\(\.nc\).*$/\1/'`
      mv $rsfile $pfx$sfx
    done
   # an already rebuilt rs with a different name
   found_rs=`(ls -1 *_restart_trc.nc || : ) 2>/dev/null`
   [ -z "$found_rs" ] || mv $found_rs $pfx.nc
fi

fnpatt=${pfx}_0000.nc
if [ -s "$fnpatt" ]; then
   rebuild_nemo_tiles
fi

# The physics init file
pfx=output.init
# Check if the init files are present 
fnpatt=${pfx}_0000.nc
if [ -s "$fnpatt" ]; then
   rebuild_nemo_tiles
   mv $pfx.nc ${runid}_initial.nc
fi

# The trc init file
pfx=output_trc.init
# Check if the init files are present 
fnpatt=${pfx}_0000.nc
if [ -s "$fnpatt" ]; then
   rebuild_nemo_tiles
   mv $pfx.nc ${runid}_initial_trc.nc
fi

release rebuild_nemo.exe $rbnl_file
cd $wrkdir

# since rebuild has gone successfully, cleanup tile directories from RUNPATH,
#   removing the input restart (inrs) if inrs==outrs (which should only happen
#   for the initial restart)
if [[ ${inrs} == ${outrs} ]]; then
   fdb mdelete $inrs
fi

# Finally, save new directory with the rebuilt files
mkdir out_${outrs}
mv in_${inrs}/* out_${outrs}/
save out_${outrs} ${outrs}
rm -rf in_${inrs} out_${outrs}
