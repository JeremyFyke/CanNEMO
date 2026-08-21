#########################################################
# nemo diagnostics & time mean (1d -> 1m)
# D. Yang, Nov 2018, A. Shao, S.Kharin
#
# 2024-04 G Stanley: Delete tstend.nc code for T & S tendencies (opottemptend / ocontemptend & osalttend)
#
# This script is sourced in CanESM/CCCma_tools/cccjob_dir/
# lib/jobdefs/canesm_nemo_diag_jobdef
#########################################################

set -e

# Note that nemo_rtd_mons used below is first month of the time chunk. 
# nemo_rtd_mons=1 for a run starting from January in a single 12-month chunk;
# nemo_rtd_mons=6 for a run starting from June in a single 12-month chunk;
# nemo_rtd_mons='1 7' for a run starting from January in two 6-month chunks;
# nemo_rtd_mons='6 12' for a run starting from June in two 6-month chunks.

# First and last month/year of 12-month period
  fmon=`echo $nemo_rtd_mons | cut -f1 -d' '`
  nmon=`echo $nemo_rtd_mons | wc -w` # number of chunks in 12-month period
  if [ $fmon -eq 1 ] ; then
    fyear=$year
  else
    fyear=`echo $year | awk '{printf "%04d", $1 - 1}'`
  fi

# copy in the nemo diag executable
  diag_exe=nemo_diag.exe
  cp ${EXEC_STORAGE_DIR}/${diag_exe} .

# Access file containing grid information
  mask_mon=$(echo $nemo_rtd_mons | awk '{printf "%02d", $1}')  # get last element of nemo_rtd_mons, printed as 2 digit number
  orca_grid_info=mc_${runid}_${fyear}_m${mask_mon}_mesh_mask.nc
  [ -s orca_mesh_mask ] || access orca_mesh_mask $orca_grid_info


##########################################################################
# 1. Access input files/variables                                        #
# 2. Run the Fortran executable to compute the CMIP6 offline diagnostics #
##########################################################################
#
# Execute the following lines when output_level -ge 1;
if [[ $output_level -ge 1 ]]; then
   if [[ $fmon -eq 1 ]] ; then
   # access input variables for computing vars with priority level 1
     access grid_t mc_${runid}_${year}_m${fmon}_1m_grid_t.nc || bail "Failed to access $mc_${runid}_${year}_m${fmon}_1m_grid_t.nc"
     access grid_u mc_${runid}_${year}_m${fmon}_1m_grid_u.nc || bail "Failed to access $mc_${runid}_${year}_m${fmon}_1m_grid_t.nc"
     access grid_v mc_${runid}_${year}_m${fmon}_1m_grid_v.nc || bail "Failed to access $mc_${runid}_${year}_m${fmon}_1m_grid_t.nc"

     ################################################################
     # Run the CMIP6 nemo offline diagnostics executable: $diag_exe #
     ################################################################
     # make sure inputs exist and run!
     $diag_exe

     release grid_t
     release grid_u
     release grid_v
     # Append mfo.nc to 1m_scalar_${fmon} if existing
     if [ -s mfo.nc ]; then
       chmod u+w mfo.nc
       access 1m_scalar.nc mc_${runid}_${year}_m${fmon}_1m_scalar.nc || bail "Failed to access $mc_${runid}_${year}_m${fmon}_1m_scalar.nc"
       chmod u+w $(readlink -f 1m_scalar.nc)
       ncks -A mfo.nc $(readlink -f 1m_scalar.nc)
       chmod u-w $(readlink -f 1m_scalar.nc)
       release 1m_scalar.nc
     else
       bail "mfo.nc does not exist"
     fi
     # Append msftbarot.nc to 1m_grid_f_${fmon} if existing
     if [ -s msftbarot.nc ]; then
       chmod u+w msftbarot.nc
       access 1m_grid_f.nc mc_${runid}_${year}_m${fmon}_1m_grid_f.nc || bail "Failed to access $mc_${runid}_${year}_m${fmon}_1m_grid_f.nc"
       chmod u+w $(readlink -f 1m_grid_f.nc)
       ncks -A msftbarot.nc $(readlink -f 1m_grid_f.nc)
       chmod u-w $(readlink -f 1m_grid_f.nc)
       release 1m_grid_f.nc
     else
       bail "msftbarot.nc does not exist"
     fi
   fi
fi
release orca_mesh_mask 
exit 0
