#########################################################
# nemo diagnostics & time mean (1d -> 1m)
# D. Yang, Nov 2018, A. Shao, S.Kharin
#
# 2024-04 G Stanley: Delete tstend.nc code for T & S tendencies (opottemptend / ocontemptend & osalttend)
#
# This script is sourced in CanESM sequencing's (post-processing) diagnostic script
#########################################################

set -e

# First and last month/year of 12-month period
  fyear=$start_year
  fmon=$((10#${start_month}))

# copy in the nemo diag executable
  diag_exe=nemo_diag.exe
  cp ${EXEC_STORAGE_DIR}/${diag_exe} .

# Access file containing grid information
  orca_grid_info=${model}mesh_mask.nc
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
     access grid_t ${model1}1m_grid_t.nc || bail "Failed to access ${model1}1m_grid_t.nc"
     access grid_u ${model1}1m_grid_u.nc || bail "Failed to access ${model1}1m_grid_t.nc"
     access grid_v ${model1}1m_grid_v.nc || bail "Failed to access ${model1}1m_grid_t.nc"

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
       access 1m_scalar.nc ${model1}1m_scalar.nc || bail "Failed to access ${model1}1m_scalar.nc"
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
       access 1m_grid_f.nc ${model1}1m_grid_f.nc || bail "Failed to access ${model1}_1m_grid_f.nc"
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
