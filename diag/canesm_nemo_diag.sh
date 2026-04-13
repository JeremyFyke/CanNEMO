#########################################################
# nemo diagnostics & time mean (1d -> 1m)
# D. Yang, Nov 2018, A. Shao, S.Kharin
#
# This script is sourced in CanESM sequencing's (post-processing) diagnostic script
#########################################################

set -e

# First and last month/year of 12-month period
  fyear=$start_year
  fmon=$((10#${start_month}))

# Previous year
  if [[ $fyear == $run_start_year ]] && [[ $ocean_from_initialization == 'on' ]]; then
    # use the current year because output.init.nc is used in that case (below)
    file_state="initial"
    t_state="votemper"
    s_state="vosaline"
  else
    file_state="restart"
    t_state="tn"
    s_state="sn"
  fi

# copy in the nemo diag executable
  diag_exe=nemo_diag.exe
  cp ${EXEC_STORAGE_DIR}/${diag_exe} .

# Access file containing grid information
  orca_grid_info=${model}mesh_mask.nc
  [ -s orca_mesh_mask ] || access orca_mesh_mask $orca_grid_info

# Access file containing mfo line mask
  [ -s mfo_line_mask ] || access mfo_line_mask mfo_line_mask || bail "Failed to access $mfo_line_mask"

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
     # Append mfo.nc to 1m_scalar_ar6_${fmon} if existing
     if [ -s mfo.nc ]; then
       chmod u+w mfo.nc
       access 1m_scalar_ar6.nc ${model1}1m_scalar_ar6.nc || bail "Failed to access ${model1}1m_scalar_ar6.nc"
       chmod u+w $(readlink -f 1m_scalar_ar6.nc)
       ncks -A mfo.nc $(readlink -f 1m_scalar_ar6.nc)
       chmod u-w $(readlink -f 1m_scalar_ar6.nc)
       release 1m_scalar_ar6.nc
     else
       bail "mfo.nc does not exist"
     fi
     # Append msftbarot.nc to 1m_grid_u_ar6_${fmon} if existing
     if [ -s msftbarot.nc ]; then
       chmod u+w msftbarot.nc
       access 1m_grid_u_ar6.nc ${model1}1m_grid_u_ar6.nc || bail "Failed to access ${model1}1m_grid_u_ar6.nc"
       chmod u+w $(readlink -f 1m_grid_u_ar6.nc)
       ncks -A msftbarot.nc $(readlink -f 1m_grid_u_ar6.nc)
       chmod u-w $(readlink -f 1m_grid_u_ar6.nc)
       release 1m_grid_u_ar6.nc
     else
       bail "msftbarot.nc does not exist"
     fi
   fi
fi
# Execute the following lines when output_level -ge 3;
if [[ $output_level -ge 3 ]]; then
   if [ $fmon -eq 1 ] ; then
     access grid_t ${model1}1m_grid_t.nc || bail "Failed to access ${model1}1m_grid_t.nc"
     access grid_u ${model1}1m_grid_u.nc || bail "Failed to access ${model1}1m_grid_t.nc"
     access grid_v ${model1}1m_grid_v.nc || bail "Failed to access ${model1}1m_grid_t.nc"
     # Run offline computation of tendency terms only if starting from January and yearly chunk
     # Access the nemo restart files
     model_without_date=$(echo "${model_rs_ocn%_}")
     model_rs_prev=$(echo "${model_without_date%_*}")${job_restart_YYYY}${job_restart_MM}${job_restart_DD}
     diag_rs1="${model_rs_prev}_nemors" # previous year
     diag_rs2="${model_rs_ocn}nemors"   # current year
     access rsp $diag_rs1 || bail "Failed to access $diag_rs1"
     access rsc $diag_rs2 || bail "Failed to access $diag_rs2"

     # Get tn and sn from the last step of previous year
     if [ -L rsp ] ; then
       work_dir=$(pwd)
       cd rsp
       cdo select,name=$t_state,timestep=-1 *_$file_state.nc ${work_dir}/tnp.nc
       cdo select,name=$s_state,timestep=-1 *_$file_state.nc ${work_dir}/snp.nc
       cd $work_dir
       release rsp
     fi
      # Get tn and sn from the last step of current year
     if [ -L rsc ] ; then
       work_dir=$(pwd)
       cd rsc
       cdo select,name=tn,timestep=-1 ${runid}_*_restart.nc ${work_dir}/tnc.nc
       cdo select,name=sn,timestep=-1 ${runid}_*_restart.nc ${work_dir}/snc.nc
       cd $work_dir
       release rsc
     fi
     ################################################################
     # Run the CMIP6 nemo offline diagnostics executable: $diag_exe #
     ################################################################
     $diag_exe

     release grid_t
     release grid_u
     release grid_v
     release rsp
     release rsc
     # Append tstend.nc to 1y_grid_t_ar6_${fmon} if existing
     if [ -s tstend.nc ]; then
       access 1y_grid_t_ar6.nc ${model1}1y_grid_t_ar6.nc na
       if [ -s 1y_grid_t_ar6.nc ]; then
         chmod u+w $(readlink -f 1y_grid_t_ar6.nc)
         ncks -A $(readlink -f 1y_grid_t_ar6.nc)  tstend.nc     # this order makes tstend.nc get the time from 1y_grid_t_ar6.nc
         cp tstend.nc $(readlink -f 1y_grid_t_ar6.nc)
         chmod u-w $(readlink -f 1y_grid_t_ar6.nc)
         release 1y_grid_t_ar6.nc
       else # 1y_grid_t_ar6 does not exist if jobs shorter than 12mo
         save tstend.nc ${model1}1y_grid_t_ar6.nc
       fi
     else
       bail "tstend.nc does not exist"
     fi
   fi
fi
release orca_mesh_mask 
release mfo_line_mask 
exit 0
