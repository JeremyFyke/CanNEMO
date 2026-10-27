"""
These functions take surface forcing files (atmospheric and salinity restoring)
and slice/remap the files for use in NEMO.

    Functions:
        frc_slice - gets desired time range from atmospheric forcing
        sos_remap - takes surface salinity and remaps it to the child grid

Written by: Jonathan Izett (2024/2025)

"""

from argparse import Namespace
import numpy as np
import os
import sys
from typing import Tuple
import xarray as xr

# utilities for remapping
from remap_functions.remap_utils import addMetaData, checkMeshFile, checkFullYear, cleanTmp, correctPrecip, \
                                        fillMiss2, matchFileYear, offsetYear, parseArgYears, remap, selBox, \
                                        selYear, splitVar, subproc, subscript

def frc_slice(args: Namespace) -> Tuple[int, int]:
    """
    Extracts the desired time range from atmospheric forcing file(s)
    to be used as input to NEMO with associated weighting files
    (generated separately).

    Inputs:
        args - arguments to remap_canesm.py
    Outputs:
        Writes forcing files on original grid with appropriate time slices.
        Returns number of files processed successfully and number of files expected.
    """
    # variables to process
    if args.forcing == 'OMIP':
        vars2process=['ncar_precip','ncar_rad','q_10','slp','t_10','u_10','v_10']
        vRep={'ncar_precip':'prec','ncar_rad':'rad','q_10':'humi','slp':'slp',
              't_10':'tair','u_10':'u','v_10':'v'}
    else:
        vars2process=['tas','uas','vas','huss','rsds','rlds','pr','prsn','psl']
        vRep={'tas':'tair','uas':'u','vas':'v','huss':'humi','rsds':'qsr',
            'rlds':'qlw','pr':'prec','prsn':'snow','psl':'slp'}

    if args.outfile is None:
        outFile=f'VAR_cantods025_yYYYY'
    else:
        outFile=args.outfile

    years=parseArgYears(args)

    if args.forcing=='OMIP':
        print(f'Finding OMIP forcing.')
    else:
        print(f'Finding forcing from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')
    fexpect=0; fcount=0
    for iV,vV in enumerate(vars2process):
        if args.forcing=='OMIP':
            varPath='/space/hall6/sitestore/eccc/crd/ccrn/users/rdy001/forcing/corev2-ciaf'
            # find all files that match format
            fPattern=os.path.join(varPath,f'{vV}.1948-2009.23OCT2012.nc')
        else:
            varPath=os.path.join(args.parent_path,args.parent_experiment,args.parent_ensemble,f'**/{args.mor}/{vV}/{args.frctype}-*/**')
            # find all files that match format
            fPattern=os.path.join(varPath,f'{vV}_*.nc')

        # identify file based on desired year
        for year in years:
            fexpect+=1
            if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
                yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
                file=matchFileYear(yr,fPattern)[0]
                if file is None:
                  file=matchFileYear(yr,fPattern.replace('{args.frctype}-*/**','**'))[0]
            else:
                # find matching file
                file=matchFileYear(year,fPattern)[0]
                if file is None:
                  file=matchFileYear(year,fPattern.replace('{args.frctype}-*/**','**'))[0]
                yr=year
            print(f'{vV} - {year} ({yr})')

            if file is None:
                print(f'No {vV} files found for {year} ({yr}).')
            else:
                # get desired time from file
                if len(file) > 1:
                    fstr=''
                    for fle in file:
                        fstr+=f'{fle} '
                    err=subproc(f"ncrcat -h {fstr.strip(' ')} -O {outFile}.{vV}.concat.tmp.nc")
                else:
                    err=subproc(f"ln -sf {file[0]} {outFile}.{vV}.concat.tmp.nc")
                selYear(yr, yr, f"{outFile}.{vV}.concat.tmp.nc", f"{outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
                # correct SLP units
                if vV == 'psl':
                  subscript(f"ncap2 -s 'where(psl < 8000) psl=100.0*psl'  {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc -O {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
                # for some reason, some files don't contain the correct number of time steps (e.g., missing first or last)
                # identify the missing time step and append it to the file
                checkFullYear(f"{outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
                cleanTmp(f"{outFile}.{vV}.concat.tmp.nc")
                # fill missing points (e.g., in raw OMIP files)
                if args.forcing=='OMIP':
                    # need to rename lat/lon
                    err=subproc(f"ncrename -h -v LON,nav_lon -v LAT,nav_lat {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc -O {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
                # if OMIP precipitation, need to have snow and rain+snow variables
                    if vV == 'ncar_precip':
                        err=subproc(f"ncap2 -O -s 'PRECIP=RAIN+SNOW' {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc {outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
                fcount+=1
                # add meta data to file
                addMetaData(args,f"{outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")

    return fcount,fexpect

def frc_remap(args: Namespace) -> Tuple[int, int]:
    """
    Remap atmospheric forcing from CanESM grid to desired grid.

    Inputs:
        args - args passed to remap_canesm.py
    Output:
        Writes atmospheric forcing files for NEMO.
    """
    print(f'Finding and processing data from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    # get mesh file in correct format and find lat/lon bounds
    bN,bS=checkMeshFile(args.meshfile)

    if args.outfile is None:
        outFile=f'VAR_atm_yYYYY'
    else:
        outFile=args.outfile

    years=parseArgYears(args)

    # variables to remap
    if args.forcing == 'OMIP':
        fVars=['ncar_precip','ncar_rad','q_10','slp','t_10','u_10','v_10']
        vRep={'ncar_precip':'prec','ncar_rad':'rad','q_10':'humi','slp':'slp',
              't_10':'tair','u_10':'u','v_10':'v'}
    else:
        fVars=['rlds','tas','uas','vas','huss','rsds','pr','prsn','psl']
        vRep={'tas':'tair','uas':'u','vas':'v','huss':'humi','rsds':'qsr',
            'rlds':'qlw','pr':'prec','prsn':'snow','psl':'slp'}

    # loop through desired years
    fcount=0
    for year in years:
      # loop through each variable 
      for vV in fVars:
          print(f"\n{vV}")
          if args.parent_name=='omip':
            omip=True
            if '025' in args.parent_experiment: 
                file=f"{vV}_omip025_y{year:04}.nc"
                acFile=f"urdy_eorca025_corev2_{vV}_nomask_y{year:04}.nc"
            else:
                file=f"{vV}_omip1_y{year:04}.nc"
                acFile=f"urdy_eorca1_corev2_{vV}_nomask_js_y{year:04}.nc"
            subproc(f"access {file} {acFile}")
            file=[file]
            startYear=year
          else:
            omip=False
            varPath=os.path.join(args.parent_path,args.parent_experiment,args.parent_ensemble,f'**/{args.mor}/{vV}/{args.frctype}-*/**/')
            # find all files that match format
            fPattern=os.path.join(varPath,f'{vV}_*.nc')

            # identify file based on desired year
            if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
                yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
                file=matchFileYear(yr,fPattern)[0]
                if (file is None) and ("MIP-DRS7" in args.parent_path):
                  file=checkLowerFreq(yr,fPattern,args.mor,vV,args.frctype)[0]
                if file is None:
                  file=matchFileYear(yr,fPattern.replace('{args.frctype}-*/**','**'))[0]
            else:
                # find matching file
                file=matchFileYear(year,fPattern)[0]
                if (file is None) and ("MIP-DRS7" in args.parent_path):
                  file=checkLowerFreq(year,fPattern,args.mor,vV,args.frctype)[0]
                if file is None:
                  file=matchFileYear(year,fPattern.replace('{args.frctype}-*/**','**'))[0]
                yr=year
            fdates=f'{yr}-{year}'
            startYear=yr

          if file is None:
              print(f'No {vV} files found for {year} ({yr}).')
          else:
              # apply precipitation correction
              if int(args.correctPrecip) == 1 and vV == 'pr':
                file=correctPrecip(file,y1=startYear,y2=startYear)
              # get desired time from file
              # extract desired year from file
              if len(file) > 1:
                  # concatenate multiple files
                  fstr=''
                  for fle in file:
                      fstr+=f'{fle} '
                  err=subproc(f"ncrcat -h {fstr}-O {outFile}_y{fdates}_{vV}.nc")
                  selYear(startYear, startYear, f"{outFile}_y{fdates}_{vV}.nc", f"{outFile}_y{year:04}_{vV}.nc")
                  cleanTmp(f"{outFile}_y{fdates}_{vV}.nc")
              else:
                  selYear(startYear, startYear, file[0], f"{outFile}_y{year:04}_{vV}.nc")

              checkFullYear(f"{outFile}_y{year:04}_{vV}.nc")
          
              # subsample srcFile to be within +/- X degrees of southernmost point to speed things up
              selBox(-180, 180, bS-args.Xdeg, 90, f"{outFile}_y{year:04}_{vV}.nc", f"{outFile}_y{year:04}_{vV}.sliced.tmp.nc")

              # correct SLP units
              if vV == 'psl':
                subscript(f"ncap2 -s 'where(psl < 8000) psl=100.0*psl' {outFile}_y{year:04}_{vV}.sliced.tmp.nc -O {outFile}_y{year:04}_{vV}.sliced.tmp.nc")
              # correct huss units
              if vV == 'huss':
                hC=False
                with xr.open_dataset(f"{outFile}_y{year:04}_{vV}.sliced.tmp.nc") as hfl:
                  if np.nanmax(hfl['huss'].values) < 0.01:
                    hC=True
                if hC:
                  subscript(f"ncap2 -s huss=10.0*huss {outFile}_y{year:04}_{vV}.sliced.tmp.nc -O {outFile}_y{year:04}_{vV}.sliced.tmp.nc")
          
              # fill any gaps in the sliced srcFile (two iterations)
              fillMiss2(f"{outFile}_y{year:04}_{vV}.sliced.tmp.nc", f"{outFile}_y{year:04}_{vV}.filled.tmp.nc")
  
              # remap to child grid
              remap("grd.tmp.nc", f"{outFile}_y{year:04}_{vV}.filled.tmp.nc", f"{outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
              # remove temporary files
              cleanTmp(f"{outFile}_y{year:04}_{vV}.*nc")
              fcount+=1
              
              # add meta data to file
              addMetaData(args,f"{outFile.replace('VAR',vRep[vV]).replace('yYYYY',f'y{year:04}')}.nc")
              
              if omip:
                subproc(f"rm -f {file[0]}")

    # remove intermediate files
    cleanTmp(f"*.tmp.nc")

    return fcount, len(years)*len(fVars)

def sos_remap(args: Namespace) -> None:
    """
    Remap surface salinity for sssr.

    Inputs:
        args - args passed to remap_canesm.py
    Output:
        Writes sssr file for NEMO.
    """
    print(f'Finding and processing data from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    # get mesh file in correct format and find lat/lon bounds
    bN,bS=checkMeshFile(args.meshfile)

    if args.outfile is None:
        outFile=f'sss_data_yYYYY.nc'
    else:
        outFile=args.outfile

    years=parseArgYears(args)

    # hard code for now...in future make it flexible
    myFile={'so':'sos','bigthetao':'tos'}
    for v2I in ['so/tavg-ol-hxy-sea','bigthetao/tavg-ol-hxy-sea']:
      vV,vP=splitVar(v2I)
      if 'thetao' in vV:
        outFile=outFile.replace('sss','sst')
      else:
        outFile=outFile.replace('sst','sss')
      varPath=os.path.join(args.parent_path,args.parent_experiment,args.parent_ensemble,f'glb/*mon/{vV}/{vP}/g*/v*/')
      # find all files that match format
      fPattern=os.path.join(varPath,f'{vV}_*.nc')

      # identify file based on desired year
      for year in years:
        if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
            yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
            file=matchFileYear(yr,fPattern)[0]
            if file is None:
              file=matchFileYear(yr,fPattern.replace(vP,'**').replace('glb/*','*').replace('**/g*','**'))[0]
        else:
            # find matching file
            file=matchFileYear(year,fPattern)[0]
            if file is None:
              file=matchFileYear(year,fPattern.replace(vP,'**').replace('glb/*','*').replace('**/g*','**'))[0]
            yr=year
        fdates=f'{yr}-{year}'
        startYear=yr

        if file is None:
            print(f'No {vV} files found for {year} ({yr}).')
        else:
            # get desired time from file
            # extract desired year from file
            if len(file) > 1:
                fstr=''
                for fle in file:
                  fstr+=f'{fle} '
                # concatenate multiple files
                err=subproc(f"ncrcat -h {fstr.strip(' ')} -O {outFile}_y{fdates}_{vV}.nc")
                selYear(startYear, startYear, f"{outFile}_y{fdates}_{vV}.nc", f"{outFile}_y{startYear}_{vV}.nc")
                cleanTmp(f"{outFile}_y{fdates}_{vV}.nc")
            else:
                selYear(startYear, startYear, file[0], f"{outFile}_y{startYear}_{vV}.nc")
            checkFullYear(f"{outFile}_y{startYear}_{vV}.nc")
        
            # subsample srcFile to be within +/- X degrees of southernmost point to speed things up
            selBox(-180, 180, bS-args.Xdeg, 90, f"{outFile}_y{startYear}_{vV}.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc")
        
            # only keep surface value
            err=subproc(f"ncks -h -d lev,0,0 {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc -O {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc")

            # fill any gaps in the sliced srcFile (two iterations)
            fillMiss2(f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.filled.tmp.nc")

            # remap to child grid
            remap("grd.tmp.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.filled.tmp.nc", f"{outFile.replace('VAR',vV).replace('yYYYY',f'y{year:04}')}")
            
            # add meta data to file
            addMetaData(args,f"{outFile.replace('VAR',vV).replace('yYYYY',f'y{year:04}')}")
            
            # remove temporary files
            cleanTmp(f"{outFile}*_y*_{vV}*nc")

    # remove intermediate files
    cleanTmp(f"*.tmp.nc")

def checkLowerFreq(yIn: int, pattIn: str, freqIn: str, varIn: str, type: str) -> Tuple[str,str]:
  """
  If forcing not available at desired frequency, check for the next
  available frequency.
  """

  fileOut=None
  freqOut=None

  freqs=np.array(['3hr','6hr','day','mon'])
  try:
    iF=np.where(freqs==freqIn)[0][0]
  except:
    print(f"Cannot search higher frequency than {freqIn} because it is not one of {freqs}")
    return fileOut,freqOut

  # If desired CMIP7 type not found, look for other type
  if type=='tpt':
    fileOut=matchFileYear(yIn,pattIn.replace(f"{varIn}/{type}-*/**",f"{varIn}/tavg-*/**"))[0]
    typeOut='tavg'
  else:
    fileOut=matchFileYear(yIn,pattIn.replace(f"{varIn}/{type}-*/**",f"{varIn}/tpt-*/**"))[0]
    typeOut='tpt'
  if fileOut is not None:
    print(f"Found {typeOut} {varIn} (not {type}) files at {freqIn} frequency")
    return fileOut,freqIn

  # look for avg files if lower frequency than desired
  for iF2 in range(int(iF+1),len(freqs)):
    fileOut=matchFileYear(yIn,pattIn.replace(freqIn,freqs[iF2]).replace(f"{varIn}/{type}-*/**",f"{varIn}/tavg-*/**"))[0]

    if fileOut is not None:
      print(f"Found tavg {varIn} files at {freqs[iF2]} frequency")
      freqOut=freqs[iF2]
      return fileOut,freqOut

  return fileOut,freqOut


