"""
These functions are used for remapping outputs from CanESM or other CMOR-like files.

Written by: Jonathan Izett (2024/2025)
"""

from argparse import Namespace
from datetime import datetime as dt
import glob
import gsw
import math
from netCDF4 import Dataset
import numpy as np
import os
import re
import shlex
import subprocess
import sys
from typing import List, Optional, Tuple, Union
import xarray as xr
import socket

#####################
# GENERAL PROCESSING
#####################
def splitVar(varIn: str) -> Tuple[str,str]:
    """
    If a variable name is passed with a processing type (e.g., in CMIP7 so/tavg-ol-hxy-sea) then the variable
    is split to allow specific variable to be identified and processed.

    Inputs:
      varIn - input variable name with/without path
    Outputs:
      varOut - just the variable name from varIn
      varP - if /* included in the name, returns the identified; otherwise returns **
    """

    if '/' in varIn:
      varOut,varP=varIn.split('/')
    else:
      varOut=varIn ; varP='**'

    return varOut,varP

def calc_nemo_chunk_dates(args: Namespace) -> None:
    """
    Compute the start and end date of the current chunk
    Copied and modified from: CanNEMO/lib/maestro/bin/compute_iteration_info.py

    Input:
        args - args passed to remap_canesm.py
    Output:
        Writes date info. to nemo_counter_info.cfg
    """
    nf = int(args.nemo_freq_months)

    if int(args.run_start_month) not in range(1,13):
        raise ValueError(f'Start month must be 1-12 ({args.run_start_month})')
 
    sm = int(args.run_start_month)
    sy = int(args.run_start_year)
    
    # get loop
    if args.loop == 0:
        # from directory name
        ll=int(os.path.split(os.getcwd())[-2].split('+')[-1])-1
    else:
        # passed as argument
        ll = int(args.loop)-1

    cl_start_nmonth = sm + ll*nf
    cl_end_nmonth = sm + (ll+1)*nf - 1

    # dictionary mapper to get days in month
    days_in_month = {1 : 31,
                 2 : 28,
                 3 : 31,
                 4 : 30,
                 5 : 31,
                 6 : 30,
                 7 : 31,
                 8 : 31,
                 9 : 30,
                 10 : 31,
                 11 : 30,
                 12 : 31
                 } 

    # Get the calendar start/end month for each loop segment
    cl_start_cal_month = (cl_start_nmonth)%12 if cl_start_nmonth%12 > 0 else 12
    cl_end_cal_month =  cl_end_nmonth%12 if cl_end_nmonth%12 > 0 else 12
    # Get the calendar start/end year for each loop segment
    cl_start_cal_year = int((sm + ll*nf-1)/12 + sy) 
    cl_end_cal_year = int(math.ceil((sm + (ll+1)*nf -1)/12.0)) + sy -1

    cl_start_cal_day = 0o1 
    cl_end_cal_day = days_in_month[cl_end_cal_month]
    
    # List of all years in this chunk
    chunk_years = range(cl_start_cal_year, cl_end_cal_year+1,1)
    chunk_years_str = " ".join('%04d' % year for year in chunk_years)

    if args.outfile is None:
        cfgFile='nemo_counter_info.cfg'
    else:
        cfgFile=os.path.join(os.path.dirname(os.path.abspath(args.outfile)),'nemo_counter_info.cfg')

    with open(cfgFile, 'w') as ff: 
        ff.write('NEMO_CHUNK_START_DAY=%s\n' % (cl_start_cal_day))
        ff.write('NEMO_CHUNK_START_MONTH=%s\n' % (cl_start_cal_month))
        ff.write('NEMO_CHUNK_START_YEAR=%s\n' % (cl_start_cal_year))
        ff.write('NEMO_CHUNK_END_DAY=%s\n' % (cl_end_cal_day))
        ff.write('NEMO_CHUNK_END_MONTH=%s\n' % (cl_end_cal_month))
        ff.write('NEMO_CHUNK_END_YEAR=%s\n' % (cl_end_cal_year))
        ff.write(f'NEMO_CHUNK_START_DATE={cl_start_cal_year:04}-{cl_start_cal_month:02}-{cl_start_cal_day:02}\n')
        ff.write(f'NEMO_CHUNK_END_DATE={cl_end_cal_year:04}-{cl_end_cal_month:02}-{cl_end_cal_day:02}\n')
        ff.write("NEMO_CHUNK_YEARS='%s'\n" % (chunk_years_str))
        ff.write("NEMO_MODEL_LOOP='%s'\n" % (ll+1))

    return

def parseArgYears(args: Namespace) -> List[int]:
    """
    Parse the -y argument to determine if single year, multiple years, or range of years.

    Input:
        args - arguments passed to remap_canesm.py (uses args.years)
    Output:
        years - returns list of all years desired

    """
    if len(args.years)==2 and (max(args.years)-min(args.years)) > 1:
        years=range(min(args.years),max(args.years)+1)
    elif len(np.unique(args.years))==1:
        years=[np.unique(args.years)[0]]
    else:
        years=np.array(args.years)
    return years

def offsetYear(year: int, run_start_year: int, year_offset: int, loop_year: int ) -> int:
    """
    Calculate the year given the appropriate offset and loop.

    Inputs:
        year - desired year
        run_start_year - start year of the entire run
        loop_year - year at which to loop (i.e., iaf_loop_year)
        year_offset - offset for calculations (i.e., iaf_year_offset)
    Outputs:
        fyl - the equivalent year with appropriate loop and offset
    """
    # if the desired year is within the forcing range, then this will simply be the desired year
    # if it is outside the desired range, then it will loop
    # Note: integer conversion may or may not be necessary...but doesn't hurt to ensure correct
    yearca=int(year)-int(year_offset)
    yd=int(loop_year)-int(year_offset)
    fyl=int(year_offset) + 1 + np.mod(yd+yearca-1,yd)

    return int(fyl)

def matchFileYear(year: int, pathPattern: str, file0: Optional[str] = "") -> Tuple[Optional[List[str]], Optional[str], bool]:
    """
    Match the desired year to the file.
    
    Necessary because not all files will have the same year format.
    Inputs:
        year - desired year (int)
        pathPattern - path/pattern to search for files using glob (str)
        file0 - name of original file checked (str)
    Outputs:
        file - file name that matches desired year (str)
        fdates - datestring of original file (str)
        sameFile - logical; True if file found is same as file0
    """
    # initialize return values
    foundFile=False; sameFile=False; file=[]

    # get list of all files that match desired pattern
    flist=np.array(sorted(glob.glob(pathPattern,recursive=True)))

    # find file with either this year or a previous year in the name
    # not the most elegant, but it is pretty quick!
    # allows multiple years in a single file, potentially speeding up the file
    # generation for more than one desired year
    for fle in flist:
        # look for year in the file name
        if f'_{year:04}' in fle or f'-{year:04}' in fle:
            file.append(fle)
    if len(file) > 0:
        foundFile=True
        sameFile=file[0]==file0
        try:
            fdates=file[0].split('_')[-1].split('-')[0]+'-'+file[-1].split('_')[-1].split('-')[1]
        except:
            s0=[ii for ii in file[0].split('_') if re.match(r'\d{6}',ii)][0]
            s1=[ii for ii in file[-1].split('_') if re.match(r'\d{6}',ii)][-1]
            fdates=f"{s0}-{s1}"
    else:
        for tryYear in range(year-1,-1,-1):
            if not foundFile:
                # check for a file that starts in/before the desired year and ends on or after the desired year
                for fle in flist:
                    if f'_{tryYear:04}' in fle:
                        # check that a later year is also in the file name (or year at the end)
                        for tryYear2 in range(year,year+501):
                            if f'-{tryYear2:04}' in fle:
                                file=[fle]
                                fdates=os.path.basename(fle).split('_')[-1]
                                foundFile=True
                                break
                    if foundFile:
                        break
    if foundFile:
        sameFile=file0==file[0]
        return file,fdates,sameFile
    else:
        # let user know no files were found and give and indication of available years
        print(f"No files found (Year: {year})")
        if len(flist) > 0:
            fyears=[]
            for fle in flist:
                # get dates from file name
                ble=os.path.basename(fle)
                yr1=ble.split('_')[-1].split('-')[0][0:4]
                yr2=ble.split('_')[-1].split('-')[1][0:4]
                fyears.append([int(yr1),int(yr2)])
            fyears=np.array(fyears)
            print(f"  The closest year appears to be {fyears[np.argmin(np.abs(np.array(fyears[:,0])-year))]}")
            print(f"  Range: {np.nanmin(fyears)} to {np.nanmax(fyears)}\n")
        else:
            print(f'No files available.\n{pathPattern}\n')
        return None,None,False

def checkMeshFile(meshFile: str) -> Tuple[float, float]:
    """
    Check/modify mesh file to ensure it is in proper format to use cdo

    Input:
        meshFile - path to netCDF mesh file (str)
    Output:
        Writes a temporary file: grd.tmp.nc with cdo-compliant coordinates
        bN - northernmost point of grid
        bS - southernmost point of grid
    """
    with xr.open_dataset(meshFile) as ds0:   
        # find the coordinate variables
        foundLon=False ; foundLat=False
        for vlon in ['longitude','nav_lon','Longitude','Lon','x']:
            try:
                vlon2=ds0[vlon].values
                if np.logical_and(np.nanmin(vlon2) >= -180,np.nanmax(vlon2)<=360):
                    lon=vlon
                    foundLon=True
                    break
            except:
                pass
        for vlat in ['latitude','nav_lat','Latitude','Lat','y']:
            try:
                vlat2=ds0[vlat].values
                if np.logical_and(np.nanmin(vlat2) >= -90,np.nanmax(vlat2)<=90):
                  lat=vlat
                  foundLat=True
                  break
            except:
                pass
        # Doesn't work with all files, so instead search explicitly...
        #for vV in ds0.keys():
        #    if not foundLon and (vV=='x' or ('lon' in vV.lower() and 'bound' not in vV.lower() and 'bnd' not in vV.lower())):
        #        lon=vV
        #        foundLon=True
        #    if not foundLat and (vV=='y' or ('lat' in vV.lower() and 'bound' not in vV.lower() and 'bnd' not in vV.lower())):
        #        lat=vV
        #        foundLat=True
        #    if foundLon and foundLat: break

        # Exit with error if not found
        if not foundLon or not foundLat:
            sys.exit(f"Could not find coordinates in {ds0.keys()}")

        # get size of coordinate variables
        try:
            # coordinates are matrices
            x=np.shape(ds0[lon].values)[1]; y=len(ds0[lat])
        except:
            # if coordinates are vectors
            x=len(ds0[lon]); y=len(ds0[lat])
        # make some 'data'
        nav_ones=np.ones((1,y,x))
        
        # convert to dataset
        msh=xr.Dataset.from_dict(
            {'nav_lon':{'dims':('y','x'),'data':ds0[lon].values,'attrs':{'_CoordinateAxisType':'Lon','units':'degrees_east'}},
            'nav_lat':{'dims':('y','x'),'data':ds0[lat].values,'attrs':{'_CoordinateAxisType':'Lat','units':'degrees_north'}},
            'nav_ones':{'dims':('time_counter','y','x'),'data':nav_ones,'attrs':{'coordinates':'nav_lat nav_lon'}},
            'time_counter':{'dims':('time_counter'),'data':[0.]}})
        # write to temporary netCDF file
        msh.to_netcdf(f'grd.tmp.nc')
    with xr.open_dataset('grd.tmp.nc') as ds0:
        # latitude range of grid
        bN=np.nanmax(ds0['nav_lat'])
        bS=np.nanmin(ds0['nav_lat'])
    return bN,bS

def checkBdyFile(bdyFile: str, meshFile: str) -> Tuple[float, float, float, float]:
    """
    Check/modify boundary file to ensure it is in proper format to use cdo remapping.
    Saves bdy file with appropriate t, f, u, and v grids.

    Input:
        bdyFile - path to netCDF boundary file (str)
        meshFile - path to netCDF mesh file (str)
    Output:
        Writes a temporary file: grd.tmp.nc with cdo-compliant coordinates
        bN - northernmost point of boundary
        bS - southernmost point of boundary
        bE - easternmost point of boundary
        bW - westernmost point of boundary
        bbase - base of boundary file name
    """
    bN=-90 ; bS=90 ; bW=360 ; bE=-360
    bbase=os.path.basename(bdyFile).replace('.nc','')
    with xr.open_dataset(bdyFile) as bdy:
      with xr.open_dataset(meshFile) as msh:
        for gridType in ['f','t','u','v']:
          vlon=f'glam{gridType}'
          if vlon not in msh.keys():
            raise RuntimeError(f"Cannot find {gridType} longitude (glam{gridType}) in {msh.keys()}.")
          vlat=f'gphi{gridType}'
          if vlat not in msh.keys():
            raise RuntimeError(f"Cannot find {gridType} latitude (gphi{mgridType}) in {msh.keys()}.")

          # get boundary coordinates for the desired grid
          blon=np.full(np.shape(bdy[f'nbi{gridType}']),np.nan)
          blat=blon.copy()
          shp0=np.shape(blon)
          blon=(msh[vlon].values.squeeze()[bdy[f'nbj{gridType}'].values.ravel(),bdy[f'nbi{gridType}'].values.ravel()]).reshape(shp0)
          blat=(msh[vlat].values.squeeze()[bdy[f'nbj{gridType}'].values.ravel(),bdy[f'nbi{gridType}'].values.ravel()]).reshape(shp0)

          # iteratively adjust extent of domain
          bN=np.nanmax([bN,np.nanmax(blat)])
          bS=np.nanmin([bS,np.nanmin(blat)])
          bE=np.nanmax([bE,np.nanmax(blon[:,-1])]) # assumes left-most and right-most points are the correct edges...
          bW=np.nanmin([bW,np.nanmin(blon[:,0])])

          # make some 'data' for the temporary file
          nav_ones=np.ones_like(blon)

          # convert to dataset
          bout=xr.Dataset.from_dict(
            {'longitude':{'dims':('y','x'),'data':blon,'attrs':{'_CoordinateAxisType':'Lon','units':'degrees_east'}},
            'latitude':{'dims':('y','x'),'data':blat,'attrs':{'_CoordinateAxisType':'Lat','units':'degrees_north'}},
            f'{gridType}_ones':{'dims':('y','x'),'data':nav_ones,'attrs':{'coordinates':f'latitude longitude'}}})
          # write to temporary netCDF file
          bout.to_netcdf(f'bdy.{gridType}.{bbase}.tmp.nc')

    return bN, bS, bE, bW, bbase

def checkFullYear(frcFile: str) -> None:
    """
    Some CMORized files don't contain a full year of data (e.g., missing one time step).
    Rectify that by duplicating time steps.

    Input:
        frcFile - file name to check and modify if necessary
    Output:
        Saves frcFile with appended data.
    """
    with xr.open_dataset(frcFile) as yrchk:
        # times in the file
        time=yrchk['time'].values
        # identify time step in the file
        tstep=np.nanmean(np.diff(time))
        dstep=tstep.seconds/(60*60*24)+tstep.days
        # get total number of times available in the file
        ninf=len(time)
        # get total number of times that should be in the annual file
        nexp=int(np.floor(365./dstep))
        # fix missing time step
        if ninf == nexp-1:
            print("  Not enough data in file.")
            print("  Timestep  Days  N in File  N Expected  First Time Last Time")
            print(f"  {tstep} {dstep} {ninf} {nexp} {time[0]} {time[-1]}")
            if time[0].hour <= tstep.seconds/(60*60):
                print("  -> Repeating final step at end.")
                subproc(f"ncks -d time,-1 {frcFile} -O {frcFile}.end\n")
            else:
                print("  -> Repeating initial time step at beginning.\n")
                subproc(f"ncks -d time,0 {frcFile} -O {frcFile}.beg")
        else:
            print("  -> no adjustment")
    # append as necessary
    if os.path.isfile(f"{frcFile}.end"):
        subproc(f"ncrcat {frcFile} {frcFile}.end -O {frcFile}")
        subproc(f"rm -f  {frcFile}.end")
    if os.path.isfile(f"{frcFile}.beg"):
        subproc(f"ncrcat {frcFile}.beg {frcFile} -O {frcFile}")
        subproc(f"rm -f  {frcFile}.beg")
    return

def addMetaData(args: Namespace, outFile: str) -> None:
    """
    Add the values stored in args as global metadata.
    
    Inputs:
        args - args namespace
        outFile - file to which metadata are to be added
    """

    err=subscript(f"ncatted -h -a remap_history,global,c,c,'File remapped using remap_canesm on {dt.now()} according to following args-*' {outFile} -O {outFile}")
    aDict=args.__dict__
    for aA, aV in vars(args).items():
        if not aA in {'varattrs',}: # set of keys to exclude
            err=subscript(f"ncatted -h -a args-{aA},global,c,c,'{aV}' {outFile} -O {outFile}")

    return

def getZ(meshFile: str, outFile: str) -> None:
    """
    Get a file with just z coordinates.

    Inputs:
        meshFile - path to netCDF file containing grid coordiantes (str)
        outFile - path/name of desired output file (str)
    Output:
        zz - Depth array
        Writes outFile with depths for re-use
    """
    if not os.path.isfile(f'{outFile}.onlyz.tmp.txt'):
        # look for a 3D variable that is related to depth
        dVrs=['nav_lev','depth','lev','deptht','gdept_1d']
        zz=None
        # first look for 1d depth variable:
        with xr.open_dataset(meshFile) as mF:
            for dV in dVrs:
              if dV in mF.keys():
                if len(np.shape(np.squeeze(mF[dV].values)))==1:
                   zz=np.squeeze(mF[dV].values)
                break
            if zz is None: # depths not yet found; check 3d(4d) variable coordinates, assuming typical dimension order ([t,]z,y,x)
                for dV in ['e3t_0','tmask','gdept_0','votemper','thetao', 'temperature','bigthetao']:
                    if dV in mF.keys():
                        dims=mF[dV].dims
                        zdim=None
                        if len(dims)==4:
                            zdim=dims[1]
                        elif len(dims)==3:
                            zdim=dims[0]
                        if (zdim is not None) and (len(np.shape(np.squeeze(mF[dV][zdim]))))==1:
                            if zdim in dVrs:
                                zz=np.squeeze(mF[dV][zdim].values)
                                break
                            else:
                                print(f'remap_utils.getZ: Unexpected depth variable candidate in {meshFile}:\n name:{zdim}\n'
                                        f' contents:{mF[dV][zdim].values}\n If OK, add to dVrs list; continuing search')
            if zz is not None:
                zout=','.join([str(el) for el in zz])
                with open(f'{outFile}.onlyz.tmp.txt','w') as ff:
                    ff.write(zout)
            else:
                raise RuntimeError(f"Cannot find depth coordinate in {meshFile}: {mF.keys()}.")
    else:
        with open(f'{outFile}.onlyz.tmp.txt','r') as ff:
            zout=ff.read()
    return zout

def intZ(inFile: str, outFile: str, dpth_txt: str) -> None:
    """
    Interpolate in z-coordinates.

    Inputs:
        inFile - original path/name of file to be interpolated (str)
        outFile - path/name of desired output file (str)
        dpth_txt - comma separated z coordiantes (e.g., output from getZ) (str)
    Output:
        Writes outFile interpolated to zFile coordinates
    """

    cmd=f"cdo -w --no_history intlevel,extrapolate=True,level={dpth_txt} {inFile} {outFile}.int.tmp.nc"
    err=subproc(cmd)
    # fill any missing values vertically
    subproc(f"cdo -w --no_history vertfillmiss {outFile}.int.tmp.nc {outFile}")
    
    return

def cellAreas(meshFile: str) -> np.ndarray:
    """
    Calculate grid cell area from a given mesh

    Input:
        meshFile - path to file containing e1t and e2t variables
                   (grid cell dimensions)
    Output:
        gridArea - area of grid cells (float)
    """
    with xr.open_dataset(meshFile) as mF:
        e1t = mF['e1t'].values.squeeze() # y,x
        e2t = mF['e2t'].values.squeeze() # y,x

        # calulate grid area
        gridArea = e1t*e2t

    return gridArea

def splitCMD(cmd: str) -> List[str]:
    """
    Split a command, preserving values in quotations.

    Input:
        cmd - string of desired command
    Output:
        Returns string split into a list, preserving quotation marks
    """
    if "\"" in cmd or "(" in cmd or "'" in cmd:
        # remove leading/trailing spaces
        cmd=cmd.strip(" ")
        # split, preserving brackets and quotation marks
        nb_brackets=0; nb_quotes=0 ; nb_quote=0
        l=[0]
        for iC,cC in enumerate(cmd):
            if cC=="(":
                nb_brackets+=1
            elif cC==")":
                nb_brackets-=1
            elif cC=="\"" and nb_quotes==0:
                nb_quotes+=1
            elif cC=="\"" and nb_quotes==1:
                nb_quotes-=1
            elif cC=="'" and nb_quote==0:
                nb_quote+=1
            elif cC=="'" and nb_quote==1:
                nb_quote-=1
            elif cC==" " and nb_brackets==0 and nb_quotes==0 and nb_quote==0:
                l.append(iC)
        l.append(len(cmd))
        qbsplit=[cmd[i:j].strip(" ") for i,j in zip(l,l[1:])]
        return qbsplit
    else:
        return cmd.split(" ")

def subproc(cmd: Union[str, List[str]]) -> bytes:
    """
    Run a subprocess command in shell and check if successful.

    Input:
        cmd - list of strings to pass as command to subprocess
              If not a list, splits by spaces; unless it is the
              path to a shell script, in which case it runs the script.
              All options avoid invoking shell=True
    Runs:
        sbpr=subprocess.run(cmd.split(' '),capture_output=True)
    """
    if type(cmd) is list or (".sh" in cmd and " " not in cmd):
        # list or shell script passed
        sbpr=subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    else:
        # split by spaces, preserving quotation marks
        sbpr=subprocess.run(splitCMD(cmd), stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if sbpr.returncode > 0:
        raise RuntimeError(f"\n{cmd}\n\n{sbpr.stdout.decode()}\n{sbpr.stderr.decode()}")

    return sbpr.stderr

def subscript(cmd: str) -> bytes:
    """
    Create a temporary shell script and run it.

    Input:
        cmd - string command 
    """

    with open("tmp.sh","w") as shFile:
        shFile.write(f"#!/bin/bash\n\n{cmd}\n")
    err=subproc("chmod +x tmp.sh")
    err=subproc("./tmp.sh")          # run temporary shell script
    err=subproc("rm -f tmp.sh")    # remove temporary shell script

    return

def changeCoords(inFile: str, outFile: str) -> None:
    """
    Use ncatted to change coordinate name and ensure CDO-compliant.

    Inputs:
        inFile: input file name
        outFile: file name for output
    Output:
        Writes to output file name
    """

    err=subproc(f"ncatted -h -a _CoordinateAxisType,nav_lon,o,c,Lon -a units,nav_lon,o,c,degrees_east -a _CoordinateAxisType,nav_lat,o,c,Lat -a units,nav_lat,o,c,degrees_north {inFile} -O {outFile}")

    return

def addCoords(varName: str, fName: str) -> None:
    """
    Add nav_lat and nav_lon coordinates to netCDF variable.

    Inputs:
        varName - variable name to add coordinates
        fName - path to file to add coordinate info (file is change in place)
    """
    
    err=subscript(f"ncatted -h -a coordinates,{varName},o,c,'nav_lat nav_lon' {fName} -O {fName}")

    return

def selYear(year1: int, year2: int, inFile: str, outFile: str) -> None:
    """
    Use cdo selyear to getonly desired years in file.

    Inputs:
        year1/year2 - desired years (start and end of range)
        inFile - path to input file
        outFile - path to output file
    Output:
        Writes new file at outFile with desired year.
    """
    
    err=subproc(f"cdo --no_history selyear,{year1}/{year2} {inFile} {outFile}")

    return

def concatNCdim(inFiles: List[str], outFile: str, concatDim: str) -> None:
    """
    Concatenate two netCDF files along the non record dimension using xarray.
    
    Inputs:
        inFiles - list of full paths to all files for concatenation
        outFile - full path to output file for concatenation
        concatDim - dimension over which to concatenate

    Outputs:
        Write outFile with concatenated field.
    """

    concatDS=[]
    for iF,fl in enumerate(inFiles):
        if os.path.isfile(fl):
            concatDS.append(xr.open_dataset(fl))
    if len(concatDS) > 0:
        dsOut=xr.concat(concatDS,dim=concatDim)
        dsOut.to_netcdf(outFile)
        for ds in concatDS:
            ds.close()

    return

def selBox(lon1: float, lon2: float, lat1: float, lat2: float, inFile: str, outFile: str) -> None:
    """
    Use cdo sellonlatbox to restrict the file domain.

    Inputs:
        lon1 - Westernmost longitude
        lon2 - Easternmost longitude
        lat1 - Southernmost latitude
        lat2 - Northernmost latitude
        inFile - path to input file
        outFile - path to output file
    Output:
        Writes new file at outFile with restricted domain
    """
    
    # get the reference frame for the input dataset
    ref=360
    with xr.open_dataset(inFile) as inF:
        lonIn=None
        for vV in inF.keys():
            if ('lon' in vV.lower() or 'glam' in vV.lower()) and ('vert' not in vV.lower() and 'bound' not in vV.lower()):
                lonIn=vV
                break
        if lonIn is None:
            for vV in list(inF.dims):
                if ('lon' in vV.lower() or 'glam' in vV.lower() or vV in ['x','i']) and ('vert' not in vV.lower() and 'bound' not in vV.lower()):
                    lonIn=vV
                    break
            if lonIn is None:
                sys.exit(f"selBox: Cannot identify input longitude!\nNot in {inFile}\n{inF}")
        lnMin=np.nanmin(inF[lonIn].values)
        if lnMin < 0: ref=180
        # get record dimensions
        recDims=list(inF.encoding["unlimited_dims"])
        if len(recDims) == 0:
            recDims=None
        # get longitudinal dimension
        try: 
            lonDim=inF[lonIn].dims[-1]
        except:
            lonDim=lonIn

    # Wrapping around dateline or meridian doesn't always work depending on how files are constructed
    # Does N/S selection first to get rid of some extra points and then concatenates E&W portions
    lon1=np.mod(lon1,360.)
    lon2=np.mod(lon2,360.)
    if np.abs(lon1)==180 and np.abs(lon2)==180:
        lon1=int(-180)
    if ref == 360:
        if lon2 < lon1:
            # wraps meridian
            err=subproc(f"cdo --no_history sellonlatbox,0,360,{lat1},{lat2} {inFile} {outFile}.ns")
            err=subproc(f"cdo --no_history sellonlatbox,{lon1},360,-90,90 {outFile}.ns {outFile}.east")
            err=subproc(f"cdo --no_history sellonlatbox,0,{lon2},-90,90 {outFile}.ns {outFile}.west")
            try:
                concatNCdim([f"{outFile}.east",f"{outFile}.west"], outFile, lonDim)
            except:
                concatNCdim([f"{outFile}.east",f"{outFile}.west"], outFile, lonIn)
        else:
            err=subproc(f"cdo --no_history sellonlatbox,{lon1},{lon2},{lat1},{lat2} {inFile} {outFile}")
    else:
        lon1=np.mod(lon1+180.,360.)-180.
        lon2=np.mod(lon2+180.,360.)-180.
        # float of -180 to 180 is problematic for some reason...
        if np.abs(lon1)==180 and np.abs(lon2)==180:
            lon1=int(-180)
            lon2=int(180)
        if lon2 < lon1:
            # wraps dateline
            err=subproc(f"cdo --no_history sellonlatbox,-180,180,{lat1},{lat2} {inFile} {outFile}.ns")
            err=subproc(f"cdo --no_history sellonlatbox,{lon1},180,-90,90 {outFile}.ns {outFile}.east")
            err=subproc(f"cdo --no_history sellonlatbox,-180,{lon2},-90,90 {outFile}.ns {outFile}.west")
            try:
                concatNCdim([f"{outFile}.east",f"{outFile}.west"], outFile, lonDim)
            except:
                concatNCdim([f"{outFile}.east",f"{outFile}.west"], outFile, lonIn)
        else:
            err=subproc(f"cdo --no_history sellonlatbox,{lon1},{lon2},{lat1},{lat2} {inFile} {outFile}")

    return

def fillMiss2(inFile: str, outFile: str) -> None:
    """
    Use cdo fillmiss2,2 to fill any gaps in file.

    Inputs:
        inFile - path to input file
        outFile - path for writing new filled file
    Output:
        writes filled file to outFile
    """

    err=subproc(f"cdo -w --no_history fillmiss2,2 {inFile} {outFile}")

    return

def smoothField(inFile: str, outFile: str, radius: Optional[float] = 1.05) -> None:
    """
    Use cdo smooth to smooth a field. This will also
    help to fill any neighbouring gaps.
    (https://code.mpimet.mpg.de/boards/53/topics/4511)
    Smooths over max 1.5 degrees or 3 cells (whichever
    is smaller)

    Inputs:
        inFile - path to input file
        outFile - path for writing new filled file
        radius - in degrees; default 1.05
    Output:
        writes filled file to outFile

    """

    #err=subproc(f"cdo -w --no_history smooth,radius={radius}deg {inFile} {outFile}")
    err=subproc(f"cdo -w smooth,radius={radius}deg {inFile} {outFile}")

    return

def setMiss2nn(inFile: str, outFile: str) -> None:
    """
    Use cdo setmisstonn to fill any gaps in file.

    Inputs:
        inFile - path to input file
        outFile - path for writing new filled file
    Output:
        writes filled file to outFile
    """

    err=subproc(f"cdo -w --no_history setmisstonn {inFile} {outFile}")

    return

def remap(grdFile: str, inFile: str, outFile: str, method: Optional[str] = 'remapbil') -> None:
    """
    Use cdo with optionally specified method (defaults to remapbil) to remap from input file to a new grid.

    Inputs:
        grdFile - path grid file to which you want to remap
        inFile - path to original file on original grid
        outFile - path for writing new file remapped to grdFile
        method - remapdis (default), remapbil, remapnn or other cdo method with identical syntax
    Output:
        Writes remapped field to outFile.
    """

    err=subproc(f"cdo -w --no_history {method},{grdFile} {inFile} {outFile}")

    return

def mulC(C: float, inFile: str, outFile: str) -> None:
    """
    Use cdo mulc to multiply by constant

    Inputs:
        C - constant multiplier
        inFile - path to original file on original grid
        outFile - path for writing new file remapped to grdFile
    Output:
        Writes field to outFile.
    """

    err=subproc(f"cdo -mulc,{C} {inFile} {outFile}")

    return

def cleanTmp(pattern: str) -> None:
    """
    Clean all files matching the desired pattern.
    """
    rmFiles="rm -f"
    for fF in glob.glob(pattern,recursive=True):
        rmFiles+=f" {fF}"

    err=subproc(rmFiles)

    return

def maskRestartVar(var2mask: str, maskFile: str, varFile: str) -> str:
    """
    Identify the appropriate mask for a variable in a restart file.
    Attempts to infer from how the mask is applied.

    Inputs:
      var2mask - name of variable to check
      maskFile - path to file containing t, u, v, f, and w masks
      varFile - file containing var2mask

    Outputs:
      maskName - name of the mask; if only surface, appends 0 (e.g., tmask or tmask0)
                 If no mask is requuired, returns None
    """

    def checkIfSame(varIn):
      """
      Check if all values are identical.
      """
      allSame=False
      if np.nanmin(v2check)==np.nanmax(v2check):
        allSame=True
    
      return allSame
    
    def landVar(varIn,maskIn,hasZ,ocn=False):
      """
      Mask the variable.
      """
      if ocn:
        maskIn=np.invert(maskIn)
      if hasZ:
        maskedVar=varIn[maskIn]
      else:
        maskedVar=varIn[maskIn[0,:,:]]
    
      return maskedVar
    
    def check0Land(varIn,masksIn,hasZ):
      """
      Check if all values are 0 in "land" for each mask.
      """
      ms=[] ; foundMask=False
      for mm in masksIn.keys():
        vLand=landVar(varIn,masksIn[mm],hasZ)
        if np.logical_and(np.nanmax(vLand)==0,np.nanmin(vLand)==0):
          foundMask=True
          ms.append(mm)
      return ms, foundMask
    
    def checkSameLand(varIn,masksIn,hasZ):
      """
      Check if non-0 land values are identical in specified grids.
      """
      ms=[] ; foundMask=False
      for mm in masksIn.keys():
        vLand=landVar(varIn,masksIn[mm],hasZ)
        vLand=vLand[vLand!=0]
        if np.nanmax(vLand)==np.nanmin(vLand):
          foundMask=True
          ms.append(mm)
      return ms, foundMask

    def plotUncertain(v4plot,mask4plot,hasZ):
      """
      Plot variables with unknown masks.
      """
      import matplotlib as mpl
      mpl.use('Agg')
      import matplotlib.pyplot as plt

      for mm in mask4plot.keys():
        for ii in [0,1]:
          msk=mask4plot[mm].copy()
          if ii == 1:
            msk=np.invert(msk)
          plt.close('all')
          v2plot=v4plot.copy()
          if hasZ:
            v2plot[msk]=np.nan
            v2plot=v2plot[0,:,:]
          else:
            v2plot[msk[0,:,:]]=np.nan
          plt.pcolor(v2plot)
          plt.colorbar()
          plt.title(f"{var2mask} | {mm}mask\n{np.nanmin(v2plot)}-{np.nanmax(v2plot)}")
          if ii==1:
            plt.savefig(f"{var2mask}_{mm}mask_land.png")
          else:
            plt.savefig(f"{var2mask}_{mm}mask_ocean.png")
          plt.close('all')

    with xr.open_dataset(maskFile) as msk:
      masks={}
      for mM in ['t','u','v','w','f']:
        if f"{mM}mask" in msk.keys():
          masks[mM]=msk[f'{mM}mask'].values==0
      with xr.open_dataset(varFile) as fIn:
          if 'x' not in fIn.variables[var2mask].dims and 'y' not in fIn.variables[var2mask].dims or var2mask == 'nav_lon' or var2mask == 'nav_lat':
            return None

          # prep variable and identify if it is 3D
          zVar=False ; k0='0'
          if 'nav_lev' in fIn.variables[var2mask].dims:
            zVar=True ; k0=''
          if 'numcat' in fIn.variables[var2mask].dims:
             v2check=fIn[var2mask].sum(dim='numcat',skipna=True).values.squeeze()
          else:
             v2check=fIn[var2mask].values.squeeze()

          # Don't bother masking if all values identical everywhere
          if checkIfSame(v2check):
            # No mask required
            return None

          # check which mask has all 0 values over land
          m0,fM=check0Land(v2check,masks,zVar)
          if fM and (len(m0) == 1):
            # only one mask has 0-values everywhere over land
            return f"{m0[0]}mask{k0}"

          # Check which mask has constant (but non-0) values over land
          if not fM:
            mS,fM=checkSameLand(v2check,masks,zVar)
            if fM and len(mS) == 1:
              # only one mask has constant (but non-0) values over land
              return f"{mS[0]}mask{k0}"
          else:
            mS=m0.copy()

          # Try defaulting to mask based on name or sequence
          if fM:
            mO=mS.copy()
          else:
            mO=list(masks.keys())
          for sV in ['u','v','w']:
            if var2mask[0]==sV and sV in mO and (var2mask not in ['v_ip','v_il']):
              m0,defaultMask=check0Land(v2check,{f'{sV}':masks[sV]},zVar)
              if not defaultMask:
                m0,defaultMask=checkSameLand(v2check,{f'{sV}':masks[sV]},zVar)
              if defaultMask:
                return f"{sV}mask{k0}"
          for mm in ['t','u','v','f','w']:
            mask2check={}
            if mm in mO:
                m0,defaultMask=check0Land(v2check,{f"{mm}":masks[mm]},zVar)
                if not defaultMask:
                  m0,defaultMask=checkSameLand(v2check,{f"{mm}":masks[mm]},zVar)
                if defaultMask:
                  return f"{mm}mask{k0}"

          # If made it this far, try hard coding some variables
          if var2mask in ['dissl','en']:
            if 'wmask' in masks.keys():
              return f'wmask{k0}'
            else:
              return f'tmask{k0}'
          elif var2mask[0]=='u':
            return f'umask{k0}'
          elif var2mask[0]=='v':
            return f'vmask{k0}'

          # otherwise error - mask cannot be automatically identified
          for mm in masks.keys():
            plotUncertain(v2check,masks,zVar)
          sys.exit(f"{var2mask}` : mask unknown!! No masks eliminate land")

def correctPrecip(precipFiles: List[str], y1: Optional[int] = None, y2: Optional[int] = None) -> List[str]:
    """
    Correct negative precipitation by setting pr to prsn where pr<prsn.
    Takes list of pr files and finds matching prsn file.
    Error if no matches found.

    Inputs:
      precipFiles: list of files containing pr
      y1/y2: years to select from input file (e.g., in case of multi-year files)
    Outputs:
      List of corrected files.
    """

    outList=[]
    for prF in precipFiles:
      print(prF)
      prsnF=prF.replace('/pr/','/prsn/').replace('/pr_','/prsn_')
      outPattern=os.path.basename(prF)
      if os.path.isfile(prsnF):
        if y1 is not None and y2 is not None:
          selYear(y1, y2, prF,f"{outPattern.replace('pr_','pry_')}.tmp.nc")
          selYear(y1, y2, prsnF,f"{outPattern.replace('pr_','prsny_')}.tmp.nc")
        else:
          subproc(f"ln -sf {prF} {outPattern.replace('pr_','pry_')}.tmp.nc")
          subproc(f"ln -sf {prsnF} {outPattern.replace('pr_','prsny_')}.tmp.nc")
        subproc(f"cdo --no_history merge {outPattern.replace('pr_','pry_')}.tmp.nc {outPattern.replace('pr_','prsny_')}.tmp.nc {outPattern.replace('pr_','pr2_')}.tmp.nc")
        subscript(f"ncap2 -s 'where(pr < prsn) pr=prsn' {outPattern.replace('pr_','pr2_')}.tmp.nc -O {outPattern.replace('pr_','totprec_')}.tmp.nc")
        subproc(f"ncks -x -v prsn {outPattern.replace('pr_','totprec_')}.tmp.nc -O {outPattern.replace('pr_','totprec_')}.tmp.nc")
      if os.path.isfile(f"{outPattern.replace('pr_','totprec_')}.tmp.nc"):
        outList.append(f"{outPattern.replace('pr_','totprec_')}.tmp.nc")

    if len(outList) == 0:
      raise RuntimeError(f"Could not apply precipitation correction!!")

    return outList

def convert2teos10(tIn: Optional[str] = None, sIn: Optional[str]=None, tfileIn: Optional[str]=None, sfileIn: Optional[str]=None, tfileOut: Optional[str]=None, sfileOut: Optional[str]=None, convertT: Optional[bool] = False, convertS: Optional[bool] = False) -> None:
    """
    Convert potential temperature and/or salinity to conservative temperature (CT) and/or preformed salinity (S*).
   
    Flag-based behavior: 
    convertT=True and convertS=True:
      convert potential temperature to CT and practical salinity to S*
    convertT=True and convertS=False:
      input salinity must be S*
      convert from potential temperature to CT
    convertT=False and convertS=True:
      T inputs not required (None)
      convert from psu to S*
    convertT=False and convertS=False:
      do nothing

    Inputs:
      tIn - name of potential temperature variable in fileIn or None if only converting S
      sIn - name of salinity variable in fileIn
      tfileIn - full path to input file containig tIn or None
      sfileIn - full path to input file containing sIn
      tfileOut - full path to output files or None
      sfileOut - full path to output files or None
      convertT - convert tIn to conservative temperature
      convertS - convert sIn to preformed salinity

    Outputs:
      Writes fileOut.
    """

    if not convertT and not convertS:
        print("Not converting to TEOS10 as both temperature and salinity are False")
        return

    rho_bsq = 1035.0  # Boussinesq reference density, kg.m-3
    grav = 9.81  # gravitational acceleration, m.s-2
    Pa2dbar = 1e-4  # conversion factor, dbar.Pa-1
    with xr.open_dataset(sfileIn) as sfin:
        # get longitude/latitude coordinate variables
        try:
            latvar,lonvar=sfin[sIn].encoding['coordinates'].split()
        except:
            # find coordinate variables
            foundLon=False ; foundLat=False
        for lnv in ['longitude','nav_lon','lon']:
            if lnv in sfin.keys():
                lonvar=lnv
                foundLon=True
                break
        for ltv in ['latitude','nav_lat','lat']:
            if ltv in sfin.keys():
                latvar=ltv
                foundLat=True
                break
        if not foundLon or not foundLat:
            sys.exit(f"Cannot perform teos10 salinity conversion: no coordinates found in {sfin.keys()}")

        if convertS:
            # create S output dataset
            Sfout=sfin.copy()
            Sfout=Sfout.drop_vars([sIn])
            try:
                Sfout=Sfout.drop_vars([tIn])
            except:
                pass

            # get depth and convert to pressure
            foundDepth=False
            for zV in ['depth','deptht','lev','nav_lev']:
                if zV in sfin.keys():
                    P = grav * rho_bsq * Pa2dbar * sfin[zV]  # [dbar]
                    foundDepth=True
                    break
            if not foundDepth:
                sys.exit(f"Cannot perform teos10 salinity conversion: no depth variable found in {sfin.keys()}")

            # convert using GSW
            Sstar = gsw.Sstar_from_SP(sfin[sIn], P, sfin[lonvar], sfin[latvar]).rename('preformed_salinity')
            Sattrs={'units':'g/kg','long_name':f"Preformed Salinity converted by GSW v{gsw.__version__} `Sstar_from_SP` from sea_water_practical_salinity and standard depth levels converted to Pressure using a Boussinesq reference density of {rho_bsq:.4f} kg/m3 and gravitational acceleration of {grav:.4f} m/s2.", \
                'standard_name':'sea_water_preformed_salinity','coordinates':f'{latvar} {lonvar}'}
            for aA in Sattrs.keys():
                Sstar.attrs[aA]=Sattrs[aA]
            Sfout['preformed_salinity']=Sstar
            sencoding={'preformed_salinity':{"dtype": "float32"}}
            # write to file
            Sfout.to_netcdf(sfileOut, encoding=sencoding)
        else:
            Sstar = sfin[sIn]

        if convertT:
            with xr.open_dataset(tfileIn) as tfin:
                # create T output dataset
                Tfout=tfin.copy()
                Tfout=Tfout.drop_vars([tIn])
                try:
                    Tfout=Tfout.drop_vars([sIn])
                except:
                    pass

                # convert using GSW
                CT = gsw.CT_from_pt(Sstar, tfin[tIn]).rename('conservative_temperature')

            Tattrs={'units':'degC','long_name':f"Conservative Temperature  converted by GSW v{gsw.__version__} `CT_from_pt` from sea_water_Preformed_Salinity and sea_water_potential_temperature.", \
                'standard_name':'sea_water_Conservative_Temperature','coordinates':f'{latvar} {lonvar}'}
            for aA in Tattrs.keys():
                CT.attrs[aA]=Tattrs[aA]
            Tfout['conservative_temperature']=CT
            tencoding={'conservative_temperature':{"dtype": "float32"}}
            # write to file
            Tfout.to_netcdf(tfileOut, encoding=tencoding)

    return


def his2cmor(var4cmor: str, fYear: int, fOut: str, args: Namespace, bN: Optional[float] = 90.0, bS: Optional[float] = -90.0) -> str:
    """
    Naive conversion from history files to a "CMOR-like" file (i.e., changes variable names, coordinates, etc.)

    Inputs:
        var4cmor - variable name (str)
        fYear - desired file year (int)
        fOut - output file name/path for new "CMOR-like" file (str)
        args - args passed to remap_canesm.py
    Output:
        Writes a new "CMOR-like" file to fOut
    """
    if args.parent_name.lower()=='glorys':
        swappedTheta=False
        if var4cmor=='bigthetao':
          swappedThetao=True
          var4cmor='thetao'
        ftype={'thetao':'grid_[tT]','so':'grid_[tT]','zos':'grid_[tT]','uo':'grid_[tT]','vo':'grid_[tT]'}
    else:
        ftype={'bigthetao':'grid_[tT]','thetao':'grid_[tT]','so':'grid_[tT]','zos':'grid_[tT]','uo':'grid_[uU]','vo':'grid_[vV]'}
    lev={'grid_[tT]':'deptht','grid_[uU]':'depthu','grid_[vV]':'depthv'}

    # find correct file
    pPath=args.parent_path.split('nc_output')[0]
    varPath=os.path.join(pPath,f"mc_{args.parent_name.replace('CanESM5-NEMO4-','')}_{fYear}_*{ftype[var4cmor]}.nc*")
    
    # find all files that match format
    flist=np.array(sorted(glob.glob(varPath,recursive=True)))
    if len(flist)==0 and 'glorys' in args.parent_name.lower():
      varPath=os.path.join(pPath,f"cmems_mod_glo_*{fYear}*.nc")
      flist=np.array(sorted(glob.glob(varPath,recursive=True)))
      # keep only files that contain variable name or "multi-var"
      flist=flist[np.array([np.logical_or(var4cmor in fle,'multi-var' in fle) for fle in flist])]

    if len(flist) == 0:
        sys.exit("No files found for conversion in {varPath}!")
    else:
        # get highest value of file version
        hisFile=flist[-1]
        cmfile=f"{fOut.replace('VAR',var4cmor)}.{var4cmor}.2cmor.tmp.nc"
        
        # slice file to get desired variable
        if bN < 90 or bS > -90:
          selBox(-180, 180, bS, bN, hisFile, cmfile)
        else:
          err=subproc(f"cp {hisFile} {cmfile}")
        # rename coordinates (if applicable)
        err=subproc(f"ncrename -h -d .x,i -d .y,j -d .longitude,i -d .latitude,j -v .nav_lon,longitude -v .nav_lat,latitude {cmfile} -O {cmfile}")
        # rename vertical coordinate (if applicable)
        # either a grid-specific name, or just generic 'depth'
        err=subproc(f"ncrename -h -d .{lev[ftype[var4cmor]]},lev {cmfile} -O {cmfile}")
        err=subproc(f"ncrename -h -d .depth,lev {cmfile} -O {cmfile}")
        try:
          err=subscript(f"ncrename -h -a coordinates,{var4cmor},o,c,'latitude longitude' {cmfile} -O {cmfile}")
        except:
          err=subscript(f"ncatted -h -a coordinates,{var4cmor},o,c,'latitude longitude' {cmfile} -O {cmfile}")
        # add gridded lat/lon if necessary
        with xr.open_dataset(cmfile) as cmtmp:
            shp=np.shape(cmtmp.latitude.values)
            try:
                shpi=shp[1]
                shpj=shp[0]
                reLat=False
            except:
                ln=cmtmp.longitude.values
                lt=cmtmp.latitude.values
                LN,LT=np.meshgrid(ln,lt)
                shpi=len(ln)
                shpj=len(lt)
                reLat=True
        #add dimension variables to file         
        with xr.open_dataset(cmfile) as cmtmp:
            if var4cmor=='zos':
                ij=xr.Dataset.from_dict(
                    {'i':{'dims':('i'),'data':range(shpi),'attrs':{'units':'1','long_name':'first spatial index for variables stored on an unstructured grid'}},
                    'j':{'dims':('j'),'data':range(shpj),'attrs':{'units':'1','long_name':'second spatial index for variables stored on an unstructured grid'}}})
            else:
                with xr.open_dataset(hisFile) as hstmp:
                    try:
                        depth=hstmp.variables[lev[ftype[var4cmor]]]
                    except:
                        try:
                            depth=hstmp.variables['lev']
                        except:
                            depth=hstmp.variables['depth']
                    ij=xr.Dataset.from_dict(
                        {'i':{'dims':('i'),'data':range(shpi),'attrs':{'units':'1','long_name':'first spatial index for variables stored on an unstructured grid'}},
                        'j':{'dims':('j'),'data':range(shpj),'attrs':{'units':'1','long_name':'second spatial index for variables stored on an unstructured grid'}},
                        'lev':{'dims':('lev'),'data':depth,'attrs':{'long_name':"Vertical T levels",'units':'m','positive':"down",'axis':"Z"}}})
            cmtmp2=xr.merge([cmtmp,ij])
            cmtmp2.to_netcdf(f'{cmfile}.ij.tmp.nc')
            if 'zos' not in cmfile:
              err=subproc(f"ncatted -h -a positive,lev,o,c,down {cmfile}.ij.tmp.nc -O {cmfile}.ij.tmp.nc")
              err=subproc(f"ncatted -h -a axis,lev,o,c,Z {cmfile}.ij.tmp.nc -O {cmfile}.ij.tmp.nc")
        if reLat:
            # want lat/lon to be gridded, not vectors
            # remove lon & lat from file
            err=subproc(f"ncks -v {var4cmor} {cmfile}.ij.tmp.nc -O {cmfile}.nolonlat.tmp.nc")
            lnlt=xr.Dataset.from_dict(
                    {'longitude':{'dims':('j','i'),'data':LN,'attrs':{'_CoordinateAxisType':'Lon','units':'degrees_east'}},
                     'latitude':{'dims':('j','i'),'data':LT,'attrs':{'_CoordinateAxisType':'Lat','units':'degrees_north'}}})
            lnlt.to_netcdf(f'{cmfile}.lonlat.tmp.nc')
            err=subproc(f"cdo merge {cmfile}.nolonlat.tmp.nc {cmfile}.lonlat.tmp.nc {cmfile}.gridded.tmp.nc")
            err=subproc(f"ncrename -v .longitude,xorig -v .latitude,yorig -v .longitude_2,longitude -v .latitude_2,latitude {cmfile}.gridded.tmp.nc -O {cmfile}.gridded.tmp.nc")
            err=subscript(f"ncatted -h -a coordinates,{var4cmor},o,c,'latitude longitude' {cmfile}.gridded.tmp.nc -O {cmfile}.gridded.tmp.nc")
            cmfile=[f'{cmfile}.gridded.tmp.nc']
        else:
            cmfile=[f'{cmfile}.ij.tmp.nc']

    if args.parent_name.lower()=='glorys':
        if swappedTheta:
          subproc(f"ncrename -h -v thetao,bigthetao {cmfile} -O {cmfile}")

    return cmfile

def concatFiles(catvarlist: list, ftemplateIn: str, fnameOut: str) -> None:
    """
    Move concatenation to function for re-use
    Inputs:
        catvarlist - list of variable names to combine (list)
        ftemplateIn - format of files to look for, where VV will be replaced by each variable name in turn (str)
        fnameOut - output file name (str)
    Output:
        Writes a new file to fnameOut and returns error from merge step
    """
    
    flist=[]; ccount=0
    for vC in catvarlist:
        vV,_=splitVar(vC)
        fname=ftemplateIn.replace('VV',vV) 
        if os.path.isfile(fname):
            print(f"Adding: {fname}")
            flist.append(fname)
            ccount+=1
        else:
            print(f"{fname} does not exist")
    if ccount > 0:
        if os.path.isfile(fnameOut):
            err=subproc(f"rm -f  {fnameOut}")
        err1=subproc(f"cdo merge {' '.join(flist)} {fnameOut}")
        # remove individual variable files
        err=subproc(f"rm -f {' '.join(flist)}")
    return err1 

def oras5files(vV: str, year: int, args: Namespace) -> list:
    """
    ADD DESCRIPTION
    """
    fls=sorted(glob.glob(os.path.join(args.parent_path,f"{args.trdict[vV]}_ORAS5_1m_{int(year):04}??_grid_*_02.nc")))
    flstr=' '.join(fls)
    subproc(f"ncrcat -h -O {flstr} oras5_{vV}_y{int(year):04}.tmp.nc")
    subproc(f"ncrename -v {args.trdict[vV]},{vV} oras5_{vV}_y{int(year):04}.tmp.nc")
    # convert salinity from EOS-80 to TEOS-10 compatible
    if vV=='so':
        subproc(shlex.split(f"cdo expr,'{vV}={vV}*35.16504/35.0' oras5_{vV}_y{int(year):04}.tmp.nc oras5_{vV}_y{int(year):04}.c.tmp.nc"))
        subproc(f"mv oras5_{vV}_y{int(year):04}.c.tmp.nc oras5_{vV}_y{int(year):04}.tmp.nc")
        print('Salinity converted *35.16504/35.')
    subproc(f"ncrename -d x,i -v nav_lon,longitude oras5_{vV}_y{int(year):04}.tmp.nc")
    subproc(f"ncrename -d y,j -v nav_lat,latitude oras5_{vV}_y{int(year):04}.tmp.nc")
    subproc(shlex.split(f"ncatted -a coordinates,{vV},m,c,'latitude longitude' oras5_{vV}_y{int(year):04}.tmp.nc"))
    subproc(f"ncrename -d time_counter,time -v time_counter,time oras5_{vV}_y{int(year):04}.tmp.nc")
    #subproc(f"ncrename -d x,i -d y,j oras5_{vV}_y{int(year):04}.nc")
    return [f"oras5_{vV}_y{int(year):04}.tmp.nc",]

def fixVelocities(vFile: str, outVFile: str) -> str:
    """
    Flip meridional velocities in the "northern" portion of a domain (if applicable)
    
    Inputs:
        vFile - file name/path containing velocities (str)
        outVFile - file name/path with flipped velocities (str)
    Output:
        Writes flipped velocities to outVFile

    NOTE: This is only relevant for, e.g., the CREG domain, which has an inverted Pacific Ocean
    """
    with xr.open_dataset(vFile) as vds:
        if 'vo' in vds.keys() or 'uo' in vds.keys():
            # history or CMORized file
            vV='vo'; uU='uo'
            if 'nav_lon' in vds.keys():
                # history file
                lt='nav_lat'; ydim='y'
            else:
                lt='latitude'; ydim='j'
            velFile=True
        elif 'vn' in vds.keys():
            # restart file
            vV='vn'; uU='un'
            lt='nav_lat'; ydim='y'
            velFile=True
        else:
            velFile=False
            outVFile=vFile
            print(f'Velocity not found in {vFile}.')

        if velFile:
            # check if sorted order is identical to original order
            vlat=vds[lt].values
            vInFile=False ; uInFile=False
            try:
                # may only have v in file
                vlat[np.isnan(vds[vV].values[0,0,:,:])]=np.nan
                vInFile=True
            except:
                # may only have u in file
                vlat[np.isnan(vds[uU].values[0,0,:,:])]=np.nan
                uInFile=True
            iX=np.argmax(np.nanmax(vlat,axis=0)) ; vlat=vlat[:,iX]
            vy=vds[ydim].values
            if np.nansum(np.abs(vy-np.argsort(vlat)))!=0 and np.nanmax(vlat) > 70:
                # there is a transition over the pole if latitudes are not monotonic
                # i.e., sorting doesn't match index order
                # restrict to only search near pole
                i90=vlat>80
                vy=vy[i90]
                vlat=vlat[i90]
                
                # find transition by looping over latitudes from top
                iTransY=None
                for iY,VY in enumerate(vy):
                    # check if latitude is larger than previous
                    # if not, then assume transition point and break
                    if vlat[iY] < vlat[iY-1]:
                        iTransY=VY
                        break
                if iTransY is not None:
                    # create mask with negative signs in "northern" portion
                    if vInFile:
                        nMask=np.ones(np.shape(vds[vV].values))
                    else:
                        nMask=np.ones(np.shape(vds[uU].values))
                    nMask[:,:,iTransY::,:]=-1
                    # replace velocities with those multiplied by negative sign
                    if vInFile:
                        v2=nMask*vds[vV].values
                    try:
                        # u not always with v in file
                        u2=nMask*vds[uU].values
                        uInFile=True
                    except:
                        pass
                    # save velocities to new file
                    vds2=vds.copy()
                    if vInFile:
                        vds2[vV][:]=v2
                    if uInFile:
                        vds2[uU][:]=u2
                    if vV == 'vn':
                        # also adjust vb and 'ub'
                        if vInFile:
                            vds2['vb'][:]=nMask*vds['vb'].values
                        if uInFile:
                            vds2['ub'][:]=nMask*vds['ub'].values
                    vds2.to_netcdf(outVFile)
                    print(f'Saved {outVFile}')
                else:
                    outVFile=vFile

    return outVFile
