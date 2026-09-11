"""
These functions allow remapping of CMORized files to boundaries of a regional domain.

  bdy_remap : remaps/interpolate to boundaries
  bdy_slice : simply slices fields from original domain
              (e.g., in case where regional domain is just a subset)

Written by: Jonathan Izett (2024/2025)

"""

from argparse import Namespace
import glob
import numpy as np
import os
from scipy.interpolate import LinearNDInterpolator
import sys
import time
import xarray as xr
import shlex

# utilities for remapping
from remap_functions.remap_utils import addMetaData, checkBdyFile, checkMeshFile, cleanTmp, concatFiles, convert2teos10, fillMiss2, \
                                        getZ, his2cmor, intZ, matchFileYear, mulC, offsetYear, parseArgYears, remap, selBox, selYear, \
                                        setMiss2nn, smoothField, splitVar, subproc, subscript

def bdy_remap(args: Namespace) -> int:
    """
    Remap CMORized file onto boundary.

    Inputs:
        args - args passed to remap_canesm.py
    Outputs:
        Writes boundary condition files and 
        returns number of files processed.
    """

    print(f'Finding and processing boundaries from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    years=parseArgYears(args)

    # get output file name
    if args.outfile is None:
        # BDY gets replaced with north/south and YYYY gets replaced with the year
        outFile='obc_BDY_cantods025_yYYYY.nc'
    else:
        outFile=args.outfile

    # get extent of boundaries
    if args.bdyfile is not None:
        bN,bS,bE,bW,bbase=checkBdyFile(args.bdyfile,args.meshfile)
        blist=[bbase]
    else:
        # assumed boundary from grid
        blist=['north','south']
        for bdy in blist:
            # sub-sample meshfile to only include the boundary and 10 rows around it
            if bdy=='south':
                err=subproc(f"ncks -h -d y,1,10 grd.tmp.nc -O bdy.south.nc")
            elif bdy=='north':
                err=subproc(f"ncks -h -d y,-11,-2 grd.tmp.nc -O bdy.north.nc")
            # get the maximum latitude extent of the boundaries to slice file (quicker processing)
            with xr.open_dataset(f'bdy.{bdy}.nc') as ds0:
                # boundary max/min latitude and longitude
                bN=np.nanmax([bN,np.nanmax(ds0['nav_lat'].values)])
                bS=np.nanmin([bS,np.nanmin(ds0['nav_lat'].values)])
                bE=None ; bW=None
    if bW is None: bW=-180
    if bE is None: bE=180
    if bS is None: bS=-90
    if bN is None: bN=90
    if (bW != -180) or (bE != 180) or (bS != -90) or (bN != 90):
        bW=max([bW-args.Xdeg,-180])
        bE=min([bE-args.Xdeg,180])
        if bE < bW:
            bW=np.mod(bW,360.)
            bE=np.mod(bE,360.)

    # loop through each variable and interpolate to the regional boundaries
    vars2interp=list(args.trdict.keys())
    um2={el:args.umult.get(el,1) for el in vars2interp}
    if args.ts_var_in is not None:
        t_in=args.ts_var_in[0]
        s_in=args.ts_var_in[1]
    for iV,v2I in enumerate(vars2interp):
        vV,vP=splitVar(v2I)
        # get history file in format that matches CMORized files
        if int(args.his2cmor) != 1:
            varPath=os.path.join(args.parent_path,args.parent_experiment,args.parent_ensemble,f'**/glb/*mon/{vV}/{vP}/g*/v*/')
        
        # identify and process file based on desired year
        # can be slow on first pass, but then much quicker on subsequent years if reading from same file
        file0=''
        if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
            # get max and min years in forcing range
            mnY=np.inf; mxY=-np.inf
            for year in years:
                yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
                mnY=np.nanmin([mnY,yr])
                mxY=np.nanmax([mxY,yr])
        else:
            mnY=min(years); mxY=max(years)
        mnY=int(mnY)
        mxY=int(mxY)
        for year in years:
            print(f'{vV} - {year:04}')
            if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
                yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
                if int(args.his2cmor)==1:
                    file=his2cmor(vV,yr,outFile.replace('YYYY',f'{yr:04}'),args,bN=bN+args.Xdeg,bS=bS-args.Xdeg)
                    fdates=f'{yr}'
                    sameFile=False
                else:
                    file,fdates,sameFile=matchFileYear(yr,os.path.join(varPath,f'{vV}_*.nc'),file0=file0)
                    if file is None:
                      file,fdates,sameFile=matchFileYear(yr,os.path.join(varPath.replace(vP,'**').replace('**/glb','**'),f'{vV}_*.nc'),file0=file0)
            else:
                # find matching file
                if int(args.his2cmor)==1:
                    file=his2cmor(vV,year,outFile.replace('YYYY',f'{year:04}'),args,bN=bN+args.Xdeg,bS=bS-args.Xdeg)
                    fdates=f'{year}'
                    sameFile=False
                else:
                    file,fdates,sameFile=matchFileYear(year,os.path.join(varPath,f'{vV}_*.nc'),file0=file0)
                    if file is None:
                      file,fdates,sameFile=matchFileYear(year,os.path.join(varPath.replace(vP,'**').replace('**/glb','**'),f'{vV}_*.nc'),file0=file0)
                yr=int(year)

            if (file is not None) and (not sameFile):
                file0=file
                            
                # subsample srcFile to be within +/- X degrees of the boundary
                if len(file) > 1:
                    fstr=''
                    for fle in file:
                        fstr+=f'{fle} '
                    err=subproc(f"ncrcat -h {fstr} -O {outFile}.{vV}.concat.tmp.nc")
                else:
                    err=subproc(f"ln -sf {file[0]} {outFile}.{vV}.concat.tmp.nc")
                # restrict to desired lat and lon bounds
                if (bW != -180) or (bE != 180) or (bS != -90) or (bN != 90):
                    selBox(bW, bE, max([bS-args.Xdeg,-90]), min([bN+args.Xdeg,90]), f"{outFile}.{vV}.concat.tmp.nc", f"{outFile}.{vV}.sliced.tmp.nc")
                else:
                    subproc(f"ln -sf {outFile}.{vV}.concat.tmp.nc {outFile}.{vV}.sliced.tmp.nc") 

                # subsample file to only include desired years (Would this be better earlier to give slightly smaller files?)
                selYear(yr,yr,f"{outFile}.{vV}.sliced.tmp.nc", f"{outFile}.{vV}.sliced_{yr:04}.tmp.nc")

            if int(args.his2cmor)==1:
                subscript(f"rm -f {os.path.join(os.path.split(outFile)[0],f'*.{vV}.2cmor*tmp*.nc*')}")


    for year in years:
        if (args.iaf_year_offset is not None) and (args.iaf_loop_year is not None):
            yr=offsetYear(year,args.run_start_year,args.iaf_year_offset,args.iaf_loop_year)
        else:
            yr=int(year)

        # multiply by const if needed
        for v2I in vars2interp: # only original list: variable specific
            vV,vP=splitVar(v2I)
            # multiply by constant if required
            if um2[v2I]==1:
                err=subproc(f"mv {outFile}.{vV}.sliced_{yr:04}.tmp.nc {outFile}.{vV}.sliced2_{yr:04}.tmp.nc")
            else:
                mulC(um2[v2I], f"{outFile}.{vV}.sliced_{yr:04}.tmp.nc", f"{outFile}.{vV}.sliced2_{yr:04}.tmp.nc")
            for attr in args.varattrs[v2I].keys():
                err=subproc(f"cdo --no_history setattribute,{vV}@{attr}=\'{args.varattrs[v2I][attr]}\' {outFile}.{vV}.sliced2_{yr:04}.tmp.nc {outFile}.{vV}.sliced3_{yr:04}.tmp.nc")
                err=subproc(f"mv {outFile}.{vV}.sliced3_{yr:04}.tmp.nc {outFile}.{vV}.sliced2_{yr:04}.tmp.nc")

        # teos10 conversions
        if int(args.convertS2teos10)==1:
            sFile=f"{outFile}.{splitVar(s_in)[0]}.sliced2_{yr:04}.tmp.nc"
            if not os.path.isfile(sFile):
                sys.exit(f"Error: missing S BDY files for {yr:04}!")
            if int(args.convertT2teos10)==1: # T and S
                tFile=f"{outFile}.{t_in}.sliced2_{yr:04}.tmp.nc" 
                if not os.path.isfile(tFile):
                    sys.exit(f"Error: missing T BDY files for {yr:04}!")
                convert2teos10(tIn=splitVar(t_in)[0], sIn=splitVar(s_in)[0], tfileIn=tFile, sfileIn=sFile,
                        tfileOut=f"{outFile}.conservative_temperature.sliced2_{yr:04}.tmp.nc",
                        sfileOut=f"{outFile}.preformed_salinity.sliced2_{yr:04}.tmp.nc",convertT=True,convertS=True)
                # replace original T variable with converted one
                vars2interp.remove(t_in)
                vars2interp.append('conservative_temperature')
                for dd in (args.trdict, args.gridTypes):
                    dd['conservative_temperature']=dd.pop(t_in)
                args.varattrs.pop(t_in,None)
            else: #S only
                convert2teos10(sIn=splitVar(s_in)[0],sfileIn=sFile,
                        sfileOut=f"{outFile}.preformed_salinity.sliced2_{yr:04}.tmp.nc",convertT=False,convertS=True)
            # replace original S with converted one
            vars2interp.remove(s_in)
            vars2interp.append('preformed_salinity')
            for dd in (args.trdict, args.gridTypes):
                dd['preformed_salinity']=dd.pop(s_in)
            args.varattrs.pop(s_in,None)

        for v2I in vars2interp: # proceed 
            vV,vP=splitVar(v2I)
            if (args.smooth_radius > 0):
                smoothField(f"{outFile}.{vV}.sliced2_{yr:04}.tmp.nc",f"{outFile}.{vV}.smoothed.tmp.nc",radius=args.smooth_radius)
            else:
                subproc(f"ln -sf {outFile}.{vV}.sliced2_{yr:04}.tmp.nc {outFile}.{vV}.smoothed.tmp.nc")

            # fill any gaps in the sliced srcFile (two iterations)
            setMiss2nn(f"{outFile}.{vV}.smoothed.tmp.nc",f"{outFile}.{vV}.filled.tmp.nc")
            #fillMiss2(f"{outFile}.{vV}.smoothed.tmp.nc",f"{outFile}.{vV}.filled.tmp.nc")

            # interpolate vertically (if not SSH)
            if vV == 'zos':
                # interpolate filled src file to boundary points
                err=subproc(f"ln -sf {outFile}.{vV}.filled.tmp.nc {outFile}.{vV}.z.tmp.nc")
            else:
                zs=getZ(args.meshfile,outFile)
                intZ(f"{outFile}.{vV}.filled.tmp.nc", f"{outFile}.{vV}.z.tmp.nc",zs) 

            # remap to boundaries
            for bdy in blist:
                if vV in args.gridTypes.keys():
                  gKey=vV
                else:
                  gKey=v2I
                remap(f"bdy.{args.gridTypes[gKey]}.{bdy}.tmp.nc", f"{outFile}.{vV}.z.tmp.nc", f"{outFile.replace('BDY',bdy)}_y{fdates}.{vV}.tmp.nc",args.remap_method)
                subproc(f"ncrename -h -v longitude,glam{args.gridTypes[gKey]} -v latitude,gphi{args.gridTypes[gKey]} {outFile.replace('BDY',bdy)}_y{fdates}.{vV}.tmp.nc -O {outFile.replace('BDY',bdy).replace('YYYY',f'{year}')}.{vV}.nc")

        # remove intermediate variable files
        cleanTmp(f"{outFile.replace('BDY',bdy)}*.tmp.nc*")
            
        # now concatenate physical variables and rename currents
        for bdy in blist:
            outFileBdy=f"{outFile.replace('BDY',bdy)}"
            for year in years:
                print(f'\rConcatenating files')
                ftemplate=f"{outFileBdy.replace('YYYY',f'{year}')}.VV.nc"
                err=concatFiles(vars2interp,ftemplate,outFileBdy.replace('YYYY',f'{year:04}'))
            
            # rename variables, dimensions, etc. for NEMO
            dimNames={'time':'t','lev':'z','i':'x','j':'y'}
            varNames={**args.trdict,'longitude':'nav_lon','latitude':'nav_lat','i':'x','j':'y',}
            fcount=0
            for fF in sorted(glob.glob(f"{outFileBdy.replace('YYYY','*')}")):
                # rename depth variable (shouldn't matter since all the same depth...)
                # and add attributes
                vat=""
                for v2I in vars2interp:
                  vV=splitVar(v2I)[0]
                  if vV in args.gridTypes.keys():
                    gKey=vV
                  else:
                    gKey=v2I
                  vat+=f"{vV}@grid={args.gridTypes.get(gKey,'t').upper()},"              
                err=subproc(f"cdo --no_history setattribute,{vat[0:-1]} {fF} {fF}2")
                err=subproc(f"ncrename -h -v .lev,deptht {fF}2 -O {fF}")
                err=subproc(f"rm -f {fF}2")
    
                # rename other variables and dimensions
                for iD,dD in enumerate(dimNames.keys()):
                    err=subproc(f"ncrename -h -d .{dD},{dimNames[dD]} {fF} -O {fF}")
                for iV,vV in enumerate(varNames.keys()):
                    if varNames[vV] != splitVar(vV)[0]:
                        err=subproc(f"ncrename -h -v .{splitVar(vV)[0]},{varNames[vV]} {fF} -O {fF}")
                    if vV not in ['t','x','y']:
                        try:
                            err=subscript(f'ncatted -h -a coordinates,{varNames[vV]},a,c,"nav_lat nav_lon" {fF} -O {fF}')
                        except:
                            print(f'Could not add coordinates to {varNames[vV]}')

                # make sure coordinates are all OK
                with xr.open_dataset(fF) as fCheck:
                    lonCorr=False ; latCorr=True ; vdel=[] ; vcoord=[]
                    if 'nav_lon' not in fCheck.keys() and 'glamt' in fCheck.keys():
                        lonCorr=True
                    if 'nav_lat' not in fCheck.keys() and 'gphit' in fCheck.keys():
                        latCorr=True
                    for vV in fCheck.keys():
                        if 'glam' in vV and '_' in vV:
                            vdel.append(vV)
                        if 'gphi' in vV and '_' in vV:
                            vdel.append(vV)
                        if vV in ['glamt','glamv','glamu','glamf','gphit','gphiu','gphiv','gphif']:
                            vcoord.append(vV)
                    if lonCorr:
                        print('Correcting longitude')
                        err=subscript(f"ncap2 -h -s 'nav_lon=glamt' {fF} -O {fF}")
                    if latCorr:
                        print('Correcting latitude')
                        err=subscript(f"ncap2 -h -s 'nav_lat=gphit' {fF} -O {fF}")
                    for vV in vdel:
                        err=subproc(f"ncks -h -x -v {vV} {fF} -O {fF}")
                    for vV in vcoord:
                        err=subscript(f'ncatted -h -a coordinates,{vV},a,c,"nav_lat nav_lon" {fF} -O {fF}')
            
                # count files
                fcount+=1
                
                # add information to output file
                addMetaData(args,fF)

        # remove sliced meshfiles and intermediate files
        err=subproc(f"rm -f {outFile.replace('BDY',bdy).replace('YYYY',f'{year}')}.{vV}.nc")
        err=subscript(f"rm -f {outFile.replace('BDY',bdy).replace('YYYY',f'{year}')}.*.tmp.nc")

    
    cleanTmp(f"{outFile.replace('BDY',bdy)}*.tmp.nc")
    for bdy in blist:
        cleanTmp(f"rm -f bdy.*.{bdy}.nc")
    cleanTmp(f"*.tmp.nc")
    cleanTmp(f"*.tmp.txt")

    return fcount

