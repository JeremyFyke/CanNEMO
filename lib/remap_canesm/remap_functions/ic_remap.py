"""
These functions allow remapping of initial conditions (either cold-start files, or NEMO restart files)

  ic_remap : remaps cold-start IC files
  rs_remap : remaps NEMO restart files
  ice_ic   : create single-category ice file

Written by: Jonathan Izett (2024/2025)
"""

from argparse import Namespace
import glob
import numpy as np
import os
import sys
import xarray as xr

# utilities for remapping
from remap_functions.remap_utils import addCoords, addMetaData, changeCoords, checkMeshFile, cleanTmp, concatFiles, convert2teos10, \
                                        fillMiss2, fixVelocities, getZ, his2cmor, intZ, matchFileYear, maskRestartVar, \
                                        mulC, remap, selBox, selYear, setMiss2nn, smoothField, splitVar, subproc, subscript

def ic_remap(args: Namespace) -> None:
    """
    Remap initial condition for cold start.

    Input:
        args - arguments passed to remap_canesm.py
    Output:
        Writes initial condition T&S files to args.outfile
    """

    # get month index as integer
    args.ic_ind=int(args.ic_ind)

    # loop through each variable
    print(f'Finding and processing data from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    # set output file name if not already
    if args.outfile is None:
        outFile='data_1m_VAR_nomask.nc'
    else:
        outFile=args.outfile

    # get mesh file in correct format and find lat/lon bounds
    bN,bS=checkMeshFile(args.meshfile)

    # set default values for dictionaries trdict and umult that may not be provided
    vars2interp=list(args.trdict.keys())
    um2={el:args.umult.get(el,1) for el in vars2interp}
    if args.ts_var_in is not None:
        t_in=args.ts_var_in[0]
        s_in=args.ts_var_in[1]
    for v2I in vars2interp:
        vV,vP=splitVar(v2I)
        print(f'{v2I} - {vV} {vP}')
        startYear=min(args.years)
        if int(args.his2cmor)==1:
            file=his2cmor(vV,startYear,outFile,args)
        else:
            varPath=os.path.join(*[args.parent_path,args.parent_experiment if args.parent_experiment is not None else '', args.parent_ensemble if args.parent_ensemble is not None else '', 
                f'**/glb/*mon/{vV}/{vP}/g*/v*/'])
            # find all files that match format in Omon
            # identify file based on desired year
            file,fileDates,_=matchFileYear(startYear,os.path.join(varPath,f'{vV}_*.nc'))
            if file is None:
              varPath=varPath.replace(f'{vP}/g*','**').replace('**/glb','**').replace('**/*mon','*mon')
              file,fileDates,_=matchFileYear(startYear,os.path.join(varPath,f'{vV}_*.nc'))
        if file is not None:
            # extract desired year from file
            if len(file)==12: # monthly files; select one rather than joining and re-slicing
                file2=[ii for ii in file if f"{startYear:04}{args.ic_ind+1:02}" in ii]
                if not len(file2)==1:
                    raise Exception(f"monthly files are not as expected; file={file}")
                else:
                    err=subproc(f"cp {file2[0]} {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.tmp.nc")
                
            elif len(file) > 1:
                # concatenate multiple files
                fstr=''
                for fle in file:
                    fstr+=f'{fle} '
                err=subproc(f"ncrcat -h {fstr}-O {outFile}_yconcat_{vV}.tmp.nc")
                selYear(startYear, startYear, f"{outFile}_yconcat_{vV}.tmp.nc", f"{outFile}_y{startYear}_{vV}.tmp.nc")
                cleanTmp(f"{outFile}_yconcat_{vV}.nc")
                err=subproc(f"ncks -h -d time,{int(args.ic_ind)},{int(args.ic_ind)} {outFile}_y{startYear}_{vV}.tmp.nc -O {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.tmp.nc")
            else:
                selYear(startYear, startYear, file[0], f"{outFile}_y{startYear}_{vV}.tmp.nc")
                err=subproc(f"ncks -h -d time,{int(args.ic_ind)},{int(args.ic_ind)} {outFile}_y{startYear}_{vV}.tmp.nc -O {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.tmp.nc")
            # get desired index/month

            # subsample srcFile to be within +/- X degrees of southernmost point to speed things up
            selBox(-180, 180, np.nanmax([-90,bS-args.Xdeg]), np.nanmin([90,bN+args.Xdeg]), f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.tmp.nc", 
                    f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc")

            # smooth field if desired
            if args.smooth_radius > 0:
              smoothField(f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc",  f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.smoothed.tmp.nc", radius=args.smooth_radius)
            else:
              subproc(f"mv {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced.tmp.nc {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.smoothed.tmp.nc")

            # multiply by constant if required
            if um2[v2I]==1:
                err=subproc(f"mv {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.smoothed.tmp.nc {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced2.tmp.nc")
            else:
                mulC(um2[v2I], f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.smoothed.tmp.nc",f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced2.tmp.nc")
            for attr in args.varattrs[v2I].keys():
                err=subproc(f"cdo --no_history setattribute,{vV}@{attr}=\'{args.varattrs[v2I][attr]}\' {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced2.tmp.nc {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced3.tmp.nc")
                err=subproc(f"mv {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced3.tmp.nc {outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced2.tmp.nc")
    
    # teos10 conversions
    if int(args.convertS2teos10)==1:
        sFile=f"{outFile}_y{startYear}{args.ic_ind+1:02}_{splitVar(s_in)[0]}.sliced2.tmp.nc"
        if not os.path.isfile(sFile):
            raise Exception(f"ERROR!\nLooking for: {sFile}\nAvailable:{glob.glob(f'{outFile}_y{startYear}{args.ic_ind+1:02}_*.sliced2.tmp.nc')}")
        if int(args.convertT2teos10)==1: # T and S
            tFile=f"{outFile}_y{startYear}{args.ic_ind+1:02}_{splitVar(t_in)[0]}.sliced2.tmp.nc"
            if not os.path.isfile(tFile):
                raise Exception(f"ERROR!\nLooking for: {tFile}\nAvailable:{glob.glob(f'{outFile}_y{startYear}{args.ic_ind+1:02}_*.sliced2.tmp.nc')}")
            convert2teos10(tIn=splitVar(t_in)[0], sIn=splitVar(s_in)[0], tfileIn=tFile, sfileIn=sFile,
                            tfileOut=f"{outFile}_y{startYear}{args.ic_ind+1:02}_conservative_temperature.sliced2.tmp.nc",
                            sfileOut=f"{outFile}_y{startYear}{args.ic_ind+1:02}_preformed_salinity.sliced2.tmp.nc",convertT=True,convertS=True)
            # replace original T with converted one
            vars2interp.remove(t_in)
            vars2interp.append('conservative_temperature')
            for dd in (args.trdict, ):
                dd['conservative_temperature']=dd.pop(t_in)
            args.varattrs.pop(t_in,None)
        else: #S only
            convert2teos10(sIn=splitVar(s_in)[0],sfileIn=sFile,
                            sileOut=f"{outFile}_y{startYear}{args.ic_ind+1:02}_preformed_salinity.sliced2.tmp.nc",convertT=False,convertS=True)
        # replace original S with converted one
        vars2interp.remove(s_in)
        vars2interp.append('preformed_salinity')
        for dd in (args.trdict, ):
            dd['preformed_salinity']=dd.pop(s_in)
        args.varattrs.pop(s_in,None)

    for v2I in vars2interp: # proceed
        vV,_=splitVar(v2I)
        # fill any gaps in the sliced srcFile (two iterations)
        #fillMiss2(f"{outFile}_y{startYear}{args.ic_ind+1:02}.sliced.tmp.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}.filled.tmp.nc")
        setMiss2nn(f"{outFile}_y{startYear}{args.ic_ind+1:02}_{vV}.sliced2.tmp.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.filled.tmp.nc")

        # remap to child grid
        remap("grd.tmp.nc", f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.filled.tmp.nc", 
                f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.remapped.tmp.nc",args.remap_method)

        # interpolate vertically (if not SSH or sea ice)
        if vV in ['zos','siconc','sithick']:
            # single level, so no interpolation required
            err=subproc(f"ln -sf {outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.remapped.tmp.nc {outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.iz.tmp.nc")
        else:
            # interpolate vertically
            zs=getZ(args.meshfile,outFile)
            intZ(f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.remapped.tmp.nc",f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.iz.tmp.nc",zs) 

        # rename variables
        fF=f"{outFile}_y{startYear}{args.ic_ind+1:02}.{vV}.iz.tmp.nc"
        varNames={**args.trdict,'longitude':'nav_lon','latitude':'nav_lat','i':'x','j':'y'}
        if vV!=varNames[v2I]:
            err=subproc(f"ncrename -h -v .{vV},{varNames[v2I]} {fF} -O {fF}")

    # combine files
    print(f'\rConcatenating files')
    ftemplate=f"{outFile}_y{startYear}{args.ic_ind+1:02}.VV.iz.tmp.nc"
    fFinal=outFile.replace('YYYY',f'{startYear:04}').replace('mMM',f'm{args.ic_ind+1:02}')
    err=concatFiles(vars2interp,ftemplate,fFinal)

    # add metadata to file
    addMetaData(args,fFinal)

    # remove intermediate variable files
    #subscript(f"rm -f {os.path.join(os.path.split(outFile)[0],'*.tmp.*')}")
    cleanTmp(f"*.tmp.nc")
    cleanTmp(f"*.tmp.txt")

    return

def rs_remap(args: Namespace) -> None:
    """
    Remap restart files for hot start.

    Input:
        args - arguments passed to remap_canesm.py
    Output:
        Writes restart[_ice,_trc] files to args.outfile
    """

    # loop through each variable
    print(f'Finding and processing data from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    # get mesh file in correct format and find lat/lon bounds
    bN,bS=checkMeshFile(args.meshfile)

    # set output file name if not already
    if args.outfile is None:
        outFile='TYPE'
    else:
        outFile=args.outfile

    # find directory containing parent restart files
    # (this should be available through "imsi save-restarts"
    if os.path.islink("./nemors") or os.path.isdir("./nemors"):
      filePath=np.array(["./nemors"])
    else:
      filePath=np.array(sorted(glob.glob(f'RUNPATH/mc_{args.runid}_*_nemors*')))
      if len(filePath) > 1:
          # do not want tiled files
          iP = np.array(['tiled' not in fP for fP in filePath])
          filePath=filePath[iP]
      if len(filePath) > 1:
          # only keep the highest suffix
          sfxs=np.array([int(fP[-3::]) for fP in filePath])
          iP = np.array([f'nemors.{max(sfxs):03}' in fP for fP in filePath])
          filePath=filePath[iP]
      if len(filePath) > 1:
          # only keep the correct month
          iP = np.array([f'm{args.ic_ind+1:02}_nemors' in fP for fP in filePath])
          filePath=filePath[iP]
      if len(filePath) != 1:
        sys.exit('No restart files found!')

    # loop through different restart file types
    for tT in ['restart','restart_ice','restart_trc']:
        rsFile=glob.glob(os.path.join(filePath[0],f"*_{tT}.nc"))[0]
        print(f"Remapping {rsFile}")

        # ensure coordinates are correctly assigned to variable metadata (for remapping)
        changeCoords(f"{rsFile}",f"{outFile.replace('TYPE',tT)}.atts.tmp.nc")

        # loop through variables in file and assign coordinates as appropriate
        geoVars=[]; scalars=[]
        with xr.open_dataset(f"{outFile.replace('TYPE',tT)}.atts.tmp.nc") as attFle:
            for vV in attFle.variables.keys():
                if vV not in ['nav_lon','nav_lat'] and len(np.shape(attFle.variables[vV]))>2:
                    # keep track of variables with geographic coordinates to modify metadata
                    geoVars.append(vV)
                elif len(np.shape(attFle.variables[vV]))==0:
                    # keep track of scalars to add back to file at end
                    scalars.append(vV)
        
        # rebuilding restarts may result in several 0,0 coordinates (land tiles)
        if args.parent_grid is not None:
          # replace coordinates in the restart file with coordinates from the domain file
          subproc(f"ncks -v nav_lat,nav_lon {args.parent_grid} -A {outFile.replace('TYPE',tT)}.atts.tmp.nc")
        else:
          # otherwise best just to move 0,0 coordinates somewhere else! (in this case, ~Calgary which is definitely inland)
          Ccoords="{nav_lon=-114; nav_lat=51;}"
          subscript(f"ncap2 -s 'where(nav_lon==0 && nav_lat==0) {Ccoords}' {outFile.replace('TYPE',tT)}.atts.tmp.nc -O {outFile.replace('TYPE',tT)}.sliced.tmp.nc")

        # mask out land if mask provided
        mask=False
        if (args.parent_mask is not None) and (os.path.isfile(args.parent_mask)):
          with xr.open_dataset(args.parent_mask) as apm:
            if 'time_counter' in apm.variables['tmask'].dims:
              subproc(f"ncwa -a time_counter {args.parent_mask} -O parent_mask_notime.nc")
              args.parent_mask="parent_mask_notime.nc"
          mask=True ; masks={} ; fillVal=''
          for mV in ['t','u','v','w','f']:
            for m2 in ['','0']:
              masks[f"{mV}mask{m2}"]=''
          print('Masking parent:\n| Variable | Mask |\n| ----- | ----- |')
        for gV in geoVars:
            # add coordinates to each variable
            addCoords(gV,f"{outFile.replace('TYPE',tT)}.atts.tmp.nc")
            if mask:
              mtype=maskRestartVar(gV,args.parent_mask,f"{outFile.replace('TYPE',tT)}.atts.tmp.nc")
              if mtype is None:
                print(f"{gV} | no masking required")
              else:
                print(f"{gV} | {mtype}")
                masks[f"{mtype}"]+=f"{gV}=1e20 ;"
                fillVal+=f"-a _FillValue,{gV},o,d,1e20 "
        if mask:
          maskcmd='' ; masks2get=[]
          for mm in masks.keys():
            if masks[mm] != '':
              if mm[0] not in masks2get:
                masks2get.append(f"{mm[0]}mask")
              mcmd=f"where({mm}==0) "+"{"+masks[mm]+"} ; "
              maskcmd+=mcmd
          if maskcmd != '':
            maskget='' ; mask0=''
            for m2g in masks2get:
              maskget+=f"{m2g},"
              mask0+=f"{m2g}0={m2g}(0,:,:) ; "
            subproc(f"ncks -v {maskget[0:-1]} {args.parent_mask} -A {outFile.replace('TYPE',tT)}.atts.tmp.nc")
            subscript(f"ncap2 -h -s '{mask0}{maskcmd}' {outFile.replace('TYPE',tT)}.atts.tmp.nc -O {outFile.replace('TYPE',tT)}.atts.tmp.nc")
            subproc(f"ncks -h -x -v tmask,tmask0,vmask,vmask0,umask,umask0,fmask,fmask0,wmask,wmask0 {outFile.replace('TYPE',tT)}.atts.tmp.nc -O {outFile.replace('TYPE',tT)}.atts.tmp.nc")
            subproc(f"ncatted -h {fillVal}{outFile.replace('TYPE',tT)}.atts.tmp.nc -O {outFile.replace('TYPE',tT)}.atts.tmp.nc")

        # subsample srcFile to be within +/- X degrees of southernmost point to speed things up
        selBox(-180,180,np.nanmax([-90,bS-args.Xdeg]),np.nanmin([90,bN+args.Xdeg]),f"{outFile.replace('TYPE',tT)}.atts.tmp.nc",f"{outFile.replace('TYPE',tT)}.sliced.tmp.nc")
        
        # fill any gaps in the sliced srcFile (two iterations)
        #fillMiss2(f"{outFile.replace('TYPE',tT)}.sliced.tmp.nc", f"{outFile.replace('TYPE',tT)}.filled.tmp.nc")
        setMiss2nn(f"{outFile.replace('TYPE',tT)}.sliced.tmp.nc", f"{outFile.replace('TYPE',tT)}.filled.tmp.nc")

        # fill missing values vertically
        if tT in ['restart','restart_trc']:
          subproc(f"cdo -w --no_history vertfillmiss {outFile.replace('TYPE',tT)}.filled.tmp.nc {outFile.replace('TYPE',tT)}.filled2.tmp.nc")
        else:
          subproc(f"cp {outFile.replace('TYPE',tT)}.filled.tmp.nc {outFile.replace('TYPE',tT)}.filled2.tmp.nc")

        # remap to child grid
        remap("grd.tmp.nc", f"{outFile.replace('TYPE',tT)}.filled2.tmp.nc", f"{outFile.replace('TYPE',tT)}.remapped.tmp.nc",args.remap_method)

        # mask salinity in remapped file
        if (args.child_mask is not None) and (os.path.isfile(args.child_mask)) and (tT == 'restart') and ('sn' in geoVars and 'sb' in geoVars):
          with xr.open_dataset(args.child_mask) as apm:
            if 'time_counter' in apm.variables['tmask'].dims:
              subproc(f"ncwa -a time_counter {args.child_mask} -O child_mask_notime.nc")
              args.parent_mask="child_mask_notime.nc"
          subproc(f"ncks -v tmask {args.child_mask} -A {outFile.replace('TYPE',tT)}.remapped.tmp.nc")
          maskcmd=f"where(tmask==0) "+"{sn=0 ; sb=0 ;} ; "
          subscript(f"ncap2 -h -s '{maskcmd}' {outFile.replace('TYPE',tT)}.remapped.tmp.nc -O {outFile.replace('TYPE',tT)}.remapped.tmp.nc")
          subproc(f"ncks -h -x -v tmask {outFile.replace('TYPE',tT)}.remapped.tmp.nc -O {outFile.replace('TYPE',tT)}.remapped.tmp.nc")

        # interpolate vertically if appropriate
        # TODO: Interpolate vertical levels...doesn't seem to work properly?! For now, leave out since grids all eORCA
        # with same vertical resolution.
        # if tT == 'restart_ice':
        #     # No vertical interpolation for ice files
        #     err=subproc(f"mv {outFile.replace('TYPE',tT)}.remapped.tmp.nc {outFile.replace('TYPE',tT)}.tmp.zmap.nc")
        # else:
        #     # interpolate vertical levels
        #     getZ(args.meshfile,outFile)
        #     err=subproc(f"cdo -w --no_history intlevelx$(cdo -s showlevel {outFile}.onlyz.tmp.nc | tr ' ' ',') {outFile.replace('TYPE',tT)}.remapped.tmp.nc {outFile.replace('TYPE',tT)}.tmp.zmap.nc")

        # add scalars back to file (they get dropped in cdo commands)
        err=subproc(f"cp {outFile.replace('TYPE',tT)}.remapped.tmp.nc {outFile.replace('TYPE',tT)}.nc")
        s2add=''
        for sS in scalars:
          s2add+=f'{sS},'
        if s2add != '':
          err=subscript(f" ncks -h -v {s2add[0:-1]} {outFile.replace('TYPE',tT)}.atts.tmp.nc -A {outFile.replace('TYPE',tT)}.nc ; echo \"IT TOOK $(( SECONDS - S1 )) s to ADD ATTRIBUTES\" > attr.stat")

        if tT == 'restart' and int(args.flip_vel)==1:
            fixVelocities(f"{outFile.replace('TYPE',tT)}.nc",f"{outFile.replace('TYPE',tT)}.nc.velflip.nc")
            err=subproc(f"rm -f {outFile.replace('TYPE',tT)}.nc ; ln -sf {outFile.replace('TYPE',tT)}.nc.velflip.nc {outFile.replace('TYPE',tT)}.nc")

        # add metadata to file
        addMetaData(args,f"{outFile.replace('TYPE',tT)}.nc")

        # remove intermediate variable files
        cleanTmp(f"{outFile.replace('TYPE',tT)}*.tmp.nc*")
    # remove remaining intermediate files
    cleanTmp("*.tmp.*nc*")

    # create restart directory
    rs_tmp=f"mc_{args.runid}_{min(args.years)-1:04}_m12_nemors"
    os.makedirs(rs_tmp,exist_ok=True) 
    # move restart files to mc directory with expected file format
    for tT in ['restart','restart_ice','restart_trc']:
      subscript(f"ncks -6 {outFile.replace('TYPE',tT)}.nc {rs_tmp}/{args.runid}_00000000_{tT}.nc && rm -f {outFile.replace('TYPE',tT)}.nc")

    return

def ice_ic(args: Namespace) -> None:
    """
    Remap ice fields to create a single-category ice file to use with nn_ice_ini=1

    Input:
        args - arguments passed to remap_canesm.py
    Output:
        Writes ice initial condition file to args.outfile
    """

    # get month index as integer
    args.ic_ind=int(args.ic_ind)

    # loop through each variable
    print(f'Finding and processing data from {args.parent_name}_{args.parent_experiment}_{args.parent_ensemble}.')

    # set output file name if not already
    if args.outfile is None:
        outFile='ice_from_rest.nc'
    else:
        outFile=args.outfile

    # get mesh file in correct format and find lat/lon bounds
    bN,bS=checkMeshFile(args.meshfile)

    # set default values for dictionaries trdict and umult that may not be provided
    #            thickness  snow thick  concent. ice temp. surface temp
    vars2interp=['sithick','sisnthick','snd/tavg-u-hxy-sn','siconc','simass','sisaltmass','iicetemp','ts/tavg-u-hxy-si','sitempbot']#/tavg-u-hxy-si'
    massFile=False ; saltFile=False ; varsInterp=[]
    for iV,v2I in enumerate(vars2interp):
        vV,vP=splitVar(v2I)
        print(f'{vV}')
        startYear=min(args.years)
        if int(args.his2cmor)==1:
            file=his2cmor(vV,startYear,outFile,args)
        else:
            varPath=os.path.join(args.parent_path,args.parent_experiment,args.parent_ensemble,f'**/*mon/{vV}/{vP}/g*/v*/')
            # find all files that match mon format
            # identify file based on desired year
            file,fileDates,_=matchFileYear(startYear,os.path.join(varPath,f'{vV}_*.nc'))
            if file is None:
              # get all files that match, even if not the indicated variable type
              varPath=varPath.replace(f'{vP}/g*','**').replace('**/*mon','*mon')
              file,fileDates,_=matchFileYear(startYear,os.path.join(varPath,f'{vV}_*.nc'))
        if file is not None:
            if vV == 'simass': massFile=True
            if vV == 'sisaltmass': saltFile=True

            # extract desired year from file
            if len(file) > 1:
                # concatenate multiple files
                fstr=''
                for fle in file:
                    fstr+=f'{fle} '
                err=subproc(f"ncrcat -h {fstr} -O {outFile}_yconcat_{vV}.tmp.nc")
                selYear(startYear, startYear, f"{outFile}_yconcat_{vV}.tmp.nc", f"{outFile}_y{startYear}_{vV}.tmp.nc")
                cleanTmp(f"{outFile}_yconcat_{vV}.nc")
            else:
                selYear(startYear, startYear, file[0], f"{vV}.tmp.nc")
            # get desired index/month
            err=subproc(f"ncks -h -d time,{int(args.ic_ind)},{int(args.ic_ind)} {vV}.tmp.nc -O {vV}.tmp.nc")

            # subsample srcFile to be within +/- X degrees of southernmost point to speed things up
            selBox(-180, 180, np.nanmax([-90,bS-args.Xdeg]), np.nanmin([90,bN+args.Xdeg]), f"{vV}.tmp.nc",f"{vV}.2.tmp.nc")

            # convert temperature units if necessary
            if 'temp' in vV or vV == 'ts':
              with xr.open_dataset(f'{vV}.2.tmp.nc') as xd:
                if np.nanmedian(xd[vV].values) < 100:
                  subscript(f"ncap2 -s '{vV}=273.15+{vV}' {vV}.2.tmp.nc -O {vV}.tmp.nc")
            elif vV == 'siconc':
              with xr.open_dataset(f'{vV}.2.tmp.nc') as xd:
                if np.nanmean(xd[vV].values) > 1:
                  subscript(f"ncap2 -s '{vV}={vV}/100.' {vV}.2.tmp.nc -O {vV}.tmp.nc")
            else:
              subproc(f"mv {vV}.2.tmp.nc {vV}.tmp.nc")
            subproc(f"rm -f {vV}.2.tmp.nc")
    
            # fill any gaps in the sliced srcFile
            setMiss2nn(f"{vV}.tmp.nc", f"{vV}.3.tmp.nc")

            # remap to child grid
            remap("grd.tmp.nc", f"{vV}.3.tmp.nc",f"{vV}.4.tmp.nc",args.remap_method)
            varsInterp.append(vV)

    # combine files
    print(f'\rConcatenating files')
    err=concatFiles(varsInterp,"VV.4.tmp.nc",outFile.replace('YYYY',f'{startYear:04}'))

    # calculate salt concentration
    if not (saltFile and massFile):
      subscript(f"ncap2 -s 'sisaltconc=4.0*sithick/sithick' {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
    else:
      subscript(f"ncap2 -s 'sisaltconc=1000*sisaltmass/simass' {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")

    # calculate mean ice temperature and rename snow thickness
    if 'iicetemp' not in varsInterp:
      if 'sitempbot' in varsInterp and 'ts' in varsInterp:
        subscript(f"ncap2 -s 'iicetemp=(sitempbot+ts)/2' {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
        varsInterp.append('iicetemp')
      elif 'ts' in varsInterp:
        subproc(f"ncrename -v ts,iicetemp {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
        varsInterp.append('iicetemp')
      elif 'sitempbot' in varsInterp:
        subproc(f"ncrename -v sitempbot,iicetemp {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
        varsInterp.append('iicetemp')
    if 'sisnthick' not in varsInterp and 'snd' in varsInterp:
        subproc(f"ncrename -v snd,sisnthick {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
        varsInterp.append('sisnthick')

    # set values to 0 where siconc is less than 5%
    for vV in varsInterp:
      try:
        subscript(f"ncap2 -s 'where(siconc<0.05) {vV}=0.0*{vV} ; elsewhere {vV}={vV}' {outFile.replace('YYYY',f'{startYear:04}')} -O {outFile.replace('YYYY',f'{startYear:04}')}")
      except:
        # failed on a certain variable, so skip and remove the pid file
        subscript(f"rm -f {outFile.replace('YYYY',f'{startYear:04}')}.pid*.ncap2.tmp")

    # add metadata to file
    addMetaData(args,outFile.replace('YYYY',f'{startYear:04}'))

    # remove intermediate variable files
    #subscript(f"rm -f {os.path.join(os.path.split(outFile)[0],'*.tmp.*')}")
    cleanTmp(f"*.tmp.nc")

    return

