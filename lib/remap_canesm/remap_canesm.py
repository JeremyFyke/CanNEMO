"""
This script provides the wrapper to various remapping functions written to take
CMORIZED outputs and map them to a different domain. While the script was
originally written to take CMORized output from CanESM5 (hence the name), it should
work for any CMORized data, and has been tested on different re-analysis datasets.

Remapping (where appropriate) is done using CDO. Quantities may not be conserved.

This script can be run from command line using command line arguments, a JSON file,
or both. (Command line arguments overwrite JSON).

Specific functions include:
    rs_remap - remap NEMO restart files for use on a different domain
    ic_remap - remap NEMO initial condition files.
    bdy_remap - remap parent output onto a child boundary
    frc_slice - slice atmospheric forcing in time (to be used with weight files)
    frc_remap - remap atmospheric forcing (do not use weight files)
    sos_remap - remap sea-surface salinity for use with ln_ssr != 0
    rvr_remap - at the moment, a very rough river remapping that simply scales
                total volume to match the parent run

Written by Jonathan Izett (2024/2025)
"""

#TODO: Proper handling of rivers
#TODO: CDO commands can likely be made more efficient, rather than creating multiple intermediate files (but it is easier for debugging!)

import argparse
import json
import os
import sys
import time
import numpy as np # for array

# import specific remapping functions
from remap_functions.bdy_remap import bdy_remap
from remap_functions.frc_remap import frc_slice, frc_remap, sos_remap
from remap_functions.ic_remap import ic_remap,rs_remap, ice_ic
from remap_functions.remap_utils import calc_nemo_chunk_dates
from remap_functions.rvr_remap import rvr_remap

# argument parser to get type of remapping to perform and JSON file
# Parser allows to be calculated at runtime, or offline
parser=argparse.ArgumentParser(description='Remap canesm outputs. Requires the type of remapping be specified. Other options can either be read from a JSON file or command line. Command line overwrites options read from JSON file.')

# Main arguments for parser
parser.add_argument("-t","--type",help="Type of files to produce. Either:\n  -1 - nemo configuration info\n  0 - Initial conditions (default)\n  1 - Boundary conditions\n 2 - Atmospheric forcing (does not remap; only gets correct file time)\n  22 - Remap atmospheric forcing\n  3 - Rivers (currently simple scaling)\n  4 - Surface salinity",type=int)
parser.add_argument("-j","--json",help="Path to JSON file for run-specific options. Default: remap_canesm.json",default="remap_canesm.json")
parser.add_argument("-J","--jout",help="Specify path to write a new JSON file with options used to run here. Default: do not write.",default="None")

# additional arguments to overwrite JSON
parser.add_argument('-A','--iaf_year_offset',help='Year offset if wanting to use cyclical forcing.')
parser.add_argument('-a','--iaf_loop_year',help='Reference year for loop if offset for cyclical forcing.')
parser.add_argument('-B','--bdyfile',help='Map to a specific boundary coordinate file (if type=1), e.g., to the Med. Otherwise maps to presumed north/south boudary.')
parser.add_argument('-b','--remap_method',help='cdo remap method name, one of remapdis, remapnn, remapbil (default)',choices=['remapdis', 'remapnn', 'remapbil'])
parser.add_argument('-c','--his2cmor',help='If 1, look for history file rather than CMORized file.')
parser.add_argument('-C','--correctPrecip',help='If 1, correct negative rainfall by summing pr + prsn')
parser.add_argument('-e','--parent_ensemble',help='Ensemble identifier for parent run.')
parser.add_argument('-F','--forcing',help='Type of forcing CanESM (default) or OMIP')
parser.add_argument('-f','--nemo_freq_months',help='If type==-1')
parser.add_argument('-G','--gridTypes',help='dictionary mapping variable source names to the grids to which they should be remapped (t, u , v) in the form {"varin":"grid"} \n \
        if gridTypes is missing and variable names are supplied, t grid is assumed',type=json.loads) 
parser.add_argument('-g','--parent_grid',help='Parent meshfile. Only needed if remapping rivers.')
parser.add_argument('-H','--hot_start',help='If remapping IC, generate hotstart file from NEMO restart.')
parser.add_argument('-I','--runid',help='Run ID.')
parser.add_argument('-i','--ic_ind',help='Index in file of desired time for initial condition.')
parser.add_argument('-K','--parent_mask',help='File containing t, u, v, and f masks from the parent domain')
parser.add_argument('-k','--child_mask',help='File containing t, u, v, and f masks from the child domain')
parser.add_argument('-l','--loop',help='Sequencer loop if type==-1')
parser.add_argument('-M','--mor',help='CMOR frequency/directory (e.g., 3hr or Amon) for atmospheric forcing.')
parser.add_argument('-m','--meshfile',help='Meshfile for remapping.')
parser.add_argument('-N','--variables',help='list of variables to process, or lists of lists of the form [[varin, varout, c, attdict],], where \n \
        varin: input variable name\n varout: output variable name \n c: constant multiplier for unit conversion \n \
        attdict: dictionary mapping attribute names to values to be applied to the variable in the output netcdf file \n \
        if missing, trailing list elements are filled with defaults-- varout=varin, c=1, attdict={}',type=json.loads) 
parser.add_argument('-o','--outfile',help='Prefix for output file. If None, default name is created based on type of file being produced.')
parser.add_argument('-P','--parent_path',help='Full path to files containing model output from parent run, ending before the ensemble identifier.\ne.g., /fs/site5/eccc/crd/ccrn/model_output/CMIP6/final/CMIP6/CMIP/CCCma/CanESM5')
parser.add_argument('-p','--parent_name',help='Name of parent run to help identify output files. Required for finding files.\ne.g., CanESM5')
parser.add_argument('-R','--run_start_year',help='Run start year if type==-1')
parser.add_argument('-r','--run_start_month',help='Run start month if type==-1')
parser.add_argument('-S','--convertS2teos10',help='If 1, convert from Sp to S* (default 0)')
parser.add_argument('-s','--smooth_radius',help='Radius (in decimal degrees) over which to apply smoothing to input field. Does not smooth if =0 (default)',type=float)
parser.add_argument('-T','--convertT2teos10',help='If 1, convert from pt to CT (requires -S unless salinity is already S*) (default 0)')
parser.add_argument('-V','--flip_vel',help='Flip velocities in the "north" of the domain if regional fold')
parser.add_argument('-v','--rvr',help='River file for remapping/scaling of freshwater inputs (if type==3)')
parser.add_argument('-X','--Xdeg',help='Slice to contain X degrees either side of the boundary. Should be larger than the parent grid resolution to guarantee border.',type=float)
parser.add_argument('-x','--parent_experiment',help='Experiment (e.g., piControl) for parent run.')
parser.add_argument('-Y','--frctype',help='CMIP7 varible type; `tpt` (instantaneous) or `tavg` (average)')
 "frctype": "${dada_forcing_type}",
parser.add_argument('-y','--years',help='Years to process. If two years passed, processes years in range(year1,year2+1). If not two years, processes as a list.',action='append',type=int)
parser.add_argument('-z','--ts_var_in',help='Array containing names of temperature and salinity in input variables, eg [bigthetao/tavg-ol-hxy-sea, so/tavg-ol-hxy-sea] (default). A certain type of processing (i.e., for CMI7) can be specified with "/"',action='append')

# save dictionary of default values:
defaults={'convertS2teos10':0,
          'convertT2teos10':0,
          'correctPrecip':0,
          'ts_var_in':['bigthetao/tavg-ol-hxy-sea','so/tavg-ol-hxy-sea'],
          'remap_method':'remapbil',
          'smooth_radius':0,
          'mor':'3hr',
          'frctype':'tpt'}

# parse arguments; convert to dictionary
prs=vars(parser.parse_args())

# read JSON file
if (prs['json'] is not None) and (prs['json'].lower()!="none") and os.path.isfile(prs['json']):
    print(f"\nReading options from json file: {prs['json']}")
    with open(prs['json'],'r') as jFile:
        args0=json.load(jFile)
    args=prs.copy() # avoid modifying dict while looping through it
    # prs (command line args, all args present) takes precedence unless it is None or '[Nn]one'
    for jJ in prs.keys():
        if (jJ in args0.keys()) and (prs[jJ] is None or str(prs[jJ]).lower=='none'): # arg was null from command line and is defined in file: take from file
            args[jJ]=args0[jJ]
else:
    # no JSON file, so just assign values from argument parser
    args=prs
# assign default values
for jJ in defaults.keys():
    if args[jJ] is None or str(args[jJ]).lower=='none':
        args[jJ]=defaults[jJ]

# check value on gridTypes if it is set:
if args['gridTypes'] is not None:
    for el in args['gridTypes'].keys():
        if not args['gridTypes'] in {'t','u','v'}:
            raise Exception('incorrect value in grid type dictionary; must be t, u or v')

# currently -T=1 requires -S=1:
if int(args['convertT2teos10'])==1 and not int(args['convertS2teos10'])==1:
    raise Exception('The code does not currently account for the possibility of converting T to CT but not psu to S*; -T 1 requires -S 1')

# write JSON file with all options if desired
if (args['jout'] is not None) and (args['jout'].lower() != "none"):
    with open(args['jout'],'w') as jOut:
        args.pop('jout')
        args.pop('json')
        json.dump(args,jOut)

## parse 'variables' to get  trdict, umult ##
# homogenize possible null values
if (not 'variables' in args.keys()) or (args['variables'] is None) or (type(args['variables'])==str and args['variables'].lower()=='none'):
    args['variables']=None #homogenize
arr=np.array(args.pop('variables'))
s=np.shape(arr)
# case list of variable names
if len(s)==1: # not None and has only input variable names; assume input and output names are the same
    args['trdict']={el:el for el in arr}
    args['umult']={}
    args['varattrs']={el:{} for el in arr}
# case list of lists
elif len(s)>1: # output names specified
    args['trdict']={a:b for (a,b) in zip(arr[:,0],arr[:,1])}
    if s[1]>2: # multipliers specified
        args['umult']={a:b for (a,b) in zip(arr[:,0],arr[:,2])}
        if s[1]>3: # variable attributes specified
            args['varattrs']={a:dict(b) for (a,b) in zip(arr[:,0],arr[:,3])}
        else: 
            args['varattrs']={a:{} for a in arr[:,0]}
    else:
        args['umult']={a:1 for a in arr[:,0]}
        args['varattrs']={a:{} for a in arr[:,0]}
else: # None or length 0, trigger default behaviour
    args['trdict']=None
    args['umult']={} # empty dict 
    args['varattrs']=None
if args['trdict'] is not None and args['gridTypes'] is None:
    args['gridTypes']={el:'t' for el in args['trdict'].keys()}

# convert args back to namespace object
args=argparse.Namespace(**args)
# keep track of how long it takes to remap
start=time.time()

# get necessary info about run
print('\n')
if args.type==-1:
    calc_nemo_chunk_dates(args)
elif args.type==0:
    if args.hot_start==0:
        # restart from rest using history/CMORized files
        if args.trdict is None:
            args.trdict={args.ts_var_in[0]:'temperature',args.ts_var_in[1]:'salinity'}
        if args.varattrs is None:
            args.varattrs={el:{} for el in args.trdict.keys()}
        ic_remap(args)
    else:
        # hot start
        rs_remap(args)
    print(f'Done making IC files!\n{time.time()-start} s elapsed.')
elif args.type==-100:
    # make a single-category ice file
    ice_ic(args)
    print(f"Done making single-category ice file.\n{time.time()-start} s elapsed.")
elif args.type==1:
    # set default values for dictionaries trdict and uconv that may not be provided
    if args.trdict is None:
        args.trdict={args.ts_var_in[0]:'votemper',args.ts_var_in[1]:'vosaline','uo':'vozocrtx','vo':'vomecrty','zos':'sossheig'}#{el:el for el in ['thetao','so','uo','vo','zos']} # previously hardcoded vars2interp
        args.gridTypes={'bigthetao':'t','thetao':'t','so':'t','uo':'u','vo':'v','zos':'t','ts':'t'}
    if args.varattrs is None:
        args.varattrs={el:{} for el in args.trdict.keys()}
    fcount=bdy_remap(args)
    print(f'Done making the boundary files!\n{fcount} files created.\n{time.time()-start} s elapsed.')
elif args.type==2:
    if args.trdict is None:
        args.trdict={f"{args.ts_var_in[0].split('/')[0]}":'votemper',f"{args.ts_var_in[1].split('/')[0]}":'vosaline','uo':'vozocrtx','vo':'vomecrty','zos':'sossheig'}
    if args.varattrs is None:
        args.varattrs={el:{} for el in args.trdict.keys()}
    fcount,fexpect=frc_slice(args)
    #fcount,fexpect=frc_remap(args)
    print(f'Done finding forcing files!\n({fcount}/{fexpect} found)\n{time.time()-start} s elapsed.')
elif args.type==3:
    print('Remapping/scaling rivers.')
    rvr_remap(args)
    print(f'Done river rivermapping.')
elif args.type==4:
    print('Remapping sos.')
    sos_remap(args)
    print('Done remapping sos.')
elif args.type==22:
    fcount,fexpect=frc_remap(args)
    print(f'Done finding forcing files!\n({fcount}/{fexpect} found)\n{time.time()-start} s elapsed.')
else:
    sys.exit(f'ERROR: type must be -1, 0, 1 [/10], 2 [/22], 3, or 4...not {args.type}')
