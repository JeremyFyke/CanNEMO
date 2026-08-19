# remap\_canesm

remap\_canesm is a suite of tools to remap output from CanESM (or other similarly CMORized output) for use as inputs to CanNEMO in ocean-only mode. It is used by DADA and CanTODS applications.

## Usage:

remap\_canesm.py can be called using command line options, passing a remap\_canesm.json file, or using a combination of the two. Command line options overwrite the json options.

For further explanation of options:

  `python3 remap\_canesm.py -h`

The files `remap_canesm_cmocfromcmor.json` and `remap_canesm_cmocfromcmor_compensate.json` are included to support remapping of CMORized CMOC data to produce boundary and initial conditions for downscaled runs. The files include the required input and output names, conversion factors, and descriptive metadata including output units. The conversion factors included in remap_canesm_cmocfromcmor_compensate.json compensate for a units conversion error affecting cmorized files from CMOC runs using NEMO4.2 prior to CanNEMO commit daeb5a6283b24f057a1b0238eba75de49fa6561e. To downscale runs based on CanESM5.1 or after the cmorization correction, remap_canesm_cmocfromcmor.json should be used. This option can be set with the imsi option `dada_bgc_json`.

The following environment can be used on U2 and U3 to run remap\_canesm.py:

/home/scrd118/envs/remap\_env\_20260114 (source /home/scrd118/envs/remap\_env\_20260114/bin/activate

## Installation:
To install the correct environment in another location:

  `uv venv ENV\_NAME -p "python3.12"`

  `uv pip install remap\_canesm`

Where remap\_canesm is this directory located somewhere in your path.

