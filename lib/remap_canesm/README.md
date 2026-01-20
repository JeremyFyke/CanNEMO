# remap\_canesm

remap\_canesm is a suite of tools to remap output from CanESM (or other similarly CMORized output) for use as inputs to CanNEMO in ocean-only mode. It is used by DADA and CanTODS applications.

## Usage:

remap\_canesm.py can be called using command line options, passing a remap\_canesm.json file, or using a combination of the two. Command line options overwrite the json options.

For further explanation of options:

  `python3 remap\_canesm.py -h`

The following environment can be used on U2 and U3 to run remap\_canesm.py:

/home/scrd118/envs/remap\_env\_20260114 (source /home/scrd118/envs/remap\_env\_20260114/bin/activate

## Installation:
To install the correct environment in another location:

  `uv venv ENV\_NAME -p "python3.12"`

  `uv pip install remap\_canesm`

Where remap\_canesm is this directory located somewhere in your path.

