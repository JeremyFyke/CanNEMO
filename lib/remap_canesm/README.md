remap_canesm is a suite of tools to remap output from CanESM (or other similarly CMORized output) for use as inputs to CanNEMO in ocean-only mode. It is used by DADA and CanTODS applications.

Usage:
remap_canesm.py can be called using command line options, passing a remap_canesm.json file, or using a combination of the two. Command line options overwrite the json options.

For further explanation of options:
  python3 remap_canesm.py -h

On U2, the following environment can be used to run remap_canesm.py:
/home/scrd118/envs/remap_env_20260114 (source /home/scrd118/envs/remap_env_20260114/bin/activate)

To install the correct environment in another location:
  uv venv ENV_NAME -p "python3.12"
  uv pip install remap_canesm # where remap_canesm is this directory located somewhere in your path

