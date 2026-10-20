# remap\_canesm

remap\_canesm is a suite of tools to remap output from CanESM (or other similarly CMORized output) for use as inputs to CanNEMO in ocean-only mode. It is used by DADA and CanTODS applications.

## Overview

The `remap_canesm` project provides a comprehensive suite of Python scripts for remapping climate model outputs (particularly from CanESM5) to different spatial domains. While originally designed for CanESM5 CMORized outputs, the tools are flexible enough to work with any CMORized climate data and have been tested on various re-analysis datasets.

**Disclaimer**: This documentation was written with the help of `claude haiku4-5` with human edits and corrections. (The Python scripts were uploaded to `radia` with `Claude` asked to "create gitlab documentation file for the attached Python scripts". Even with human intervention, some information may be incorrect.
The documentation is up to date at time of writing, but may not be correct at time of reading.

### Key Features
- Remap CMORized outputs to create ocean initial condition
- Remap NEMO restart files for hot starts
- Process boundary conditions with optional interpolation
- Handle atmospheric forcing (slice or remap)
- Process surface salinity forcing
- Scale river inputs to match parent runs
- Support for cyclical forcing with year offsets

## Usage:

remap\_canesm.py can be called using command line options, passing a remap\_canesm.json file, or using a combination of the two. Command line options overwrite the json options.

For further explanation of options:

  `python3 remap\_canesm.py -h`

The files `remap_canesm_cmocfromcmor.json` and `remap_canesm_cmocfromcmor_compensate.json` are included to support remapping of CMORized CMOC data to produce boundary and initial conditions for downscaled runs. The files include the required input and output names, conversion factors, and descriptive metadata including output units. The conversion factors included in remap_canesm_cmocfromcmor_compensate.json compensate for a units conversion error affecting cmorized files from CMOC runs using NEMO4.2 prior to CanNEMO commit daeb5a6283b24f057a1b0238eba75de49fa6561e. To downscale runs based on CanESM5.1 or after the cmorization correction, remap_canesm_cmocfromcmor.json should be used. This option can be set with the imsi option `dada_bgc_json`.

The following environment can be used on U3 to run remap\_canesm.py:

/home/scrd118/envs/remap\_env\_20260114 (source /home/scrd118/envs/remap\_env\_20260114/bin/activate

## Installation:
To install the correct environment in another location:

  `uv venv ENV\_NAME -p "python3.12"`

  `uv pip install remap\_canesm`

Where remap\_canesm is this directory located somewhere in your path.

---

## Project Structure

```
remap_canesm/
├── remap_canesm.py           # Main entry point
├── remap_functions/
│   ├── ic_remap.py           # Initial condition and restart remapping
│   ├── bdy_remap.py          # Boundary condition processing
│   ├── frc_remap.py          # Atmospheric forcing processing
│   ├── rvr_remap.py          # River discharge remapping
│   └── remap_utils.py        # Utility functions for all modules
```

---

## Module Documentation

### Main Entry Point: `remap_canesm.py`

**Purpose:** Command-line interface for executing various remapping operations on climate model outputs.

**Usage:**
```bash
python remap_canesm.py -t <type> [options]
```

**Command-Line Arguments:**

| Argument | Short | Type | Description |
|----------|-------|------|-------------|
| `--type` | `-t` | int | Type of remapping to perform (see table below) |
| `--json` | `-j` | str | Path to JSON configuration file (default: `remap_canesm.json`) |
| `--jout` | `-J` | str | Output path for JSON file with options used |
| `--runid` | `-I` | str | Run identifier |
| `--years` | `-y` | int | Years to process (append multiple times for range) |
| `--iaf_loop_year` | `-a` | int | Reference year for cyclical forcing |
| `--iaf_year_offset` | `-A` | int | Year offset for cyclical forcing |
| `--parent_path` | `-P` | str | Full path to parent model output (before ensemble identifier) |
| `--parent_name` | `-p` | str | Parent model name (e.g., `CanESM5`) |
| `--parent_ensemble` | `-e` | str | Ensemble identifier for parent run |
| `--parent_experiment` | `-x` | str | Experiment name (e.g., `piControl`) |
| `--parent_grid` | `-g` | str | Parent mesh file (required for river remapping) |
| `--outfile` | `-o` | str | Output file prefix (auto-generated if None) |
| `--meshfile` | `-m` | str | Target mesh file for remapping |
| `--bdyFile` | `-B` | str | Boundary coordinate file for specific boundaries |
| `--maskFile` | `-k` | str | File containing t, u, and v masks from parent grid. |
| `--forcing` | `-F` | str | Forcing type: `CanESM` (default) or `OMIP` |
| `--ic_ind` | `-i` | int | Time index for initial condition selection |
| `--hot_start` | `-H` | int | Generate hotstart from NEMO restart (1) or cold start (0) |
| `--Xdeg` | `-X` | float | Buffer zone width (degrees) around boundaries |
| `--run_start_year` | `-R` | int | Run start year (for type=-1) |
| `--run_start_month` | `-r` | int | Run start month (for type=-1) |
| `--loop` | `-l` | int | Sequencer loop number (for type=-1) |
| `--nemo_freq_months` | `-f` | int | NEMO output frequency in months (for type=-1) |
| `--mor` | `-M` | str | CMOR frequency/directory (e.g., `3hr`, `Amon`) |
| `--rvr` | `-v` | str | River file for scaling freshwater inputs |
| `--his2cmor` | `-c` | int | Use history files instead of CMORized (1) or CMORized (0) |
| `--flip_vel` | `-V` | int | Flip velocities in domain north for regional fold (1) or not (0) |

**Remapping Types:**

| Type | Description |
|------|-------------|
| `-1` | Calculate NEMO configuration info |
| `0` | Remap initial conditions (cold or hot start) |
| `1` | Remap boundary conditions with interpolation |
| `11` | Extract boundary conditions (no remapping) |
| `2` | Slice atmospheric forcing in time |
| `22` | Remap atmospheric forcing |
| `3` | Scale river inputs |
| `4` | Remap surface salinity |
| `-100` | Create single-category ice restart file |

**Configuration:**

Configuration can be provided via:
1. JSON file (default: `remap_canesm.json`)
2. Command-line arguments (override JSON values)
3. Combination of both

---

### Module: `ic_remap.py`

**Purpose:** Remap initial condition and restart files for NEMO.

#### `ic_remap(args)`

Remaps cold-start initial condition files (temperature and salinity) from a parent model to a child domain.

#### `rs_remap(args)`

Remaps NEMO restart files for hot starts on a different domain.

#### `ice_ice(args)`

Creates a single-category ice restart file from available CMORized outputs.

---

### Module: `bdy_remap.py`

**Purpose:** Process boundary conditions for regional NEMO domains.

#### `bdy_remap(args)`

Remaps global CMORized fields onto child domain boundaries with spatial interpolation.

#### `bdy_slc(args)`

Alternative function for extracting boundaries without remapping (useful when child domain is a subset of parent).
(Deprecated)

---

### Module: `frc_remap.py`

**Purpose:** Process atmospheric forcing and surface salinity fields.

#### `frc_slice(args)`

Extracts desired time range from atmospheric forcing files for use with pre-computed weight files.

#### `frc_remap(args)`

Fully remaps atmospheric forcing from parent to child grid (does not require pre-computed weights).

#### `sos_remap(args)`

Remaps surface salinity and temperature for use with NEMO's surface restoring.

---

### Module: `rvr_remap.py`

**Purpose:** Scale river discharge to match parent model freshwater input.

#### Function: `rvr_remap(args)`

**⚠️ WARNING:** This is a crude approximation. Use with caution.

**Mode 1: Direct Slicing** (`args.rvr is None`)
- Simply time-slices parent river file to desired year
- No remapping performed

**Mode 2: Scaling** (`args.rvr` specified)
- Scales template file to match parent freshwater input
- Maintains spatial distribution of template file
- Preserves ratio of river discharge locations

---

### Module: `remap_utils.py`

**Purpose:** Provides utility functions used across all remapping modules.

---

## Workflow Examples

### Example 1: Cold Start Initial Conditions

```bash
python remap_canesm.py -t 0 \
    --parent_name CanESM5 \
    --parent_experiment historical \
    --parent_ensemble r1i1p1f1 \
    --parent_path /path/to/parent/output \
    --meshfile /path/to/child_mesh.nc \
    --years 2000 \
    --ic_ind 0 \
    --Xdeg 10.0
```

**Output:** `data_1m_temperature_nomask.nc`, `data_1m_salinity_nomask.nc`

### Example 2: Hot Start from Restart

```bash
python remap_canesm.py -t 0 \
    -H 1 \
    --parent_name CanESM5 \
    --parent_experiment historical \
    --parent_ensemble r1i1p1f1 \
    --parent_path /path/to/parent/output \
    --meshfile /path/to/child_mesh.nc \
    --years 2000 \
    --ic_ind 11 \
    --runid TEST001
```

**Output:**
```
mc_TEST001_2000_m12_nemors/
├── TEST001_00000000_restart.nc
├── TEST001_00000000_restart_ice.nc
└── TEST001_00000000_restart_trc.nc
```

### Example 3: Boundary Conditions with Interpolation

```bash
python remap_canesm.py -t 1 \
    --parent_name CanESM5 \
    --parent_experiment historical \
    --parent_ensemble r1i1p1f1 \
    --parent_path /path/to/parent/output \
    --meshfile /path/to/child_mesh.nc \
    --years 2000 2001 2002 \
    --Xdeg 10.0
```

**Output:** `obc_north_y2000.nc`, `obc_south_y2000.nc`, etc. (for each variable and year)

### Example 4: Atmospheric Forcing Remap

```bash
python remap_canesm.py -t 22 \
    --parent_name CanESM5 \
    --parent_experiment historical \
    --parent_ensemble r1i1p1f1 \
    --parent_path /path/to/parent/output \
    --meshfile /path/to/child_mesh.nc \
    --years 2000 2005 \
    --mor Amon \
    --Xdeg 10.0
```

**Output:** Remapped atmospheric forcing files for each variable and year

### Example 5: Using JSON Configuration

```bash
# Create remap_config.json
cat > remap_config.json << 'EOF'
{
    "parent_name": "CanESM5",
    "parent_experiment": "historical",
    "parent_ensemble": "r1i1p1f1",
    "parent_path": "/path/to/parent/output",
    "meshfile": "/path/to/child_mesh.nc",
    "years": [2000, 2001, 2002],
    "Xdeg": 10.0
}
EOF

# Run with JSON (override years)
python remap_canesm.py -t 0 -j remap_config.json -y 2000 -y 2005
```

---

## Dependencies

### External Tools (Required)
- **CDO** (Climate Data Operators): For spatial/temporal operations
- **NCO** (NetCDF Operators): For netCDF file manipulation

### Python Packages
- `xarray`: Data model for netCDF files
- `numpy`: Numerical operations
- `scipy`: Interpolation functions
- `netCDF4`: NetCDF file I/O
- Standard library: `argparse`, `json`, `glob`, `subprocess`, `os`, `sys`, `time`, `shlex`

---

## Important Notes

### Known Limitations

**River Remapping:** The river remapping function is currently very rudimentary and performs simple volumetric scaling. It does not conserve spatial distribution accurately for different resolutions.

**Quantity Conservation:** CDO remapping operations may not conserve quantities perfectly, particularly for discrete operators like `remapdis`.

### Temporary Files

The scripts generate numerous temporary files with `.tmp.nc` extensions. These are automatically cleaned up at the end of each major processing step, but they can accumulate if jobs are interrupted. Clean manually if needed:

### Performance Considerations

- **Spatial Buffering:** The `--Xdeg` parameter significantly affects processing time. Larger buffers are safer but slower.
- **File I/O:** Processing is I/O-bound. Consider using fast storage for intermediate files.
- **Memory:** Large multi-year concatenations may require substantial RAM. Process year-by-year if memory is limited.

---

## Troubleshooting

In each case, outputs files are written to the work directory that provide some information about the remapping and where errors have ocurred. These files are:
- ic_status
- frc_status
- bc_status
- sos_status
- rvr_status

### No Files Found

**Error:** `No files found (Year: XXXX)`

**Solution:**
- Verify `--parent_path` points to correct directory
- Confirm file naming matches expected pattern: `{var}_{freq}_{name}_{experiment}_{ensemble}_gn_*.nc`
- Check that year exists in file names

### Coordinate Not Found

**Error:** `Could not find coordinates in {...}`

**Solution:**
- Ensure mesh file contains standard coordinate variables: `longitude`/`nav_lon` and `latitude`/`nav_lat`
- Run `checkMeshFile()` separately to diagnose

### CDO/NCO Commands Fail

**Error:** `RuntimeError: ... cdo/ncks ...`

**Solution:**
- Verify CDO and NCO are installed and in PATH
- Check netCDF file integrity: `ncdump -h {file}`
- Try operations manually on subset file to diagnose

### Memory/Disk Space Issues

**Solution:**
- Process one year at a time instead of ranges
- Increase `--Xdeg` buffer cautiously (reduces processing but increases runtime)
- Use `--outfile` to specify output on filesystem with more space

---

## Contributing & Support

For issues, suggestions, or contributions, contact the development team.

---

**Documentation written by:** Jonathan Izett with the help of Claude Haiku
