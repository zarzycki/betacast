import numpy as np
import xarray as xr
import argparse
import subprocess
import psutil
import glob
import os
import sys
import csv
import cftime
import shlex
import platform
import datetime
from scipy.ndimage import gaussian_filter
from numba import jit
import logging
logger = logging.getLogger(__name__)


def log_resource_usage(label=""):
    process = psutil.Process()
    cpu_percent = process.cpu_percent(interval=1)
    memory_info = process.memory_info()
    memory_gb = memory_info.rss / 1024 / 1024 / 1024  # Convert to GB
    sys_mem = psutil.virtual_memory()
    logger.info(f"[MEMORY {label}] Process: {memory_gb:.2f} GB | System: {sys_mem.percent:.1f}% used")


def configure_logging(verbose=False):
    logging_level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=logging_level,
        datefmt='%Y-%m-%d %H:%M:%S',
        format='%(asctime)s - %(levelname)s - %(message)s',
        stream=sys.stdout,
        force=True
    )
    numba_logger = logging.getLogger('numba')
    numba_logger.setLevel(logging.WARNING)
    mpl_logger = logging.getLogger('matplotlib')
    mpl_logger.setLevel(logging.WARNING)
    if verbose:
        logging.info("Verbose mode is on. More detailed logging information will be shown.")


def get_betacast_path():
    BETACAST = os.getenv("BETACAST")

    # Get the directory of the main script (the one being executed)
    main_script_dir = os.path.dirname(os.path.abspath(sys.argv[0]))

    if BETACAST is None:
        logging.info("BETACAST unset. Running local only. Export BETACAST env to run elsewhere")
        # Find the betacast directory by traversing up the directory tree
        current_dir = main_script_dir
        found_betacast = False

        while current_dir != os.path.dirname(current_dir):  # Stop at root
            if os.path.basename(current_dir) == "betacast":
                BETACAST = current_dir
                found_betacast = True
                break
            current_dir = os.path.dirname(current_dir)

        if not found_betacast:
            logging.warning("Could not find 'betacast' directory in path. Using parent directory.")
            BETACAST = os.path.dirname(main_script_dir)

    # The subfolder is the directory containing the main script
    subfolder = os.path.basename(main_script_dir)

    PATHTOHERE = os.path.join(BETACAST, subfolder)

    logging.info(f"BETACAST is set to {BETACAST}")
    logging.info(f"PATHTOHERE is set to {PATHTOHERE}")

    return BETACAST, PATHTOHERE


def get_git_describe(repo_path):
    """Return a short git description (tag/hash, +dirty flag) of repo_path, or None."""
    try:
        result = subprocess.run(
            ["git", "-C", repo_path, "describe", "--always", "--dirty", "--tags"],
            capture_output=True, text=True, timeout=10)
        if result.returncode == 0 and result.stdout.strip():
            return result.stdout.strip()
        logging.debug(f"git describe failed in {repo_path}: {result.stderr.strip()}")
    except Exception as e:
        logging.debug(f"Could not run git describe in {repo_path}: {e}")
    return None


def get_provenance_atts(betacast_path=None, existing_history=None):
    """Build a dict of global attributes documenting how this file was generated.

    Includes a CF-style 'history' line holding the full generation command, which is
    appended to existing_history if the caller is modifying/copying an upstream file.
    """
    try:
        command_line = shlex.join([sys.executable] + sys.argv)
    except AttributeError:  # shlex.join is Python 3.8+
        command_line = " ".join([sys.executable] + sys.argv)

    timestamp = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    history_line = f"{timestamp}: {command_line}"
    if existing_history:
        history = f"{existing_history.rstrip()}\n{history_line}"
    else:
        history = history_line

    atts = {
        "history": history,
        "command_line": command_line,
        "invoked_from": os.getcwd(),
        "betacast_script": os.path.abspath(sys.argv[0]),
        "created_by": os.environ.get("USER", os.environ.get("LOGNAME", "unknown")),
        "created_on": platform.node(),
        "python_version": platform.python_version(),
    }

    if betacast_path:
        atts["betacast_path"] = betacast_path
        git_hash = get_git_describe(betacast_path)
        if git_hash:
            atts["betacast_version"] = git_hash

    return atts


def parse_args():
    parser = argparse.ArgumentParser(description="Process command-line arguments for climate data processing.")

    # Required arguments
    parser.add_argument('--datasource', type=str, required=True,
                        help='Data source: CFSR, ERA5, ERAI, GFS, CAM, RAP')
    parser.add_argument('--numlevels', type=int, required=True,
                        help='Number of vertical levels')
    parser.add_argument('--YYYYMMDDHH', type=int, required=True,
                        help='Initialization date in YYYYMMDDHH format')
    parser.add_argument('--data_filename', type=str, required=True,
                        help='Full path to file containing initial information')
    parser.add_argument('--wgt_filename', type=str, required=True,
                        help='Full path to ESMF weight file from ANL -> MOD')
    parser.add_argument('--se_inic', type=str, required=True,
                        help='Full path of file to write as output')

    # Optional arguments with defaults
    parser.add_argument('--dycore', type=str, default='se',
                        help='Dycore option: fv, se, mpas (default: se)')
    parser.add_argument('--RDADIR', type=str, default='',
                        help='Base path to RDA folder (default: "")')
    parser.add_argument('--mpas_as_cam', action='store_true',
                        help='If set, write MPAS in CAM physics output (default: False)')
    parser.add_argument('--compress_file', action='store_true',
                        help='If set, will attempt NetCDF "chunking" compression (default: False)')
    parser.add_argument('--write_floats', action='store_true',
                        help='If set, write outputs as single precision (default: False)')
    parser.add_argument('--add_cloud_vars', action='store_true', default=False,
                        help='If set, add CLDICE and CLDLIQ to output file (default: False)')
    parser.add_argument('--add_numconc_vars', action='store_true', default=False,
                        help='If set, add NUMCLD, NUMLIQ, and NUMICE to output file (default: False)')
    parser.add_argument('--add_chemistry', action='store_true', default=False,
                        help='If set, add O3 to output file (default: False)')
    parser.add_argument('--add_linoz', action='store_true', default=False,
                        help='If set, add simple Linoz v3 tracers (H2OLNZ, CH4LNZ, N2OLNZ, NOYLNZ) and E90 for E3SMv3 to output file, SE only (default: False)')
    parser.add_argument('--add_fields_from_files', type=str, default='',
                        help='Comma-separated list of monthly climo files (12 x nlev x nlat x nlon on pressure levels), add any fields not already in output file (default: "")')
    parser.add_argument('--adjust_config', type=str, default=' ',
                        help='String defining how to perform hydro adjustment (default: "")')
    parser.add_argument('--model_topo_file', type=str, default='',
                        help='File containing PHIS for FV or SE, or an MPAS inic file (default: "")')
    parser.add_argument('--mod_in_topo', type=str, default='',
                        help='Full path to PHIS field from downscaling MOD for pressure surface calculation (default: "")')
    parser.add_argument('--mod_remap_file', type=str, default='',
                        help='Full path to ESMF weight file that goes downscaling MOD -> ANL (default: "")')
    parser.add_argument('--mpasfile', type=str, default='',
                        help='XXXXXXX')
    parser.add_argument('--write_debug_dir', type=str, default='./',
                        help='XXXXXX (default: "./")')
    parser.add_argument('-v', '--verbose', action='store_true', help='Increase output verbosity for debugging')
    parser.add_argument('-f', '--write_debug_files', action='store_true', help='Write debug files')
    parser.add_argument('-atc', '--augment_tcs', action='store_true', help='Augment TCs')
    parser.add_argument('--vortex_namelist', type=str, default="", help='Vortex namelist')

    return parser.parse_args()


def parse_args_sst():
    parser = argparse.ArgumentParser(description="Process SST and Ice data for CESM F compsets.")

    # Required arguments
    parser.add_argument('--initdate', type=str, required=True,
                        help='Initialization date in format YYYYMMDDHH')
    parser.add_argument('--predict_docn', type=int, choices=[0, 1], required=True,
                        help='Flag for predict_docn: 0 (false) or 1 (true)')
    parser.add_argument('--inputres', type=str, required=True,
                        help='Input resolution (e.g., "180x360")')
    parser.add_argument('--datasource', type=str, required=True,
                        help='Data source (e.g., "GDAS", "NOAAOI")')
    parser.add_argument('--sstDataFile', type=str, required=True,
                        help='Full path to the SST data file')
    parser.add_argument('--iceDataFile', type=str, required=True,
                        help='Full path to the Ice data file')
    parser.add_argument('--SST_write_file', type=str, required=True,
                        help='Full path to the output SST file')

    # Optional arguments with defaults
    parser.add_argument('--smooth_ice', action='store_true', default=False,
                        help='If set, smooth the ice field (default: False)')
    parser.add_argument('--smooth_iter', type=int, default=3,
                        help='Number of iterations for smoothing the ice field (default: 3)')
    parser.add_argument('--TTHRESH', type=float, default=271.9,
                        help='Initial threshold for ice vs. open ocean (default: 271.9)')
    parser.add_argument('--KtoC', type=float, default=273.15,
                        help='Kelvin to Celsius conversion constant (default: 273.15)')
    parser.add_argument('-v', '--verbose', action='store_true',
                        help='Increase output verbosity for debugging')

    return parser.parse_args()


def delete_files(directory, wildcard_string):

    full_path = os.path.join(directory, wildcard_string)
    files_to_delete = glob.glob(full_path)

    if not files_to_delete:
        logging.info(f"No files matching {wildcard_string} in {directory}.")
        return

    command = f"rm -v {full_path}"

    try:
        subprocess.run(command, shell=True, check=True)
        logging.info(f"Files matching {wildcard_string} in {directory} have been deleted.")
    except subprocess.CalledProcessError as e:
        logging.info(f"An error occurred while deleting files: {e}")
    except OSError as e:
        logging.info(f"An OS error occurred: {e}")


def create_folder(directory):
    if not os.path.exists(directory):
        try:
            os.makedirs(directory)
            logging.info(f"Directory {directory} created.")
        except OSError as e:
            logging.info(f"An error occurred while creating the directory: {e}")
    else:
        logging.info(f"Directory {directory} already exists.")


def split_by_lengths(s, lengths):
    """
    Splits a string `s` into parts defined by `lengths`.
    """
    # note, if s comes from an integer (e.g., str(YYYYMMDDHH)), leading zeros are lost; zero pad first
    # e.g., split_by_lengths(str(YYYYMMDDHH).zfill(10), dtime_map)
    parts = []
    index = 0
    for length in lengths:
        parts.append(s[index:index + length])
        index += length
    return parts


def parse_YYYYMMDDHH(initdate):
    if len(initdate) != 10 or not initdate.isdigit():
        raise ValueError(f"initdate must be 10 digits (YYYYMMDDHH), got: '{initdate}'")
    yyyy = int(initdate[:4])
    mm = int(initdate[4:6])
    dd = int(initdate[6:8])
    hh = int(initdate[8:])
    return yyyy, mm, dd, hh


def find_closest_time(times, yearstr, monthstr, daystr, cyclestr, return_isel=False):
    if isinstance(times, np.ndarray):
        # Convert the strings to an ISO 8601 datetime format
        datetime_str = f"{yearstr}-{monthstr.zfill(2)}-{daystr.zfill(2)}T00:00:00"
        datetime_base = np.datetime64(datetime_str)

        # Add the number of hours from cyclestr (HH) to get the exact datetime
        datetime_target = datetime_base + np.timedelta64(int(cyclestr), 'h')
        logging.info(f"Target datetime: {datetime_target}")

        closest_index = np.argmin(np.abs(times - datetime_target))
        if return_isel:
            closest_time = closest_index
        else:
            closest_time = times[closest_index]
    else:
        # Thanks Lucas Prates!
        # Handle calculating the closest time if the time is cftime or numpy datetime
        test_time = times.values[0]
        if isinstance(test_time, cftime.datetime):
            # Times decoded as cftime objects (e.g., CESM noleap); build target in the same calendar
            target_time = cftime.datetime(int(yearstr), int(monthstr), int(daystr), int(cyclestr[:2]), calendar=test_time.calendar)
        else:
            # Times decoded as numpy datetime64
            target_time = np.datetime64(f"{yearstr}-{monthstr}-{daystr}T{cyclestr[:2]}:00")
        closest_time = min(times.values, key=lambda x: abs(x - target_time))

    return closest_time


def numpy_to_dataarray(numpy_array, dims, coords=None, attrs=None, name=None):
    """
    Converts a numpy array to an xarray DataArray.

    Parameters:
    - numpy_array: The numpy array to convert.
    - dims: A list of dimension names for the DataArray.
    - coords: Optional dictionary of coordinate arrays.
    - attrs: Optional dictionary of attributes to add to the DataArray.
    - name: Optional name for the DataArray.

    Returns:
    - data_array: The resulting xarray DataArray.
    """
    data_array = xr.DataArray(data=numpy_array, dims=dims, coords=coords, attrs=attrs, name=name)
    return data_array


def add_time_define_precision(var_in, precision, isncol, lat_dim="lat", lon_dim="lon"):
    """
    Adds a time dimension and converts the precision of the input variable.

    Parameters:
    var_in (xarray.DataArray or numpy.ndarray): Input variable.
    precision (str): Desired precision ("float", "single", "double").
    isncol (bool): True if the variable is ncol; False otherwise.
    lat_dim (str): Name of the latitude dimension (default is "lat").
    lon_dim (str): Name of the longitude dimension (default is "lon").

    Returns:
    xarray.DataArray: Output variable with time dimension and specified precision.
    """
    var_dims = var_in.shape

    if isncol:
        if len(var_dims) == 1:  # ncol -> time, ncol
            logging.info(f"Converting a ncol -> ncol {precision} with time attached!")
            ncol = var_dims[0]
            if precision in ["float", "single"]:
                var_out = xr.DataArray(np.zeros((1, ncol), dtype=np.float32), dims=["time", "ncol"])
            elif precision == "double":
                var_out = xr.DataArray(np.zeros((1, ncol), dtype=np.float64), dims=["time", "ncol"])
            else:
                raise ValueError("Invalid precision specified")
            var_out[0, :] = var_in.astype(var_out.dtype)

        elif len(var_dims) == 2:  # lev, ncol -> time, lev, ncol
            logging.info(f"Converting a lev, ncol -> lev, ncol {precision} with time attached!")
            nlev, ncol = var_dims
            if precision in ["float", "single"]:
                var_out = xr.DataArray(np.zeros((1, nlev, ncol), dtype=np.float32), dims=["time", "lev", "ncol"])
            elif precision == "double":
                var_out = xr.DataArray(np.zeros((1, nlev, ncol), dtype=np.float64), dims=["time", "lev", "ncol"])
            else:
                raise ValueError("Invalid precision specified")
            var_out[0, :, :] = var_in.astype(var_out.dtype)

    else:  # Not ncol
        if len(var_dims) == 2:  # lat_dim, lon_dim -> time, lat_dim, lon_dim
            logging.info(f"Converting a {lat_dim}, {lon_dim} -> {lat_dim}, {lon_dim} {precision} with time attached!")
            nlat, nlon = var_dims
            if precision in ["float", "single"]:
                var_out = xr.DataArray(np.zeros((1, nlat, nlon), dtype=np.float32), dims=["time", lat_dim, lon_dim])
            elif precision == "double":
                var_out = xr.DataArray(np.zeros((1, nlat, nlon), dtype=np.float64), dims=["time", lat_dim, lon_dim])
            else:
                raise ValueError("Invalid precision specified")
            var_out[0, :, :] = var_in.astype(var_out.dtype)

        elif len(var_dims) == 3:  # lev, lat_dim, lon_dim -> time, lev, lat_dim, lon_dim
            logging.info(f"Converting a lev, {lat_dim}, {lon_dim} -> lev, {lat_dim}, {lon_dim} {precision} with time attached!")
            nlev, nlat, nlon = var_dims
            if precision in ["float", "single"]:
                var_out = xr.DataArray(np.zeros((1, nlev, nlat, nlon), dtype=np.float32), dims=["time", "lev", lat_dim, lon_dim])
            elif precision == "double":
                var_out = xr.DataArray(np.zeros((1, nlev, nlat, nlon), dtype=np.float64), dims=["time", "lev", lat_dim, lon_dim])
            else:
                raise ValueError("Invalid precision specified")
            var_out[0, :, :, :] = var_in.astype(var_out.dtype)

    # Copy any metadata over to the output variable
    var_out.attrs = var_in.attrs

    return var_out

def replace_nans_with_fill_value(data_horiz, variables, NC_FLOAT_FILL):
    """
    Replace NaN values with _FillValue in specified numpy arrays within a dictionary.

    Parameters:
    -----------
    NC_FLOAT_FILL : float
        The fill value to replace NaN values with.

    data_horiz : dict
        A dictionary containing numpy arrays where NaNs should be replaced.

    variables : list of str
        A list of keys in data_horiz specifying which arrays to modify.

    Returns:
    --------
    dict
        The updated data_horiz dictionary with NaNs replaced in the specified variables.
    """
    for var in variables:
        if var in data_horiz:
            data_horiz[var] = np.where(np.isnan(data_horiz[var]), NC_FLOAT_FILL, data_horiz[var])
            logging.info(f"Replace_nans_with_fill_value: {var}")
        else:
            raise KeyError(f"Variable {var} not found in data_horiz.")
    return data_horiz


def clip_and_count(arr, min_thresh=None, max_thresh=None, round_to_int=False, var_name="Variable"):
    """
    Clips the values in the array to the specified minimum and maximum thresholds,
    and returns the clipped array along with the number of adjustments made.

    Parameters:
    - arr: numpy.ndarray
        The array to be clipped.
    - min_thresh: float or None
        The minimum threshold value. Values below this will be set to min_thresh.
    - max_thresh: float or None
        The maximum threshold value. Values above this will be set to max_thresh.
    - round_to_int: boolean (default False)
        If true, round field to nearest integer before clipping/counting.
    - var_name: str
        The name of the variable for diagnostic output.

    Returns:
    - clipped_arr: numpy.ndarray
        The clipped array.
    """

    if round_to_int:
        logging.info(f"Rounding requested for {var_name} to integer value.")
        arr = np.round(arr)

    # Apply the maximum threshold if specified
    if max_thresh is not None:
        max_adjustments = np.sum(arr > max_thresh)
        arr = np.where(arr > max_thresh, max_thresh, arr)
        logging.info(f"Number of {var_name} adjustments for values above {max_thresh}: {max_adjustments}")

    # Apply the minimum threshold if specified
    if min_thresh is not None:
        min_adjustments = np.sum(arr < min_thresh)
        arr = np.where(arr < min_thresh, min_thresh, arr)
        logging.info(f"Number of {var_name} adjustments for values below {min_thresh}: {min_adjustments}")

    if np.any(np.isnan(arr)):
        logging.info(f"WARNING: {var_name} is missing data...")
        logging.info("This is expected for a regional dataset, but not desirable for a global one")

    return arr


def create_cf_time(year, month, day, hour, base_time="1850-01-01 00:00:00", time_units="days since", calendar="standard"):
    """
    Create a CF-compliant time array from year, month, day, and hour.

    Parameters:
    - year, month, day, hour: Arrays or scalars of year, month, day, and hour
    - base_time: The reference time in the format "YYYY-MM-DD HH:MM:SS"
    - time_units: The time units for the output (e.g., "days since" or "hours since")

    Returns:
    - time: A numpy array of CF-compliant time values
    - time_attrs: A dictionary with attributes to assign to the time variable in xarray
    """

    print(f"CMZ: {base_time}")

    # Parse base_time
    # Split on space
    date_part, time_part = base_time.split()
    # Now get YYYY, MM, DD from first half
    base_year, base_month, base_day = map(int, date_part.split('-'))
    # Get HH MM SS from second half
    hh, mm, ss = map(int, time_part.split(':'))

    # Compute seconds since midnight (SSSSS)
    seconds_of_day = hh * 3600 + mm * 60 + ss
    seconds_of_day_str = f"{seconds_of_day:05d}"  # zero-padded to 5 digits

    # Assemble YYYY-MM-DD-SSSSS
    base_timestring = f"{base_year:04d}-{base_month:02d}-{base_day:02d}-{seconds_of_day_str}"

    nptime = cftime.date2num(
        cftime.DatetimeGregorian(year, month, day, hour),
        units=f"{time_units} {base_time}"
    )
    nptime = np.array([nptime], dtype=np.float64)

    time_attrs = {
        "units": f"{time_units} {base_time}",
        "calendar": calendar,
        "base_timestring": base_timestring,
    }

    return nptime, time_attrs


def print_all_variables_info(name_width=22, type_width=40, shape_width=18, value_width=50, size_width=15):
    # Get the current frame
    frame = sys._getframe(1)

    # Get all local variables in the current frame
    local_vars = frame.f_locals

    logging.info(f"{'Variable Name':<{name_width}} {'Type':<{type_width}} {'Shape':<{shape_width}} {'Value':<{value_width}} {'Size (bytes)':<{size_width}}")
    logging.info("=" * (name_width + type_width + shape_width + value_width + size_width))

    for var_name, var_value in local_vars.items():
        var_type = str(type(var_value))[:type_width]
        var_shape = ''
        var_size = sys.getsizeof(var_value)

        # Determine the shape and size for numpy arrays and xarray DataArrays
        if isinstance(var_value, (np.ndarray, xr.DataArray)):
            var_shape = str(var_value.shape)[:shape_width]
            var_size = var_value.nbytes if isinstance(var_value, np.ndarray) else var_value.nbytes
        elif isinstance(var_value, xr.Dataset):
            var_shape = str({dim: size for dim, size in var_value.sizes.items()})[:shape_width]
            var_size = sum([var.nbytes for var in var_value.data_vars.values()])

        # Truncate the value for xarray.Dataset to avoid multi-line printing
        if isinstance(var_value, xr.Dataset):
            display_value = "<xarray.Dataset>"[:value_width]
        elif isinstance(var_value, xr.DataArray):
            flattened_value = var_value.values.flatten()
            display_value = f"{flattened_value[0]}..." if flattened_value.size > 0 else "Empty"
        elif isinstance(var_value, np.ndarray):
            display_value = f"{var_value.flatten()[0]}..." if var_value.size > 0 else "Empty"
        else:
            display_value = str(var_value)[:value_width]

        logging.info(f"{var_name:<{name_width}} {var_type:<{type_width}} {var_shape:<{shape_width}} {display_value:<{value_width}} {var_size:<{size_width}}")


def print_debug_file(output_filename, **kwargs):
    """
    Create an xarray Dataset from the given variables and save it to a NetCDF file.

    Parameters:
    - output_filename: Name of the output NetCDF file
    - **kwargs: Arbitrary number of variables to include in the Dataset.
                Each key should be the variable name.
                Each value should be a tuple where the first element is a list of dimension names,
                and the second element is the variable data (numpy array).
    """
    # Prepare the data dictionary for the Dataset
    data_dict = {}
    for var_name, (dims, var_data) in kwargs.items():
        if isinstance(var_data, np.ndarray):
            # Add the variable to the Dataset dictionary
            data_dict[var_name] = (dims, var_data.astype(np.float32))
        else:
            raise ValueError(f"Unsupported data type for variable '{var_name}': {type(var_data)}")

    # Create an xarray.Dataset
    ds = xr.Dataset(data_dict)

    # Save the dataset to a NetCDF file
    ds.to_netcdf(output_filename)


def print_debug_file_wrapper(output_filename, data_dict, dycore, varlist=None, grid_dims=None,
                               level_dim="level", level_coord=None):
    """
    Write debug file from a data dictionary, automatically inferring dimensions based on dycore.
    Invokes print_debug_file to actually print the file (see above function)

    Parameters:
    - output_filename: Name of the output NetCDF file
    - data_dict: Dictionary of variable_name -> numpy array
    - dycore: Dycore type ('se', 'scream', 'mpas', 'fv')
    - varlist: Optional list of variable names to write. If None, writes all arrays in data_dict
    - grid_dims: Optional tuple of grid dimensions for FV (nlat, nlon). If None, inferred from 'ps' shape.
    - level_dim: Name to use for vertical dimension (default: "level"). Use "lev" for hybrid coords,
                 "lev_p" for pressure levels, etc.
    - level_coord: Optional 1D array of vertical coordinate values to write as a coordinate variable.
                   If provided, will be written with dimension name matching level_dim.
    """
    # Default variable list if not specified
    if varlist is None:
        varlist = [k for k, v in data_dict.items() if isinstance(v, np.ndarray)]

    # Determine if this is an unstructured or structured grid
    is_unstructured = dycore in ('se', 'scream', 'mpas')

    # Get grid dimensions from ps if not provided
    if grid_dims is None and 'ps' in data_dict:
        grid_dims = data_dict['ps'].shape

    # Build kwargs for print_debug_file
    kwargs = {}

    # Add vertical coordinate if provided
    if level_coord is not None:
        kwargs[level_dim] = ([level_dim], level_coord)

    for varname in varlist:
        if varname not in data_dict:
            continue
        arr = data_dict[varname]
        if not isinstance(arr, np.ndarray):
            continue

        # Infer dimensions from array shape
        ndim = arr.ndim
        if is_unstructured:
            if ndim == 1:
                dims = ["ncol"]
            elif ndim == 2:
                dims = [level_dim, "ncol"]
            elif ndim == 3:
                dims = [level_dim, "ncol", "extra"]  # rare case
            else:
                logging.warning(f"Skipping {varname}: unsupported ndim={ndim} for unstructured grid")
                continue
        else:  # fv
            if ndim == 1:
                # Could be lat or lon - try to infer
                if grid_dims and len(grid_dims) == 2:
                    if arr.shape[0] == grid_dims[0]:
                        dims = ["lat"]
                    elif arr.shape[0] == grid_dims[1]:
                        dims = ["lon"]
                    else:
                        dims = ["dim0"]
                else:
                    dims = ["dim0"]
            elif ndim == 2:
                dims = ["lat", "lon"]
            elif ndim == 3:
                dims = [level_dim, "lat", "lon"]
            else:
                logging.warning(f"Skipping {varname}: unsupported ndim={ndim} for FV grid")
                continue

        kwargs[varname] = (dims, arr)

    print_debug_file(output_filename, **kwargs)


@jit(nopython=True)
def _smth9_is_msg(val, xmsg):
    """True if val is missing (NaN, or equal to a non-NaN xmsg)."""
    return np.isnan(val) or val == xmsg


@jit(nopython=True)
def dsmth9(X, P, Q, LWRAP, XMSG=np.nan):
    """
    Perform 9-point smoothing on a 2D array X, matching NCL's smth9.

    Parameters:
    - X: 2D input/output array (numpy array), shape (NJ, NI), e.g. (nlat, nlon)
    - P: First weight (suggested value 0.50)
    - Q: Second weight (suggested value 0.25)
    - LWRAP: If True, treat the rightmost dimension (I, e.g. lon) as cyclic
    - XMSG: Value of missing points (NaN is always treated as missing)

    Returns:
    - X: Smoothed 2D array

    Notes:
    - Port of NCL's Fortran DSMTH9 where X(NI,NJ) is column-major, so Fortran's
      fastest-varying (cyclic) I index is numpy's rightmost axis here.
    - Edges are not smoothed, except the left/right (I) edges when LWRAP is True.
    - A point is not smoothed if it or any of its 8 neighbors is missing.
    """
    NJ, NI = X.shape

    if NI < 3 or NJ < 3:
        print(f"Too few points in smth9: error {NI} {NJ}")
        return X

    # Precompute constants
    PO4 = P / 4.0
    QO4 = Q / 4.0

    # Initialize the work array WRK
    WRK = np.full_like(X, XMSG)

    # Set the loop bounds depending on the wraparound flag (cyclic in I only)
    if LWRAP:
        NIB = 0
        NIE = NI
    else:
        NIB = 1
        NIE = NI - 1
    NJB = 1
    NJE = NJ - 1

    # Perform smoothing
    for J in range(NJB, NJE):
        for I in range(NIB, NIE):
            JM1 = J - 1
            JP1 = J + 1
            IM1 = I - 1 if I > 0 else NI - 1
            IP1 = I + 1 if I < NI - 1 else 0

            if (
                _smth9_is_msg(X[J, I], XMSG) or _smth9_is_msg(X[JP1, IM1], XMSG) or
                _smth9_is_msg(X[J, IM1], XMSG) or _smth9_is_msg(X[JM1, IM1], XMSG) or
                _smth9_is_msg(X[JM1, I], XMSG) or _smth9_is_msg(X[JM1, IP1], XMSG) or
                _smth9_is_msg(X[J, IP1], XMSG) or _smth9_is_msg(X[JP1, IP1], XMSG) or
                _smth9_is_msg(X[JP1, I], XMSG)
            ):
                WRK[J, I] = X[J, I]
            else:
                TERM1 = PO4 * (X[J, IM1] + X[JM1, I] + X[J, IP1] + X[JP1, I] - 4.0 * X[J, I])
                TERM2 = QO4 * (X[JP1, IM1] + X[JM1, IM1] + X[JM1, IP1] + X[JP1, IP1] - 4.0 * X[J, I])
                WRK[J, I] = X[J, I] + TERM1 + TERM2

    # Transfer back to original array
    X[NJB:NJE, NIB:NIE] = WRK[NJB:NJE, NIB:NIE]

    return X


def latRegWgt(lat, nType="float", opt=0):
    """
    Generates [sin(lat+dlat/2) - sin(lat-dlat/2)] weights for equally spaced (regular) global grids that will sum to 2.0.

    Parameters:
    - lat: 1D array-like of latitudes of the global grid (in degrees).
    - nType: The type of variable to be returned ("float" or "double").
    - opt: Not used. Set to 0.

    Returns:
    - weights: A 1D array of weights of the same size as lat.
    """

    # Convert lat to radians
    lat_rad = np.radians(lat)
    dlat = np.abs(np.diff(lat_rad).mean())  # Assume uniform spacing and get the mean difference

    # Calculate weights
    weights = np.sin(lat_rad + dlat / 2) - np.sin(lat_rad - dlat / 2)

    # Ensure the weights sum to 2.0
    weights *= 2.0 / np.sum(weights)

    # Convert to the specified type
    if nType == "float":
        weights = weights.astype(np.float32)
    elif nType == "double":
        weights = weights.astype(np.float64)
    else:
        raise ValueError("nType must be 'float' or 'double'.")

    return weights


def smooth_with_smth9(var, numiter, p=0.5, q=0.25):
    if var.ndim == 3:
        logging.info(f"SMOOTH (SMTH9): Received 3 dimensions, assuming (time, lat, lon) or (lev, lat lon)")
        for ii in range(numiter):
            logging.info(f"SMOOTH (SMTH9) ITER: {ii+1}")
            for level in range(var.shape[0]):
                smoothed = dsmth9(var[level, :, :], p, q, True)
                if smoothed.shape != var[level, :, :].shape:
                    raise ValueError(f"Shape mismatch after smoothing. Expected {var[level, :, :].shape}, but got {smoothed.shape}.")
                var[level, :, :] = smoothed
    elif var.ndim == 2:
        logging.info(f"SMOOTH (SMTH9): Received 2 dimensions, assuming lat/lon")
        for ii in range(numiter):
            logging.info(f"SMOOTH (SMTH9) ITER: {ii+1}")
            smoothed = dsmth9(var, p, q, True)
            if smoothed.shape != var.shape:
                raise ValueError(f"Shape mismatch after smoothing. Expected {var.shape}, but got {smoothed.shape}.")
            var = smoothed
    else:
        raise ValueError("Input array must be either 2D or 3D.")

    return var


def smooth_with_gaussian(var, numiter, sigma=1, truncate=4.0):

    for ii in range(numiter):
        logging.info(f"SMOOTH (SCIPY GAUS) ITER: {ii+1}")
        var = gaussian_filter(var, sigma=sigma, truncate=truncate)

    return var


def linmsg_n(x, opt, dim, fill_all_nans=None):
    x = np.asarray(x)
    fill_value = np.nan  # Default fill value for missing values

    # Handling options for beginning and end missing values
    if isinstance(opt, int):
        end_point_option = opt
        max_consecutive = None
    elif isinstance(opt, (list, tuple)) and len(opt) == 2:
        end_point_option, max_consecutive = opt
    else:
        raise ValueError("opt must be an integer or a list/tuple with two elements.")

    # Swap the specified dimension to the last axis
    x = np.moveaxis(x, dim, -1)
    shape = x.shape
    x = x.reshape(-1, shape[-1])

    for i in range(x.shape[0]):
        valid = ~np.isnan(x[i, :])

        if not np.any(valid):
            # Fill the entire slice with the specified fill value if all values are NaN
            if fill_all_nans is not None:
                x[i, :] = fill_all_nans
            continue

        if end_point_option < 0:
            # Handling missing values at the beginning
            if np.isnan(x[i, 0]):
                first_valid = np.argmax(valid)
                x[i, :first_valid] = x[i, first_valid]
            # Handling missing values at the end
            if np.isnan(x[i, -1]):
                last_valid = len(x[i, :]) - np.argmax(valid[::-1]) - 1
                x[i, last_valid+1:] = x[i, last_valid]

        # Interpolation
        indices = np.arange(x.shape[1])

        if max_consecutive is not None:
            segments = np.split(indices[valid], np.where(np.diff(indices[valid]) > max_consecutive)[0] + 1)
            for segment in segments:
                if len(segment) > 1:
                    x[i, segment[0]:segment[-1] + 1] = np.interp(indices[segment[0]:segment[-1] + 1], segment, x[i, segment])
        else:
            x[i, :] = np.interp(indices, indices[valid], x[i, valid])

        if end_point_option >= 0:
            x[i, np.isnan(x[i, :])] = fill_value

    # Reshape to the original array dimensions
    x = x.reshape(shape)
    x = np.moveaxis(x, -1, dim)

    return x


@jit(nopython=True)
def _poisxy2(A, SP, IS_CYCLIC, NSCAN, EPSX):
    """
    Gauss-Seidel relaxation of Laplace's equation over the points where SP != 0.
    A and SP are (NJ, NI), e.g. (nlat, nlon), I (lon) is the cyclic dim.
    Non-cyclic edges reflect (use the interior neighbor on both sides).
    """
    NJ, NI = A.shape

    for N in range(NSCAN):
        RESMAX = 0.0
        for J in range(NJ):
            JM1 = J - 1 if J > 0 else 1
            JP1 = J + 1 if J < NJ - 1 else NJ - 2
            for I in range(NI):
                if SP[J, I] == 0.0:
                    continue
                if IS_CYCLIC:
                    IM1 = I - 1 if I > 0 else NI - 1
                    IP1 = I + 1 if I < NI - 1 else 0
                else:
                    IM1 = I - 1 if I > 0 else 1
                    IP1 = I + 1 if I < NI - 1 else NI - 2
                RES = (A[J, IM1] + A[J, IP1] + A[JM1, I] + A[JP1, I]) * 0.25 - A[J, I]
                RES = RES * SP[J, I]
                A[J, I] = A[J, I] + RES
                if abs(RES) > RESMAX:
                    RESMAX = abs(RES)
        if RESMAX <= EPSX:
            break

    return A, N + 1, RESMAX


def poisson_grid_fill(var, is_cyclic, guess, nscan, eps, relc, opt=0):
    """
    Replace missing (NaN) values in a grid via Poisson relaxation, matching NCL's poisson_grid_fill.

    Parameters:
    - var: 2D or ND numpy array, rightmost two dims are (lat, lon). Filled in place and returned.
    - is_cyclic: If True, treat the rightmost dimension (lon) as cyclic
    - guess: 0 = initial guess of zero, 1 = zonal (row) mean of valid points
    - nscan: Maximum number of relaxation scans
    - eps: Stop when the max residual falls below this value (variable dependent)
    - relc: Relaxation coefficient (NCL suggests 0.45 - 0.6)
    - opt: Not used (kept to match NCL signature)

    Returns:
    - var: Filled array
    """
    shape = var.shape
    var2d = var.reshape(-1, shape[-2], shape[-1])

    for k in range(var2d.shape[0]):
        A = var2d[k].astype(np.float64)
        msg = np.isnan(A)
        if not np.any(msg):
            continue
        if np.all(msg):
            logging.warning("POISSON_GRID_FILL: all values missing, nothing to fill")
            continue

        # Initial guess at missing points
        if guess == 1:
            nvalid = np.sum(~msg, axis=-1)
            zmean = np.where(nvalid > 0, np.nansum(A, axis=-1) / np.maximum(nvalid, 1), 0.0)
            A = np.where(msg, zmean[:, np.newaxis], A)
        else:
            A = np.where(msg, 0.0, A)

        SP = np.where(msg, relc, 0.0)
        A, nscanned, resmax = _poisxy2(A, SP, is_cyclic, nscan, eps)
        logging.debug(f"POISSON_GRID_FILL: {nscanned} scans, resmax {resmax}")
        var2d[k] = A

    return var2d.reshape(shape)


def print_and_return_varsize(ps_fv, u_fv, v_fv, t_fv, q_fv):
    """
    Function to print and return the maximum size of xarray DataArray variables in bytes.

    Parameters:
    -----------
    ps_fv, u_fv, v_fv, t_fv, q_fv : xarray.DataArray
        Variables whose sizes are to be determined.

    Returns:
    --------
    max_size : int
        The maximum size among the provided variables in bytes.
    """

    ps_sz = ps_fv.nbytes
    u_sz = u_fv.nbytes
    v_sz = v_fv.nbytes
    t_sz = t_fv.nbytes
    q_sz = q_fv.nbytes

    logging.info("~~~ VAR SIZES (bytes)")
    logging.info(f"ps: {ps_sz}")
    logging.info(f"u: {u_sz}")
    logging.info(f"v: {v_sz}")
    logging.info(f"t: {t_sz}")
    logging.info(f"q: {q_sz}")

    max_size = max(ps_sz, u_sz, v_sz, t_sz, q_sz)
    logging.info(f"Var max size: {max_size}")

    return max_size


def load_csv_column(csv_filename, column_name):
    """
    Reads a CSV file and extracts the specified column as a list.
    Ignores any values that are "-".

    Parameters:
        csv_filename (str): Path to the CSV file.
        column_name (str): The column to extract.

    Returns:
        list: A list of values from the specified column (converted to float).
    """
    column_values = []

    with open(csv_filename, "r") as file:
        reader = csv.reader(file)
        headers = next(reader)  # Read the header row

        # Find the index of the specified column
        try:
            col_index = headers.index(column_name)
        except ValueError:
            raise ValueError(f"Column '{column_name}' not found in the CSV file.")

        # Read each row and extract the specified column's values
        for row in reader:
            value = row[col_index].strip()  # Remove surrounding whitespace
            if value != "-":  # Ignore "-" values
                column_values.append(float(value))  # Convert to float and store

    return column_values


def detect_dycore_nc(dataset):
    """Detect if a netCDF4 Dataset uses SE or SCREAM variable naming convention."""
    variables = list(dataset.variables.keys())
    if 'T_mid' in variables or 'qv' in variables or 'horiz_winds' in variables:
        return 'scream'
    elif 'T' in variables or 'Q' in variables or 'U' in variables:
        return 'se'
    else:
        raise ValueError("Cannot determine dycore - no recognizable variable pattern found")


def load_variable_blending(dataset, dycore, var_name):
    """Load a variable from a netCDF4 Dataset, transposing SCREAM dims to (time, lev, ncol)."""
    if dycore == 'scream':
        if var_name == 'PS':
            return dataset.variables['ps'][:]
        elif var_name == 'T':
            return np.transpose(dataset.variables['T_mid'][:], (0, 2, 1))
        elif var_name == 'Q':
            return np.transpose(dataset.variables['qv'][:], (0, 2, 1))
        elif var_name == 'U':
            hw = dataset.variables['horiz_winds'][:]
            u = hw[:, :, 0, :]
            del hw
            return np.transpose(u, (0, 2, 1))
        elif var_name == 'V':
            hw = dataset.variables['horiz_winds'][:]
            v = hw[:, :, 1, :]
            del hw
            return np.transpose(v, (0, 2, 1))
    else:  # SE
        return dataset.variables[var_name][:]


def save_variable_blending(dataset, dycore, var_name, data):
    """Save a variable to a netCDF4 Dataset, transposing back for SCREAM."""
    if dycore == 'scream':
        if var_name == 'PS':
            dataset.variables['ps'][:] = data
        elif var_name == 'T':
            dataset.variables['T_mid'][:] = np.transpose(data, (0, 2, 1))
        elif var_name == 'Q':
            dataset.variables['qv'][:] = np.transpose(data, (0, 2, 1))
        elif var_name == 'U':
            hw = dataset.variables['horiz_winds'][:]
            hw[:, :, 0, :] = np.transpose(data, (0, 2, 1))
            dataset.variables['horiz_winds'][:] = hw
            del hw
        elif var_name == 'V':
            hw = dataset.variables['horiz_winds'][:]
            hw[:, :, 1, :] = np.transpose(data, (0, 2, 1))
            dataset.variables['horiz_winds'][:] = hw
            del hw
    else:  # SE
        dataset.variables[var_name][:] = data


def print_min_max_dict(data_vars):
    """
    Prints the minimum and maximum values for each key in the data_vars dictionary.
    Uses very fast sampling of first/last chunks for large arrays.

    Parameters:
    -----------
    data_vars : dict
        A dictionary where each key corresponds to a variable name and its value is a NumPy array or xarray DataArray.
    """
    logging.info("=" * 65)
    for key, data in data_vars.items():
        if isinstance(data, (np.ndarray, xr.DataArray)):
            if data.size > 1_000_000_000:  # For very large arrays
                if isinstance(data, xr.DataArray):
                    data = data.values
                # Look at first and last 1000 values only
                head = data.ravel()[:1000]
                tail = data.ravel()[-1000:]
                sample = np.concatenate([head, tail])
                approx_min = sample.min()
                approx_max = sample.max()
                logging.info(f"{key.upper()} shape: {data.shape} | Approx Max: {approx_max:.3f} | Approx Min: {approx_min:.3f} (sampled)")
            else:
                logging.info(f"{key.upper()} shape: {data.shape} | Max: {data.max()} | Min: {data.min()}")
    logging.info("=" * 65)
