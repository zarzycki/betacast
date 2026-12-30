import numpy as np
import xarray as xr
import glob
import os
import sys
import cfgrib

import pyfuncs
import vertremap
import cam2cam
import horizremap
import meteo

from constants import (
    grav, p0, t_freeze_K, dtime_map, OMEGA_LAT_THRESH
)

import logging
logger = logging.getLogger(__name__)

#### Generic

def load_cam_levels(PATHTOHERE, numlevels, load_xarray=False):
    """
    Loads the CAM levels data from a specified template file.

    Parameters:
    PATHTOHERE: Path to the directory containing the template file
    numlevels: Number of vertical levels to load

    Returns:
    hya, hyb, hyai, hybi, lev, ilev: The hybrid coefficients and levels
    """
    # Load the CAM levels file
    template_path = f"{PATHTOHERE}/L{numlevels}template.nc"
    fC = xr.open_dataset(template_path)

    # Extract the hybrid coefficients and levels
    if load_xarray:
        data = {
            'hya':  fC["hyam"],
            'hyb':  fC["hybm"],
            'hyai': fC["hyai"],
            'hybi': fC["hybi"],
            'lev':  fC["lev"],
            'ilev': fC["ilev"],
        }
    else:
        data = {
            'hya':  fC["hyam"].values,
            'hyb':  fC["hybm"].values,
            'hyai': fC["hyai"].values,
            'hybi': fC["hybi"].values,
            'lev':  fC["lev"].values,
            'ilev': fC["ilev"].values,
        }

    fC.close()

    logging.info("---------------------------------------------------------")
    logging.info("Loading CAM levels")
    logging.info(f"Loading {numlevels} level data")

    return data

def open_nc_dataset(data_filename):
    """Open a NetCDF file as an xarray Dataset."""
    return xr.open_dataset(data_filename)

def inspect_GRIB_file(data_filename):
    """Safely inspect GRIB file contents by opening all datasets separately"""
    datasets = cfgrib.open_datasets(data_filename)

    print(f"Found {len(datasets)} separate datasets in the file:")
    for i, ds in enumerate(datasets):
        print(f"\nDataset {i}:")
        print(f"  Variables: {list(ds.data_vars.keys())}")
        print(f"  Coordinates: {list(ds.coords.keys())}")
        if 'typeOfLevel' in ds.attrs:
            print(f"  typeOfLevel: {ds.attrs['typeOfLevel']}")
        if hasattr(ds, 'level') and 'level' in ds.coords:
            print(f"  Levels: {ds.coords['level'].values}")

    # Close all datasets
    for ds in datasets:
        ds.close()

def flip_level_dimension(data_vars, state_dimensions=3):
    """
    Flips the 'lev' dimension and all relevant 3-D arrays in data_vars if 'lev' is in descending order.

    Parameters:
    data_vars (dict): A dictionary containing arrays, where 'lev' is a key representing the levels and
                      3-D arrays need to be flipped if 'lev' is descending.

    Returns:
    dict: An updated version of data_vars with 'lev' and relevant 3-D arrays flipped if needed.
    """
    if np.all(np.diff(data_vars['lev']) < 0):
        logging.info("'lev' is in descending order, flipping all 3-D variables and 'lev' array.")

        # Flip 'lev' array
        data_vars['lev'] = data_vars['lev'][::-1]

        # Flip all 3-D arrays in data_vars
        for var_name, var_value in data_vars.items():
            if isinstance(var_value, np.ndarray) and var_value.ndim == state_dimensions:
                logging.debug(f"Flipping 3-D array: {var_name}")
                data_vars[var_name] = var_value[::-1, :, :]

    return data_vars


#### Sample data

# Alias since we are just loading a netcdf file
load_SAMPLE_file = open_nc_dataset

def load_SAMPLE_data(data_filename, dycore=None):

    # Dictionary to store the variables
    data_vars = {}

    # Load the sample dataset
    grb_file = load_SAMPLE_file(data_filename)

    data_vars['ps'] = grb_file.sp[0,:,:].values
    data_vars['t'] = grb_file.t[0,:,:,:].values
    data_vars['u'] = grb_file.u[0,:,:,:].values
    data_vars['v'] = grb_file.v[0,:,:,:].values
    data_vars['q'] = grb_file.q[0,:,:,:].values
    data_vars['cldice'] = grb_file.ciwc[0,:,:,:].values
    data_vars['cldliq'] = grb_file.clwc[0,:,:,:].values

    data_vars['lat'] = grb_file.latitude.values.astype(float)
    data_vars['lon'] = grb_file.longitude.values.astype(float)
    data_vars['lev'] = grb_file.pressure_level.values.astype(float) * 100.

    data_vars['ts'] = grb_file.t2m[0,:,:].values
    data_vars['phis'] = grb_file.phis[0,:,:].values

    # Load additional variables for MPAS dycore
    if dycore == 'mpas':
        data_vars['w'] = grb_file.w[0,:,:,:].values
        data_vars['w_is_omega'] = True
        data_vars['z'] = grb_file.z[0,:,:,:].values
        data_vars['z_is_phi'] = True

    # Flip ordering of levels to go from bottom to top
    data_vars = flip_level_dimension(data_vars)

    # Close the file
    grb_file.close()

    return data_vars


#### ERA5

# Alias since we are just loading a netcdf file
load_ERA5_file = open_nc_dataset

def load_ERA5RDA_variable(varname, the_dir, var_code, yearstr, monthstr, daystr, cyclestr, return_coords=False, return_hycoef=False):
    """
    Helper function to load a variable from an ERA5 RDA file file.

    Parameters:
    -----------
    return_coords : bool, optional (default False)
        If True, return coordinates along with the data.
    return_hycoef : bool, optional (default False)
        If True, return hybrid coefficients instead of coordinates.
        This option overrides return_coords if both are set to True.

    Returns:
    --------
    If return_hycoef is True:
        rda_data, hyam, hybm, ps
    Elif return_coords is True:
        rda_data, latitude, longitude, level
    Else:
        rda_data
    """
    rda_find = glob.glob(f"{the_dir}/{var_code}.{yearstr}{monthstr}{daystr}00_*.nc") or \
               glob.glob(f"{the_dir}/{var_code}.{yearstr}{monthstr}0100_*.nc")
    if not rda_find:
        raise FileNotFoundError(f"No matching files found for {var_code}")
    rda_file = xr.open_dataset(rda_find[0])
    rda_time = rda_file["time"]
    rda_thistime = pyfuncs.find_closest_time(rda_time, yearstr, monthstr, daystr, cyclestr)
    rda_data = rda_file[varname].sel(time=rda_thistime, method='nearest').values

    logging.debug(f"load_ERA5RDA_variable: Getting {varname} from {rda_find[0]}")

    if return_hycoef:
        # ERA5 "interface" is "half-level"
        # Formula: "p = a + b*ps" ;
        hyam = rda_file["a_model"].values / p0 if "a_model" in rda_file else None
        hybm = rda_file["b_model"].values if "b_model" in rda_file else None
        hyai = rda_file["a_half"].values / p0 if "a_half" in rda_file else None
        hybi = rda_file["b_half"].values if "b_half" in rda_file else None

        if hyam is None or hybm is None or hyai is None or hybi is None:
            rda_file.close()
            raise ValueError("All hybrid coefficients not found in the file")

        latitude = rda_file["latitude"].values.astype(float)
        longitude = rda_file["longitude"].values.astype(float)
        level = rda_file["level"].values.astype(float) * 100.0
        rda_file.close()
        return rda_data, latitude, longitude, level, hyam, hybm, hyai, hybi
    elif return_coords:
        latitude = rda_file["latitude"].values.astype(float)
        longitude = rda_file["longitude"].values.astype(float)
        level = rda_file["level"].values.astype(float) * 100.0
        rda_file.close()
        return rda_data, latitude, longitude, level
    else:
        rda_file.close()
        return rda_data

def load_ERA5RDA_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore, get_chemistry=False):
    # Define directories
    pl_dir = f"{RDADIR}/e5.oper.an.pl/{yearstr}{monthstr}"
    sf_dir = f"{RDADIR}/e5.oper.an.sfc/{yearstr}{monthstr}"

#         grblat = rda_file["latitude"].values.astype(float)
#         grblon = rda_file["longitude"].values.astype(float)
#         grblev = rda_file["level"].values.astype(float) * 100.0

    # Dictionary to store the variables
    data_vars = {}

    _, data_vars['lat'], data_vars['lon'], data_vars['lev'] = load_ERA5RDA_variable('T', pl_dir, "e5.oper.an.pl.128_130_t.ll025sc", yearstr, monthstr, daystr, cyclestr, return_coords=True)

    # Load required variables
    data_vars['ps'] = load_ERA5RDA_variable('SP', sf_dir, "e5.oper.an.sfc.128_134_sp.ll025sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['t'] = load_ERA5RDA_variable('T', pl_dir, "e5.oper.an.pl.128_130_t.ll025sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['u'] = load_ERA5RDA_variable('U', pl_dir, "e5.oper.an.pl.128_131_u.ll025uv", yearstr, monthstr, daystr, cyclestr)
    data_vars['v'] = load_ERA5RDA_variable('V', pl_dir, "e5.oper.an.pl.128_132_v.ll025uv", yearstr, monthstr, daystr, cyclestr)
    data_vars['q'] = load_ERA5RDA_variable('Q', pl_dir, "e5.oper.an.pl.128_133_q.ll025sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['cldliq'] = load_ERA5RDA_variable('CLWC', pl_dir, "e5.oper.an.pl.128_246_clwc.ll025sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['cldice'] = load_ERA5RDA_variable('CIWC', pl_dir, "e5.oper.an.pl.128_247_ciwc.ll025sc", yearstr, monthstr, daystr, cyclestr)

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    if dycore == 'mpas':
        data_vars['w'] = load_ERA5RDA_variable('W', pl_dir, "e5.oper.an.pl.128_135_w.ll025sc", yearstr, monthstr, daystr, cyclestr)
        data_vars['w_is_omega'] = True
        data_vars['z'] = load_ERA5RDA_variable('Z', pl_dir, "e5.oper.an.pl.128_129_z.ll025sc", yearstr, monthstr, daystr, cyclestr)
        data_vars['z_is_phi'] = True

    if get_chemistry:
        data_vars['o3'] = load_ERA5RDA_variable('O3', pl_dir, "e5.oper.an.pl.128_203_o3.ll025sc", yearstr, monthstr, daystr, cyclestr)

    data_vars['ts'] = load_ERA5RDA_variable('VAR_2T', sf_dir, "e5.oper.an.sfc.128_167_2t.ll025sc", yearstr, monthstr, daystr, cyclestr)

    ds = load_ERA5_file(data_filename)
    data_vars['phis'] = ds["Z"].isel(time=0).values
    ds.close()

    return data_vars

def load_ERA5mlRDA_data(RDADIR, data_filename, VERT_COORD_PATH, yearstr, monthstr, daystr, cyclestr, dycore):
    # Define directories
    ml_dir = f"{RDADIR}/e5.oper.an.ml/{yearstr}{monthstr}"

    # Dictionary to store the variables
    data_vars = {}

    # Get levs data from a CSV file
    # https://confluence.ecmwf.int/display/UDOC/L137+model+level+definitions
    data_vars['lev'] = np.array(pyfuncs.load_csv_column(f"{VERT_COORD_PATH}/era5_levs.csv", "pf [hPa]"), dtype=np.float32)
    data_vars['lev'] = data_vars['lev'] * 100.    # mb to Pa
    logging.debug(f"ERA5 model level nominal plevs: {data_vars['lev'][:3]} ... {data_vars['lev'][-3:]}")

    _, data_vars['lat'], data_vars['lon'], _, hyam, hybm, hyai, hybi = load_ERA5RDA_variable('T', ml_dir, "e5.oper.an.ml.0_5_0_0_0_t.regn320sc", yearstr, monthstr, daystr, cyclestr, return_hycoef=True)

    # Load required variables
    data_vars['ps'] = load_ERA5RDA_variable('SP', ml_dir, "e5.oper.an.ml.128_134_sp.regn320sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['t'] = load_ERA5RDA_variable('T', ml_dir, "e5.oper.an.ml.0_5_0_0_0_t.regn320sc", yearstr, monthstr, daystr, cyclestr)
    data_vars['u'] = load_ERA5RDA_variable('U', ml_dir, "e5.oper.an.ml.0_5_0_2_2_u.regn320uv", yearstr, monthstr, daystr, cyclestr)
    data_vars['v'] = load_ERA5RDA_variable('V', ml_dir, "e5.oper.an.ml.0_5_0_2_3_v.regn320uv", yearstr, monthstr, daystr, cyclestr)
    data_vars['q'] = load_ERA5RDA_variable('Q', ml_dir, "e5.oper.an.ml.0_5_0_1_0_q.regn320sc", yearstr, monthstr, daystr, cyclestr)

    if dycore == 'mpas':
        data_vars['w'] = load_ERA5RDA_variable('W', ml_dir, "e5.oper.an.ml.0_5_0_2_8_w.regn320sc", yearstr, monthstr, daystr, cyclestr)
        data_vars['w_is_omega'] = True

    # Get lowest model level t for ts
    data_vars['ts'] = data_vars['t'][-1, :, :]

    ds = load_ERA5_file(data_filename)
    data_vars['phis'] = ds["Z"].isel(time=0).values
    ds.close()

    if dycore == 'mpas':
        data_vars['w_is_omega'] = False
        tkv = data_vars['t'] * (1. + 0.61 * data_vars['q'])
        data_vars['z'] = cam2cam.cz2ccm(data_vars['ps'], data_vars['phis'], tkv, p0, hyam[::-1], hybm[::-1], hyai[::-1], hybi[::-1])
        data_vars['z_is_phi'] = False

    # Convert dry to wet?
    # data_vars['psdry'], data_vars['pw'] = meteo.ps_wet_to_dry_conversion(data_vars['ps'], data_vars['q'], hyai, hybi, p0, verbose=True)

    # Vertically interpolate the hybrid levels to constant pressure surfaces
    # We are essentially going to set the p levs to the nominal p levs from ECMWF
    data_vars = vertremap.interp_hybrid_to_pressure_wrapper(
        data_vars=data_vars,
        ps=data_vars['ps'],
        hyam=hyam,
        hybm=hybm,
        new_levels=data_vars['lev']
        )

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    # No cloud ice/liq, so set these to zero same shape as interpolated t
    data_vars['cldice'] = np.zeros_like(data_vars['t'])
    data_vars['cldliq'] = np.zeros_like(data_vars['t'])

    pyfuncs.print_min_max_dict(data_vars)

    return data_vars


#### CFSR

def get_CFSR_levels_for_var(grb_file_name, variable):
    grb_file = load_CFSR_file(grb_file_name, 'isobaricInhPa', variable)
    levels = grb_file.coords['isobaricInhPa'].values * 100.0
    grb_file.close()
    return levels

def get_CFSR_coords_for_var(grb_file_name, variable, coord, filter_arg='isobaricInhPa'):
    grb_file = load_CFSR_file(grb_file_name, filter_arg, variable)
    coords = grb_file.coords[coord].values
    grb_file.close()
    return coords

def load_CFSR_file(data_filename,TYPE_OF_LEVEL,VAR_SHORTNAME):
    return xr.open_dataset(
        data_filename,
        engine="cfgrib",
        backend_kwargs={
            'filter_by_keys': {
                'typeOfLevel': TYPE_OF_LEVEL,
                'shortName':  VAR_SHORTNAME
            }
        }
    )

def load_CFSR_variable(grb_file, varname):
    """Helper function to load a variable from a CFSR NetCDF file."""
    if varname in grb_file.variables:
        return grb_file[varname].values
    else:
        raise KeyError(f"Variable {varname} not found in the GRIB file.")

def load_and_extract_CFSR_variable(grb_file_name, level_type, variable):
    """
    Load and extract a variable from a CFSR GRIB file.

    Parameters:
    -----------
    grb_file_name : str
        The name of the GRIB file.

    level_type : str
        The type of level to filter by (e.g., 'surface', 'isobaricInhPa').

    variable : str
        The variable name to load from the GRIB file (e.g., 'sp', 't', 'u', 'v').

    Returns:
    --------
    np.ndarray
        The extracted data variable.
    """
    grb_file = load_CFSR_file(grb_file_name, level_type, variable)
    data = load_CFSR_variable(grb_file, variable)
    grb_file.close()
    return data

def rotate_grid_relative_winds(grb_file_name, data_vars, level_type='isobaricInhPa'):
    """
    Rotate u/v from grid-relative to earth-relative on Lambert conformal grids (e.g., WRF, RAP, HRRR).

    Only acts if the GRIB *explicitly says!* winds are grid-relative and the grid is Lambert

    Must be called on the native grid, before horizontal remapping!
    """

    # Grab u wind attributes/metadata
    grb_file = load_CFSR_file(grb_file_name, level_type, 'u')
    attrs = grb_file['u'].attrs
    grb_file.close()

    if attrs.get('GRIB_gridType') != 'lambert' or attrs.get('GRIB_uvRelativeToGrid', 0) != 1:
        logging.info(f"Regional model doesn't report that grid wind rotation is needed")
        return data_vars

    # Cone constant: controls how much grid north turns away from true north as lon changes
    lat1 = np.radians(attrs['GRIB_Latin1InDegrees'])
    lat2 = np.radians(attrs['GRIB_Latin2InDegrees'])
    # isclose defaults: atol = 1e-8 absolute tolerance, rtol = 1e-5 relative tolerance
    if np.isclose(lat1, lat2):
        # if lat1 and lat2 are effectively the same, use tangent cone formula
        cone = np.sin(lat1)
    else:
        # if they are not, use secant cone formula
        cone = (np.log(np.cos(lat1) / np.cos(lat2)) /
                np.log(np.tan(np.pi/4 + lat2/2) / np.tan(np.pi/4 + lat1/2)))

    # lon difference from the central meridian, wrapped to [-180, 180)
    dlon = (data_vars['lon'] - attrs['GRIB_LoVInDegrees'] + 180.) % 360. - 180.

    # Calculate the rotation angle and associated sin/cos
    alpha = cone * np.radians(dlon)
    cosa = np.cos(alpha)
    sina = np.sin(alpha)

    logging.info(f"Rotating grid-relative winds to earth-relative, cone={cone:.4f}, "
                 f"max angle={np.degrees(np.max(np.abs(alpha))):.1f} deg")

    # rotate grid-relative winds to Earth-relative
    u_grid = data_vars['u']
    v_grid = data_vars['v']
    data_vars['u'] = cosa * u_grid + sina * v_grid
    data_vars['v'] = cosa * v_grid - sina * u_grid

    return data_vars

def load_CFSR_data(grb_file_name, dycore, get_chemistry=False, ignore_clwmr=False, rotate_winds=False):

    # Inspect the file
    #inspect_GRIB_file(grb_file_name)

    # Dictionary to store the variables
    data_vars = {}

    # Use temperature to get base three coordinates
    data_vars['lat'] = get_CFSR_coords_for_var(grb_file_name,'t','latitude')
    data_vars['lon'] = get_CFSR_coords_for_var(grb_file_name,'t','longitude')
    data_vars['lev'] = get_CFSR_levels_for_var(grb_file_name, 't')

    data_vars['rhlev'] = get_CFSR_levels_for_var(grb_file_name, 'r')
    data_vars['windlev'] = get_CFSR_levels_for_var(grb_file_name, 'u')
    # Some regional products (e.g., RAP) have no clwmr; zero clouds
    if ignore_clwmr:
        # Cheat and copy lev
        logging.info("ignore_clwmr is True, setting cldlev to lev")
        data_vars['cldlev'] = data_vars['lev']
    else:
        data_vars['cldlev'] = get_CFSR_levels_for_var(grb_file_name, 'clwmr')

    data_vars['ps'] = load_and_extract_CFSR_variable(grb_file_name, 'surface', 'sp')
    data_vars['t'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 't')
    data_vars['u'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'u')
    data_vars['v'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'v')

    if get_chemistry:
        data_vars['o3'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'o3mr')

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    if dycore == "mpas":
        data_vars['w'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'w')
        data_vars['w_is_omega'] = True
        data_vars['z'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'gh')
        data_vars['z_is_phi'] = False

    if data_vars['windlev'].shape != data_vars['lev'].shape:
        logging.info(f"Interpolating u + v wind from {data_vars['windlev'].shape} to {data_vars['lev'].shape} levels")
        data_vars['u'] = vertremap.int2p_n(data_vars['windlev'], data_vars['u'], data_vars['lev'], linlog=2, dim=0)
        data_vars['v'] = vertremap.int2p_n(data_vars['windlev'], data_vars['v'], data_vars['lev'], linlog=2, dim=0)

    # Regional NCEP grids (RAP, HRRR) store grid-relative winds
    if rotate_winds:
        data_vars = rotate_grid_relative_winds(grb_file_name, data_vars)

    # Load and interpolate additional variables
    data_vars['rh_native'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'r')
    if ignore_clwmr:
        logging.info("ignore_clwmr is True, setting cloud liquid and ice to zero")
        data_vars['cldmix_native'] = np.zeros_like(data_vars['t'])
    else:
        data_vars['cldmix_native'] = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'clwmr')

    # Interpolate
    data_vars['rh'] = vertremap.int2p_n(data_vars['rhlev'],data_vars['rh_native'], data_vars['lev'], linlog=2, dim=0)
    data_vars['cldmix'] = vertremap.int2p_n(data_vars['cldlev'],data_vars['cldmix_native'], data_vars['lev'], linlog=2, dim=0)

    # Calculate specific humidity from RH
    # Load grblev (Pa), use numpy broadcasting to go from 1-D to 3-D, multiple by 0.01 to convert to mb
    data_vars['q'] = meteo.mixhum_ptrh((data_vars['lev'][:, np.newaxis, np.newaxis] * 0.01), data_vars['t'], data_vars['rh'])

    # Sort bad values
    data_vars['cldmix'] = np.where(np.isnan(data_vars['cldmix']), 0, data_vars['cldmix'])
    data_vars['cldmix'] = pyfuncs.clip_and_count(data_vars['cldmix'],max_thresh=0.01,var_name="cldmix")

    # Separate cloud ice and water
    data_vars['cldice'] = np.where(data_vars['t'] > t_freeze_K, 0, data_vars['cldmix'])
    data_vars['cldliq'] = np.where(data_vars['t'] > t_freeze_K, data_vars['cldmix'], 0)

    # Surface geopotential
    data_vars['phis']  = load_and_extract_CFSR_variable(grb_file_name, 'surface', 'orog')
    data_vars['phis'] = data_vars['phis'] * grav

    # Surface temperature -- try "surface" first, then 0.995 sigma if surface unavailable.
    try:
        data_vars['ts'] = load_and_extract_CFSR_variable(grb_file_name, 'surface', 't')
    except Exception as e_surface:
        logging.warning(f"Failed to load variable with 'surface' level: {e_surface}")
        try:
            data_vars['ts'] = load_and_extract_CFSR_variable(grb_file_name, 'sigma', 't')
        except Exception as e_sigma:
            logging.error(f"Failed to load variable with 'sigma' level: {e_sigma}")
            logging.error("Both attempts to load the variable failed. Exiting script.")
            sys.exit(1)

    pyfuncs.print_min_max_dict(data_vars)

    # Cleanup
    del data_vars['cldmix']
    del data_vars['cldlev']
    del data_vars['rhlev']
    del data_vars['windlev']
    del data_vars['rh']
    del data_vars['cldmix_native']
    del data_vars['rh_native']

    # Because GFS is bottom -> top, we have to flip to be top-to-bottom
    data_vars = flip_level_dimension(data_vars)

    return data_vars

def load_HRRRml_data(grb_file_name, dycore):
    """
    Load HRRR data and interpolate to constant pressure levels.

    HRRR has variables on hybrid levels that need to be interpolated to
    constant pressure surfaces using the 3D pressure field.
    """

    # Inspect the file
    #inspect_GRIB_file(grb_file_name)

    # Dictionary to store the variables
    data_vars = {}

    # Use surface variables to get ref coordinates
    data_vars['lat'] = get_CFSR_coords_for_var(grb_file_name, 'sp', 'latitude', 'surface')
    data_vars['lon'] = get_CFSR_coords_for_var(grb_file_name, 'sp', 'longitude', 'surface')

    # This really should be edited to get the nominal levels but I can't find the
    # hybrid sigma coords for HRRR
    #data_vars['lev'] = vertremap.hrrr_eta_to_plev()     # HRRRv1 and v2
    data_vars['lev'] = vertremap.__pres_lev_hrrr__       # HRRRv3 and v4

    # Load surface pressure
    data_vars['ps'] = load_and_extract_CFSR_variable(grb_file_name, 'surface', 'sp')

    # Load surface geopotential
    data_vars['phis'] = load_and_extract_CFSR_variable(grb_file_name, 'surface', 'orog')
    data_vars['phis'] = data_vars['phis'] * grav

    # Load 3D pressure field on hybrid levels
    pres_3d_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'pres')

    # Load atmospheric variables on hybrid levels
    t_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 't')
    u_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'u')
    v_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'v')
    q_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'q')

    # Optional variables for MPAS dycore
    if dycore == "mpas":
        w_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'w')
        # For geopotential height, try hybrid first, then isobaric
        try:
            z_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'gh')
            z_is_on_hybrid = True
        except Exception:
            logging.warning("Geopotential height not found on hybrid levels, trying isobaric...")
            z_isobaric = load_and_extract_CFSR_variable(grb_file_name, 'isobaricInhPa', 'gh')
            z_isobaric_levels = get_CFSR_levels_for_var(grb_file_name, 'gh')
            z_is_on_hybrid = False

    # Cloud variables on hybrid levels
    try:
        cldmix_hybrid = load_and_extract_CFSR_variable(grb_file_name, 'hybrid', 'clwmr')
    except Exception:
        logging.warning("Cloud variables not found on hybrid levels, setting to None")
        cldmix_hybrid = None

    # Now interpolate all hybrid-level variables to constant pressure levels
    logging.info("Interpolating variables from hybrid to pressure levels...")
    logging.debug(f"Temperature shape: {t_hybrid.shape}")
    logging.debug(f"Pressure shape: {pres_3d_hybrid.shape}")

    # Determine level dimension (0 or 1)
    level_dim = 1
    if len(t_hybrid.shape) == 4:  # (time, lev, lat, lon)
        level_dim = 1
    elif len(t_hybrid.shape) == 3:  # (lev, lat, lon)
        level_dim = 0

    logging.debug(f"Using level dimension: {level_dim}")

    # Interpolate main atmospheric variables
    data_vars['t'] = vertremap.int2p_n_extrap(
        pin=pres_3d_hybrid, xin=t_hybrid, pout=data_vars['lev'],
        linlog=1, dim=level_dim, flip_p=True,
        extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
    )

    data_vars['u'] = vertremap.int2p_n_extrap(
        pin=pres_3d_hybrid, xin=u_hybrid, pout=data_vars['lev'],
        linlog=1, dim=level_dim, flip_p=True,
        extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
    )

    data_vars['v'] = vertremap.int2p_n_extrap(
        pin=pres_3d_hybrid, xin=v_hybrid, pout=data_vars['lev'],
        linlog=1, dim=level_dim, flip_p=True,
        extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
    )

    # HRRR stores grid-relative winds
    data_vars = rotate_grid_relative_winds(grb_file_name, data_vars, level_type='hybrid')

    data_vars['q'] = vertremap.int2p_n_extrap(
        pin=pres_3d_hybrid, xin=q_hybrid, pout=data_vars['lev'],
        linlog=1, dim=level_dim, flip_p=True,
        extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
    )

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    # MPAS-specific variables
    if dycore == "mpas":
        data_vars['w'] = vertremap.int2p_n_extrap(
            pin=pres_3d_hybrid, xin=w_hybrid, pout=data_vars['lev'],
            linlog=1, dim=level_dim, flip_p=True,
            extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
        )
        data_vars['w_is_omega'] = True

        if z_is_on_hybrid:
            data_vars['z'] = vertremap.int2p_n_extrap(
                pin=pres_3d_hybrid, xin=z_hybrid, pout=data_vars['lev'],
                linlog=1, dim=level_dim, flip_p=True,
                extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
            )
        else:
            # Interpolate from isobaric to our target pressure levels
            data_vars['z'] = vertremap.int2p_n_extrap(
                pin=z_isobaric_levels[:, np.newaxis, np.newaxis],
                xin=z_isobaric, pout=data_vars['lev'],
                linlog=1, dim=level_dim, flip_p=True,
                extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
            )
        data_vars['z_is_phi'] = False

    if cldmix_hybrid is not None:
        data_vars['cldmix'] = vertremap.int2p_n_extrap(
            pin=pres_3d_hybrid, xin=cldmix_hybrid, pout=data_vars['lev'],
            linlog=1, dim=level_dim, flip_p=True,
            extrapolate=True, variable='other', ps=data_vars['ps'], phi_sfc=data_vars['phis']
        )
    else:
        # Create dummy cloud mixing ratio if not available
        logging.warning("Cloud mixing ratio not available, creating dummy field")
        data_vars['cldmix'] = np.zeros_like(data_vars['t'])

    # Clean up cloud data
    data_vars['cldmix'] = np.where(np.isnan(data_vars['cldmix']), 0, data_vars['cldmix'])
    data_vars['cldmix'] = pyfuncs.clip_and_count(data_vars['cldmix'], max_thresh=0.01, var_name="cldmix")

    # Separate cloud ice and water
    data_vars['cldice'] = np.where(data_vars['t'] > t_freeze_K, 0, data_vars['cldmix'])
    data_vars['cldliq'] = np.where(data_vars['t'] > t_freeze_K, data_vars['cldmix'], 0)

    # Surface temperature - try surface first
    try:
        data_vars['ts'] = load_and_extract_CFSR_variable(grb_file_name, 'surface', 't')
    except Exception as e_surface:
        logging.warning(f"Failed to load surface temperature: {e_surface}")
        try:
            # Try 2m temperature as backup
            data_vars['ts'] = load_and_extract_CFSR_variable(grb_file_name, 'heightAboveGround', 't2m')
            logging.info("Using 2m temperature as surface temperature")
        except Exception as e_2m:
            logging.warning(f"Failed to load 2m temperature: {e_2m}")
            logging.warning("Setting surface temperature from lowest atmospheric level")
            # lev is still bottom-to-top here (flip happens below), so index 0 is the near-surface level
            data_vars['ts'] = data_vars['t'][0, :, :]

    # Print diagnostics
    pyfuncs.print_min_max_dict(data_vars)

    # Clean up temporary variables
    if 'cldmix' in data_vars:
        del data_vars['cldmix']

    # Because GFS is bottom -> top, we have to flip to be top-to-bottom
    logging.debug(f"lev before flip: {data_vars['lev']}")
    data_vars = flip_level_dimension(data_vars)
    logging.debug(f"lev after flip: {data_vars['lev']}")

    logging.info(f"Successfully loaded HRRR data interpolated to {len(data_vars['lev'])} pressure levels")

    return data_vars


#### CAM/E3SM src data

# Alias since we are just loading a netcdf file
load_CAM_file = open_nc_dataset

def load_cam_data(grb_file_name, YYYYMMDDHH, mod_in_topo, mod_remap_file, dycore, write_debug_files=False, write_debug_dir="./"):

    data_vars = {}

    grb_file = load_CAM_file(grb_file_name)

    data_vars['lev'] = np.array([
        20, 30, 50, 100, 200, 300, 500, 700, 1000, 2000, 3000, 5000, 7000, 10000,
        15000, 20000, 25000, 30000, 35000, 40000, 45000, 50000, 55000, 60000,
        65000, 70000, 75000, 80000, 82500, 85000, 87500, 90000, 92000, 93000, 94000,
        95000, 96000, 97000, 98000, 99000,
        99500, 100000, 100500, 101000, 102000, 103000
    ], dtype=np.float32)

    yearstr, monthstr, daystr, cyclestr = pyfuncs.split_by_lengths(str(YYYYMMDDHH).zfill(10), dtime_map)

    cam_time = grb_file["time"]

    cam_thistime = pyfuncs.find_closest_time(cam_time, yearstr, monthstr, daystr, cyclestr)
    logging.info(f"Closest time: {cam_thistime}")

    # Select the closest time
    data_vars['ps'] = grb_file["PS"].sel(time=cam_thistime, method='nearest').values
    data_vars['t'] = grb_file["T"].sel(time=cam_thistime, method='nearest').values
    data_vars['u'] = grb_file["U"].sel(time=cam_thistime, method='nearest').values
    data_vars['v'] = grb_file["V"].sel(time=cam_thistime, method='nearest').values
    data_vars['q'] = grb_file["Q"].sel(time=cam_thistime, method='nearest').values

    logging.info(f"CAM: Using mod_in_topo: {mod_in_topo}")

    # Load topo data
    mod_in_topo_f = xr.open_dataset(mod_in_topo)
    data_vars['phis'] = mod_in_topo_f["PHIS"].values
    mod_in_topo_f.close()
    data_vars['ts'] = data_vars['t'][-1,:]

    # Horizontal remaps
    data_vars = horizremap.remap_all(data_vars, mod_remap_file, dycore=dycore)

    # Get relevant vertical coefficients from CAM file
    hyam = grb_file["hyam"].values
    hybm = grb_file["hybm"].values
    hyai = grb_file["hyai"].values
    hybi = grb_file["hybi"].values
    # Check if the remapped latitude is ascending or descending (to be used by omega_ccm_driver)
    cam_lat_descending = data_vars['lat'][0] > data_vars['lat'][1]
    grb_file.close()

    pyfuncs.print_min_max_dict(data_vars)

    if dycore == 'mpas':
        # Calculate omega

        data_vars['w_is_omega'] = True
        if cam_lat_descending:
            logging.info("flipping omega since calc needs to be S->N")
            data_vars['w'] = cam2cam.omega_ccm_driver(p0, data_vars['ps'][::-1, :], data_vars['u'][:, ::-1, :], data_vars['v'][:, ::-1, :], data_vars['lat'][::-1], data_vars['lon'], hyam, hybm, hyai, hybi)
            data_vars['w'] = data_vars['w'][:, ::-1, :]  # flip back
        else:
            data_vars['w'] = cam2cam.omega_ccm_driver(p0, data_vars['ps'], data_vars['u'], data_vars['v'], data_vars['lat'], data_vars['lon'], hyam, hybm, hyai, hybi)
        # Remove omega poleward of OMEGA_LAT_THRESH to deal with singularity
        data_vars['w'] = np.where(np.abs(data_vars['lat'])[np.newaxis, :, np.newaxis] > OMEGA_LAT_THRESH, 0.0, data_vars['w'])

        #data_vars['div'] = ddvfidf_wrapper(data_vars['u'], data_vars['v'], data_vars['lat'], data_vars['lon'], 3)

        tkv = data_vars['t'] * (1. + 0.61 * data_vars['q'])
        data_vars['z'] = cam2cam.cz2ccm(data_vars['ps'], data_vars['phis'], tkv, p0, hyam[::-1], hybm[::-1], hyai[::-1], hybi[::-1])
        data_vars['z_is_phi'] = False
        #data_vars['dpsl'], data_vars['dpsm'] = calculate_gradients(data_vars['ps'], data_vars['lat'], data_vars['lon'])
        #data_vars['div'], data_vars['vort'] = calculate_div_vort(data_vars['lat'], data_vars['lon'], data_vars['u'], data_vars['v'])
        #data_vars['pdel'] = dpres_hybrid_ccm(data_vars['ps'], p0, hyai, hybi)
        #data_vars['pmid'] = pres_hybrid_ccm(data_vars['ps'], p0, hyam, hybm)

        if write_debug_files:
            pyfuncs.print_debug_file(
                  write_debug_dir+"/"+"py_cam_raw.nc",
                  ps_cam=(["lat", "lon"], data_vars['ps']),
                  phis_cam=(["lat", "lon"], data_vars['phis']),
                  ts_cam=(["lat", "lon"], data_vars['ts']),
                  t_cam=(["lev", "lat", "lon"], data_vars['t']),
                  u_cam=(["lev", "lat", "lon"], data_vars['u']),
                  v_cam=(["lev", "lat", "lon"], data_vars['v']),
                  q_cam=(["lev", "lat", "lon"], data_vars['q']),
                  #tkv_cam=(["lev", "lat", "lon"], data_vars['tkv']),
                  z_cam=(["lev", "lat", "lon"], data_vars['z']),
                  #dpsl_cam=(["lat", "lon"], data_vars['dpsl']),
                  #dpsm_cam=(["lat", "lon"], data_vars['dpsm']),
                  #div_cam=(["lev", "lat", "lon"], data_vars['div']),
                  #pdel_cam=(["lev", "lat", "lon"], data_vars['pdel']),
                  #pmid_cam=(["lev", "lat", "lon"], data_vars['pmid']),
                  w_cam=(["lev", "lat", "lon"], data_vars['w']),
                  lat=(["lat"], data_vars['lat']),
                  lon=(["lon"], data_vars['lon'])
            )

    pyfuncs.print_min_max_dict(data_vars)

    # Vertically interpolate the CAM hybrid levels to constant pressure surfaces
    data_vars = vertremap.interp_hybrid_to_pressure_wrapper(
        data_vars=data_vars,
        ps=data_vars['ps'],
        hyam=hyam,
        hybm=hybm,
        new_levels=data_vars['lev']
        )

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    data_vars['cldice'] = np.zeros_like(data_vars['t'])
    data_vars['cldliq'] = np.zeros_like(data_vars['t'])

    return data_vars


#### CR20V3
# GLOBUS NERSC HPSS
# /home/projects/incite11/www/20C_Reanalysis_version_3/everymember_anal_netcdf/subdaily/${VAR}/

def load_CR20v3_mean_variable(varname, filepath, yearstr, monthstr, daystr, cyclestr, return_coords=False):
    """
    Load a single variable from a CR20v3 RDA NetCDF file, selecting the closest time.

    Parameters:
    -----------
    varname : str
        Variable name in the NetCDF file (e.g., 't', 'u', 'gh', 'q', 'sp').
    filepath : str
        Full path to the NetCDF file.
    yearstr, monthstr, daystr, cyclestr : str
        Date/time strings for time selection.
    return_coords : bool, optional (default False)
        If True, also return latitude, longitude, and level arrays.

    Returns:
    --------
    If return_coords is True:
        data, latitude, longitude, level (level in Pa)
    Else:
        data
    """
    ds = xr.open_dataset(filepath)
    rda_time = ds["time"]
    thistime = pyfuncs.find_closest_time(rda_time, yearstr, monthstr, daystr, cyclestr)
    data = ds[varname].sel(time=thistime, method='nearest').values

    logging.debug(f"load_CR20v3_mean_variable: Getting {varname} from {filepath}")

    if return_coords:
        latitude = ds["latitude"].values.astype(float)
        longitude = ds["longitude"].values.astype(float)
        if "isobaricInhPa" in ds.dims:
            level = ds["isobaricInhPa"].values.astype(float) * 100.0  # hPa -> Pa
        else:
            level = None
        ds.close()
        return data, latitude, longitude, level
    else:
        ds.close()
        return data

def load_CR20v3_mean_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore):
    """
    Load CR20v3 (20th Century Reanalysis V3) ensemble mean analysis data.

    Data must be stored as one variable per file per year:
        {RDADIR}/anl/anl_mean_{YYYY}_{VARCODE}_pres.nc  (isobaric)
        {RDADIR}/anl/anl_mean_{YYYY}_{VARCODE}_sfc.nc   (surface)
        {RDADIR}/invariants/surface_height.nc            (orography, time-invariant)

    Parameters:
    -----------
    RDADIR : str
        Root path to the CR20v3 RDA collection (e.g., /glade/campaign/collections/rda/data/d131003).
    data_filename : str
        Not used for CR20v3 (kept for interface consistency). Surface geopotential is
        loaded from the invariants directory instead.
    yearstr, monthstr, daystr, cyclestr : str
        Date/time strings for time selection.
    dycore : str
        Dynamical core identifier.

    Returns:
    --------
    data_vars : dict
        Dictionary of numpy arrays for Betacast pipeline.
    """
    # Update to point to the analyses
    anl_dir = f"{RDADIR}/anl"

    # Dictionary to store the variables
    data_vars = {}

    # 3-D isobaric variables
    # Get coordinates from first file loaded
    data_vars['t'], data_vars['lat'], data_vars['lon'], data_vars['lev'] = load_CR20v3_mean_variable(
        't', f"{anl_dir}/anl_mean_{yearstr}_TMP_pres.nc", yearstr, monthstr, daystr, cyclestr, return_coords=True)
    data_vars['u'] = load_CR20v3_mean_variable(
        'u', f"{anl_dir}/anl_mean_{yearstr}_UGRD_pres.nc", yearstr, monthstr, daystr, cyclestr)
    data_vars['v'] = load_CR20v3_mean_variable(
        'v', f"{anl_dir}/anl_mean_{yearstr}_VGRD_pres.nc", yearstr, monthstr, daystr, cyclestr)

    # Get Q (may be on different set of levels based on NCAR RDA)
    q_file = f"{anl_dir}/anl_mean_{yearstr}_SPFH_pres.nc"
    q_raw, _, _, q_lev = load_CR20v3_mean_variable(
        'q', q_file, yearstr, monthstr, daystr, cyclestr, return_coords=True)

    # Check, interpolate if the above is true
    if q_lev.shape != data_vars['lev'].shape:
        logging.info(f"Interpolating q from {q_lev.shape[0]} to {data_vars['lev'].shape[0]} levels")
        data_vars['q'] = vertremap.int2p_n(q_lev, q_raw, data_vars['lev'], linlog=-2, dim=0)
    else:
        data_vars['q'] = q_raw

    # Create a 3-D pressure field from constant pressure surfaces
    data_vars['pres'] = np.broadcast_to(
        data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    # MPAS-specific: omega (VVEL) and geopotential height
    if dycore == 'mpas':
        w_file = f"{anl_dir}/anl_mean_{yearstr}_VVEL_pres.nc"
        w_raw, _, _, w_lev = load_CR20v3_mean_variable(
            'w', w_file, yearstr, monthstr, daystr, cyclestr, return_coords=True)

        if w_lev.shape != data_vars['lev'].shape:
            logging.info(f"Interpolating w from {w_lev.shape[0]} to {data_vars['lev'].shape[0]} levels")
            data_vars['w'] = vertremap.int2p_n(w_lev, w_raw, data_vars['lev'], linlog=-2, dim=0)
        else:
            data_vars['w'] = w_raw
        data_vars['w_is_omega'] = True

        data_vars['z'] = load_CR20v3_mean_variable(
            'gh', f"{anl_dir}/anl_mean_{yearstr}_HGT_pres.nc", yearstr, monthstr, daystr, cyclestr)
        data_vars['z_is_phi'] = False  # geopotential height in meters, not geopotential

    # No cloud ice/liquid in CR20v3
    data_vars['cldice'] = np.zeros_like(data_vars['t'])
    data_vars['cldliq'] = np.zeros_like(data_vars['t'])

    # Surface pressure
    data_vars['ps'] = load_CR20v3_mean_variable(
        'sp', f"{anl_dir}/anl_mean_{yearstr}_PRES_sfc.nc", yearstr, monthstr, daystr, cyclestr)

    # Surface temperature
    data_vars['ts'] = load_CR20v3_mean_variable(
        't', f"{anl_dir}/anl_mean_{yearstr}_TMP_sfc.nc", yearstr, monthstr, daystr, cyclestr)

    # Surface geopotential from invariants (orography in m -> multiply by g)
    orog_file = f"{RDADIR}/invariants/surface_height.nc"
    ds_orog = xr.open_dataset(orog_file)
    data_vars['phis'] = ds_orog["orog"].values * grav
    ds_orog.close()

    pyfuncs.print_min_max_dict(data_vars)

    # Levels are stored in descending order (1000 hPa -> 1 hPa), flip to ascending (top-to-bottom)
    data_vars = flip_level_dimension(data_vars)

    return data_vars


#### CR20V3 individual ensemble members
# Data from NERSC: /home/projects/incite11/www/20C_Reanalysis_version_3/everymember_anal_netcdf/
# Each file contains one variable at one pressure level for one ensemble member:
#   {VAR}{PLEV_hPa}.{YYYY}_mem{NNN}.nc  (3-D isobaric)
#   {VAR}.{YYYY}_mem{NNN}.nc            (surface)
# See data acquisition scripts for information about acquiring the data

# Pressure levels available for 3-D fields (hPa)
# https://portal.nersc.gov/project/20C_Reanalysis/abbrev_v3.html
CR20V3_MEMBER_PLEVS_HPA = [200, 250, 300, 400, 500, 600, 650, 700, 750, 800, 850, 900, 925, 950, 975, 1000]

def load_CR20v3_member_variable(varname_nc, filepath, yearstr, monthstr, daystr, cyclestr, return_coords=False):
    """
    Load a single variable from a CR20v3 per-member, per-level NetCDF file.

    Parameters
    ----------
    varname_nc : str
        Variable name in the NetCDF file (e.g., 'TMP', 'UGRD', 'PRMSL').
    filepath : str
        Full path to the NetCDF file.
    yearstr, monthstr, daystr, cyclestr : str
        Date/time strings for time selection.
    return_coords : bool, optional (default False)
        If True, also return latitude and longitude arrays.

    Returns
    -------
    If return_coords is True:
        data, latitude, longitude
    Else:
        data (squeezed to remove singleton plev dimension)
    """
    ds = xr.open_dataset(filepath)
    rda_time = ds["time"]
    # Get the closest time in CF-compliant format
    thistime = pyfuncs.find_closest_time(rda_time, yearstr, monthstr, daystr, cyclestr)
    # squeeze removes any singleton dimensions
    data = ds[varname_nc].sel(time=thistime, method='nearest').values.squeeze()

    logging.debug(f"load_CR20v3_member_variable: Getting {varname_nc} from {filepath}")

    if return_coords:
        latitude = ds["lat"].values.astype(float)
        longitude = ds["lon"].values.astype(float)
        ds.close()
        return data, latitude, longitude
    else:
        ds.close()
        return data


def load_CR20v3_member_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore, member_str):
    """
    Load CR20v3 individual ensemble member data on isobaric surfaces.

    Each variable/level is stored in a separate file:
        {anl_dir}/{VAR}{PLEV_hPa}.{YYYY}_mem{NNN}.nc

    Parameters
    ----------
    RDADIR : str
        Root directory containing per-member year subdirectories.
        Files are expected at {RDADIR}/{YYYY}/{VAR}{PLEV}.{YYYY}_mem{NNN}.nc.
        (same format as pulled from NERSC HPSS single-member archives)
    data_filename : str
        Path to the surface geopotential (orography) file (e.g., surface_height.nc).
    yearstr, monthstr, daystr, cyclestr : str
        Date/time strings for time selection.
    dycore : str
        Dynamical core identifier.
    member_str : str
        Three-digit member string, e.g., '001'.

    Returns
    -------
    data_vars : dict
        Dictionary of numpy arrays for Betacast pipeline.
    """

    # Directory where files are stored is YYYY within special override of RDADIR
    anl_dir = f"{RDADIR}/{yearstr}"

    # Empty dicts
    data_vars = {}

    # Variable mapping: Betacast key -> (file prefix, NC variable name)
    var_3d_map = {
        't':  ('TMP',  'TMP'),
        'u':  ('UGRD', 'UGRD'),
        'v':  ('VGRD', 'VGRD'),
        'q':  ('SPFH', 'SPFH'),
    }

    # Determine which pressure levels actually exist on disk
    # A level is only included if ALL 3-D variables (TMP, UGRD, VGRD, SPFH) have files for it
    plevs_hpa_requested = sorted(CR20V3_MEMBER_PLEVS_HPA)
    file_prefixes = [fp for fp, _ in var_3d_map.values()]
    plevs_hpa = []
    missing_report = {}
    for plev_hpa in plevs_hpa_requested:
        missing = [fp for fp in file_prefixes
                   if not os.path.isfile(f"{anl_dir}/{fp}{plev_hpa}.{yearstr}_mem{member_str}.nc")]
        if not missing:
            plevs_hpa.append(plev_hpa)
        else:
            missing_report[plev_hpa] = missing

    # If missing_report is not empty, we have ourselves a problem!
    if missing_report:
        msg_lines = [f"  {plev} hPa: missing {', '.join(vars)}" for plev, vars in missing_report.items()]
        msg = (f"CR20V3 member {member_str}, year {yearstr}: "
               f"{len(missing_report)}/{len(plevs_hpa_requested)} levels incomplete\n"
               + "\n".join(msg_lines) + "\n"
               f"This may be because this pressure level has not been generated for your \n"
               f"CR20V3 target year. You can comment out this error at your own risk, \n"
               f"missing interior levels will be interpolated (with increasing error) \n"
               f"and may give noisy or unstable states.")
        # KILL SWITCH: comment out the raise to skip missing levels
        # Only do this as your own risk -- missing 500, 600, 650 mb levels gave very unbalanced states
        # with lots of gravity wave noise!
        raise FileNotFoundError(msg)    # KILL SWITCH
        for plev, vars in missing_report.items():
            logging.warning(f"CR20V3 member: skipping level {plev} hPa (missing: {', '.join(vars)})")

    # Otherwise, we have the data we need
    logging.info(f"CR20V3 member: loading {len(plevs_hpa)}/{len(plevs_hpa_requested)} pressure levels")
    plevs_pa = np.array(plevs_hpa, dtype=np.float64) * 100.0  # Convert to Pascals
    data_vars['lev'] = plevs_pa

    # Load 3-D isobaric variables level-by-level
    first_var = True
    for betacast_key, (file_prefix, nc_var) in var_3d_map.items():
        # eg: 't', 'TMP', 'TMP'
        slices = []
        for plev_hpa in plevs_hpa:
            fpath = f"{anl_dir}/{file_prefix}{plev_hpa}.{yearstr}_mem{member_str}.nc"
            # If this is the first thing we load, get the coords, too
            if first_var and plev_hpa == plevs_hpa[0]:
                slc, data_vars['lat'], data_vars['lon'] = load_CR20v3_member_variable(
                    nc_var, fpath, yearstr, monthstr, daystr, cyclestr, return_coords=True)
            else:
                slc = load_CR20v3_member_variable(
                    nc_var, fpath, yearstr, monthstr, daystr, cyclestr)
            slices.append(slc)
        # Stack along the level axis
        data_vars[betacast_key] = np.stack(slices, axis=0)
        first_var = False

    # Create a 3-D pressure field from constant pressure surfaces (copy t shape)
    data_vars['pres'] = np.broadcast_to(
        data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

    # MPAS-specific: geopotential height and omega
    if dycore == 'mpas':
        z_slices = []
        for plev_hpa in plevs_hpa:
            fpath = f"{anl_dir}/HGT{plev_hpa}.{yearstr}_mem{member_str}.nc"
            z_slices.append(load_CR20v3_member_variable(
                'HGT', fpath, yearstr, monthstr, daystr, cyclestr))
        data_vars['z'] = np.stack(z_slices, axis=0)
        data_vars['z_is_phi'] = False  # geopotential height in meters
        data_vars['w'] = np.zeros_like(data_vars['t'])
        data_vars['w_is_omega'] = True

    # No cloud ice/liquid in CR20v3
    data_vars['cldice'] = np.zeros_like(data_vars['t'])
    data_vars['cldliq'] = np.zeros_like(data_vars['t'])

    # Surface pressure
    fpath_ps = f"{anl_dir}/PRES.{yearstr}_mem{member_str}.nc"
    data_vars['ps'] = load_CR20v3_member_variable(
        'PRES', fpath_ps, yearstr, monthstr, daystr, cyclestr)

    # Surface temperature from 2-m temperature
    fpath_ts = f"{anl_dir}/TMP2m.{yearstr}_mem{member_str}.nc"
    data_vars['ts'] = load_CR20v3_member_variable(
        'TMP2m', fpath_ts, yearstr, monthstr, daystr, cyclestr)

    # Surface geopotential from data_filename (orography file path)
    ds_orog = xr.open_dataset(data_filename)
    data_vars['phis'] = ds_orog["orog"].values * grav
    ds_orog.close()

    pyfuncs.print_min_max_dict(data_vars)

    # Levels are already in ascending order (top-to-bottom), but call flip just in case
    data_vars = flip_level_dimension(data_vars)

    return data_vars

#### Internal Betacast climatology fallback

def find_climo_fields(climo_files):
    """
    Get the fields in one or more monthly climatology files that load_internal_climo can use.

    climo_files : list of file names.

    If field (e.g., SO2) is in multiple files, the first one the code finds is used (so sort in priority order)

    Returns a dict, where each key is a variable name and the value is a dict with the
    file it is in ('file') and its units/long_name if it has them ('atts')

    E.g., fields['SO2'] = {'file': 'the_e3sm_file.nc', 'atts': atts}
    """

    fields = {}
    for climo_file in climo_files:
        if not os.path.isfile(climo_file):
            logging.error(f"Climo file {climo_file} specified but not found! exiting...")
            sys.exit(1)
        ds = xr.open_dataset(climo_file, decode_times=False)

        # Hybrid levels are terrain following, so we can't treat them like pressure levels
        if any(var in ds.variables for var in ['hyam', 'hybm', 'hyai', 'hybi', 'hya', 'hyb']):
            logging.error(f"{climo_file} is on hybrid levels, but needs to be on pressure levels, exiting...")
            logging.error(f"If you are sure {climo_file} is on pressure levels, delete these leftovers with NCO.")
            sys.exit(1)

        for varname in ds.data_vars:
            if ds[varname].ndim < 3:
                continue   # not a field (bounds, constants, other misc 1D arrays, etc.)
            elif ds[varname].ndim != 4 or ds[varname].shape[0] != 12:
                logging.warning(f"{varname} in {climo_file} is not 12 x nlev x nlat x nlon, skipping")
            elif varname in fields:
                logging.warning(f"{varname} in {climo_file} was already found in {fields[varname]['file']}, skipping")
            elif ds[varname].isnull().any():
                logging.error(f"{varname} in {climo_file} has missing values, exiting...")
                sys.exit(1)
            else:
                # Stack the attributes
                atts = {}
                for att in ('units', 'long_name'):
                    if att in ds[varname].attrs:
                        atts[att] = ds[varname].attrs[att]
                # Add the dict entry
                fields[varname] = {'file': climo_file, 'atts': atts}

        # Close this file
        ds.close()

    return fields

def load_internal_climo(climo_file, varname, target_lat, target_lon, target_lev, monthstr, daystr, cyclestr):
    """
    Field from a reg lat-lon monthly climatology (Betacast internal or passed in).
    Interpolates linearly in time, then using int2p in the vertical, then bilinear in horiz.

    Required climo file format:
      varname(time, level, latitude, longitude) in that order, any names are OK for the dims
      time      : 12 monthly means, Jan -> Dec, taken to be valid mid-month
      level     : pressure levels (mb/hPa or Pa)
      latitude  : 1-D (degN)
      longitude : 1-D (degE), global

    Returns (target_lev, target_lat, target_lon) to match "data_vars" analysis structure
    """

    # Load data following the above prescribed format.
    ds = xr.open_dataset(climo_file, decode_times=False)
    _, levname, latname, lonname = ds[varname].dims
    climo_data = ds[varname].values
    climo_lev = ds[levname].values.astype(np.float64)
    climo_lat = ds[latname].values
    climo_lon = ds[lonname].values
    ds.close()

    # convert hPa -> Pa
    if np.max(climo_lev) < 2000.:
        logging.info(f"Converting mb/hPa to Pa in {climo_file} because lowest plev was found to be: {np.max(climo_lev)}")
        climo_lev = climo_lev * 100.

    # Day of (non-leap) year
    month = int(monthstr)
    day = int(daystr)
    hour = int(cyclestr)
    # Leap year trap
    if month == 2 and day == 29:
        day = 28
    days_before_month = [0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334]
    # What is *our* day of year for the forecast?
    thisdoy = days_before_month[month - 1] + (day - 1) + hour / 24.

    # Find the two mid-month times that bracket this day, wrapping Dec <-> Jan
    climo_day = np.array([15.5, 45., 74.5, 105., 135.5, 166., 196.5, 227.5, 258., 288.5, 319., 349.5])
    nmonths = len(climo_day)
    if thisdoy < climo_day[0]:
        # E.g., Jan 2, before mid-Jan, between last year's Dec and Jan
        m0 = nmonths - 1
        m1 = 0
        day0 = climo_day[m0] - 365.
        day1 = climo_day[m1]
    elif thisdoy >= climo_day[-1]:
        # E.g., Dec 29, after mid-Dec, between Dec and next year's Jan
        m0 = nmonths - 1
        m1 = 0
        day0 = climo_day[m0]
        day1 = climo_day[m1] + 365.
    else:
        # Otherwise we are between two linear months in the time series
        m1 = np.searchsorted(climo_day, thisdoy, side='right')
        m0 = m1 - 1
        day0 = climo_day[m0]
        day1 = climo_day[m1]

    # Linear interpolation in time
    wgt = (thisdoy - day0) / (day1 - day0)
    data = (1. - wgt) * climo_data[m0] + wgt * climo_data[m1]
    logging.info(f"load_internal_climo: {varname} from {climo_file}, day {thisdoy:.2f}, months {m0 + 1} and {m1 + 1}, wgt {wgt:.3f}")

    # Interpolate to the source (e.g., re/analysis) pressure levels
    climo_min_lev = climo_lev.min()
    climo_max_lev = climo_lev.max()
    # np.clip returns a copy of target_lev with any "OOB" values set to the min/max *climo* lev
    # this is done to "copy" the top/bottom levels of climo above/below if the *re/analysis* layers are outside
    # we effectively "trick" the external *re/analysis* plevs to only see the min/max of the climo plevs
    data = vertremap.int2p_n(climo_lev, data, np.clip(target_lev, climo_min_lev, climo_max_lev), linlog=2, dim=0)

    # Bilinear to the re/analysis lat/lon (hold end values if climo doesn't go all the way to the poles)
    # Lon is wrapped to the climo's range so 0->360 and -180->180 grids can be mixed
    climo_min_lat = climo_lat.min()
    climo_max_lat = climo_lat.max()
    climo_min_lon = climo_lon.min()
    climo_max_lon = climo_lon.max()
    data = horizremap.linint2(climo_lon, climo_lat, data, True,
                              (target_lon - climo_min_lon) % 360. + climo_min_lon,
                              np.clip(target_lat, climo_min_lat, climo_max_lat))

    # data is now on the re/analysis grid (e.g., ERA5, CFSR) and re/analysis plevs (e.g., ERA5, CFSR)

    return data


def load_climo_on_model_grid(climo_file, varname, src_grid, wgt_filename, dycore, vert_grid, ps_horiz, z_horiz, monthstr, daystr, cyclestr):
    """
    Field from a monthly climatology on the model grid. Same steps as the state fields:
    source grid -> model horiz grid -> model levels

    src_grid  : dict with lat, lon, lev of the source analysis (e.g., ERA5)
    vert_grid : mpas_data if dycore is mpas, otherwise the hybrid level template (hya, hyb)
    ps_horiz  : surface pressure on the model horiz grid (not used for MPAS)
    z_horiz   : height of the source levels on the model horiz grid (only used for MPAS)
    """

    # Get the climo field interpolated to match whatever the "source" mesh is in Betacast
    field = load_internal_climo(climo_file, varname, src_grid['lat'], src_grid['lon'], src_grid['lev'], monthstr, daystr, cyclestr)
    # Save some extremes for later clipping
    field_min, field_max = np.min(field), np.max(field)

    # field is now on the re/analysis grid (e.g., ERA5, CFSR) and re/analysis plevs (e.g., ERA5, CFSR)

    # Horizontally remap
    field, _, _ = horizremap.remap_with_weights_wrapper(field, wgt_filename)

    # High-order weights (e.g., patch) can overshoot, so don't allow new extremes
    # Note, we are assuming positivity has been enforced in the climo data file (not clipping to zero)
    field = np.clip(field, field_min, field_max)

    if dycore == 'mpas':
        # Interpolate in height. This function takes and returns a dict of variables, ours is just called "climo"
        mpas_in = {}
        mpas_in['z'] = z_horiz
        mpas_in['climo'] = field
        mpas_out = vertremap.interpolate_mpas_columns_wrapper(vert_grid, mpas_in, vert_remap_keys=['climo'])
        field = mpas_out['climo']
    else:
        # Interpolate in pressure
        field = vertremap.pressure_to_hybrid(src_grid['lev'], field, ps_horiz, vert_grid['hya'], vert_grid['hyb'], name=varname)

    # Field now matches the Betacast target and can be written to file

    return field
