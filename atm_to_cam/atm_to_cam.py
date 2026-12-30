# Core modules
import os
import sys
import logging
import shutil
import subprocess

# Third party modules
import numpy as np
import xarray as xr
import netCDF4 as nc

# Betacast modules
module_path = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'py_functions'))
if module_path not in sys.path:
    sys.path.append(module_path)
import pyfuncs
import vertremap
import horizremap
import topoadjust
import packing
import loaddata
import meteo
import py_seedfuncs
from constants import (
    p0, dtime_map, ps_wet_to_dry, w_smooth_iter, grav, cf_base_time,
    damp_upper_winds_mpas, MPAS_W_DAMPING_COEF,
    NC_FLOAT_FILL, DEFAULT_FILL_VALUE, COORD_FILL_VALUE, CORRECT_OR_NOT_FILL_VALUE,
    QMINTHRESH, QMAXTHRESH, CLDMINTHRESH, O3MINTHRESH, O3MAXTHRESH, O3_MMR_TO_VMR,
    NUMCLDMAXTHRESH, NUMICEMAXTHRESH, NUMLIQMAXTHRESH,
    CLIMOFILE_O3, LINOZ_VARS
)

# Set nc fill values
nc.default_fillvals['f4'] = NC_FLOAT_FILL
nc.default_fillvals['f8'] = float(NC_FLOAT_FILL)

# Define regional data sources
regional_datasources = {'HRRR', 'HRRRml', 'HWRF', 'RAP'}

args = pyfuncs.parse_args()

pyfuncs.configure_logging(args.verbose)

def main():

    logger = logging.getLogger(__name__)
    logger.info("Main function started")

    # Is the Betacast path available to us?
    BETACAST, PATHTOHERE = pyfuncs.get_betacast_path()
    TEMPLATESPATH = os.path.join(BETACAST, 'grids/templates/')
    VERTCOORDSPATH = os.path.join(BETACAST, 'grids/vert-coords/')

    args_dict = {
        "Datasource": args.datasource,
        "Number of levels": args.numlevels,
        "Initialization date": args.YYYYMMDDHH,
        "Data filename": args.data_filename,
        "Weight filename": args.wgt_filename,
        "SE Inic output file": args.se_inic,
        "Dycore": args.dycore,
        "RDADIR": args.RDADIR,
        "MPAS as CAM": args.mpas_as_cam,
        "Compress file": args.compress_file,
        "Write floats": args.write_floats,
        "Add cloud vars": args.add_cloud_vars,
        "Add numconc vars": args.add_numconc_vars,
        "Add chemistry:": args.add_chemistry,
        "Add Linoz": args.add_linoz,
        "Add fields from files": args.add_fields_from_files,
        "Adjust config": args.adjust_config,
        "Model topo file": args.model_topo_file,
        "MOD in topo": args.mod_in_topo,
        "MOD remap file": args.mod_remap_file,
        "write_debug_files": args.write_debug_files,
        "write_debug_dir": args.write_debug_dir,
    }

    for key, value in args_dict.items():
        logging.info(f"{key}: {value}")

    # Assume these are parsed from command-line arguments
    dycore = args.dycore
    numlevels = args.numlevels
    model_topo_file = args.model_topo_file
    YYYYMMDDHH = args.YYYYMMDDHH
    data_filename = args.data_filename
    wgt_filename = args.wgt_filename
    mpasfile = args.mpasfile
    datasource = args.datasource
    mod_in_topo = args.mod_in_topo
    mod_remap_file = args.mod_remap_file
    write_floats = args.write_floats
    RDADIR = args.RDADIR
    adjust_config = args.adjust_config
    add_cloud_vars = args.add_cloud_vars
    add_numconc_vars = args.add_numconc_vars
    add_chemistry = args.add_chemistry
    add_linoz = args.add_linoz
    add_fields_from_files = args.add_fields_from_files
    compress_file = args.compress_file
    se_inic = args.se_inic
    mpas_as_cam = args.mpas_as_cam
    write_debug_files = args.write_debug_files
    DEBUGDIR = args.write_debug_dir
    augment_tcs = args.augment_tcs
    vortex_namelist = args.vortex_namelist

    if write_debug_files:
        pyfuncs.create_folder(DEBUGDIR)
        pyfuncs.delete_files(DEBUGDIR, "py_*.nc")

    # Check if we are using MPAS and the model topo file is provided and exists
    if dycore == "mpas" and model_topo_file:
        if os.path.isfile(model_topo_file):
            logging.info(f"Setting mpasfile to {model_topo_file}")
            mpasfile = model_topo_file
        else:
            logging.error(f"MPAS set and model topo file {model_topo_file} not found, exiting...")
            sys.exit(1)

    # Check if mpasfile is set if dycore is "mpas"
    if dycore == "mpas" and mpasfile is None:
        logging.error("No mpasfile passed in but mpas dycore selected.")
        logging.error("MPAS init file is needed to mimic + get zcoord from. Exiting...")
        sys.exit(1)

    # Error check if CAM data is used as input
    if datasource == "CAM":
        if not mod_in_topo:
            logging.error("Using CAM data, but no mod_in_topo passed in, exiting...")
            sys.exit(1)
        if not mod_remap_file:
            logging.error("Using CAM data, but no mod_remap_file passed in, exiting...")
            sys.exit(1)

    if (dycore == 'mpas'):
        load_vert_templates = False
    else:
        load_vert_templates = True
    logging.info(f"load_vert_templates: {load_vert_templates}")

    # Check if scream and toggle some bools needed
    if dycore == "scream" and not add_numconc_vars:
        logging.info(f"Dycore is {dycore} and add_numconc_vars is {add_numconc_vars}. Toggling to true!")
        add_numconc_vars = True
    if dycore == "scream" and not add_chemistry:
        logging.info(f"Dycore is {dycore} and add_chemistry is {add_chemistry}. Toggling to true!")
        add_chemistry = True

    # Number concentrations are only written for SCREAM (nc/ni/nr), other dycores would get fill-only vars
    if add_numconc_vars and dycore != "scream":
        logging.warning(f"Dycore is {dycore} and add_numconc_vars is {add_numconc_vars}, but number concentrations are only supported for SCREAM. Setting to False.")
        add_numconc_vars = False

    # Linoz tracers and E90 for EAMv3+ which is always "se" core
    # In the future, this may need to be edited for SCREAM?
    if add_linoz and dycore != "se":
        logging.warning(f"Dycore is {dycore} and add_linoz is {add_linoz}, but Linoz tracers are only supported for SE. Setting to False.")
        add_linoz = False

    # Turn off non-state vars if using regional, these come from the global background
    if (add_cloud_vars or add_numconc_vars or add_chemistry) and datasource in regional_datasources:
        logging.info(
            f"Regional datasource {datasource}: "
            f"add_cloud_vars={add_cloud_vars}, "
            f"add_numconc_vars={add_numconc_vars}, "
            f"add_chemistry={add_chemistry}."
        )
        logging.info(
            "Regional models do not add non-state vars; "
            "they are inherited from the parent during overlay; "
            "setting to False."
        )
        add_cloud_vars = False
        add_numconc_vars = False
        add_chemistry = False
    if add_linoz and datasource in regional_datasources:
        logging.info(f"Regional datasource {datasource}: ignoring add_linoz, these come from the parent")
        add_linoz = False
    if add_fields_from_files and datasource in regional_datasources:
        logging.info(f"Regional datasource {datasource}: ignoring add_fields_from_files, these come from the parent")
        add_fields_from_files = ''

    # Find any extra fields to add from climo files.
    # These are a last resort, so they are only added at the very end if they aren't already in the output file
    # We are looking now so we can stop here if there is a problem with a file.
    climo_fields = {}
    if add_fields_from_files:
        climo_fields = loaddata.find_climo_fields(add_fields_from_files.split(','))
        logging.info(f"Found {len(climo_fields)} fields in {add_fields_from_files}: {list(climo_fields)}")

    # Toggle whether the output streams will be floats or doubles
    write_type = "float" if write_floats else "double"
    nc_dtype = 'f4' if write_floats else 'f8'
    logging.info(f"Output type set to: {write_type}, nc_dtype: {nc_dtype}")

    # ===== Getting date from YYYYMMDDHH
    yearstr, monthstr, daystr, cyclestr = pyfuncs.split_by_lengths(str(YYYYMMDDHH).zfill(10), dtime_map)

    logging.info(f"Regridding analysis from: {yearstr} {monthstr} {daystr} {cyclestr}Z")

    logging.info("---------------------------------------------------------")
    logging.info(f"Using this file: {data_filename}")
    logging.info(f"Using this remap: {wgt_filename}")

    if load_vert_templates:
        # Load vertical coordinate information into dict of numpy arrays
        # includes: hya, hyb, hyai, hybi, lev, ilev
        vert_template = loaddata.load_cam_levels(TEMPLATESPATH, numlevels)
        pyfuncs.print_min_max_dict(vert_template)

    # IMPORTANT! data_vars should be organized top-to-bottom when loaddata returns
    # (i.e., lowest pressure/highest z at 0 index of lev)
    # I attempt to account for this elsewhere in the code with flips, but make no promises
    if datasource in ('GFS', 'CFSR', 'HWRF', 'HRRR', 'RAP'):   # NCEP pressure level data
        data_vars = loaddata.load_CFSR_data(data_filename, dycore, get_chemistry=add_chemistry,
                                            ignore_clwmr=(datasource == 'RAP'),   # RAP doesn't have cloud vars
                                            rotate_winds=(datasource in regional_datasources)   # If regional, we need to check wind rotation possibility
                                           )
    elif datasource == 'HRRRml':   # HRRR model level data
        data_vars = loaddata.load_HRRRml_data(data_filename, dycore)
    elif datasource == 'SAMPLE':
        data_vars = loaddata.load_SAMPLE_data(data_filename, dycore)
    elif datasource == 'ERA5RDA':
        data_vars = loaddata.load_ERA5RDA_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore, get_chemistry=add_chemistry)
    elif datasource == 'ERA5mlRDA':
        data_vars = loaddata.load_ERA5mlRDA_data(RDADIR, data_filename, VERTCOORDSPATH, yearstr, monthstr, daystr, cyclestr, dycore)
        pyfuncs.log_resource_usage()
    elif datasource == 'CAM':
        data_vars = loaddata.load_cam_data(data_filename, YYYYMMDDHH, mod_in_topo, mod_remap_file, dycore, write_debug_files=write_debug_files, write_debug_dir=DEBUGDIR)
    elif datasource == 'CR20V3':
        data_vars = loaddata.load_CR20v3_mean_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore)
    elif datasource.startswith('CR20V3-'):
        member_str = datasource.split('-')[1]
        logging.info(f"Loading CR20V3 ensemble member {member_str}")
        data_vars = loaddata.load_CR20v3_member_data(RDADIR, data_filename, yearstr, monthstr, daystr, cyclestr, dycore, member_str)
    elif datasource == 'ERA5':
        logging.error("Datasource ERA5 (local ERA5_YYYYMMDDHH.nc file) has no Python loader.")
        logging.error("Use ERA5 from RDA instead (ERA5RDA=1 in the namelist, datasource ERA5RDA), exiting...")
        sys.exit(1)
    elif datasource == 'ERAI':
        logging.error("Datasource ERAI (ERA-Interim) is no longer supported, exiting...")
        sys.exit(1)
    else:
        logging.error(f"Unknown datasource: {datasource}, exiting...")
        sys.exit(1)

    # If we need any variables but the source doesn't have it, fall back to Betacast climatology files here
    # Future vars can be added as long as they are 12 x nlev x nlat x nlon netcdf files
    if add_chemistry and 'o3' not in data_vars:
        logging.info(f"No O3 in {datasource} data, using internal Betacast O3 climatology")
        # Read O3CLIMO file from defaults
        O3CLIMOFILE = os.path.join(BETACAST, CLIMOFILE_O3)
        data_vars['o3'] = loaddata.load_internal_climo(O3CLIMOFILE, 'O3', data_vars['lat'], data_vars['lon'], data_vars['lev'], monthstr, daystr, cyclestr)

    logging.info("Input Data Level information")
    logging.info(f"Number: {len(data_vars['lev'])}")
    logging.info(f"Max: {np.max(data_vars['lev'])}")
    logging.info(f"Min: {np.min(data_vars['lev'])}")
    logging.info(f"Input Coords: nlat: {len(data_vars['lat'])}, nlon: {len(data_vars['lon'])}")

    if add_numconc_vars:
        if add_cloud_vars:
            # Since we have the cloud vars, we can estimate cld and ice num conc using
            # some empirical relationships
            logging.info(f"Estimating number concentrations for microphysics")
            data_vars['numcld'] = (
                4.310e+09
                * data_vars['cldliq']**0.436
                * (data_vars['pres']/1e5)**7.531
                * np.exp(3.084*(data_vars['t']-273.15)/100)
            )
            data_vars['numice'] = (
                7.423e+05
                * data_vars['cldice']**0.340
                * (data_vars['pres']/1e5)**-1.414
                * np.exp(-0.925*(data_vars['t']-273.15)/100)
            )

    if dycore == "mpas":
        # Create a 3-D pressure field from constant pressure surfaces
        # NOTE, 9/22/25 pres is now a required 3D variable in all source data
        #data_vars['pres'] = np.broadcast_to(data_vars['lev'][:, np.newaxis, np.newaxis], data_vars['t'].shape)

        # If z is reported in geopotential, convert to geometric height
        if data_vars['z_is_phi']:
            data_vars['z'] = data_vars['z'] / grav

        # Calculate pressure interfaces as midpoints between levels
        # NOTE: pint does NOT include any surface pressure, so it's the interface between bottom, 2nd-from-bottom plev
        interfaces = (data_vars['lev'][:-1] + data_vars['lev'][1:]) / 2
        interfaces = np.insert(interfaces, 0, data_vars['lev'][0] / 2)  # Add top interface (half of first level)
        data_vars['pint'] = np.broadcast_to(interfaces[:, np.newaxis, np.newaxis],data_vars['pres'].shape)

    # Print diagnostics
    pyfuncs.log_resource_usage("After data loading and setup")
    pyfuncs.print_min_max_dict(data_vars)

    # ====================================================================================
    # TC augmentation
    # ====================================================================================

    # How logic works...
    # If augment_tcs is true, use internal TCvitals file to take existing vortex and deepen (or weaken)
    # if vortex_namelist is provided and is valid, read a vortex_namelist file and do seeding/unseeding from scratch
    # augment_tcs takes priority

    if augment_tcs or (vortex_namelist and os.path.isfile(vortex_namelist)):
        logging.info(f"Starting TC operation...")

        if augment_tcs and (vortex_namelist and os.path.isfile(vortex_namelist)):
            logging.info(f"WARNING: Both TC augmentation and vortex_namelist are TRUE")
            logging.info(f"WARNING: TC augmentation prioritized, remove augment_tcs if this isn't what you want")

        if augment_tcs:
            # From the TC vitals file, figure out what we need
            tcs_at_this_time = py_seedfuncs.parse_tcvitals(
                os.path.join(BETACAST, 'postprocess/cyclone-tracking/fin-tcvitals/combined/ALL_combined_tcvitals.dat.gz'),
                YYYYMMDDHH
                )
            num_tcs = len(tcs_at_this_time['lats'])
            logging.info(f"augment_tcs: {augment_tcs}; dealing with {num_tcs} TCs.")
        elif vortex_namelist and os.path.isfile(vortex_namelist):
            # Parse "old school" namelist into one or more TC blocks separated by '---' lines
            # See example files and docs
            vortex_blocks = py_seedfuncs.read_vortex_namelist_blocks(vortex_namelist)
            num_tcs = len(vortex_blocks)
            logging.info(f"We have a valid vortex_namelist: {vortex_namelist}; dealing with {num_tcs} TCs.")
        else:
            logging.info("Cannot seed/unseed without {augment_tcs} or {vortex_namelist}")
            num_tcs = 0

        # Check if we found any valid storms
        if num_tcs > 0:
            # Loop over each storm
            for storm_idx in range(num_tcs):
                if augment_tcs:
                    storm_name = tcs_at_this_time['storm_names'][storm_idx]
                    storm_lat = tcs_at_this_time['lats'][storm_idx]
                    storm_lon = tcs_at_this_time['lons'][storm_idx]
                    storm_pressure = tcs_at_this_time['pressures'][storm_idx]
                    storm_rmw = tcs_at_this_time['rmw'][storm_idx]

                    logging.info(f"Processing storm {storm_idx + 1}/{len(tcs_at_this_time['lats'])}: {storm_name}")
                    logging.info(f"  Location: {storm_lat}, {storm_lon}")
                    logging.info(f"  Pressure: {storm_pressure} mb, RMW: {storm_rmw} km")

                    # Skip storms with missing critical data
                    if storm_pressure == -999 or storm_rmw == -999:
                        logging.warning(f"Skipping {storm_name} due to missing pressure or RMW data")
                        continue

                    # Update input_dict with storm-specific values
                    input_dict = {
                        'deltaMax': 0.25,
                        'target_rmw': float(storm_rmw)*1000.,        # Use RMW from TCVitals
                        'minp': float(storm_pressure),         # Use pressure from TCVitals
                        'psminlat': float(storm_lat),          # Use latitude from TCVitals
                        'psminlon': float(storm_lon)           # Use longitude from TCVitals
                    }
                else:
                    # Use the pre-parsed settings block for this storm
                    storm_name = f"Synth_{storm_idx + 1}"
                    input_dict = vortex_blocks[storm_idx]
                    logging.info(f"Processing storm {storm_idx + 1}/{num_tcs} from {vortex_namelist}")

                # Get TC seeding parameters for this storm
                tc_seed_params = py_seedfuncs.read_tcseed_settings(input_dict)
                logging.info(f"Initial parameters for {storm_name}: {tc_seed_params}")

                if tc_seed_params['invert_vortex'] or augment_tcs:
                    # Find/optimize parameters if needed
                    logging.info(f"Optimizing missing TC parameters for {storm_name}...")
                    tc_seed_params = py_seedfuncs.find_fill_parameters(
                        data_vars['ps'],
                        data_vars['t'],
                        data_vars['lat'],
                        data_vars['lon'],
                        data_vars['lev'],
                        tc_seed_params
                    )
                    logging.info(f"Updated parameters for {storm_name}: {tc_seed_params}")

                # Apply TC seeding/unseeding for this storm
                logging.info(f"Applying TC seeding/unseeding for {storm_name}...")
                if dycore == "mpas":
                    data_vars = py_seedfuncs.apply_tc_seeding(
                        data_vars,
                        tc_seed_params,
                        update_z=True,
                        add_deltas_to_data=write_debug_files
                    )
                else:
                    data_vars = py_seedfuncs.apply_tc_seeding(
                        data_vars,
                        tc_seed_params,
                        update_z=False,
                        add_deltas_to_data=write_debug_files
                    )

                logging.info(f"Completed processing for {storm_name}")

            logging.info(f"Finished processing all {num_tcs} storms")

            # *_vx deltas only exist if at least one storm actually modified the data
            if write_debug_files and 'ps_vx' not in data_vars:
                logging.info("No storms modified the data, skipping py_era5_after_tcseed.nc debug file")
            elif write_debug_files:
                pyfuncs.print_debug_file(
                    DEBUGDIR + "/py_era5_after_tcseed.nc",
                    ps_cam=(["lat", "lon"], data_vars['ps']),
                    ps_vx_cam=(["lat", "lon"], data_vars['ps_vx']),
                    t_cam=(["lev_p", "lat", "lon"], data_vars['t']),
                    t_vx_cam=(["lev_p", "lat", "lon"], data_vars['t_vx']),
                    u_cam=(["lev_p", "lat", "lon"], data_vars['u']),
                    u_vx_cam=(["lev_p", "lat", "lon"], data_vars['u_vx']),
                    v_cam=(["lev_p", "lat", "lon"], data_vars['v']),
                    v_vx_cam=(["lev_p", "lat", "lon"], data_vars['v_vx']),
                    q_cam=(["lev_p", "lat", "lon"], data_vars['q']),
                    q_vx_cam=(["lev_p", "lat", "lon"], data_vars['q_vx']),
                    lat=(["lat"], data_vars['lat']),
                    lon=(["lon"], data_vars['lon']),
                    **({
                        'z_cam': (["lev_p", "lat", "lon"], data_vars['z']),
                        'z_vx_cam': (["lev_p", "lat", "lon"], data_vars['z_vx'])
                    } if dycore == 'mpas' else {})
                )
                del data_vars['ps_vx']
                del data_vars['t_vx']
                del data_vars['u_vx']
                del data_vars['v_vx']
                del data_vars['q_vx']
                if dycore == 'mpas':
                    del data_vars['z_vx']

            pyfuncs.log_resource_usage("After TC augmentation")

        else:
            logging.info("No valid storms found in TCVitals data - skipping TC augmentation")
            logging.info("Proceeding without TC modifications")

    else:
        logging.info("No TC modification requested")


    if write_debug_files:
        # Analysis grid is always structured lat/lon, so use "fv" for dimension inference
        varlist = ['ps', 't', 'u', 'v', 'q', 'cldliq', 'cldice', 'phis']
        if datasource not in ('HRRRml', 'HRRR', 'HWRF', 'RAP'):
            varlist.extend(['lat', 'lon'])
        pyfuncs.print_debug_file_wrapper(
            DEBUGDIR + "/py_era5_before_interp.nc",
            data_vars, "fv",
            varlist=varlist,
            level_dim="lev_p",
            level_coord=data_vars.get('lev')
        )

    # ====================================================================================
    # Load additional MPAS data and derive MPAS-specific variables
    # ====================================================================================

    if dycore == 'mpas':
        # Load the MPAS init file and get the zgrid
        logging.info(f"getting grid from {mpasfile}")
        mpas_file = xr.open_dataset(mpasfile)
        mpas_data = {}
        mpas_data['z'] = mpas_file['zgrid'].values
        mpas_data['zz'] = mpas_file['zz'].values
        mpas_data['ncell'], mpas_data['nlevi'] = mpas_data['z'].shape
        mpas_data['nlev'] = mpas_data['nlevi'] - 1

        logging.info(f"MPAS GRID: nlev: {mpas_data['nlev']}    nlevi: {mpas_data['nlevi']}     ncell: {mpas_data['ncell']}")
        pyfuncs.print_min_max_dict(mpas_data)

        # These things we want to do as close to interpolation as possible
        # Calculate potential temperature using full pressure and actual T
        data_vars['theta'] = meteo.pot_temp(data_vars['pres'], data_vars['t'])

        # Calculate dry air density from pressure, moisture, and temperature
        data_vars['rho'] = meteo.calculate_rho_dry(data_vars['pres'], data_vars['q'], data_vars['t'])

        # If w is omega (Pa/s), convert to vertical velocity in m/s
        if data_vars['w_is_omega']:
            data_vars['w'] = meteo.omega_to_w(data_vars['w'], data_vars['pres'], data_vars['t'])

        # Smooth w if needed
        if w_smooth_iter > 0:
            #data_vars['w'] = pyfuncs.smooth_with_gaussian(data_vars['w'], w_smooth_iter)
            data_vars['w'] = pyfuncs.smooth_with_smth9(data_vars['w'], w_smooth_iter)

    # ====================================================================================
    # Cleanup
    # ====================================================================================

    # pres was mainly needed for MPAS
    # We may need to keep in the future to do hybrid to hybrid interpolation
    del data_vars['pres']

    # ====================================================================================
    # Horizontal remap
    # ====================================================================================

    # Hold onto the source grid in case we need it for later
    src_grid = {}
    src_grid['lat'] = data_vars['lat']
    src_grid['lon'] = data_vars['lon']
    src_grid['lev'] = data_vars['lev']

    data_horiz = horizremap.remap_all(data_vars, wgt_filename, dycore=dycore)
    del data_vars

    pyfuncs.log_resource_usage("After horizontal remapping")
    pyfuncs.print_min_max_dict(data_horiz)

    if write_debug_files:
        pyfuncs.print_debug_file_wrapper(
            DEBUGDIR + "/py_era5_after_horizremap.nc",
            data_horiz, dycore,
            varlist=['lat', 'lon', 'ps', 't', 'u', 'v', 'q', 'cldliq', 'cldice'],
            level_dim="lev_p",
            level_coord=data_horiz['lev']
        )

    # ====================================================================================
    # Topographic adjustment
    # ====================================================================================

    grid_dims = data_horiz['ps'].shape
    if dycore == "se" or dycore == "scream" or dycore == "mpas":
        nncol = grid_dims
    elif dycore == "fv":
        nfvlat, nfvlon = grid_dims

    # Unpack any dycores to ncol
    if dycore == "fv":
        data_horiz = packing.unpack_fv(data_horiz)

    # Do topographic adjustment
    if dycore == "se" or dycore == "scream" or dycore == "fv":
        data_horiz['correct_or_not'] = topoadjust.topo_adjustment(data_horiz, dycore, model_topo_file, adjust_config)

    pyfuncs.log_resource_usage("After topo adjustment")

    # Repack FV
    if dycore == "fv":
        data_horiz = packing.repack_fv(data_horiz, grid_dims)

    if write_debug_files:
        pyfuncs.print_debug_file_wrapper(
            DEBUGDIR + "/py_era5_after_topoadjust.nc",
            data_horiz, dycore,
            varlist=['lat', 'lon', 'ps', 'correct_or_not', 'phis_SE', 'phis', 't', 'u', 'v', 'q', 'cldliq', 'cldice'],
            level_dim="lev_p",
            level_coord=data_horiz['lev']
        )

    # ====================================================================================
    # vertical interpolation
    # ====================================================================================

    # Hold onto ps and z on the model horiz grid
    # NOTE: ps needs to be a full-on copy since it may be converted to dry in place later on
    # Maybe we should consider making data_vint['psdry'] a thing...
    ps_horiz = np.copy(data_horiz['ps'])
    # z is only needed for MPAS -- z_horiz is the height from the re/analysis on the target mesh.
    z_horiz = None
    if dycore == "mpas":
        z_horiz = data_horiz['z']

    # Do vertical interpolation here for pressure, sigma, and hybrid targets
    if dycore == 'fv' or dycore == 'se' or dycore == 'scream':
        data_vint = vertremap.pres2hyb_all(data_horiz, data_horiz['ps'], vert_template['hya'], vert_template['hyb'])
        # Replace any existing lev coordinate with interpolated lev
        data_vint['lev'] = vert_template['lev']
    elif dycore == 'mpas':
        data_vint = vertremap.interpolate_mpas_columns_wrapper(
            mpas_data, data_horiz
        )
        data_vint['lev'] = None   # Set to none for diagnostics
        del data_vint['z']        # We are done with z, cleanup
        del data_vint['pint']     # We are done with pint, cleanup

    del data_horiz

    pyfuncs.log_resource_usage("After vertical remap")
    pyfuncs.print_min_max_dict(data_vint)

    if write_debug_files:
        pyfuncs.print_debug_file_wrapper(
            DEBUGDIR + "/py_era5_after_vint.nc",
            data_vint, dycore,
            varlist=['lat', 'lon', 'ps', 't', 'u', 'v', 'q', 'cldliq', 'cldice'],
            level_dim="lev",
            level_coord=data_vint['lev']
        )

    # ====================================================================================
    # Wet-to-dry PS conversion
    # ====================================================================================

    # This needs to be done *after* vertical remap since PS is used for hybrid interp
    # Currently this code does *not* support dycores not a hybrid vertical grid
    # The fix is to calc TPW on any arbitrary vert grid... probably easy enough if needed

    if ps_wet_to_dry and dycore != "mpas": # <--- see above

        # Unpack any dycores to ncol
        if dycore == "fv":
            data_vint = packing.unpack_fv(data_vint)

        # Save copy of before PS array for diagnostics if requested
        if write_debug_files:
            ps_before = np.copy(data_vint['ps'])

        data_vint['ps'], data_vint['pw'] = meteo.ps_wet_to_dry_conversion(
            data_vint['ps'],
            data_vint['q'],
            vert_template['hyai'],
            vert_template['hybi'],
            p0,
            verbose=True
        )

        if write_debug_files:
            pyfuncs.print_debug_file(
                DEBUGDIR + "/py_after_tpw.nc",
                ps_before=(["ncol"], ps_before),
                ps_after=(["ncol"], data_vint['ps']),
                pw=(["ncol"], data_vint['pw']),
                lat=(["ncol"], data_vint['lat']),
                lon=(["ncol"], data_vint['lon'])
            )  # Note, this can just be ncol format because FV is currently unpacked
            del ps_before

        # Repack FV
        if dycore == "fv":
            data_vint = packing.repack_fv(data_vint, grid_dims)

        pyfuncs.log_resource_usage("After ps wet to dry adjustment")

    # ====================================================================================
    # Finish MPAS
    # ====================================================================================

    if dycore == 'mpas':

        # Calculate MPAS base state fields (rho_base + theta_base)
        data_vint = vertremap.calculate_mpas_base_state(data_vint, mpas_data)

        # Set it so flow doesn't go through the lower boundary condition
        data_vint['w'] = meteo.noflux_boundary_condition(data_vint['w'], mpas_data['nlev'])

        # Damp the top few layers of MPAS winds
        if damp_upper_winds_mpas:
            data_vint['u'], data_vint['v'] = meteo.damp_upper_level_winds(data_vint['u'], data_vint['v'], mpas_data['nlev'])

        if not mpas_as_cam:
            # put u + v on cell edges...
            logging.info("Projecting u + v to velocity normal to edge...")
            data_vint['uNorm'] = horizremap.uv_cell_to_edge(data_vint['u'], data_vint['v'], mpas_data['nlev'], mpas_file['lonEdge'].values, mpas_file['latEdge'].values,
                                        mpas_file['lonCell'].values, mpas_file['latCell'].values, mpas_file['edgeNormalVectors'].values, mpas_file['cellsOnEdge'].values)

            logging.info("... done projecting u + v to velocity normal to edge!")

            # Clip relevant variables
            data_vint['q'] = pyfuncs.clip_and_count(data_vint['q'], min_thresh=QMINTHRESH, max_thresh=QMAXTHRESH, var_name="Q")
            if add_cloud_vars:
                data_vint['cldliq'] = pyfuncs.clip_and_count(data_vint['cldliq'], min_thresh=CLDMINTHRESH, var_name="CLDLIQ")
                data_vint['cldice'] = pyfuncs.clip_and_count(data_vint['cldice'], min_thresh=CLDMINTHRESH, var_name="CLDICE")
            if add_chemistry:
                data_vint['o3'] = pyfuncs.clip_and_count(data_vint['o3'], min_thresh=O3MINTHRESH, max_thresh=O3MAXTHRESH, var_name="O3")
            # CAM4/CAM5 physics also start from ICCWAT and LCWAT, which are on the CAM (physics) grid (moist, top to bottom)
            # As long as we are MPAS only (phys = dyn) we can just cheat and add these. This is a hack!
            if add_cloud_vars:
                data_vint['iccwat'] = data_vint['cldice'][::-1, :]
                data_vint['lcwat'] = (data_vint['cldliq'] + data_vint['cldice'])[::-1, :]

            # MPAS (dycore) tracers are per kg of *dry* air, so convert from specific humidity
            if add_cloud_vars:
                data_vint['cldliq'] = data_vint['cldliq'] / (1.0 - data_vint['q'])
                data_vint['cldice'] = data_vint['cldice'] / (1.0 - data_vint['q'])
            # Make sure q is adjusted last
            data_vint['q'] = data_vint['q'] / (1.0 - data_vint['q'])

            # If not MPAS as CAM, we can just end here.
            logging.info(f"Writing MPAS file: {se_inic}...")

            # Get dimensions from the xarray dataset
            dims = mpas_file.sizes

            # Close the xr file now that we have everything we need
            logging.info(f"Closing the xr file")
            mpas_file.close()

            # Open src + target MPAS files simultaneously using NetCDF4
            with nc.Dataset(mpasfile, mode='r') as src_file, nc.Dataset(se_inic, mode='w', format='NETCDF4') as new_file:

                # Define a list of variables to modify later
                # IOW skip_vars are "Betacast-derived" MPAS fields, add here if we edit them
                skip_vars = ['u', 'qv', 'rho', 'theta', 'w', 'rho_base', 'theta_base']
                if add_cloud_vars:
                    skip_vars += ['CLDLIQ', 'CLDICE', 'ICCWAT', 'LCWAT']
                if add_chemistry:
                    skip_vars += ['O3']

                # Copy global file attributes from src -> target
                for attr_name in src_file.ncattrs():
                    logging.debug(f"... copying global attr {attr_name}")
                    new_file.setncattr(attr_name, src_file.getncattr(attr_name))

                # Provenance: record the command + code version that generated this file,
                # appending to any history already carried over from the source MPAS file
                src_history = src_file.getncattr('history') if 'history' in src_file.ncattrs() else None
                prov_atts = pyfuncs.get_provenance_atts(betacast_path=BETACAST, existing_history=src_history)
                prov_atts.update({
                    "betacast_source_file": data_filename,
                    "betacast_wgt_file": wgt_filename,
                    "betacast_init_date": YYYYMMDDHH,
                    "betacast_datasource": datasource,
                    "betacast_mpas_template": mpasfile,
                })
                for attr_name, attr_value in prov_atts.items():
                    new_file.setncattr(attr_name, attr_value)

                # Create dimensions - all with fixed size (no unlimited for init conditions)
                for dim_name, dim in src_file.dimensions.items():
                    dim_size = len(dim)
                    logging.debug(f"... creating dim {dim_name}")
                    new_file.createDimension(dim_name, dim_size)

                # ICCWAT/LCWAT hack needs unstruct CAM dimension names (ncol and lev)
                if add_cloud_vars:
                    if 'ncol' not in new_file.dimensions:
                        new_file.createDimension('ncol', dims['nCells'])
                    if 'lev' not in new_file.dimensions:
                        new_file.createDimension('lev', dims['nVertLevels'])

                # Create and copy variables
                total_mpas_vars = len(src_file.variables)
                logging.info(f"Total variables to process: {total_mpas_vars}")

                # First create all the variables (metadata only)
                for var_name, var in src_file.variables.items():
                    logging.info(f"Creating variable {var_name}")

                    # Special handling for Time variable
                    if var_name == 'Time':
                        var_type = 'f8'  # Use double for Time
                    # Handle string variables correctly
                    elif hasattr(var, 'dtype') and (var.dtype.kind == 'S' or var.dtype.kind == 'U'):
                        if var.dimensions and 'StrLen' in var.dimensions:
                            var_type = 'S1'  # Char type
                        else:
                            var_type = str  # String type
                    else:
                        var_type = var.dtype

                    # Create the variable with contiguous storage (no chunking, which slows down PIO)
                    new_var = new_file.createVariable(
                        var_name,
                        var_type,
                        var.dimensions,
                        fill_value=getattr(var, '_FillValue', None),
                        contiguous=True
                    )

                    # Copy variable attributes except storage-related ones
                    for attr_name in var.ncattrs():
                        if attr_name not in ['_FillValue', '_Storage', '_ChunkSizes']:
                            try:
                                setattr(new_var, attr_name, var.getncattr(attr_name))
                            except Exception as e:
                                logging.warning(f"Error setting attribute {attr_name} for {var_name}: {e}")

                # Check and see if MPAS state fields are available, if not create them from scratch
                logging.info("Creating any missing variables not in source file")
                additional_vars = {
                    'u': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nEdges', 'nVertLevels'),
                        'units': 'm s^{-1}',
                        'long_name': 'Horizontal normal velocity at edges'
                    },
                    'w': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevelsP1'),
                        'units': 'm s^{-1}',
                        'long_name': 'Vertical velocity at vertical cell faces'
                    },
                    'qv': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Water vapor mixing ratio'
                    },
                    'rho': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg m^{-3}',
                        'long_name': 'Dry air density'
                    },
                    'theta': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'K',
                        'long_name': 'Potential temperature'
                    },
                    'rho_base': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg m^{-3}',
                        'long_name': 'Base state dry air density'
                    },
                    'theta_base': {
                        'type': 'f8',
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'K',
                        'long_name': 'Base state potential temperature'
                    }
                }
                # CAM-MPAS looks for the CAM names here (not qc and qi)
                # Match float/double of qv in the template (otherwise double (f8))
                tracer_type = src_file.variables['qv'].dtype if 'qv' in src_file.variables else 'f8'
                # Append aux vars to additional_vars
                if add_cloud_vars:
                    additional_vars['CLDLIQ'] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Cloud liquid water mixing ratio'
                    }
                    additional_vars['CLDICE'] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Cloud ice mixing ratio'
                    }
                    # Hacked ICCWAT/LCWAT needs flipped ordering, CAM dims
                    additional_vars['ICCWAT'] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'lev', 'ncol'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Cloud ice for CAM macrophysics (moist, top to bottom)'
                    }
                    additional_vars['LCWAT'] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'lev', 'ncol'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Cloud liquid plus ice for CAM macrophysics (moist, top to bottom)'
                    }
                if add_chemistry:
                    additional_vars['O3'] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': 'kg kg^{-1}',
                        'long_name': 'Ozone mixing ratio'
                    }
                # Fields from climo files "stacked" into the additional_vars dict + climo_vars_to_write list
                # Only add them if they are not in the MPAS default "source" file or what we've done above
                climo_vars_to_write = []
                for varname in climo_fields:
                    if varname in src_file.variables or varname in additional_vars:
                        logging.warning(f"{varname} is already in the output file... NOT using {climo_fields[varname]['file']}")
                        continue
                    additional_vars[varname] = {
                        'type': tracer_type,
                        'dimensions': ('Time', 'nCells', 'nVertLevels'),
                        'units': climo_fields[varname]['atts'].get('units', ''),
                        'long_name': climo_fields[varname]['atts'].get('long_name', varname)
                    }
                    climo_vars_to_write.append(varname)

                for var_name, var_info in additional_vars.items():
                    if var_name not in new_file.variables:
                        logging.info(f"Creating missing MPAS state variable: {var_name}")
                        new_var = new_file.createVariable(
                            var_name,
                            var_info['type'],
                            var_info['dimensions'],
                            fill_value=None,
                            contiguous=True
                        )
                        new_var.units = var_info['units']
                        new_var.long_name = var_info['long_name']
                    else:
                        logging.info(f"MPAS state variable {var_name} already exists from src")

                # Now copy data, one variable at a time
                for idx, var_name in enumerate(src_file.variables, 1):
                    if var_name in skip_vars:
                        logging.info(f"Skipping data copy for {var_name} ({idx}/{total_mpas_vars}) - will set manually later")
                        continue

                    src_var = src_file.variables[var_name]
                    dst_var = new_file.variables[var_name]

                    logging.info(f"Copying data for {var_name} ({idx}/{total_mpas_vars})")

                    # Handle string variables specially
                    if hasattr(src_var, 'dtype') and (src_var.dtype.kind == 'S' or src_var.dtype.kind == 'U'):
                        if len(src_var.dimensions) == 1 and isinstance(dst_var.dtype, str):
                            # This is a single string
                            dst_var[0] = str(src_var[0])
                        elif 'StrLen' in src_var.dimensions:
                            # This is a char array
                            dst_var[:] = src_var[:]
                        else:
                            # Handle 1D array of strings
                            for i in range(len(src_var)):
                                dst_var[i] = str(src_var[i])
                    else:
                        # Handle large variables in chunks to reduce memory usage
                        if src_var.size > 10_000_000 and len(src_var.shape) > 1:
                            shape = src_var.shape
                            chunk_size = max(1, min(100, shape[0] // 10))

                            for i in range(0, shape[0], chunk_size):
                                end = min(i + chunk_size, shape[0])
                                logging.debug(f"... chunk {i}:{end}")
                                dst_var[i:end] = src_var[i:end]
                        else:
                            # Small enough variable to copy directly
                            dst_var[:] = src_var[:]

                    logging.info(f"Finished copying {var_name}")

                # Write out Betacast modified vars last, these are the "skip_vars"
                # Transpose to ncells, lev (hence the .T)
                logging.info(f"Writing new MPAS fields to target netcdf file")
                new_file.variables['u'][0, :, :] = data_vint['uNorm'].T
                new_file.variables['qv'][0, :, :] = data_vint['q'].T
                new_file.variables['rho'][0, :, :] = data_vint['rho'].T
                new_file.variables['theta'][0, :, :] = data_vint['theta'].T
                new_file.variables['w'][0, :, :] = MPAS_W_DAMPING_COEF * data_vint['w'].T
                new_file.variables['rho_base'][0, :, :] = data_vint['rho_base'].T
                new_file.variables['theta_base'][0, :, :] = data_vint['theta_base'].T
                # Special cases (i.e., not added to all files)
                if add_cloud_vars:
                    new_file.variables['CLDLIQ'][0, :, :] = data_vint['cldliq'].T
                    new_file.variables['CLDICE'][0, :, :] = data_vint['cldice'].T
                    new_file.variables['ICCWAT'][0, :, :] = data_vint['iccwat'] # No transpose!
                    new_file.variables['LCWAT'][0, :, :] = data_vint['lcwat']   # No transpose!
                if add_chemistry:
                    new_file.variables['O3'][0, :, :] = data_vint['o3'].T
                for varname in climo_vars_to_write:
                    logging.info(f"Adding {varname} from {climo_fields[varname]['file']}")
                    field = loaddata.load_climo_on_model_grid(climo_fields[varname]['file'], varname, src_grid, wgt_filename, dycore, mpas_data, ps_horiz, z_horiz, monthstr, daystr, cyclestr)
                    new_file.variables[varname][0, :, :] = field.T

            logging.info(f"Done generating MPAS initial condition file: {se_inic}, exiting...")

            sys.exit(0)

    # ====================================================================================
    # Interpolate FV data to staggered lat/lon
    # ====================================================================================

    if dycore == "fv":
        logging.info("FV: need to interpolate u/v to slat/slon")

        # Initialize FV grid
        data_vint['fvlat'], data_vint['fvlon'], data_vint['fvslat'], data_vint['fvslon'] = packing.initialize_fv_grid(nfvlat, nfvlon)

        # Interpolate u and v to slat/slon
        data_vint['us'], data_vint['vs'] = packing.interpolate_uv_to_slat_slon(
            data_vint, numlevels, data_vint['fvlat'], data_vint['fvlon'],
            data_vint['fvslat'], data_vint['fvslon']
        )

    # ====================================================================================
    # Add variables, clip
    # ====================================================================================

    # Adding any zeros (doing so here means no redundant interpolation of null fields)
    # Add num concentrations as zeros if they don't exist
    if add_numconc_vars:
        if 'numcld' not in data_vint:
            data_vint['numcld'] = np.zeros_like(data_vint['q'])
        if 'numice' not in data_vint:
            data_vint['numice'] = np.zeros_like(data_vint['q'])
        if 'numliq' not in data_vint:
            data_vint['numliq'] = np.zeros_like(data_vint['q'])

    # Clip q, cloud vars, num concentrations, and chem
    data_vint['q'] = pyfuncs.clip_and_count(data_vint['q'], min_thresh=QMINTHRESH, max_thresh=QMAXTHRESH, var_name="Q")
    if add_cloud_vars:
        data_vint['cldliq'] = pyfuncs.clip_and_count(data_vint['cldliq'], min_thresh=CLDMINTHRESH, var_name="CLDLIQ")
        data_vint['cldice'] = pyfuncs.clip_and_count(data_vint['cldice'], min_thresh=CLDMINTHRESH, var_name="CLDICE")
    if add_numconc_vars:
        data_vint['numcld'] = pyfuncs.clip_and_count(data_vint['numcld'], min_thresh=0, max_thresh=NUMCLDMAXTHRESH, round_to_int=True, var_name="NUMCLD")
        data_vint['numice'] = pyfuncs.clip_and_count(data_vint['numice'], min_thresh=0, max_thresh=NUMICEMAXTHRESH, round_to_int=True, var_name="NUMICE")
        data_vint['numliq'] = pyfuncs.clip_and_count(data_vint['numliq'], min_thresh=0, max_thresh=NUMLIQMAXTHRESH, round_to_int=True, var_name="NUMLIQ")
    if add_chemistry:
        data_vint['o3'] = pyfuncs.clip_and_count(data_vint['o3'], min_thresh=O3MINTHRESH, max_thresh=O3MAXTHRESH, var_name="O3")

    add_pmid = False
    if add_pmid:
        data_vint['pmid'] = meteo.compute_pmid(data_vint['t'],data_vint['rho'])
        pyfuncs.print_min_max_dict(data_vint)

    if datasource == "HWRF":
        logging.info(f"{datasource} replacing nan with _FillValue {NC_FLOAT_FILL} since regional")
        data_vint = pyfuncs.replace_nans_with_fill_value(data_vint, ['ps', 'u', 'v', 't', 'q', 'cldliq', 'cldice'], NC_FLOAT_FILL)

    pyfuncs.log_resource_usage("After clipping, counting, and zeros")

    # ====================================================================================
    # Output
    # ====================================================================================

    logging.info(f"Begin writing output file: {se_inic}")

    def replace_nans_with_fill(data, fill_value=DEFAULT_FILL_VALUE):
        return np.where(np.isnan(data), fill_value, data)

    # NetCDF and compression settings
    if compress_file:
        netcdf_format = "NETCDF4_CLASSIC"
        compression_opts = {'zlib': True, 'complevel': 1}
    else:
        var_max_size = pyfuncs.print_and_return_varsize(data_vint["ps"], data_vint["u"], data_vint["v"], data_vint["t"], data_vint["q"])
        netcdf_format = "NETCDF4" if var_max_size >= 1e9 else "NETCDF3_64BIT"
        compression_opts = {}
    logging.info(f"netcdf_format: {netcdf_format}")

    # Open file
    try:
        nc_file = nc.Dataset(se_inic, 'w', format=netcdf_format)
        logging.info(f"Opened: {se_inic}")
    except Exception as e:
        raise IOError(f"Failed to create NetCDF file {se_inic}: {e}")

    logging.info(f"Creating dimensions...")

    nc_file.createDimension('time', None)  # None makes the dimension unlimited

    time_nc = nc_file.createVariable('time', 'f8', ('time',), **compression_opts)
    time, time_atts = pyfuncs.create_cf_time(int(yearstr), int(monthstr), int(daystr), int(cyclestr), base_time=cf_base_time)
    for attr, value in time_atts.items():
        setattr(time_nc, attr, value)

    nc_file.createDimension('lev', numlevels)
    nc_file.createDimension('ilev', numlevels + 1)
    if dycore == "scream":
        nc_file.createDimension('dim2', 2)

    # Horiz coordinates
    if dycore == "se" or dycore == "scream" or dycore == "mpas":
        nc_file.createDimension('ncol', nncol[0])
        lat_nc = nc_file.createVariable('lat', 'f8', ('ncol',), fill_value=COORD_FILL_VALUE, **compression_opts)
        lon_nc = nc_file.createVariable('lon', 'f8', ('ncol',), fill_value=COORD_FILL_VALUE, **compression_opts)
    elif dycore == "fv":
        nc_file.createDimension('lat', nfvlat)
        nc_file.createDimension('lon', nfvlon)
        lat_nc = nc_file.createVariable('lat', 'f8', ('lat',), fill_value=COORD_FILL_VALUE, **compression_opts)
        lon_nc = nc_file.createVariable('lon', 'f8', ('lon',), fill_value=COORD_FILL_VALUE, **compression_opts)

    logging.info(f"... done creating dimensions")
    logging.info(f"Creating variables...")

    # Create nc variables for state fields
    # Surface pressure
    if dycore == "scream":
        ps_nc = nc_file.createVariable('ps', nc_dtype, ('time', 'ncol'), fill_value=NC_FLOAT_FILL, **compression_opts)
    else:
        ps_nc = nc_file.createVariable('PS', nc_dtype, ('time', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
    ps_nc.units = 'Pa'

    # Horizontal winds
    if dycore == "scream":
        horiz_nc = nc_file.createVariable('horiz_winds', nc_dtype, ('time','ncol','dim2','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
        horiz_nc.units = 'm/s'
    else:
        u_nc = nc_file.createVariable('U', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
        v_nc = nc_file.createVariable('V', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
        u_nc.units = 'm/s'
        v_nc.units = 'm/s'

    # Thermodynamic fields
    if dycore == "scream":
        t_nc = nc_file.createVariable('T_mid', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
        q_nc = nc_file.createVariable('qv', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
    else:
        t_nc = nc_file.createVariable('T', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
        q_nc = nc_file.createVariable('Q', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
    t_nc.units = 'K'
    q_nc.units = 'kg/kg'

    if add_cloud_vars:
        if dycore == "scream":
            cldliq_nc = nc_file.createVariable('qc', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
            cldice_nc = nc_file.createVariable('qi', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
        else:
            cldliq_nc = nc_file.createVariable('CLDLIQ', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
            cldice_nc = nc_file.createVariable('CLDICE', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)

        # If cldliq_nc and cldice_nc don't exist, pass and warn, otherwise define units
        try:
            cldliq_nc.units = "kg/kg"
            cldice_nc.units = "kg/kg"
        except NameError:
            logging.info(f"cldliq_nc and cldice_nc don't exist even though add_cloud_vars is {add_cloud_vars}, ignoring")
            pass

    if add_numconc_vars:
        if dycore == "scream":
            numcld_nc = nc_file.createVariable('nc', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
            numice_nc = nc_file.createVariable('ni', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
            numliq_nc = nc_file.createVariable('nr', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
        else:
            numcld_nc = nc_file.createVariable('NUMCLD', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
            numice_nc = nc_file.createVariable('NUMICE', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
            numliq_nc = nc_file.createVariable('NUMLIQ', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)

        # If numcld_nc, numice_nc, numliq_nc don't exist, pass and warn, otherwise define units
        try:
            numcld_nc.units = "num/kg"
            numice_nc.units = "num/kg"
            numliq_nc.units = "num/kg"
        except NameError:
            logging.info(f"numcld_nc and numliq_nc and numice_nc don't exist even though add_numconc_vars is {add_numconc_vars}, ignoring")
            pass

    if add_chemistry:
        if dycore == "scream":
            o3_nc = nc_file.createVariable('o3_volume_mix_ratio', nc_dtype, ('time','ncol','lev'), fill_value=NC_FLOAT_FILL, **compression_opts)
            o3_nc.units = "mol/mol"
        else:
            if dycore == "se" or dycore == "mpas":
                o3_nc = nc_file.createVariable('O3', nc_dtype, ('time', 'lev', 'ncol'), fill_value=NC_FLOAT_FILL, **compression_opts)
            else:
                o3_nc = nc_file.createVariable('O3', nc_dtype, ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
            o3_nc.units = "kg/kg"

    if 'correct_or_not' in data_vint:
        # This is just a diagnostic (not read by model) so let's just output lower precision here
        correct_or_not_nc = nc_file.createVariable('correct_or_not', 'f4', ('time', 'ncol') if dycore == "se" or dycore == "scream" or dycore == "mpas" else ('time', 'lat', 'lon'), fill_value=CORRECT_OR_NOT_FILL_VALUE, **compression_opts)

    if add_pmid:
        pmid_nc = nc_file.createVariable('PMID', nc_dtype, ('time', 'lev', 'ncol') if dycore == "se" or dycore == "mpas" else ('time', 'lev', 'lat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)

    # If the model has a hybrid coordinate, do that here
    if dycore == "se" or dycore == "scream" or dycore == "fv":

        # lev coordinate is special
        if dycore == "scream":
            # keep raw lev coordinate for any index-based consumers
            lev_nc = nc_file.createVariable('lev', 'f8', ('lev',), fill_value=NC_FLOAT_FILL, **compression_opts)
            # SCREAMI mid-level coordinate
            pref_mid_nc = nc_file.createVariable('pref_mid', 'f8', ('lev',), fill_value=NC_FLOAT_FILL, **compression_opts)
            pref_mid_nc.long_name = 'mid-level hybrid coordinate parameter'
            pref_mid_nc.units     = 'Pa'
        else:
            lev_nc = nc_file.createVariable('lev', 'f8', ('lev',), fill_value=NC_FLOAT_FILL, **compression_opts)

        hyam_nc = nc_file.createVariable('hyam', 'f8', ('lev',), fill_value=NC_FLOAT_FILL, **compression_opts)
        hybm_nc = nc_file.createVariable('hybm', 'f8', ('lev',), fill_value=NC_FLOAT_FILL, **compression_opts)
        hyai_nc = nc_file.createVariable('hyai', 'f8', ('ilev',), fill_value=NC_FLOAT_FILL, **compression_opts)
        hybi_nc = nc_file.createVariable('hybi', 'f8', ('ilev',), fill_value=NC_FLOAT_FILL, **compression_opts)
        ilev_nc = nc_file.createVariable('ilev', 'f8', ('ilev',), fill_value=NC_FLOAT_FILL, **compression_opts)

    # If FV, add staggered information
    if dycore == "fv":
        nc_file.createDimension('slat', nfvlat - 1)
        nc_file.createDimension('slon', nfvlon)

        slat_nc = nc_file.createVariable('slat', 'f8', ('slat',), fill_value=COORD_FILL_VALUE, **compression_opts)
        slon_nc = nc_file.createVariable('slon', 'f8', ('slon',), fill_value=COORD_FILL_VALUE, **compression_opts)
        us_nc = nc_file.createVariable('US', nc_dtype, ('time', 'lev', 'slat', 'lon'), fill_value=NC_FLOAT_FILL, **compression_opts)
        vs_nc = nc_file.createVariable('VS', nc_dtype, ('time', 'lev', 'lat', 'slon'), fill_value=NC_FLOAT_FILL, **compression_opts)

    logging.info(f"... done creating variables")
    logging.info(f"Writing attributes...")

    # Add reference pressure (P0)
    p0_nc = nc_file.createVariable('P0', 'f8', (), fill_value=NC_FLOAT_FILL, **compression_opts)
    p0_nc.setncattr('long_name', 'reference pressure')
    p0_nc.setncattr('units', 'Pa')

    # Fields from climo files are only added if we don't have them, so this should be last
    # Climo has so much "fuzz" we'll just use floats (f4) even if other things are double.
    # If this is a problem with your model, change the 'f4' below
    climo_nc = {}
    for varname in climo_fields:
        if varname in nc_file.variables:
            logging.warning(f"{varname} is already in the output file... NOT using {climo_fields[varname]['file']}")
            continue
        if dycore == "scream":
            added_dims = ('time', 'ncol', 'lev')
        elif dycore == "fv":
            added_dims = ('time', 'lev', 'lat', 'lon')
        else:
            added_dims = ('time', 'lev', 'ncol')
        climo_nc[varname] = nc_file.createVariable(varname, 'f4', added_dims, fill_value=NC_FLOAT_FILL, **compression_opts)
        climo_nc[varname].setncatts(climo_fields[varname]['atts'])

    # Linoz tracers and E90 for EAMv3
    # Right now after the climo fields above so if a climo file has one of these we use that instead
    linoz_nc = {}
    if add_linoz:
        for varname in LINOZ_VARS:
            if varname in nc_file.variables:
                logging.warning(f"{varname} is already in the output file... NOT using the add_linoz formula")
                continue
            linoz_nc[varname] = nc_file.createVariable(varname, nc_dtype, ('time', 'lev', 'ncol'), fill_value=NC_FLOAT_FILL, **compression_opts)
            linoz_nc[varname].units = 'kg/kg'

    # Add global attributes
    nc_file.title = "Betacast-generated ncdata file"
    nc_file.source_file = data_filename
    nc_file.wgt_file = wgt_filename
    nc_file.init_date = YYYYMMDDHH
    nc_file.creation_date = str(np.datetime64('now'))
    nc_file.dycore = dycore
    nc_file.datasource = datasource
    nc_file.case_t0 = time_atts["base_timestring"] # This is used by EAMxx, don't see harm in using elsewhere

    # Provenance: record the command + code version that generated this file
    for attr_name, attr_value in pyfuncs.get_provenance_atts(betacast_path=BETACAST).items():
        nc_file.setncattr(attr_name, attr_value)

    logging.info(f"... done writing attributes")

    # ---------->
    # NOTE: everything above only *defines* the file. For nc3, adding vars/atts once there is data
    # in the file makes the library shift all of that data = very slow.
    # So if you add something new... define first, then write!
    logging.info(f"Writing data to fields...")

    # Coordinates
    time_nc[:] = time
    lat_nc[:] = data_vint['lat']
    lon_nc[:] = data_vint['lon']
    p0_nc[:] = p0
    if dycore == "se" or dycore == "scream" or dycore == "fv":
        # Let's not allow nans here, so no filling
        lev_nc[:] = vert_template['lev']
        if dycore == "scream":
            pref_mid_nc[:] = vert_template['lev']
        hyam_nc[:] = vert_template['hya']
        hybm_nc[:] = vert_template['hyb']
        hyai_nc[:] = vert_template['hyai']
        hybi_nc[:] = vert_template['hybi']
        ilev_nc[:] = vert_template['ilev']
    if dycore == "fv":
        slat_nc[:] = data_vint['fvslat']
        slon_nc[:] = data_vint['fvslon']
        us_nc[0, :, :, :] = replace_nans_with_fill(data_vint['us'],fill_value=NC_FLOAT_FILL)
        vs_nc[0, :, :, :] = replace_nans_with_fill(data_vint['vs'],fill_value=NC_FLOAT_FILL)

    # Place data_vint data into var fields
    if dycore == "fv":
        ps_nc[0, :, :] = replace_nans_with_fill(data_vint['ps'],fill_value=NC_FLOAT_FILL)
        u_nc[0, :, :, :] = replace_nans_with_fill(data_vint['u'],fill_value=NC_FLOAT_FILL)
        v_nc[0, :, :, :] = replace_nans_with_fill(data_vint['v'],fill_value=NC_FLOAT_FILL)
        t_nc[0, :, :, :] = replace_nans_with_fill(data_vint['t'],fill_value=NC_FLOAT_FILL)
        q_nc[0, :, :, :] = replace_nans_with_fill(data_vint['q'],fill_value=NC_FLOAT_FILL)
        if add_cloud_vars:
            cldliq_nc[0, :, :, :] = replace_nans_with_fill(data_vint['cldliq'],fill_value=NC_FLOAT_FILL)
            cldice_nc[0, :, :, :] = replace_nans_with_fill(data_vint['cldice'],fill_value=NC_FLOAT_FILL)
        if add_chemistry:
            o3_nc[0, :, :, :] = replace_nans_with_fill(data_vint['o3'],fill_value=NC_FLOAT_FILL)
        if 'correct_or_not' in data_vint:
            correct_or_not_nc[0, :, :] = replace_nans_with_fill(data_vint['correct_or_not'],fill_value=NC_FLOAT_FILL)
    elif dycore == "se":
        ps_nc[0, :] = replace_nans_with_fill(data_vint['ps'],fill_value=NC_FLOAT_FILL)
        u_nc[0, :, :] = replace_nans_with_fill(data_vint['u'],fill_value=NC_FLOAT_FILL)
        v_nc[0, :, :] = replace_nans_with_fill(data_vint['v'],fill_value=NC_FLOAT_FILL)
        t_nc[0, :, :] = replace_nans_with_fill(data_vint['t'],fill_value=NC_FLOAT_FILL)
        q_nc[0, :, :] = replace_nans_with_fill(data_vint['q'],fill_value=NC_FLOAT_FILL)
        if add_cloud_vars:
            cldliq_nc[0, :, :] = replace_nans_with_fill(data_vint['cldliq'],fill_value=NC_FLOAT_FILL)
            cldice_nc[0, :, :] = replace_nans_with_fill(data_vint['cldice'],fill_value=NC_FLOAT_FILL)
        if add_chemistry:
            o3_nc[0, :, :] = replace_nans_with_fill(data_vint['o3'],fill_value=NC_FLOAT_FILL)
        if 'correct_or_not' in data_vint:
            correct_or_not_nc[0, :] = replace_nans_with_fill(data_vint['correct_or_not'],fill_value=NC_FLOAT_FILL)
    elif dycore == "scream":
        # Note, 3D fields needs to be transposed here (.T) because the ordering is ncol, lev while data_vint has lev, ncol
        ps_nc[0, :] = replace_nans_with_fill(data_vint['ps'],fill_value=NC_FLOAT_FILL)
        horiz_nc[0, :, 0, :] = replace_nans_with_fill(data_vint['u'].T, fill_value=NC_FLOAT_FILL)
        horiz_nc[0, :, 1, :] = replace_nans_with_fill(data_vint['v'].T, fill_value=NC_FLOAT_FILL)
        t_nc[0, :, :] = replace_nans_with_fill(data_vint['t'].T,fill_value=NC_FLOAT_FILL)
        q_nc[0, :, :] = replace_nans_with_fill(data_vint['q'].T,fill_value=NC_FLOAT_FILL)
        if add_cloud_vars:
            cldliq_nc[0, :, :] = replace_nans_with_fill(data_vint['cldliq'].T,fill_value=NC_FLOAT_FILL)
            cldice_nc[0, :, :] = replace_nans_with_fill(data_vint['cldice'].T,fill_value=NC_FLOAT_FILL)
        if add_numconc_vars:
            numcld_nc[0, :, :] = replace_nans_with_fill(data_vint['numcld'].T,fill_value=NC_FLOAT_FILL)
            numliq_nc[0, :, :] = replace_nans_with_fill(data_vint['numliq'].T,fill_value=NC_FLOAT_FILL)
            numice_nc[0, :, :] = replace_nans_with_fill(data_vint['numice'].T,fill_value=NC_FLOAT_FILL)
        if add_chemistry:
            # SCREAM wants volume mixing ratio, convert from mass mixing ratio
            o3_nc[0, :, :] = replace_nans_with_fill(data_vint['o3'].T * O3_MMR_TO_VMR,fill_value=NC_FLOAT_FILL)
        if 'correct_or_not' in data_vint:
            correct_or_not_nc[0, :] = replace_nans_with_fill(data_vint['correct_or_not'],fill_value=NC_FLOAT_FILL)
    elif dycore == "mpas":
        ps_nc[0, :] = replace_nans_with_fill(data_vint['ps'],fill_value=NC_FLOAT_FILL)
        u_nc[0, :, :] = replace_nans_with_fill(data_vint['u'][::-1, :],fill_value=NC_FLOAT_FILL)
        v_nc[0, :, :] = replace_nans_with_fill(data_vint['v'][::-1, :],fill_value=NC_FLOAT_FILL)
        t_nc[0, :, :] = replace_nans_with_fill(data_vint['t'][::-1, :],fill_value=NC_FLOAT_FILL)
        q_nc[0, :, :] = replace_nans_with_fill(data_vint['q'][::-1, :],fill_value=NC_FLOAT_FILL)
        if add_cloud_vars:
            cldliq_nc[0, :, :] = replace_nans_with_fill(data_vint['cldliq'][::-1, :],fill_value=NC_FLOAT_FILL)
            cldice_nc[0, :, :] = replace_nans_with_fill(data_vint['cldice'][::-1, :],fill_value=NC_FLOAT_FILL)
        if add_chemistry:
            o3_nc[0, :, :] = replace_nans_with_fill(data_vint['o3'][::-1, :],fill_value=NC_FLOAT_FILL)
        if 'correct_or_not' in data_vint:
            correct_or_not_nc[0, :] = replace_nans_with_fill(data_vint['correct_or_not'],fill_value=NC_FLOAT_FILL)
        if add_pmid:
            pmid_nc[0, :, :] = replace_nans_with_fill(data_vint['pmid'][::-1, :],fill_value=NC_FLOAT_FILL)

    # For climo vars, we actually interpolate here instead of in the "prognostic" block.
    # This is because there may be a lot of vars so carrying them around in memory all script could be a problem.
    # Also these fields are designed to provide plausible initial states instead of garbage and anecdotally do not
    # change the weather outcomes materially.
    if dycore == "mpas":
        vert_grid = mpas_data
    else:
        vert_grid = vert_template
    for varname in climo_nc:
        logging.info(f"Adding {varname} from {climo_fields[varname]['file']}")
        # Load a field, interpolate horizontally + vertically to target mesh
        field = loaddata.load_climo_on_model_grid(climo_fields[varname]['file'], varname, src_grid, wgt_filename, dycore, vert_grid, ps_horiz, z_horiz, monthstr, daystr, cyclestr)
        if dycore == "scream":
            field = field.T
        elif dycore == "mpas":
            field = field[::-1, :]
        climo_nc[varname][0, ...] = replace_nans_with_fill(field,fill_value=NC_FLOAT_FILL)

    # Get the Linoz fields if we don't have them,
    for varname in linoz_nc:
        logging.info(f"Adding {varname} from add_linoz formula")
        field = meteo.calc_linoz_field(varname, data_vint['q'], vert_template['lev'], data_vint['lat'])
        linoz_nc[varname][0, :, :] = field

    logging.info(f"... done writing variables to fields")

    logging.info(f"Done writing output file: {se_inic}")
    nc_file.close()     # Close the file
    logging.info(f"Done closing output file: {se_inic}")

    pyfuncs.log_resource_usage("DONE")

    quit()


if __name__ == "__main__":

    main()
