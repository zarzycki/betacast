gamma_s = 5.0 / 1000.0  # Environmental lapse rate in K/m
gamma_d = 9.8 / 1000.0  # Adiabatic lapse rate in K/m
grav = 9.80616
Rd = 287.058
Rv = 461.6
cp = 1004.
Rv_over_Rd = Rv / Rd
p0 = 100000
kappa = Rd / cp
Lv = 2264.76 * 1000.0  # J/kg

Re_m = 6371220.0        # Average Earth radius in meters (assume spherical)
Re_km = Re_m / 1000.0   # Average Earth radius in kilometers (assume spherical)

vert_interp_thresh = 0.1  # ps corr diff (Pa) req. to interp vert profiles
extrap_threshold = 5000.  # maximum ps corr diff (Pa) to allow extrapolation

NC_FLOAT_FILL = 9.96921e+36
DEFAULT_FILL_VALUE = -9999.0
COORD_FILL_VALUE = -900.0
CORRECT_OR_NOT_FILL_VALUE = -1.0

dtime_map = [4, 2, 2, 2]
cf_base_time = "1900-01-01 00:00:00"

QMAXTHRESH = 0.05
QMINTHRESH = 1.0e-12
CLDMINTHRESH = 0.0
O3MAXTHRESH = 1.0e-4
O3MINTHRESH = 1.0e-10

MW_DRY_AIR = 28.966  # g/mol
MW_O3 = 47.998       # g/mol
O3_MMR_TO_VMR = MW_DRY_AIR / MW_O3  # kg/kg -> mol/mol
OMEGA_LAT_THRESH = 88.0

NUMCLDMAXTHRESH=1.0e10
NUMICEMAXTHRESH=5.0e7
NUMLIQMAXTHRESH=1.0e8

rho_d_algo = 1

damp_upper_winds_mpas = False
mpas_uv_damping_coeffs = [0.90, 0.95, 0.98]
MPAS_W_DAMPING_COEF = 0.06   # Mult. scaling on MPAS vertical velocity derived by Betacast

ps_wet_to_dry = False

w_smooth_iter = 5

t_freeze_K = 273.15

# Fallback internal files for initialization as needed
CLIMOFILE_O3 = "atm_to_cam/init_data/era5_o3_monthly_clim_2000-2020_4deg.nc"

# Fields added by --add_linoz (formulas are in meteo.calc_linoz_field)
LINOZ_VARS = ['H2OLNZ', 'CH4LNZ', 'N2OLNZ', 'NOYLNZ', 'E90']

