#pragma once 
#include "types.hpp"

constexpr int NAV_CORRECTION_COLOFFSET = 1;      // empirically determined correction on column offset for geolocation problems 
constexpr int NAV_CORRECTION_LINOFFSET = 0;      // empirically determined correction on line offset for geolocation problems 

// Radiation bands
// Indices of first and last kato bands
constexpr int KATO_MIN = 1; 
constexpr int KATO_MAX = 32;

// Wavelength between the visible and the near-infrared broadband albedos, as in LSA SAF
// (AL-VI-DH 0.4-0.7 um, AL-NI-DH 0.7-4.0 um) and MODIS MCD43 (0.3-0.7 um, 0.7-5.0 um)
constexpr MAGIC_EXACT VIS_NIR_SPLIT_NM = 700.0;

// Useful maths
constexpr MAGIC_EXACT RADTODEGREE = 57.29577951308232087540;
constexpr MAGIC_EXACT PI = 3.141592653589793;

/// Earth polar radius [km]
constexpr MAGIC_EXACT EARTH_POLAR_RADIUS_KM = 6356.5358;

/// Earth equatorial radius [km], consistent with EARTH_POLAR_RADIUS_KM and RPE2
constexpr MAGIC_EXACT EARTH_EQUATORIAL_RADIUS_KM = 6378.155;

/// Ellipsoid parameters
constexpr MAGIC_EXACT EPSI2 = 0.00676765;     // (Re^2 - Rp^2) / Re^2
constexpr MAGIC_EXACT RPE2  = 0.99323235;     // (Rp / Re)^2
constexpr MAGIC_EXACT REP2  = 1.0 / RPE2;     // (Re / Rp)^2

/// Pixels whose viewing angle from the satellite is within this of the Earth's limb
/// count as space in pixel2LatLon [rad]. About 30 pixels at 1 km; reproduces satgeo's
/// space radius of 1801 SEVIRI pixels
constexpr MAGIC_EXACT LIMB_MARGIN_RAD = 8.51e-4;

constexpr MAGIC_EXACT HOURS_PER_MIN = 1.0 / 60.0;
constexpr MAGIC_EXACT COS_SOLAR_ZENITH_MIN = 1e-3;

// For sun geometry
constexpr MAGIC_EXACT HOURS_AT_NOON = 12.0;
constexpr MAGIC_EXACT DEG_PER_HOUR  = 15.0;       // Earth rotation
constexpr MAGIC_EXACT RAD_PER_DEG   = PI / 180.0;
constexpr MAGIC_EXACT MIN_PER_HOUR  = 60.0;

// About 67 degrees
// Close to limb
// Limit of what we can reliably use
constexpr MAGIC_EXACT MAX_VALID_LIMB_RADIUS = 1.2;     // in radians

// Cloud index thresholds
constexpr MAGIC_EXACT CAL_MIN_CLEAR = -0.05;     // below this: very clear / dark
constexpr MAGIC_EXACT CAL_NOISE_THRESHOLD = 0.04; // below this: treat as clear
constexpr MAGIC_EXACT CAL_LINEAR_MAX = 0.9;      // end of linear regime
constexpr MAGIC_EXACT CAL_TRANSITION_MAX = 1.03; // end of transition regime

// Cloud transmission coefficients
constexpr MAGIC_EXACT K_CLEAR_EXTREME = 1.05;
constexpr MAGIC_EXACT K_OVERCAST = 0.05;

// Clear sky index coefficients
constexpr MAGIC_EXACT K_A0 = 1.115;
constexpr MAGIC_EXACT K_A1 = -1.781;
constexpr MAGIC_EXACT K_A2 = 0.726;

// Helpful for val scaling
constexpr MAGIC_EXACT CAL_SCALE = 100.0;
constexpr int CAL_MIN_INT = 0;
constexpr int CAL_MAX_INT = 100;
constexpr int CAL_UNDEFINED = -1;

// For the CAL calculation
constexpr MAGIC_EXACT DARK_OFFSET = 0;

// --------- Below are for the CLEARSKY rmin scheme ---------- 
constexpr int MAX_IMAGES = 32;      // maximum number of days we might want to loop over

// Low sun: FCI sees too much stray light, so above this SZA [rad] the divisor
// is raised by STRAY_LIGHT_SLOPE * (sza - STRAY_LIGHT_SZA). Empirical
constexpr MAGIC_EXACT STRAY_LIGHT_SZA   = 1.4;
constexpr MAGIC_EXACT STRAY_LIGHT_SLOPE = 0.6;

// Pixels are only normalised if sza is below this [rad]
constexpr MAGIC_EXACT MAX_NORMALISE_SZA = 1.6;

// Allowed range of the normalised values (was BYTE_MIN, BYTE_MAX)
constexpr MAGIC_EXACT REFL_MIN = 0.0;
constexpr MAGIC_EXACT REFL_MAX = 6000.0;

// ---- Sampling for RMAX ----
// Only the first RMAX_NUM_IMAGES images of the list, and only if they are
// from RMAX_UTC_HOUR, contribute. Pixels: every second line and column inside the box
constexpr int RMAX_NUM_IMAGES = 3;
constexpr unsigned int RMAX_UTC_HOUR   = 12;

// Box limits are exclusive. Row numbers are rows of the stored image
constexpr int RMAX_LIN_MIN = 2500, RMAX_LIN_MAX = 7500;
constexpr int RMAX_COL_MIN = 1000, RMAX_COL_MAX = 10000;

// Largest possible number of samples: 2500 odd lines x 4500 odd columns per image
constexpr long RMAX_MAX_SAMPLES = static_cast<long>(RMAX_NUM_IMAGES) * 2500 * 4500;

// ---- Estimating RMAX ----
// RMAX is only estimated when the last image is the RMAX_UTC_HOUR:RMAX_UTC_MINUTE slot.
// All other slots read the stored noon value back from file
constexpr unsigned int RMAX_UTC_MINUTE = 0;

// RMAX = RMAX_SCALE * mean of the samples between these two percentiles,
// i.e. the brightest 2.5% (assumed thick cloud) minus the top 0.1% (outliers)
constexpr MAGIC_EXACT RMAX_P_LOW  = 0.975;
constexpr MAGIC_EXACT RMAX_P_HIGH = 0.999;

// Empirical
constexpr MAGIC_EXACT RMAX_SCALE = 1.12;

// RMAX is clamped to [CLAMP_LOW, CLAMP_HIGH] * (RMAX_P_LOW percentile)
constexpr MAGIC_EXACT RMAX_CLAMP_LOW  = 0.65;
constexpr MAGIC_EXACT RMAX_CLAMP_HIGH = 1.35;

// Used if there is no stored noon value to read
constexpr int RMAX_DEFAULT = 3500;

// Tolerance around the clear-sky ground reflectivity in the RMIN step, as a
// fraction of RMAX
// expected noise/spread of the ground reflectivity under clear sky
constexpr MAGIC_EXACT GROUND_TOLERANCE_FRACTION = 0.03;
