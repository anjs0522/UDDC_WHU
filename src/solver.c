/**
 * @file solver.c
 * @brief Unified single/dual-frequency UDUC float PPP engine.
 *
 * One code path serves every configured constellation and every band count.
 * For each observed band the engine builds raw code and carrier-phase rows in
 * metres:
 *
 *   P_j = rho + c*dt_r - c*dt_s + T + gamma_j * I + ISB + IFB_j
 *   L_j = rho + c*dt_r - c*dt_s + T - gamma_j * I + ISB + B_j
 *
 * where I is the slant ionosphere delay at the system's reference frequency,
 * gamma_j = (f_0/f_j)^2, B_j is the float phase ambiguity in metres and IFB_j
 * is a receiver code bias relative to the first band. Code and phase
 * OSB values are removed from the observations while reading RINEX.
 * A single configured band uses a direct GIM correction and has no I state.
 * With multiple configured bands, GIM supplies a measurement of I.
 */
#include "uduc.h"

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_MAX_ROW_SLOTS 9

typedef struct {
    int valid;
    int key;
    int sys;
    int prn;
    double sat_pos[3];   /* transmit-time position rotated to reception ECEF */
    double sat_clk_s;    /* precise clock including periodic relativity, s */
    double rho;          /* geometric range using rotated satellite, m */
    double los[3];       /* unit vector receiver -> satellite */
    double dpos[3];      /* d(rho)/d(receiver) = -los */
    double elevation;    /* radians */
    double azimuth;      /* radians */
    double hydro_m;      /* hydrostatic slant delay, m */
    double wet_map;      /* wet mapping factor */
    double sin_el;
    int has_gim_delay;
    double gim_delay_m;
    double ant_corr_m[UDUC_MAX_BANDS]; /* PCO+PCV correction removed from obs, m */
} sat_geom_t;

typedef struct {
    const uduc_config_t *cfg;
    const uduc_products_t *products;
    uduc_filter_t filter;
    int ref_sys;
    int have_last_time;
    double last_time;
    int iono_seen[UDUC_MAX_SATS];
    double iono_time[UDUC_MAX_SATS];
    int iono_need_gim[UDUC_MAX_SATS]; /* apply GIM prior once per iono arc */
    double sat_phw[UDUC_MAX_SATS]; /* continuous phase wind-up per satellite, cycles */
    int code_rows;
    int phase_rows;
    int rejected_rows;

    /* Receiver antenna metadata taken from the RINEX header. */
    char rec_ant_type[32];
    char rec_ant_serial[32];
    double rec_ecc_neu[3]; /* marker -> antenna reference point, NEU metres */

    /* Diagnostics for the optional/new standard-product modules. */
    int nav_health_rejected;
    int nav_fallback_sats;
    int ant_sat_match;
    int ant_sat_miss;
    int ant_rec_match;
    int ant_rec_miss;
    int gim_corrected;
    int gim_constraints;
    int gim_rejected;
    int gim_missing;
    int doppler_reversed_groups;
    int doppler_unusable_groups;
    unsigned int ant_sat_warned[UDUC_MAX_SATS];
    unsigned int ant_rec_warned[UDUC_MAX_SYSTEMS];
} solver_t;

typedef struct {
    int key;
    int sys;
    int ch;
    double residual[2];
} doppler_candidate_t;

/* ------------------------------------------------------------------------- */
/* Coordinate and atmosphere helpers                                         */
/* ------------------------------------------------------------------------- */

static void ecef_to_geodetic(const double xyz[3], double *lat, double *lon, double *height) {
    const double a = UDUC_WGS84_A;
    const double e2 = UDUC_WGS84_E2;
    const double b = a * (1.0 - UDUC_WGS84_F);
    double x = xyz[0], y = xyz[1], z = xyz[2];
    double p = sqrt(x * x + y * y);
    *lon = atan2(y, x);
    if (p < 1.0e-9) {
        *lat = z >= 0.0 ? 0.5 * UDUC_PI : -0.5 * UDUC_PI;
        *height = fabs(z) - b;
        return;
    }
    double phi = atan2(z, p * (1.0 - e2));
    double h = 0.0;
    for (int i = 0; i < 12; ++i) {
        double sin_phi = sin(phi);
        double N = a / sqrt(1.0 - e2 * sin_phi * sin_phi);
        h = p / cos(phi) - N;
        double next = atan2(z, p * (1.0 - e2 * N / (N + h)));
        if (fabs(next - phi) < 1.0e-13) {
            phi = next;
            break;
        }
        phi = next;
    }
    double sin_phi = sin(phi);
    double N = a / sqrt(1.0 - e2 * sin_phi * sin_phi);
    *lat = phi;
    *height = p / cos(phi) - N;
}

static void enu_matrix(double lat, double lon, double R[3][3]) {
    double sl = sin(lat), cl = cos(lat), so = sin(lon), co = cos(lon);
    /* Rows: east, north, up. */
    R[0][0] = -so;
    R[0][1] = co;
    R[0][2] = 0.0;
    R[1][0] = -sl * co;
    R[1][1] = -sl * so;
    R[1][2] = cl;
    R[2][0] = cl * co;
    R[2][1] = cl * so;
    R[2][2] = sl;
}

static void unit3(const double in[3], double out[3]) {
    double n = sqrt(in[0] * in[0] + in[1] * in[1] + in[2] * in[2]);
    if (!(n > 0.0)) {
        out[0] = out[1] = out[2] = 0.0;
        return;
    }
    out[0] = in[0] / n;
    out[1] = in[1] / n;
    out[2] = in[2] / n;
}

static void cross3(const double a[3], const double b[3], double out[3]) {
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static double norm3(const double a[3]) {
    return sqrt(dot3(a, a));
}

/* Low-precision geocentric Sun and Moon vectors in ECEF (Meeus) plus GMST.
 * Sub-arcminute accuracy is sufficient for satellite yaw, phase wind-up and
 * millimetre-level IERS 2010 solid Earth tide displacements. */
static void sun_moon_ecef(double time_gps, double sun[3], double moon[3], double *gmst_out) {
    int y, mo, d, h, mi;
    double sec;
    uduc_gps_to_calendar(time_gps, &y, &mo, &d, &h, &mi, &sec);
    double day = (double)d + (h + (mi + sec / 60.0) / 60.0) / 24.0;
    int yy = y, mm = mo;
    if (mm <= 2) {
        --yy;
        mm += 12;
    }
    int A = yy / 100;
    int B = 2 - A + A / 4;
    double jd = floor(365.25 * (yy + 4716)) + floor(30.6001 * (mm + 1)) + day + B - 1524.5;
    double t = (jd - 2451545.0) / 36525.0;
    const double deg2rad = UDUC_PI / 180.0;
    double obliq = (84381.406 - 46.836769 * t - 0.0001831 * t * t +
                    0.00200340 * t * t * t) *
                   deg2rad / 3600.0;
    double gmst = (280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t * t -
                   t * t * t / 38710000.0) *
                  deg2rad;
    double c = cos(gmst), s = sin(gmst);
    double co = cos(obliq), so = sin(obliq);
    if (gmst_out)
        *gmst_out = gmst;

    if (sun) {
        double mean_lon = (280.46646 + 36000.76983 * t + 0.0003032 * t * t) * deg2rad;
        double anomaly = (357.52911 + 35999.05029 * t - 0.0001537 * t * t) * deg2rad;
        double e = 0.016708634 - 0.000042037 * t - 0.0000001267 * t * t;
        double eqc =
            ((1.914602 - 0.004817 * t - 0.000014 * t * t) * sin(anomaly) +
             (0.019993 - 0.000101 * t) * sin(2.0 * anomaly) + 0.000289 * sin(3.0 * anomaly)) *
            deg2rad;
        double lam = mean_lon + eqc;
        double radius =
            149597870700.0 * 1.000001018 * (1.0 - e * e) / (1.0 + e * cos(anomaly + eqc));
        double x = radius * cos(lam);
        double y_eq = radius * co * sin(lam);
        double z_eq = radius * so * sin(lam);
        sun[0] = c * x + s * y_eq;
        sun[1] = -s * x + c * y_eq;
        sun[2] = z_eq;
    }

    if (moon) {
        double L0 = (218.3164477 + 481267.88123421 * t) * deg2rad;
        double D = (297.8501921 + 445267.1114034 * t) * deg2rad;
        double M = (357.5291092 + 35999.0502909 * t) * deg2rad;
        double Mp = (134.9633964 + 477198.8675055 * t) * deg2rad;
        double F = (93.2720950 + 483202.0175233 * t) * deg2rad;
        double lam_m = L0 + (6.288774 * sin(Mp) + 1.274027 * sin(2.0 * D - Mp) +
                             0.658314 * sin(2.0 * D) + 0.213618 * sin(2.0 * Mp) -
                             0.185116 * sin(M) - 0.114332 * sin(2.0 * F)) *
                                deg2rad;
        double beta_m = (5.128122 * sin(F) + 0.280602 * sin(Mp + F) +
                         0.277693 * sin(Mp - F) + 0.173237 * sin(2.0 * D - F)) *
                        deg2rad;
        double r_m = 385000560.0 - 20905355.0 * cos(Mp) - 3699111.0 * cos(2.0 * D - Mp) -
                     2955968.0 * cos(2.0 * D) - 569925.0 * cos(2.0 * Mp);
        double cb = cos(beta_m), sb = sin(beta_m);
        double clm = cos(lam_m), slm = sin(lam_m);
        double mx = r_m * cb * clm;
        double my = r_m * (cb * slm * co - sb * so);
        double mz = r_m * (cb * slm * so + sb * co);
        moon[0] = c * mx + s * my;
        moon[1] = -s * mx + c * my;
        moon[2] = mz;
    }
}

static void sun_ecef(double time_gps, double sun[3]) {
    sun_moon_ecef(time_gps, sun, NULL, NULL);
}

/* Degree-2 and degree-3 solar/lunar solid Earth tide displacement (IERS 2010
 * step 1 + K1 radial step 2, tide-free convention matching IGS SINEX). */
static void tide_planet(const double eu[3], const double rp[3], double gm_p, double lat,
                        double lon, double dr[3]) {
    const double gm_e = 3.986004415e14;
    const double re = UDUC_WGS84_A;
    const double h3 = 0.292, l3 = 0.015;
    double r = norm3(rp);
    if (!(r > 0.0)) {
        dr[0] = dr[1] = dr[2] = 0.0;
        return;
    }
    double ep[3] = {rp[0] / r, rp[1] / r, rp[2] / r};
    double re2 = re * re;
    double k2 = (gm_p / gm_e) * (re2 * re2) / (r * r * r);
    double k3 = k2 * re / r;
    double latp = asin(fmax(-1.0, fmin(1.0, ep[2])));
    double lonp = atan2(ep[1], ep[0]);
    double cosp = cos(latp), sinl = sin(lat), cosl = cos(lat);
    double p = 0.5 * (3.0 * sinl * sinl - 1.0);
    double h2 = 0.6078 - 0.0006 * p;
    double l2 = 0.0847 + 0.0002 * p;
    double a = dot3(ep, eu);
    double dp = k2 * 3.0 * l2 * a;
    double du = k2 * (h2 * (1.5 * a * a - 0.5) - 3.0 * l2 * a * a);
    dp += k3 * l3 * (7.5 * a * a - 1.5);
    du += k3 * (h3 * (2.5 * a * a * a - 1.5 * a) - l3 * (7.5 * a * a - 1.5) * a);
    du += 0.75 * 0.0025 * k2 * sin(2.0 * latp) * sin(2.0 * lat) * sin(lon - lonp);
    du += 0.75 * 0.0022 * k2 * cosp * cosp * cosl * cosl * sin(2.0 * (lon - lonp));
    for (int i = 0; i < 3; ++i)
        dr[i] = dp * ep[i] + du * eu[i];
}

static void solid_earth_tide_ecef(double time_gps, const double rec[3], double dr[3]) {
    if (norm3(rec) < 1.0e6) {
        dr[0] = dr[1] = dr[2] = 0.0;
        return;
    }
    double lat, lon, height;
    ecef_to_geodetic(rec, &lat, &lon, &height);
    double R[3][3];
    enu_matrix(lat, lon, R);
    double eu[3] = {R[2][0], R[2][1], R[2][2]};
    double sun[3], moon[3], gmst = 0.0;
    sun_moon_ecef(time_gps, sun, moon, &gmst);
    double dr_sun[3], dr_moon[3];
    tide_planet(eu, sun, 1.3271244e20, lat, lon, dr_sun);
    tide_planet(eu, moon, 4.902801e12, lat, lon, dr_moon);
    double du_k1 = -0.012 * sin(2.0 * lat) * sin(gmst + lon);
    for (int i = 0; i < 3; ++i)
        dr[i] = dr_sun[i] + dr_moon[i] + du_k1 * eu[i];
}

/* Saastamoinen zenith delays with a standard atmosphere and a simple
 * elevation mapping.  Only the hydrostatic delay is applied; the wet delay is
 * represented by the estimated ZWD state. */
static void troposphere(double lat, double height, double sin_el, double *hydro_m,
                        double *wet_map, double *wet_zenith) {
    double h = height > -1000.0 && height < 20000.0 ? height : 0.0;
    double h_km = h / 1000.0;
    double base = 1.0 - 2.2557e-5 * h;
    double pressure = base > 0.0 ? 1013.25 * pow(base, 5.2559) : 1013.25;
    double temperature = 288.15 - 0.0065 * h;
    if (temperature < 150.0)
        temperature = 150.0;
    double tc = temperature - 273.15;
    double rh = 0.5;
    double e = rh * 6.112 * exp(17.67 * tc / (tc + 243.5));
    double hydro_zen =
        0.0022768 * pressure / (1.0 - 0.00266 * cos(2.0 * lat) - 0.00028 * h_km);
    double wet_zen = 0.002277 * (1255.0 / temperature + 0.05) * e;
    double s = sin_el;
    if (s < 0.05)
        s = 0.05;
    double map = 1.001 / sqrt(0.002001 + s * s);
    *hydro_m = hydro_zen * map;
    *wet_map = map;
    if (wet_zenith)
        *wet_zenith = wet_zen;
}

/* ------------------------------------------------------------------------- */
/* Filter state helpers                                                      */
/* ------------------------------------------------------------------------- */

static int ensure_position(solver_t *s, const double xyz[3]) {
    for (int axis = 0; axis < 3; ++axis) {
        if (s->filter.slot_pos[axis] < 0) {
            int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_POS, -1, -1, axis);
            if (slot < 0)
                return -1;
            s->filter.slot_pos[axis] = slot;
        }
        uduc_filter_activate(&s->filter, s->filter.slot_pos[axis], xyz[axis],
                             s->cfg->pos_sigma_m * s->cfg->pos_sigma_m);
    }
    return 0;
}

static int ensure_zwd(solver_t *s) {
    if (s->filter.slot_zwd < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_ZWD, -1, -1, -1);
        if (slot < 0)
            return -1;
        s->filter.slot_zwd = slot;
        uduc_filter_activate(&s->filter, slot, s->cfg->zwd_guess_m,
                             s->cfg->zwd_init_sigma_m * s->cfg->zwd_init_sigma_m);
    }
    return 0;
}

static int reset_clock(solver_t *s, double mean_m) {
    if (s->filter.slot_clock < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_CLOCK, s->ref_sys, -1, -1);
        if (slot < 0)
            return -1;
        s->filter.slot_clock = slot;
    }
    uduc_filter_activate(&s->filter, s->filter.slot_clock, mean_m,
                         s->cfg->clock_sigma_m * s->cfg->clock_sigma_m);
    return 0;
}

static int ensure_isb(solver_t *s, int sys) {
    if (sys == s->ref_sys)
        return 0;
    if (s->filter.slot_isb[sys] < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_ISB, sys, -1, -1);
        if (slot < 0)
            return -1;
        s->filter.slot_isb[sys] = slot;
        uduc_filter_activate(&s->filter, slot, 0.0,
                             s->cfg->isb_init_sigma_m * s->cfg->isb_init_sigma_m);
    }
    return 0;
}

/* BDS GEO satellites comprise BDS-2 PRNs 1..5 and BDS-3 PRNs 59..62. */
static int is_bds_geo(int sys, int prn) {
    return sys == UDUC_SYS_BDS &&
           ((prn >= 1 && prn <= 5) || (prn >= 59 && prn <= UDUC_MAX_SATS_PER_SYS));
}

/* BDS-2 IGSO/MEO (excluding the GEO PRNs) use a clock datum that is offset
 * from the BDS-3 datum in the WUM clock product.  Keep a dedicated
 * inter-generation bias so mixed BDS-2/BDS-3 epochs remain consistent. */
static int is_bds_second_non_geo(int sys, int prn) {
    return sys == UDUC_SYS_BDS && prn >= 6 && prn <= 16;
}

static int ensure_bds_delta(solver_t *s) {
    if (s->filter.slot_bds_delta < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_BDS_DELTA, UDUC_SYS_BDS, -1, -1);
        if (slot < 0)
            return -1;
        s->filter.slot_bds_delta = slot;
        uduc_filter_activate(&s->filter, slot, 0.0,
                             s->cfg->bds_delta_init_sigma_m * s->cfg->bds_delta_init_sigma_m);
    }
    return 0;
}

static int ensure_ifb(solver_t *s, int sys, int ch) {
    if (s->filter.slot_ifb[sys][ch] < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_IFB, sys, -1, ch);
        if (slot < 0)
            return -1;
        s->filter.slot_ifb[sys][ch] = slot;
        uduc_filter_activate(&s->filter, slot, 0.0,
                             s->cfg->ifb_init_sigma_m * s->cfg->ifb_init_sigma_m);
    }
    return 0;
}

static double prior_state(const solver_t *s, int slot) {
    if (slot < 0 || slot >= s->filter.nslots || !s->filter.is_active[slot])
        return 0.0;
    return s->filter.x[slot];
}

static double ifb_value(const solver_t *s, int sys, int ch) {
    return prior_state(s, s->filter.slot_ifb[sys][ch]);
}

static double receiver_xyz(const solver_t *s, double xyz[3]) {
    for (int axis = 0; axis < 3; ++axis) {
        int slot = s->filter.slot_pos[axis];
        xyz[axis] = slot >= 0 ? prior_state(s, slot) : 0.0;
    }
    return 0.0;
}

/* ------------------------------------------------------------------------- */
/* Geometry and product evaluation                                           */
/* ------------------------------------------------------------------------- */

static void rotate_satellite(const double pos[3], double travel_s, double out[3]) {
    double angle = UDUC_OMEGA_E * travel_s;
    double c = cos(angle), sn = sin(angle);
    out[0] = c * pos[0] + sn * pos[1];
    out[1] = -sn * pos[0] + c * pos[1];
    out[2] = pos[2];
}

/* Evaluate satellite orbit and clock at a receive epoch and transmit time. */
static int satellite_state(solver_t *s, int key, double t_tx, double pos[3], double vel[3],
                           double *clk_s, int *used_nav) {
    if (used_nav)
        *used_nav = 0;
    if (uduc_product_orbit_vel(s->products, key, t_tx, pos, vel) == 0 &&
        uduc_product_clock(s->products, key, t_tx, clk_s) == 0) {
        /* periodic relativistic clock term applied below */
    } else if (s->cfg->nav_fallback) {
        int health = 0;
        if (uduc_nav_orbit_vel(s->products, key, t_tx, pos, vel, &health) != 0)
            return -1;
        if (s->cfg->nav_health_check && health > 0)
            return -1;
        if (uduc_nav_clock(s->products, key, t_tx, clk_s) != 0)
            return -1;
        if (used_nav)
            *used_nav = 1;
    } else {
        return -1;
    }
    /* Periodic relativistic clock term, as in LOONG: -2 (r.v) / c^2.  It is
     * not part of the precise CLK product or of the broadcast polynomial, so
     * the same term is added for both orbit/clock sources. */
    double rv = pos[0] * vel[0] + pos[1] * vel[1] + pos[2] * vel[2];
    *clk_s -= 2.0 * rv / (UDUC_C * UDUC_C);
    return isfinite(*clk_s) ? 0 : -1;
}

/* Apply frequency-dependent satellite and receiver PCO/PCV corrections to the
 * band observations.  Corrections are removed from the raw observations so
 * the filter model remains referenced to the satellite COM and the station
 * marker.  The local NEU projection includes the RINEX header H/E/N ARP
 * eccentricity. */
static void apply_antenna_corrections(solver_t *s, double t_rx, const double rec[3],
                                      double lat, double lon, double R[3][3],
                                      const double rot[3], uduc_epoch_sat_t *sat,
                                      sat_geom_t *geom) {
    const uduc_config_t *cfg = s->cfg;
    if (!cfg->use_atx || !s->products || s->products->n_antex <= 0)
        return;
    (void)rec;
    const uduc_antex_entry_t *sat_entry =
        uduc_antex_select_satellite(s->products, sat->key, t_rx);
    const uduc_antex_entry_t *rec_entry =
        uduc_antex_select_receiver(s->products, s->rec_ant_type, s->rec_ant_serial, t_rx);

    /* Satellite body frame: Z nadir, Y normal to the Sun-satellite plane,
     * X completing the right-handed IGS body triad. */
    double ez[3], ey[3], ex[3], dir[3], sun[3];
    double neg_rot[3] = {-rot[0], -rot[1], -rot[2]};
    unit3(neg_rot, ez);
    sun_ecef(t_rx, sun);
    for (int i = 0; i < 3; ++i)
        dir[i] = sun[i] - rot[i];
    unit3(dir, dir);
    cross3(ez, dir, ey);
    unit3(ey, ey);
    cross3(ey, ez, ex);
    double body[3];
    body[0] = -(ex[0] * geom->los[0] + ex[1] * geom->los[1] + ex[2] * geom->los[2]);
    body[1] = -(ey[0] * geom->los[0] + ey[1] * geom->los[1] + ey[2] * geom->los[2]);
    body[2] = -(ez[0] * geom->los[0] + ez[1] * geom->los[1] + ez[2] * geom->los[2]);
    unit3(body, body);
    double sat_zen = acos(fmax(-1.0, fmin(1.0, body[2]))) * 180.0 / UDUC_PI;
    double sat_az = atan2(body[0], body[1]) * 180.0 / UDUC_PI;

    /* Receiver local NEU line of sight and ARP eccentricity (RINEX H/E/N). */
    double neu[3];
    neu[0] = R[1][0] * geom->los[0] + R[1][1] * geom->los[1] + R[1][2] * geom->los[2];
    neu[1] = R[0][0] * geom->los[0] + R[0][1] * geom->los[1] + R[0][2] * geom->los[2];
    neu[2] = R[2][0] * geom->los[0] + R[2][1] * geom->los[1] + R[2][2] * geom->los[2];
    unit3(neu, neu);
    double rec_zen = acos(fmax(-1.0, fmin(1.0, neu[2]))) * 180.0 / UDUC_PI;
    double rec_az = atan2(neu[1], neu[0]) * 180.0 / UDUC_PI;
    double rec_ecc = -(neu[0] * s->rec_ecc_neu[0] + neu[1] * s->rec_ecc_neu[1] +
                       neu[2] * s->rec_ecc_neu[2]);

    for (int ch = 0; ch < sat->nband; ++ch) {
        const uduc_raw_band_t *b = &sat->band[ch];
        if (!b->has_code && !b->has_phase)
            continue;
        int sys = sat->sys;
        int band_id = cfg->bands[sys][ch];
        int sat_idx = sat_entry ? uduc_antex_frequency_index(sat_entry, sys, band_id) : -1;
        int rec_idx = rec_entry ? uduc_antex_frequency_index(rec_entry, sys, band_id) : -1;
        int sat_ok = sat_entry && sat_idx >= 0;
        int rec_ok = rec_entry && rec_idx >= 0;
        if (sat_ok)
            ++s->ant_sat_match;
        else {
            ++s->ant_sat_miss;
            unsigned int bit = 1u << (band_id & 31);
            if (s->cfg->verbose >= 2 && !(s->ant_sat_warned[sat->key] & bit)) {
                s->ant_sat_warned[sat->key] |= bit;
                fprintf(stderr, "DBG atx sat missing %c%02d band=%d (zero correction)\n",
                        uduc_system_def(sys)->prefix, sat->prn, band_id);
            }
        }
        if (rec_ok)
            ++s->ant_rec_match;
        else {
            ++s->ant_rec_miss;
            unsigned int bit = 1u << (band_id & 31);
            if (s->cfg->verbose >= 2 && !(s->ant_rec_warned[sys] & bit)) {
                s->ant_rec_warned[sys] |= bit;
                fprintf(stderr, "DBG atx rec missing %s band=%d (zero correction)\n",
                        uduc_system_name(sys), band_id);
            }
        }
        if (!cfg->atx_missing_zero && (!sat_ok || !rec_ok)) {
            /* Strict mode: drop a band whose antenna calibration is missing
             * instead of applying a zero PCO/PCV. */
            sat->band[ch].has_code = 0;
            sat->band[ch].has_phase = 0;
            geom->ant_corr_m[ch] = 0.0;
            continue;
        }

        double sat_pco = 0.0, sat_pcv = 0.0;
        if (sat_ok) {
            const uduc_antex_freq_t *f = &sat_entry->freq[sat_idx];
            sat_pco = -(body[0] * f->pco_m[0] + body[1] * f->pco_m[1] +
                        body[2] * f->pco_m[2]);
            if (uduc_antex_pcv(f, sat_zen, sat_az, &sat_pcv) != 0)
                sat_pcv = 0.0;
        }
        double rec_pco = 0.0, rec_pcv = 0.0;
        if (rec_ok) {
            const uduc_antex_freq_t *f = &rec_entry->freq[rec_idx];
            rec_pco = -(neu[0] * f->pco_m[0] + neu[1] * f->pco_m[1] +
                        neu[2] * f->pco_m[2]);
            if (uduc_antex_pcv(f, rec_zen, rec_az, &rec_pcv) != 0)
                rec_pcv = 0.0;
        }
        double corr = rec_ecc + sat_pco + sat_pcv + rec_pco + rec_pcv;
        if (!isfinite(corr))
            corr = 0.0;
        geom->ant_corr_m[ch] = corr;
        if (b->has_code)
            sat->band[ch].code_obs_m -= corr;
        if (b->has_phase)
            sat->band[ch].phase_obs_m -= corr;
        if (s->cfg->verbose >= 3) {
            fprintf(stderr,
                    "DBG ant %c%02d ch=%d band=%d elev=%.1f ecef=%.9f %.9f %.9f "
                    "rec_ecc=%+.4f sat_pco=%+.4f sat_pcv=%+.4f rec_pco=%+.4f "
                    "rec_pcv=%+.4f total=%+.4f\n",
                    uduc_system_def(sys)->prefix, sat->prn, ch, band_id,
                    geom->elevation * 180.0 / UDUC_PI, geom->sat_pos[0], geom->sat_pos[1],
                    geom->sat_pos[2], rec_ecc, sat_pco, sat_pcv, rec_pco, rec_pcv, corr);
        }
    }
    (void)lat;
    (void)lon;
}

/* Carrier-phase wind-up correction (Wu et al. 1993), subtracted from phase_obs_m. */
static void apply_phase_windup(solver_t *s, double t_rx, double R[3][3], const double rot[3],
                               uduc_epoch_sat_t *sat, const sat_geom_t *geom) {
    double ez[3], ey[3], ex[3], dir[3], sun[3];
    double neg_rot[3] = {-rot[0], -rot[1], -rot[2]};
    unit3(neg_rot, ez);
    sun_ecef(t_rx, sun);
    for (int i = 0; i < 3; ++i)
        dir[i] = sun[i] - rot[i];
    unit3(dir, dir);
    cross3(ez, dir, ey);
    unit3(ey, ey);
    cross3(ey, ez, ex);

    double ek[3] = {-geom->los[0], -geom->los[1], -geom->los[2]};
    double exr[3] = {R[1][0], R[1][1], R[1][2]};     /* north */
    double eyr[3] = {-R[0][0], -R[0][1], -R[0][2]};  /* west  */
    double eks[3], ekr[3], ds[3], dr[3], drs[3];
    cross3(ek, ey, eks);
    cross3(ek, eyr, ekr);
    double ek_ex = dot3(ek, ex);
    double ek_exr = dot3(ek, exr);
    for (int i = 0; i < 3; ++i) {
        ds[i] = ex[i] - ek[i] * ek_ex - eks[i];
        dr[i] = exr[i] - ek[i] * ek_exr + ekr[i];
    }
    double nds = norm3(ds), ndr = norm3(dr);
    if (!(nds > 1.0e-9 && ndr > 1.0e-9))
        return;
    double cosp = fmax(-1.0, fmin(1.0, dot3(ds, dr) / (nds * ndr)));
    double ph = acos(cosp) / (2.0 * UDUC_PI);
    cross3(ds, dr, drs);
    if (dot3(ek, drs) < 0.0)
        ph = -ph;
    double phw = ph + floor(s->sat_phw[sat->key] - ph + 0.5);
    s->sat_phw[sat->key] = phw;
    for (int ch = 0; ch < sat->nband; ++ch) {
        if (sat->band[ch].has_phase)
            sat->band[ch].phase_obs_m -= phw * sat->band[ch].lambda_m;
    }
}

/* Light-time iteration using a receiver clock guess (seconds). */
static int compute_geometry(solver_t *s, double t_rx, const double rec[3], double clock_guess_s,
                            uduc_epoch_sat_t *sat, sat_geom_t *geom) {
    const uduc_raw_band_t *seed = NULL;
    for (int ch = 0; ch < sat->nband; ++ch) {
        if (sat->band[ch].has_code && sat->band[ch].has_phase) {
            seed = &sat->band[ch];
            break;
        }
    }
    if (!seed)
        return -1;

    /* Broadcast health screening is done once per satellite and epoch at the
     * approximate transmit time.  A missing navigation record (-1) is not a
     * rejection: precise products remain usable without an ephemeris match. */
    double t_tx = t_rx - seed->code_obs_m / UDUC_C;
    if (s->cfg->nav_health_check) {
        int health = uduc_nav_health(s->products, sat->key, t_tx);
        if (health > 0) {
            if (s->cfg->verbose >= 2)
                fprintf(stderr, "DBG health reject %c%02d health=%d t_rx=%.3f\n",
                        uduc_system_def(sat->sys)->prefix, sat->prn, health, t_rx);
            ++s->nav_health_rejected;
            return -1;
        }
    }
    /* Count satellites that actually need the broadcast fallback. */
    {
        double p[3], v[3], ck_s = 0.0;
        int precise = uduc_product_orbit_vel(s->products, sat->key, t_tx, p, v) == 0 &&
                      uduc_product_clock(s->products, sat->key, t_tx, &ck_s) == 0;
        if (!precise) {
            if (s->cfg->verbose >= 2)
                fprintf(stderr, "DBG fallback %c%02d t_rx=%.3f t_tx=%.6f\n",
                        uduc_system_def(sat->sys)->prefix, sat->prn, t_rx, t_tx);
            if (!s->cfg->nav_fallback)
                return -1;
            int health = 0;
            if (uduc_nav_orbit_vel(s->products, sat->key, t_tx, p, v, &health) != 0)
                return -1;
            if (uduc_nav_clock(s->products, sat->key, t_tx, &ck_s) != 0)
                return -1;
            ++s->nav_fallback_sats;
        }
    }
    double travel = 0.0;
    for (int iter = 0; iter < 5; ++iter) {
        double pos[3], vel[3], clk_s;
        int used_nav = 0;
        if (satellite_state(s, sat->key, t_tx, pos, vel, &clk_s, &used_nav) != 0)
            return -1;
        double dx[3] = {pos[0] - rec[0], pos[1] - rec[1], pos[2] - rec[2]};
        double rho0 = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
        double rot[3];
        rotate_satellite(pos, rho0 / UDUC_C, rot);
        double d[3] = {rot[0] - rec[0], rot[1] - rec[1], rot[2] - rec[2]};
        double rho = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if (!isfinite(rho) || rho <= 0.0)
            return -1;
        travel = rho / UDUC_C;
        double next = t_rx - clock_guess_s - travel;
        if (fabs(next - t_tx) < 1.0e-10) {
            t_tx = next;
            break;
        }
        t_tx = next;
    }

    double pos[3], vel[3], clk_s;
    int used_nav = 0;
    if (satellite_state(s, sat->key, t_tx, pos, vel, &clk_s, &used_nav) != 0)
        return -1;
    double dx0[3] = {pos[0] - rec[0], pos[1] - rec[1], pos[2] - rec[2]};
    double rho0 = sqrt(dx0[0] * dx0[0] + dx0[1] * dx0[1] + dx0[2] * dx0[2]);
    double rot[3];
    rotate_satellite(pos, rho0 / UDUC_C, rot);
    double d[3] = {rot[0] - rec[0], rot[1] - rec[1], rot[2] - rec[2]};
    double rho = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (!isfinite(rho) || rho <= 0.0)
        return -1;

    double lat, lon, height;
    ecef_to_geodetic(rec, &lat, &lon, &height);
    double R[3][3];
    enu_matrix(lat, lon, R);
    double east = R[0][0] * d[0] + R[0][1] * d[1] + R[0][2] * d[2];
    double north = R[1][0] * d[0] + R[1][1] * d[1] + R[1][2] * d[2];
    double up = R[2][0] * d[0] + R[2][1] * d[1] + R[2][2] * d[2];
    double up_unit = up / rho;
    if (up_unit > 1.0)
        up_unit = 1.0;
    if (up_unit < -1.0)
        up_unit = -1.0;
    double el = asin(up_unit);
    double az = atan2(east, north);
    if (az < 0.0)
        az += 2.0 * UDUC_PI;
    double sin_el = sin(el);
    double hydro_m, wet_map, wet_zen;
    troposphere(lat, height, sin_el, &hydro_m, &wet_map, &wet_zen);

    memset(geom, 0, sizeof(*geom));
    geom->valid = 1;
    geom->key = sat->key;
    geom->sys = sat->sys;
    geom->prn = sat->prn;
    for (int axis = 0; axis < 3; ++axis) {
        geom->sat_pos[axis] = rot[axis];
        geom->los[axis] = d[axis] / rho;
        geom->dpos[axis] = -geom->los[axis];
    }
    geom->sat_clk_s = clk_s;
    geom->rho = rho;
    geom->elevation = el;
    geom->azimuth = az;
    geom->hydro_m = hydro_m;
    geom->wet_map = wet_map;
    geom->sin_el = sin_el;
    apply_antenna_corrections(s, t_rx, rec, lat, lon, R, rot, sat, geom);
    apply_phase_windup(s, t_rx, R, rot, sat, geom);
    if (sat->sys == UDUC_SYS_GPS && s->products && s->products->n_osb == 0) {
        double tgd_s = 0.0;
        if (uduc_nav_tgd(s->products, sat->key, t_rx, &tgd_s) == 0) {
            const double f1_hz = 1575.42e6;
            for (int ch = 0; ch < sat->nband; ++ch) {
                uduc_raw_band_t *b = &sat->band[ch];
                if (b->has_code && b->freq_hz > 0.0) {
                    double scale = (f1_hz / b->freq_hz) * (f1_hz / b->freq_hz);
                    b->code_obs_m -= scale * UDUC_C * tgd_s;
                }
            }
        }
    }
    return 0;
}

/* Rough receiver clock (seconds) from code pseudoranges with the current
 * position; enough to keep the light-time iteration at sub-millimetre level. */
static double estimate_clock_guess(solver_t *s, double t_rx, const double rec[3],
                                   uduc_epoch_sat_t sats[UDUC_MAX_SATS], int ref_only) {
    double values[UDUC_MAX_SATS * UDUC_MAX_BANDS];
    int count = 0;
    double lat, lon, height;
    ecef_to_geodetic(rec, &lat, &lon, &height);
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        const uduc_epoch_sat_t *sat = &sats[key];
        if (!sat->valid || sat->nvalid == 0)
            continue;
        if (ref_only && sat->sys != s->ref_sys)
            continue;
        const uduc_raw_band_t *seed = NULL;
        for (int ch = 0; ch < sat->nband; ++ch) {
            if (sat->band[ch].has_code && sat->band[ch].has_phase) {
                seed = &sat->band[ch];
                break;
            }
        }
        if (!seed)
            continue;
        double t_tx = t_rx - seed->code_obs_m / UDUC_C;
        if (s->cfg->nav_health_check && uduc_nav_health(s->products, key, t_tx) > 0)
            continue;
        double pos[3], vel[3], clk_s;
        int used_nav = 0;
        if (satellite_state(s, key, t_tx, pos, vel, &clk_s, &used_nav) != 0)
            continue;
        double dx[3] = {pos[0] - rec[0], pos[1] - rec[1], pos[2] - rec[2]};
        double rho0 = sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
        double rot[3];
        rotate_satellite(pos, rho0 / UDUC_C, rot);
        double d[3] = {rot[0] - rec[0], rot[1] - rec[1], rot[2] - rec[2]};
        double rho = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        if (!isfinite(rho) || rho <= 0.0)
            continue;
        double el_sin = 0.0;
        double R[3][3];
        enu_matrix(lat, lon, R);
        el_sin = (R[2][0] * d[0] + R[2][1] * d[1] + R[2][2] * d[2]) / rho;
        if (el_sin < sin(s->cfg->min_elev_deg * UDUC_PI / 180.0))
            continue;
        values[count++] = (seed->code_obs_m - rho + UDUC_C * clk_s) / UDUC_C;
    }
    if (count == 0 && ref_only)
        return estimate_clock_guess(s, t_rx, rec, sats, 0);
    if (count == 0)
        return 0.0;
    return uduc_median(values, count);
}

/* Refined a-priori clock (metres) using the code model and geometry. */
static double estimate_clock_refined(solver_t *s, uduc_epoch_sat_t sats[UDUC_MAX_SATS],
                                     const sat_geom_t geom[UDUC_MAX_SATS], int ref_only) {
    double values[UDUC_MAX_SATS * UDUC_MAX_BANDS];
    int count = 0;
    double zwd = prior_state(s, s->filter.slot_zwd);
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        if (!geom[key].valid)
            continue;
        if (ref_only && geom[key].sys != s->ref_sys)
            continue;
        const uduc_epoch_sat_t *sat = &sats[key];
        for (int ch = 0; ch < sat->nband; ++ch) {
            const uduc_raw_band_t *b = &sat->band[ch];
            if (!b->has_code || !b->has_phase)
                continue;
            double model_no_clock =
                geom[key].rho + geom[key].hydro_m + geom[key].wet_map * zwd -
                UDUC_C * geom[key].sat_clk_s;
            values[count++] = b->code_obs_m - model_no_clock;
            break; /* the first band is sufficient for a clock pre-estimate */
        }
    }
    if (count == 0 && ref_only)
        return estimate_clock_refined(s, sats, geom, 0);
    if (count == 0)
        return 0.0;
    return uduc_median(values, count);
}

/* ------------------------------------------------------------------------- */
/* Cycle-slip detection and tracking                                         */
/* ------------------------------------------------------------------------- */

static void detect_slips(solver_t *s, double t_rx, double dt_epoch,
                         uduc_epoch_sat_t sats[UDUC_MAX_SATS],
                         uduc_track_t tracks[UDUC_MAX_SATS][UDUC_MAX_BANDS]) {
    const uduc_config_t *cfg = s->cfg;
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        uduc_epoch_sat_t *sat = &sats[key];
        if (!sat->valid)
            continue;
        for (int ch = 0; ch < sat->nband; ++ch) {
            uduc_raw_band_t *b = &sat->band[ch];
            b->slip = 0;
            b->new_arc = 0;
            b->iono_reset = 0;
            if (!b->has_code || !b->has_phase)
                continue;
            const uduc_track_t *tr = &tracks[key][ch];
            if (!tr->valid) {
                b->new_arc = 1;
                continue;
            }
            double dt = t_rx - tr->t;
            if (dt > cfg->arc_gap_sec + 1.0e-6)
                b->new_arc = 1;
            if (tr->code_idx != b->code_idx || tr->phase_idx != b->phase_idx ||
                fabs(tr->freq_hz - b->freq_hz) > 1.0e-3) {
                b->new_arc = 1;
                b->slip = 1;
                if (cfg->verbose >= 2)
                    printf("  slip %c%02d ch=%d signal-change -> new arc\n",
                           uduc_system_def(sat->sys)->prefix, sat->prn, ch);
            }
            if (cfg->use_lli && (b->lli & 3)) {
                b->slip = 1;
                if (cfg->verbose >= 2)
                    printf("  slip %c%02d ch=%d LLI=%u\n", uduc_system_def(sat->sys)->prefix,
                           sat->prn, ch, (unsigned)(b->lli & 3));
            }
        }
    }

    /* Doppler/time-differenced carrier check, grouped by system and band. */
    doppler_candidate_t candidates[UDUC_MAX_SATS * UDUC_MAX_BANDS];
    int ncand = 0;
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        uduc_epoch_sat_t *sat = &sats[key];
        if (!sat->valid)
            continue;
        for (int ch = 0; ch < sat->nband; ++ch) {
            uduc_raw_band_t *b = &sat->band[ch];
            if (!b->has_code || !b->has_phase || !b->has_doppler || b->new_arc || b->slip)
                continue;
            const uduc_track_t *tr = &tracks[key][ch];
            if (!tr->valid || !tr->has_doppler)
                continue;
            double dt = t_rx - tr->t;
            if (dt <= 0.0 || dt > cfg->arc_gap_sec + 1.0e-6)
                continue;
            if (fabs(dt - dt_epoch) > 1.0e-6)
                continue; /* compare only observations over the same interval */
            double phase_delta = (b->raw_phase_m - tr->raw_phase_m) / b->lambda_m;
            double doppler_integral = 0.5 * (b->raw_doppler_hz + tr->raw_doppler_hz) * dt;
            if (!isfinite(phase_delta) || !isfinite(doppler_integral))
                continue;
            candidates[ncand++] = (doppler_candidate_t){
                key, sat->sys, ch, {phase_delta + doppler_integral, phase_delta - doppler_integral}};
        }
    }
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        for (int ch = 0; ch < UDUC_MAX_BANDS; ++ch) {
            int idx[UDUC_MAX_SATS];
            int n = 0;
            for (int i = 0; i < ncand; ++i) {
                if (candidates[i].sys == sys && candidates[i].ch == ch)
                    idx[n++] = i;
            }
            if (n < 3)
                continue;

            /* Remove the common clock change before comparing sign conventions. */
            double median[2], spread[2], values[UDUC_MAX_SATS];
            for (int sign = 0; sign < 2; ++sign) {
                for (int i = 0; i < n; ++i)
                    values[i] = candidates[idx[i]].residual[sign];
                median[sign] = uduc_median(values, n);
                for (int i = 0; i < n; ++i)
                    values[i] = fabs(candidates[idx[i]].residual[sign] - median[sign]);
                spread[sign] = uduc_median(values, n);
            }
            int sign = 0;
            if (spread[0] > cfg->doppler_slip_cycles) {
                if (spread[1] > cfg->doppler_slip_cycles) {
                    ++s->doppler_unusable_groups;
                    continue;
                }
                sign = 1;
                ++s->doppler_reversed_groups;
            }
            for (int i = 0; i < n; ++i) {
                const doppler_candidate_t *c = &candidates[idx[i]];
                double deviation = c->residual[sign] - median[sign];
                if (fabs(deviation) > cfg->doppler_slip_cycles) {
                    sats[c->key].band[c->ch].slip = 1;
                    if (cfg->verbose >= 2)
                        printf("  slip %c%02d ch=%d doppler dev=%.2f cycles (thr %.2f)\n",
                               uduc_system_def(sats[c->key].sys)->prefix, sats[c->key].prn, c->ch,
                               deviation, cfg->doppler_slip_cycles);
                }
            }
        }
    }

    /* Geometry-free phase combination for every available band pair. */
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        uduc_epoch_sat_t *sat = &sats[key];
        if (!sat->valid)
            continue;
        for (int a = 0; a < sat->nband; ++a) {
            uduc_raw_band_t *ba = &sat->band[a];
            if (!ba->has_code || !ba->has_phase || ba->new_arc)
                continue;
            const uduc_track_t *ta = &tracks[key][a];
            if (!ta->valid)
                continue;
            double dta = t_rx - ta->t;
            if (dta <= 0.0 || dta > cfg->arc_gap_sec + 1.0e-6)
                continue;
            for (int b = a + 1; b < sat->nband; ++b) {
                uduc_raw_band_t *bb = &sat->band[b];
                if (!bb->has_code || !bb->has_phase || bb->new_arc)
                    continue;
                const uduc_track_t *tb = &tracks[key][b];
                if (!tb->valid)
                    continue;
                double dtb = t_rx - tb->t;
                if (dtb <= 0.0 || fabs(dtb - dta) > 1.0e-6)
                    continue;
                double gf_now = ba->raw_phase_m - bb->raw_phase_m;
                double gf_prev = ta->raw_phase_m - tb->raw_phase_m;
                if (fabs(gf_now - gf_prev) > cfg->gf_slip_m) {
                    /* The GF jump cannot identify which band slipped. */
                    ba->slip = 1;
                    bb->slip = 1;
                    if (cfg->verbose >= 2)
                        printf("  slip %c%02d ch=%d,%d GF jump=%+.4f m (thr %.4f)\n",
                               uduc_system_def(sat->sys)->prefix, sat->prn, a, b,
                               gf_now - gf_prev, cfg->gf_slip_m);
                }
            }
        }
    }

    if (cfg->reset_iono_on_slip) {
        for (int key = 0; key < UDUC_MAX_SATS; ++key) {
            uduc_epoch_sat_t *sat = &sats[key];
            if (!sat->valid)
                continue;
            for (int ch = 0; ch < sat->nband; ++ch)
                if (sat->band[ch].slip)
                    sat->band[ch].iono_reset = 1;
        }
    }
}

static void update_tracks(double t_rx, uduc_epoch_sat_t sats[UDUC_MAX_SATS],
                          uduc_track_t tracks[UDUC_MAX_SATS][UDUC_MAX_BANDS]) {
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        uduc_epoch_sat_t *sat = &sats[key];
        if (!sat->valid)
            continue;
        for (int ch = 0; ch < sat->nband; ++ch) {
            const uduc_raw_band_t *b = &sat->band[ch];
            if (!b->has_code || !b->has_phase)
                continue;
            uduc_track_t *tr = &tracks[key][ch];
            tr->valid = 1;
            tr->t = t_rx;
            tr->raw_phase_m = b->raw_phase_m;
            tr->has_doppler = b->has_doppler;
            tr->raw_doppler_hz = b->raw_doppler_hz;
            tr->code_idx = b->code_idx;
            tr->phase_idx = b->phase_idx;
            tr->freq_hz = b->freq_hz;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* State synchronization                                                     */
/* ------------------------------------------------------------------------- */

static int prepare_gim(solver_t *s, double t_rx, const double rec[3],
                       uduc_epoch_sat_t *sat, sat_geom_t *geom) {
    int direct = sat->nband == 1;
    if (!s->cfg->use_gim_iono || !s->products->gim.valid)
        return direct ? -1 : 0;

    /* Derive f0 from an available band, also when band 0 is missing or FDMA. */
    double f0 = 0.0;
    for (int ch = 0; ch < sat->nband; ++ch) {
        const uduc_raw_band_t *band = &sat->band[ch];
        if (band->has_code && band->has_phase) {
            f0 = band->freq_hz * sqrt(band->gamma);
            break;
        }
    }
    if (uduc_gim_slant_delay(s->products, t_rx, rec, geom->los, f0,
                             &geom->gim_delay_m, NULL) != 0) {
        ++s->gim_missing;
        return direct ? -1 : 0;
    }
    geom->has_gim_delay = 1;
    if (direct) {
        sat->band[0].code_obs_m -= geom->gim_delay_m;
        sat->band[0].phase_obs_m += geom->gim_delay_m;
        ++s->gim_corrected;
    }
    return 0;
}

static int sync_iono(solver_t *s, double t_rx, const uduc_epoch_sat_t *sat) {
    const uduc_config_t *cfg = s->cfg;
    int key = sat->key;
    if (s->filter.slot_ion[key] < 0) {
        int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_IONO, sat->sys, key, -1);
        if (slot < 0)
            return -1;
        s->filter.slot_ion[key] = slot;
    }
    int slot = s->filter.slot_ion[key];
    int reset = !s->filter.is_active[slot];
    if (s->iono_seen[key] && t_rx - s->iono_time[key] > cfg->iono_reset_gap_sec + 1.0e-6)
        reset = 1;
    for (int ch = 0; ch < sat->nband; ++ch) {
        const uduc_raw_band_t *b = &sat->band[ch];
        if (!b->has_code || !b->has_phase)
            continue;
        if (b->iono_reset)
            reset = 1;
        if (cfg->reset_iono_on_slip && b->slip)
            reset = 1;
    }
    if (!reset)
        return 0;

    /* Initialize from the geometry-free code pair. GIM enters separately
     * as a measurement, so its uncertainty is applied only once per epoch. */
    double mean = 0.0;
    double var = cfg->iono_init_sigma_m * cfg->iono_init_sigma_m;
    double seed = 0.0;
    int have_seed = 0;
    double best_delta = 0.0;
    for (int a = 0; a < sat->nband; ++a) {
        const uduc_raw_band_t *ba = &sat->band[a];
        if (!ba->has_code || !ba->has_phase)
            continue;
        double pa = ba->code_obs_m - ifb_value(s, sat->sys, a);
        for (int b = a + 1; b < sat->nband; ++b) {
            const uduc_raw_band_t *bb = &sat->band[b];
            if (!bb->has_code || !bb->has_phase)
                continue;
            double delta = bb->gamma - ba->gamma;
            if (fabs(delta) <= fabs(best_delta) + 1.0e-12)
                continue;
            double pb = bb->code_obs_m - ifb_value(s, sat->sys, b);
            seed = (pb - pa) / delta;
            best_delta = delta;
            have_seed = 1;
        }
    }
    if (have_seed) {
        mean = seed;
    } else if (s->filter.is_active[slot]) {
        /* A temporarily missing band leaves no code pair for initialization. */
        mean = s->filter.x[slot];
    }
    uduc_filter_activate(&s->filter, slot, mean, var);
    s->iono_need_gim[key] = 1;
    return 0;
}

static int sync_ambiguity(solver_t *s, const uduc_epoch_sat_t *sat) {
    const uduc_config_t *cfg = s->cfg;
    int key = sat->key;
    double iono_slot = prior_state(s, s->filter.slot_ion[key]);
    for (int ch = 0; ch < sat->nband; ++ch) {
        const uduc_raw_band_t *b = &sat->band[ch];
        if (!b->has_code || !b->has_phase)
            continue;
        if (s->filter.slot_amb[key][ch] < 0) {
            int slot = uduc_filter_new_slot(&s->filter, UDUC_STATE_AMB, sat->sys, key, ch);
            if (slot < 0)
                return -1;
            s->filter.slot_amb[key][ch] = slot;
        }
        int slot = s->filter.slot_amb[key][ch];
        if (!s->filter.is_active[slot] || b->new_arc || b->slip) {
            double ifb = ifb_value(s, sat->sys, ch);
            double value =
                b->phase_obs_m - b->code_obs_m + 2.0 * b->gamma * iono_slot + ifb;
            uduc_filter_activate(&s->filter, slot, value,
                                 cfg->amb_init_sigma_m * cfg->amb_init_sigma_m);
        }
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Measurement rows                                                          */
/* ------------------------------------------------------------------------- */

static int add_row(solver_t *s, const uduc_epoch_sat_t *sat, const sat_geom_t *geom, int ch,
                   int phase) {
    const uduc_raw_band_t *b = &sat->band[ch];
    if (!b->has_code || !b->has_phase)
        return 0;
    int hslot[UDUC_MAX_ROW_SLOTS];
    double hval[UDUC_MAX_ROW_SLOTS];
    int hcount = 0;

    for (int axis = 0; axis < 3; ++axis) {
        int slot = s->filter.slot_pos[axis];
        if (slot < 0)
            return 0;
        hslot[hcount] = slot;
        hval[hcount++] = geom->dpos[axis];
    }
    hslot[hcount] = s->filter.slot_clock;
    hval[hcount++] = 1.0;
    if (geom->sys != s->ref_sys) {
        int slot = s->filter.slot_isb[geom->sys];
        if (slot >= 0) {
            hslot[hcount] = slot;
            hval[hcount++] = 1.0;
        }
    }
    int bds_second = is_bds_second_non_geo(geom->sys, geom->prn);
    if (bds_second) {
        int slot = s->filter.slot_bds_delta;
        if (slot >= 0) {
            hslot[hcount] = slot;
            hval[hcount++] = 1.0;
        }
    }
    hslot[hcount] = s->filter.slot_zwd;
    hval[hcount++] = geom->wet_map;
    if (!phase) {
        int slot = s->filter.slot_ifb[geom->sys][ch];
        if (slot >= 0) {
            hslot[hcount] = slot;
            hval[hcount++] = 1.0;
        }
    }
    int iono_slot = s->filter.slot_ion[geom->key];
    if (iono_slot >= 0) {
        hslot[hcount] = iono_slot;
        hval[hcount++] = b->gamma * (phase ? -1.0 : 1.0);
    }
    int amb_slot = -1;
    if (phase) {
        amb_slot = s->filter.slot_amb[geom->key][ch];
        hslot[hcount] = amb_slot;
        hval[hcount++] = 1.0;
    }

    double isb = geom->sys != s->ref_sys ? prior_state(s, s->filter.slot_isb[geom->sys]) : 0.0;
    double bds_delta = bds_second ? prior_state(s, s->filter.slot_bds_delta) : 0.0;
    double ifb = ifb_value(s, geom->sys, ch);
    double iono = prior_state(s, iono_slot);
    double amb = phase ? prior_state(s, amb_slot) : 0.0;
    double common = geom->rho + geom->hydro_m - UDUC_C * geom->sat_clk_s +
                    prior_state(s, s->filter.slot_clock) + isb + bds_delta +
                    geom->wet_map * prior_state(s, s->filter.slot_zwd);
    double model = common + (phase ? (-b->gamma * iono + amb) : (b->gamma * iono + ifb));
    double obs = phase ? b->phase_obs_m : b->code_obs_m;
    double residual = obs - model;

    double sin_el = geom->sin_el;
    if (sin_el < 0.05)
        sin_el = 0.05;
    double factor = 1.0 / sin_el;
    if (geom->sys == UDUC_SYS_BDS)
        factor *= 2.0;
    double sigma = phase ? s->cfg->phase_sigma_m : s->cfg->code_sigma_m;
    double variance = sigma * sigma * factor * factor;

    if (s->cfg->verbose >= 2) {
        double hdx = 0.0;
        for (int k = 0; k < hcount; ++k)
            hdx += hval[k] * s->filter.dx[hslot[k]];
        printf("  row %c%02d ch=%d %s code=%s/%s res=%+.4f innov=%+.4f iono=%+.3f amb=%+.3f\n",
               uduc_system_def(geom->sys)->prefix, geom->prn, ch, phase ? "L" : "C", b->code,
               b->phase, residual, residual - hdx, iono, amb);
    }
    int accepted = uduc_filter_update_row(&s->filter, hslot, hval, hcount, residual, variance,
                                          s->cfg->gate_sigma);
    if (accepted) {
        if (phase)
            ++s->phase_rows;
        else
            ++s->code_rows;
    } else {
        ++s->rejected_rows;
    }
    return accepted;
}

/* ------------------------------------------------------------------------- */
/* Output helpers                                                            */
/* ------------------------------------------------------------------------- */

static void write_csv_header(FILE *out) {
    fprintf(out,
            "gps_week,gps_sow,year,month,day,hour,minute,second,flag,x,y,z,lat_deg,lon_deg,"
            "height_m,clock_m,isb_gal_m,isb_bds_m,isb_glo_m,bds_delta_m,zwd_m,n_sat,n_code,n_phase,n_rejected,n_slip,"
            "sig_x_m,sig_y_m,sig_z_m,sig_e_m,sig_n_m,sig_u_m,dx_ref_m,dy_ref_m,dz_ref_m,"
            "de_m,dn_ref_m,du_ref_m,err_3d_m,err_h_m,err_u_m\n");
}

static int is_csv_output(const char *path) {
    const char *ext = strrchr(path, '.');
    return ext && strlen(ext) == 4 && tolower((unsigned char)ext[1]) == 'c' &&
           tolower((unsigned char)ext[2]) == 's' && tolower((unsigned char)ext[3]) == 'v';
}

static void write_pos_input(FILE *out, const char *path) {
    if (!path[0])
        return;
    const char *name = path;
    for (const char *p = path; *p; ++p)
        if (*p == '/' || *p == '\\')
            name = p + 1;
    fprintf(out, "%% inp file  : %s\n", name);
}

static void write_pos_obs_time(FILE *out, const char *label, double gps_time, int known) {
    char stamp[64] = "";
    if (known) {
        double t = round(gps_time * 10.0) / 10.0;
        int week = (int)floor(t / 604800.0);
        int y, m, d, h, min;
        double sec;
        uduc_gps_to_calendar(t, &y, &m, &d, &h, &min, &sec);
        snprintf(stamp, sizeof(stamp), "%04d/%02d/%02d %02d:%02d:%04.1f GPST (week%d %.1fs)",
                 y, m, d, h, min, sec, week, t - week * 604800.0);
    }
    /* Keep both header slots fixed-width for the update after the last epoch. */
    fprintf(out, "%% obs %-5s : %-52.52s\n", label, stamp);
}

static int write_pos_header(FILE *out, const uduc_config_t *cfg, fpos_t *obs_times,
                            int used_snx, const double ref_xyz[3]) {
    fprintf(out, "%% program   : UDUC PPP\n");
    write_pos_input(out, cfg->obs_path);
    write_pos_input(out, cfg->sp3_path);
    write_pos_input(out, cfg->clk_path);
    write_pos_input(out, cfg->nav_path);
    write_pos_input(out, cfg->atx_path);
    write_pos_input(out, cfg->osb_path);
    if (cfg->use_gim_iono)
        write_pos_input(out, cfg->gim_path);
    if (used_snx)
        write_pos_input(out, cfg->snx_path);
    int seekable = fgetpos(out, obs_times) == 0;
    if (seekable) {
        write_pos_obs_time(out, "start", 0.0, 0);
        write_pos_obs_time(out, "end", 0.0, 0);
    }
    int single = 0, multi = 0;
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        if (!cfg->sys_enable[sys])
            continue;
        single |= cfg->nbands[sys] == 1;
        multi |= cfg->nbands[sys] > 1;
    }
    fprintf(out, "%% pos mode  : PPP Static (float)\n"
                 "%% elev mask : %.1f deg\n"
                 "%% ionos opt : %s%s%s\n"
                 "%% tropo opt : Saastamoinen ZHD, estimated ZWD\n"
                 "%% ephemeris : %s\n"
                 "%% navi sys  :",
            cfg->min_elev_deg, single ? "GIM correction" : "", single && multi ? ", " : "",
            multi ? (cfg->use_gim_iono && cfg->gim_path[0]
                         ? "Uncombined with GIM constraints" : "Uncombined estimation") : "",
            cfg->nav_fallback ? "Precise with broadcast fallback" : "Precise");
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys)
        if (cfg->sys_enable[sys])
            fprintf(out, " %s", uduc_system_name(sys));
    fputc('\n', out);
    if (ref_xyz)
        fprintf(out, "%% ENU reference ECEF (m) : %.4f %.4f %.4f\n",
                ref_xyz[0], ref_xyz[1], ref_xyz[2]);
    fprintf(out, "%%\n"
                 "%% (x/y/z-ecef in product reference frame,Q=6:ppp,ns=# of satellites)\n"
                 "%%  GPST                 %14s %14s %14s %3s %3s %8s %8s %8s %8s %8s %8s %8s %8s %8s %6s %6s\n",
            "x-ecef(m)", "y-ecef(m)", "z-ecef(m)", "Q", "ns", "sdx(m)", "sdy(m)", "sdz(m)",
            "sdxy(m)", "sdyz(m)", "sdzx(m)", "E(m)", "N(m)", "U(m)", "age(s)", "ratio");
    return seekable;
}

static void write_pos_row(FILE *out, double gps_time, const double xyz[3],
                          const double sig[3], int ns, const uduc_filter_t *filter,
                          const double enu[3]) {
    int y, m, d, h, min;
    double sec;
    uduc_gps_to_calendar(round(gps_time * 1000.0) / 1000.0, &y, &m, &d, &h, &min, &sec);

    /* RTKLIB reports the signed square root of each cross covariance. */
    double cross[3];
    for (int i = 0; i < 3; ++i) {
        int a = filter->slot_pos[i];
        int b = filter->slot_pos[(i + 1) % 3];
        double cov = filter->P[(size_t)a * UDUC_MAX_SLOTS + b];
        cross[i] = copysign(sqrt(fabs(cov)), cov);
    }
    fprintf(out,
            "%04d/%02d/%02d %02d:%02d:%06.3f %14.4f %14.4f %14.4f %3d %3d "
            "%8.4f %8.4f %8.4f %8.4f %8.4f %8.4f",
            y, m, d, h, min, sec, xyz[0], xyz[1], xyz[2], 6, ns,
            sig[0], sig[1], sig[2], cross[0], cross[1], cross[2]);
    if (enu)
        fprintf(out, " %8.4f %8.4f %8.4f", enu[0], enu[1], enu[2]);
    else
        fprintf(out, " %8s %8s %8s", "", "", "");
    fprintf(out, " %6.2f %6.1f\n", 0.0, 0.0);
}

static void compute_enu_error(const double dxyz[3], double lat, double lon, double enu[3]) {
    double R[3][3];
    enu_matrix(lat, lon, R);
    for (int i = 0; i < 3; ++i)
        enu[i] = R[i][0] * dxyz[0] + R[i][1] * dxyz[1] + R[i][2] * dxyz[2];
}

/* ------------------------------------------------------------------------- */
/* Solver entry point                                                        */
/* ------------------------------------------------------------------------- */

int uduc_solve(const uduc_config_t *cfg, FILE *output, uduc_summary_t *summary) {
    solver_t solver;
    memset(&solver, 0, sizeof(solver));
    solver.cfg = cfg;
    if (summary)
        memset(summary, 0, sizeof(*summary));

    /* The configured reference system is only the clock datum.  If it is not
     * enabled, fall back to the first enabled constellation. */
    solver.ref_sys = cfg->ref_sys;
    if (solver.ref_sys < 0 || solver.ref_sys >= UDUC_MAX_SYSTEMS ||
        !cfg->sys_enable[solver.ref_sys]) {
        solver.ref_sys = -1;
        for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys)
            if (cfg->sys_enable[sys]) {
                solver.ref_sys = sys;
                break;
            }
    }
    if (cfg->verbose)
        printf("Clock reference system: %s\n", uduc_system_name(solver.ref_sys));

    uduc_products_t products;
    if (uduc_products_load(&products, cfg) != 0)
        return -1;
    solver.products = &products;

    uduc_rinex_t reader;
    if (uduc_rinex_open(&reader, cfg->obs_path) != 0) {
        uduc_products_free(&products);
        return -1;
    }
    snprintf(solver.rec_ant_type, sizeof(solver.rec_ant_type), "%s", reader.antenna_type);
    snprintf(solver.rec_ant_serial, sizeof(solver.rec_ant_serial), "%s", reader.antenna_serial);
    /* RINEX ANTENNA: DELTA H/E/N -> local NEU (N, E, U). */
    solver.rec_ecc_neu[0] = reader.antenna_delta_hen[2];
    solver.rec_ecc_neu[1] = reader.antenna_delta_hen[1];
    solver.rec_ecc_neu[2] = reader.antenna_delta_hen[0];
    double init_xyz[3] = {reader.approx_xyz[0], reader.approx_xyz[1], reader.approx_xyz[2]};
    if (init_xyz[0] == 0.0 && init_xyz[1] == 0.0 && init_xyz[2] == 0.0) {
        fprintf(stderr, "RINEX header has no usable APPROX POSITION XYZ\n");
        uduc_rinex_close(&reader);
        uduc_products_free(&products);
        return -1;
    }
    if (uduc_filter_init(&solver.filter) != 0) {
        fprintf(stderr, "Failed to allocate filter covariance\n");
        uduc_rinex_close(&reader);
        uduc_products_free(&products);
        return -1;
    }
    if (ensure_position(&solver, init_xyz) != 0 || ensure_zwd(&solver) != 0) {
        uduc_filter_free(&solver.filter);
        uduc_rinex_close(&reader);
        uduc_products_free(&products);
        return -1;
    }

    uduc_track_t tracks[UDUC_MAX_SATS][UDUC_MAX_BANDS];
    memset(tracks, 0, sizeof(tracks));
    uduc_epoch_sat_t sats[UDUC_MAX_SATS];
    sat_geom_t geom[UDUC_MAX_SATS];

    int csv_output = is_csv_output(cfg->out_path);
    int update_pos_times = 0;
    fpos_t pos_obs_times;
    if (output && csv_output)
        write_csv_header(output);

    int n_epochs = 0, n_used_epochs = 0;
    double first_obs_time = 0.0;
    double final_xyz[3] = {init_xyz[0], init_xyz[1], init_xyz[2]};
    double last_lat = 0.0, last_lon = 0.0, last_height = 0.0;
    double ref_err[3] = {0.0, 0.0, 0.0};
    double last_enu[3] = {0.0, 0.0, 0.0};
    double sum_sq_3d = 0.0, sum_sq_h = 0.0, sum_sq_u = 0.0;
    int have_ref = cfg->has_ref_xyz;
    double reference_xyz[3];
    memcpy(reference_xyz, cfg->ref_xyz, sizeof(reference_xyz));
    double ref_lat = 0.0, ref_lon = 0.0;

    for (;;) {
        double t_rx = 0.0;
        int flag = 0;
        int r = uduc_rinex_read_epoch(&reader, cfg, &products, &t_rx, &flag, sats);
        if (r == 0)
            break;
        if (r < 0) {
            fprintf(stderr, "Error while reading observation epoch near line %ld\n", reader.line_no);
            uduc_filter_free(&solver.filter);
            uduc_rinex_close(&reader);
            uduc_products_free(&products);
            return -1;
        }
        if (n_epochs++ == 0) {
            first_obs_time = t_rx;
            int used_snx = 0;
            if (cfg->snx_path[0]) {
                if (uduc_sinex_reference_xyz(cfg->snx_path, reader.site_code, t_rx,
                                              reference_xyz) == 0) {
                    have_ref = 1;
                    used_snx = 1;
                } else if (have_ref) {
                    fprintf(stderr, "Warning: falling back to configured ref_xyz.\n");
                } else {
                    uduc_filter_free(&solver.filter);
                    uduc_rinex_close(&reader);
                    uduc_products_free(&products);
                    return -1;
                }
            }
            if (have_ref) {
                double height;
                ecef_to_geodetic(reference_xyz, &ref_lat, &ref_lon, &height);
                if (cfg->verbose)
                    printf("ENU reference source: %s\n", used_snx ? cfg->snx_path : "ref_xyz");
            }
            if (output && !csv_output)
                update_pos_times = write_pos_header(output, cfg, &pos_obs_times, used_snx,
                                                     have_ref ? reference_xyz : NULL);
        }
        double dt_epoch = solver.have_last_time ? t_rx - solver.last_time : 0.0;
        if (dt_epoch < 0.0)
            dt_epoch = 0.0;

        detect_slips(&solver, t_rx, dt_epoch, sats, tracks);

        uduc_filter_begin_epoch(&solver.filter);
        if (dt_epoch > 0.0) {
            double sqrt_dt = sqrt(dt_epoch);
            for (int a = 0; a < solver.filter.nactive; ++a) {
                int slot = solver.filter.active[a];
                int type = solver.filter.info[slot].type;
                if (type == UDUC_STATE_ISB) {
                    double sig = cfg->isb_process_sigma_mpsqrt * sqrt_dt;
                    uduc_filter_add_process_noise(&solver.filter, slot, sig * sig);
                } else if (type == UDUC_STATE_BDS_DELTA) {
                    double sig = cfg->bds_delta_process_sigma_mpsqrt * sqrt_dt;
                    uduc_filter_add_process_noise(&solver.filter, slot, sig * sig);
                } else if (type == UDUC_STATE_ZWD) {
                    double sig = cfg->zwd_process_sigma_mpsqrt * sqrt_dt;
                    uduc_filter_add_process_noise(&solver.filter, slot, sig * sig);
                }
            }
        }

        double rec_mean[3], dr_tide[3], rec[3];
        receiver_xyz(&solver, rec_mean);
        solid_earth_tide_ecef(t_rx, rec_mean, dr_tide);
        for (int axis = 0; axis < 3; ++axis)
            rec[axis] = rec_mean[axis] + dr_tide[axis];
        double clock_guess = estimate_clock_guess(&solver, t_rx, rec, sats, 1);
        memset(geom, 0, sizeof(geom));
        int n_geom = 0;
        int constrain_iono[UDUC_MAX_SYSTEMS] = {0};
        for (int key = 0; key < UDUC_MAX_SATS; ++key) {
            uduc_epoch_sat_t *sat = &sats[key];
            if (!sat->valid || sat->nvalid == 0)
                continue;
            if (cfg->exclude_bds_geo && is_bds_geo(sat->sys, sat->prn))
                continue;
            if (compute_geometry(&solver, t_rx, rec, clock_guess, sat, &geom[key]) != 0)
                continue;
            double el_deg = geom[key].elevation * 180.0 / UDUC_PI;
            if (el_deg < cfg->min_elev_deg) {
                geom[key].valid = 0;
                continue;
            }
            if (prepare_gim(&solver, t_rx, rec, sat, &geom[key]) != 0) {
                geom[key].valid = 0;
                continue;
            }
            if (sat->nband > 1 && geom[key].has_gim_delay)
                constrain_iono[sat->sys] = 1;
            ++n_geom;
        }

        /* Slant ionosphere process noise scaled by thin-shell mapping function. */
        if (dt_epoch > 0.0) {
            double sqrt_dt = sqrt(dt_epoch);
            for (int a = 0; a < solver.filter.nactive; ++a) {
                int slot = solver.filter.active[a];
                if (solver.filter.info[slot].type != UDUC_STATE_IONO)
                    continue;
                int key = solver.filter.info[slot].key;
                double mf = 1.0;
                if (key >= 0 && key < UDUC_MAX_SATS && geom[key].valid) {
                    double c = (6371.0 / (6371.0 + 450.0)) * cos(geom[key].elevation);
                    double d = 1.0 - c * c;
                    mf = d > 0.01 ? 1.0 / sqrt(d) : 10.0;
                }
                double sig = cfg->iono_process_sigma_mpsqrt * mf * sqrt_dt;
                uduc_filter_add_process_noise(&solver.filter, slot, sig * sig);
            }
        }

        double clock_prior_m = estimate_clock_refined(&solver, sats, geom, 1);
        if (reset_clock(&solver, clock_prior_m) != 0) {
            fprintf(stderr, "Filter state limit exceeded\n");
            uduc_filter_free(&solver.filter);
            uduc_rinex_close(&reader);
            uduc_products_free(&products);
            return -1;
        }

        int state_ok = 1;
        for (int sys = 0; sys < UDUC_MAX_SYSTEMS && state_ok; ++sys) {
            /* An external slant delay fixes the ionosphere datum. Estimate
             * the receiver L2/L1 code bias that the free I states can absorb.
             * A common bias is not suitable for GLONASS FDMA. */
            if (constrain_iono[sys] && sys != UDUC_SYS_GLO)
                state_ok = ensure_ifb(&solver, sys, 1) == 0;
        }
        for (int key = 0; key < UDUC_MAX_SATS && state_ok; ++key) {
            const uduc_epoch_sat_t *sat = &sats[key];
            if (!geom[key].valid) {
                for (int ch = 0; ch < sat->nband; ++ch) {
                    if (sat->band[ch].new_arc || sat->band[ch].slip)
                        uduc_filter_deactivate(&solver.filter, solver.filter.slot_amb[key][ch]);
                }
                continue;
            }
            if (ensure_isb(&solver, sat->sys) != 0) {
                state_ok = 0;
                break;
            }
            if (is_bds_second_non_geo(sat->sys, sat->prn) && ensure_bds_delta(&solver) != 0) {
                state_ok = 0;
                break;
            }
            for (int ch = 2; ch < sat->nband; ++ch)
                if (ensure_ifb(&solver, sat->sys, ch) != 0) {
                    state_ok = 0;
                    break;
                }
            if (!state_ok)
                break;
            if (sat->nband > 1 && sync_iono(&solver, t_rx, sat) != 0) {
                state_ok = 0;
                break;
            }
            if (sync_ambiguity(&solver, sat) != 0) {
                state_ok = 0;
                break;
            }
            solver.iono_seen[key] = 1;
            solver.iono_time[key] = t_rx;
        }
        if (!state_ok) {
            fprintf(stderr, "Filter state limit exceeded\n");
            uduc_filter_free(&solver.filter);
            uduc_rinex_close(&reader);
            uduc_products_free(&products);
            return -1;
        }

        solver.code_rows = 0;
        solver.phase_rows = 0;
        solver.rejected_rows = 0;
        int n_slip = 0, n_sat_used = 0;
        for (int key = 0; key < UDUC_MAX_SATS; ++key) {
            if (!geom[key].valid)
                continue;
            const uduc_epoch_sat_t *sat = &sats[key];
            int rows_accepted = 0;
            for (int ch = 0; ch < sat->nband; ++ch) {
                const uduc_raw_band_t *b = &sat->band[ch];
                if (!b->has_code || !b->has_phase)
                    continue;
                if (b->slip)
                    ++n_slip;
                rows_accepted += add_row(&solver, sat, &geom[key], ch, 0);
                rows_accepted += add_row(&solver, sat, &geom[key], ch, 1);
            }
            if (rows_accepted > 0)
                ++n_sat_used;
            if (rows_accepted > 0 && sat->nband > 1 && geom[key].has_gim_delay &&
                solver.iono_need_gim[key]) {
                int slot = solver.filter.slot_ion[key];
                double h = 1.0;
                double residual = geom[key].gim_delay_m - prior_state(&solver, slot);
                double c = (6371.0 / (6371.0 + 450.0)) * cos(geom[key].elevation);
                double d = 1.0 - c * c;
                double mf = d > 0.01 ? 1.0 / sqrt(d) : 10.0;
                double sigma = cfg->gim_iono_sigma_m * mf;
                if (uduc_filter_update_row(&solver.filter, &slot, &h, 1, residual,
                                           sigma * sigma, cfg->gate_sigma)) {
                    ++solver.gim_constraints;
                    solver.iono_need_gim[key] = 0;
                } else {
                    ++solver.gim_rejected;
                }
            }
        }
        uduc_filter_commit(&solver.filter);
        update_tracks(t_rx, sats, tracks);
        solver.last_time = t_rx;
        solver.have_last_time = 1;
        if (solver.code_rows + solver.phase_rows == 0)
            continue;
        ++n_used_epochs;

        /* Solution and covariance after the epoch. */
        receiver_xyz(&solver, final_xyz);
        ecef_to_geodetic(final_xyz, &last_lat, &last_lon, &last_height);
        double lat_deg = last_lat * 180.0 / UDUC_PI;
        double lon_deg = last_lon * 180.0 / UDUC_PI;
        double R[3][3];
        enu_matrix(last_lat, last_lon, R);
        double sig_ecef[3];
        for (int axis = 0; axis < 3; ++axis) {
            int slot = solver.filter.slot_pos[axis];
            double v = uduc_filter_variance(&solver.filter, slot);
            sig_ecef[axis] = sqrt(v > 0.0 ? v : 0.0);
        }
        double sig_enu[3] = {0.0, 0.0, 0.0};
        for (int row = 0; row < 3; ++row) {
            double var = 0.0;
            for (int i = 0; i < 3; ++i) {
                int si = solver.filter.slot_pos[i];
                for (int j = 0; j < 3; ++j) {
                    int sj = solver.filter.slot_pos[j];
                    double cov = solver.filter.P[(size_t)si * UDUC_MAX_SLOTS + sj];
                    var += R[row][i] * cov * R[row][j];
                }
            }
            sig_enu[row] = sqrt(var > 0.0 ? var : 0.0);
        }

        double dx_ref = 0.0, dy_ref = 0.0, dz_ref = 0.0;
        double enu[3] = {0.0, 0.0, 0.0};
        double err_3d = 0.0, err_h = 0.0, err_u = 0.0;
        if (have_ref) {
            double dxyz[3] = {final_xyz[0] - reference_xyz[0], final_xyz[1] - reference_xyz[1],
                              final_xyz[2] - reference_xyz[2]};
            dx_ref = dxyz[0];
            dy_ref = dxyz[1];
            dz_ref = dxyz[2];
            compute_enu_error(dxyz, ref_lat, ref_lon, enu);
            err_3d = sqrt(dxyz[0] * dxyz[0] + dxyz[1] * dxyz[1] + dxyz[2] * dxyz[2]);
            err_h = sqrt(enu[0] * enu[0] + enu[1] * enu[1]);
            err_u = enu[2];
            ref_err[0] = dx_ref;
            ref_err[1] = dy_ref;
            ref_err[2] = dz_ref;
            last_enu[0] = enu[0];
            last_enu[1] = enu[1];
            last_enu[2] = enu[2];
            sum_sq_3d += err_3d * err_3d;
            sum_sq_h += err_h * err_h;
            sum_sq_u += err_u * err_u;
        }

        int gps_week = (int)floor(t_rx / 604800.0);
        double sow = t_rx - (double)gps_week * 604800.0;
        int y, mo, d, hh, mi;
        double sec;
        uduc_gps_to_calendar(t_rx, &y, &mo, &d, &hh, &mi, &sec);

        if (output && !csv_output) {
            write_pos_row(output, t_rx, final_xyz, sig_ecef, n_sat_used, &solver.filter,
                          have_ref ? enu : NULL);
        } else if (output) {
            double isb_gal = prior_state(&solver, solver.filter.slot_isb[UDUC_SYS_GAL]);
            double isb_bds = prior_state(&solver, solver.filter.slot_isb[UDUC_SYS_BDS]);
            double isb_glo = prior_state(&solver, solver.filter.slot_isb[UDUC_SYS_GLO]);
            double bds_delta = prior_state(&solver, solver.filter.slot_bds_delta);
            double zwd = prior_state(&solver, solver.filter.slot_zwd);
            double clock_m = prior_state(&solver, solver.filter.slot_clock);
            fprintf(output,
                    "%d,%.3f,%d,%d,%d,%d,%d,%.6f,%d,%.4f,%.4f,%.4f,%.10f,%.10f,%.4f,"
                    "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,%d,%d,%d,%d,"
                    "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f",
                    gps_week, sow, y, mo, d, hh, mi, sec, flag, final_xyz[0], final_xyz[1],
                    final_xyz[2], lat_deg, lon_deg, last_height, clock_m, isb_gal, isb_bds,
                    isb_glo, bds_delta, zwd,
                    n_geom, solver.code_rows, solver.phase_rows, solver.rejected_rows, n_slip,
                    sig_ecef[0], sig_ecef[1], sig_ecef[2], sig_enu[0], sig_enu[1], sig_enu[2]);
            if (have_ref)
                fprintf(output, ",%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                        dx_ref, dy_ref, dz_ref, enu[0], enu[1], enu[2], err_3d, err_h, err_u);
            else
                fputs(",,,,,,,,,\n", output);
        }
        if (cfg->verbose) {
            printf("epoch %3d t=%.0f sat=%2d rows=%3d slip=%d xyz=(%.4f %.4f %.4f) zwd=%.4f",
                   n_epochs, t_rx, n_geom, solver.code_rows + solver.phase_rows, n_slip,
                   final_xyz[0], final_xyz[1], final_xyz[2],
                   prior_state(&solver, solver.filter.slot_zwd));
            if (have_ref)
                printf(" err3d=%.4f ENU=(%.4f %.4f %.4f)", err_3d, enu[0], enu[1], enu[2]);
            printf("\n");
        }

    }

    int output_error = output && ferror(output);
    if (!output_error && update_pos_times && n_epochs > 0) {
        fpos_t end;
        if (fgetpos(output, &end) != 0 || fsetpos(output, &pos_obs_times) != 0) {
            output_error = 1;
        } else {
            write_pos_obs_time(output, "start", first_obs_time, 1);
            write_pos_obs_time(output, "end", solver.last_time, 1);
            output_error = fsetpos(output, &end) != 0 || ferror(output);
        }
    }
    if (cfg->verbose) {
        printf("\nSummary: %d epochs read, %d epochs with measurements\n", n_epochs,
               n_used_epochs);
        printf("Aux: nav_health_rejected=%d nav_fallback_sat_epochs=%d "
               "atx_sat_match=%d atx_sat_miss=%d atx_rec_match=%d atx_rec_miss=%d "
               "gim_corrected=%d gim_constraints=%d gim_rejected=%d gim_missing=%d "
               "doppler_reversed_groups=%d doppler_unusable_groups=%d\n",
               solver.nav_health_rejected, solver.nav_fallback_sats, solver.ant_sat_match,
               solver.ant_sat_miss, solver.ant_rec_match, solver.ant_rec_miss, solver.gim_corrected,
               solver.gim_constraints, solver.gim_rejected, solver.gim_missing,
               solver.doppler_reversed_groups, solver.doppler_unusable_groups);
        if (n_used_epochs > 0) {
            printf("Final XYZ: %.4f %.4f %.4f\n", final_xyz[0], final_xyz[1], final_xyz[2]);
            printf("Final geodetic: lat=%.10f deg lon=%.10f deg h=%.4f m\n",
                   last_lat * 180.0 / UDUC_PI, last_lon * 180.0 / UDUC_PI, last_height);
        }
        if (have_ref && n_used_epochs > 0) {
            int n = n_used_epochs;
            printf("Reference XYZ: %.4f %.4f %.4f\n", reference_xyz[0], reference_xyz[1],
                   reference_xyz[2]);
            printf("Final error XYZ: %.4f %.4f %.4f m\n", ref_err[0], ref_err[1], ref_err[2]);
            printf("Final error ENU: %.4f %.4f %.4f m (3D %.4f m, horizontal %.4f m)\n",
                   last_enu[0], last_enu[1], last_enu[2],
                   sqrt(ref_err[0] * ref_err[0] + ref_err[1] * ref_err[1] +
                        ref_err[2] * ref_err[2]),
                   sqrt(last_enu[0] * last_enu[0] + last_enu[1] * last_enu[1]));
            printf("Valid-epoch RMS: 3D %.4f m, horizontal %.4f m, up %.4f m\n",
                   sqrt(sum_sq_3d / n), sqrt(sum_sq_h / n), sqrt(sum_sq_u / n));
        }
    }

    if (summary) {
        summary->n_epochs = n_used_epochs;
        summary->last_xyz[0] = final_xyz[0];
        summary->last_xyz[1] = final_xyz[1];
        summary->last_xyz[2] = final_xyz[2];
    }

    uduc_filter_free(&solver.filter);
    uduc_rinex_close(&reader);
    uduc_products_free(&products);
    if (output_error) {
        fprintf(stderr, "Error writing position output.\n");
        return -1;
    }
    if (n_used_epochs == 0) {
        fprintf(stderr, "No epochs with accepted observations; check product coverage and settings.\n");
        return -1;
    }
    return 0;
}
