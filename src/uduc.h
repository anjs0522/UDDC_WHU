/**
 * @file uduc.h
 * @brief Shared types and interfaces for the standalone UDUC PPP prototype.
 *
 * The prototype extracts the unified single/dual-frequency undifferenced
 * uncombined (UDUC) idea from LOONG-POS into a small C11 program.  It keeps
 * the float EKF only: no ambiguity resolution, no RTS smoothing and no
 * framework/Qt dependencies.
 */
#ifndef UDUC_H
#define UDUC_H

#include <stddef.h>
#include <stdio.h>

#define UDUC_PI 3.14159265358979323846
#define UDUC_C 299792458.0
#define UDUC_OMEGA_E 7.2921151467e-5
#define UDUC_GM 3.986004418e14
#define UDUC_WGS84_A 6378137.0
#define UDUC_WGS84_F (1.0 / 298.257223563)
#define UDUC_WGS84_E2 (UDUC_WGS84_F * (2.0 - UDUC_WGS84_F))

#define UDUC_MAX_SYSTEMS 4
#define UDUC_MAX_SATS_PER_SYS 64
#define UDUC_MAX_SATS (UDUC_MAX_SYSTEMS * UDUC_MAX_SATS_PER_SYS)
#define UDUC_MAX_BANDS 4
#define UDUC_MAX_SLOTS 1024
#define UDUC_MAX_OBS_TYPES 64
#define UDUC_MAX_ATX_FREQ 16
#define UDUC_GLO_FCN_UNKNOWN 99

enum {
    UDUC_SYS_GPS = 0,
    UDUC_SYS_GAL = 1,
    UDUC_SYS_BDS = 2,
    UDUC_SYS_GLO = 3
};

/* ------------------------------------------------------------------------- */
/* Configuration                                                             */
/* ------------------------------------------------------------------------- */

typedef struct {
    char config_dir[512];
    char obs_path[512];
    char sp3_path[512];
    char clk_path[512];
    char nav_path[512];
    char atx_path[512];
    char osb_path[512];
    char gim_path[512];
    char snx_path[512];
    char out_path[512];

    int sys_enable[UDUC_MAX_SYSTEMS];
    int ref_sys;
    int nbands[UDUC_MAX_SYSTEMS];
    int bands[UDUC_MAX_SYSTEMS][UDUC_MAX_BANDS];

    double min_elev_deg;
    double code_sigma_m;
    double phase_sigma_m;
    double pos_sigma_m;
    double clock_sigma_m;
    double isb_init_sigma_m;
    double isb_process_sigma_mpsqrt;
    double zwd_guess_m;
    double zwd_init_sigma_m;
    double zwd_process_sigma_mpsqrt;
    double iono_init_sigma_m;
    double iono_process_sigma_mpsqrt;
    double amb_init_sigma_m;
    double ifb_init_sigma_m;
    double arc_gap_sec;
    double iono_reset_gap_sec;
    int reset_iono_on_slip;
    double gf_slip_m;
    double doppler_slip_cycles;
    int use_lli;
    double gate_sigma;
    int require_code_osb;
    int exclude_bds_geo;
    double bds_delta_init_sigma_m;
    double bds_delta_process_sigma_mpsqrt;
    int use_atx;
    int atx_missing_zero;
    int nav_health_check;
    int nav_fallback;
    int use_gim_iono;
    double gim_iono_sigma_m;
    int verbose;

    int has_ref_xyz;
    double ref_xyz[3];
} uduc_config_t;

void uduc_config_defaults(uduc_config_t *cfg);
int uduc_config_load(uduc_config_t *cfg, const char *path);
void uduc_config_print(const uduc_config_t *cfg, FILE *out);

/* ------------------------------------------------------------------------- */
/* Time and small utilities                                                  */
/* ------------------------------------------------------------------------- */

double uduc_gps_seconds(int year, int month, int day, int hour, int minute, double second);
void uduc_gps_to_calendar(double gps_sec, int *year, int *month, int *day, int *hour, int *minute,
                          double *second);
double uduc_median(double *values, int count);
int uduc_trim(char *text);
int uduc_parse_double_list(const char *text, double *values, int max_count);
int uduc_parse_int_list(const char *text, int *values, int max_count);
void uduc_resolve_path(const char *config_dir, const char *value, char *out, size_t out_size);

/* ------------------------------------------------------------------------- */
/* Signal and frequency definitions                                          */
/* ------------------------------------------------------------------------- */

typedef struct {
    int sys;
    const char *name;
    char prefix;
} uduc_system_def_t;

const uduc_system_def_t *uduc_system_def(int sys);
int uduc_system_from_char(char c);
int uduc_system_from_name(const char *name);
const char *uduc_system_name(int sys);

typedef struct {
    int id;
    double freq_hz;
    int npairs;
    const char *code[4];
    const char *phase[4];
} uduc_band_def_t;

const uduc_band_def_t *uduc_band_def(int sys, int band_id);
/* GLONASS FDMA bands depend on the satellite frequency-channel number; the
 * G3 CDMA band does not.  Other systems simply return the nominal table
 * frequency. */
double uduc_band_freq_hz(int sys, int band_id, int glo_fcn);
int uduc_band_is_glo_fdma(int band_id);

/* ------------------------------------------------------------------------- */
/* RINEX 3 observation reader                                                */
/* ------------------------------------------------------------------------- */

typedef struct {
    double raw_code_m;
    double raw_phase_m;
    double raw_doppler_hz;
    double code_obs_m;   /* raw code minus code OSB, metres */
    double phase_obs_m;  /* raw phase minus phase OSB, metres */
    double freq_hz;
    double lambda_m;
    double gamma;
    char code[4];
    char phase[4];
    int code_idx;
    int phase_idx;
    int lli;
    int has_code;
    int has_phase;
    int has_doppler;
    int missing_code_osb;
    int missing_phase_osb;
    double code_osb_m;
    double phase_osb_m;

    /* Per-epoch cycle-slip decision filled by the solver. */
    int slip;
    int new_arc;
    int iono_reset;
} uduc_raw_band_t;

typedef struct {
    int valid;
    int sys;
    int prn;
    int key;
    int nband;   /* configured bands for this system */
    int nvalid;  /* bands with code and phase this epoch */
    uduc_raw_band_t band[UDUC_MAX_BANDS];
} uduc_epoch_sat_t;

typedef struct {
    FILE *fp;
    char *line;
    size_t line_cap;
    int eof;
    long line_no;
    int version_major;
    int nobs[UDUC_MAX_SYSTEMS];
    char obs_types[UDUC_MAX_SYSTEMS][UDUC_MAX_OBS_TYPES][4];
    double approx_xyz[3];
    char site_code[5];           /* first four characters of RINEX MARKER NAME */
    double antenna_delta_hen[3]; /* header H/E/N (up/east/north), metres */
    char antenna_serial[32];     /* ANT # / TYPE columns 0..19 */
    char antenna_type[32];       /* ANT # / TYPE columns 20..39 (type + radome) */
    int glo_fcn[UDUC_MAX_SATS_PER_SYS]; /* GLONASS frequency-channel number, indexed by PRN-1 */
    int glo_fcn_known[UDUC_MAX_SATS_PER_SYS];
} uduc_rinex_t;

struct uduc_products_s;

int uduc_rinex_open(uduc_rinex_t *reader, const char *path);
void uduc_rinex_close(uduc_rinex_t *reader);
int uduc_sinex_reference_xyz(const char *path, const char *site, double time_gps,
                             double xyz[3]);
/**
 * Read the next observation epoch.
 * @return 1 on success, 0 at clean end of file, negative on error.
 */
int uduc_rinex_read_epoch(uduc_rinex_t *reader, const uduc_config_t *cfg,
                          const struct uduc_products_s *products, double *time_gps,
                          int *flag, uduc_epoch_sat_t sats[UDUC_MAX_SATS]);

/* ------------------------------------------------------------------------- */
/* Precise products and OSB                                                  */
/* ------------------------------------------------------------------------- */

typedef struct {
    double t;
    double x;
    double y;
    double z;
} uduc_orbit_sample_t;

typedef struct {
    double t;
    double bias_s;
} uduc_clock_sample_t;

typedef struct {
    uduc_orbit_sample_t *orbit;
    int n_orbit;
    int cap_orbit;
    uduc_clock_sample_t *clock;
    int n_clock;
    int cap_clock;
} uduc_sat_product_t;

typedef struct {
    int key;
    char code[4];
    double begin_gps;
    double end_gps;
    double bias_m;      /* value at begin_gps, metres */
    double slope_mps;   /* linear drift, metres per second */
} uduc_osb_entry_t;

/* One broadcast ephemeris record.  Kepler elements are used for GPS, GAL and
 * BDS; GLONASS records use the state vector fields pos/vel/acc. */
typedef struct {
    int sys;
    int prn;
    int valid;
    double toe;         /* time of ephemeris, GPS seconds */
    double toc;         /* clock reference epoch, GPS seconds */
    double f0, f1, f2;  /* clock polynomial coefficients (s, s/s, s/s^2) */
    double crs, deln, m0, cuc, e, cus, sqrtA, toes;
    double cic, omg0, cis, i0, crc, omg, omgd, idot;
    int week;
    int health;
    int iode;
    int iodc;
    int code;
    int sva;
    double tgd[2];
    double pos[3];      /* GLONASS state vector at toe, metres */
    double vel[3];      /* metres per second */
    double acc[3];      /* metres per second squared */
    int frq;
    int age;
} uduc_eph_t;

typedef struct {
    uduc_eph_t *items;
    int n;
    int cap;
} uduc_eph_list_t;

/* ANTEX frequency block.  PCO order is the ATX line order: satellite body
 * X/Y/Z for satellites, local north/east/up for receivers. */
typedef struct {
    char code[8];
    double freq_hz;
    double pco_m[3];
    double zen1, zen2, dzen;
    int nzen;
    double *pcv_noazi;  /* [nzen] */
    double dazi;
    int nazi;
    double *pcv_az;     /* [nazi * nzen], rows at azimuth 0, dazi, ... */
} uduc_antex_freq_t;

typedef struct {
    int is_satellite;
    int key;
    int sys;
    int prn;
    char type[32];      /* receiver type/radome or satellite block */
    char serial[32];    /* receiver serial or satellite SVN/code */
    double valid_from;
    double valid_to;
    int nfreq;
    uduc_antex_freq_t freq[UDUC_MAX_ATX_FREQ];
} uduc_antex_entry_t;

typedef struct {
    double t;
    double *tec;        /* [nhgt * nlat * nlon], TECU, NAN for missing */
} uduc_gim_map_t;

typedef struct {
    int valid;
    double lat1, lat2, dlat;
    double lon1, lon2, dlon;
    double hgt1, hgt2, dhgt;
    double base_radius_m;
    int exponent;
    char mapping[16];   /* IONEX MAPPING FUNCTION, e.g. COSZ or 1/COS */
    int nlat, nlon, nhgt;
    int n_maps;
    int cap_maps;
    uduc_gim_map_t *maps;
} uduc_gim_t;

typedef struct uduc_products_s {
    uduc_sat_product_t sat[UDUC_MAX_SATS];
    uduc_osb_entry_t *osb;
    int n_osb;
    int cap_osb;
    uduc_eph_list_t eph[UDUC_MAX_SATS];
    uduc_antex_entry_t *antex;
    int n_antex;
    int cap_antex;
    uduc_gim_t gim;
} uduc_products_t;

int uduc_products_load(uduc_products_t *products, const uduc_config_t *cfg);
void uduc_products_free(uduc_products_t *products);
int uduc_product_orbit(const uduc_products_t *products, int key, double time_gps, double xyz[3]);
int uduc_product_orbit_vel(const uduc_products_t *products, int key, double time_gps,
                           double xyz[3], double vel[3]);
int uduc_product_clock(const uduc_products_t *products, int key, double time_gps, double *clock_s);
double uduc_osb_lookup(const uduc_products_t *products, int key, const char *obs_code,
                       double time_gps, int *found);

/* Broadcast navigation fallback and health check. */
int uduc_nav_orbit_vel(const uduc_products_t *products, int key, double time_gps,
                       double xyz[3], double vel[3], int *health);
int uduc_nav_clock(const uduc_products_t *products, int key, double time_gps, double *clock_s);
/* Returns -1 if no ephemeris is available, 0 if healthy, >0 if unhealthy. */
int uduc_nav_health(const uduc_products_t *products, int key, double time_gps);
int uduc_nav_tgd(const uduc_products_t *products, int key, double time_gps, double *tgd_s);

/* ANTEX selection and evaluation. */
const uduc_antex_entry_t *uduc_antex_select_satellite(const uduc_products_t *products, int key,
                                                      double time_gps);
const uduc_antex_entry_t *uduc_antex_select_receiver(const uduc_products_t *products,
                                                     const char *type, const char *serial,
                                                     double time_gps);
int uduc_antex_frequency_index(const uduc_antex_entry_t *entry, int sys, int band_id);
int uduc_antex_pcv(const uduc_antex_freq_t *freq, double zenith_deg, double azimuth_deg,
                   double *pcv_m);

/* IONEX/GIM slant delay at the requested carrier frequency. */
int uduc_gim_slant_delay(const uduc_products_t *products, double time_gps,
                         const double rec_xyz[3], const double los[3], double freq_hz,
                         double *delay_m, double *vtec_tecu);

/* ------------------------------------------------------------------------- */
/* Kalman filter with dynamic active states                                  */
/* ------------------------------------------------------------------------- */

typedef enum {
    UDUC_STATE_POS = 0,
    UDUC_STATE_CLOCK,
    UDUC_STATE_ISB,
    UDUC_STATE_ZWD,
    UDUC_STATE_IFB,
    UDUC_STATE_IONO,
    UDUC_STATE_AMB,
    UDUC_STATE_BDS_DELTA
} uduc_state_type_t;

typedef struct {
    int type;
    int sys;
    int key;
    int band;
} uduc_slot_info_t;

typedef struct {
    int nslots;
    int active[UDUC_MAX_SLOTS];
    int nactive;
    int is_active[UDUC_MAX_SLOTS];
    uduc_slot_info_t info[UDUC_MAX_SLOTS];
    double x[UDUC_MAX_SLOTS];
    double dx[UDUC_MAX_SLOTS];
    double *P; /* [UDUC_MAX_SLOTS * UDUC_MAX_SLOTS], heap allocated */

    int slot_pos[3];
    int slot_clock;
    int slot_bds_delta;
    int slot_zwd;
    int slot_isb[UDUC_MAX_SYSTEMS];
    int slot_ifb[UDUC_MAX_SYSTEMS][UDUC_MAX_BANDS];
    int slot_ion[UDUC_MAX_SATS];
    int slot_amb[UDUC_MAX_SATS][UDUC_MAX_BANDS];
} uduc_filter_t;

int uduc_filter_init(uduc_filter_t *filter);
void uduc_filter_free(uduc_filter_t *filter);
int uduc_filter_new_slot(uduc_filter_t *filter, uduc_state_type_t type, int sys, int key,
                         int band);
void uduc_filter_activate(uduc_filter_t *filter, int slot, double mean, double variance);
void uduc_filter_deactivate(uduc_filter_t *filter, int slot);
void uduc_filter_reset(uduc_filter_t *filter, int slot, double mean, double variance);
void uduc_filter_add_process_noise(uduc_filter_t *filter, int slot, double variance);
double uduc_filter_state(const uduc_filter_t *filter, int slot);
double uduc_filter_variance(const uduc_filter_t *filter, int slot);
void uduc_filter_begin_epoch(uduc_filter_t *filter);
/**
 * Apply one scalar measurement row.  Entries are sparse: h_slot[k] must be an
 * active slot and value h_val[k] is the model partial derivative.
 * @return 1 if the row updated the filter, 0 if rejected by the gate.
 */
int uduc_filter_update_row(uduc_filter_t *filter, const int *h_slot, const double *h_val,
                           int h_count, double residual, double variance, double gate_sigma);
void uduc_filter_commit(uduc_filter_t *filter);

/* ------------------------------------------------------------------------- */
/* Solver state                                                              */
/* ------------------------------------------------------------------------- */

typedef struct {
    int valid;
    double t;
    double raw_phase_m;
    double raw_doppler_hz;
    int has_doppler;
    int code_idx;
    int phase_idx;
    double freq_hz;
} uduc_track_t;

typedef struct {
    int n_epochs;
    double last_xyz[3];
} uduc_summary_t;

int uduc_solve(const uduc_config_t *cfg, FILE *output, uduc_summary_t *summary);

#endif /* UDUC_H */
