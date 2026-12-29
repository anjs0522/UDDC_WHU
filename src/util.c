/**
 * @file util.c
 * @brief Configuration, time conversion, list parsing and signal tables.
 */
#include "uduc.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------------- */
/* Time                                                                      */
/* ------------------------------------------------------------------------- */

static long days_from_civil(int y, unsigned m, unsigned d) {
    y -= m <= 2;
    const int era = (y >= 0 ? y : y - 399) / 400;
    const unsigned yoe = (unsigned)(y - era * 400);
    const unsigned doy = (153u * (m + (m > 2 ? (unsigned)-3 : 9u)) + 2u) / 5u + d - 1u;
    const unsigned doe = yoe * 365u + yoe / 4u - yoe / 100u + doy;
    return (long)era * 146097L + (long)doe - 719468L;
}

static void civil_from_days(long z, int *y, unsigned *m, unsigned *d) {
    z += 719468L;
    const long era = (z >= 0 ? z : z - 146096L) / 146097L;
    const unsigned doe = (unsigned)(z - era * 146097L);
    const unsigned yoe = (doe - doe / 1460u + doe / 36524u - doe / 146096u) / 365u;
    const int y_tmp = (int)yoe + (int)era * 400;
    const unsigned doy = doe - (365u * yoe + yoe / 4u - yoe / 100u);
    const unsigned mp = (5u * doy + 2u) / 153u;
    *d = doy - (153u * mp + 2u) / 5u + 1u;
    *m = mp + (mp < 10u ? 3u : (unsigned)-9);
    *y = y_tmp + (*m <= 2 ? 1 : 0);
}

double uduc_gps_seconds(int year, int month, int day, int hour, int minute, double second) {
    static int initialized = 0;
    static long epoch_days = 0;
    if (!initialized) {
        epoch_days = days_from_civil(1980, 1, 6);
        initialized = 1;
    }
    long days = days_from_civil(year, (unsigned)month, (unsigned)day);
    return (double)(days - epoch_days) * 86400.0 + (double)hour * 3600.0 + (double)minute * 60.0 +
           second;
}

void uduc_gps_to_calendar(double gps_sec, int *year, int *month, int *day, int *hour, int *minute,
                          double *second) {
    double whole_days = floor(gps_sec / 86400.0);
    double rem = gps_sec - whole_days * 86400.0;
    long mjd_days = days_from_civil(1980, 1, 6) + (long)whole_days;
    unsigned m, d;
    int y;
    civil_from_days(mjd_days, &y, &m, &d);
    int h = (int)(rem / 3600.0);
    rem -= (double)h * 3600.0;
    int mi = (int)(rem / 60.0);
    rem -= (double)mi * 60.0;
    if (year)
        *year = y;
    if (month)
        *month = (int)m;
    if (day)
        *day = (int)d;
    if (hour)
        *hour = h;
    if (minute)
        *minute = mi;
    if (second)
        *second = rem;
}

/* ------------------------------------------------------------------------- */
/* Generic helpers                                                           */
/* ------------------------------------------------------------------------- */

int uduc_trim(char *text) {
    char *start = text;
    while (*start && isspace((unsigned char)*start))
        ++start;
    size_t len = strlen(start);
    while (len > 0 && isspace((unsigned char)start[len - 1]))
        start[--len] = '\0';
    if (start != text)
        memmove(text, start, len + 1);
    return (int)len;
}

double uduc_median(double *values, int count) {
    if (count <= 0)
        return 0.0;
    /* Insertion sort is adequate for the tens of satellites or residuals here. */
    for (int i = 1; i < count; ++i) {
        double v = values[i];
        int j = i - 1;
        while (j >= 0 && values[j] > v) {
            values[j + 1] = values[j];
            --j;
        }
        values[j + 1] = v;
    }
    if (count & 1)
        return values[count / 2];
    return 0.5 * (values[count / 2 - 1] + values[count / 2]);
}

int uduc_parse_double_list(const char *text, double *values, int max_count) {
    int count = 0;
    const char *p = text;
    while (*p && count < max_count) {
        while (*p && (isspace((unsigned char)*p) || *p == ',' || *p == ';'))
            ++p;
        if (!*p)
            break;
        char *end = NULL;
        errno = 0;
        double v = strtod(p, &end);
        if (end == p || errno != 0 || !isfinite(v))
            return -1;
        values[count++] = v;
        p = end;
    }
    return count;
}

int uduc_parse_int_list(const char *text, int *values, int max_count) {
    int count = 0;
    const char *p = text;
    while (*p && count < max_count) {
        while (*p && (isspace((unsigned char)*p) || *p == ',' || *p == ';'))
            ++p;
        if (!*p)
            break;
        char *end = NULL;
        errno = 0;
        long v = strtol(p, &end, 10);
        if (end == p || errno != 0 || v < -100000 || v > 100000)
            return -1;
        values[count++] = (int)v;
        p = end;
    }
    return count;
}

static int is_absolute_path(const char *path) {
    if (!path || !path[0])
        return 0;
    if (path[0] == '/' || path[0] == '\\')
        return 1;
    if (isalpha((unsigned char)path[0]) && path[1] == ':')
        return 1;
    return 0;
}

void uduc_resolve_path(const char *config_dir, const char *value, char *out, size_t out_size) {
    if (!value || !value[0]) {
        if (out_size)
            out[0] = '\0';
        return;
    }
    if (is_absolute_path(value) || !config_dir || !config_dir[0]) {
        snprintf(out, out_size, "%s", value);
        return;
    }
    size_t len = strlen(config_dir);
    if (len > 0 && (config_dir[len - 1] == '/' || config_dir[len - 1] == '\\'))
        snprintf(out, out_size, "%s%s", config_dir, value);
    else
        snprintf(out, out_size, "%s/%s", config_dir, value);
}

/* ------------------------------------------------------------------------- */
/* System and band definitions                                               */
/* ------------------------------------------------------------------------- */

static const uduc_system_def_t system_defs[UDUC_MAX_SYSTEMS] = {
    {UDUC_SYS_GPS, "GPS", 'G'},
    {UDUC_SYS_GAL, "GAL", 'E'},
    {UDUC_SYS_BDS, "BDS", 'C'},
    {UDUC_SYS_GLO, "GLO", 'R'},
};

const uduc_system_def_t *uduc_system_def(int sys) {
    if (sys < 0 || sys >= UDUC_MAX_SYSTEMS)
        return NULL;
    return &system_defs[sys];
}

const char *uduc_system_name(int sys) {
    const uduc_system_def_t *def = uduc_system_def(sys);
    return def ? def->name : "?";
}

int uduc_system_from_char(char c) {
    for (int i = 0; i < UDUC_MAX_SYSTEMS; ++i)
        if (system_defs[i].prefix == c)
            return i;
    return -1;
}

static int equals_nocase(const char *a, const char *b) {
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
            return 0;
        ++a;
        ++b;
    }
    return *a == '\0' && *b == '\0';
}

int uduc_system_from_name(const char *name) {
    if (equals_nocase(name, "G") || equals_nocase(name, "GPS"))
        return UDUC_SYS_GPS;
    if (equals_nocase(name, "E") || equals_nocase(name, "GAL") || equals_nocase(name, "GALILEO"))
        return UDUC_SYS_GAL;
    if (equals_nocase(name, "C") || equals_nocase(name, "BDS") || equals_nocase(name, "BEIDOU"))
        return UDUC_SYS_BDS;
    if (equals_nocase(name, "R") || equals_nocase(name, "GLO") || equals_nocase(name, "GLONASS"))
        return UDUC_SYS_GLO;
    return -1;
}

/* Observation code pairs follow the RINEX 3 signal attributes used by LOONG. */
static const uduc_band_def_t gps_bands[] = {
    {1, 1575.42e6, 3, {"C1C", "C1W", "C1X"}, {"L1C", "L1W", "L1X"}},
    {2, 1227.60e6, 4, {"C2W", "C2X", "C2L", "C2S"}, {"L2W", "L2X", "L2L", "L2S"}},
    {5, 1176.45e6, 2, {"C5X", "C5Q"}, {"L5X", "L5Q"}},
};

static const uduc_band_def_t gal_bands[] = {
    {1, 1575.42e6, 2, {"C1X", "C1C"}, {"L1X", "L1C"}},
    {5, 1176.45e6, 2, {"C5X", "C5Q"}, {"L5X", "L5Q"}},
    {7, 1207.14e6, 2, {"C7X", "C7Q"}, {"L7X", "L7Q"}},
    {6, 1278.75e6, 2, {"C6X", "C6C"}, {"L6X", "L6C"}},
    {8, 1191.795e6, 1, {"C8X"}, {"L8X"}},
};

static const uduc_band_def_t bds_bands[] = {
    {2, 1561.098e6, 1, {"C2I"}, {"L2I"}},
    {6, 1268.52e6, 1, {"C6I"}, {"L6I"}},
    {1, 1575.42e6, 2, {"C1X", "C1P"}, {"L1X", "L1P"}},
    {5, 1176.45e6, 1, {"C5X"}, {"L5X"}},
    {9, 1207.14e6, 3, {"C7D", "C7I", "C7Z"}, {"L7D", "L7I", "L7Z"}},
};

/* GLONASS G1/G2 are FDMA; the nominal frequencies below are for channel 0.
 * G3 is CDMA at 1202.025 MHz.  The actual G1/G2 frequencies are obtained
 * from uduc_band_freq_hz() using the RINEX GLONASS SLOT / FRQ # FCN. */
static const uduc_band_def_t glo_bands[] = {
    {1, 1602.000e6, 2, {"C1C", "C1P"}, {"L1C", "L1P"}},
    {2, 1246.000e6, 2, {"C2C", "C2P"}, {"L2C", "L2P"}},
    {3, 1202.025e6, 2, {"C3X", "C3Q"}, {"L3X", "L3Q"}},
};

const uduc_band_def_t *uduc_band_def(int sys, int band_id) {
    const uduc_band_def_t *table = NULL;
    int count = 0;
    if (sys == UDUC_SYS_GPS) {
        table = gps_bands;
        count = (int)(sizeof(gps_bands) / sizeof(gps_bands[0]));
    } else if (sys == UDUC_SYS_GAL) {
        table = gal_bands;
        count = (int)(sizeof(gal_bands) / sizeof(gal_bands[0]));
    } else if (sys == UDUC_SYS_BDS) {
        table = bds_bands;
        count = (int)(sizeof(bds_bands) / sizeof(bds_bands[0]));
    } else if (sys == UDUC_SYS_GLO) {
        table = glo_bands;
        count = (int)(sizeof(glo_bands) / sizeof(glo_bands[0]));
    }
    for (int i = 0; i < count; ++i)
        if (table[i].id == band_id)
            return &table[i];
    return NULL;
}

int uduc_band_is_glo_fdma(int band_id) {
    return band_id == 1 || band_id == 2;
}

double uduc_band_freq_hz(int sys, int band_id, int glo_fcn) {
    const uduc_band_def_t *def = uduc_band_def(sys, band_id);
    if (!def)
        return 0.0;
    if (sys != UDUC_SYS_GLO)
        return def->freq_hz;
    if (band_id == 1)
        return (1602.000 + 0.5625 * (double)glo_fcn) * 1.0e6;
    if (band_id == 2)
        return (1246.000 + 0.4375 * (double)glo_fcn) * 1.0e6;
    return def->freq_hz; /* G3 CDMA */
}

/* ------------------------------------------------------------------------- */
/* Configuration                                                             */
/* ------------------------------------------------------------------------- */

void uduc_config_defaults(uduc_config_t *cfg) {
    memset(cfg, 0, sizeof(*cfg));
    cfg->sys_enable[UDUC_SYS_GPS] = 1;
    cfg->sys_enable[UDUC_SYS_GAL] = 0;
    cfg->sys_enable[UDUC_SYS_BDS] = 0;
    cfg->sys_enable[UDUC_SYS_GLO] = 0;
    cfg->ref_sys = UDUC_SYS_GPS;
    cfg->nbands[UDUC_SYS_GPS] = 2;
    cfg->bands[UDUC_SYS_GPS][0] = 1;
    cfg->bands[UDUC_SYS_GPS][1] = 2;
    cfg->nbands[UDUC_SYS_GAL] = 2;
    cfg->bands[UDUC_SYS_GAL][0] = 1;
    cfg->bands[UDUC_SYS_GAL][1] = 5;
    cfg->nbands[UDUC_SYS_BDS] = 2;
    cfg->bands[UDUC_SYS_BDS][0] = 2;
    cfg->bands[UDUC_SYS_BDS][1] = 6;
    cfg->nbands[UDUC_SYS_GLO] = 2;
    cfg->bands[UDUC_SYS_GLO][0] = 1;
    cfg->bands[UDUC_SYS_GLO][1] = 2;

    cfg->min_elev_deg = 7.0;
    cfg->code_sigma_m = 0.6;
    cfg->phase_sigma_m = 0.003;
    cfg->pos_sigma_m = 30.0;
    cfg->clock_sigma_m = 100.0;
    cfg->isb_init_sigma_m = 10.0;
    cfg->isb_process_sigma_mpsqrt = 0.01;
    cfg->zwd_guess_m = 0.15;
    cfg->zwd_init_sigma_m = 0.5;
    cfg->zwd_process_sigma_mpsqrt = 1.0e-4;
    cfg->iono_init_sigma_m = 10.0;
    cfg->iono_process_sigma_mpsqrt = 0.005;
    cfg->amb_init_sigma_m = 30.0;
    cfg->ifb_init_sigma_m = 100.0;
    cfg->arc_gap_sec = 60.0;
    cfg->iono_reset_gap_sec = 300.0;
    cfg->reset_iono_on_slip = 0;
    cfg->gf_slip_m = 0.1;
    cfg->doppler_slip_cycles = 15.0;
    cfg->use_lli = 1;
    cfg->gate_sigma = 0.0;
    cfg->require_code_osb = 0;
    cfg->exclude_bds_geo = 1;
    cfg->bds_delta_init_sigma_m = 30.0;
    cfg->bds_delta_process_sigma_mpsqrt = 0.01;
    cfg->use_atx = 1;
    cfg->atx_missing_zero = 1;
    cfg->nav_health_check = 1;
    cfg->nav_fallback = 0;
    cfg->use_gim_iono = 1;
    cfg->gim_iono_sigma_m = 1.0;
    cfg->verbose = 1;
}

static int parse_bands(uduc_config_t *cfg, int sys, const char *value) {
    int parsed[UDUC_MAX_BANDS];
    int count = uduc_parse_int_list(value, parsed, UDUC_MAX_BANDS);
    if (count <= 0)
        return -1;
    for (int i = 0; i < count; ++i)
        if (!uduc_band_def(sys, parsed[i]))
            return -1;
    cfg->nbands[sys] = count;
    for (int i = 0; i < count; ++i)
        cfg->bands[sys][i] = parsed[i];
    return 0;
}

static int parse_systems(uduc_config_t *cfg, const char *value) {
    for (int i = 0; i < UDUC_MAX_SYSTEMS; ++i)
        cfg->sys_enable[i] = 0;
    int enabled = 0;
    const char *p = value;
    while (*p) {
        while (*p && (isspace((unsigned char)*p) || *p == ','))
            ++p;
        if (!*p)
            break;
        char token[32];
        int n = 0;
        while (*p && !isspace((unsigned char)*p) && *p != ',' && n < (int)sizeof(token) - 1)
            token[n++] = *p++;
        token[n] = '\0';
        int sys = uduc_system_from_name(token);
        if (sys < 0) {
            fprintf(stderr, "Unsupported system '%s' (supported: GPS, GAL, BDS, GLO)\n", token);
            return -1;
        }
        cfg->sys_enable[sys] = 1;
        ++enabled;
    }
    return enabled > 0 ? 0 : -1;
}

typedef struct {
    const char *key;
    int kind; /* 0=string, 1=double, 2=int */
    void *target;
} config_field_t;

int uduc_config_load(uduc_config_t *cfg, const char *path) {
    uduc_config_defaults(cfg);

    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open config: %s\n", path);
        return -1;
    }

    /* Directory part of the configuration path for relative input/output. */
    const char *slash = strrchr(path, '/');
    const char *bslash = strrchr(path, '\\');
    const char *last = slash > bslash ? slash : bslash;
    if (last) {
        size_t len = (size_t)(last - path);
        if (len >= sizeof(cfg->config_dir))
            len = sizeof(cfg->config_dir) - 1;
        memcpy(cfg->config_dir, path, len);
        cfg->config_dir[len] = '\0';
    } else {
        snprintf(cfg->config_dir, sizeof(cfg->config_dir), ".");
    }

    char raw_obs[512] = {0}, raw_sp3[512] = {0}, raw_clk[512] = {0}, raw_nav[512] = {0},
         raw_atx[512] = {0}, raw_osb[512] = {0}, raw_gim[512] = {0}, raw_snx[512] = {0},
         raw_out[512] = {0};

    char line[2048];
    int line_no = 0;
    int failed = 0;
    while (fgets(line, sizeof(line), fp)) {
        ++line_no;
        uduc_trim(line);
        if (!line[0] || line[0] == '#' || line[0] == ';')
            continue;
        char *hash = strchr(line, '#');
        if (hash)
            *hash = '\0';
        char *eq = strchr(line, '=');
        if (!eq) {
            fprintf(stderr, "Config line %d: expected key = value\n", line_no);
            failed = 1;
            break;
        }
        *eq = '\0';
        char *key = line;
        char *value = eq + 1;
        uduc_trim(key);
        uduc_trim(value);
        for (char *p = key; *p; ++p)
            *p = (char)tolower((unsigned char)*p);
        size_t vlen = strlen(value);
        if (vlen >= 2 && ((value[0] == '"' && value[vlen - 1] == '"') ||
                          (value[0] == '\'' && value[vlen - 1] == '\''))) {
            value[vlen - 1] = '\0';
            ++value;
        }

        if (strcmp(key, "obs") == 0)
            snprintf(raw_obs, sizeof(raw_obs), "%s", value);
        else if (strcmp(key, "sp3") == 0)
            snprintf(raw_sp3, sizeof(raw_sp3), "%s", value);
        else if (strcmp(key, "clk") == 0)
            snprintf(raw_clk, sizeof(raw_clk), "%s", value);
        else if (strcmp(key, "nav") == 0)
            snprintf(raw_nav, sizeof(raw_nav), "%s", value);
        else if (strcmp(key, "atx") == 0)
            snprintf(raw_atx, sizeof(raw_atx), "%s", value);
        else if (strcmp(key, "osb") == 0 || strcmp(key, "bia") == 0)
            snprintf(raw_osb, sizeof(raw_osb), "%s", value);
        else if (strcmp(key, "gim") == 0 || strcmp(key, "ionex") == 0)
            snprintf(raw_gim, sizeof(raw_gim), "%s", value);
        else if (strcmp(key, "snx") == 0)
            snprintf(raw_snx, sizeof(raw_snx), "%s", value);
        else if (strcmp(key, "out") == 0)
            snprintf(raw_out, sizeof(raw_out), "%s", value);
        else if (strcmp(key, "systems") == 0) {
            if (parse_systems(cfg, value) != 0)
                failed = 1;
        } else if (strcmp(key, "gps_bands") == 0) {
            if (parse_bands(cfg, UDUC_SYS_GPS, value) != 0)
                failed = 1;
        } else if (strcmp(key, "gal_bands") == 0) {
            if (parse_bands(cfg, UDUC_SYS_GAL, value) != 0)
                failed = 1;
        } else if (strcmp(key, "bds_bands") == 0) {
            if (parse_bands(cfg, UDUC_SYS_BDS, value) != 0)
                failed = 1;
        } else if (strcmp(key, "glo_bands") == 0) {
            if (parse_bands(cfg, UDUC_SYS_GLO, value) != 0)
                failed = 1;
        } else if (strcmp(key, "ref_xyz") == 0) {
            cfg->has_ref_xyz = 0;
            if (value[0]) {
                if (uduc_parse_double_list(value, cfg->ref_xyz, 3) != 3 ||
                    hypot(hypot(cfg->ref_xyz[0], cfg->ref_xyz[1]), cfg->ref_xyz[2]) == 0.0) {
                    fprintf(stderr, "Config line %d: ref_xyz requires an ECEF X Y Z triple\n",
                            line_no);
                    failed = 1;
                } else {
                    cfg->has_ref_xyz = 1;
                }
            }
        } else if (strcmp(key, "ref_system") == 0) {
            int sys = uduc_system_from_name(value);
            if (sys < 0)
                failed = 1;
            else
                cfg->ref_sys = sys;
        } else {
            double *dbl = NULL;
            int *integer = NULL;
            if (strcmp(key, "min_elev_deg") == 0)
                dbl = &cfg->min_elev_deg;
            else if (strcmp(key, "code_sigma_m") == 0)
                dbl = &cfg->code_sigma_m;
            else if (strcmp(key, "phase_sigma_m") == 0)
                dbl = &cfg->phase_sigma_m;
            else if (strcmp(key, "pos_sigma_m") == 0)
                dbl = &cfg->pos_sigma_m;
            else if (strcmp(key, "clock_sigma_m") == 0)
                dbl = &cfg->clock_sigma_m;
            else if (strcmp(key, "isb_init_sigma_m") == 0)
                dbl = &cfg->isb_init_sigma_m;
            else if (strcmp(key, "isb_process_sigma_mpsqrt") == 0)
                dbl = &cfg->isb_process_sigma_mpsqrt;
            else if (strcmp(key, "zwd_guess_m") == 0)
                dbl = &cfg->zwd_guess_m;
            else if (strcmp(key, "zwd_init_sigma_m") == 0)
                dbl = &cfg->zwd_init_sigma_m;
            else if (strcmp(key, "zwd_process_sigma_mpsqrt") == 0)
                dbl = &cfg->zwd_process_sigma_mpsqrt;
            else if (strcmp(key, "iono_init_sigma_m") == 0)
                dbl = &cfg->iono_init_sigma_m;
            else if (strcmp(key, "iono_process_sigma_mpsqrt") == 0)
                dbl = &cfg->iono_process_sigma_mpsqrt;
            else if (strcmp(key, "amb_init_sigma_m") == 0)
                dbl = &cfg->amb_init_sigma_m;
            else if (strcmp(key, "ifb_init_sigma_m") == 0)
                dbl = &cfg->ifb_init_sigma_m;
            else if (strcmp(key, "bds_delta_init_sigma_m") == 0)
                dbl = &cfg->bds_delta_init_sigma_m;
            else if (strcmp(key, "bds_delta_process_sigma_mpsqrt") == 0)
                dbl = &cfg->bds_delta_process_sigma_mpsqrt;
            else if (strcmp(key, "gim_iono_sigma_m") == 0)
                dbl = &cfg->gim_iono_sigma_m;
            else if (strcmp(key, "arc_gap_sec") == 0)
                dbl = &cfg->arc_gap_sec;
            else if (strcmp(key, "iono_reset_gap_sec") == 0)
                dbl = &cfg->iono_reset_gap_sec;
            else if (strcmp(key, "gf_slip_m") == 0)
                dbl = &cfg->gf_slip_m;
            else if (strcmp(key, "doppler_slip_cycles") == 0)
                dbl = &cfg->doppler_slip_cycles;
            else if (strcmp(key, "gate_sigma") == 0)
                dbl = &cfg->gate_sigma;
            else if (strcmp(key, "reset_iono_on_slip") == 0)
                integer = &cfg->reset_iono_on_slip;
            else if (strcmp(key, "use_lli") == 0)
                integer = &cfg->use_lli;
            else if (strcmp(key, "require_code_osb") == 0)
                integer = &cfg->require_code_osb;
            else if (strcmp(key, "exclude_bds_geo") == 0)
                integer = &cfg->exclude_bds_geo;
            else if (strcmp(key, "use_atx") == 0)
                integer = &cfg->use_atx;
            else if (strcmp(key, "atx_missing_zero") == 0)
                integer = &cfg->atx_missing_zero;
            else if (strcmp(key, "nav_health_check") == 0)
                integer = &cfg->nav_health_check;
            else if (strcmp(key, "nav_fallback") == 0)
                integer = &cfg->nav_fallback;
            else if (strcmp(key, "use_gim_iono") == 0)
                integer = &cfg->use_gim_iono;
            else if (strcmp(key, "verbose") == 0)
                integer = &cfg->verbose;
            else {
                fprintf(stderr, "Config line %d: unknown key '%s'\n", line_no, key);
                failed = 1;
                break;
            }
            char *end = NULL;
            if (dbl) {
                errno = 0;
                double v = strtod(value, &end);
                if (end == value || errno != 0 || !isfinite(v) || *end != '\0') {
                    fprintf(stderr, "Config line %d: invalid number for '%s'\n", line_no, key);
                    failed = 1;
                    break;
                }
                *dbl = v;
            } else if (integer) {
                errno = 0;
                long v = strtol(value, &end, 10);
                if (end == value || errno != 0 || *end != '\0') {
                    fprintf(stderr, "Config line %d: invalid integer for '%s'\n", line_no, key);
                    failed = 1;
                    break;
                }
                *integer = (int)v;
            }
        }
        if (failed)
            break;
    }
    fclose(fp);
    if (failed)
        return -1;

    if (!raw_obs[0] || !raw_sp3[0] || !raw_clk[0] || !raw_nav[0] || !raw_atx[0]) {
        fprintf(stderr, "Config requires obs, sp3, clk, nav and atx paths\n");
        return -1;
    }
    if (!raw_out[0])
        snprintf(raw_out, sizeof(raw_out), "result/uduc_float.pos");

    uduc_resolve_path(cfg->config_dir, raw_obs, cfg->obs_path, sizeof(cfg->obs_path));
    uduc_resolve_path(cfg->config_dir, raw_sp3, cfg->sp3_path, sizeof(cfg->sp3_path));
    uduc_resolve_path(cfg->config_dir, raw_clk, cfg->clk_path, sizeof(cfg->clk_path));
    uduc_resolve_path(cfg->config_dir, raw_nav, cfg->nav_path, sizeof(cfg->nav_path));
    uduc_resolve_path(cfg->config_dir, raw_atx, cfg->atx_path, sizeof(cfg->atx_path));
    uduc_resolve_path(cfg->config_dir, raw_osb, cfg->osb_path, sizeof(cfg->osb_path));
    uduc_resolve_path(cfg->config_dir, raw_gim, cfg->gim_path, sizeof(cfg->gim_path));
    uduc_resolve_path(cfg->config_dir, raw_snx, cfg->snx_path, sizeof(cfg->snx_path));
    uduc_resolve_path(cfg->config_dir, raw_out, cfg->out_path, sizeof(cfg->out_path));

    /* Validation. */
    if (!cfg->sys_enable[cfg->ref_sys] && cfg->ref_sys >= 0 && cfg->ref_sys < UDUC_MAX_SYSTEMS) {
        /* Allow running a constellation-only solution: clock absorbs its datum. */
        fprintf(stderr,
                "Warning: reference system %s is not enabled; falling back to the first enabled "
                "system as clock datum.\n",
                uduc_system_name(cfg->ref_sys));
    }
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        if (!cfg->sys_enable[sys])
            continue;
        if (cfg->nbands[sys] < 1 || cfg->nbands[sys] > UDUC_MAX_BANDS) {
            fprintf(stderr, "Invalid band count for %s\n", uduc_system_name(sys));
            return -1;
        }
        if (cfg->nbands[sys] == 1 && (!cfg->use_gim_iono || !cfg->gim_path[0])) {
            fprintf(stderr, "Single-frequency %s requires an IONEX file and use_gim_iono = 1\n",
                    uduc_system_name(sys));
            return -1;
        }
        for (int i = 0; i < cfg->nbands[sys]; ++i) {
            if (!uduc_band_def(sys, cfg->bands[sys][i])) {
                fprintf(stderr, "Unsupported band %d for %s\n", cfg->bands[sys][i],
                        uduc_system_name(sys));
                return -1;
            }
            for (int j = 0; j < i; ++j) {
                if (cfg->bands[sys][j] == cfg->bands[sys][i]) {
                    fprintf(stderr, "Duplicate band %d for %s\n", cfg->bands[sys][i],
                            uduc_system_name(sys));
                    return -1;
                }
            }
        }
    }
    if (!(cfg->sys_enable[UDUC_SYS_GPS] || cfg->sys_enable[UDUC_SYS_GAL] ||
          cfg->sys_enable[UDUC_SYS_BDS] || cfg->sys_enable[UDUC_SYS_GLO])) {
        fprintf(stderr, "At least one constellation must be enabled\n");
        return -1;
    }
    if (cfg->min_elev_deg < 0.0 || cfg->min_elev_deg >= 90.0 || cfg->code_sigma_m <= 0.0 ||
        cfg->phase_sigma_m <= 0.0 || cfg->pos_sigma_m <= 0.0 || cfg->clock_sigma_m <= 0.0 ||
        cfg->iono_init_sigma_m <= 0.0 || cfg->amb_init_sigma_m <= 0.0 ||
        cfg->bds_delta_init_sigma_m <= 0.0 || cfg->gim_iono_sigma_m <= 0.0) {
        fprintf(stderr, "Invalid non-positive sigma or elevation option\n");
        return -1;
    }
    if (cfg->arc_gap_sec <= 0.0 || cfg->iono_reset_gap_sec <= 0.0) {
        fprintf(stderr, "Gap options must be positive\n");
        return -1;
    }
    if (cfg->nbands[cfg->ref_sys] > 2 && cfg->ref_sys >= 0) {
        /* Extra-band IFB is supported; this is only an informational note. */
    }
    return 0;
}

void uduc_config_print(const uduc_config_t *cfg, FILE *out) {
    fprintf(out,
            "obs = %s\nsp3 = %s\nclk = %s\nnav = %s\natx = %s\nosb = %s\ngim = %s\nsnx = %s\nout = %s\n",
            cfg->obs_path, cfg->sp3_path, cfg->clk_path, cfg->nav_path, cfg->atx_path,
            cfg->osb_path[0] ? cfg->osb_path : "(none)",
            cfg->gim_path[0] ? cfg->gim_path : "(none)",
            cfg->snx_path[0] ? cfg->snx_path : "(none)", cfg->out_path);
    fprintf(out, "use_atx=%d atx_missing_zero=%d nav_health_check=%d nav_fallback=%d "
                 "use_gim_iono=%d gim_iono_sigma=%.2f\n",
            cfg->use_atx, cfg->atx_missing_zero, cfg->nav_health_check, cfg->nav_fallback,
            cfg->use_gim_iono, cfg->gim_iono_sigma_m);
    fprintf(out, "systems =");
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        if (!cfg->sys_enable[sys])
            continue;
        fprintf(out, " %s[", uduc_system_name(sys));
        for (int i = 0; i < cfg->nbands[sys]; ++i)
            fprintf(out, "%s%d", i ? "," : "", cfg->bands[sys][i]);
        fprintf(out, "]");
    }
    fprintf(out, "\n");
    fprintf(out, "min_elev_deg=%.2f code_sigma=%.3f phase_sigma=%.3f iono_sigma=%.2f\n",
            cfg->min_elev_deg, cfg->code_sigma_m, cfg->phase_sigma_m, cfg->iono_init_sigma_m);
}
