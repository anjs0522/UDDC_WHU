/**
 * @file products.c
 * @brief Precise orbit, precise clock and OSB bias readers.
 *
 * The readers intentionally implement only the text formats used by the
 * standalone prototype: SP3 orbits, RINEX CLK clock offsets and the satellite
 * OSB records of Bias-SINEX files.  Product times are assumed to be GPST (the
 * sample WUM products declare GPST); this is documented in the README.
 */
#include "uduc.h"
#include "products_internal.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_ORBIT_INTERP_POINTS 10
#define UDUC_MAX_LINE 2048

/* ------------------------------------------------------------------------- */
/* Small helpers                                                             */
/* ------------------------------------------------------------------------- */

static int push_orbit(uduc_sat_product_t *sat, double t, double x, double y, double z) {
    if (sat->n_orbit == sat->cap_orbit) {
        int next = sat->cap_orbit ? sat->cap_orbit * 2 : 64;
        uduc_orbit_sample_t *grown =
            (uduc_orbit_sample_t *)realloc(sat->orbit, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        sat->orbit = grown;
        sat->cap_orbit = next;
    }
    sat->orbit[sat->n_orbit++] = (uduc_orbit_sample_t){t, x, y, z};
    return 0;
}

static int push_clock(uduc_sat_product_t *sat, double t, double bias_s) {
    if (sat->n_clock == sat->cap_clock) {
        int next = sat->cap_clock ? sat->cap_clock * 2 : 128;
        uduc_clock_sample_t *grown =
            (uduc_clock_sample_t *)realloc(sat->clock, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        sat->clock = grown;
        sat->cap_clock = next;
    }
    sat->clock[sat->n_clock++] = (uduc_clock_sample_t){t, bias_s};
    return 0;
}

static int push_osb(uduc_products_t *products, uduc_osb_entry_t entry) {
    if (products->n_osb == products->cap_osb) {
        int next = products->cap_osb ? products->cap_osb * 2 : 256;
        uduc_osb_entry_t *grown =
            (uduc_osb_entry_t *)realloc(products->osb, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        products->osb = grown;
        products->cap_osb = next;
    }
    products->osb[products->n_osb++] = entry;
    return 0;
}

static int compare_orbit(const void *a, const void *b) {
    const uduc_orbit_sample_t *sa = (const uduc_orbit_sample_t *)a;
    const uduc_orbit_sample_t *sb = (const uduc_orbit_sample_t *)b;
    if (sa->t < sb->t)
        return -1;
    if (sa->t > sb->t)
        return 1;
    return 0;
}

static int compare_clock(const void *a, const void *b) {
    const uduc_clock_sample_t *sa = (const uduc_clock_sample_t *)a;
    const uduc_clock_sample_t *sb = (const uduc_clock_sample_t *)b;
    if (sa->t < sb->t)
        return -1;
    if (sa->t > sb->t)
        return 1;
    return 0;
}

static int satellite_key_from_prn(const char *token) {
    if (!token || !token[0])
        return -1;
    int sys = uduc_system_from_char(token[0]);
    if (sys < 0)
        return -1;
    char *end = NULL;
    long prn = strtol(token + 1, &end, 10);
    if (end == token + 1 || prn < 1 || prn > UDUC_MAX_SATS_PER_SYS)
        return -1;
    return sys * UDUC_MAX_SATS_PER_SYS + (int)(prn - 1);
}

static int strip_cr(char *line) {
    size_t len = strlen(line);
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
        line[--len] = '\0';
    return (int)len;
}

/* Parse "YYYY:DOY:SECONDS" into seconds since the GPS epoch. */
static int parse_bias_time(const char *text, double *gps_sec) {
    int year, doy, second;
    int consumed = 0;
    if (!text || !gps_sec)
        return -1;
    if (sscanf(text, "%d:%d:%d%n", &year, &doy, &second, &consumed) != 3 ||
        text[consumed] != '\0' || doy < 1 || doy > 366 || second < 0 || second > 86400)
        return -1;
    *gps_sec = uduc_gps_seconds(year, 1, 1, 0, 0, 0.0) + (double)(doy - 1) * 86400.0 +
               (double)second;
    return 0;
}

/* ------------------------------------------------------------------------- */
/* SP3 orbit reader                                                          */
/* ------------------------------------------------------------------------- */

static int load_sp3(uduc_products_t *products, const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open SP3 orbit file: %s\n", path);
        return -1;
    }
    char line[UDUC_MAX_LINE];
    double epoch_time = 0.0;
    int have_epoch = 0;
    int accepted = 0;
    int bad_time_system = 0;

    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (strncmp(line, "%c", 2) == 0) {
            char label[16] = {0};
            if (sscanf(line + 2, "%15s", label) == 1) {
                if (strstr(label, "UTC")) {
                    bad_time_system = 1;
                }
            }
            continue;
        }
        if (line[0] == '*') {
            int y, m, d, hh, mm;
            double ss;
            if (sscanf(line, "* %d %d %d %d %d %lf", &y, &m, &d, &hh, &mm, &ss) == 6) {
                epoch_time = uduc_gps_seconds(y, m, d, hh, mm, ss);
                have_epoch = 1;
            } else {
                have_epoch = 0;
            }
            continue;
        }
        if (!have_epoch || line[0] != 'P')
            continue;
        char sys_char;
        int prn;
        double x_km, y_km, z_km, clk_us;
        int n = sscanf(line, "P%c%2d %lf %lf %lf %lf", &sys_char, &prn, &x_km, &y_km, &z_km,
                       &clk_us);
        if (n < 6)
            n = sscanf(line, "P%c%2d %lf %lf %lf", &sys_char, &prn, &x_km, &y_km, &z_km);
        if (n < 5)
            continue;
        int sys = uduc_system_from_char(sys_char);
        if (sys < 0 || prn < 1 || prn > UDUC_MAX_SATS_PER_SYS)
            continue;
        if (!isfinite(x_km) || !isfinite(y_km) || !isfinite(z_km))
            continue;
        int key = sys * UDUC_MAX_SATS_PER_SYS + (prn - 1);
        if (push_orbit(&products->sat[key], epoch_time, x_km * 1000.0, y_km * 1000.0,
                       z_km * 1000.0) != 0) {
            fclose(fp);
            return -1;
        }
        ++accepted;
    }
    fclose(fp);
    if (bad_time_system)
        fprintf(stderr,
                "Warning: SP3 '%s' declares UTC; the prototype assumes GPST times.\n", path);
    if (accepted == 0) {
        fprintf(stderr, "SP3 file '%s' contains no usable positions\n", path);
        return -1;
    }
    for (int key = 0; key < UDUC_MAX_SATS; ++key)
        if (products->sat[key].n_orbit > 1)
            qsort(products->sat[key].orbit, (size_t)products->sat[key].n_orbit,
                  sizeof(uduc_orbit_sample_t), compare_orbit);
    return 0;
}

/* ------------------------------------------------------------------------- */
/* RINEX CLK reader                                                          */
/* ------------------------------------------------------------------------- */

static int load_clk(uduc_products_t *products, const char *path) {
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open CLK file: %s\n", path);
        return -1;
    }
    char line[UDUC_MAX_LINE];
    int have_header_end = 0;
    int accepted = 0;
    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (!have_header_end) {
            if (strstr(line, "TIME SYSTEM ID")) {
                char label[16] = {0};
                if (sscanf(line, "%15s", label) == 1) {
                    if (strstr(label, "UTC")) {
                        fprintf(stderr,
                                "Warning: CLK '%s' declares UTC; the prototype assumes GPST times.\n",
                                path);
                    }
                }
            }
            if (strstr(line, "END OF HEADER")) {
                have_header_end = 1;
                continue;
            }
            continue;
        }
        if (strncmp(line, "AS", 2) != 0)
            continue;
        for (char *p = line; *p; ++p)
            if (*p == 'D' || *p == 'd')
                *p = 'E';
        char type[3] = {0}, sat[16] = {0};
        int y, m, d, hh, mm, count;
        double ss, bias, std = 0.0;
        int n = sscanf(line, "%2s %15s %d %d %d %d %d %lf %d %lf %lf", type, sat, &y, &m, &d,
                       &hh, &mm, &ss, &count, &bias, &std);
        if (n < 10 || count < 1 || !isfinite(bias))
            continue;
        int key = satellite_key_from_prn(sat);
        if (key < 0)
            continue;
        double t = uduc_gps_seconds(y, m, d, hh, mm, ss);
        if (push_clock(&products->sat[key], t, bias) != 0) {
            fclose(fp);
            return -1;
        }
        ++accepted;
    }
    fclose(fp);
    if (accepted == 0) {
        fprintf(stderr, "CLK file '%s' contains no usable AS records\n", path);
        return -1;
    }
    for (int key = 0; key < UDUC_MAX_SATS; ++key)
        if (products->sat[key].n_clock > 1)
            qsort(products->sat[key].clock, (size_t)products->sat[key].n_clock,
                  sizeof(uduc_clock_sample_t), compare_clock);
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Bias-SINEX OSB reader                                                     */
/* ------------------------------------------------------------------------- */

static int parse_osb_line(uduc_products_t *products, const char *line) {
    char kind[16] = {0}, svn[24] = {0}, prn[24] = {0}, obs[16] = {0};
    char begin_text[40] = {0}, end_text[40] = {0}, unit[16] = {0};
    double value = 0.0, std = 0.0, slope = 0.0;
    int n = sscanf(line, "%15s %23s %23s %15s %39s %39s %15s %lf %lf %lf", kind, svn, prn,
                   obs, begin_text, end_text, unit, &value, &std, &slope);
    if (n < 8)
        return 0;
    if (strcmp(kind, "OSB") != 0)
        return 0; /* DOCB is a day-boundary discontinuity; not a daily OSB value. */
    if (strcmp(unit, "ns") != 0)
        return 0;
    if (strlen(obs) != 3 || (obs[0] != 'C' && obs[0] != 'L'))
        return 0;
    int key = satellite_key_from_prn(prn);
    if (key < 0)
        return 0;
    double begin_gps = 0.0, end_gps = 0.0;
    if (parse_bias_time(begin_text, &begin_gps) != 0 ||
        parse_bias_time(end_text, &end_gps) != 0 || end_gps <= begin_gps)
        return -1;
    uduc_osb_entry_t entry;
    memset(&entry, 0, sizeof(entry));
    entry.key = key;
    memcpy(entry.code, obs, 4);
    entry.begin_gps = begin_gps;
    entry.end_gps = end_gps;
    /* Bias-SINEX slopes refer to the interval midpoint. */
    double span = end_gps - begin_gps;
    entry.bias_m = (value - 0.5 * slope * span) * 1.0e-9 * UDUC_C;
    entry.slope_mps = slope * 1.0e-9 * UDUC_C;
    if (push_osb(products, entry) != 0)
        return -1;
    return 1;
}

static int load_osb(uduc_products_t *products, const char *path) {
    if (!path || !path[0])
        return 0;
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open OSB file: %s\n", path);
        return -1;
    }
    char line[UDUC_MAX_LINE];
    int in_solution = 0;
    int accepted = 0;
    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (strncmp(line, "+BIAS/SOLUTION", 14) == 0) {
            in_solution = 1;
            continue;
        }
        if (strncmp(line, "-BIAS/SOLUTION", 14) == 0) {
            in_solution = 0;
            continue;
        }
        if (!in_solution || line[0] == '*' || line[0] == '%' || line[0] == '\0')
            continue;
        int r = parse_osb_line(products, line);
        if (r < 0) {
            fprintf(stderr, "Malformed OSB record in '%s'\n", path);
            fclose(fp);
            return -1;
        }
        if (r > 0)
            ++accepted;
    }
    fclose(fp);
    if (accepted == 0) {
        fprintf(stderr, "OSB file '%s' contains no usable OSB records\n", path);
        return -1;
    }
    return 0;
}

/* ------------------------------------------------------------------------- */
/* Public product API                                                        */
/* ------------------------------------------------------------------------- */

int uduc_products_load(uduc_products_t *products, const uduc_config_t *cfg) {
    memset(products, 0, sizeof(*products));
    if (load_sp3(products, cfg->sp3_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (load_clk(products, cfg->clk_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (load_osb(products, cfg->osb_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (uduc_load_nav(products, cfg->nav_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (uduc_load_antex(products, cfg->atx_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (uduc_load_gim(products, cfg->gim_path) != 0) {
        uduc_products_free(products);
        return -1;
    }
    if (cfg->verbose) {
        int nsat_orbit = 0, nsat_clock = 0;
        int min_o = 0, max_o = 0, min_c = 0, max_c = 0;
        for (int key = 0; key < UDUC_MAX_SATS; ++key) {
            if (products->sat[key].n_orbit > 0) {
                ++nsat_orbit;
                int n = products->sat[key].n_orbit;
                if (!min_o || n < min_o)
                    min_o = n;
                if (n > max_o)
                    max_o = n;
            }
            if (products->sat[key].n_clock > 0) {
                ++nsat_clock;
                int n = products->sat[key].n_clock;
                if (!min_c || n < min_c)
                    min_c = n;
                if (n > max_c)
                    max_c = n;
            }
        }
        printf("Products: SP3 %d satellites (%d..%d samples), CLK %d satellites (%d..%d samples), "
               "OSB %d records\n",
               nsat_orbit, min_o, max_o, nsat_clock, min_c, max_c, products->n_osb);
        uduc_nav_print_summary(products);
        uduc_antex_print_summary(products);
        uduc_gim_print_summary(products);
    }
    return 0;
}

void uduc_products_free(uduc_products_t *products) {
    if (!products)
        return;
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        free(products->sat[key].orbit);
        free(products->sat[key].clock);
    }
    free(products->osb);
    uduc_nav_free(products);
    uduc_antex_free(products);
    uduc_gim_free(products);
    memset(products, 0, sizeof(*products));
}

/* Lagrange interpolation with up to ten samples.  Velocity is only needed for
 * the periodic relativistic clock correction. */
static int lagrange_orbit(const uduc_orbit_sample_t *samples, int count, double t,
                          double pos[3], double vel[3]) {
    int npts = count < UDUC_ORBIT_INTERP_POINTS ? count : UDUC_ORBIT_INTERP_POINTS;
    if (npts < 2)
        return -1;
    /* Find the sample nearest to t. */
    int nearest = 0;
    double best = fabs(samples[0].t - t);
    for (int i = 1; i < count; ++i) {
        double d = fabs(samples[i].t - t);
        if (d < best) {
            best = d;
            nearest = i;
        }
    }
    int start = nearest - (npts / 2 - 1);
    if (start < 0)
        start = 0;
    if (start + npts > count)
        start = count - npts;
    /* Reject extrapolation beyond the selected window. */
    if (t < samples[start].t - 1.0e-6 || t > samples[start + npts - 1].t + 1.0e-6)
        return -1;

    double dt[UDUC_ORBIT_INTERP_POINTS];
    for (int i = 0; i < npts; ++i)
        dt[i] = samples[start + i].t - t;

    pos[0] = pos[1] = pos[2] = 0.0;
    vel[0] = vel[1] = vel[2] = 0.0;
    for (int i = 0; i < npts; ++i) {
        double basis = 1.0;
        double derivative = 0.0;
        for (int j = 0; j < npts; ++j) {
            if (j == i)
                continue;
            double denominator = dt[i] - dt[j];
            if (fabs(denominator) < 1.0e-12)
                return -1;
            basis *= -dt[j] / denominator;
        }
        for (int k = 0; k < npts; ++k) {
            if (k == i)
                continue;
            /* Derivative of the k-th numerator factor gives
             * 1/(t_i - t_k) = 1/(dt_i - dt_k); the remaining factors are
             * unchanged.  The earlier formulation multiplied by that
             * reciprocal explicitly. */
            double denominator_k = dt[i] - dt[k];
            if (fabs(denominator_k) < 1.0e-12)
                return -1;
            double term = 1.0 / denominator_k;
            for (int j = 0; j < npts; ++j) {
                if (j == i || j == k)
                    continue;
                double denominator = dt[i] - dt[j];
                if (fabs(denominator) < 1.0e-12)
                    return -1;
                term *= -dt[j] / denominator;
            }
            derivative += term;
        }
        const double *p = &samples[start + i].x;
        for (int axis = 0; axis < 3; ++axis) {
            pos[axis] += p[axis] * basis;
            vel[axis] += p[axis] * derivative;
        }
    }
    for (int axis = 0; axis < 3; ++axis)
        if (!isfinite(pos[axis]) || !isfinite(vel[axis]))
            return -1;
    return 0;
}

int uduc_product_orbit(const uduc_products_t *products, int key, double time_gps, double xyz[3]) {
    if (!products || !xyz || key < 0 || key >= UDUC_MAX_SATS)
        return -1;
    const uduc_sat_product_t *sat = &products->sat[key];
    if (sat->n_orbit < 2)
        return -1;
    double vel[3];
    return lagrange_orbit(sat->orbit, sat->n_orbit, time_gps, xyz, vel);
}

/* Orbit interpolation plus the optional velocity used for relativity. */
int uduc_product_orbit_vel(const uduc_products_t *products, int key, double time_gps,
                           double xyz[3], double vel[3]) {
    if (!products || !xyz || !vel || key < 0 || key >= UDUC_MAX_SATS)
        return -1;
    const uduc_sat_product_t *sat = &products->sat[key];
    if (sat->n_orbit < 2)
        return -1;
    return lagrange_orbit(sat->orbit, sat->n_orbit, time_gps, xyz, vel);
}

int uduc_product_clock(const uduc_products_t *products, int key, double time_gps, double *clock_s) {
    if (!products || !clock_s || key < 0 || key >= UDUC_MAX_SATS)
        return -1;
    const uduc_sat_product_t *sat = &products->sat[key];
    if (sat->n_clock < 2)
        return -1;
    if (time_gps < sat->clock[0].t - 1.0e-6 || time_gps > sat->clock[sat->n_clock - 1].t + 1.0e-6)
        return -1;
    /* Binary search for the left bracketing sample. */
    int lo = 0, hi = sat->n_clock - 1;
    while (hi - lo > 1) {
        int mid = (lo + hi) / 2;
        if ((double)sat->clock[mid].t <= time_gps)
            lo = mid;
        else
            hi = mid;
    }
    double t0 = sat->clock[lo].t, t1 = sat->clock[hi].t;
    if (t1 <= t0)
        return -1;
    double ratio = (time_gps - t0) / (t1 - t0);
    *clock_s = sat->clock[lo].bias_s + ratio * (sat->clock[hi].bias_s - sat->clock[lo].bias_s);
    return isfinite(*clock_s) ? 0 : -1;
}

double uduc_osb_lookup(const uduc_products_t *products, int key, const char *obs_code,
                       double time_gps, int *found) {
    if (found)
        *found = 0;
    if (!products || !obs_code)
        return 0.0;
    /* Prefer the record whose validity interval contains the epoch. */
    for (int pass = 0; pass < 2; ++pass) {
        for (int i = 0; i < products->n_osb; ++i) {
            const uduc_osb_entry_t *e = &products->osb[i];
            if (e->key != key || strncmp(e->code, obs_code, 3) != 0)
                continue;
            int contains = (time_gps >= e->begin_gps - 1.0e-6 && time_gps < e->end_gps + 1.0e-6);
            if ((pass == 0) != (contains != 0))
                continue;
            if (found)
                *found = 1;
            return e->bias_m + e->slope_mps * (time_gps - e->begin_gps);
        }
    }
    return 0.0;
}
