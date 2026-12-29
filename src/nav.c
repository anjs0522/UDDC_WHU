/**
 * @file nav.c
 * @brief RINEX 3 mixed broadcast navigation reader and evaluator.
 *
 * GPS, Galileo, BeiDou and GLONASS records are decoded.  The primary use in
 * this prototype is satellite health screening and an optional per-satellite
 * fallback when precise SP3/CLK products are unavailable.  Broadcast TGD/BGD
 * terms and the GLONASS frequency number are retained in the ephemeris record
 * for inspection, but OSB-corrected observations remain the default model.
 */
#include "uduc.h"
#include "products_internal.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_MAX_LINE 2048
#define UDUC_MU_GPS 3.9860050e14
#define UDUC_MU_GAL 3.986004418e14
#define UDUC_MU_BDS 3.986004418e14
#define UDUC_MU_GLO 3.9860044e14
#define UDUC_OMGE_GPS 7.2921151467e-5
#define UDUC_OMGE_BDS 7.292115e-5
#define UDUC_OMGE_GLO 7.292115e-5
#define UDUC_J2_GLO 1.0826257e-3
#define UDUC_RE_GLO 6378136.0
#define UDUC_SIN_M5 -0.0871557427476582
#define UDUC_COS_M5 0.9961946980917456

static int strip_cr(char *line) {
    size_t len = strlen(line);
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
        line[--len] = '\0';
    return (int)len;
}

static int parse_fixed(const char *line, int start, int width, double *value) {
    *value = 0.0;
    if (!line || start < 0 || width <= 0)
        return 0;
    int len = (int)strlen(line);
    if (start >= len)
        return 0;
    int avail = len - start;
    if (avail > width)
        avail = width;
    char buf[64];
    if (avail >= (int)sizeof(buf))
        avail = (int)sizeof(buf) - 1;
    for (int i = 0; i < avail; ++i) {
        char c = line[start + i];
        if (c == 'D' || c == 'd')
            c = 'E';
        buf[i] = c;
    }
    buf[avail] = '\0';
    uduc_trim(buf);
    if (!buf[0])
        return 0;
    char *end = NULL;
    double v = strtod(buf, &end);
    if (end == buf || !isfinite(v))
        return 0;
    *value = v;
    return 1;
}

static double parse_fixed_or_zero(const char *line, int start, int width) {
    double v = 0.0;
    parse_fixed(line, start, width, &v);
    return v;
}

static int looks_like_record(const char *line) {
    if (!line || !isalpha((unsigned char)line[0]))
        return 0;
    if (!isdigit((unsigned char)line[1]) || !isdigit((unsigned char)line[2]))
        return 0;
    return line[3] == ' ' || line[3] == '\0';
}

static int push_eph(uduc_eph_list_t *list, const uduc_eph_t *eph) {
    if (list->n == list->cap) {
        int next = list->cap ? list->cap * 2 : 8;
        uduc_eph_t *grown = (uduc_eph_t *)realloc(list->items, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        list->items = grown;
        list->cap = next;
    }
    list->items[list->n++] = *eph;
    return 0;
}

static double nav_max_age(int sys) {
    switch (sys) {
    case UDUC_SYS_GAL:
        return 10800.0;
    case UDUC_SYS_BDS:
        return 21600.0;
    case UDUC_SYS_GLO:
        return 1800.0;
    default:
        return 7200.0;
    }
}

static const uduc_eph_t *select_eph(const uduc_products_t *products, int key, double time_gps) {
    if (!products || key < 0 || key >= UDUC_MAX_SATS)
        return NULL;
    const uduc_eph_list_t *list = &products->eph[key];
    const uduc_eph_t *best = NULL;
    double best_dt = 0.0;
    for (int i = 0; i < list->n; ++i) {
        const uduc_eph_t *e = &list->items[i];
        if (!e->valid)
            continue;
        double age = nav_max_age(e->sys);
        double dt = fabs(time_gps - e->toe);
        if (dt > age)
            continue;
        if (!best || dt < best_dt) {
            best = e;
            best_dt = dt;
        }
    }
    return best;
}

static int kepler_position(const uduc_eph_t *e, double t, double pos[3]) {
    double A = e->sqrtA * e->sqrtA;
    if (!(A > 0.0) || e->e < 0.0 || e->e >= 1.0)
        return -1;
    double mu = e->sys == UDUC_SYS_GAL ? UDUC_MU_GAL
                : e->sys == UDUC_SYS_BDS ? UDUC_MU_BDS
                                         : UDUC_MU_GPS;
    double omge = e->sys == UDUC_SYS_BDS ? UDUC_OMGE_BDS : UDUC_OMGE_GPS;
    double tk = t - e->toe;
    double n = sqrt(mu / (A * A * A)) + e->deln;
    double M = fmod(e->m0 + n * tk, 2.0 * UDUC_PI);
    double E = M;
    int converged = 0;
    for (int iter = 0; iter < 40; ++iter) {
        double f = E - e->e * sin(E) - M;
        double fp = 1.0 - e->e * cos(E);
        if (fabs(fp) < 1.0e-15)
            break;
        double corr = f / fp;
        E -= corr;
        if (fabs(corr) < 1.0e-13) {
            converged = 1;
            break;
        }
    }
    if (!converged && fabs(E - e->e * sin(E) - M) > 1.0e-8)
        return -1;
    double sinE = sin(E), cosE = cos(E);
    double u = atan2(sqrt(1.0 - e->e * e->e) * sinE, cosE - e->e) + e->omg;
    double r = A * (1.0 - e->e * cosE);
    double inc = e->i0 + e->idot * tk;
    double sin2u = sin(2.0 * u), cos2u = cos(2.0 * u);
    u += e->cus * sin2u + e->cuc * cos2u;
    r += e->crs * sin2u + e->crc * cos2u;
    inc += e->cis * sin2u + e->cic * cos2u;
    double x = r * cos(u), y = r * sin(u), cosi = cos(inc);
    /* BDS GEO satellites comprise BDS-2 PRNs 1-5 and BDS-3 PRNs 59-62.
     * They use the inclined-plane / Earth-rotation special case. */
    if (e->sys == UDUC_SYS_BDS &&
        ((e->prn >= 1 && e->prn <= 5) || (e->prn >= 59 && e->prn <= UDUC_MAX_SATS_PER_SYS))) {
        double O = e->omg0 + e->omgd * tk - omge * e->toes;
        double sinO = sin(O), cosO = cos(O);
        double xg = x * cosO - y * cosi * sinO;
        double yg = x * sinO + y * cosi * cosO;
        double zg = y * sin(inc);
        double sino = sin(omge * tk), coso = cos(omge * tk);
        pos[0] = xg * coso + yg * sino * UDUC_COS_M5 + zg * sino * UDUC_SIN_M5;
        pos[1] = -xg * sino + yg * coso * UDUC_COS_M5 + zg * coso * UDUC_SIN_M5;
        pos[2] = -yg * UDUC_SIN_M5 + zg * UDUC_COS_M5;
    } else {
        double O = e->omg0 + (e->omgd - omge) * tk - omge * e->toes;
        double sinO = sin(O), cosO = cos(O);
        pos[0] = x * cosO - y * cosi * sinO;
        pos[1] = x * sinO + y * cosi * cosO;
        pos[2] = y * sin(inc);
    }
    return isfinite(pos[0]) && isfinite(pos[1]) && isfinite(pos[2]) ? 0 : -1;
}

static void glo_deq(const double x[6], const double acc[3], double xdot[6]) {
    double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    if (r2 <= 0.0) {
        memset(xdot, 0, 6 * sizeof(double));
        return;
    }
    double r3 = r2 * sqrt(r2);
    double omg2 = UDUC_OMGE_GLO * UDUC_OMGE_GLO;
    double a = 1.5 * UDUC_J2_GLO * UDUC_MU_GLO * UDUC_RE_GLO * UDUC_RE_GLO / r2 / r3;
    double b = 5.0 * x[2] * x[2] / r2;
    double c = -UDUC_MU_GLO / r3 - a * (1.0 - b);
    xdot[0] = x[3];
    xdot[1] = x[4];
    xdot[2] = x[5];
    xdot[3] = (c + omg2) * x[0] + 2.0 * UDUC_OMGE_GLO * x[4] + acc[0];
    xdot[4] = (c + omg2) * x[1] - 2.0 * UDUC_OMGE_GLO * x[3] + acc[1];
    xdot[5] = (c - 2.0 * a) * x[2] + acc[2];
}

static void glo_step(double t, double x[6], const double acc[3]) {
    double k1[6], k2[6], k3[6], k4[6], w[6];
    glo_deq(x, acc, k1);
    for (int i = 0; i < 6; ++i)
        w[i] = x[i] + k1[i] * t / 2.0;
    glo_deq(w, acc, k2);
    for (int i = 0; i < 6; ++i)
        w[i] = x[i] + k2[i] * t / 2.0;
    glo_deq(w, acc, k3);
    for (int i = 0; i < 6; ++i)
        w[i] = x[i] + k3[i] * t;
    glo_deq(w, acc, k4);
    for (int i = 0; i < 6; ++i)
        x[i] += (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) * t / 6.0;
}

static int glo_position(const uduc_eph_t *e, double t, double pos[3], double vel[3]) {
    double x[6] = {e->pos[0], e->pos[1], e->pos[2], e->vel[0], e->vel[1], e->vel[2]};
    double dt = t - e->toe;
    double step = dt >= 0.0 ? 60.0 : -60.0;
    int guard = 0;
    while (fabs(dt) > 1.0e-9 && guard++ < 1000) {
        if (fabs(dt) < 60.0)
            step = dt;
        glo_step(step, x, e->acc);
        dt -= step;
    }
    for (int i = 0; i < 3; ++i) {
        pos[i] = x[i];
        vel[i] = x[i + 3];
    }
    return isfinite(pos[0]) && isfinite(pos[1]) && isfinite(pos[2]) ? 0 : -1;
}

static int nav_orbit_vel_at(const uduc_eph_t *e, double t, double pos[3], double vel[3]) {
    if (!e || !e->valid || !pos)
        return -1;
    if (e->sys == UDUC_SYS_GLO) {
        double vtmp[3];
        int rc = glo_position(e, t, pos, vtmp);
        if (vel)
            memcpy(vel, vtmp, sizeof(vtmp));
        return rc;
    }
    if (kepler_position(e, t, pos) != 0)
        return -1;
    if (vel) {
        /* Relativity only needs the radial velocity; a central difference is
         * adequate and avoids a long analytical derivative. */
        const double dt = 0.001;
        double p1[3], p2[3];
        if (kepler_position(e, t + dt, p1) == 0 && kepler_position(e, t - dt, p2) == 0) {
            for (int i = 0; i < 3; ++i)
                vel[i] = (p1[i] - p2[i]) / (2.0 * dt);
        } else {
            vel[0] = vel[1] = vel[2] = 0.0;
        }
    }
    return 0;
}

static int parse_nav_record(const char *header_line, char continuation[][UDUC_MAX_LINE], int ncont,
                            double leap_seconds, uduc_eph_t *eph) {
    memset(eph, 0, sizeof(*eph));
    char sysc = header_line[0];
    int sys = uduc_system_from_char(sysc);
    if (sys < 0)
        return -1;
    int prn = atoi(header_line + 1);
    if (prn < 1 || prn > UDUC_MAX_SATS_PER_SYS)
        return -1;
    /* Header epoch is fixed-width: YYYY MM DD HH MM SS (integer seconds). */
    int year = (int)parse_fixed_or_zero(header_line, 4, 4);
    int month = (int)parse_fixed_or_zero(header_line, 9, 2);
    int day = (int)parse_fixed_or_zero(header_line, 12, 2);
    int hour = (int)parse_fixed_or_zero(header_line, 15, 2);
    int minute = (int)parse_fixed_or_zero(header_line, 18, 2);
    double second = parse_fixed_or_zero(header_line, 21, 2);
    if (year < 1980 || month < 1 || month > 12 || day < 1 || day > 31 || hour < 0 ||
        hour > 23 || minute < 0 || minute > 59 || second < 0.0 || second >= 60.0)
        return -1;

    double data[32];
    memset(data, 0, sizeof(data));
    if (!parse_fixed(header_line, 23, 19, &data[0]))
        data[0] = 0.0;
    parse_fixed(header_line, 42, 19, &data[1]);
    parse_fixed(header_line, 61, 19, &data[2]);
    int ndata = 3;
    for (int i = 0; i < ncont; ++i) {
        for (int j = 0; j < 4 && ndata < 32; ++j)
            parse_fixed(continuation[i], 4 + 19 * j, 19, &data[ndata++]);
    }

    eph->sys = sys;
    eph->prn = prn;
    eph->valid = 1;
    eph->f0 = data[0];
    eph->f1 = data[1];
    eph->f2 = data[2];
    double t_nominal = uduc_gps_seconds(year, month, day, hour, minute, second);

    if (sys == UDUC_SYS_GLO) {
        /* GLONASS RINEX epochs are UTC.  The broadcast state vector is
         * referenced to the epoch rounded to 15 min, converted to GPST. */
        double rounded = floor((t_nominal + 450.0) / 900.0) * 900.0;
        eph->toe = rounded + leap_seconds;
        eph->toc = eph->toe;
        eph->pos[0] = data[3] * 1000.0;
        eph->vel[0] = data[4] * 1000.0;
        eph->acc[0] = data[5] * 1000.0;
        eph->health = (int)llround(data[6]);
        eph->pos[1] = data[7] * 1000.0;
        eph->vel[1] = data[8] * 1000.0;
        eph->acc[1] = data[9] * 1000.0;
        eph->frq = (int)llround(data[10]);
        eph->pos[2] = data[11] * 1000.0;
        eph->vel[2] = data[12] * 1000.0;
        eph->acc[2] = data[13] * 1000.0;
        eph->age = (int)llround(data[14]);
        double r2 = eph->pos[0] * eph->pos[0] + eph->pos[1] * eph->pos[1] +
                    eph->pos[2] * eph->pos[2];
        return r2 > 1.0e12 ? 0 : -1;
    }

    eph->iode = (int)llround(data[3]);
    eph->crs = data[4];
    eph->deln = data[5];
    eph->m0 = data[6];
    eph->cuc = data[7];
    eph->e = data[8];
    eph->cus = data[9];
    eph->sqrtA = data[10];
    eph->toes = data[11];
    eph->cic = data[12];
    eph->omg0 = data[13];
    eph->cis = data[14];
    eph->i0 = data[15];
    eph->crc = data[16];
    eph->omg = data[17];
    eph->omgd = data[18];
    eph->idot = data[19];
    eph->code = (int)llround(data[20]);
    eph->week = (int)llround(data[21]);
    eph->sva = (int)llround(data[23]);
    eph->health = (int)llround(data[24]);
    eph->tgd[0] = data[25];
    if (sys == UDUC_SYS_GAL || sys == UDUC_SYS_BDS)
        eph->tgd[1] = data[26];
    if (sys == UDUC_SYS_GPS)
        eph->iodc = (int)llround(data[26]);

    if (sys == UDUC_SYS_BDS) {
        if (eph->week <= 0)
            eph->week = (int)floor(t_nominal / 604800.0) - 1356 + 1;
        eph->toc = t_nominal + 14.0; /* BDT = GPST - 14 s */
        eph->toe = ((double)eph->week + 1356.0) * 604800.0 + eph->toes + 14.0;
        while (eph->toe - eph->toc > 302400.0)
            eph->toe -= 604800.0;
        while (eph->toe - eph->toc < -302400.0)
            eph->toe += 604800.0;
    } else {
        if (eph->week <= 0)
            eph->week = (int)floor(t_nominal / 604800.0);
        eph->toc = t_nominal;
        eph->toe = (double)eph->week * 604800.0 + eph->toes;
        while (eph->toe - eph->toc > 302400.0)
            eph->toe -= 604800.0;
        while (eph->toe - eph->toc < -302400.0)
            eph->toe += 604800.0;
    }
    if (!(eph->sqrtA > 100.0) || eph->e < 0.0 || eph->e >= 1.0)
        return -1;
    return 0;
}

int uduc_load_nav(uduc_products_t *products, const char *path) {
    if (!path || !path[0]) {
        fprintf(stderr, "Broadcast navigation path is empty\n");
        return -1;
    }
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open broadcast navigation file: %s\n", path);
        return -1;
    }
    char line[UDUC_MAX_LINE];
    int header_done = 0;
    int version_major = 0;
    double leap_seconds = 18.0;
    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (!header_done) {
            if (strstr(line, "RINEX VERSION / TYPE")) {
                version_major = atoi(line);
                if (version_major != 3) {
                    fprintf(stderr,
                            "Broadcast navigation '%s' is not RINEX 3 (version %d)\n", path,
                            version_major);
                    fclose(fp);
                    return -1;
                }
            } else if (strstr(line, "LEAP SECONDS")) {
                double v = 0.0;
                if (parse_fixed(line, 0, 6, &v) && v > 0.0 && v < 100.0)
                    leap_seconds = v;
            } else if (strstr(line, "END OF HEADER")) {
                header_done = 1;
            }
            continue;
        }
        if (!looks_like_record(line))
            continue;
        char sysc = line[0];
        int sys = uduc_system_from_char(sysc);
        if (sys < 0) {
            /* Skip an unsupported constellation record without assuming its
             * line count: stop before the next record header. */
            for (;;) {
                long pos = ftell(fp);
                if (!fgets(line, sizeof(line), fp))
                    break;
                strip_cr(line);
                if (looks_like_record(line)) {
                    fseek(fp, pos, SEEK_SET);
                    break;
                }
            }
            continue;
        }
        int ncont = sys == UDUC_SYS_GLO ? 3 : 7;
        char cont[7][UDUC_MAX_LINE];
        int got = 0;
        for (int i = 0; i < ncont; ++i) {
            if (!fgets(cont[i], sizeof(cont[i]), fp))
                break;
            strip_cr(cont[i]);
            ++got;
        }
        if (got < ncont) {
            fprintf(stderr, "Truncated RINEX navigation record in '%s'\n", path);
            fclose(fp);
            return -1;
        }
        uduc_eph_t eph;
        if (parse_nav_record(line, cont, ncont, leap_seconds, &eph) != 0)
            continue;
        int key = eph.sys * UDUC_MAX_SATS_PER_SYS + (eph.prn - 1);
        if (push_eph(&products->eph[key], &eph) != 0) {
            fclose(fp);
            return -1;
        }
    }
    fclose(fp);
    if (!header_done) {
        fprintf(stderr, "Broadcast navigation '%s' has no END OF HEADER\n", path);
        return -1;
    }
    int total = 0;
    for (int key = 0; key < UDUC_MAX_SATS; ++key)
        total += products->eph[key].n;
    if (total == 0) {
        fprintf(stderr, "Broadcast navigation '%s' contains no GPS/GAL/BDS/GLO records\n", path);
        return -1;
    }
    return 0;
}

void uduc_nav_free(uduc_products_t *products) {
    if (!products)
        return;
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        free(products->eph[key].items);
        products->eph[key].items = NULL;
        products->eph[key].n = 0;
        products->eph[key].cap = 0;
    }
}

void uduc_nav_print_summary(const uduc_products_t *products) {
    int counts[UDUC_MAX_SYSTEMS] = {0};
    int sats[UDUC_MAX_SYSTEMS] = {0};
    int total = 0;
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        const uduc_eph_list_t *list = &products->eph[key];
        if (list->n <= 0)
            continue;
        int sys = key / UDUC_MAX_SATS_PER_SYS;
        if (sys >= 0 && sys < UDUC_MAX_SYSTEMS) {
            counts[sys] += list->n;
            ++sats[sys];
        }
        total += list->n;
    }
    printf("NAV: %d records (", total);
    int first = 1;
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        if (!counts[sys])
            continue;
        printf("%s%s %d rec/%d sat", first ? "" : ", ", uduc_system_name(sys), counts[sys],
               sats[sys]);
        first = 0;
    }
    printf(")\n");
}

int uduc_nav_orbit_vel(const uduc_products_t *products, int key, double time_gps, double xyz[3],
                       double vel[3], int *health) {
    if (health)
        *health = 0;
    const uduc_eph_t *e = select_eph(products, key, time_gps);
    if (!e)
        return -1;
    if (health)
        *health = e->health;
    return nav_orbit_vel_at(e, time_gps, xyz, vel);
}

int uduc_nav_clock(const uduc_products_t *products, int key, double time_gps, double *clock_s) {
    if (!clock_s)
        return -1;
    const uduc_eph_t *e = select_eph(products, key, time_gps);
    if (!e)
        return -1;
    if (e->sys == UDUC_SYS_GLO) {
        double dt = time_gps - e->toe;
        *clock_s = e->f0 + e->f1 * dt;
    } else {
        double dt = time_gps - e->toc;
        *clock_s = e->f0 + e->f1 * dt + e->f2 * dt * dt;
    }
    return isfinite(*clock_s) ? 0 : -1;
}

int uduc_nav_health(const uduc_products_t *products, int key, double time_gps) {
    const uduc_eph_t *e = select_eph(products, key, time_gps);
    if (!e)
        return -1;
    return e->health;
}

int uduc_nav_tgd(const uduc_products_t *products, int key, double time_gps, double *tgd_s) {
    if (!tgd_s)
        return -1;
    const uduc_eph_t *e = select_eph(products, key, time_gps);
    if (!e || !isfinite(e->tgd[0]))
        return -1;
    *tgd_s = e->tgd[0];
    return 0;
}
