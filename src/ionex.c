/**
 * @file ionex.c
 * @brief IONEX global ionosphere map reader and slant-delay model.
 *
 * The reader handles 2D and 3D TEC maps, skips RMS maps and auxiliary DCB
 * blocks, converts missing 9999 values to NaN and applies the header TEC
 * exponent.  Evaluation computes the thin-shell ionospheric pierce point at
 * the map height, bilinearly interpolates VTEC in space and linearly in
 * time, applies the COSZ mapping function and converts STEC to metres at the
 * requested carrier frequency.
 */
#include "uduc.h"
#include "products_internal.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_MAX_LINE 2048
#define UDUC_TEC_MISSING 9999.0
#define UDUC_IONO_K 40.3e16

static int strip_cr(char *line) {
    size_t len = strlen(line);
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
        line[--len] = '\0';
    return (int)len;
}

static int line_label(const char *line, char *out, size_t out_size) {
    if (!out || out_size == 0)
        return 0;
    out[0] = '\0';
    if (!line)
        return 0;
    int len = (int)strlen(line);
    if (len <= 60)
        return 0;
    int n = len - 60;
    if (n >= (int)out_size)
        n = (int)out_size - 1;
    memcpy(out, line + 60, (size_t)n);
    out[n] = '\0';
    uduc_trim(out);
    return (int)strlen(out);
}

static int label_is(const char *label, const char *expected) {
    return label && strcmp(label, expected) == 0;
}

static int label_has(const char *label, const char *token) {
    return label && strstr(label, token) != NULL;
}

static int parse_fixed_double(const char *line, int start, int width, double *value) {
    if (!value || !line || start < 0 || width <= 0)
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
    memcpy(buf, line + start, (size_t)avail);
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

static int parse_fixed_int(const char *line, int start, int width, int *value) {
    double v = 0.0;
    if (!parse_fixed_double(line, start, width, &v))
        return 0;
    if (fabs(v) > 1.0e9)
        return 0;
    *value = (int)llround(v);
    return 1;
}

static int parse_ionex_epoch(const char *line, double *time_gps) {
    int fields[6];
    for (int k = 0; k < 6; ++k) {
        if (!parse_fixed_int(line, 6 * k, 6, &fields[k]))
            return -1;
    }
    int y = fields[0], mo = fields[1], d = fields[2];
    int h = fields[3], mi = fields[4];
    double s = (double)fields[5];
    if (y < 1980 || y > 2200 || mo < 1 || mo > 12 || d < 1 || d > 31 || h < 0 || h > 23 ||
        mi < 0 || mi > 59 || s < 0.0 || s >= 60.0)
        return -1;
    *time_gps = uduc_gps_seconds(y, mo, d, h, mi, s);
    return 0;
}

static int push_map(uduc_gim_t *gim, const uduc_gim_map_t *map) {
    if (gim->n_maps == gim->cap_maps) {
        int next = gim->cap_maps ? gim->cap_maps * 2 : 16;
        uduc_gim_map_t *grown =
            (uduc_gim_map_t *)realloc(gim->maps, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        gim->maps = grown;
        gim->cap_maps = next;
    }
    gim->maps[gim->n_maps++] = *map;
    return 0;
}

static int compare_maps(const void *a, const void *b) {
    const uduc_gim_map_t *ma = (const uduc_gim_map_t *)a;
    const uduc_gim_map_t *mb = (const uduc_gim_map_t *)b;
    if (ma->t < mb->t)
        return -1;
    if (ma->t > mb->t)
        return 1;
    return 0;
}

int uduc_load_gim(uduc_products_t *products, const char *path) {
    if (!path || !path[0])
        return 0;
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open IONEX/GIM file: %s\n", path);
        return -1;
    }
    uduc_gim_t *gim = &products->gim;
    memset(gim, 0, sizeof(*gim));
    char line[UDUC_MAX_LINE];
    char label[128];
    int header_done = 0;
    int have_lat = 0, have_lon = 0, have_hgt = 0, have_base = 0;
    int have_file_maps = 0;
    double interval = 0.0;
    int file_nmaps = 0;

    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (!line_label(line, label, sizeof(label))) {
            if (!header_done)
                continue;
            label[0] = '\0';
        }
        if (!header_done) {
            if (label_is(label, "IONEX VERSION / TYPE") || label_is(label, "IONEX VERSION / TYPE ")) {
                /* version is accepted as-is; only the supported format is parsed */
            } else if (label_is(label, "EPOCH OF FIRST MAP") ||
                       label_is(label, "EPOCH OF LAST MAP")) {
                /* informational */
            } else if (label_is(label, "INTERVAL")) {
                double v = 0.0;
                if (parse_fixed_double(line, 2, 6, &v))
                    interval = v;
            } else if (label_is(label, "# OF MAPS IN FILE")) {
                int v = 0;
                if (parse_fixed_int(line, 2, 6, &v)) {
                    file_nmaps = v;
                    have_file_maps = 1;
                }
            } else if (label_is(label, "MAPPING FUNCTION")) {
                char tmp[64] = {0};
                int len = (int)strlen(line);
                if (len > 60)
                    len = 60;
                int n = len < (int)sizeof(tmp) - 1 ? len : (int)sizeof(tmp) - 1;
                memcpy(tmp, line, (size_t)n);
                tmp[n] = '\0';
                uduc_trim(tmp);
                snprintf(gim->mapping, sizeof(gim->mapping), "%s", tmp);
            } else if (label_is(label, "BASE RADIUS")) {
                double v = 0.0;
                if (parse_fixed_double(line, 2, 6, &v)) {
                    gim->base_radius_m = v * 1000.0;
                    have_base = 1;
                }
            } else if (label_is(label, "HGT1 / HGT2 / DHGT")) {
                double v[3];
                if (parse_fixed_double(line, 2, 6, &v[0]) &&
                    parse_fixed_double(line, 8, 6, &v[1]) &&
                    parse_fixed_double(line, 14, 6, &v[2])) {
                    gim->hgt1 = v[0] * 1000.0;
                    gim->hgt2 = v[1] * 1000.0;
                    gim->dhgt = v[2] * 1000.0;
                    have_hgt = 1;
                }
            } else if (label_is(label, "LAT1 / LAT2 / DLAT")) {
                double v[3];
                if (parse_fixed_double(line, 2, 6, &v[0]) &&
                    parse_fixed_double(line, 8, 6, &v[1]) &&
                    parse_fixed_double(line, 14, 6, &v[2])) {
                    gim->lat1 = v[0];
                    gim->lat2 = v[1];
                    gim->dlat = v[2];
                    have_lat = 1;
                }
            } else if (label_is(label, "LON1 / LON2 / DLON")) {
                double v[3];
                if (parse_fixed_double(line, 2, 6, &v[0]) &&
                    parse_fixed_double(line, 8, 6, &v[1]) &&
                    parse_fixed_double(line, 14, 6, &v[2])) {
                    gim->lon1 = v[0];
                    gim->lon2 = v[1];
                    gim->dlon = v[2];
                    have_lon = 1;
                }
            } else if (label_is(label, "EXPONENT")) {
                int v = 0;
                if (parse_fixed_int(line, 2, 6, &v))
                    gim->exponent = v;
            } else if (label_is(label, "END OF HEADER")) {
                header_done = 1;
                break;
            }
            continue;
        }
    }
    if (!header_done) {
        fprintf(stderr, "IONEX '%s' has no END OF HEADER\n", path);
        fclose(fp);
        return -1;
    }
    if (!have_lat || !have_lon || gim->dlat == 0.0 || gim->dlon == 0.0) {
        fprintf(stderr, "IONEX '%s' has incomplete grid definition\n", path);
        fclose(fp);
        return -1;
    }
    if (!have_base)
        gim->base_radius_m = 6371000.0;
    if (!have_hgt) {
        gim->hgt1 = 450000.0;
        gim->hgt2 = 450000.0;
        gim->dhgt = 0.0;
    }
    if (!gim->mapping[0])
        snprintf(gim->mapping, sizeof(gim->mapping), "COSZ");
    gim->nlat = (int)llround((gim->lat2 - gim->lat1) / gim->dlat) + 1;
    gim->nlon = (int)llround((gim->lon2 - gim->lon1) / gim->dlon) + 1;
    if (gim->dhgt > 0.0 && gim->hgt2 >= gim->hgt1)
        gim->nhgt = (int)llround((gim->hgt2 - gim->hgt1) / gim->dhgt) + 1;
    else
        gim->nhgt = 1;
    if (gim->nlat < 2 || gim->nlon < 2 || gim->nhgt < 1 || gim->nlat > 2000 ||
        gim->nlon > 4000 || gim->nhgt > 100) {
        fprintf(stderr, "IONEX '%s' has implausible grid dimensions %dx%dx%d\n", path,
                gim->nlat, gim->nlon, gim->nhgt);
        fclose(fp);
        return -1;
    }
    size_t grid_size = (size_t)gim->nlat * (size_t)gim->nlon * (size_t)gim->nhgt;
    double scale = pow(10.0, (double)gim->exponent);

    int in_tec = 0, in_rms = 0;
    int layer_active = 0, layer_lat = 0, layer_hgt = 0, layer_lon = 0, layer_remaining = 0;
    uduc_gim_map_t cur;
    memset(&cur, 0, sizeof(cur));
    int have_cur_epoch = 0;

    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        label[0] = '\0';
        line_label(line, label, sizeof(label));
        if (label_has(label, "START OF RMS MAP")) {
            in_rms = 1;
            layer_active = 0;
            continue;
        }
        if (label_has(label, "END OF RMS MAP")) {
            in_rms = 0;
            layer_active = 0;
            continue;
        }
        if (label_has(label, "START OF TEC MAP")) {
            if (cur.tec)
                free(cur.tec);
            memset(&cur, 0, sizeof(cur));
            cur.tec = (double *)malloc(grid_size * sizeof(double));
            if (!cur.tec) {
                fclose(fp);
                return -1;
            }
            for (size_t i = 0; i < grid_size; ++i)
                cur.tec[i] = NAN;
            in_tec = 1;
            in_rms = 0;
            have_cur_epoch = 0;
            layer_active = 0;
            continue;
        }
        if (label_has(label, "END OF TEC MAP")) {
            layer_active = 0;
            if (in_tec && cur.tec && have_cur_epoch) {
                if (push_map(gim, &cur) != 0) {
                    free(cur.tec);
                    fclose(fp);
                    return -1;
                }
                memset(&cur, 0, sizeof(cur));
            } else if (cur.tec) {
                free(cur.tec);
                memset(&cur, 0, sizeof(cur));
            }
            in_tec = 0;
            continue;
        }
        if (in_rms || !in_tec || !cur.tec)
            continue;
        if (label_has(label, "EPOCH OF CURRENT MAP")) {
            double t = 0.0;
            if (parse_ionex_epoch(line, &t) == 0) {
                cur.t = t;
                have_cur_epoch = 1;
            }
            continue;
        }
        if (label_has(label, "LAT/LON1/LON2/DLON/H")) {
            double lat = 0.0, lon1 = 0.0, lon2 = 0.0, dlon = 0.0, hgt = 0.0;
            layer_active = 0;
            if (!parse_fixed_double(line, 2, 6, &lat) ||
                !parse_fixed_double(line, 8, 6, &lon1) ||
                !parse_fixed_double(line, 14, 6, &lon2) ||
                !parse_fixed_double(line, 20, 6, &dlon) ||
                !parse_fixed_double(line, 26, 6, &hgt))
                continue;
            if (fabs(dlon - gim->dlon) > 1.0e-3 * fabs(gim->dlon) + 1.0e-6)
                continue;
            int lat_idx = (int)llround((lat - gim->lat1) / gim->dlat);
            int hgt_idx = gim->nhgt > 1 ? (int)llround((hgt - gim->hgt1) / gim->dhgt) : 0;
            int lon_idx = (int)llround((lon1 - gim->lon1) / gim->dlon);
            int nvals = (int)llround((lon2 - lon1) / gim->dlon) + 1;
            if (lat_idx < 0 || lat_idx >= gim->nlat || hgt_idx < 0 || hgt_idx >= gim->nhgt ||
                lon_idx < 0 || lon_idx >= gim->nlon || nvals <= 0)
                continue;
            if (lon_idx + nvals > gim->nlon)
                nvals = gim->nlon - lon_idx;
            layer_lat = lat_idx;
            layer_hgt = hgt_idx;
            layer_lon = lon_idx;
            layer_remaining = nvals;
            layer_active = 1;
            continue;
        }
        if (!layer_active || layer_remaining <= 0)
            continue;
        /* TEC data line: up to 16 fixed-width five-character values. */
        int len = (int)strlen(line);
        for (int f = 0; f < 16 && layer_remaining > 0; ++f) {
            int start = f * 5;
            if (start >= len)
                break;
            int avail = len - start;
            if (avail > 5)
                avail = 5;
            char buf[8];
            memcpy(buf, line + start, (size_t)avail);
            buf[avail] = '\0';
            uduc_trim(buf);
            if (!buf[0])
                continue;
            char *end = NULL;
            double raw = strtod(buf, &end);
            if (end == buf)
                continue;
            double value;
            if (fabs(fabs(raw) - UDUC_TEC_MISSING) < 0.5)
                value = NAN;
            else
                value = raw * scale;
            size_t idx = ((size_t)layer_hgt * (size_t)gim->nlat + (size_t)layer_lat) *
                             (size_t)gim->nlon +
                         (size_t)layer_lon;
            cur.tec[idx] = value;
            ++layer_lon;
            --layer_remaining;
        }
    }
    fclose(fp);
    if (cur.tec)
        free(cur.tec);
    if (gim->n_maps == 0) {
        fprintf(stderr, "IONEX '%s' contains no TEC maps\n", path);
        uduc_gim_free(products);
        return -1;
    }
    if (gim->n_maps > 1)
        qsort(gim->maps, (size_t)gim->n_maps, sizeof(uduc_gim_map_t), compare_maps);
    gim->valid = 1;
    (void)have_file_maps;
    (void)file_nmaps;
    (void)interval;
    return 0;
}

void uduc_gim_free(uduc_products_t *products) {
    if (!products)
        return;
    uduc_gim_t *gim = &products->gim;
    if (gim->maps) {
        for (int i = 0; i < gim->n_maps; ++i)
            free(gim->maps[i].tec);
        free(gim->maps);
    }
    memset(gim, 0, sizeof(*gim));
}

void uduc_gim_print_summary(const uduc_products_t *products) {
    if (!products || !products->gim.valid)
        return;
    const uduc_gim_t *gim = &products->gim;
    int y0, mo0, d0, h0, mi0;
    double s0;
    int y1, mo1, d1, h1, mi1;
    double s1;
    uduc_gps_to_calendar(gim->maps[0].t, &y0, &mo0, &d0, &h0, &mi0, &s0);
    uduc_gps_to_calendar(gim->maps[gim->n_maps - 1].t, &y1, &mo1, &d1, &h1, &mi1, &s1);
    printf("GIM: %d TEC maps, %dx%dx%d grid, %04d-%02d-%02d %02d:%02d to "
           "%04d-%02d-%02d %02d:%02d, mapping %s, exponent %d\n",
           gim->n_maps, gim->nlat, gim->nlon, gim->nhgt, y0, mo0, d0, h0, mi0, y1, mo1, d1,
           h1, mi1, gim->mapping[0] ? gim->mapping : "?", gim->exponent);
}

/* ------------------------------------------------------------------------- */
/* Slant-delay evaluation                                                    */
/* ------------------------------------------------------------------------- */

static void ionex_ecef_to_geodetic(const double xyz[3], double *lat, double *lon, double *height) {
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

static int fetch_grid(const uduc_gim_map_t *map, const uduc_gim_t *gim, int hgt, int ilat,
                      int ilon) {
    if (!map || !map->tec || hgt < 0 || hgt >= gim->nhgt || ilat < 0 || ilat >= gim->nlat ||
        ilon < 0 || ilon >= gim->nlon)
        return 0;
    size_t idx = ((size_t)hgt * (size_t)gim->nlat + (size_t)ilat) * (size_t)gim->nlon +
                 (size_t)ilon;
    return isfinite(map->tec[idx]) ? 1 : 0;
}

static double grid_value(const uduc_gim_map_t *map, const uduc_gim_t *gim, int hgt, int ilat,
                         int ilon) {
    size_t idx = ((size_t)hgt * (size_t)gim->nlat + (size_t)ilat) * (size_t)gim->nlon +
                 (size_t)ilon;
    return map->tec[idx];
}

static int map_vtec(const uduc_gim_t *gim, const uduc_gim_map_t *map, double lat_deg,
                    double lon_deg, double *vtec) {
    if (!gim || !map || !map->tec || !vtec)
        return -1;
    /* Latitude: the grid may run north-to-south (negative dlat). */
    double lat_hi = gim->lat1 > gim->lat2 ? gim->lat1 : gim->lat2;
    double lat_lo = gim->lat1 < gim->lat2 ? gim->lat1 : gim->lat2;
    double lat = lat_deg;
    if (lat > lat_hi)
        lat = lat_hi;
    if (lat < lat_lo)
        lat = lat_lo;
    double fy = (lat - gim->lat1) / gim->dlat;
    if (!isfinite(fy))
        return -1;
    if (fy < 0.0)
        fy = 0.0;
    if (fy > (double)(gim->nlat - 1))
        fy = (double)(gim->nlat - 1);
    int y0 = (int)floor(fy);
    if (y0 >= gim->nlat - 1)
        y0 = gim->nlat - 2;
    if (y0 < 0)
        y0 = 0;
    int y1 = y0 + 1 < gim->nlat ? y0 + 1 : y0;
    double ty = fy - (double)y0;

    double lon_lo = gim->lon1 < gim->lon2 ? gim->lon1 : gim->lon2;
    double lon_hi = gim->lon1 > gim->lon2 ? gim->lon1 : gim->lon2;
    double lon = lon_deg;
    if (lon_hi - lon_lo >= 359.0) {
        lon = fmod(lon_deg + 180.0, 360.0);
        if (lon < 0.0)
            lon += 360.0;
        lon -= 180.0;
    }
    if (lon < lon_lo)
        lon = lon_lo;
    if (lon > lon_hi)
        lon = lon_hi;
    double fx = (lon - gim->lon1) / gim->dlon;
    if (!isfinite(fx))
        return -1;
    if (fx < 0.0)
        fx = 0.0;
    if (fx > (double)(gim->nlon - 1))
        fx = (double)(gim->nlon - 1);
    int x0 = (int)floor(fx);
    if (x0 >= gim->nlon - 1)
        x0 = gim->nlon - 2;
    if (x0 < 0)
        x0 = 0;
    int x1 = x0 + 1 < gim->nlon ? x0 + 1 : x0;
    double tx = fx - (double)x0;

    const int ilat[2] = {y0, y1};
    const int ilon[2] = {x0, x1};
    const double wy[2] = {1.0 - ty, ty};
    const double wx[2] = {1.0 - tx, tx};
    double sum = 0.0, weight_sum = 0.0;
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            if (!fetch_grid(map, gim, 0, ilat[a], ilon[b]))
                continue;
            double w = wy[a] * wx[b];
            sum += w * grid_value(map, gim, 0, ilat[a], ilon[b]);
            weight_sum += w;
        }
    }
    if (!(weight_sum > 0.0))
        return -1;
    *vtec = sum / weight_sum;
    return isfinite(*vtec) ? 0 : -1;
}

int uduc_gim_slant_delay(const uduc_products_t *products, double time_gps,
                         const double rec_xyz[3], const double los[3], double freq_hz,
                         double *delay_m, double *vtec_tecu) {
    if (delay_m)
        *delay_m = 0.0;
    if (vtec_tecu)
        *vtec_tecu = 0.0;
    if (!products || !rec_xyz || !los || !delay_m || !(freq_hz > 0.0))
        return -1;
    const uduc_gim_t *gim = &products->gim;
    if (!gim->valid || gim->n_maps <= 0 || !gim->maps)
        return -1;
    const uduc_gim_map_t *m0 = NULL, *m1 = NULL;
    double wt = 0.0;
    if (time_gps < gim->maps[0].t - 1.0e-6 ||
        time_gps > gim->maps[gim->n_maps - 1].t + 1.0e-6)
        return -1;
    if (gim->n_maps == 1) {
        m0 = m1 = &gim->maps[0];
        wt = 0.0;
    } else if (time_gps <= gim->maps[0].t) {
        m0 = m1 = &gim->maps[0];
        wt = 0.0;
    } else if (time_gps >= gim->maps[gim->n_maps - 1].t) {
        m0 = m1 = &gim->maps[gim->n_maps - 1];
        wt = 0.0;
    } else {
        for (int i = 0; i < gim->n_maps - 1; ++i) {
            if (time_gps >= gim->maps[i].t - 1.0e-6 &&
                time_gps <= gim->maps[i + 1].t + 1.0e-6) {
                m0 = &gim->maps[i];
                m1 = &gim->maps[i + 1];
                double span = m1->t - m0->t;
                wt = span > 0.0 ? (time_gps - m0->t) / span : 0.0;
                if (wt < 0.0)
                    wt = 0.0;
                if (wt > 1.0)
                    wt = 1.0;
                break;
            }
        }
        if (!m0)
            return -1;
    }

    double rnorm = sqrt(rec_xyz[0] * rec_xyz[0] + rec_xyz[1] * rec_xyz[1] +
                        rec_xyz[2] * rec_xyz[2]);
    double unorm = sqrt(los[0] * los[0] + los[1] * los[1] + los[2] * los[2]);
    if (!(rnorm > 1.0e6) || !(unorm > 0.0))
        return -1;
    double u[3] = {los[0] / unorm, los[1] / unorm, los[2] / unorm};
    double shell = gim->base_radius_m + gim->hgt1;
    if (!(shell > 6.0e6))
        return -1;
    double rdotu = rec_xyz[0] * u[0] + rec_xyz[1] * u[1] + rec_xyz[2] * u[2];
    double disc = rdotu * rdotu - (rnorm * rnorm - shell * shell);
    if (!(disc >= 0.0))
        return -1;
    double s = -rdotu + sqrt(disc);
    if (!(s > 0.0))
        return -1;
    double ipp[3] = {rec_xyz[0] + s * u[0], rec_xyz[1] + s * u[1], rec_xyz[2] + s * u[2]};
    double ipp_lat, ipp_lon, ipp_h;
    ionex_ecef_to_geodetic(ipp, &ipp_lat, &ipp_lon, &ipp_h);
    double v0 = 0.0, v1 = 0.0;
    int ok0 = map_vtec(gim, m0, ipp_lat * 180.0 / UDUC_PI, ipp_lon * 180.0 / UDUC_PI, &v0) == 0;
    int ok1 = map_vtec(gim, m1, ipp_lat * 180.0 / UDUC_PI, ipp_lon * 180.0 / UDUC_PI, &v1) == 0;
    double vtec = 0.0;
    if (ok0 && ok1) {
        vtec = v0 * (1.0 - wt) + v1 * wt;
    } else if (ok0) {
        vtec = v0;
    } else if (ok1) {
        vtec = v1;
    } else {
        return -1;
    }

    double rec_lat, rec_lon, rec_h;
    ionex_ecef_to_geodetic(rec_xyz, &rec_lat, &rec_lon, &rec_h);
    double up[3] = {cos(rec_lat) * cos(rec_lon), cos(rec_lat) * sin(rec_lon), sin(rec_lat)};
    double sin_el = u[0] * up[0] + u[1] * up[1] + u[2] * up[2];
    if (sin_el > 1.0)
        sin_el = 1.0;
    if (sin_el < -1.0)
        sin_el = -1.0;
    double cos_el = sqrt(fmax(0.0, 1.0 - sin_el * sin_el));
    double ratio = (rnorm / shell) * cos_el;
    if (ratio < 0.0)
        ratio = 0.0;
    if (ratio > 0.999999)
        ratio = 0.999999;
    double cos_z = sqrt(1.0 - ratio * ratio);
    if (!(cos_z > 0.0))
        return -1;
    double mapping = 1.0 / cos_z;
    double stec = vtec * mapping;
    *delay_m = UDUC_IONO_K * stec / (freq_hz * freq_hz);
    if (vtec_tecu)
        *vtec_tecu = vtec;
    return isfinite(*delay_m) ? 0 : -1;
}
