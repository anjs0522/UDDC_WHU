/**
 * @file antex.c
 * @brief ANTEX 1.3/1.4 antenna phase-center reader and evaluator.
 *
 * Both satellite and receiver calibrations are stored.  PCO values are
 * converted from millimetres to metres and kept in the ATX line order
 * (satellite IGS body X/Y/Z, receiver local north/east/up).  Receiver
 * entries carry type/radome and serial strings; satellite entries are keyed
 * by system/PRN and may have several validity intervals.
 */
#include "uduc.h"
#include "products_internal.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_MAX_LINE 2048
#define UDUC_ANTEX_MAX_VALS 256
#define UDUC_ANTEX_OPEN_END 1.0e30

static int strip_cr(char *line) {
    size_t len = strlen(line);
    while (len > 0 && (line[len - 1] == '\n' || line[len - 1] == '\r'))
        line[--len] = '\0';
    return (int)len;
}

static void copy_trimmed(const char *line, int start, int width, char *out, size_t out_size) {
    if (!out || out_size == 0)
        return;
    out[0] = '\0';
    if (!line || start < 0 || width <= 0)
        return;
    int len = (int)strlen(line);
    if (start >= len)
        return;
    int end = start + width;
    if (end > len)
        end = len;
    int n = end - start;
    if (n >= (int)out_size)
        n = (int)out_size - 1;
    memcpy(out, line + start, (size_t)n);
    out[n] = '\0';
    uduc_trim(out);
}

static int parse_numbers(const char *text, double *values, int max_count) {
    int count = 0;
    const char *p = text;
    if (!text || !values || max_count <= 0)
        return 0;
    while (*p && count < max_count) {
        while (*p && isspace((unsigned char)*p))
            ++p;
        if (!*p)
            break;
        char *end = NULL;
        double v = strtod(p, &end);
        if (end == p || !isfinite(v))
            break;
        values[count++] = v;
        p = end;
    }
    return count;
}

static double antenna_code_frequency(const char *code) {
    if (!code || !code[0])
        return 0.0;
    char sys = (char)toupper((unsigned char)code[0]);
    int band = atoi(code + 1);
    switch (sys) {
    case 'G':
        if (band == 1)
            return 1575.42e6;
        if (band == 2)
            return 1227.60e6;
        if (band == 5)
            return 1176.45e6;
        break;
    case 'E':
        if (band == 1)
            return 1575.42e6;
        if (band == 5)
            return 1176.45e6;
        if (band == 6)
            return 1278.75e6;
        if (band == 7)
            return 1207.14e6;
        if (band == 8)
            return 1191.795e6;
        break;
    case 'C':
        if (band == 1)
            return 1575.42e6;
        if (band == 2)
            return 1561.098e6;
        if (band == 3 || band == 6)
            return 1268.52e6;
        if (band == 5)
            return 1176.45e6;
        if (band == 7)
            return 1207.14e6;
        break;
    case 'R':
        if (band == 1)
            return 1602.000e6;
        if (band == 2)
            return 1246.000e6;
        if (band == 3)
            return 1202.025e6;
        break;
    case 'J':
        if (band == 1)
            return 1575.42e6;
        if (band == 2)
            return 1227.60e6;
        if (band == 5)
            return 1176.45e6;
        break;
    default:
        break;
    }
    return 0.0;
}

static void free_frequency(uduc_antex_freq_t *freq) {
    if (!freq)
        return;
    free(freq->pcv_noazi);
    free(freq->pcv_az);
    freq->pcv_noazi = NULL;
    freq->pcv_az = NULL;
    freq->nzen = 0;
    freq->nazi = 0;
}

static void free_entry_frequencies(uduc_antex_entry_t *entry) {
    if (!entry)
        return;
    for (int i = 0; i < entry->nfreq && i < UDUC_MAX_ATX_FREQ; ++i)
        free_frequency(&entry->freq[i]);
    entry->nfreq = 0;
}

static int push_entry(uduc_products_t *products, const uduc_antex_entry_t *entry) {
    if (products->n_antex == products->cap_antex) {
        int next = products->cap_antex ? products->cap_antex * 2 : 128;
        uduc_antex_entry_t *grown =
            (uduc_antex_entry_t *)realloc(products->antex, (size_t)next * sizeof(*grown));
        if (!grown)
            return -1;
        products->antex = grown;
        products->cap_antex = next;
    }
    products->antex[products->n_antex++] = *entry;
    return 0;
}

/* Parse six date/time fields at the start of a VALID FROM/UNTIL line. */
static double parse_atx_time(const char *line) {
    int y = 0, mo = 0, d = 0, h = 0, mi = 0;
    double s = 0.0;
    if (sscanf(line, "%d %d %d %d %d %lf", &y, &mo, &d, &h, &mi, &s) != 6)
        return 0.0;
    if (y < 1970 || y > 2200 || mo < 1 || mo > 12 || d < 1 || d > 31 || h < 0 || h > 23 ||
        mi < 0 || mi > 59)
        return 0.0;
    return uduc_gps_seconds(y, mo, d, h, mi, s);
}

int uduc_load_antex(uduc_products_t *products, const char *path) {
    if (!path || !path[0]) {
        fprintf(stderr, "Antenna file path is empty\n");
        return -1;
    }
    FILE *fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open ANTEX file: %s\n", path);
        return -1;
    }
    char line[UDUC_MAX_LINE];
    int header_done = 0;
    int in_entry = 0;
    int in_freq = 0;
    uduc_antex_entry_t cur;
    uduc_antex_freq_t *cf = NULL;
    double entry_dazi = 0.0;
    double entry_zen1 = 0.0, entry_zen2 = 0.0, entry_dzen = 0.0;
    int have_type = 0;
    int have_header = 0;

    memset(&cur, 0, sizeof(cur));
    while (fgets(line, sizeof(line), fp)) {
        strip_cr(line);
        if (!header_done) {
            if (strstr(line, "ANTEX VERSION"))
                have_header = 1;
            if (strstr(line, "END OF HEADER"))
                header_done = 1;
            continue;
        }
        if (strstr(line, "START OF ANTENNA")) {
            if (in_entry)
                free_entry_frequencies(&cur);
            memset(&cur, 0, sizeof(cur));
            cur.valid_to = UDUC_ANTEX_OPEN_END;
            cur.is_satellite = 0;
            cur.key = -1;
            cur.sys = -1;
            cur.prn = 0;
            in_entry = 1;
            in_freq = 0;
            cf = NULL;
            entry_dazi = 0.0;
            entry_zen1 = entry_zen2 = entry_dzen = 0.0;
            have_type = 0;
            continue;
        }
        if (!in_entry)
            continue;
        if (strstr(line, "END OF ANTENNA")) {
            if (have_type) {
                if (push_entry(products, &cur) != 0) {
                    free_entry_frequencies(&cur);
                    fclose(fp);
                    return -1;
                }
            } else {
                free_entry_frequencies(&cur);
            }
            memset(&cur, 0, sizeof(cur));
            in_entry = 0;
            in_freq = 0;
            cf = NULL;
            continue;
        }
        if (strstr(line, "TYPE / SERIAL NO")) {
            char type_field[32] = {0}, serial_field[32] = {0};
            copy_trimmed(line, 0, 20, type_field, sizeof(type_field));
            copy_trimmed(line, 20, 20, serial_field, sizeof(serial_field));
            snprintf(cur.type, sizeof(cur.type), "%s", type_field);
            snprintf(cur.serial, sizeof(cur.serial), "%s", serial_field);
            have_type = 1;
            /* Satellite keys are two-digit system+PRN in columns 20..22. */
            if ((int)strlen(line) >= 23 && isdigit((unsigned char)line[21]) &&
                isdigit((unsigned char)line[22])) {
                int sys = uduc_system_from_char(line[20]);
                int prn = (line[21] - '0') * 10 + (line[22] - '0');
                if (sys >= 0 && prn >= 1 && prn <= UDUC_MAX_SATS_PER_SYS) {
                    cur.is_satellite = 1;
                    cur.sys = sys;
                    cur.prn = prn;
                    cur.key = sys * UDUC_MAX_SATS_PER_SYS + (prn - 1);
                    snprintf(cur.serial, sizeof(cur.serial), "%c%02d", line[20], prn);
                }
            }
            continue;
        }
        if (strstr(line, "DAZI")) {
            double v = 0.0;
            if (parse_numbers(line, &v, 1) == 1)
                entry_dazi = v;
            continue;
        }
        if (strstr(line, "ZEN1 / ZEN2 / DZEN")) {
            double v[3];
            if (parse_numbers(line, v, 3) == 3) {
                entry_zen1 = v[0];
                entry_zen2 = v[1];
                entry_dzen = v[2];
            }
            continue;
        }
        if (strstr(line, "VALID FROM")) {
            cur.valid_from = parse_atx_time(line);
            continue;
        }
        if (strstr(line, "VALID UNTIL")) {
            cur.valid_to = parse_atx_time(line);
            if (!(cur.valid_to > cur.valid_from))
                cur.valid_to = UDUC_ANTEX_OPEN_END;
            continue;
        }
        if (strstr(line, "START OF FREQUENCY")) {
            in_freq = 0;
            cf = NULL;
            if (cur.nfreq >= UDUC_MAX_ATX_FREQ)
                continue;
            uduc_antex_freq_t *f = &cur.freq[cur.nfreq];
            memset(f, 0, sizeof(*f));
            copy_trimmed(line, 0, 20, f->code, sizeof(f->code));
            f->freq_hz = antenna_code_frequency(f->code);
            f->zen1 = entry_zen1;
            f->zen2 = entry_zen2;
            f->dzen = entry_dzen;
            if (entry_dzen > 0.0 && entry_zen2 >= entry_zen1) {
                int n = (int)llround((entry_zen2 - entry_zen1) / entry_dzen) + 1;
                if (n > 0 && n <= UDUC_ANTEX_MAX_VALS)
                    f->nzen = n;
            }
            if (f->nzen > 0) {
                f->pcv_noazi = (double *)calloc((size_t)f->nzen, sizeof(double));
                if (!f->pcv_noazi) {
                    fclose(fp);
                    free_entry_frequencies(&cur);
                    return -1;
                }
            }
            f->dazi = entry_dazi;
            if (f->dazi > 0.0 && f->nzen > 0) {
                int n = (int)llround(360.0 / f->dazi) + 1;
                if (n >= 2 && n <= 1000) {
                    f->nazi = n;
                    f->pcv_az = (double *)calloc((size_t)n * (size_t)f->nzen, sizeof(double));
                    if (!f->pcv_az) {
                        free_frequency(f);
                        fclose(fp);
                        return -1;
                    }
                }
            }
            ++cur.nfreq;
            cf = f;
            in_freq = 1;
            continue;
        }
        if (strstr(line, "END OF FREQUENCY")) {
            in_freq = 0;
            cf = NULL;
            continue;
        }
        if (!in_freq || !cf) {
            /* Header-like comments inside receiver entries are ignored. */
            continue;
        }
        if (strstr(line, "NORTH / EAST / UP") || strstr(line, "X / Y / Z") ||
            strstr(line, "X/Y/Z")) {
            double v[3];
            if (parse_numbers(line, v, 3) == 3) {
                cf->pco_m[0] = v[0] * 1.0e-3;
                cf->pco_m[1] = v[1] * 1.0e-3;
                cf->pco_m[2] = v[2] * 1.0e-3;
            }
            continue;
        }
        char *noazi = strstr(line, "NOAZI");
        if (noazi) {
            if (!cf->pcv_noazi && cf->nzen > 0) {
                cf->pcv_noazi = (double *)calloc((size_t)cf->nzen, sizeof(double));
                if (!cf->pcv_noazi) {
                    fclose(fp);
                    free_entry_frequencies(&cur);
                    return -1;
                }
            }
            double v[UDUC_ANTEX_MAX_VALS];
            int n = parse_numbers(noazi + 5, v, UDUC_ANTEX_MAX_VALS);
            if (!cf->pcv_noazi && n > 0 && n <= UDUC_ANTEX_MAX_VALS) {
                cf->nzen = n;
                cf->pcv_noazi = (double *)calloc((size_t)cf->nzen, sizeof(double));
                if (!cf->pcv_noazi) {
                    fclose(fp);
                    free_entry_frequencies(&cur);
                    return -1;
                }
            }
            if (cf->pcv_noazi) {
                int limit = n < cf->nzen ? n : cf->nzen;
                for (int i = 0; i < limit; ++i)
                    cf->pcv_noazi[i] = v[i] * 1.0e-3;
            }
            continue;
        }
        /* PCV azimuth row: azimuth followed by nzen values (all millimetres). */
        {
            const char *p = line;
            while (*p && isspace((unsigned char)*p))
                ++p;
            if (!*p || !(isdigit((unsigned char)*p) || *p == '+' || *p == '-' || *p == '.'))
                continue;
            double v[UDUC_ANTEX_MAX_VALS];
            int n = parse_numbers(line, v, UDUC_ANTEX_MAX_VALS);
            if (n < 2 || cf->nzen <= 0 || !cf->pcv_az || cf->nazi < 2)
                continue;
            if (n - 1 > cf->nzen)
                n = cf->nzen + 1;
            int row = (int)llround(v[0] / cf->dazi);
            if (row < 0 || row >= cf->nazi)
                continue;
            for (int i = 1; i < n; ++i)
                cf->pcv_az[(size_t)row * (size_t)cf->nzen + (size_t)(i - 1)] = v[i] * 1.0e-3;
        }
    }
    if (in_entry)
        free_entry_frequencies(&cur);
    fclose(fp);
    if (!have_header || !header_done) {
        fprintf(stderr, "ANTEX '%s' has no usable header\n", path);
        return -1;
    }
    if (products->n_antex == 0) {
        fprintf(stderr, "ANTEX '%s' contains no antenna entries\n", path);
        return -1;
    }
    return 0;
}

void uduc_antex_free(uduc_products_t *products) {
    if (!products)
        return;
    for (int i = 0; i < products->n_antex; ++i)
        free_entry_frequencies(&products->antex[i]);
    free(products->antex);
    products->antex = NULL;
    products->n_antex = 0;
    products->cap_antex = 0;
}

void uduc_antex_print_summary(const uduc_products_t *products) {
    if (!products)
        return;
    int sat_entries = 0, rec_entries = 0, sat_keys = 0;
    unsigned char seen[UDUC_MAX_SATS];
    memset(seen, 0, sizeof(seen));
    for (int i = 0; i < products->n_antex; ++i) {
        const uduc_antex_entry_t *e = &products->antex[i];
        if (e->is_satellite) {
            ++sat_entries;
            if (e->key >= 0 && e->key < UDUC_MAX_SATS && !seen[e->key]) {
                seen[e->key] = 1;
                ++sat_keys;
            }
        } else {
            ++rec_entries;
        }
    }
    printf("ATX: %d entries (%d satellite entries / %d keys, %d receiver entries)\n",
           products->n_antex, sat_entries, sat_keys, rec_entries);
}

static int string_equal_ci(const char *a, const char *b) {
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b))
            return 0;
        ++a;
        ++b;
    }
    return *a == '\0' && *b == '\0';
}

/* Return entry whose validity interval contains t.  Receiver candidates are
 * ranked by exact type/radome/serial match; satellites prefer the latest
 * valid_from among overlapping entries.  If no interval contains t, the
 * closest validity interval is used. */
static const uduc_antex_entry_t *select_with_time(const uduc_products_t *products, double t,
                                                  int want_sat, int key, const char *type,
                                                  const char *serial) {
    const uduc_antex_entry_t *best = NULL;
    int best_contained = 0, best_rank = -1;
    double best_from = -1.0, best_dist = 0.0;
    char rec_model[32] = {0}, rec_radome[32] = {0}, rec_type[32] = {0};
    if (type && type[0]) {
        snprintf(rec_type, sizeof(rec_type), "%s", type);
        uduc_trim(rec_type);
        char tmp[64];
        snprintf(tmp, sizeof(tmp), "%s", rec_type);
        char *tok1 = strtok(tmp, " \t");
        char *tok2 = strtok(NULL, " \t");
        if (tok1)
            snprintf(rec_model, sizeof(rec_model), "%s", tok1);
        if (tok2)
            snprintf(rec_radome, sizeof(rec_radome), "%s", tok2);
    }
    char rec_serial[32] = {0};
    if (serial) {
        snprintf(rec_serial, sizeof(rec_serial), "%s", serial);
        uduc_trim(rec_serial);
    }

    for (int i = 0; i < products->n_antex; ++i) {
        const uduc_antex_entry_t *e = &products->antex[i];
        if ((e->is_satellite != 0) != (want_sat != 0))
            continue;
        int rank = 0;
        if (want_sat) {
            if (e->key != key)
                continue;
        } else {
            if (!rec_model[0])
                continue;
            char tmp[64];
            snprintf(tmp, sizeof(tmp), "%s", e->type);
            char *tok1 = strtok(tmp, " \t");
            char *tok2 = strtok(NULL, " \t");
            if (!tok1 || !string_equal_ci(tok1, rec_model))
                continue;
            int radome_match = 0;
            if (tok2 && rec_radome[0])
                radome_match = string_equal_ci(tok2, rec_radome);
            else if (!tok2 && !rec_radome[0])
                radome_match = 1;
            int type_exact = string_equal_ci(e->type, rec_type);
            int serial_ok = 1;
            if (e->serial[0] && rec_serial[0])
                serial_ok = string_equal_ci(e->serial, rec_serial);
            rank = (type_exact ? 4 : 0) + (radome_match ? 2 : 0) + (serial_ok ? 1 : 0);
        }
        int contained = (t >= e->valid_from - 1.0e-6 && t <= e->valid_to + 1.0e-6);
        double dist = 0.0;
        if (!contained)
            dist = t < e->valid_from ? e->valid_from - t : t - e->valid_to;
        int better = 0;
        if (!best) {
            better = 1;
        } else if (contained != best_contained) {
            better = contained > best_contained;
        } else if (!contained) {
            if (dist < best_dist - 1.0e-6)
                better = 1;
            else if (fabs(dist - best_dist) <= 1.0e-6 && rank > best_rank)
                better = 1;
        } else if (want_sat) {
            if (e->valid_from > best_from + 1.0e-6)
                better = 1;
        } else if (rank > best_rank) {
            better = 1;
        } else if (rank == best_rank && e->valid_from > best_from + 1.0e-6) {
            better = 1;
        }
        if (better) {
            best = e;
            best_contained = contained;
            best_rank = rank;
            best_from = e->valid_from;
            best_dist = dist;
        }
    }
    return best;
}

const uduc_antex_entry_t *uduc_antex_select_satellite(const uduc_products_t *products, int key,
                                                      double time_gps) {
    if (!products || key < 0 || key >= UDUC_MAX_SATS)
        return NULL;
    return select_with_time(products, time_gps, 1, key, NULL, NULL);
}

const uduc_antex_entry_t *uduc_antex_select_receiver(const uduc_products_t *products,
                                                     const char *type, const char *serial,
                                                     double time_gps) {
    if (!products || !type || !type[0])
        return NULL;
    return select_with_time(products, time_gps, 0, -1, type, serial);
}

int uduc_antex_frequency_index(const uduc_antex_entry_t *entry, int sys, int band_id) {
    if (!entry || entry->nfreq <= 0)
        return -1;
    double target = uduc_band_freq_hz(sys, band_id, 0);
    if (!(target > 0.0) || !isfinite(target))
        return -1;
    const uduc_system_def_t *def = uduc_system_def(sys);
    char prefix = def ? def->prefix : '\0';
    /* Prefer the same constellation's frequency block. */
    for (int i = 0; i < entry->nfreq; ++i) {
        const uduc_antex_freq_t *f = &entry->freq[i];
        if (f->freq_hz <= 0.0 || f->code[0] != prefix)
            continue;
        if (fabs(f->freq_hz - target) < 1.0e5)
            return i;
    }
    /* Receiver calibrations often omit e.g. Galileo E1 but carry GPS L1 at
     * the same nominal frequency; allow a cross-system same-frequency match. */
    for (int i = 0; i < entry->nfreq; ++i) {
        const uduc_antex_freq_t *f = &entry->freq[i];
        if (f->freq_hz <= 0.0)
            continue;
        if (fabs(f->freq_hz - target) < 1.0e5)
            return i;
    }
    return -1;
}

int uduc_antex_pcv(const uduc_antex_freq_t *freq, double zenith_deg, double azimuth_deg,
                   double *pcv_m) {
    if (!freq || !pcv_m)
        return -1;
    *pcv_m = 0.0;
    if (!isfinite(zenith_deg) || !isfinite(azimuth_deg))
        return -1;
    int nzen = freq->nzen;
    if (nzen <= 0 || !freq->pcv_noazi)
        return 0;
    double z = 0.0;
    if (freq->dzen > 0.0)
        z = (zenith_deg - freq->zen1) / freq->dzen;
    if (!isfinite(z))
        return -1;
    if (z < 0.0)
        z = 0.0;
    if (z > (double)(nzen - 1))
        z = (double)(nzen - 1);
    int left = (int)floor(z);
    if (left < 0)
        left = 0;
    if (left >= nzen - 1) {
        left = nzen - 1;
        if (left < 0)
            left = 0;
    }
    int right = left + 1 < nzen ? left + 1 : left;
    double dz = z - (double)left;
    if (dz < 0.0)
        dz = 0.0;
    if (dz > 1.0)
        dz = 1.0;

    if (freq->dazi <= 0.0 || freq->nazi < 2 || !freq->pcv_az) {
        *pcv_m = freq->pcv_noazi[left] * (1.0 - dz) + freq->pcv_noazi[right] * dz;
        return isfinite(*pcv_m) ? 0 : -1;
    }
    double az = fmod(azimuth_deg, 360.0);
    if (az < 0.0)
        az += 360.0;
    double a = az / freq->dazi;
    if (!isfinite(a))
        return -1;
    int lower = (int)floor(a);
    double da = a - (double)lower;
    if (lower < 0) {
        lower = 0;
        da = 0.0;
    }
    int upper = lower + 1;
    if (upper >= freq->nazi) {
        if (lower >= freq->nazi) {
            lower = freq->nazi - 2;
            upper = freq->nazi - 1;
            da = 1.0;
        } else {
            upper = lower;
            da = 0.0;
        }
    }
    if (lower < 0)
        lower = 0;
    if (upper < 0)
        upper = 0;
    if (lower >= freq->nazi)
        lower = freq->nazi - 1;
    if (upper >= freq->nazi)
        upper = freq->nazi - 1;
    double row_lower_l = freq->pcv_az[(size_t)lower * (size_t)nzen + (size_t)left];
    double row_lower_r = freq->pcv_az[(size_t)lower * (size_t)nzen + (size_t)right];
    double row_upper_l = freq->pcv_az[(size_t)upper * (size_t)nzen + (size_t)left];
    double row_upper_r = freq->pcv_az[(size_t)upper * (size_t)nzen + (size_t)right];
    double first = row_lower_l * (1.0 - dz) + row_lower_r * dz;
    double second = row_upper_l * (1.0 - dz) + row_upper_r * dz;
    *pcv_m = first * (1.0 - da) + second * da;
    return isfinite(*pcv_m) ? 0 : -1;
}
