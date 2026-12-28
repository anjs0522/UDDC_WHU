/**
 * @file rinex.c
 * @brief Minimal streaming RINEX 3 observation reader for the UDUC prototype.
 *
 * Only the information needed by the prototype is decoded: observation epoch
 * times, satellite observations, LLI flags and the station antenna delta.  The
 * file is read epoch by epoch so memory use does not grow with the session.
 */
#include "uduc.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct uduc_products_s; /* forward declaration; full type lives in uduc.h */

static int read_line(uduc_rinex_t *reader, int *length) {
    size_t used = 0;
    int c;
    if (!reader->line) {
        reader->line_cap = 512;
        reader->line = (char *)malloc(reader->line_cap);
        if (!reader->line)
            return -1;
    }
    while ((c = fgetc(reader->fp)) != EOF) {
        if (used + 2 > reader->line_cap) {
            size_t next = reader->line_cap * 2;
            char *grown = (char *)realloc(reader->line, next);
            if (!grown)
                return -1;
            reader->line = grown;
            reader->line_cap = next;
        }
        if (c == '\r')
            continue;
        if (c == '\n')
            break;
        reader->line[used++] = (char)c;
    }
    if (c == EOF && used == 0) {
        reader->eof = 1;
        return 0;
    }
    reader->line[used] = '\0';
    ++reader->line_no;
    *length = (int)used;
    return 1;
}

static int find_obs_type(const uduc_rinex_t *reader, int sys, const char *name) {
    if (sys < 0 || sys >= UDUC_MAX_SYSTEMS)
        return -1;
    for (int i = 0; i < reader->nobs[sys]; ++i)
        if (strncmp(reader->obs_types[sys][i], name, 3) == 0)
            return i;
    return -1;
}

static void copy_header_field(const char *line, int start, int width, char *out, size_t out_size) {
    char buf[64];
    if (width <= 0 || out_size == 0) {
        if (out_size)
            out[0] = '\0';
        return;
    }
    if (width >= (int)sizeof(buf))
        width = (int)sizeof(buf) - 1;
    memcpy(buf, line + start, (size_t)width);
    buf[width] = '\0';
    uduc_trim(buf);
    size_t n = strlen(buf);
    if (n >= out_size)
        n = out_size - 1;
    memcpy(out, buf, n);
    out[n] = '\0';
}

static int parse_header(uduc_rinex_t *reader) {
    char line[512];
    int length = 0;
    int saw_end = 0;
    int current_sys = -1;
    int current_total = 0;
    int current_filled = 0;
    reader->version_major = 0;
    reader->approx_xyz[0] = reader->approx_xyz[1] = reader->approx_xyz[2] = 0.0;
    reader->antenna_delta_hen[0] = reader->antenna_delta_hen[1] = reader->antenna_delta_hen[2] = 0.0;
    reader->antenna_serial[0] = '\0';
    reader->antenna_type[0] = '\0';
    for (int i = 0; i < UDUC_MAX_SATS_PER_SYS; ++i) {
        reader->glo_fcn[i] = UDUC_GLO_FCN_UNKNOWN;
        reader->glo_fcn_known[i] = 0;
    }

    while (read_line(reader, &length) > 0) {
        snprintf(line, sizeof(line), "%s", reader->line);
        if (strstr(line, "RINEX VERSION / TYPE")) {
            char vbuf[16] = {0};
            memcpy(vbuf, line, strlen(line) < 9 ? strlen(line) : 9);
            reader->version_major = atoi(vbuf);
            if (reader->version_major != 3) {
                fprintf(stderr, "RINEX version %.2f is not supported (RINEX 3 required)\n",
                        atof(vbuf));
                return -1;
            }
        }
        if (strstr(line, "MARKER NAME")) {
            char marker[61];
            copy_header_field(line, 0, 60, marker, sizeof(marker));
            if (strlen(marker) >= 4) {
                for (int i = 0; i < 4; ++i)
                    reader->site_code[i] = (char)toupper((unsigned char)marker[i]);
                reader->site_code[4] = '\0';
            }
        } else if (strstr(line, "APPROX POSITION XYZ")) {
            if (sscanf(line, "%lf %lf %lf", &reader->approx_xyz[0], &reader->approx_xyz[1],
                       &reader->approx_xyz[2]) != 3)
                return -1;
        } else if (strstr(line, "ANTENNA: DELTA H/E/N")) {
            if (sscanf(line, "%lf %lf %lf", &reader->antenna_delta_hen[0],
                       &reader->antenna_delta_hen[1], &reader->antenna_delta_hen[2]) != 3)
                return -1;
        } else if (strstr(line, "ANT # / TYPE")) {
            /* Columns 0..19 are the antenna serial, columns 20..39 are the
             * antenna type plus radome (the form used by ANTEX type/radome). */
            copy_header_field(line, 0, 20, reader->antenna_serial,
                              sizeof(reader->antenna_serial));
            copy_header_field(line, 20, 20, reader->antenna_type,
                              sizeof(reader->antenna_type));
        } else if (strstr(line, "GLONASS SLOT / FRQ #")) {
            /* Entries look like "R01  1" or "R10 -7"; a header may span lines. */
            const char *p = line;
            while ((p = strchr(p, 'R')) != NULL) {
                if (isdigit((unsigned char)p[1]) && isdigit((unsigned char)p[2])) {
                    int prn = (p[1] - '0') * 10 + (p[2] - '0');
                    char *end = NULL;
                    long fcn = strtol(p + 3, &end, 10);
                    if (end != p + 3 && prn >= 1 && prn <= UDUC_MAX_SATS_PER_SYS &&
                        fcn >= -20 && fcn <= 20) {
                        reader->glo_fcn[prn - 1] = (int)fcn;
                        reader->glo_fcn_known[prn - 1] = 1;
                    }
                }
                ++p;
            }
        } else if (strstr(line, "SYS / # / OBS TYPES")) {
            if (line[0] != ' ' && line[0] != '\t') {
                current_sys = uduc_system_from_char(line[0]);
                current_total = 0;
                current_filled = 0;
                if (current_sys >= 0) {
                    current_total = atoi(line + 3);
                    if (current_total < 0)
                        current_total = 0;
                    if (current_total > UDUC_MAX_OBS_TYPES)
                        current_total = UDUC_MAX_OBS_TYPES;
                    reader->nobs[current_sys] = 0;
                }
            }
            if (current_sys >= 0) {
                char buf[64];
                size_t copy_len = strlen(line) > 60 ? 60 : strlen(line);
                if (copy_len > 6) {
                    memcpy(buf, line + 6, copy_len - 6);
                    buf[copy_len - 6] = '\0';
                    const char *scan = buf;
                    while (*scan) {
                        while (*scan && isspace((unsigned char)*scan))
                            ++scan;
                        if (!*scan)
                            break;
                        const char *begin = scan;
                        while (*scan && !isspace((unsigned char)*scan))
                            ++scan;
                        size_t token_len = (size_t)(scan - begin);
                        if (token_len != 3 || !isalpha((unsigned char)begin[0]))
                            continue;
                        if (current_filled < current_total &&
                            current_filled < UDUC_MAX_OBS_TYPES) {
                            memcpy(reader->obs_types[current_sys][current_filled], begin, 3);
                            reader->obs_types[current_sys][current_filled][3] = '\0';
                            ++current_filled;
                            reader->nobs[current_sys] = current_filled;
                        }
                    }
                }
            }
        }
        if (strstr(line, "END OF HEADER")) {
            saw_end = 1;
            break;
        }
    }
    if (!saw_end) {
        fprintf(stderr, "RINEX header has no END OF HEADER\n");
        return -1;
    }
    if (reader->version_major != 3) {
        fprintf(stderr, "Not a RINEX 3 observation file\n");
        return -1;
    }
    return 0;
}

int uduc_rinex_open(uduc_rinex_t *reader, const char *path) {
    memset(reader, 0, sizeof(*reader));
    reader->fp = fopen(path, "r");
    if (!reader->fp) {
        fprintf(stderr, "Cannot open observation file: %s\n", path);
        return -1;
    }
    if (parse_header(reader) != 0) {
        uduc_rinex_close(reader);
        return -1;
    }
    return 0;
}

void uduc_rinex_close(uduc_rinex_t *reader) {
    if (reader->fp)
        fclose(reader->fp);
    free(reader->line);
    memset(reader, 0, sizeof(*reader));
}

static int read_field(const uduc_rinex_t *reader, const char *line, int length, int sys, int index,
                      double *value, int *lli) {
    if (index < 0 || index >= reader->nobs[sys])
        return 0;
    int start = 3 + 16 * index;
    if (start >= length)
        return 0;
    char buf[16];
    memset(buf, 0, sizeof(buf));
    int avail = length - start;
    if (avail > 14)
        avail = 14;
    if (avail <= 0)
        return 0;
    memcpy(buf, line + start, (size_t)avail);
    uduc_trim(buf);
    if (!buf[0])
        return 0;
    char *end = NULL;
    errno = 0;
    double v = strtod(buf, &end);
    if (end == buf || errno != 0 || !isfinite(v))
        return 0;
    *value = v;
    if (lli) {
        *lli = 0;
        int lli_pos = start + 14;
        if (lli_pos < length && isdigit((unsigned char)line[lli_pos]))
            *lli = line[lli_pos] - '0';
    }
    return 1;
}

static int parse_epoch_header(const char *line, double *time_gps, int *flag, int *nsat) {
    int year, month, day, hour, minute;
    double second;
    if (sscanf(line, "> %d %d %d %d %d %lf %d %d", &year, &month, &day, &hour, &minute, &second,
               flag, nsat) < 8)
        return -1;
    *time_gps = uduc_gps_seconds(year, month, day, hour, minute, second);
    return 0;
}

static void fill_signal(uduc_epoch_sat_t *sat, int channel, const uduc_config_t *cfg,
                        const uduc_products_t *products, const uduc_rinex_t *reader,
                        const char *line, int length, int sys, int key, double time_gps) {
    int band_id = cfg->bands[sys][channel];
    int ref_band_id = cfg->bands[sys][0];
    const uduc_band_def_t *def = uduc_band_def(sys, band_id);
    if (!def)
        return;
    int glo_fcn = 0;
    if (sys == UDUC_SYS_GLO) {
        int prn = sat->prn;
        if (prn < 1 || prn > UDUC_MAX_SATS_PER_SYS || !reader->glo_fcn_known[prn - 1]) {
            /* FDMA frequencies cannot be formed without the header FCN. */
            if (uduc_band_is_glo_fdma(band_id) || uduc_band_is_glo_fdma(ref_band_id))
                return;
        } else {
            glo_fcn = reader->glo_fcn[prn - 1];
        }
    }
    double f0 = uduc_band_freq_hz(sys, ref_band_id, glo_fcn);
    double freq = uduc_band_freq_hz(sys, band_id, glo_fcn);
    if (!(f0 > 0.0) || !(freq > 0.0))
        return;

    int chosen_code = -1, chosen_phase = -1;
    double code_value = 0.0, phase_cycles = 0.0;
    int phase_lli = 0;
    for (int p = 0; p < def->npairs; ++p) {
        int ci = find_obs_type(reader, sys, def->code[p]);
        int pi = find_obs_type(reader, sys, def->phase[p]);
        if (ci < 0 || pi < 0)
            continue;
        double cv = 0.0, pv = 0.0;
        int lli = 0;
        if (read_field(reader, line, length, sys, ci, &cv, NULL) &&
            read_field(reader, line, length, sys, pi, &pv, &lli)) {
            chosen_code = ci;
            chosen_phase = pi;
            code_value = cv;
            phase_cycles = pv;
            phase_lli = lli;
            break;
        }
    }
    if (chosen_code < 0 || chosen_phase < 0)
        return;

    uduc_raw_band_t *band = &sat->band[channel];
    memset(band, 0, sizeof(*band));
    band->has_code = 1;
    band->has_phase = 1;
    band->code_idx = chosen_code;
    band->phase_idx = chosen_phase;
    snprintf(band->code, sizeof(band->code), "%s", def->code[0]);
    snprintf(band->phase, sizeof(band->phase), "%s", def->phase[0]);
    /* Store the actually selected observation type names. */
    snprintf(band->code, sizeof(band->code), "%s",
             reader->obs_types[sys][chosen_code]);
    snprintf(band->phase, sizeof(band->phase), "%s",
             reader->obs_types[sys][chosen_phase]);
    band->freq_hz = freq;
    band->lambda_m = UDUC_C / freq;
    band->gamma = (f0 * f0) / (freq * freq);
    band->raw_code_m = code_value;
    band->raw_phase_m = phase_cycles * band->lambda_m;
    band->lli = phase_lli;

    char doppler_name[4] = {'D', band->code[1], band->code[2], '\0'};
    int di = find_obs_type(reader, sys, doppler_name);
    if (di >= 0) {
        double dv = 0.0;
        if (read_field(reader, line, length, sys, di, &dv, NULL)) {
            band->has_doppler = 1;
            band->raw_doppler_hz = dv;
        }
    }

    int found = 0;
    band->code_osb_m = uduc_osb_lookup(products, key, band->code, time_gps, &found);
    band->missing_code_osb = !found;
    band->phase_osb_m = uduc_osb_lookup(products, key, band->phase, time_gps, &found);
    band->missing_phase_osb = !found;
    if (cfg->require_code_osb && band->missing_code_osb) {
        memset(band, 0, sizeof(*band));
        return;
    }
    band->code_obs_m = band->raw_code_m - band->code_osb_m;
    band->phase_obs_m = band->raw_phase_m - band->phase_osb_m;
    ++sat->nvalid;
}

int uduc_rinex_read_epoch(uduc_rinex_t *reader, const uduc_config_t *cfg,
                          const uduc_products_t *products, double *time_gps, int *flag,
                          uduc_epoch_sat_t sats[UDUC_MAX_SATS]) {
    memset(sats, 0, sizeof(uduc_epoch_sat_t) * UDUC_MAX_SATS);
    int length = 0;

    for (;;) {
        int got = read_line(reader, &length);
        if (got <= 0)
            return 0;
        if (reader->line[0] != '>')
            continue;
        int nsat = 0;
        if (parse_epoch_header(reader->line, time_gps, flag, &nsat) != 0) {
            fprintf(stderr, "RINEX line %ld: malformed epoch header\n", reader->line_no);
            return -1;
        }
        if (*flag > 1) {
            /* Special event: the nsat field gives the number of event lines. */
            for (int i = 0; i < nsat; ++i) {
                if (read_line(reader, &length) <= 0)
                    return 0;
            }
            continue;
        }
        if (nsat < 0 || nsat > 5000) {
            fprintf(stderr, "RINEX line %ld: unreasonable satellite count %d\n", reader->line_no,
                    nsat);
            return -1;
        }
        for (int i = 0; i < nsat; ++i) {
            if (read_line(reader, &length) <= 0) {
                fprintf(stderr, "RINEX: truncated epoch at line %ld\n", reader->line_no);
                return -1;
            }
            if (length < 3)
                continue;
            char sysc = reader->line[0];
            int sys = uduc_system_from_char(sysc);
            if (sys < 0 || !cfg->sys_enable[sys])
                continue;
            int prn = atoi(reader->line + 1);
            if (prn < 1 || prn > 64)
                continue;
            int key = sys * UDUC_MAX_SATS_PER_SYS + (prn - 1);
            uduc_epoch_sat_t *sat = &sats[key];
            if (!sat->valid) {
                sat->sys = sys;
                sat->prn = prn;
                sat->key = key;
                sat->nband = cfg->nbands[sys];
                sat->nvalid = 0;
                sat->valid = 1;
            }
            for (int ch = 0; ch < cfg->nbands[sys]; ++ch)
                fill_signal(sat, ch, cfg, products, reader, reader->line, length, sys, key, *time_gps);
        }
        return 1;
    }
}
