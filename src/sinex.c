#include "uduc.h"

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    char key[7]; /* SINEX point code and solution number, including spaces */
    int mask;
    int inconsistent;
    int has_span;
    double epoch;
    double start, end;
    double xyz[3];
} station_solution_t;

static double read_epoch(const char *field, double unspecified) {
    int year, day, sec;
    if (sscanf(field, "%2d:%3d:%5d", &year, &day, &sec) != 3 ||
        year < 0 || day < 1 || day > 366 || sec < 0 || sec >= 86400)
        return unspecified;
    year += year < 80 ? 2000 : 1900;
    return uduc_gps_seconds(year, 1, 1, 0, 0, 0.0) + (day - 1) * 86400.0 + sec;
}

static int has_site_code(const char *field, const char *site) {
    for (int i = 0; i < 4; ++i)
        if (toupper((unsigned char)field[i]) != site[i])
            return 0;
    return 1;
}

int uduc_sinex_reference_xyz(const char *path, const char *site, double time_gps,
                            double xyz[3]) {
    if (strlen(site) != 4) {
        fprintf(stderr, "Cannot match SINEX reference: missing RINEX MARKER NAME station code.\n");
        return -1;
    }
    FILE *file = fopen(path, "r");
    if (!file) {
        fprintf(stderr, "Cannot open SINEX file '%s'\n", path);
        return -1;
    }

    enum { OTHER, EPOCHS, ESTIMATES } block = OTHER;
    station_solution_t *solutions = NULL;
    size_t count = 0, capacity = 0;
    int failed = 0;
    char line[512];
    while (fgets(line, sizeof(line), file)) {
        if (line[0] == '+') {
            if (strncmp(line, "+SOLUTION/EPOCHS", 16) == 0)
                block = EPOCHS;
            else if (strncmp(line, "+SOLUTION/ESTIMATE", 18) == 0)
                block = ESTIMATES;
            else
                block = OTHER;
            continue;
        }
        if (line[0] == '-') {
            block = OTHER;
            continue;
        }
        if (line[0] != ' ' || block == OTHER)
            continue;
        size_t length = strlen(line);
        int axis = -1;
        double value = 0.0;
        const char *key;
        if (block == ESTIMATES) {
            if (length < 68 || strncmp(line + 7, "STA", 3) != 0 ||
                !has_site_code(line + 14, site) || line[40] != 'm' || line[41] != ' ')
                continue;
            axis = line[10] == 'X' ? 0 : line[10] == 'Y' ? 1 : line[10] == 'Z' ? 2 : -1;
            if (axis < 0 || line[11] != ' ')
                continue;
            char number[22];
            memcpy(number, line + 47, 21);
            number[21] = '\0';
            for (char *p = number; *p; ++p)
                if (*p == 'D' || *p == 'd')
                    *p = 'E';
            if (sscanf(number, "%lf", &value) != 1 || !isfinite(value))
                continue;
            key = line + 19;
        } else {
            if (length < 41 || !has_site_code(line + 1, site))
                continue;
            key = line + 6;
        }
        size_t i = 0;
        while (i < count && memcmp(solutions[i].key, key, sizeof(solutions[i].key)) != 0)
            ++i;
        if (i == count) {
            if (count == capacity) {
                size_t next = capacity ? capacity * 2 : 4;
                station_solution_t *grown = realloc(solutions, next * sizeof(*solutions));
                if (!grown) {
                    failed = 1;
                    break;
                }
                solutions = grown;
                capacity = next;
            }
            solutions[count] = (station_solution_t){0};
            memcpy(solutions[count].key, key, sizeof(solutions[count].key));
            ++count;
        }
        station_solution_t *s = &solutions[i];
        if (block == EPOCHS) {
            s->start = read_epoch(line + 16, -INFINITY);
            s->end = read_epoch(line + 29, INFINITY);
            s->has_span = isfinite(s->start) || isfinite(s->end);
        } else {
            double epoch = read_epoch(line + 27, INFINITY);
            if ((s->mask && epoch != s->epoch) ||
                ((s->mask & (1 << axis)) && s->xyz[axis] != value))
                s->inconsistent = 1;
            s->epoch = epoch;
            s->xyz[axis] = value;
            s->mask |= 1 << axis;
        }
    }
    failed |= ferror(file) != 0;
    fclose(file);

    const station_solution_t *best = NULL;
    int best_rank = -1, tied = 0;
    double best_distance = INFINITY;
    for (size_t i = 0; i < count && !failed; ++i) {
        const station_solution_t *s = &solutions[i];
        if (s->mask != 7 || s->inconsistent ||
            (s->xyz[0] == 0.0 && s->xyz[1] == 0.0 && s->xyz[2] == 0.0))
            continue;
        int rank = !s->has_span ? 1 : (time_gps >= s->start && time_gps < s->end ? 2 : 0);
        double distance = fabs(s->epoch - time_gps);
        if (rank > best_rank || (rank == best_rank && distance < best_distance)) {
            best = s;
            best_rank = rank;
            best_distance = distance;
            tied = 0;
        } else if (rank == best_rank && distance == best_distance) {
            tied = 1;
        }
    }
    if (best && !tied)
        memcpy(xyz, best->xyz, sizeof(best->xyz));
    else
        failed = 1;
    free(solutions);
    if (failed)
        fprintf(stderr, "No unambiguous SINEX position estimates for station %s in '%s'\n",
                site, path);
    return failed ? -1 : 0;
}
