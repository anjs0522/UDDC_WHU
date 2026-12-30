/**
 * @file filter.c
 * @brief Scalar sequential Kalman filter with a dynamic active state set.
 *
 * All covariance storage is kept in full slot coordinates, but every update
 * only traverses the active slot list.  A slot can be reset (zeroing all of
 * its cross covariances) when a phase arc or an ionosphere state restarts,
 * which is the central state-management operation of the UDUC filter.
 */
#include "uduc.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define UDUC_N UDUC_MAX_SLOTS

static void zero_slot_cross(uduc_filter_t *filter, int slot) {
    for (int i = 0; i < filter->nslots; ++i) {
        filter->P[(size_t)slot * UDUC_N + i] = 0.0;
        filter->P[(size_t)i * UDUC_N + slot] = 0.0;
    }
}

int uduc_filter_init(uduc_filter_t *filter) {
    if (!filter)
        return -1;
    memset(filter, 0, sizeof(*filter));
    filter->P = (double *)calloc((size_t)UDUC_N * UDUC_N, sizeof(double));
    if (!filter->P)
        return -1;
    filter->slot_clock = -1;
    filter->slot_bds_delta = -1;
    filter->slot_zwd = -1;
    for (int i = 0; i < 3; ++i)
        filter->slot_pos[i] = -1;
    for (int sys = 0; sys < UDUC_MAX_SYSTEMS; ++sys) {
        filter->slot_isb[sys] = -1;
        for (int b = 0; b < UDUC_MAX_BANDS; ++b)
            filter->slot_ifb[sys][b] = -1;
    }
    for (int key = 0; key < UDUC_MAX_SATS; ++key) {
        filter->slot_ion[key] = -1;
        for (int b = 0; b < UDUC_MAX_BANDS; ++b)
            filter->slot_amb[key][b] = -1;
    }
    return 0;
}

void uduc_filter_free(uduc_filter_t *filter) {
    if (!filter)
        return;
    free(filter->P);
    memset(filter, 0, sizeof(*filter));
}

int uduc_filter_new_slot(uduc_filter_t *filter, uduc_state_type_t type, int sys, int key,
                         int band) {
    if (!filter || filter->nslots >= UDUC_N)
        return -1;
    int slot = filter->nslots++;
    filter->info[slot].type = (int)type;
    filter->info[slot].sys = sys;
    filter->info[slot].key = key;
    filter->info[slot].band = band;
    filter->is_active[slot] = 0;
    filter->x[slot] = 0.0;
    filter->dx[slot] = 0.0;
    zero_slot_cross(filter, slot);
    return slot;
}

void uduc_filter_reset(uduc_filter_t *filter, int slot, double mean, double variance) {
    if (!filter || slot < 0 || slot >= filter->nslots)
        return;
    if (!filter->is_active[slot]) {
        filter->active[filter->nactive++] = slot;
        filter->is_active[slot] = 1;
    }
    zero_slot_cross(filter, slot);
    filter->P[(size_t)slot * UDUC_N + slot] = variance > 0.0 ? variance : 1.0e-12;
    filter->x[slot] = mean;
    filter->dx[slot] = 0.0;
}

void uduc_filter_activate(uduc_filter_t *filter, int slot, double mean, double variance) {
    uduc_filter_reset(filter, slot, mean, variance);
}

void uduc_filter_deactivate(uduc_filter_t *filter, int slot) {
    if (!filter || slot < 0 || slot >= filter->nslots || !filter->is_active[slot])
        return;
    for (int i = 0; i < filter->nactive; ++i) {
        if (filter->active[i] == slot) {
            filter->active[i] = filter->active[filter->nactive - 1];
            --filter->nactive;
            break;
        }
    }
    filter->is_active[slot] = 0;
    zero_slot_cross(filter, slot);
    filter->x[slot] = 0.0;
    filter->dx[slot] = 0.0;
}

void uduc_filter_add_process_noise(uduc_filter_t *filter, int slot, double variance) {
    if (!filter || slot < 0 || slot >= filter->nslots || !filter->is_active[slot])
        return;
    if (variance > 0.0)
        filter->P[(size_t)slot * UDUC_N + slot] += variance;
}

double uduc_filter_state(const uduc_filter_t *filter, int slot) {
    if (!filter || slot < 0 || slot >= filter->nslots || !filter->is_active[slot])
        return 0.0;
    return filter->x[slot] + filter->dx[slot];
}

double uduc_filter_variance(const uduc_filter_t *filter, int slot) {
    if (!filter || slot < 0 || slot >= filter->nslots || !filter->is_active[slot])
        return 0.0;
    return filter->P[(size_t)slot * UDUC_N + slot];
}

void uduc_filter_begin_epoch(uduc_filter_t *filter) {
    if (!filter)
        return;
    memset(filter->dx, 0, sizeof(filter->dx));
}

int uduc_filter_update_row(uduc_filter_t *filter, const int *h_slot, const double *h_val,
                           int h_count, double residual, double variance, double gate_sigma) {
    if (!filter || !h_slot || !h_val || h_count <= 0 || variance <= 0.0)
        return 0;
    double pht[UDUC_N];
    for (int a = 0; a < filter->nactive; ++a) {
        int i = filter->active[a];
        double sum = 0.0;
        for (int k = 0; k < h_count; ++k) {
            int slot = h_slot[k];
            if (slot < 0 || slot >= filter->nslots || !filter->is_active[slot])
                return 0;
            sum += filter->P[(size_t)i * UDUC_N + slot] * h_val[k];
        }
        pht[i] = sum;
    }
    double hph = 0.0;
    double hdx = 0.0;
    for (int k = 0; k < h_count; ++k) {
        int slot = h_slot[k];
        hph += h_val[k] * pht[slot];
        hdx += h_val[k] * filter->dx[slot];
    }
    double innovation = residual - hdx;
    double s = hph + variance;
    if (!isfinite(innovation) || !isfinite(s) || s <= 0.0)
        return 0;
    if (gate_sigma > 0.0 && fabs(innovation) > gate_sigma * sqrt(s))
        return 0;
    /* Gross-outlier guard: reject physically impossible innovations (> 50 m,
     * e.g. millisecond receiver jumps or anomalous satellite clocks) even when
     * tight statistical gating (gate_sigma) is disabled. */
    if (fabs(innovation) > 50.0)
        return 0;

    for (int a = 0; a < filter->nactive; ++a) {
        int i = filter->active[a];
        filter->dx[i] += (pht[i] / s) * innovation;
    }
    for (int a = 0; a < filter->nactive; ++a) {
        int i = filter->active[a];
        for (int b = a; b < filter->nactive; ++b) {
            int j = filter->active[b];
            double value = filter->P[(size_t)i * UDUC_N + j] - pht[i] * pht[j] / s;
            filter->P[(size_t)i * UDUC_N + j] = value;
            filter->P[(size_t)j * UDUC_N + i] = value;
        }
    }
    for (int a = 0; a < filter->nactive; ++a) {
        int i = filter->active[a];
        double *diag = &filter->P[(size_t)i * UDUC_N + i];
        if (!isfinite(*diag) || *diag < 1.0e-14)
            *diag = 1.0e-14;
    }
    return 1;
}

void uduc_filter_commit(uduc_filter_t *filter) {
    if (!filter)
        return;
    for (int a = 0; a < filter->nactive; ++a) {
        int slot = filter->active[a];
        filter->x[slot] += filter->dx[slot];
        filter->dx[slot] = 0.0;
    }
}
