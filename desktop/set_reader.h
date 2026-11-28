#ifndef SPINSPEC_SET_READER_H
#define SPINSPEC_SET_READER_H

#include "model.h"

typedef struct {

    char title[1024];

    SSModel model;

    int field_sweep;
    double field_stop_mt;
    double field_step_mt;

    unsigned graph_count;
    unsigned graph[SS_MAX_SPINS];

    double graph_height[SS_MAX_SPINS];

    double fwhm_hz;
    double half_width_hz;

    double x_left;
    double x_right;

    double y_min[SS_MAX_SPINS];
    double y_max[SS_MAX_SPINS];

} SSSet;

int ss_set_read(
    const char *path,
    SSSet *out,
    char *error,
    size_t error_size
);

#endif
