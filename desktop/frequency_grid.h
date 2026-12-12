#ifndef SPINSPEC_FREQUENCY_GRID_H
#define SPINSPEC_FREQUENCY_GRID_H

#include <stddef.h>

typedef struct {
    double step_hz;
    double max_hz;

    size_t count;

    double *strength;
    double *correction;
} SSFrequencyGrid;

int ss_grid_init(
    SSFrequencyGrid *g,
    double max_hz,
    double step_hz
);

int ss_grid_add(
    SSFrequencyGrid *g,
    double frequency_hz,
    double strength
);

void ss_grid_free(
    SSFrequencyGrid *g
);

#endif
