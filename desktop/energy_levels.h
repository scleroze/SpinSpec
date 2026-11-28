#ifndef SPINSPEC_ENERGY_LEVELS_H
#define SPINSPEC_ENERGY_LEVELS_H

#include "diagonalize.h"

typedef struct {

    double energy_hz;
    size_t dimension;

} SSEnergyLevel;

typedef struct {

    size_t state_count;
    size_t level_count;

    double tolerance_hz;

    SSEnergyLevel *levels;

    uint32_t *state_to_level;

} SSEnergyLevels;

int ss_energy_levels_build(
    const SSBasis *b,
    const SSEigenBlock *blocks,
    SSEnergyLevels *out
);

void ss_energy_levels_free(
    SSEnergyLevels *levels
);

#endif
