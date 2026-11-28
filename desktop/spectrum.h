#ifndef SPINSPEC_SPECTRUM_H
#define SPINSPEC_SPECTRUM_H

#include "energy_levels.h"
#include "observer.h"

typedef struct {

    uint32_t level_a;
    uint32_t level_b;

    double strength;

} SSContribution;

typedef struct {

    uint64_t candidates;
    uint64_t contributions;

    double total_strength;
    double ac_strength;
    double dc_strength;
    double expected_strength;

} SSSpectrumStats;

/* Return nonzero to stop the calculation. */
typedef int (*SSContributionSink)(
    const SSContribution *entry,
    void *context
);

int ss_spectrum_walk(
    const SSBasis *b,
    const SSEigenBlock *blocks,
    const SSEnergyLevels *levels,
    const double *weights,
    size_t tile_cols,
    SSContributionSink sink,
    void *context,
    SSSpectrumStats *stats
);

#endif
