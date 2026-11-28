#include "spectrum.h"

#include <stdlib.h>
#include <math.h>

/* Compensated summation. */
typedef struct {

    double sum;
    double correction;

} SSAccumulator;

static void accumulate(
    SSAccumulator *a, double value)
{
    double y = value - a->correction;
    double t = a->sum + y;

    a->correction = (t - a->sum) - y;
    a->sum = t;
}

int ss_spectrum_walk(
    const SSBasis *b,
    const SSEigenBlock *blocks,
    const SSEnergyLevels *levels,
    const double *weights,
    size_t tile_cols,
    SSContributionSink sink,
    void *context,
    SSSpectrumStats *stats)
{
    if (!stats)
        return -1;

    *stats = (SSSpectrumStats){0};

    if (!b || !blocks || !levels ||
        !weights || !sink || tile_cols == 0)
        return -1;

    if (b->nspins < 1 ||
        b->nspins > SS_MAX_SPINS ||
        !levels->levels ||
        !levels->state_to_level ||
        levels->state_count != b->dimension ||
        levels->level_count == 0 ||
        levels->level_count > b->dimension)
        return -1;

    for (size_t i = 0; i < b->dimension; i++)
        if (levels->state_to_level[i] >=
            levels->level_count)
            return -1;

    SSSpectrumStats result = {0};

    SSAccumulator ac = {0};
    SSAccumulator dc = {0};

    double *out = NULL;
    double *work = NULL;

    /* Calculate the theoretical strength sum. */
    for (unsigned i = 0; i < b->nspins; i++) {

        if (!isfinite(weights[i]))
            return -1;

        result.expected_strength +=
            weights[i] * weights[i];
    }

    result.expected_strength *=
        0.5 * b->dimension;

    if (!isfinite(result.expected_strength))
        return -1;

    /* Process adjacent magnetization sectors. */
    for (unsigned k = 0; k < b->nspins; k++) {

        const SSEigenBlock *lo = &blocks[k];
        const SSEigenBlock *hi = &blocks[k + 1];

        const size_t d0 = lo->dimension;
        const size_t d1 = hi->dimension;

        if (lo->sector != k ||
            hi->sector != k + 1 ||
            d0 != b->sector_dim[k] ||
            d1 != b->sector_dim[k + 1] ||
            d0 == 0 || d1 == 0)
            goto fail;

        const size_t tile =
            tile_cols < d1 ? tile_cols : d1;

        if (d0 > SIZE_MAX / sizeof(double) / tile)
            goto fail;

        out = malloc(d0 * tile * sizeof(double));
        work = malloc(d0 * tile * sizeof(double));

        if (!out || !work)
            goto fail;

        result.candidates +=
            (uint64_t)d0 * (uint64_t)d1;

        for (size_t first = 0;
             first < d1;
             first += tile) {

            size_t count = d1 - first;

            if (count > tile)
                count = tile;

            if (ss_observer_tile(
                    b, lo, hi, weights,
                    first, count,
                    out, work) != 0)
                goto fail;

            for (size_t j = 0; j < count; j++) {

                uint32_t level_b =
                    levels->state_to_level[
                        b->sector_offset[k + 1] +
                        first + j];

                for (size_t i = 0; i < d0; i++) {

                    double amplitude =
                        out[i + j * d0];

                    double strength =
                        amplitude * amplitude;

                    if (!isfinite(strength))
                        goto fail;

                    /* Skip exact numerical zeros only. */
                    if (strength == 0.0)
                        continue;

                    uint32_t level_a =
                        levels->state_to_level[
                            b->sector_offset[k] + i];

                    SSContribution entry;

                    entry.level_a =
                        level_a < level_b ?
                        level_a : level_b;

                    entry.level_b =
                        level_a < level_b ?
                        level_b : level_a;

                    entry.strength = strength;

                    if (level_a == level_b)
                        accumulate(&dc, strength);
                    else
                        accumulate(&ac, strength);

                    if (sink(&entry, context) != 0)
                        goto fail;

                    result.contributions++;
                }
            }
        }

        free(out);
        free(work);

        out = NULL;
        work = NULL;
    }

    result.ac_strength = ac.sum;
    result.dc_strength = dc.sum;

    result.total_strength =
        ac.sum + dc.sum;

    *stats = result;

    return 0;

fail:

    free(out);
    free(work);

    return -1;
}
