#include "energy_levels.h"

#include <stdlib.h>
#include <math.h>
#include <float.h>

typedef struct {

    double energy;
    uint32_t state;

} SortedState;

static int compare_states(
    const void *a, const void *b)
{
    const SortedState *x = a;
    const SortedState *y = b;

    if (x->energy < y->energy)
        return -1;

    if (x->energy > y->energy)
        return 1;

    return (x->state > y->state) -
           (x->state < y->state);
}

int ss_energy_levels_build(
    const SSBasis *b,
    const SSEigenBlock *blocks,
    SSEnergyLevels *out)
{
    if (!b || !blocks || !out ||
        out->levels || out->state_to_level)
        return -1;

    if (b->nspins < 1 ||
        b->nspins > SS_MAX_SPINS)
        return -1;

    const size_t D = b->dimension;

    if (D != ((size_t)1 << b->nspins))
        return -1;

    SSEnergyLevels result = {0};

    SortedState *sorted =
        malloc(D * sizeof(*sorted));

    result.levels =
        calloc(D, sizeof(*result.levels));

    result.state_to_level =
        malloc(D * sizeof(uint32_t));

    if (!sorted ||
        !result.levels ||
        !result.state_to_level)
        goto fail;

    result.state_count = D;

    double max_abs_e = 1.0;

    /* Collect eigenvalues from every sector. */
    for (unsigned k = 0; k <= b->nspins; k++) {

        const SSEigenBlock *block = &blocks[k];

        if (!block->values ||
            block->sector != k ||
            block->dimension != b->sector_dim[k])
            goto fail;

        for (size_t j = 0;
             j < block->dimension; j++) {

            size_t index =
                b->sector_offset[k] + j;

            double E = block->values[j];

            if (!isfinite(E))
                goto fail;

            sorted[index].energy = E;
            sorted[index].state = (uint32_t)index;

            max_abs_e =
                fmax(max_abs_e, fabs(E));
        }
    }

    result.tolerance_hz = fmax(
        1e-10,
        64.0 * DBL_EPSILON * max_abs_e
    );

    qsort(sorted, D, sizeof(*sorted),
          compare_states);

    double first_energy = sorted[0].energy;

    /* Build global energy clusters. */
    for (size_t i = 0; i < D; i++) {

        double E = sorted[i].energy;

        if (i == 0 ||
            E - first_energy >
                result.tolerance_hz) {

            first_energy = E;

            result.level_count++;
        }

        size_t id = result.level_count - 1;

        SSEnergyLevel *level =
            &result.levels[id];

        level->dimension++;

        if (level->dimension == 1) {

            level->energy_hz = E;

        } else {

            level->energy_hz +=
                (E - level->energy_hz) /
                (double)level->dimension;
        }

        result.state_to_level[sorted[i].state] =
            (uint32_t)id;
    }

    free(sorted);

    *out = result;

    return 0;

fail:

    free(sorted);

    ss_energy_levels_free(&result);

    return -1;
}

void ss_energy_levels_free(
    SSEnergyLevels *levels)
{
    if (!levels)
        return;

    free(levels->levels);
    free(levels->state_to_level);

    *levels = (SSEnergyLevels){0};
}
