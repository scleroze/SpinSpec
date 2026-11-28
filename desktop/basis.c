#include "basis.h"
#include <stdlib.h>

static unsigned popcount(uint32_t x)
{
    unsigned count = 0;

    while (x) {
        x &= x - 1;
        count++;
    }

    return count;
}

int ss_basis_init(SSBasis *b, unsigned nspins)
{
    if (!b)
        return -1;

    *b = (SSBasis){0};

    if (nspins < 1 || nspins > SS_MAX_SPINS)
        return -1;

    b->nspins = nspins;
    b->dimension = (size_t)1 << nspins;

    b->states = malloc(
        b->dimension * sizeof(uint32_t));

    b->rank = malloc(
        b->dimension * sizeof(uint32_t));

    if (!b->states || !b->rank) {
        ss_basis_free(b);
        return -1;
    }

    /* Count states in each sector. */
    for (uint32_t s = 0; s < b->dimension; s++)
        b->sector_dim[popcount(s)]++;

    /* Calculate sector offsets. */
    for (unsigned k = 0; k <= nspins; k++)
        b->sector_offset[k + 1] =
            b->sector_offset[k] + b->sector_dim[k];

    size_t used[SS_MAX_SPINS + 1] = {0};

    /* Store states and their local sector indices. */
    for (uint32_t s = 0; s < b->dimension; s++) {
        unsigned k = popcount(s);
        size_t r = used[k]++;

        b->states[b->sector_offset[k] + r] = s;
        b->rank[s] = (uint32_t)r;
    }

    return 0;
}

void ss_basis_free(SSBasis *b)
{
    if (!b)
        return;

    free(b->states);
    free(b->rank);

    *b = (SSBasis){0};
}
