#ifndef SPINSPEC_BASIS_H
#define SPINSPEC_BASIS_H

#include <stdint.h>
#include <stddef.h>

#define SS_MAX_SPINS 16

typedef struct {
    unsigned nspins;
    size_t dimension;

    size_t sector_dim[SS_MAX_SPINS + 1];
    size_t sector_offset[SS_MAX_SPINS + 2];

    uint32_t *states;
    uint32_t *rank;

} SSBasis;

int ss_basis_init(SSBasis *b, unsigned nspins);
void ss_basis_free(SSBasis *b);

#endif
