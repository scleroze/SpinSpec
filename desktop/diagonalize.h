#ifndef SPINSPEC_DIAGONALIZE_H
#define SPINSPEC_DIAGONALIZE_H

#include "hamiltonian.h"

typedef struct {

    unsigned sector;
    size_t dimension;

    double *values;
    double *vectors;

    size_t workspace_bytes;

} SSEigenBlock;

int ss_diagonalize_sector(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    SSEigenBlock *out
);

void ss_eigenblock_free(SSEigenBlock *block);

#endif
