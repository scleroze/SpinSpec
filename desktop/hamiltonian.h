#ifndef SPINSPEC_HAMILTONIAN_H
#define SPINSPEC_HAMILTONIAN_H

#include "basis.h"
#include "model.h"

int ss_hamiltonian_build(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    double **H,
    size_t *dimension
);

#endif
