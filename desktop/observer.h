#ifndef SPINSPEC_OBSERVER_H
#define SPINSPEC_OBSERVER_H

#include "diagonalize.h"

#define SS_GAMMA_REF_MHZ_T 42.57747892

int ss_observer_weights(
    const SSModel *m,
    double *weights
);

/*
 * Compute columns [first_col, first_col + count)
 * of V_k^T * O * V_(k+1).
 *
 * Output and workspace use column-major storage.
 * Each buffer must contain at least
 * lower->dimension * count doubles.
 * The buffers must not overlap.
 */
int ss_observer_tile(
    const SSBasis *b,
    const SSEigenBlock *lower,
    const SSEigenBlock *upper,
    const double *weights,
    size_t first_col,
    size_t count,
    double *out,
    double *work
);

#endif
