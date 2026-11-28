#include "observer.h"

#include <math.h>
#include <limits.h>
#include <openblas/cblas.h>

int ss_observer_weights(
    const SSModel *m,
    double *weights)
{
    if (!m || !weights ||
        m->nspins < 1 ||
        m->nspins > SS_MAX_SPINS)
        return -1;

    for (unsigned i = 0; i < m->nspins; i++) {

        if (!isfinite(m->gamma_mhz_t[i]))
            return -1;

        weights[i] =
            m->gamma_mhz_t[i] /
            (2.0 * SS_GAMMA_REF_MHZ_T);
    }

    return 0;
}

int ss_observer_tile(
    const SSBasis *b,
    const SSEigenBlock *lower,
    const SSEigenBlock *upper,
    const double *weights,
    size_t first_col,
    size_t count,
    double *out,
    double *work)
{
    if (!b || !lower || !upper ||
        !weights || !out || !work ||
        out == work)
        return -1;

    if (!b->states || !b->rank ||
        !lower->vectors || !upper->vectors)
        return -1;

    if (b->nspins < 1 ||
        b->nspins > SS_MAX_SPINS ||
        lower->sector >= b->nspins ||
        upper->sector != lower->sector + 1)
        return -1;

    const size_t d0 = lower->dimension;
    const size_t d1 = upper->dimension;

    if (d0 != b->sector_dim[lower->sector] ||
        d1 != b->sector_dim[upper->sector])
        return -1;

    if (d0 == 0 || d1 == 0 ||
        d0 > INT_MAX || d1 > INT_MAX ||
        count == 0 ||
        first_col >= d1 ||
        count > d1 - first_col)
        return -1;

    const unsigned n = b->nspins;

    uint32_t mask[SS_MAX_SPINS];

    for (unsigned i = 0; i < n; i++) {

        if (!isfinite(weights[i]))
            return -1;

        mask[i] = UINT32_C(1) << (n - 1 - i);
    }

    const size_t offset =
        b->sector_offset[lower->sector];

    /*
     * First operation:
     * W = O * V_upper
     *
     * The sparse observer matrix is never allocated.
     */
    for (size_t j = 0; j < count; j++) {

        const double *v =
            upper->vectors +
            (first_col + j) * d1;

        double *w = work + j * d0;

        for (size_t r = 0; r < d0; r++) {

            uint32_t s = b->states[offset + r];

            double amplitude = 0.0;

            for (unsigned i = 0; i < n; i++) {

                if (!(s & mask[i]) &&
                    weights[i] != 0.0) {

                    uint32_t t = s | mask[i];

                    size_t c = b->rank[t];

                    amplitude += weights[i] * v[c];
                }
            }

            w[r] = amplitude;
        }
    }

    /*
     * Second operation:
     * T = V_lower^T * W
     */
    cblas_dgemm(
        CblasColMajor,
        CblasTrans,
        CblasNoTrans,
        (int)d0,
        (int)count,
        (int)d0,
        1.0,
        lower->vectors,
        (int)d0,
        work,
        (int)d0,
        0.0,
        out,
        (int)d0
    );

    return 0;
}
