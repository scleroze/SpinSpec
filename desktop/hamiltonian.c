#include "hamiltonian.h"
#include <stdlib.h>
#include <math.h>

int ss_hamiltonian_build(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    double **H,
    size_t *dimension)
{
    if (!H || !dimension)
        return -1;

    *H = NULL;
    *dimension = 0;

    if (!b || !m || !b->states || !b->rank)
        return -1;

    if (b->nspins != m->nspins ||
        m->nspins < 1 ||
        m->nspins > SS_MAX_SPINS ||
        sector > m->nspins)
        return -1;

    const unsigned n = m->nspins;
    const size_t d = b->sector_dim[sector];
    const size_t offset = b->sector_offset[sector];

    if (d == 0 || d > SIZE_MAX / sizeof(double) / d)
        return -1;

    double nu[SS_MAX_SPINS];
    uint32_t mask[SS_MAX_SPINS];

    /* Prepare Zeeman frequencies and spin masks. */
    for (unsigned i = 0; i < n; i++) {

        mask[i] = UINT32_C(1) << (n - 1 - i);

        nu[i] = m->field_mt *
                m->gamma_mhz_t[i] * 1000.0 *
                (1.0 - m->shift_ppm[i] * 1e-6);

        if (!isfinite(nu[i]))
            return -1;

        for (unsigned j = i + 1; j < n; j++)
            if (!isfinite(m->J_hz[i][j]))
                return -1;
    }

    /* Allocate only the selected Hamiltonian block. */
    double *A = calloc(d * d, sizeof(double));

    if (!A)
        return -1;

    for (size_t r = 0; r < d; r++) {

        uint32_t s = b->states[offset + r];

        double mz[SS_MAX_SPINS];
        double energy = 0.0;

        /* Zeeman contribution. */
        for (unsigned i = 0; i < n; i++) {

            mz[i] = (s & mask[i]) ? -0.5 : 0.5;

            energy += nu[i] * mz[i];
        }

        /* Scalar J-coupling contribution. */
        for (unsigned i = 0; i < n; i++) {
            for (unsigned j = i + 1; j < n; j++) {

                double J = m->J_hz[i][j];

                if (J == 0.0)
                    continue;

                energy += J * mz[i] * mz[j];

                /* Flip-flop term. */
                if (mz[i] != mz[j]) {

                    uint32_t t =
                        s ^ mask[i] ^ mask[j];

                    size_t c = b->rank[t];

                    if (r < c) {
                        A[r + c * d] += 0.5 * J;
                        A[c + r * d] += 0.5 * J;
                    }
                }
            }
        }

        if (!isfinite(energy)) {
            free(A);
            return -1;
        }

        A[r + r * d] = energy;
    }

    *H = A;
    *dimension = d;

    return 0;
}
