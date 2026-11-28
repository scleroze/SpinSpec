#include "diagonalize.h"

#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <limits.h>

#include <openblas/lapacke.h>

int ss_diagonalize_sector(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    SSEigenBlock *out)
{
    if (!out || out->values || out->vectors)
        return -1;

    *out = (SSEigenBlock){0};

    double *A = NULL;
    double *E = NULL;
    double *work = NULL;

    lapack_int *iwork = NULL;

    size_t d = 0;
    size_t workspace_bytes = 0;

    int result = -1;

    /* Build only one Hamiltonian sector. */
    if (ss_hamiltonian_build(
            b, m, sector, &A, &d) != 0)
        goto cleanup;

    if (d == 0 || d > INT_MAX)
        goto cleanup;

    E = malloc(d * sizeof(double));

    if (!E)
        goto cleanup;

    /* A one-dimensional block is already diagonal. */
    if (d == 1) {

        E[0] = A[0];
        A[0] = 1.0;

    } else {

        lapack_int n = (lapack_int)d;

        double work_query = 0.0;
        lapack_int iwork_query = 0;

        /* Query the required LAPACK workspace. */
        lapack_int info = LAPACKE_dsyevd_work(
            LAPACK_COL_MAJOR,
            'V',
            'U',
            n,
            A,
            n,
            E,
            &work_query,
            -1,
            &iwork_query,
            -1
        );

        if (info != 0) {
            fprintf(stderr,
                "LAPACK workspace query failed: %lld\n",
                (long long)info);
            goto cleanup;
        }

        if (!isfinite(work_query) ||
            work_query < 1.0 ||
            work_query > INT_MAX ||
            iwork_query < 1)
            goto cleanup;

        lapack_int lwork =
            (lapack_int)ceil(work_query);

        lapack_int liwork = iwork_query;

        /* Allocate the requested workspace. */
        work = malloc(
            (size_t)lwork * sizeof(double));

        iwork = malloc(
            (size_t)liwork * sizeof(lapack_int));

        if (!work || !iwork)
            goto cleanup;

        workspace_bytes =
            (size_t)lwork * sizeof(double) +
            (size_t)liwork * sizeof(lapack_int);

        /* Diagonalize the Hamiltonian in place. */
        info = LAPACKE_dsyevd_work(
            LAPACK_COL_MAJOR,
            'V',
            'U',
            n,
            A,
            n,
            E,
            work,
            lwork,
            iwork,
            liwork
        );

        if (info != 0) {
            fprintf(stderr,
                "LAPACK diagonalization failed: %lld\n",
                (long long)info);
            goto cleanup;
        }
    }

    for (size_t i = 0; i < d; i++)
        if (!isfinite(E[i]))
            goto cleanup;

    out->sector = sector;
    out->dimension = d;
    out->values = E;
    out->vectors = A;
    out->workspace_bytes = workspace_bytes;

    A = NULL;
    E = NULL;

    result = 0;

cleanup:

    free(A);
    free(E);
    free(work);
    free(iwork);

    return result;
}

void ss_eigenblock_free(SSEigenBlock *block)
{
    if (!block)
        return;

    free(block->values);
    free(block->vectors);

    *block = (SSEigenBlock){0};
}
