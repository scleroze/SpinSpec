
#include <stdio.h>
#include <math.h>
#include <openblas/cblas.h>
#include <openblas/lapacke.h>

int main(void)
{
    double H[4] = {
        2.0, 1.0,
        1.0, 2.0
    };

    double E[2];

    int info = LAPACKE_dsyevd(
        LAPACK_COL_MAJOR,
        'V',
        'U',
        2,
        H,
        2,
        E
    );

    if (info != 0) {
        printf("LAPACK error: %d\n", info);
        return 1;
    }

    printf("Eigenvalues:\n");

    for (int i = 0; i < 2; i++)
        printf("E[%d] = %.12f\n", i, E[i]);

    printf("\nEigenvectors (columns):\n");

    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++)
            printf("%16.12f ", H[i + j * 2]);

        printf("\n");
    }

    if (fabs(E[0] - 1.0) > 1e-12 ||
        fabs(E[1] - 3.0) > 1e-12) {
        printf("\nTEST FAILED\n");
        return 1;
    }

    printf("\nTEST PASSED\n");

    return 0;
}
