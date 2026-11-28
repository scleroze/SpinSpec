#include "basis.h"
#include <stdio.h>
#include <assert.h>

static size_t binomial(unsigned n, unsigned k)
{
    size_t result = 1;

    for (unsigned i = 1; i <= k; i++)
        result = result * (n - i + 1) / i;

    return result;
}

int main(void)
{
    for (unsigned n = 1; n <= 16; n++) {

        SSBasis b = {0};

        if (ss_basis_init(&b, n) != 0)
            return 1;

        assert(b.dimension == ((size_t)1 << n));

        for (unsigned k = 0; k <= n; k++) {

            assert(b.sector_dim[k] == binomial(n, k));

            for (size_t r = 0; r < b.sector_dim[k]; r++) {

                uint32_t s =
                    b.states[b.sector_offset[k] + r];

                assert(s < b.dimension);
                assert(__builtin_popcount(s) == (int)k);
                assert(b.rank[s] == r);
            }
        }

        assert(b.sector_offset[n + 1] == b.dimension);

        printf("N = %2u, D = %5zu: PASSED\n",
               n, b.dimension);

        if (n == 16) {
            printf("\n16-spin sector dimensions:\n");

            for (unsigned k = 0; k <= n; k++)
                printf("Mz = %+3d, dim = %5zu\n",
                       8 - (int)k, b.sector_dim[k]);
        }

        ss_basis_free(&b);
    }

    printf("\nALL BASIS TESTS PASSED\n");

    return 0;
}
