#include "diagonalize.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define CHECK(x) do { \
    if (!(x)) { \
        fprintf(stderr, \
            "FAILED: %s, line %d\n", #x, __LINE__); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

static double check_sector(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    const double *expected)
{
    double *H = NULL;
    size_t d = 0;

    SSEigenBlock block = {0};

    CHECK(ss_hamiltonian_build(
        b, m, sector, &H, &d) == 0);

    CHECK(ss_diagonalize_sector(
        b, m, sector, &block) == 0);

    CHECK(block.dimension == d);
    CHECK(block.sector == sector);

    double max_residual = 0.0;
    double max_orth_error = 0.0;
    double matrix_norm = 0.0;
    double trace = 0.0;

    /* Infinity norm of the Hamiltonian. */
    for (size_t r = 0; r < d; r++) {

        double row_sum = 0.0;

        for (size_t c = 0; c < d; c++)
            row_sum += fabs(H[r + c * d]);

        matrix_norm = fmax(matrix_norm, row_sum);
    }

    /* Check eigenvalues and residual H*V - V*Lambda. */
    for (size_t j = 0; j < d; j++) {

        double E = block.values[j];

        CHECK(isfinite(E));

        trace += E;

        if (j > 0)
            CHECK(E >= block.values[j - 1]);

        if (expected)
            CHECK(fabs(E - expected[j]) < 1e-10);

        for (size_t r = 0; r < d; r++) {

            double hv = 0.0;

            for (size_t c = 0; c < d; c++)
                hv += H[r + c * d] *
                      block.vectors[c + j * d];

            double residual = fabs(
                hv - E * block.vectors[r + j * d]);

            CHECK(isfinite(residual));

            max_residual =
                fmax(max_residual, residual);
        }
    }

    /* Check V^T * V = identity. */
    for (size_t i = 0; i < d; i++) {
        for (size_t j = 0; j < d; j++) {

            double dot = 0.0;

            for (size_t r = 0; r < d; r++)
                dot += block.vectors[r + i * d] *
                       block.vectors[r + j * d];

            double target = (i == j) ? 1.0 : 0.0;

            CHECK(isfinite(dot));

            max_orth_error = fmax(
                max_orth_error,
                fabs(dot - target));
        }
    }

    CHECK(max_residual <=
          1e-10 * fmax(1.0, matrix_norm));

    CHECK(max_orth_error <= 1e-10);

    printf(
        "N=%2u sector=%2u dim=%4zu "
        "residual=%.3e orth=%.3e "
        "workspace=%zu bytes\n",
        b->nspins,
        sector,
        d,
        max_residual,
        max_orth_error,
        block.workspace_bytes
    );

    free(H);
    ss_eigenblock_free(&block);

    return trace;
}

static void test_hp(double field)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 2;
    m.field_mt = field;

    m.gamma_mhz_t[0] = 42.578;
    m.gamma_mhz_t[1] = 17.24;

    const double J = 11.0;

    m.J_hz[0][1] = J;

    CHECK(ss_basis_init(&b, 2) == 0);

    double a = field * 42.578 * 1000.0;
    double p = field * 17.24 * 1000.0;

    double gap = hypot(a - p, J);

    const double E0[] = {
        0.5 * (a + p) + J / 4.0
    };

    const double E1[] = {
        -J / 4.0 - gap / 2.0,
        -J / 4.0 + gap / 2.0
    };

    const double E2[] = {
        -0.5 * (a + p) + J / 4.0
    };

    double trace = 0.0;

    trace += check_sector(&b, &m, 0, E0);
    trace += check_sector(&b, &m, 1, E1);
    trace += check_sector(&b, &m, 2, E2);

    CHECK(fabs(trace) < 1e-10);

    ss_basis_free(&b);

    printf("H-P at B=%.6f mT: PASSED\n\n",
           field);
}

static void test_eight_spins(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 8;
    m.field_mt = 0.05;

    for (unsigned i = 0; i < 8; i++) {

        m.gamma_mhz_t[i] =
            (i % 3 == 0) ? -4.316 : 42.57747892;

        m.shift_ppm[i] = 0.4 * i;

        for (unsigned j = i + 1; j < 8; j++)
            m.J_hz[i][j] =
                ((int)((i + 3*j) % 11) - 5) * 0.75;
    }

    CHECK(ss_basis_init(&b, 8) == 0);

    double trace = 0.0;

    for (unsigned k = 0; k <= 8; k++)
        trace += check_sector(&b, &m, k, NULL);

    CHECK(fabs(trace) < 1e-8);

    ss_basis_free(&b);

    printf("Eight-spin system: PASSED\n\n");
}

static void test_sixteen_spins(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 16;

    m.J_hz[0][15] = 4.0;

    CHECK(ss_basis_init(&b, 16) == 0);

    double expected[16];

    expected[0] = -3.0;

    for (size_t i = 1; i < 16; i++)
        expected[i] = 1.0;

    const double E0[] = {1.0};

    check_sector(&b, &m, 0, E0);
    check_sector(&b, &m, 1, expected);
    check_sector(&b, &m, 15, expected);
    check_sector(&b, &m, 16, E0);

    ss_basis_free(&b);

    printf("16-spin outer sectors: PASSED\n\n");
}

int main(void)
{
    test_hp(0.0);
    test_hp(0.05);
    test_eight_spins();
    test_sixteen_spins();

    puts("ALL DIAGONALIZATION TESTS PASSED");

    return 0;
}
