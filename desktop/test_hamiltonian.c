#include "hamiltonian.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static void check_block(
    const SSBasis *b,
    const SSModel *m,
    unsigned sector,
    const double *expected,
    size_t expected_dim)
{
    double *H = NULL;
    size_t d = 0;

    assert(ss_hamiltonian_build(
        b, m, sector, &H, &d) == 0);

    assert(d == expected_dim);

    for (size_t r = 0; r < d; r++) {
        for (size_t c = 0; c < d; c++) {

            double actual = H[r + c * d];
            double target = expected[r * d + c];

            assert(fabs(actual - target) < 1e-10);

            assert(fabs(actual -
                H[c + r * d]) < 1e-12);
        }
    }

    free(H);
}

static void test_hp(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 2;
    m.field_mt = 0.05;

    m.gamma_mhz_t[0] = 42.578;
    m.gamma_mhz_t[1] = 17.24;

    m.J_hz[0][1] = 11.0;

    assert(ss_basis_init(&b, 2) == 0);

    const double H0[] = {1498.2};

    const double H1[] = {
        630.7,     5.5,
          5.5,  -636.2
    };

    const double H2[] = {-1492.7};

    check_block(&b, &m, 0, H0, 1);
    check_block(&b, &m, 1, H1, 2);
    check_block(&b, &m, 2, H2, 1);

    ss_basis_free(&b);

    puts("H-P system: PASSED");
}

static void test_signed_gamma(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 2;
    m.field_mt = 0.01;

    m.gamma_mhz_t[0] = 40.0;
    m.gamma_mhz_t[1] = -20.0;

    m.shift_ppm[0] = 1000.0;
    m.shift_ppm[1] = -2000.0;

    m.J_hz[0][1] = -8.0;

    assert(ss_basis_init(&b, 2) == 0);

    const double H0[] = {97.6};

    const double H1[] = {
        302.0,   -4.0,
         -4.0, -298.0
    };

    const double H2[] = {-101.6};

    check_block(&b, &m, 0, H0, 1);
    check_block(&b, &m, 1, H1, 2);
    check_block(&b, &m, 2, H2, 1);

    ss_basis_free(&b);

    puts("Signed gamma, shifts and negative J: PASSED");
}

static void test_three_spins(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 3;
    m.field_mt = 0.0;

    m.J_hz[0][1] = 7.0;
    m.J_hz[0][2] = -3.0;
    m.J_hz[1][2] = 2.0;

    assert(ss_basis_init(&b, 3) == 0);

    const double H0[] = {1.5};

    const double H1[] = {
         2.0,  1.0, -1.5,
         1.0, -3.0,  3.5,
        -1.5,  3.5, -0.5
    };

    const double H2[] = {
        -0.5,  3.5, -1.5,
         3.5, -3.0,  1.0,
        -1.5,  1.0,  2.0
    };

    check_block(&b, &m, 0, H0, 1);
    check_block(&b, &m, 1, H1, 3);
    check_block(&b, &m, 2, H2, 3);
    check_block(&b, &m, 3, H0, 1);

    ss_basis_free(&b);

    puts("Three-spin system: PASSED");
}

static void test_sixteen_spins(void)
{
    SSBasis b = {0};
    SSModel m = {0};

    m.nspins = 16;
    m.J_hz[0][15] = 4.0;

    assert(ss_basis_init(&b, 16) == 0);

    double expected[16 * 16] = {0};

    for (size_t i = 0; i < 16; i++)
        expected[i * 16 + i] = 1.0;

    expected[0] = -1.0;
    expected[15 * 16 + 15] = -1.0;

    expected[15] = 2.0;
    expected[15 * 16] = 2.0;

    const double H0[] = {1.0};

    check_block(&b, &m, 0, H0, 1);
    check_block(&b, &m, 1, expected, 16);
    check_block(&b, &m, 16, H0, 1);

    ss_basis_free(&b);

    puts("16-spin indexing: PASSED");
}

int main(void)
{
    test_hp();
    test_signed_gamma();
    test_three_spins();
    test_sixteen_spins();

    puts("\nALL HAMILTONIAN TESTS PASSED");

    return 0;
}
