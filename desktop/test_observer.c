#include "observer.h"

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

typedef struct {

    double total;
    double ac;
    double dc;

} Strengths;

/* Independent direct matrix-element calculation. */
static double reference_element(
    const SSBasis *b,
    const SSEigenBlock *lo,
    const SSEigenBlock *hi,
    const double *weights,
    size_t i,
    size_t j)
{
    double sum = 0.0;

    for (size_t r = 0; r < lo->dimension; r++) {

        uint32_t s = b->states[
            b->sector_offset[lo->sector] + r];

        for (size_t c = 0; c < hi->dimension; c++) {

            uint32_t t = b->states[
                b->sector_offset[hi->sector] + c];

            uint32_t diff = s ^ t;

            for (unsigned k = 0; k < b->nspins; k++) {

                uint32_t mask =
                    UINT32_C(1) <<
                    (b->nspins - 1 - k);

                if (diff == mask) {

                    sum +=
                        lo->vectors[
                            r + i * lo->dimension] *
                        weights[k] *
                        hi->vectors[
                            c + j * hi->dimension];
                }
            }
        }
    }

    return sum;
}

static Strengths check_model(
    const SSModel *m,
    const double *weights)
{
    SSBasis b = {0};

    CHECK(ss_basis_init(&b, m->nspins) == 0);

    Strengths result = {0};

    double max_error = 0.0;

    SSEigenBlock lo = {0};

    CHECK(ss_diagonalize_sector(
        &b, m, 0, &lo) == 0);

    for (unsigned k = 0; k < m->nspins; k++) {

        SSEigenBlock hi = {0};

        CHECK(ss_diagonalize_sector(
            &b, m, k + 1, &hi) == 0);

        /* Deliberately small tile for testing. */
        const size_t tile = 2;

        double *out = malloc(
            lo.dimension * tile * sizeof(double));

        double *work = malloc(
            lo.dimension * tile * sizeof(double));

        CHECK(out && work);

        for (size_t first = 0;
             first < hi.dimension;
             first += tile) {

            size_t count = hi.dimension - first;

            if (count > tile)
                count = tile;

            CHECK(ss_observer_tile(
                &b, &lo, &hi, weights,
                first, count, out, work) == 0);

            for (size_t j = 0; j < count; j++) {

                for (size_t i = 0;
                     i < lo.dimension; i++) {

                    double actual =
                        out[i + j * lo.dimension];

                    double expected =
                        reference_element(
                            &b, &lo, &hi,
                            weights, i, first + j);

                    CHECK(isfinite(actual));

                    double error =
                        fabs(actual - expected);

                    max_error =
                        fmax(max_error, error);

                    CHECK(error < 1e-12);

                    double strength =
                        actual * actual;

                    double frequency = fabs(
                        hi.values[first + j] -
                        lo.values[i]);

                    result.total += strength;

                    if (frequency < 1e-10)
                        result.dc += strength;
                    else
                        result.ac += strength;
                }
            }
        }

        free(out);
        free(work);

        ss_eigenblock_free(&lo);

        lo = hi;
    }

    ss_eigenblock_free(&lo);

    double expected_total = 0.0;

    for (unsigned i = 0; i < m->nspins; i++)
        expected_total += weights[i] * weights[i];

    expected_total *= 0.5 * b.dimension;

    CHECK(fabs(result.total - expected_total)
        < 1e-11 * fmax(1.0, expected_total));

    printf("N=%u B=%.5f mT\n",
        m->nspins, m->field_mt);

    printf("  Matrix error: %.3e\n", max_error);
    printf("  Total:        %.12f\n", result.total);
    printf("  Sum rule:     %.12f\n", expected_total);
    printf("  AC:           %.12f\n", result.ac);
    printf("  DC:           %.12f\n", result.dc);

    ss_basis_free(&b);

    return result;
}

static void test_single_spin(void)
{
    SSModel m = {0};

    m.nspins = 1;
    m.field_mt = 0.05;
    m.gamma_mhz_t[0] = SS_GAMMA_REF_MHZ_T;

    double weights[SS_MAX_SPINS];

    CHECK(ss_observer_weights(&m, weights) == 0);
    CHECK(weights[0] == 0.5);

    Strengths s = check_model(&m, weights);

    CHECK(fabs(s.total - 0.25) < 1e-12);
    CHECK(fabs(s.ac - 0.25) < 1e-12);

    puts("Single-spin observer: PASSED\n");
}

static void test_hp(void)
{
    SSModel m = {0};

    m.nspins = 2;

    m.gamma_mhz_t[0] = SS_GAMMA_REF_MHZ_T;
    m.gamma_mhz_t[1] = 17.24;

    m.J_hz[0][1] = 11.0;

    double weights[SS_MAX_SPINS];

    CHECK(ss_observer_weights(&m, weights) == 0);

    Strengths s = check_model(&m, weights);

    double difference = weights[0] - weights[1];
    double sum = weights[0] + weights[1];

    CHECK(fabs(s.ac - difference * difference)
        < 1e-12);

    CHECK(fabs(s.dc - sum * sum)
        < 1e-12);

    puts("Zero-field H-P observer: PASSED\n");

    m.field_mt = 0.05;

    check_model(&m, weights);

    puts("Earth-field H-P observer: PASSED\n");
}

static void test_four_spins(void)
{
    SSModel m = {0};

    m.nspins = 4;
    m.field_mt = 0.05;

    m.gamma_mhz_t[0] = 42.578;
    m.gamma_mhz_t[1] = 42.578;
    m.gamma_mhz_t[2] = -4.316;
    m.gamma_mhz_t[3] = 17.24;

    m.J_hz[0][1] = 7.0;
    m.J_hz[0][2] = -3.0;
    m.J_hz[0][3] = 11.0;
    m.J_hz[1][2] = 2.0;
    m.J_hz[1][3] = 9.0;
    m.J_hz[2][3] = -5.0;

    double weights[SS_MAX_SPINS];

    CHECK(ss_observer_weights(&m, weights) == 0);

    CHECK(weights[2] < 0.0);

    check_model(&m, weights);

    puts("Signed gamma observer: PASSED\n");

    /* Proton-only observation, same Hamiltonian. */
    weights[2] = 0.0;
    weights[3] = 0.0;

    check_model(&m, weights);

    puts("Partial group observer: PASSED\n");
}

int main(void)
{
    test_single_spin();
    test_hp();
    test_four_spins();

    puts("ALL OBSERVER TESTS PASSED");

    return 0;
}
