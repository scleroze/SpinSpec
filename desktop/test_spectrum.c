#include "spectrum.h"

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

    size_t count;
    double strength[16][16];

} Collector;

static int collect(
    const SSContribution *entry,
    void *context)
{
    Collector *c = context;

    if (entry->level_a > entry->level_b ||
        entry->level_b >= c->count)
        return -1;

    c->strength[entry->level_a][entry->level_b]
        += entry->strength;

    return 0;
}

static void prepare(
    const SSModel *m,
    SSBasis *b,
    SSEigenBlock *blocks,
    SSEnergyLevels *levels)
{
    CHECK(ss_basis_init(b, m->nspins) == 0);

    for (unsigned k = 0; k <= m->nspins; k++)
        CHECK(ss_diagonalize_sector(
            b, m, k, &blocks[k]) == 0);

    CHECK(ss_energy_levels_build(
        b, blocks, levels) == 0);
}

static void release(
    SSBasis *b,
    SSEigenBlock *blocks,
    SSEnergyLevels *levels)
{
    ss_energy_levels_free(levels);

    for (unsigned k = 0; k <= b->nspins; k++)
        ss_eigenblock_free(&blocks[k]);

    ss_basis_free(b);
}

static SSSpectrumStats calculate(
    const SSModel *m,
    const SSBasis *b,
    const SSEigenBlock *blocks,
    const SSEnergyLevels *levels,
    Collector *c)
{
    CHECK(levels->level_count <= 16);

    *c = (Collector){0};
    c->count = levels->level_count;

    double weights[SS_MAX_SPINS];

    CHECK(ss_observer_weights(m, weights) == 0);

    SSSpectrumStats stats = {0};

    CHECK(ss_spectrum_walk(
        b, blocks, levels, weights,
        2, collect, c, &stats) == 0);

    CHECK(fabs(stats.total_strength -
               stats.expected_strength) < 1e-11);

    double ac = 0.0;
    double dc = 0.0;

    for (size_t a = 0; a < c->count; a++) {

        dc += c->strength[a][a];

        for (size_t z = a + 1; z < c->count; z++)
            ac += c->strength[a][z];
    }

    CHECK(fabs(ac - stats.ac_strength) < 1e-11);
    CHECK(fabs(dc - stats.dc_strength) < 1e-11);

    printf("  Candidates: %llu\n",
        (unsigned long long)stats.candidates);

    printf("  AC:         %.12f\n",
        stats.ac_strength);

    printf("  DC:         %.12f\n",
        stats.dc_strength);

    printf("  Total:      %.12f\n",
        stats.total_strength);

    printf("  Sum rule:   %.12f\n",
        stats.expected_strength);

    return stats;
}

static void test_hp(void)
{
    SSModel m = {0};
    SSBasis b = {0};

    SSEigenBlock blocks[3] = {0};
    SSEnergyLevels levels = {0};

    m.nspins = 2;
    m.gamma_mhz_t[0] = SS_GAMMA_REF_MHZ_T;
    m.gamma_mhz_t[1] = 17.24;
    m.J_hz[0][1] = 11.0;

    prepare(&m, &b, blocks, &levels);

    Collector c;

    puts("Zero-field H-P:");

    SSSpectrumStats stats =
        calculate(&m, &b, blocks, &levels, &c);

    CHECK(stats.candidates == 4);
    CHECK(levels.level_count == 2);

    double w0 = 0.5;
    double w1 = 17.24 /
        (2.0 * SS_GAMMA_REF_MHZ_T);

    double difference = w0 - w1;
    double sum = w0 + w1;

    CHECK(fabs(c.strength[0][1] -
        difference * difference) < 1e-12);

    CHECK(fabs(c.strength[1][1] -
        sum * sum) < 1e-12);

    CHECK(fabs(c.strength[0][0]) < 1e-12);

    double frequency =
        levels.levels[1].energy_hz -
        levels.levels[0].energy_hz;

    CHECK(fabs(frequency - 11.0) < 1e-10);

    printf("  %.9f Hz: %.12f\n",
        frequency, c.strength[0][1]);

    release(&b, blocks, &levels);

    puts("H-P spectrum: PASSED\n");
}

static void test_tmp_fragment(void)
{
    SSModel m = {0};
    SSBasis b = {0};

    SSEigenBlock blocks[5] = {0};
    SSEnergyLevels levels = {0};

    m.nspins = 4;

    for (unsigned i = 0; i < 3; i++) {

        m.gamma_mhz_t[i] = 42.578;
        m.J_hz[i][3] = 11.0;
    }

    m.gamma_mhz_t[3] = 17.24;

    prepare(&m, &b, blocks, &levels);

    Collector c;

    puts("Zero-field TMP fragment:");

    SSSpectrumStats stats =
        calculate(&m, &b, blocks, &levels, &c);

    CHECK(stats.candidates == 56);
    CHECK(levels.level_count == 4);

    double s11 = 0.0;
    double s22 = 0.0;
    double other = 0.0;

    for (size_t a = 0; a < c.count; a++) {
        for (size_t z = a + 1; z < c.count; z++) {

            double f =
                levels.levels[z].energy_hz -
                levels.levels[a].energy_hz;

            double s = c.strength[a][z];

            if (fabs(f - 11.0) < 1e-9)
                s11 += s;
            else if (fabs(f - 22.0) < 1e-9)
                s22 += s;
            else
                other += s;
        }
    }

    double wH = 42.578 /
        (2.0 * SS_GAMMA_REF_MHZ_T);

    double wP = 17.24 /
        (2.0 * SS_GAMMA_REF_MHZ_T);

    double q = (wH - wP) * (wH - wP);

    CHECK(fabs(s11 - 2.0 * q) < 1e-11);
    CHECK(fabs(s22 - 2.5 * q) < 1e-11);
    CHECK(other < 1e-20);

    printf("  11 Hz: %.12f\n", s11);
    printf("  22 Hz: %.12f\n", s22);

    release(&b, blocks, &levels);

    puts("TMP fragment: PASSED\n");
}

static void test_degenerate_rotation(void)
{
    SSModel m = {0};
    SSBasis b = {0};

    SSEigenBlock blocks[5] = {0};
    SSEnergyLevels levels = {0};

    m.nspins = 4;

    m.gamma_mhz_t[0] = 42.578;
    m.gamma_mhz_t[1] = 17.24;
    m.gamma_mhz_t[2] = -4.316;
    m.gamma_mhz_t[3] = 42.578;

    prepare(&m, &b, blocks, &levels);

    CHECK(levels.level_count == 1);
    CHECK(levels.levels[0].dimension == 16);

    Collector c;

    puts("Completely degenerate system:");

    SSSpectrumStats before =
        calculate(&m, &b, blocks, &levels, &c);

    CHECK(before.ac_strength == 0.0);

    /* Rotate eigenvectors inside degenerate sectors. */
    const double angle = 0.371;
    const double cs = cos(angle);
    const double sn = sin(angle);

    for (unsigned k = 0; k <= m.nspins; k++) {

        size_t d = blocks[k].dimension;

        if (d < 2)
            continue;

        double *v = blocks[k].vectors;

        for (size_t r = 0; r < d; r++) {

            double a = v[r];
            double z = v[r + d];

            v[r]     = cs * a + sn * z;
            v[r + d] = -sn * a + cs * z;
        }
    }

    puts("After eigenvector rotation:");

    SSSpectrumStats after =
        calculate(&m, &b, blocks, &levels, &c);

    CHECK(after.ac_strength == 0.0);

    CHECK(fabs(before.dc_strength -
               after.dc_strength) < 1e-11);

    release(&b, blocks, &levels);

    puts("Degenerate rotation invariance: PASSED\n");
}

int main(void)
{
    test_hp();
    test_tmp_fragment();
    test_degenerate_rotation();

    puts("ALL SPECTRUM TESTS PASSED");

    return 0;
}
