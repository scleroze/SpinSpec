#include "energy_levels.h"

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

static void test_hp(double field)
{
    SSBasis b = {0};
    SSModel m = {0};

    SSEigenBlock blocks[3] = {0};
    SSEnergyLevels levels = {0};

    m.nspins = 2;
    m.field_mt = field;

    m.gamma_mhz_t[0] = 42.578;
    m.gamma_mhz_t[1] = 17.24;
    m.J_hz[0][1] = 11.0;

    CHECK(ss_basis_init(&b, 2) == 0);

    for (unsigned k = 0; k <= 2; k++)
        CHECK(ss_diagonalize_sector(
            &b, &m, k, &blocks[k]) == 0);

    CHECK(ss_energy_levels_build(
        &b, blocks, &levels) == 0);

    printf("H-P at B=%.5f mT\n", field);

    printf("  Energy tolerance: %.3e Hz\n",
        levels.tolerance_hz);

    printf("  Energy levels: %zu\n",
        levels.level_count);

    for (size_t i = 0;
         i < levels.level_count; i++) {

        printf("  E=%16.9f Hz, multiplicity=%zu\n",
            levels.levels[i].energy_hz,
            levels.levels[i].dimension);
    }

    CHECK(levels.state_count == 4);

    if (field == 0.0) {

        CHECK(levels.level_count == 2);

        CHECK(levels.levels[0].dimension == 1);
        CHECK(levels.levels[1].dimension == 3);

        CHECK(fabs(
            levels.levels[0].energy_hz + 8.25)
            < 1e-10);

        CHECK(fabs(
            levels.levels[1].energy_hz - 2.75)
            < 1e-10);

        CHECK(levels.state_to_level[0] == 1);
        CHECK(levels.state_to_level[1] == 0);
        CHECK(levels.state_to_level[2] == 1);
        CHECK(levels.state_to_level[3] == 1);

    } else {

        CHECK(levels.level_count == 4);

        for (size_t i = 0; i < 4; i++)
            CHECK(levels.levels[i].dimension == 1);
    }

    ss_energy_levels_free(&levels);

    for (unsigned k = 0; k <= 2; k++)
        ss_eigenblock_free(&blocks[k]);

    ss_basis_free(&b);

    puts("PASSED\n");
}

static void test_no_chaining(void)
{
    SSBasis b = {0};

    SSEigenBlock blocks[3] = {0};
    SSEnergyLevels levels = {0};

    double E0[] = {0.0};
    double E1[] = {0.75e-10, 1.5e-10};
    double E2[] = {3.0e-10};

    CHECK(ss_basis_init(&b, 2) == 0);

    blocks[0].sector = 0;
    blocks[0].dimension = 1;
    blocks[0].values = E0;

    blocks[1].sector = 1;
    blocks[1].dimension = 2;
    blocks[1].values = E1;

    blocks[2].sector = 2;
    blocks[2].dimension = 1;
    blocks[2].values = E2;

    CHECK(ss_energy_levels_build(
        &b, blocks, &levels) == 0);

    CHECK(levels.level_count == 3);

    CHECK(levels.levels[0].dimension == 2);
    CHECK(levels.levels[1].dimension == 1);
    CHECK(levels.levels[2].dimension == 1);

    CHECK(levels.state_to_level[0] == 0);
    CHECK(levels.state_to_level[1] == 0);
    CHECK(levels.state_to_level[2] == 1);
    CHECK(levels.state_to_level[3] == 2);

    ss_energy_levels_free(&levels);
    ss_basis_free(&b);

    puts("No chained degeneracy: PASSED\n");
}

static void test_sixteen_spins(void)
{
    SSBasis b = {0};

    SSEigenBlock blocks[17] = {0};
    SSEnergyLevels levels = {0};

    CHECK(ss_basis_init(&b, 16) == 0);

    /* Synthetic completely degenerate spectrum. */
    for (unsigned k = 0; k <= 16; k++) {

        blocks[k].sector = k;
        blocks[k].dimension = b.sector_dim[k];

        blocks[k].values =
            calloc(b.sector_dim[k], sizeof(double));

        CHECK(blocks[k].values != NULL);
    }

    CHECK(ss_energy_levels_build(
        &b, blocks, &levels) == 0);

    CHECK(levels.state_count == 65536);
    CHECK(levels.level_count == 1);

    CHECK(levels.levels[0].dimension == 65536);
    CHECK(levels.levels[0].energy_hz == 0.0);

    for (size_t i = 0; i < 65536; i++)
        CHECK(levels.state_to_level[i] == 0);

    printf("16-spin energy mapping: "
           "%zu states, %zu level: PASSED\n\n",
           levels.state_count,
           levels.level_count);

    ss_energy_levels_free(&levels);

    for (unsigned k = 0; k <= 16; k++)
        ss_eigenblock_free(&blocks[k]);

    ss_basis_free(&b);
}

int main(void)
{
    test_hp(0.0);
    test_hp(0.05);

    test_no_chaining();
    test_sixteen_spins();

    puts("ALL ENERGY LEVEL TESTS PASSED");

    return 0;
}
