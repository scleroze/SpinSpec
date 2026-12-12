#include "frequency_grid.h"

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

int main(void)
{
    SSFrequencyGrid g = {0};

    CHECK(ss_grid_init(&g, 2.0, 0.25) == 0);

    CHECK(ss_grid_add(&g, 0.375, 2.0) == 0);
    CHECK(ss_grid_add(&g, 0.625, 4.0) == 0);
    CHECK(ss_grid_add(&g, 1.000, 3.0) == 0);
    CHECK(ss_grid_add(&g, 2.000, 0.5) == 0);

    CHECK(g.strength[1] == 1.0);
    CHECK(g.strength[2] == 3.0);
    CHECK(g.strength[3] == 2.0);
    CHECK(g.strength[4] == 3.0);
    CHECK(g.strength[8] == 0.5);

    CHECK(ss_grid_add(&g, -0.1, 1.0) != 0);
    CHECK(ss_grid_add(&g, 2.1, 1.0) != 0);
    CHECK(ss_grid_add(&g, 1.0, -1.0) != 0);
    CHECK(ss_grid_add(&g, NAN, 1.0) != 0);

    double total = 0.0;
    double moment = 0.0;

    puts("Frequency (Hz)    Strength");

    for (size_t i = 0; i < g.count; i++) {

        double f = i * g.step_hz;

        total += g.strength[i];
        moment += f * g.strength[i];

        printf("%14.6f %12.6f\n",
               f, g.strength[i]);
    }

    double expected_total =
        2.0 + 4.0 + 3.0 + 0.5;

    double expected_moment =
        0.375 * 2.0 +
        0.625 * 4.0 +
        1.000 * 3.0 +
        2.000 * 0.5;

    CHECK(fabs(total - expected_total) < 1e-12);
    CHECK(fabs(moment - expected_moment) < 1e-12);

    printf("\nTotal strength: %.12f\n", total);

    printf("First moment:   %.12f\n", moment);

    puts("Strength conservation: PASSED");
    puts("First moment conservation: PASSED");
    puts("Invalid input rejection: PASSED");

    ss_grid_free(&g);

    puts("ALL FREQUENCY GRID TESTS PASSED");

    return EXIT_SUCCESS;
}
