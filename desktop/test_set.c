#include "set_reader.h"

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

static SSSet load(const char *path)
{
    SSSet s;
    char error[1024];

    if (ss_set_read(path, &s,
                    error, sizeof(error)) != 0) {

        fprintf(stderr, "%s\n", error);
        exit(EXIT_FAILURE);
    }

    return s;
}

int main(int argc, char **argv)
{
    SSSet hp = load("examples/two_spins.set");

    CHECK(hp.model.nspins == 2);
    CHECK(hp.model.gamma_mhz_t[0] == 42.578);
    CHECK(hp.model.gamma_mhz_t[1] == 17.24);
    CHECK(hp.model.field_mt == 3000.0);
    CHECK(hp.model.J_hz[0][1] == 11.0);
    CHECK(hp.model.J_hz[1][0] == 0.0);
    CHECK(hp.graph_count == 2);
    CHECK(hp.fwhm_hz == 0.5);

    puts("Two-spin reference: PASSED");

    SSSet s = load("desktop/testdata/test_extended.set");

    CHECK(s.model.nspins == 16);
    CHECK(s.model.gamma_mhz_t[15] == -4.316);
    CHECK(s.model.shift_ppm[14] == 1.5);
    CHECK(s.model.shift_ppm[15] == -2.5);

    CHECK(s.model.J_hz[0][1] == 7.5);
    CHECK(s.model.J_hz[0][15] == -4.0);
    CHECK(s.model.J_hz[1][15] == 0.0);

    CHECK(s.field_sweep == 1);
    CHECK(s.model.field_mt == 0.0);
    CHECK(s.field_stop_mt == 0.05);
    CHECK(s.field_step_mt == 0.01);

    CHECK(s.graph_count == 2);
    CHECK(s.graph[0] == 0);
    CHECK(s.graph[1] == 15);

    CHECK(s.fwhm_hz == 0.5);
    CHECK(s.half_width_hz == 0.0);

    CHECK(s.x_left == -20.0);
    CHECK(isnan(s.x_right));

    CHECK(isnan(s.y_min[0]));
    CHECK(s.y_min[1] == -1.0);
    CHECK(s.y_max[0] == 2.0);
    CHECK(isnan(s.y_max[1]));

    puts("16-spin extended format: PASSED");

    for (int i = 1; i < argc; i++) {

        SSSet example = load(argv[i]);

        printf("N=%2u B=%10.4f mT "
               "FWHM=%5.2f Hz: %s PASSED\n",
               example.model.nspins,
               example.model.field_mt,
               example.fwhm_hz,
               argv[i]);
    }

    puts("\nALL SET READER TESTS PASSED");

    return 0;
}
