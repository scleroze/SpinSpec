#include "lorentz_fft.h"
#include "frequency_grid.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define PI 3.14159265358979323846

#define CHECK(x) do { \
    if (!(x)) { \
        fprintf(stderr, \
            "FAILED: %s, line %d\n", #x, __LINE__); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

/* Independent direct Lorentzian calculation. */
static double direct_line(
    double f,
    double center,
    double strength,
    double fwhm)
{
    double x = f - center;
    double h = fwhm / 2.0;

    return strength * h /
        (PI * (x * x + h * h));
}

static void test_convolution(void)
{
    enum { N = 257 };

    const double step = 0.01;
    const double fwhm = 0.5;

    double strength[N] = {0};
    double output[N] = {0};

    /*
     * Include both boundary nodes
     * to detect circular convolution errors.
     */
    strength[0] = 1.25;
    strength[83] = 0.2;
    strength[N - 1] = 2.0;

    CHECK(ss_lorentz_fft(
        strength, N, step,
        fwhm, output) == 0);

    double max_error = 0.0;

    for (size_t i = 0; i < N; i++) {

        double reference = 0.0;

        for (size_t j = 0; j < N; j++) {

            reference += direct_line(
                i * step,
                j * step,
                strength[j],
                fwhm);
        }

        double error =
            fabs(output[i] - reference);

        if (error > max_error)
            max_error = error;
    }

    printf("FFT maximum absolute error: %.6e\n",
           max_error);

    CHECK(max_error < 1e-10);

    puts("Direct convolution comparison: PASSED");
    puts("Boundary convolution: PASSED");
}

static void test_off_grid(double fwhm)
{
    SSFrequencyGrid g = {0};

    const double step = 0.01;
    const double center = 1.235;
    const double strength = 2.0;

    CHECK(ss_grid_init(&g, 3.0, step) == 0);

    CHECK(ss_grid_add(
        &g, center, strength) == 0);

    double *output =
        calloc(g.count, sizeof(double));

    CHECK(output != NULL);

    CHECK(ss_lorentz_fft(
        g.strength, g.count,
        step, fwhm, output) == 0);

    double max_error = 0.0;

    double peak =
        direct_line(center, center,
                    strength, fwhm);

    for (size_t i = 0; i < g.count; i++) {

        double reference = direct_line(
            i * step,
            center,
            strength,
            fwhm);

        double error =
            fabs(output[i] - reference);

        if (error > max_error)
            max_error = error;
    }

    double relative_error =
        max_error / peak;

    double bound =
        (step / fwhm) * (step / fwhm);

    printf("\nFWHM: %.6f Hz\n", fwhm);

    printf("Grid step: %.6f Hz\n", step);

    printf("Peak-normalized error: %.6e\n",
           relative_error);

    printf("Theoretical bound: %.6e\n",
           bound);

    CHECK(relative_error <= bound + 1e-10);

    puts("Off-grid accuracy: PASSED");

    free(output);
    ss_grid_free(&g);
}

int main(void)
{
    test_convolution();

    test_off_grid(0.5);
    test_off_grid(0.1);

    puts("\nALL LORENTZ FFT TESTS PASSED");

    return EXIT_SUCCESS;
}
