#include "lorentz_fft.h"

#include <gsl/gsl_errno.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <locale.h>
#include <errno.h>

#define MAX_NODES 10000000u

typedef struct {
    double sum;
    double correction;
} Accumulator;

static void add(Accumulator *a, double value)
{
    double y = value - a->correction;
    double t = a->sum + y;

    a->correction = (t - a->sum) - y;
    a->sum = t;
}

static int matches(double a, double b)
{
    return isfinite(a) &&
           isfinite(b) &&
           fabs(a - b) <=
               1e-10 * fmax(1.0, fabs(b));
}

static int parse_number(
    const char *text, double *value)
{
    char *end;

    errno = 0;
    *value = strtod(text, &end);

    return errno == 0 &&
           end != text &&
           *end == '\0' &&
           isfinite(*value);
}

int main(int argc, char **argv)
{
    setlocale(LC_NUMERIC, "C");
    gsl_set_error_handler_off();

    const int right_margin =
        argc == 5 && strcmp(argv[4], "--right-margin") == 0;

    if (argc != 4 && argc != 6 && !right_margin) {

        fprintf(stderr,
            "Usage: %s input.grid.csv FWHM "
            "output.csv [min_hz max_hz | --right-margin]\n"
            "  --right-margin: extend the output by 10 FWHM\n",
            argv[0]);

        return EXIT_FAILURE;
    }

    double fwhm;

    if (!parse_number(argv[2], &fwhm) ||
        fwhm <= 0.0) {

        fprintf(stderr, "Invalid FWHM\n");
        return EXIT_FAILURE;
    }

    FILE *in = NULL;
    FILE *out = NULL;

    double *strength = NULL;
    double *spectrum = NULL;

    int result = EXIT_FAILURE;
    int output_created = 0;

    size_t count = 0;

    double step;
    double field;
    double original_fwhm;
    double expected_ac;
    double dc;
    double expected_moment;

    char line[256];

    in = fopen(argv[1], "r");

    if (!in) {
        perror(argv[1]);
        goto cleanup;
    }

    /* Read frequency grid metadata. */
    if (fscanf(in,
        "# SSGRID v1\n"
        "# step_hz=%lf\n"
        "# nodes=%zu\n"
        "# field_mt=%lf\n"
        "# fwhm_hz=%lf\n"
        "# ac_strength=%lf\n"
        "# dc_strength=%lf\n"
        "# first_moment=%lf\n",
        &step, &count, &field,
        &original_fwhm, &expected_ac,
        &dc, &expected_moment) != 7) {

        fprintf(stderr, "Invalid grid header\n");
        goto cleanup;
    }

    if (count < 2 || count > MAX_NODES ||
        !isfinite(step) || step <= 0.0 ||
        !isfinite(field) ||
        !isfinite(original_fwhm) ||
        original_fwhm < 0.0 ||
        !isfinite(expected_ac) ||
        expected_ac < 0.0 ||
        !isfinite(dc) || dc < 0.0 ||
        !isfinite(expected_moment) ||
        expected_moment < 0.0)
        goto cleanup;

    if (!fgets(line, sizeof(line), in) ||
        strcmp(line, "frequency_hz,strength\n") != 0)
        goto cleanup;

    double grid_max = (count - 1) * step;

    if (!isfinite(grid_max))
        goto cleanup;

    double min_hz = 0.0;
    double max_hz = grid_max;
    size_t render_count = count;

    /*
     * A grid ends just beyond its last possible transition frequency,
     * not beyond its broadened profile. Append zero-strength nodes
     * before convolution, so the last line has a visible right wing.
     * The original grid and its moment/sum checks remain unchanged.
     * This also works when reusing a grid with a different linewidth.
     */
    if (right_margin) {
        double extra = ceil(10.0 * (fwhm / step));
        if (!isfinite(extra) || extra < 1.0 ||
            extra > (double)(MAX_NODES - count)) {
            fprintf(stderr, "Right margin exceeds grid size limit\n");
            goto cleanup;
        }
        render_count += (size_t)extra;
        max_hz = (render_count - 1) * step;
        if (!isfinite(max_hz) || max_hz <= grid_max)
            goto cleanup;
    }

    if (argc == 6) {

        if (!parse_number(argv[4], &min_hz) ||
            !parse_number(argv[5], &max_hz) ||
            min_hz < 0.0 ||
            max_hz <= min_hz ||
            max_hz > grid_max) {

            fprintf(stderr, "Invalid output range\n");
            goto cleanup;
        }
    }

    strength = calloc(render_count, sizeof(double));
    spectrum = calloc(render_count, sizeof(double));

    if (!strength || !spectrum)
        goto cleanup;

    Accumulator total = {0};
    Accumulator moment = {0};

    /* Read and validate every grid node. */
    for (size_t i = 0; i < count; i++) {

        double frequency;
        double value;
        int consumed = 0;

        if (!fgets(line, sizeof(line), in) ||
            sscanf(line, "%lf,%lf %n",
                &frequency, &value, &consumed) != 2 ||
            consumed == 0 ||
            line[consumed] != '\0')
            goto cleanup;

        double expected_frequency = i * step;

        if (!isfinite(frequency) ||
            !isfinite(value) || value < 0.0 ||
            fabs(frequency - expected_frequency) >
                8.0 * DBL_EPSILON *
                fmax(1.0, expected_frequency))
            goto cleanup;

        strength[i] = value;

        add(&total, value);
        add(&moment, frequency * value);
    }

    if (fgetc(in) != EOF || ferror(in))
        goto cleanup;

    fclose(in);
    in = NULL;

    if (!matches(total.sum, expected_ac) ||
        !matches(moment.sum, expected_moment)) {

        fprintf(stderr, "Grid conservation FAILED\n");
        goto cleanup;
    }

    puts("Grid validation: PASSED");

    printf("Grid nodes: %zu\n", count);
    printf("Grid step: %.12g Hz\n", step);
    printf("Grid maximum: %.12g Hz\n", grid_max);
    if (right_margin) {
        printf("Rendering nodes: %zu\n", render_count);
        printf("Right display margin: %.12g Hz\n", max_hz-grid_max);
    }
    printf("Field: %.12g mT\n", field);
    printf("Original FWHM: %.12g Hz\n", original_fwhm);
    printf("New FWHM: %.12g Hz\n", fwhm);

    printf("AC strength: %.15g\n", total.sum);
    printf("DC strength (excluded): %.15g\n", dc);

    printf("Discretization error bound: %.6g %%\n",
        100.0 * pow(step / fwhm, 2.0));

    out = fopen(argv[3], "wbx");

    if (!out) {
        perror(argv[3]);
        goto cleanup;
    }

    output_created = 1;

    puts("\nCalculating Lorentzian FFT convolution...");
    fflush(stdout);

    if (ss_lorentz_fft(
            strength, render_count, step,
            fwhm, spectrum) != 0) {

        fprintf(stderr, "FFT convolution failed\n");
        goto cleanup;
    }

    puts("FFT convolution: PASSED");

    if (fprintf(out, "frequency_hz,intensity\n") < 0)
        goto cleanup;

    double peak = -INFINITY;
    double peak_frequency = 0.0;

    size_t exported = 0;

    for (size_t i = 0; i < render_count; i++) {

        double frequency = i * step;
        double value = spectrum[i];

        if (!isfinite(value))
            goto cleanup;

        if (frequency < min_hz ||
            frequency > max_hz)
            continue;

        if (value > peak) {
            peak = value;
            peak_frequency = frequency;
        }

        if (fprintf(out, "%.17g,%.17g\n",
            frequency, value) < 0)
            goto cleanup;

        exported++;
    }

    if (exported == 0)
        goto cleanup;

    int close_status = fclose(out);
    out = NULL;

    if (close_status != 0)
        goto cleanup;

    printf("\nOutput range: %.12g - %.12g Hz\n",
        min_hz, max_hz);

    printf("Exported points: %zu\n", exported);

    printf("Maximum intensity: %.15g\n", peak);
    printf("Maximum frequency: %.12g Hz\n",
        peak_frequency);

    printf("Output: %s\n", argv[3]);

    puts("\nSPECTRUM COMPLETED");

    result = EXIT_SUCCESS;

cleanup:

    if (in)
        fclose(in);

    if (out)
        fclose(out);

    free(strength);
    free(spectrum);

    if (result != EXIT_SUCCESS) {

        if (output_created)
            remove(argv[3]);

        fprintf(stderr, "SPECTRUM FAILED\n");
    }

    return result;
}
