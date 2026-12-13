#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <locale.h>
#include <errno.h>
#include "frequency_grid.h"
#include "lorentz_fft.h"

#define CHUNK 4096u

typedef struct {
    double energy;
    uint64_t dimension;
} Level;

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

static uint32_t get32(const unsigned char *p)
{
    uint32_t value = 0;

    for (unsigned i = 0; i < 4; i++)
        value |= (uint32_t)p[i] << (8u * i);

    return value;
}

static uint64_t get64(const unsigned char *p)
{
    uint64_t value = 0;

    for (unsigned i = 0; i < 8; i++)
        value |= (uint64_t)p[i] << (8u * i);

    return value;
}

static double getdouble(const unsigned char *p)
{
    uint64_t bits = get64(p);

    double value;

    memcpy(&value, &bits, sizeof(value));

    return value;
}

static int matches(double actual, double expected)
{
    return isfinite(actual) &&
           isfinite(expected) &&
           fabs(actual - expected) <=
               1e-10 * fmax(1.0, fabs(expected));
}

static int write_grid(
    FILE *out,
    const SSFrequencyGrid *g,
    double field,
    double fwhm,
    double ac,
    double dc,
    double expected_moment)
{
    Accumulator total = {0};
    Accumulator moment = {0};

    for (size_t i = 0; i < g->count; i++) {
        double f = i * g->step_hz;

        add(&total, g->strength[i]);
        add(&moment, f * g->strength[i]);
    }

    if (!matches(total.sum, ac) ||
        !matches(moment.sum, expected_moment)) {

        fprintf(stderr, "Grid conservation FAILED\n");
        return -1;
    }

    if (fprintf(out,
        "# SSGRID v1\n"
        "# step_hz=%.17g\n"
        "# nodes=%zu\n"
        "# field_mt=%.17g\n"
        "# fwhm_hz=%.17g\n"
        "# ac_strength=%.17g\n"
        "# dc_strength=%.17g\n"
        "# first_moment=%.17g\n"
        "frequency_hz,strength\n",
        g->step_hz, g->count,
        field, fwhm,
        ac, dc, moment.sum) < 0)
        return -1;

    for (size_t i = 0; i < g->count; i++) {
        if (fprintf(out, "%.17g,%.17g\n",
            i * g->step_hz,
            g->strength[i]) < 0)
            return -1;
    }

    printf("\nGrid step: %.12g Hz\n", g->step_hz);
    printf("Grid nodes: %zu\n", g->count);
    printf("Grid strength: %.15g\n", total.sum);
    printf("Grid strength error: %.6e\n",
           fabs(total.sum - ac));
    printf("Original first moment: %.15g\n",
           expected_moment);
    printf("Grid first moment: %.15g\n",
           moment.sum);
    printf("Grid moment error: %.6e\n",
           fabs(moment.sum - expected_moment));

    puts("Grid strength conservation: PASSED");
    puts("Grid first moment conservation: PASSED");

    return 0;
}


/* Local spectrum: bin nearby AC transitions on a shifted grid. Distant
 * Lorentzian wings are evaluated at both window endpoints and linearly
 * interpolated, with a pointwise absolute error bound. */
#define WINDOW_MAX_NODES 2000000u
#define DIRECT_MAX_PAIRS 4096u
#define OVERVIEW_MAX_BINS 16384u
#define DIRECT_MAX_EVALUATIONS UINT64_C(4000000)

typedef struct {
    double frequency;
    double strength;
} DirectLine;

typedef struct {
    double left, right, step, fwhm, padded_span;
    size_t intervals, pad;
    Accumulator near, far, tail_left, tail_right, tail_error;
} Window;

static int parse_finite(const char *text, double *value)
{
    char *end;
    errno = 0;
    double v = strtod(text, &end);
    if (end == text || *end || errno || !isfinite(v))
        return -1;
    *value = v;
    return 0;
}

static int init_window(Window *w, SSFrequencyGrid *g,
                       double requested_step, double guard, int direct,
                       int overview)
{
    double span = w->right - w->left;
    if (w->left < 0.0 || !isfinite(span) || span <= 0.0 ||
        requested_step <= 0.0 || w->fwhm <= 0.0 ||
        (!overview && requested_step / w->fwhm > 0.100000000001) ||
        guard <= 0.0) {
        fprintf(stderr, "Invalid window: require 0 <= left < right, "
                        "0 < step <= FWHM/10 and guard > 0\n");
        return -1;
    }

    double n = ceil(span / requested_step);
    if (!isfinite(n) || n < 1.0 || n > WINDOW_MAX_NODES - 4u) {
        fprintf(stderr, "Requested window contains too many nodes\n");
        return -1;
    }
    w->intervals = (size_t)n;
    w->step = span / n;
    if (w->step <= 0.0 || w->right - w->step == w->right ||
        w->left + w->step == w->left) {
        fprintf(stderr, "Step below frequency precision\n");
        return -1;
    }

    // Direct summation needs only the requested output grid. All
    // positive-frequency transitions contribute, even distant ones.
    if (overview && w->intervals > OVERVIEW_MAX_BINS) {
        fprintf(stderr,"Overview bin limit exceeded\n");
        return -1;
    }
    if (direct || overview)
        return 0;

    double p = ceil(guard / w->step);
    if (!isfinite(p) || p < 1.0 ||
        n + 2.0*p + 3.0 > WINDOW_MAX_NODES) {
        fprintf(stderr, "Padded window too large; reduce window or guard\n");
        return -1;
    }
    w->pad = (size_t)p;
    w->padded_span = (n + 2.0*p)*w->step;

    if (ss_grid_init(g, w->padded_span, w->step) != 0 ||
        g->count < w->intervals + 2*w->pad + 1 ||
        g->count > WINDOW_MAX_NODES) {
        fprintf(stderr, "Cannot initialize local grid\n");
        return -1;
    }
    return 0;
}

static int window_add(Window *w, SSFrequencyGrid *g,
                      double frequency, double strength)
{
    if (strength == 0.0)
        return 0;

    double rel = (frequency - w->left) + w->pad*w->step;
    if (rel >= 0.0 && rel <= w->padded_span) {
        if (ss_grid_add(g, rel, strength) != 0)
            return -1;
        add(&w->near, strength);
        return 0;
    }

    /* Outside the padded grid, each profile is monotonic on the
     * displayed interval. Linear interpolation of its endpoint values
     * has error <= min(endpoint variation, W^2 max|L''|/8).
     * |L''| <= 6 S h / (pi (d_min^2+h^2)^2). */
    const double h = w->fwhm/2.0;
    const double pi = acos(-1.0);
    double da = frequency - w->left;
    double db = frequency - w->right;
    double d = fmin(fabs(da), fabs(db));
    double a = (strength/pi)*(h/(da*da+h*h));
    double b = (strength/pi)*(h/(db*db+h*h));
    double r = (w->right-w->left)/hypot(d,h);
    double error = fmin(fabs(a-b), 0.75*r*r*fmax(a,b));
    if (!isfinite(a) || !isfinite(b) || !isfinite(error))
        return -1;
    add(&w->far, strength);
    add(&w->tail_left, a);
    add(&w->tail_right, b);
    add(&w->tail_error, error);
    return 0;
}

static int write_window(FILE *out, const Window *w,
                        const SSFrequencyGrid *g, double ac)
{
    Accumulator sum = {0};
    for (size_t i = 0; i < g->count; ++i)
        add(&sum, g->strength[i]);
    if (!matches(sum.sum, w->near.sum) ||
        !matches(w->near.sum + w->far.sum, ac) ||
        !isfinite(w->tail_left.sum) || !isfinite(w->tail_right.sum) ||
        !isfinite(w->tail_error.sum)) {
        fprintf(stderr, "Local grid strength check FAILED\n");
        return -1;
    }

    double *y = calloc(g->count, sizeof(*y));
    if (!y)
        return -1;
    int result = -1;
    if (ss_lorentz_fft(g->strength, g->count, w->step, w->fwhm, y) != 0)
        goto done;
    if (fprintf(out, "frequency_hz,intensity\n") < 0)
        goto done;

    double peak = 0.0;
    double previous = -1.0;
    double roundoff = 1e-12*(w->near.sum/(acos(-1.0)*(w->fwhm/2.0))
        + fmax(w->tail_left.sum, w->tail_right.sum));
    if (!isfinite(roundoff))
        goto done;
    for (size_t i = 0; i <= w->intervals; ++i) {
        double t = (double)i/(double)w->intervals;
        double f = i == w->intervals ? w->right : w->left + i*w->step;
        double value = y[w->pad+i] +
            (1.0-t)*w->tail_left.sum + t*w->tail_right.sum;
        if (!isfinite(value) || value < -roundoff || f <= previous)
            goto done;
        value = fmax(0.0, value);
        if (fprintf(out, "%.17g,%.17g\n", f, value) < 0)
            goto done;
        previous = f;
        peak = fmax(peak, value);
    }

    printf("\nLocal window: %.12g .. %.12g Hz\n", w->left, w->right);
    printf("Grid step: %.12g Hz\n", w->step);
    printf("Padded grid nodes: %zu\n", g->count);
    printf("Exported points: %zu\n", w->intervals+1);
    printf("Guard per side: %.12g Hz\n", w->pad*w->step);
    printf("Near AC strength: %.15g\n", w->near.sum);
    printf("Far AC strength: %.15g\n", w->far.sum);
    puts("Local grid strength conservation: PASSED");
    printf("Single-line gridding bound: %.6g %% of line peak\n",
           100.0*pow(w->step/w->fwhm, 2));
    printf("Far-wing interpolation error bound: %.6g (strength/Hz)\n",
           w->tail_error.sum);
    printf("Maximum intensity: %.15g (strength/Hz)\n", peak);
    if (peak > 0.0) {
        double pct = 100.0*(w->tail_error.sum/peak);
        printf("Far-wing error bound relative to window peak: %.6g %%\n", pct);
        if (pct > 0.1)
            puts("WARNING: increase guard for tighter far-wing accuracy");
    }
    puts("DC excluded; area-normalized Lorentzian");
    result = 0;

done:
    free(y);
    return result;
}

/* Exact Lorentzian evaluation at the requested sample frequencies.
 * There is no transition binning, FFT or far-wing approximation. */
static int write_direct(FILE *out, const Window *w,
                        const DirectLine *lines, size_t count, double ac)
{
    Accumulator sum = {0};
    for (size_t k = 0; k < count; ++k)
        add(&sum, lines[k].strength);
    if (!matches(sum.sum, ac))
        return -1;

    double half = w->fwhm/2.0;
    double pi = acos(-1.0);
    if (half <= 0.0 || fprintf(out, "frequency_hz,intensity\n") < 0)
        return -1;

    double previous = -1.0;
    double peak = 0.0;
    for (size_t i = 0; i <= w->intervals; ++i) {
        double f = i == w->intervals ? w->right : w->left+i*w->step;
        if (!isfinite(f) || f <= previous)
            return -1;
        Accumulator y = {0};
        for (size_t k = 0; k < count; ++k) {
            double d = hypot(f-lines[k].frequency,half);
            double value = (lines[k].strength/pi)*((half/d)/d);
            if (!isfinite(value) || value < 0.0)
                return -1;
            add(&y,value);
        }
        if (!isfinite(y.sum) ||
            fprintf(out,"%.17g,%.17g\n",f,y.sum) < 0)
            return -1;
        previous = f;
        peak = fmax(peak,y.sum);
    }

    puts("\nRendering method: direct Lorentzian summation");
    printf("Local window: %.12g .. %.12g Hz\n",w->left,w->right);
    printf("Grid step: %.12g Hz\n",w->step);
    printf("Exported points: %zu\n",w->intervals+1);
    printf("Nonzero AC transitions: %zu\n",count);
    printf("Maximum intensity: %.15g (strength/Hz)\n",peak);
    puts("Direct AC strength conservation: PASSED");
    puts("DC excluded; area-normalized Lorentzian");
    return 0;
}

/* Coarse overview of the exact transition list. Each bin stores the
 * integrated AC strength, NOT a sample of a broadened Lorentzian.
 * Endpoints are zero sentinels for the plot's frequency extent.
 * Selected-window and excluded strengths are separately checked. */
static int write_overview(FILE *out, const Window *w,
                          const Accumulator *bins, double included,
                          double excluded, double ac)
{
    Accumulator sum = {0};
    for (size_t i=0; i<w->intervals; ++i) {
        if (!isfinite(bins[i].sum) || bins[i].sum < 0)
            return -1;
        add(&sum,bins[i].sum);
    }
    if (!matches(sum.sum,included) || !matches(included+excluded,ac)) {
        fprintf(stderr,"Overview strength conservation FAILED\n");
        return -1;
    }
    if (fprintf(out,"frequency_hz,intensity\n%.17g,0\n",w->left) < 0)
        return -1;
    double previous = w->left;
    for (size_t i=0; i<w->intervals; ++i) {
        const double f = w->left+((double)i+0.5)*w->step;
        if (!isfinite(f) || f<=previous || f>=w->right ||
            fprintf(out,"%.17g,%.17g\n",f,bins[i].sum)<0)
            return -1;
        previous=f;
    }
    if (fprintf(out,"%.17g,0\n",w->right)<0)
        return -1;
    puts("\nRendering method: binned AC strength overview (not Lorentzian samples)");
    printf("Overview window: %.12g .. %.12g Hz\n",w->left,w->right);
    printf("Overview bins: %zu\n",w->intervals);
    printf("Bin width: %.12g Hz\n",w->step);
    printf("Included AC strength: %.15g\n",included);
    printf("Outside window AC strength: %.15g\n",excluded);
    puts("Overview strength conservation: PASSED");
    return 0;
}

int main(int argc, char **argv)
{
    setlocale(LC_NUMERIC, "C");

    int grid_mode =
        (argc == 5 || argc == 6) && strcmp(argv[2], "--grid") == 0;

    int window_mode = (argc == 8 || argc == 9) &&
                      strcmp(argv[2], "--window") == 0;
    int direct_mode = window_mode && argc == 9 &&
                      strcmp(argv[8], "--direct") == 0;
    int overview_mode = window_mode && argc == 9 &&
                        strcmp(argv[8], "--overview") == 0;

    if ((argc != 2 && argc != 3 && !grid_mode && !window_mode) ||
        (argc == 3 && (strcmp(argv[2], "--window") == 0 ||
                       strcmp(argv[2], "--grid") == 0))) {
        fprintf(stderr,
            "Usage: %s input.ssp [output.csv]\n"
            "       %s input.ssp --grid step output.grid.csv [max_hz]\n"
            "       %s input.ssp --window left right step fwhm output.csv [guard | --direct | --overview]\n",
            argv[0], argv[0], argv[0]);

        return EXIT_FAILURE;
    }

    FILE *in = NULL;
    FILE *out = NULL;

    Level *levels = NULL;
    DirectLine *direct_lines = NULL;
    Accumulator *overview_bins = NULL;
    Accumulator included = {0}, excluded = {0};
    size_t direct_count = 0;
    SSFrequencyGrid grid = {0};

    double grid_step = 0.0;
    double grid_max_requested = -1.0;

    Window window = {0};
    double guard = 100.0;
    const char *output_path = window_mode ? argv[7] :
        (grid_mode ? argv[4] : (argc == 3 ? argv[2] : NULL));

    if (window_mode) {
        if (parse_finite(argv[3], &window.left) != 0 ||
            parse_finite(argv[4], &window.right) != 0 ||
            parse_finite(argv[5], &grid_step) != 0 ||
            parse_finite(argv[6], &window.fwhm) != 0 ||
            (argc == 9 && !direct_mode && !overview_mode &&
             parse_finite(argv[8], &guard) != 0)) {
            fprintf(stderr, "Invalid local-window parameters\n");
            return EXIT_FAILURE;
        }
    }

    if (grid_mode) {
        char *end;
        errno = 0;

        grid_step = strtod(argv[3], &end);

        if (errno || end == argv[3] || *end ||
            !isfinite(grid_step) ||
            grid_step <= 0.0) {

            fprintf(stderr, "Invalid grid step\n");
            return EXIT_FAILURE;
        }
        if (argc == 6 &&
            (parse_finite(argv[5], &grid_max_requested) != 0 ||
             grid_max_requested < 0.0)) {
            fprintf(stderr, "Invalid requested grid maximum\n");
            return EXIT_FAILURE;
        }
    }

    int result = EXIT_FAILURE;
    int output_created = 0;

    in = fopen(argv[1], "rb");

    if (!in) {
        perror(argv[1]);
        goto cleanup;
    }

    /* Check file size using 64-bit offsets. */
    if (_fseeki64(in, 0, SEEK_END) != 0)
        goto cleanup;

    int64_t file_size = _ftelli64(in);

    if (file_size < 64)
        goto cleanup;

    if (_fseeki64(in, 0, SEEK_SET) != 0)
        goto cleanup;

    unsigned char header[64];

    if (fread(header, 1, 64, in) != 64)
        goto cleanup;

    if (memcmp(header, "SSSPBIN", 8) != 0 ||
        get32(header + 8) != 1 ||
        get32(header + 12) != 64 ||
        get32(header + 20) != 0) {

        fprintf(stderr, "Invalid SSP header\n");
        goto cleanup;
    }

    uint32_t nspins = get32(header + 16);

    uint64_t level_count = get64(header + 24);
    uint64_t pair_count = get64(header + 32);

    double field = getdouble(header + 40);
    double fwhm = getdouble(header + 48);
    double tolerance = getdouble(header + 56);

    if (nspins == 0 || nspins > 16 ||
        level_count == 0 ||
        level_count > (UINT64_C(1) << nspins) ||
        pair_count == UINT64_MAX ||
        pair_count > level_count * (level_count + 1) / 2 ||
        !isfinite(field) ||
        !isfinite(fwhm) || fwhm < 0.0 ||
        !isfinite(tolerance) || tolerance < 0.0) {

        fprintf(stderr, "Invalid SSP metadata\n");
        goto cleanup;
    }

    uint64_t expected_size =
        64 + 16 * level_count + 16 * pair_count;

    if ((uint64_t)file_size != expected_size) {

        fprintf(stderr, "Incorrect SSP file size\n");
        goto cleanup;
    }

    levels = calloc((size_t)level_count, sizeof(*levels));

    if (!levels)
        goto cleanup;

    uint64_t dimension = UINT64_C(1) << nspins;
    uint64_t dimension_sum = 0;

    /* Read the energy level table. */
    for (uint64_t i = 0; i < level_count; i++) {

        unsigned char record[16];

        if (fread(record, 1, 16, in) != 16)
            goto cleanup;

        levels[i].energy = getdouble(record);
        levels[i].dimension = get64(record + 8);

        if (!isfinite(levels[i].energy) ||
            levels[i].dimension == 0 ||
            levels[i].dimension > dimension - dimension_sum)
            goto cleanup;

        if (i > 0 &&
            levels[i].energy <= levels[i-1].energy)
            goto cleanup;

        dimension_sum += levels[i].dimension;
    }

    if (dimension_sum != dimension)
        goto cleanup;

    if (window_mode) {
        if (init_window(&window,&grid,grid_step,guard,direct_mode,
                        overview_mode) != 0)
            goto cleanup;
        if (overview_mode) {
            overview_bins = calloc(window.intervals,sizeof(*overview_bins));
            if (!overview_bins)
                goto cleanup;
        }
        if (direct_mode) {
            if (pair_count > DIRECT_MAX_PAIRS ||
                pair_count > DIRECT_MAX_EVALUATIONS/(window.intervals+1)) {
                fprintf(stderr, "Direct rendering work limit exceeded; use FFT window mode\n");
                goto cleanup;
            }
            direct_lines = calloc(pair_count ? (size_t)pair_count : 1,
                                  sizeof(*direct_lines));
            if (!direct_lines)
                goto cleanup;
        }
    } else if (grid_mode) {

        /* A caller may supply the maximum frequency of actual nonzero
         * AC transitions. Validate every pair below: a positive-strength
         * transition beyond this bound is an error, never dropped. */
        double max_hz = grid_max_requested >= 0.0 ?
            grid_max_requested :
            levels[level_count - 1].energy - levels[0].energy;

        if (ss_grid_init(
                &grid, max_hz, grid_step) != 0) {

            fprintf(stderr, "Cannot initialize grid\n");
            goto cleanup;
        }
    }

    /* Optional CSV export. */
    if (argc == 3) {

        out = fopen(argv[2], "wbx");

        if (!out) {
            perror(argv[2]);
            goto cleanup;
        }

        output_created = 1;

        if (fprintf(out,
            "block_a,block_b,dim_a,dim_b,"
            "energy_a_hz,energy_b_hz,"
            "frequency_hz,total_strength\n") < 0)
            goto cleanup;
    }

    printf("SSP version: 1\n");
    printf("Spins: %u\n", (unsigned)nspins);
    printf("Dimension: %llu\n",
           (unsigned long long)dimension);

    printf("Field: %.12g mT\n", field);
    printf("FWHM: %.12g Hz\n", fwhm);
    printf("Energy tolerance: %.6e Hz\n", tolerance);

    printf("Energy levels: %llu\n",
           (unsigned long long)level_count);

    printf("Energy pairs: %llu\n",
           (unsigned long long)pair_count);

    printf("File size: %llu bytes\n\n",
           (unsigned long long)file_size);

    unsigned char buffer[16 * CHUNK];

    uint32_t previous_a = 0;
    uint32_t previous_b = 0;

    uint64_t processed = 0;

    Accumulator ac = {0};
    Accumulator dc = {0};
    Accumulator ac_moment = {0};

    /* Read transitions in chunks. */
    while (processed < pair_count) {

        uint64_t remaining = pair_count - processed;

        size_t count = remaining > CHUNK
            ? CHUNK : (size_t)remaining;

        if (fread(buffer, 16, count, in) != count)
            goto cleanup;

        for (size_t i = 0; i < count; i++) {

            const unsigned char *p = buffer + 16 * i;

            uint32_t a = get32(p);
            uint32_t b = get32(p + 4);

            double strength = getdouble(p + 8);

            if (a > b || b >= level_count ||
                !isfinite(strength) || strength < 0.0)
                goto cleanup;

            if (processed + i > 0 &&
                (a < previous_a ||
                (a == previous_a && b <= previous_b)))
                goto cleanup;

            previous_a = a;
            previous_b = b;

            double frequency = (a == b)
                ? 0.0
                : levels[b].energy - levels[a].energy;

            if (!isfinite(frequency) || frequency < 0.0)
                goto cleanup;

            if (a == b) {
                add(&dc, strength);
            } else {
                add(&ac, strength);

                if (grid_mode) {
                    if (strength > 0.0 &&
                        ss_grid_add(&grid, frequency, strength) != 0) {
                        fprintf(stderr, "Nonzero transition outside grid or grid accumulation failed\n");
                        goto cleanup;
                    }

                    add(&ac_moment,
                        frequency * strength);
                } else if (overview_mode) {
                    if (strength > 0.0) {
                        if (frequency < window.left || frequency > window.right) {
                            add(&excluded,strength);
                        } else {
                            double q = (frequency-window.left)/window.step;
                            size_t bin = q >= (double)window.intervals ?
                                window.intervals-1 : (size_t)q;
                            add(&overview_bins[bin],strength);
                            add(&included,strength);
                        }
                    }
                } else if (direct_mode) {
                    if (strength > 0.0) {
                        direct_lines[direct_count].frequency = frequency;
                        direct_lines[direct_count].strength = strength;
                        direct_count++;
                    }
                } else if (window_mode) {
                    if (window_add(&window, &grid, frequency, strength) != 0)
                        goto cleanup;
                }
            }

            if (out && fprintf(out,
                "%u,%u,%llu,%llu,"
                "%.17g,%.17g,%.17g,%.17g\n",
                (unsigned)a,
                (unsigned)b,
                (unsigned long long)levels[a].dimension,
                (unsigned long long)levels[b].dimension,
                levels[a].energy,
                levels[b].energy,
                frequency,
                strength) < 0)
                goto cleanup;
        }

        processed += count;
    }

    if (fgetc(in) != EOF || ferror(in))
        goto cleanup;

    if (!isfinite(ac.sum) ||
        !isfinite(dc.sum) ||
        !isfinite(ac.sum + dc.sum))
        goto cleanup;

    if (window_mode) {
        out = fopen(output_path, "wbx");
        if (!out) {
            perror(output_path);
            goto cleanup;
        }
        output_created = 1;
        if (overview_mode) {
            if (write_overview(out,&window,overview_bins,included.sum,
                               excluded.sum,ac.sum) != 0)
                goto cleanup;
        } else if (direct_mode) {
            if (write_direct(out, &window, direct_lines, direct_count, ac.sum) != 0)
                goto cleanup;
        } else if (write_window(out, &window, &grid, ac.sum) != 0)
            goto cleanup;
    } else if (grid_mode) {

        out = fopen(output_path, "wbx");

        if (!out) {
            perror(output_path);
            goto cleanup;
        }

        output_created = 1;

        if (write_grid(
                out, &grid, field, fwhm,
                ac.sum, dc.sum,
                ac_moment.sum) != 0)
            goto cleanup;
    }

    if (out) {

        int status = fclose(out);

        out = NULL;

        if (status != 0)
            goto cleanup;
    }

    printf("AC strength:    %.15g\n", ac.sum);
    printf("DC strength:    %.15g\n", dc.sum);
    printf("Total strength: %.15g\n", ac.sum + dc.sum);

    puts("\nSSP VALIDATION PASSED");

    result = EXIT_SUCCESS;

cleanup:

    if (in)
        fclose(in);

    if (out)
        fclose(out);

    free(levels);
    free(direct_lines);
    free(overview_bins);
    ss_grid_free(&grid);

    if (result != EXIT_SUCCESS) {

        if (output_created)
            remove(output_path);

        fprintf(stderr, "SSP VALIDATION FAILED\n");
    }

    return result;
}
