#define WIN32_LEAN_AND_MEAN

#include <windows.h>
#include <psapi.h>

#include "set_reader.h"
#include "spectrum.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <locale.h>
#include <stdint.h>

#define BUFFER_LIMIT (64u * 1024u * 1024u)
#define TILE_COLS 128
#define MIB (1024.0 * 1024.0)

typedef struct {

    SSContribution *data;

    size_t used;
    size_t capacity;

} Collector;

static double wall_seconds(void)
{
    LARGE_INTEGER counter;
    LARGE_INTEGER frequency;

    QueryPerformanceCounter(&counter);
    QueryPerformanceFrequency(&frequency);

    return (double)counter.QuadPart /
           (double)frequency.QuadPart;
}

static void print_memory(void)
{
    PROCESS_MEMORY_COUNTERS pm = {0};

    pm.cb = sizeof(pm);

    if (GetProcessMemoryInfo(
            GetCurrentProcess(), &pm, sizeof(pm))) {

        printf("Peak working set: %.2f MiB\n",
            pm.PeakWorkingSetSize / MIB);
    }
}

static int collect(
    const SSContribution *entry,
    void *context)
{
    Collector *c = context;

    if (c->used >= c->capacity)
        return -1;

    c->data[c->used++] = *entry;

    return 0;
}

static int compare_contributions(
    const void *a, const void *b)
{
    const SSContribution *x = a;
    const SSContribution *y = b;

    if (x->level_a != y->level_a)
        return (x->level_a > y->level_a) -
               (x->level_a < y->level_a);

    return (x->level_b > y->level_b) -
           (x->level_b < y->level_b);
}

static int save_csv(
    const char *path,
    Collector *c,
    const SSEnergyLevels *levels,
    size_t *line_count)
{
    qsort(c->data, c->used,
          sizeof(*c->data),
          compare_contributions);

    FILE *f = fopen(path, "wbx");

    if (!f) {
        perror(path);
        return -1;
    }

    int failed = 0;

    *line_count = 0;

    if (fprintf(f,
        "block_a,block_b,dim_a,dim_b,"
        "energy_a_hz,energy_b_hz,"
        "frequency_hz,total_strength\n") < 0)
        failed = 1;

    size_t i = 0;

    while (!failed && i < c->used) {

        uint32_t a = c->data[i].level_a;
        uint32_t b = c->data[i].level_b;

        double sum = 0.0;
        double correction = 0.0;

        /* Merge contributions to the same energy pair. */
        do {

            double y =
                c->data[i].strength - correction;

            double t = sum + y;

            correction = (t - sum) - y;
            sum = t;

            i++;

        } while (i < c->used &&
                 c->data[i].level_a == a &&
                 c->data[i].level_b == b);

        const SSEnergyLevel *A =
            &levels->levels[a];

        const SSEnergyLevel *B =
            &levels->levels[b];

        double frequency =
            (a == b) ? 0.0 :
            B->energy_hz - A->energy_hz;

        if (fprintf(f,
            "%u,%u,%zu,%zu,"
            "%.17g,%.17g,%.17g,%.17g\n",
            (unsigned)a,
            (unsigned)b,
            A->dimension,
            B->dimension,
            A->energy_hz,
            B->energy_hz,
            frequency,
            sum) < 0) {

            failed = 1;
            break;
        }

        (*line_count)++;
    }

    if (fclose(f) != 0)
        failed = 1;

    if (failed) {

        remove(path);

        return -1;
    }

    return 0;
}

int main(int argc, char **argv)
{
    setlocale(LC_NUMERIC, "C");

    if (argc != 3) {

        fprintf(stderr,
            "Usage: %s input.set output.csv\n",
            argv[0]);

        return EXIT_FAILURE;
    }

    const double start = wall_seconds();

    int result = EXIT_FAILURE;

    SSSet input = {0};
    SSBasis basis = {0};

    SSEigenBlock blocks[SS_MAX_SPINS + 1] = {0};

    SSEnergyLevels levels = {0};
    SSSpectrumStats stats = {0};

    Collector collector = {0};

    char error[1024];

    if (ss_set_read(argv[1], &input,
                    error, sizeof(error)) != 0) {

        fprintf(stderr, "%s\n", error);

        goto cleanup;
    }

    if (input.field_sweep) {

        fprintf(stderr,
            "Field sweeps are not implemented yet.\n");

        goto cleanup;
    }

    const SSModel *m = &input.model;

    if (ss_basis_init(&basis, m->nspins) != 0)
        goto cleanup;

    uint64_t candidates = 0;

    for (unsigned k = 0; k < m->nspins; k++) {

        candidates +=
            (uint64_t)basis.sector_dim[k] *
            (uint64_t)basis.sector_dim[k + 1];
    }

    printf("SpinSpec Desktop - development build\n\n");

    printf("Model: %s\n", input.title);
    printf("Spins: %u\n", m->nspins);
    printf("Dimension: %zu\n", basis.dimension);
    printf("Field: %.12g mT\n", m->field_mt);
    printf("FWHM: %.12g Hz\n", input.fwhm_hz);

    printf("Candidate transitions: %llu\n\n",
           (unsigned long long)candidates);

    if (candidates >
        BUFFER_LIMIT / sizeof(SSContribution)) {

        fprintf(stderr,
            "Temporary 64 MiB collector limit exceeded.\n"
            "Disk-backed collector is required.\n");

        goto cleanup;
    }

    collector.capacity = (size_t)candidates;

    collector.data = malloc(
        collector.capacity *
        sizeof(SSContribution));

    if (!collector.data)
        goto cleanup;

    double eigen_start = wall_seconds();

    puts("Diagonalization:");

    for (unsigned k = 0; k <= m->nspins; k++) {

        double t = wall_seconds();

        if (ss_diagonalize_sector(
                &basis, m, k, &blocks[k]) != 0) {

            fprintf(stderr,
                "Diagonalization failed in sector %u\n",
                k);

            goto cleanup;
        }

        printf(
            "  Sector %2u: dim=%5zu "
            "time=%.4f s, workspace=%.3f MiB\n",
            k,
            blocks[k].dimension,
            wall_seconds() - t,
            blocks[k].workspace_bytes / MIB
        );

        fflush(stdout);
    }

    printf("Diagonalization time: %.4f s\n\n",
           wall_seconds() - eigen_start);

    if (ss_energy_levels_build(
            &basis, blocks, &levels) != 0)
        goto cleanup;

    printf("Energy blocks: %zu\n",
           levels.level_count);

    printf("Energy tolerance: %.6e Hz\n",
           levels.tolerance_hz);

    double weights[SS_MAX_SPINS];

    if (ss_observer_weights(m, weights) != 0)
        goto cleanup;

    double observer_start = wall_seconds();

    if (ss_spectrum_walk(
            &basis, blocks, &levels,
            weights, TILE_COLS,
            collect, &collector, &stats) != 0) {

        fprintf(stderr,
            "Observer calculation failed.\n");

        goto cleanup;
    }

    printf("Observer time: %.4f s\n\n",
           wall_seconds() - observer_start);

    double sum_error =
        fabs(stats.total_strength -
             stats.expected_strength);

    printf("AC strength:    %.15g\n",
           stats.ac_strength);

    printf("DC strength:    %.15g\n",
           stats.dc_strength);

    printf("Total strength: %.15g\n",
           stats.total_strength);

    printf("Sum rule:       %.15g\n",
           stats.expected_strength);

    printf("Sum rule error: %.6e\n",
           sum_error);

    if (sum_error >
        1e-10 * fmax(1.0, stats.expected_strength)) {

        fprintf(stderr, "Sum rule FAILED.\n");

        goto cleanup;
    }

    puts("Sum rule: PASSED");

    /* Eigenvectors are no longer needed. */
    for (unsigned k = 0; k <= m->nspins; k++)
        ss_eigenblock_free(&blocks[k]);

    size_t line_count = 0;

    double export_start = wall_seconds();

    if (save_csv(argv[2], &collector,
                 &levels, &line_count) != 0) {

        fprintf(stderr, "CSV export failed.\n");

        goto cleanup;
    }

    printf("\nContributions: %zu\n",
           collector.used);

    printf("Exported energy pairs: %zu\n",
           line_count);

    printf("CSV export time: %.4f s\n",
           wall_seconds() - export_start);

    printf("Output: %s\n", argv[2]);

    result = EXIT_SUCCESS;

cleanup:

    for (unsigned k = 0; k <= SS_MAX_SPINS; k++)
        ss_eigenblock_free(&blocks[k]);

    ss_energy_levels_free(&levels);
    ss_basis_free(&basis);

    free(collector.data);

    print_memory();

    printf("Total time: %.4f s\n",
           wall_seconds() - start);

    if (result == EXIT_SUCCESS)
        puts("\nCALCULATION COMPLETED");
    else
        fprintf(stderr, "\nCALCULATION FAILED\n");

    return result;
}
