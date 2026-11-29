#define WIN32_LEAN_AND_MEAN

#include <windows.h>
#include <psapi.h>

#include "set_reader.h"
#include "spectrum.h"
#include "run_store.h"
#include "binary_spectrum.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <locale.h>
#include <stdint.h>
#include <errno.h>
#include <string.h>

#define BUFFER_LIMIT (64u * 1024u * 1024u)
#define TILE_COLS 128
#define MIB (1024.0 * 1024.0)

/* Must match the limit in run_store.c. */
#define MAX_DISK_RUNS 256

typedef struct {
    double sum;
    double correction;
} Accumulator;

typedef struct {
    FILE *file;
    const SSEnergyLevels *levels;
    size_t line_count;

    int binary;
    SSBinaryWriter binary_writer;

    Accumulator ac;
    Accumulator dc;
} CSVWriter;

static void add(Accumulator *a, double value)
{
    double y = value - a->correction;
    double t = a->sum + y;

    a->correction = (t - a->sum) - y;
    a->sum = t;
}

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

        printf("Peak commit:      %.2f MiB\n",
            pm.PeakPagefileUsage / MIB);
    }
}

/* Select buffer size, optionally overridden for testing. */
static size_t buffer_capacity(uint64_t candidates)
{
    size_t capacity =
        BUFFER_LIMIT / sizeof(SSContribution);

    const char *env =
        getenv("SPINSPEC_RUN_RECORDS");

    if (env && *env) {

        char *end;

        errno = 0;

        unsigned long long value =
            strtoull(env, &end, 10);

        if (errno || end == env || *end ||
            env[0] == '-' ||
            value == 0 || value > capacity) {

            fprintf(stderr,
                "Invalid SPINSPEC_RUN_RECORDS\n");

            return 0;
        }

        capacity = (size_t)value;
    }

    if (candidates < capacity)
        capacity = (size_t)candidates;

    if (capacity == 0)
        return 0;

    if (candidates >
        (uint64_t)capacity * MAX_DISK_RUNS) {

        fprintf(stderr,
            "Buffer too small for worst-case run count\n");

        return 0;
    }

    return capacity;
}

/* Write one merged energy pair directly to CSV. */
static int write_entry(
    const SSContribution *entry,
    void *context)
{
    CSVWriter *w = context;

    uint32_t a = entry->level_a;
    uint32_t b = entry->level_b;

    if (a > b ||
        b >= w->levels->level_count ||
        !isfinite(entry->strength) ||
        entry->strength < 0.0)
        return -1;

    const SSEnergyLevel *A =
        &w->levels->levels[a];

    const SSEnergyLevel *B =
        &w->levels->levels[b];

    double frequency =
        (a == b) ? 0.0 :
        B->energy_hz - A->energy_hz;

    if (!isfinite(frequency) || frequency < 0.0)
        return -1;

    if (w->binary) {
        if (ss_binary_write(entry, &w->binary_writer) != 0)
            return -1;

    } else if (fprintf(w->file,
        "%u,%u,%zu,%zu,"
        "%.17g,%.17g,%.17g,%.17g\n",
        (unsigned)a,
        (unsigned)b,
        A->dimension,
        B->dimension,
        A->energy_hz,
        B->energy_hz,
        frequency,
        entry->strength) < 0)
        return -1;

    if (a == b)
        add(&w->dc, entry->strength);
    else
        add(&w->ac, entry->strength);

    w->line_count++;

    return 0;
}

static int strength_matches(double actual, double expected)
{
    return isfinite(actual) &&
           isfinite(expected) &&
           fabs(actual - expected) <=
               1e-10 * fmax(1.0, fabs(expected));
}

int main(int argc, char **argv)
{
    setlocale(LC_NUMERIC, "C");

    const int binary =
        argc == 4 && strcmp(argv[3], "--binary") == 0;

    if (argc != 3 && !binary) {

        fprintf(stderr,
            "Usage: %s input.set output.csv\n"
            "       %s input.set output.ssp --binary\n",
            argv[0], argv[0]);

        return EXIT_FAILURE;
    }

    const double start = wall_seconds();

    int result = EXIT_FAILURE;

    SSSet input = {0};
    SSBasis basis = {0};

    SSEigenBlock blocks[SS_MAX_SPINS + 1] = {0};

    SSEnergyLevels levels = {0};
    SSSpectrumStats stats = {0};

    SSRunStore *store = NULL;

    FILE *csv = NULL;
    int csv_created = 0;

    char error[1024];
    char prefix[1024];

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

    size_t capacity = buffer_capacity(candidates);

    if (capacity == 0)
        goto cleanup;

    int prefix_length = snprintf(
        prefix, sizeof(prefix),
        "%s.run", argv[2]);

    if (prefix_length < 0 ||
        (size_t)prefix_length >= sizeof(prefix)) {

        fprintf(stderr, "Output path too long\n");
        goto cleanup;
    }

    /* Reserve output file before expensive computation. */
    csv = fopen(argv[2], "wbx");

    if (!csv) {
        perror(argv[2]);
        goto cleanup;
    }

    csv_created = 1;

    printf("SpinSpec Desktop - development build\n\n");

    printf("Model: %s\n", input.title);
    printf("Spins: %u\n", m->nspins);
    printf("Dimension: %zu\n", basis.dimension);
    printf("Field: %.12g mT\n", m->field_mt);
    printf("FWHM: %.12g Hz\n", input.fwhm_hz);

    printf("Output format: %s\n",
           binary ? "SSP v1" : "CSV");

    printf("Candidate transitions: %llu\n",
           (unsigned long long)candidates);

    printf("Buffer capacity: %zu records (%.3f MiB)\n\n",
        capacity,
        capacity * sizeof(SSContribution) / MIB);

    double eigen_start = wall_seconds();

    puts("Diagonalization:");

    const unsigned center = (m->nspins + 1u) / 2u;

    for (unsigned step = 0; step <= m->nspins; step++) {

        unsigned k = (step % 2u == 0u)
            ? center + step / 2u
            : center - (step + 1u) / 2u;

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

    store = ss_runs_open(prefix, capacity);

    if (!store) {

        fprintf(stderr, "Cannot allocate run store\n");
        goto cleanup;
    }

    double observer_start = wall_seconds();

    puts("Calculating transitions...");
    fflush(stdout);

    if (ss_spectrum_walk(
            &basis, blocks, &levels,
            weights, TILE_COLS,
            ss_runs_sink, store, &stats) != 0) {

        fprintf(stderr,
            "Observer or run store failed.\n");

        goto cleanup;
    }

    printf("Observer and run creation time: %.4f s\n\n",
           wall_seconds() - observer_start);

    printf("AC strength:    %.15g\n",
           stats.ac_strength);

    printf("DC strength:    %.15g\n",
           stats.dc_strength);

    printf("Total strength: %.15g\n",
           stats.total_strength);

    printf("Sum rule:       %.15g\n",
           stats.expected_strength);

    printf("Sum rule error: %.6e\n",
           fabs(stats.total_strength -
                stats.expected_strength));

    if (!strength_matches(stats.total_strength,
                          stats.expected_strength)) {

        fprintf(stderr, "Sum rule FAILED.\n");
        goto cleanup;
    }

    puts("Sum rule: PASSED");

    /* Free all eigenvectors before merging disk runs. */
    for (unsigned k = 0; k <= m->nspins; k++)
        ss_eigenblock_free(&blocks[k]);

    CSVWriter writer = {0};

    writer.file = csv;
    writer.levels = &levels;
    writer.binary = binary;

    double export_start = wall_seconds();

    if (binary) {

        if (ss_binary_begin(
                &writer.binary_writer,
                csv,
                m->nspins,
                m->field_mt,
                input.fwhm_hz,
                &levels) != 0) {
            fprintf(stderr, "Cannot write binary header\n");
            goto cleanup;
        }

    } else if (fprintf(csv,
        "block_a,block_b,dim_a,dim_b,"
        "energy_a_hz,energy_b_hz,"
        "frequency_hz,total_strength\n") < 0)
        goto cleanup;

    puts("Merging and exporting...");
    fflush(stdout);

    if (ss_runs_merge(
            store, write_entry, &writer) != 0) {

        fprintf(stderr, "Run merge failed.\n");
        goto cleanup;
    }

    /* Independently check strengths after merging. */
    double exported_total =
        writer.ac.sum + writer.dc.sum;

    if (!strength_matches(
            writer.ac.sum, stats.ac_strength) ||
        !strength_matches(
            writer.dc.sum, stats.dc_strength) ||
        !strength_matches(
            exported_total, stats.expected_strength)) {

        fprintf(stderr, "Export sum rule FAILED.\n");
        goto cleanup;
    }

    if (binary &&
        ss_binary_finish(&writer.binary_writer) != 0) {

        fprintf(stderr, "Cannot finalize binary spectrum\n");
        goto cleanup;
    }

    printf("\nContributions: %llu\n",
        (unsigned long long)stats.contributions);

    printf("Disk runs: %zu\n",
        ss_runs_count(store));

    printf("Exported energy pairs: %zu\n",
        writer.line_count);

    printf("Exported strength: %.15g\n",
        exported_total);

    printf("Export sum error: %.6e\n",
        fabs(exported_total -
             stats.expected_strength));

    int close_status = fclose(csv);

    csv = NULL;

    if (close_status != 0)
        goto cleanup;

    puts("Export sum rule: PASSED");

    printf("Merge and export time: %.4f s\n",
           wall_seconds() - export_start);

    printf("Output: %s\n", argv[2]);

    result = EXIT_SUCCESS;

cleanup:

    if (csv)
        fclose(csv);

    if (result != EXIT_SUCCESS && csv_created)
        if (remove(argv[2]) != 0)
            perror(argv[2]);

    ss_runs_free(store);

    for (unsigned k = 0; k <= SS_MAX_SPINS; k++)
        ss_eigenblock_free(&blocks[k]);

    ss_energy_levels_free(&levels);
    ss_basis_free(&basis);

    print_memory();

    printf("Total time: %.4f s\n",
           wall_seconds() - start);

    if (result == EXIT_SUCCESS)
        puts("\nCALCULATION COMPLETED");
    else
        fprintf(stderr, "\nCALCULATION FAILED\n");

    return result;
}
