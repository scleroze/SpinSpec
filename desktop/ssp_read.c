#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <locale.h>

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

int main(int argc, char **argv)
{
    setlocale(LC_NUMERIC, "C");

    if (argc != 2 && argc != 3) {
        fprintf(stderr,
            "Usage: %s input.ssp [output.csv]\n",
            argv[0]);

        return EXIT_FAILURE;
    }

    FILE *in = NULL;
    FILE *out = NULL;

    Level *levels = NULL;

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

            if (a == b)
                add(&dc, strength);
            else
                add(&ac, strength);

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

    if (result != EXIT_SUCCESS) {

        if (output_created)
            remove(argv[2]);

        fprintf(stderr, "SSP VALIDATION FAILED\n");
    }

    return result;
}
