#include "binary_spectrum.h"

#include <string.h>
#include <math.h>
#include <float.h>
#include <limits.h>

_Static_assert(CHAR_BIT == 8,
    "8-bit bytes required");

_Static_assert(sizeof(double) == 8 &&
               FLT_RADIX == 2 &&
               DBL_MANT_DIG == 53 &&
               DBL_MAX_EXP == 1024,
    "IEEE 754 binary64 required");

static void put32(
    unsigned char *p, uint32_t value)
{
    for (unsigned i = 0; i < 4; i++)
        p[i] = (unsigned char)(value >> (8u * i));
}

static void put64(
    unsigned char *p, uint64_t value)
{
    for (unsigned i = 0; i < 8; i++)
        p[i] = (unsigned char)(value >> (8u * i));
}

static void putdouble(
    unsigned char *p, double value)
{
    uint64_t bits;

    memcpy(&bits, &value, sizeof(bits));

    put64(p, bits);
}

int ss_binary_begin(
    SSBinaryWriter *w,
    FILE *file,
    unsigned nspins,
    double field_mt,
    double fwhm_hz,
    const SSEnergyLevels *levels)
{
    if (!w || !file || !levels ||
        !levels->levels ||
        nspins == 0 ||
        nspins > SS_MAX_SPINS ||
        levels->level_count == 0 ||
        !isfinite(field_mt) ||
        !isfinite(fwhm_hz) ||
        fwhm_hz < 0.0 ||
        !isfinite(levels->tolerance_hz) ||
        levels->tolerance_hz < 0.0)
        return -1;

    uint64_t dimension = UINT64_C(1) << nspins;

    if (levels->state_count != dimension ||
        levels->level_count > dimension)
        return -1;

    uint64_t dimension_sum = 0;

    for (size_t i = 0; i < levels->level_count; i++) {

        const SSEnergyLevel *L = &levels->levels[i];

        if (!isfinite(L->energy_hz) ||
            L->dimension == 0 ||
            L->dimension > dimension - dimension_sum)
            return -1;

        if (i > 0 &&
            L->energy_hz <= levels->levels[i-1].energy_hz)
            return -1;

        dimension_sum += L->dimension;
    }

    if (dimension_sum != dimension)
        return -1;

    *w = (SSBinaryWriter){0};

    unsigned char header[SS_BINARY_HEADER_SIZE] = {0};

    memcpy(header, "SSSPBIN", 8);

    put32(header + 8, SS_BINARY_VERSION);
    put32(header + 12, SS_BINARY_HEADER_SIZE);
    put32(header + 16, nspins);
    put32(header + 20, 0);

    put64(header + 24, levels->level_count);

    /* Sentinel: file has not been finalized. */
    put64(header + 32, UINT64_MAX);

    putdouble(header + 40, field_mt);
    putdouble(header + 48, fwhm_hz);
    putdouble(header + 56, levels->tolerance_hz);

    if (fwrite(header, 1, sizeof(header), file)
        != sizeof(header))
        return -1;

    for (size_t i = 0; i < levels->level_count; i++) {

        unsigned char record[16];

        putdouble(record,
            levels->levels[i].energy_hz);

        put64(record + 8,
            levels->levels[i].dimension);

        if (fwrite(record, 1, sizeof(record), file)
            != sizeof(record))
            return -1;
    }

    w->file = file;
    w->level_count = levels->level_count;

    return 0;
}

int ss_binary_write(
    const SSContribution *entry,
    void *context)
{
    SSBinaryWriter *w = context;

    if (!w || !w->file || !entry ||
        w->finished ||
        entry->level_a > entry->level_b ||
        entry->level_b >= w->level_count ||
        !isfinite(entry->strength) ||
        entry->strength < 0.0)
        return -1;

    /* Energy pairs must be strictly ordered. */
    if (w->pair_count > 0) {

        if (entry->level_a < w->previous_a ||
            (entry->level_a == w->previous_a &&
             entry->level_b <= w->previous_b))
            return -1;
    }

    unsigned char record[16];

    put32(record, entry->level_a);
    put32(record + 4, entry->level_b);
    putdouble(record + 8, entry->strength);

    if (fwrite(record, 1, sizeof(record), w->file)
        != sizeof(record))
        return -1;

    w->previous_a = entry->level_a;
    w->previous_b = entry->level_b;

    w->pair_count++;

    return 0;
}

int ss_binary_finish(SSBinaryWriter *w)
{
    if (!w || !w->file || w->finished)
        return -1;

    if (fflush(w->file) != 0)
        return -1;

    /* Update the final pair count in the header. */
#ifdef _WIN32
    if (_fseeki64(w->file, 32, SEEK_SET) != 0)
        return -1;
#else
    if (fseek(w->file, 32, SEEK_SET) != 0)
        return -1;
#endif

    unsigned char count[8];

    put64(count, w->pair_count);

    if (fwrite(count, 1, sizeof(count), w->file)
        != sizeof(count))
        return -1;

    if (fflush(w->file) != 0)
        return -1;

    w->finished = 1;

    /* The caller must close the file. */
    return 0;
}
