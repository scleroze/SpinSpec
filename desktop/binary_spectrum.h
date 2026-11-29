#ifndef SPINSPEC_BINARY_SPECTRUM_H
#define SPINSPEC_BINARY_SPECTRUM_H

#include "spectrum.h"
#include <stdio.h>
#include <stdint.h>

#define SS_BINARY_VERSION 1u
#define SS_BINARY_HEADER_SIZE 64u

typedef struct {
    FILE *file;

    uint64_t level_count;
    uint64_t pair_count;

    uint32_t previous_a;
    uint32_t previous_b;

    int finished;

} SSBinaryWriter;

int ss_binary_begin(
    SSBinaryWriter *w,
    FILE *file,
    unsigned nspins,
    double field_mt,
    double fwhm_hz,
    const SSEnergyLevels *levels
);

int ss_binary_write(
    const SSContribution *entry,
    void *context
);

int ss_binary_finish(
    SSBinaryWriter *w
);

#endif
