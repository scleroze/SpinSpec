#include "binary_spectrum.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(x) do { \
    if (!(x)) { \
        fprintf(stderr, \
            "FAILED: %s, line %d\n", #x, __LINE__); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

int main(void)
{
    const char *path = "build/test_binary.ssp";

    SSEnergyLevel data[] = {
        {-1.0, 1},
        { 0.5, 2},
        { 2.0, 1}
    };

    SSEnergyLevels levels = {0};

    levels.state_count = 4;
    levels.level_count = 3;
    levels.tolerance_hz = 0.125;
    levels.levels = data;

    SSContribution entries[] = {
        {0, 1, 0.5},
        {1, 1, 1.25},
        {1, 2, 2.0}
    };

    FILE *f = fopen(path, "wbx");

    CHECK(f != NULL);

    SSBinaryWriter writer = {0};

    CHECK(ss_binary_begin(
        &writer, f, 2,
        0.0625, 0.5, &levels) == 0);

    for (size_t i = 0; i < 3; i++)
        CHECK(ss_binary_write(
            &entries[i], &writer) == 0);

    /* Reject duplicate energy pairs. */
    CHECK(ss_binary_write(
        &entries[2], &writer) != 0);

    CHECK(writer.pair_count == 3);

    CHECK(ss_binary_finish(&writer) == 0);

    CHECK(fclose(f) == 0);

    /*
     * Independent expected byte representation.
     * Header: 64 bytes.
     * Energy levels: 48 bytes.
     * Transitions: 48 bytes.
     */
    const unsigned char expected[160] = {

        /* Magic */
        [0]='S', [1]='S', [2]='S',
        [3]='P', [4]='B', [5]='I',
        [6]='N',

        /* Header */
        [8]=1,
        [12]=64,
        [16]=2,
        [24]=3,
        [32]=3,

        /* Field, FWHM, tolerance */
        [46]=0xb0, [47]=0x3f,
        [54]=0xe0, [55]=0x3f,
        [62]=0xc0, [63]=0x3f,

        /* Energy levels */
        [70]=0xf0, [71]=0xbf,
        [72]=1,

        [86]=0xe0, [87]=0x3f,
        [88]=2,

        [103]=0x40,
        [104]=1,

        /* Transition (0, 1, 0.5) */
        [116]=1,
        [126]=0xe0, [127]=0x3f,

        /* Transition (1, 1, 1.25) */
        [128]=1,
        [132]=1,
        [142]=0xf4, [143]=0x3f,

        /* Transition (1, 2, 2.0) */
        [144]=1,
        [148]=2,
        [159]=0x40
    };

    unsigned char actual[160];

    f = fopen(path, "rb");

    CHECK(f != NULL);

    CHECK(fread(actual, 1, sizeof(actual), f)
        == sizeof(actual));

    CHECK(fgetc(f) == EOF);
    CHECK(!ferror(f));

    CHECK(fclose(f) == 0);

    CHECK(memcmp(actual, expected,
                 sizeof(expected)) == 0);

    printf("Header size: %u bytes\n",
           SS_BINARY_HEADER_SIZE);

    puts("Energy levels: 3");
    puts("Transitions: 3");
    puts("Duplicate rejection: PASSED");
    puts("File size: 160 bytes");
    puts("Byte-by-byte comparison: PASSED");

    CHECK(remove(path) == 0);

    puts("ALL BINARY SPECTRUM TESTS PASSED");

    return 0;
}
