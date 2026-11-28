#include "run_store.h"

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

typedef struct {

    SSContribution entries[16];
    size_t count;

} Result;

static int receive(
    const SSContribution *entry,
    void *context)
{
    Result *r = context;

    if (r->count >= 16)
        return -1;

    r->entries[r->count++] = *entry;

    return 0;
}

static void test_capacity(
    size_t capacity,
    size_t expected_runs)
{
    const SSContribution input[] = {

        {2, 4, 1.0},
        {0, 0, 0.5},
        {2, 4, 2.0},

        {0, 1, 4.0},
        {2, 4, 3.0},
        {0, 0, 1.5},

        {1, 1, 0.125},
        {0, 1, 5.0},
        {0, 0, 2.0}
    };

    const SSContribution expected[] = {

        {0, 0, 4.0},
        {0, 1, 9.0},
        {1, 1, 0.125},
        {2, 4, 6.0}
    };

    SSRunStore *s = ss_runs_open(
        "build/test_sort_run", capacity);

    CHECK(s != NULL);

    for (size_t i = 0;
         i < sizeof(input) / sizeof(input[0]);
         i++) {

        CHECK(ss_runs_sink(&input[i], s) == 0);
    }

    Result result = {0};

    CHECK(ss_runs_merge(
        s, receive, &result) == 0);

    CHECK(result.count == 4);

    CHECK(ss_runs_count(s) == expected_runs);

    double total = 0.0;

    printf("Buffer capacity: %zu records\n",
           capacity);

    printf("Disk runs: %zu\n",
           ss_runs_count(s));

    for (size_t i = 0; i < result.count; i++) {

        SSContribution a = result.entries[i];
        SSContribution b = expected[i];

        CHECK(a.level_a == b.level_a);
        CHECK(a.level_b == b.level_b);

        CHECK(fabs(a.strength - b.strength)
            < 1e-12);

        total += a.strength;

        printf("  (%u, %u): %.6f\n",
               (unsigned)a.level_a,
               (unsigned)a.level_b,
               a.strength);
    }

    CHECK(fabs(total - 19.125) < 1e-12);

    ss_runs_free(s);

    printf("Total: %.6f\n", total);

    puts("PASSED\n");
}

static void test_empty(void)
{
    SSRunStore *s =
        ss_runs_open("build/test_sort_run", 3);

    CHECK(s != NULL);

    Result result = {0};

    CHECK(ss_runs_merge(
        s, receive, &result) == 0);

    CHECK(result.count == 0);
    CHECK(ss_runs_count(s) == 0);

    ss_runs_free(s);

    puts("Empty spectrum: PASSED\n");
}

int main(void)
{
    test_capacity(32, 0);
    test_capacity(3, 3);
    test_capacity(1, 9);

    test_empty();

    puts("ALL EXTERNAL SORT TESTS PASSED");

    return 0;
}
