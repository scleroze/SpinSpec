#include "run_store.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAX_RUNS 256
#define PREFIX_SIZE 1024
#define PATH_SIZE (PREFIX_SIZE + 32)

struct SSRunStore {

    SSContribution *data;

    size_t capacity;
    size_t used;
    size_t run_count;

    char prefix[PREFIX_SIZE];

    int sealed;
    int failed;
};

typedef struct {

    double sum;
    double correction;

} Accumulator;

typedef struct {

    SSContribution entry;
    size_t run;

} HeapNode;

static void add(Accumulator *a, double value)
{
    double y = value - a->correction;
    double t = a->sum + y;

    a->correction = (t - a->sum) - y;
    a->sum = t;
}

static int compare_entries(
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

static void run_path(
    const SSRunStore *s,
    size_t index,
    char *path)
{
    snprintf(path, PATH_SIZE,
             "%s_%03zu.bin",
             s->prefix, index);
}

SSRunStore *ss_runs_open(
    const char *prefix,
    size_t capacity)
{
    if (!prefix || !*prefix ||
        strlen(prefix) >= PREFIX_SIZE ||
        capacity == 0 ||
        capacity > SIZE_MAX /
                   sizeof(SSContribution))
        return NULL;

    SSRunStore *s = calloc(1, sizeof(*s));

    if (!s)
        return NULL;

    s->data = malloc(
        capacity * sizeof(SSContribution));

    if (!s->data) {
        free(s);
        return NULL;
    }

    s->capacity = capacity;

    strcpy(s->prefix, prefix);

    return s;
}

/* Sort and compact the current buffer in place. */
static int compact(SSRunStore *s)
{
    if (s->used == 0)
        return 0;

    qsort(s->data, s->used,
          sizeof(*s->data),
          compare_entries);

    size_t i = 0;
    size_t written = 0;

    while (i < s->used) {

        SSContribution entry = s->data[i];

        Accumulator acc = {0};

        do {
            add(&acc, s->data[i].strength);
            i++;

        } while (i < s->used &&
                 compare_entries(
                     &entry, &s->data[i]) == 0);

        if (!isfinite(acc.sum))
            return -1;

        entry.strength = acc.sum;

        s->data[written++] = entry;
    }

    s->used = written;

    return 0;
}

/* Write one sorted and compacted binary run. */
static int flush_run(SSRunStore *s)
{
    if (s->used == 0)
        return 0;

    if (s->run_count >= MAX_RUNS) {
        fprintf(stderr, "Too many sorted runs\n");
        return -1;
    }

    if (compact(s) != 0)
        return -1;

    char path[PATH_SIZE];

    run_path(s, s->run_count, path);

    /* Exclusive creation: never overwrite a file. */
    FILE *f = fopen(path, "wbx");

    if (!f) {
        perror(path);
        return -1;
    }

    int failed = 0;

    if (fwrite(s->data,
               sizeof(*s->data),
               s->used, f) != s->used)
        failed = 1;

    if (fclose(f) != 0)
        failed = 1;

    if (failed) {
        remove(path);
        return -1;
    }

    s->run_count++;
    s->used = 0;

    return 0;
}

int ss_runs_sink(
    const SSContribution *entry,
    void *context)
{
    SSRunStore *s = context;

    if (!s || !entry || s->sealed || s->failed)
        return -1;

    if (entry->level_a > entry->level_b ||
        !isfinite(entry->strength) ||
        entry->strength < 0.0) {

        s->failed = 1;

        return -1;
    }

    if (s->used == s->capacity) {

        if (flush_run(s) != 0) {
            s->failed = 1;
            return -1;
        }
    }

    s->data[s->used++] = *entry;

    return 0;
}

/* Returns 1 for a record, 0 for EOF, -1 for error. */
static int read_entry(
    FILE *f, SSContribution *entry)
{
    size_t n = fread(
        entry, 1, sizeof(*entry), f);

    if (n == sizeof(*entry))
        return 1;

    if (n == 0 && feof(f) && !ferror(f))
        return 0;

    return -1;
}

/* Restore the minimum-heap property. */
static void sift_down(
    HeapNode *heap,
    size_t count,
    size_t root)
{
    for (;;) {

        size_t left = root * 2 + 1;
        size_t right = left + 1;

        size_t smallest = root;

        if (left < count &&
            compare_entries(
                &heap[left].entry,
                &heap[smallest].entry) < 0)
            smallest = left;

        if (right < count &&
            compare_entries(
                &heap[right].entry,
                &heap[smallest].entry) < 0)
            smallest = right;

        if (smallest == root)
            return;

        HeapNode tmp = heap[root];

        heap[root] = heap[smallest];
        heap[smallest] = tmp;

        root = smallest;
    }
}

int ss_runs_merge(
    SSRunStore *s,
    SSContributionSink sink,
    void *context)
{
    if (!s || !sink || s->sealed || s->failed)
        return -1;

    s->sealed = 1;

    /*
     * Fast path: everything fits in memory.
     * No temporary files are required.
     */
    if (s->run_count == 0) {

        if (compact(s) != 0)
            return -1;

        for (size_t i = 0; i < s->used; i++)
            if (sink(&s->data[i], context) != 0)
                return -1;

        return 0;
    }

    /* Flush the final partial buffer. */
    if (flush_run(s) != 0)
        return -1;

    FILE *files[MAX_RUNS] = {0};

    HeapNode heap[MAX_RUNS];

    size_t heap_count = 0;

    int result = -1;

    /* Open all sorted runs. */
    for (size_t i = 0; i < s->run_count; i++) {

        char path[PATH_SIZE];

        run_path(s, i, path);

        files[i] = fopen(path, "rb");

        if (!files[i]) {
            perror(path);
            goto cleanup;
        }

        setvbuf(files[i], NULL, _IOFBF, 65536);

        HeapNode node;

        node.run = i;

        if (read_entry(
                files[i], &node.entry) != 1)
            goto cleanup;

        heap[heap_count++] = node;
    }

    /* Build the minimum heap. */
    for (size_t i = heap_count / 2; i > 0; i--)
        sift_down(heap, heap_count, i - 1);

    SSContribution pending = {0};

    Accumulator acc = {0};

    int have_pending = 0;

    while (heap_count > 0) {

        HeapNode node = heap[0];

        if (!have_pending ||
            compare_entries(
                &pending, &node.entry) != 0) {

            if (have_pending) {

                pending.strength = acc.sum;

                if (!isfinite(pending.strength) ||
                    sink(&pending, context) != 0)
                    goto cleanup;
            }

            pending = node.entry;

            acc = (Accumulator){0};

            have_pending = 1;
        }

        add(&acc, node.entry.strength);

        /*
         * Replace the heap root with the next
         * record from the same sorted run.
         */
        int status = read_entry(
            files[node.run], &heap[0].entry);

        if (status < 0)
            goto cleanup;

        if (status == 0) {

            heap_count--;

            if (heap_count > 0)
                heap[0] = heap[heap_count];
        }

        if (heap_count > 0)
            sift_down(heap, heap_count, 0);
    }

    if (have_pending) {

        pending.strength = acc.sum;

        if (!isfinite(pending.strength) ||
            sink(&pending, context) != 0)
            goto cleanup;
    }

    result = 0;

cleanup:

    for (size_t i = 0; i < s->run_count; i++)
        if (files[i])
            fclose(files[i]);

    return result;
}

size_t ss_runs_count(const SSRunStore *s)
{
    return s ? s->run_count : 0;
}

void ss_runs_free(SSRunStore *s)
{
    if (!s)
        return;

    /* Remove only files created by this store. */
    for (size_t i = 0; i < s->run_count; i++) {

        char path[PATH_SIZE];

        run_path(s, i, path);

        if (remove(path) != 0)
            perror(path);
    }

    free(s->data);
    free(s);
}
