#ifndef SPINSPEC_RUN_STORE_H
#define SPINSPEC_RUN_STORE_H

#include "spectrum.h"

typedef struct SSRunStore SSRunStore;

SSRunStore *ss_runs_open(
    const char *prefix,
    size_t capacity
);

int ss_runs_sink(
    const SSContribution *entry,
    void *context
);

int ss_runs_merge(
    SSRunStore *store,
    SSContributionSink sink,
    void *context
);

size_t ss_runs_count(
    const SSRunStore *store
);

void ss_runs_free(
    SSRunStore *store
);

#endif
