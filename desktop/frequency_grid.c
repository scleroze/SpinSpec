#include "frequency_grid.h"

#include <stdlib.h>
#include <math.h>

#define MAX_GRID_NODES 10000000u

void ss_grid_free(SSFrequencyGrid *g)
{
    if (!g)
        return;

    free(g->strength);
    free(g->correction);

    *g = (SSFrequencyGrid){0};
}

int ss_grid_init(
    SSFrequencyGrid *g,
    double max_hz,
    double step_hz)
{
    if (!g || g->strength || g->correction ||
        !isfinite(max_hz) || max_hz < 0.0 ||
        !isfinite(step_hz) || step_hz <= 0.0)
        return -1;

    double intervals = ceil(max_hz / step_hz);

    if (!isfinite(intervals) ||
        intervals > MAX_GRID_NODES - 2u)
        return -1;

    /* One additional guard node. */
    size_t count = (size_t)intervals + 2;

    SSFrequencyGrid tmp = {0};

    tmp.step_hz = step_hz;
    tmp.max_hz = max_hz;
    tmp.count = count;

    tmp.strength = calloc(count, sizeof(double));
    tmp.correction = calloc(count, sizeof(double));

    if (!tmp.strength || !tmp.correction) {
        ss_grid_free(&tmp);
        return -1;
    }

    *g = tmp;

    return 0;
}

static int accumulate(
    SSFrequencyGrid *g,
    size_t index,
    double value)
{
    if (value == 0.0)
        return 0;

    double y = value - g->correction[index];
    double t = g->strength[index] + y;

    if (!isfinite(t))
        return -1;

    g->correction[index] =
        (t - g->strength[index]) - y;

    g->strength[index] = t;

    return 0;
}

int ss_grid_add(
    SSFrequencyGrid *g,
    double frequency_hz,
    double strength)
{
    if (!g || !g->strength || !g->correction ||
        g->count < 2 ||
        !isfinite(frequency_hz) ||
        frequency_hz < 0.0 ||
        frequency_hz > g->max_hz ||
        !isfinite(strength) ||
        strength < 0.0)
        return -1;

    double x = frequency_hz / g->step_hz;

    if (!isfinite(x) ||
        x >= (double)(g->count - 1))
        return -1;

    size_t j = (size_t)x;

    double alpha = x - (double)j;

    double right = strength * alpha;
    double left = strength - right;

    if (accumulate(g, j, left) != 0)
        return -1;

    if (accumulate(g, j + 1, right) != 0)
        return -1;

    return 0;
}
