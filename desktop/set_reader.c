#include "set_reader.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <errno.h>

#define LINE_SIZE 4096
#define MAX_TOKENS (SS_MAX_SPINS + 1)

static char *skip_spaces(char *p)
{
    while (isspace((unsigned char)*p))
        p++;

    return p;
}

static int read_line(
    FILE *f, char *line, unsigned *line_no)
{
    if (!fgets(line, LINE_SIZE, f))
        return ferror(f) ? -1 : 0;

    (*line_no)++;

    size_t len = strlen(line);

    if (len == LINE_SIZE - 1 &&
        line[len - 1] != '\n')
        return -1;

    while (len > 0 &&
           isspace((unsigned char)line[len - 1]))
        line[--len] = '\0';

    return 1;
}

static int split(char *line, char **tokens)
{
    int n = 0;

    for (char *p = strtok(line, " \t\r\n\v\f");
         p;
         p = strtok(NULL, " \t\r\n\v\f")) {

        if (n >= MAX_TOKENS)
            return -1;

        tokens[n++] = p;
    }

    return n;
}

static int record(
    FILE *f, char *line,
    unsigned *line_no, char **tokens)
{
    int status;

    while ((status =
           read_line(f, line, line_no)) == 1) {

        char *p = skip_spaces(line);

        if (!*p || *p == '#')
            continue;

        return split(p, tokens);
    }

    return status;
}

static int number(const char *p, double *out)
{
    char *end;

    errno = 0;

    double v = strtod(p, &end);

    if (end == p || *end ||
        errno == ERANGE || !isfinite(v))
        return -1;

    *out = v;

    return 0;
}

static int index_number(
    const char *p, unsigned limit, unsigned *out)
{
    char *end;

    errno = 0;

    long v = strtol(p, &end, 10);

    if (end == p || *end || errno ||
        v < 0 || v >= (long)limit)
        return -1;

    *out = (unsigned)v;

    return 0;
}

static int bound(const char *p, double *out)
{
    if (strcmp(p, "auto") == 0) {

        *out = NAN;
        return 0;
    }

    return number(p, out);
}

static int bound_list(
    char *p, unsigned count, double *out)
{
    unsigned n = 0;

    for (;;) {

        char *comma = strchr(p, ',');

        if (comma)
            *comma = '\0';

        if (n >= count ||
            bound(p, &out[n]) != 0)
            return -1;

        n++;

        if (!comma)
            break;

        p = comma + 1;
    }

    if (n == 1) {

        for (unsigned i = 1; i < count; i++)
            out[i] = out[0];

    } else if (n != count) {

        return -1;
    }

    return 0;
}

int ss_set_read(
    const char *path,
    SSSet *out,
    char *error,
    size_t error_size)
{
    if (!path || !out)
        return -1;

    FILE *f = fopen(path, "r");

    if (!f) {

        if (error && error_size)
            snprintf(error, error_size,
                     "Cannot open %s", path);

        return -1;
    }

    SSSet s = {0};

    s.x_left = NAN;
    s.x_right = NAN;

    for (unsigned i = 0; i < SS_MAX_SPINS; i++) {
        s.y_min[i] = NAN;
        s.y_max[i] = NAN;
    }

    char line[LINE_SIZE];
    char *t[MAX_TOKENS];

    unsigned line_no = 0;
    const char *reason = NULL;

    int n;

#define FAIL(msg) do { \
    reason = (msg); \
    goto fail; \
} while (0)

    /* Optional title and gamma record. */
    if (read_line(f, line, &line_no) != 1)
        FAIL("Missing input records");

    char *p = skip_spaces(line);

    if (*p == '#' || !*p) {

        if (*p == '#') {

            p = skip_spaces(p + 1);

            if (strlen(p) >= sizeof(s.title))
                FAIL("Title too long");

            strcpy(s.title, p);
        }

        n = record(f, line, &line_no, t);

    } else {

        n = split(p, t);
    }

    /* Signed gamma/(2*pi), MHz/T. */
    if (n < 1 || n > SS_MAX_SPINS)
        FAIL("Invalid number of spins");

    s.model.nspins = (unsigned)n;

    for (int i = 0; i < n; i++)
        if (number(t[i],
                   &s.model.gamma_mhz_t[i]) != 0)
            FAIL("Invalid gyromagnetic ratio");

    unsigned spins = s.model.nspins;

    /* Chemical shifts, ppm. */
    n = record(f, line, &line_no, t);

    if (n != (int)spins)
        FAIL("Incorrect number of chemical shifts");

    for (int i = 0; i < n; i++)
        if (number(t[i],
                   &s.model.shift_ppm[i]) != 0)
            FAIL("Invalid chemical shift");

    /* Magnetic field or linear field sweep. */
    n = record(f, line, &line_no, t);

    if (n != 1 && n != 3)
        FAIL("Expected one or three field values");

    if (number(t[0], &s.model.field_mt) != 0)
        FAIL("Invalid magnetic field");

    s.field_stop_mt = s.model.field_mt;

    if (n == 3) {

        s.field_sweep = 1;

        if (number(t[1], &s.field_stop_mt) != 0 ||
            number(t[2], &s.field_step_mt) != 0)
            FAIL("Invalid field sweep");

        if (s.field_stop_mt < s.model.field_mt ||
            s.field_step_mt <= 0.0)
            FAIL("Invalid field sweep direction");
    }

    /* J-couplings followed by Graph. */
    for (;;) {

        n = record(f, line, &line_no, t);

        if (n <= 0)
            FAIL("Missing or invalid Graph record");

        if (strcmp(t[0], "Graph") == 0)
            break;

        unsigned i, j;
        double J;

        if (n != 3 ||
            index_number(t[0], spins, &i) != 0 ||
            index_number(t[1], spins, &j) != 0 ||
            number(t[2], &J) != 0)
            FAIL("Invalid J-coupling record");

        if (i >= j)
            FAIL("J-coupling requires i < j");

        s.model.J_hz[i][j] = J;
    }

    /* Graph display indices. */
    if (n < 2 || n > SS_MAX_SPINS + 1)
        FAIL("Invalid Graph count");

    s.graph_count = (unsigned)(n - 1);

    for (unsigned i = 0; i < s.graph_count; i++)
        if (index_number(t[i + 1], spins,
                         &s.graph[i]) != 0)
            FAIL("Invalid Graph index");

    /* Legacy panel heights. */
    n = record(f, line, &line_no, t);

    if (n != (int)s.graph_count)
        FAIL("Incorrect number of Graph heights");

    for (int i = 0; i < n; i++)
        if (number(t[i], &s.graph_height[i]) != 0)
            FAIL("Invalid Graph height");

    /* FWHM and legacy spectrum half-width. */
    n = record(f, line, &line_no, t);

    if (n != 2 ||
        number(t[0], &s.fwhm_hz) != 0 ||
        number(t[1], &s.half_width_hz) != 0 ||
        s.fwhm_hz <= 0.0 ||
        s.half_width_hz < 0.0)
        FAIL("Invalid spectrum widths");

    /* Optional XRange and YRange records. */
    while ((n =
           record(f, line, &line_no, t)) != 0) {

        if (n != 3)
            FAIL("Invalid optional record");

        if (strcmp(t[0], "XRange") == 0) {

            if (bound(t[1], &s.x_left) != 0 ||
                bound(t[2], &s.x_right) != 0)
                FAIL("Invalid XRange");

            if (isfinite(s.x_left) &&
                isfinite(s.x_right) &&
                s.x_left >= s.x_right)
                FAIL("Invalid XRange ordering");

        } else if (strcmp(t[0], "YRange") == 0) {

            if (bound_list(t[1], s.graph_count,
                           s.y_min) != 0 ||
                bound_list(t[2], s.graph_count,
                           s.y_max) != 0)
                FAIL("Invalid YRange");

        } else {

            FAIL("Unknown optional record");
        }
    }

    fclose(f);

    *out = s;

    if (error && error_size)
        error[0] = '\0';

    return 0;

fail:

    if (error && error_size)
        snprintf(error, error_size,
                 "%s, line %u: %s",
                 path, line_no, reason);

    fclose(f);

    return -1;

#undef FAIL
}
