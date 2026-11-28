#ifndef SPINSPEC_MODEL_H
#define SPINSPEC_MODEL_H

#include "basis.h"

typedef struct {

    unsigned nspins;

    double field_mt;

    double gamma_mhz_t[SS_MAX_SPINS];
    double shift_ppm[SS_MAX_SPINS];

    double J_hz[SS_MAX_SPINS][SS_MAX_SPINS];

} SSModel;

#endif
