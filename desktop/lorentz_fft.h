#ifndef SPINSPEC_LORENTZ_FFT_H
#define SPINSPEC_LORENTZ_FFT_H

#include <stddef.h>

int ss_lorentz_fft(
    const double *strength,
    size_t count,
    double step_hz,
    double fwhm_hz,
    double *output
);

#endif
