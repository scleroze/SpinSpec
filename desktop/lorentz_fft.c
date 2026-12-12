#include "lorentz_fft.h"

#include <gsl/gsl_fft_complex.h>

#include <stdlib.h>
#include <stdint.h>
#include <math.h>

#define SS_PI 3.14159265358979323846

static double lorentz(double x, double half)
{
    double h = hypot(x, half);

    return ((half / h) / h) / SS_PI;
}

int ss_lorentz_fft(
    const double *strength,
    size_t count,
    double step_hz,
    double fwhm_hz,
    double *output)
{
    if (!strength || !output ||
        count == 0 ||
        count > SIZE_MAX / 2 ||
        !isfinite(step_hz) ||
        step_hz <= 0.0 ||
        !isfinite(fwhm_hz) ||
        fwhm_hz <= 0.0)
        return -1;

    double half = fwhm_hz / 2.0;

    if (half <= 0.0)
        return -1;

    size_t required = 2 * count - 1;
    size_t nfft = 2;

    while (nfft < required) {

        if (nfft > SIZE_MAX / 2)
            return -1;

        nfft *= 2;
    }

    if (nfft > SIZE_MAX / (2 * sizeof(double)))
        return -1;

    /*
     * GSL complex arrays:
     * real, imaginary, real, imaginary, ...
     */
    double *signal =
        calloc(2 * nfft, sizeof(double));

    double *kernel =
        calloc(2 * nfft, sizeof(double));

    int result = -1;

    if (!signal || !kernel)
        goto cleanup;

    /* Copy the real input signal. */
    for (size_t i = 0; i < count; i++) {

        if (!isfinite(strength[i]) ||
            strength[i] < 0.0)
            goto cleanup;

        signal[2 * i] = strength[i];
    }

    /*
     * Symmetric Lorentzian kernel.
     * Positive and negative frequency differences.
     */
    for (size_t i = 0; i < count; i++) {

        double x = (double)i * step_hz;
        double value = lorentz(x, half);

        if (!isfinite(x) || !isfinite(value))
            goto cleanup;

        kernel[2 * i] = value;

        if (i > 0)
            kernel[2 * (nfft - i)] = value;
    }

    /* Forward FFTs. */
    if (gsl_fft_complex_radix2_forward(
            signal, 1, nfft) != 0)
        goto cleanup;

    if (gsl_fft_complex_radix2_forward(
            kernel, 1, nfft) != 0)
        goto cleanup;

    /* Complex multiplication. */
    for (size_t i = 0; i < nfft; i++) {

        double ar = signal[2 * i];
        double ai = signal[2 * i + 1];

        double br = kernel[2 * i];
        double bi = kernel[2 * i + 1];

        signal[2 * i] =
            ar * br - ai * bi;

        signal[2 * i + 1] =
            ar * bi + ai * br;
    }

    free(kernel);
    kernel = NULL;

    /* Normalized inverse FFT. */
    if (gsl_fft_complex_radix2_inverse(
            signal, 1, nfft) != 0)
        goto cleanup;

    /* Extract the required frequency interval. */
    for (size_t i = 0; i < count; i++) {

        if (!isfinite(signal[2 * i]))
            goto cleanup;

        output[i] = signal[2 * i];
    }

    result = 0;

cleanup:

    free(signal);
    free(kernel);

    return result;
}
