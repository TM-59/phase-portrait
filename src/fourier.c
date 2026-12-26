/* Fourier series of the square wave and the Gibbs phenomenon. Theory: docs/theory/01-fourier-gibbs.md. */
#include "fourier.h"

#include <math.h>

double square_wave(double x)
{
    (void)x;
    return NAN;
}

double fourier_coefficient(double (*f)(double), int k, int kind, int cells)
{
    (void)f;
    (void)k;
    (void)kind;
    (void)cells;
    return NAN;
}

double square_partial_sum(int n, double x)
{
    (void)n;
    (void)x;
    return NAN;
}

double mean_square_error(int n, int cells)
{
    (void)n;
    (void)cells;
    return NAN;
}

GibbsPeak gibbs_peak(int n)
{
    (void)n;
    GibbsPeak p = {NAN, NAN, NAN};
    return p;
}

double gibbs_limit(void)
{
    return NAN;
}
