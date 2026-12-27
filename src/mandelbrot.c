/* Stub: every function refuses until the model is written. */
#include "mandelbrot.h"

#include <math.h>

int mandelbrot_escape(double re, double im, int limit)
{
    (void)re;
    (void)im;
    (void)limit;
    return -1;
}

int mandelbrot_bulb(double re, double im)
{
    (void)re;
    (void)im;
    return -1;
}

MandelbrotArea mandelbrot_area(int n, int limit, int grids, uint64_t seed)
{
    (void)n;
    (void)limit;
    (void)grids;
    (void)seed;
    return (MandelbrotArea){0};
}

int mandelbrot_laurent(int count, double b[])
{
    (void)count;
    (void)b;
    return -1;
}

double mandelbrot_area_bound(int count, const double b[])
{
    (void)count;
    (void)b;
    return NAN;
}
