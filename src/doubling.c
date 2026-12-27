/* Stub: every function refuses until the model is written. */
#include "doubling.h"

#include <math.h>

MapValue logistic_map(double x, double r)
{
    (void)x;
    (void)r;
    return (MapValue){0};
}

MapValue sine_map(double x, double r)
{
    (void)x;
    (void)r;
    return (MapValue){0};
}

int cycle_solve(MapFamily f, int period, double multiplier, double *x, double *r)
{
    (void)f;
    (void)period;
    (void)multiplier;
    (void)x;
    (void)r;
    return -1;
}

int period_doubling(MapFamily f, double superstable, int count, double bifurcation[])
{
    (void)f;
    (void)superstable;
    (void)count;
    (void)bifurcation;
    return -1;
}

int attractor_period(MapFamily f, double r, int limit)
{
    (void)f;
    (void)r;
    (void)limit;
    return -1;
}

double map_lyapunov(MapFamily f, double r, double x0, long n)
{
    (void)f;
    (void)r;
    (void)x0;
    (void)n;
    return NAN;
}
