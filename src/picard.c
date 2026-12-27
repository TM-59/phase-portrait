/* Stub: every function refuses until the model is written. */
#include "picard.h"

#include <math.h>

void picard_nodes(double T, double t[PICARD_NODES])
{
    (void)T;
    (void)t;
}

void picard_step(OdeRhs f, double T, double y0, const double phi[PICARD_NODES], double next[PICARD_NODES])
{
    (void)f;
    (void)T;
    (void)y0;
    (void)phi;
    (void)next;
}

double picard_bound(double K, double L, double t, int n)
{
    (void)K;
    (void)L;
    (void)t;
    (void)n;
    return NAN;
}
