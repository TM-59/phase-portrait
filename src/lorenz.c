/* Stub: every function refuses until the model is written. */
#include "lorenz.h"

#include <math.h>

void lorenz_step(const Lorenz *p, double h, double x[3], int count, double v[][3])
{
    (void)p;
    (void)h;
    (void)x;
    (void)count;
    (void)v;
}

double lorenz_critical_rho(double sigma, double beta)
{
    (void)sigma;
    (void)beta;
    return NAN;
}

void lorenz_exponents(const Lorenz *p, double h, double transient, double T, double x[3], double lambda[3])
{
    (void)p;
    (void)h;
    (void)transient;
    (void)T;
    (void)x;
    (void)lambda;
}

double lorenz_separation_time(const Lorenz *p, double h, const double x[3], double d0, double d1, double d2)
{
    (void)p;
    (void)h;
    (void)x;
    (void)d0;
    (void)d1;
    (void)d2;
    return NAN;
}
