/* Stub: every function refuses until the model is written. */
#include "stability.h"

#include <math.h>

void linear_field(const double x[2], const void *ctx, double dx[2])
{
    (void)x;
    (void)ctx;
    (void)dx;
}

Eigen2 eigen2(const double a[4])
{
    (void)a;
    return (Eigen2){0};
}

FixedPointType classify_linear(const double a[4], double tol)
{
    (void)a;
    (void)tol;
    return (FixedPointType){0};
}

void jacobian2(PlaneField f, const void *ctx, const double x[2], double a[4])
{
    (void)f;
    (void)ctx;
    (void)x;
    (void)a;
}

void plane_step(PlaneField f, const void *ctx, double h, double x[2])
{
    (void)f;
    (void)ctx;
    (void)h;
    (void)x;
}

FixedPointType watch_fixed_point(PlaneField f, const void *ctx, const double p[2], const Watch *w)
{
    (void)f;
    (void)ctx;
    (void)p;
    (void)w;
    return (FixedPointType){0};
}
